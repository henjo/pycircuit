# -*- coding: latin-1 -*-
# Copyright (c) 2008 Pycircuit Development Team
# See LICENSE for details.

import weakref

import numpy
from pycircuit import sim
from pycircuit.utilities import Parameter, ParameterDict, isiterable
from pycircuit.circuit import Circuit, SubCircuit, VS,IS,R,C,L,Diode, gnd, \
    defaultepar, instjoin, circuit
from . import circuit
from .toolkit import symbolic
from pycircuit.post.waveform import Waveform
from pycircuit.post.result import IVResultDict
from pycircuit.post.internalresult import InternalResultDict
from copy import copy
from .toolkit import numeric
import types

class NoConvergenceError(Exception):
    pass

class SingularMatrix(Exception):
    pass


import contextlib

@contextlib.contextmanager
def analysis_kind(epar, kind):
    """Scope ``epar.analysis_kind = kind`` for the duration of a solve.

    Elements whose stamps differ per analysis (the ``Idt``/``Idtmod`` DC ic
    pin, idtmod.md sec. 5.1) read this flag from the epar their ``G``/``i``/
    ``u`` receive.  The ``finally`` restore is load-bearing: analyses share
    epar objects (``Transient`` forwards its own into its inner ``DC``; the
    JAX assemblies read ``defaultepar``), so a leaked flag pins every
    integrator for whatever runs next -- VACASK shipped exactly that failure
    through OSDI's EnableIntegration.  Nesting restores the previous value,
    not None.
    """
    if 'analysis_kind' not in epar:
        epar.append(Parameter(name='analysis_kind',
                              desc='Which analysis is evaluating the '
                                   'circuit; set transiently by analyses',
                              default=None))
    previous = epar.analysis_kind
    epar.set(analysis_kind=kind)
    try:
        yield
    finally:
        epar.set(analysis_kind=previous)

def reduced_row_names(cir, irefnode):
    """Names for the solver's rows, with the reference row removed.

    STAGE 6.  The solver works on a system with the reference node eliminated, so
    a row index it reports is a *reduced* index and cannot be looked up in the
    circuit directly.  This produces the matching name list once, so a diagnostic
    can say "'net3'" instead of "row 4".

    Returns None if the names cannot be built, which keeps every diagnostic that
    uses it optional -- a solver on a system with no circuit behind it (the
    nrsolver unit tests do exactly that) still works, it just reports indices.
    """
    try:
        names = [str(n.name) for n in cir.nodes]
        ## `getattr(b, 'name', i)` returned None, not `i`: the attribute
        ## EXISTS on a Branch and is usually None, so the default never
        ## applied and every branch row was called "branch None".  Found
        ## by item 12.3's gate 2, which names the row it rejects.
        names += ['branch %s' % (getattr(b, 'name', None) or i)
                  for i, b in enumerate(cir.branches)]
    except Exception:
        return None
    if 0 <= irefnode < len(names):
        del names[irefnode]
    return names


class CircuitResult(IVResultDict, InternalResultDict):
    """Result class for analyses that returns voltages and currents"""
    def __init__(self, circuit, x, xdot = None, 
                 sweep_values=None, sweep_label='', sweep_unit=''):
        super().__init__()
        ## `sweep_values=[]` as a default was ONE list shared by every result
        ## built without one and stored on self (latent, never mutated in
        ## the tree -- the docs session's scan, 2026-09-08, after the
        ## shared-TimeFunction defect of the same shape went live)
        if sweep_values is None:
            sweep_values = []

        ## (a flat view's solution is its circuit's, the same unknowns in the
        ## same order: reported against the circuit -- `SubCircuit._flat_view`)
        circuit = getattr(circuit, '_flat_of', None) or circuit
        nodes = circuit.nodes

        self.circuit = circuit
        self.x = x
        self.xdot = xdot
        self.sweep_values = sweep_values
        self.sweep_label = sweep_label
        self.sweep_unit = sweep_unit

    def build_waveform(self, result, ylabel, yunit):
        if hasattr(result, '__iter__'):
            return Waveform(self.sweep_values, result,
                            ylabel = ylabel, yunit = 'V', 
                            xlabels = (self.sweep_label,), 
                            xunits=(self.sweep_unit,))
        else:
            return result

    def v(self, plus, minus=None):
        result = self.circuit.extract_v(self.x, plus, minus)

        if minus is not None:
            ylabel = 'v(%s,%s)'%(str(plus), str(minus))
        else:
            ylabel = 'v(%s)'%(str(plus))

        return self.build_waveform(result, ylabel, 'V')

    def i(self, term):
        """Return terminal current i(term)"""
        result = self.circuit.extract_i(self.x, term, xdot = self.xdot)    
        return self.build_waveform(result, 'i(%s)'%(str(term)), 'A')

_STAMP_PLAN = []


def _stamp_plan_pages_from():
    """`_stamp_plan.PAGES_FROM` (the module imported once)."""
    if not _STAMP_PLAN:
        from pycircuit.circuit import _stamp_plan
        _STAMP_PLAN.append(_stamp_plan)
    return _STAMP_PLAN[0].PAGES_FROM


def _reduce_on_pattern(A, n):
    """`A` without row and column `n`, where `A` is a matrix on pattern pages
    (`_tran_core.pattern_of`: zero off its pattern) -- on pattern pages
    itself, its pattern's entries moved and the rest zero: the bytes the
    dense reduce makes, only the pattern's pages written (the dense one
    writes every entry, (n-1)^2 resident at size) -- or None."""
    from pycircuit.circuit import _tran_core
    pat = _tran_core.pattern_of(A)
    if pat is None or type(n) is not int or not 0 <= n < A.shape[0]:
        return None
    N = A.shape[0]
    m = N - 1
    r, c = numpy.divmod(numpy.asarray(pat, dtype=numpy.int64), N)
    keep = (r != n) & (c != n)
    rk, ck = r[keep], c[keep]
    rpat = (rk - (rk > n)) * m + (ck - (ck > n))
    out = _tran_core.pattern_pages(m, rpat)
    out.reshape(-1)[rpat] = A.reshape(-1)[pat[keep]]
    return out


def _reduce_ndarray(A, n):
    """Drop index ``n`` from every axis of a numpy array, in one pass per array.

    STAGE 7a.  The generic path below calls ``toolkit.delete`` once per axis, so a
    square Jacobian is copied TWICE -- an ``(n-1, n)`` intermediate and then the
    ``(n-1, n-1)`` result.  Copying the four surviving blocks straight into one
    output does the same work once, measured at **2.2x to 7.4x** faster from
    n=200 to n=3200 with the allocation included.

    The allocation is included deliberately: a buffer cached across calls would be
    faster still and is not safe here, because callers hold on to what they are
    given -- the transient keeps ``J`` for the step controller's LTE solve after
    the Newton step has used it, so a second call would overwrite the first
    caller's matrix.

    Why this matters at all, given it is 0.2% of a transient at n=302: it is the
    worst-SCALING component of the step, measured at n^2.53 against assembly's
    n^1.26 and dense LU's n^1.83.  At n=20000 the old form costs 12.4 s per Newton
    iteration -- more than the LU it feeds.

    A SMALL ARRAY is one `take` instead (`_reduce_small`, speed round 11).
    """
    if type(A) is numpy.ndarray and type(n) is int:
        out = _reduce_small(A, n)
        if out is not None:
            return out
    if A.ndim == 1:
        out = numpy.empty(A.shape[0] - 1, dtype=A.dtype)
        out[:n] = A[:n]
        out[n:] = A[n + 1:]
        return out

    if A.ndim == 2 and A.shape[0] == A.shape[1]:
        ## (pattern pages from `_tran_core.PATTERN_PAGES_FROM` entries only:
        ## `_stamp_plan.PAGES_FROM`, no import below it)
        if A.size >= _stamp_plan_pages_from():
            out = _reduce_on_pattern(A, n)
            if out is not None:
                return out
        m = A.shape[0] - 1
        out = numpy.empty((m, m), dtype=A.dtype)
        out[:n, :n] = A[:n, :n]
        out[:n, n:] = A[:n, n + 1:]
        out[n:, :n] = A[n + 1:, :n]
        out[n:, n:] = A[n + 1:, n + 1:]
        return out

    ## Any other rank or a non-square 2-D array: fall through to the general path.
    return None


#: the sizes up to which a reduce (`_reduce_small`) or an insert
#: (`_insert_small`) is one indexed copy -- measured (speed round 11,
#: 2026-10-06): the four slice copies of a 7 x 7 reduce cost ~29 k
#: instructions, its `take` ~7 k, the two of a 7-vector ~11 k against ~3 k,
#: an insert ~12 k against ~3 k; a 32 x 32 still 19 k against 32 k, a
#: 64 x 64 at parity in time, a 4096-vector's `take` 5x the slices'
#: instructions
_TAKE_2D = 32
_TAKE_1D = 256
#: the cached indices, by `(rank, size, n)`
_TAKE_IDX = {}


def _reduce_small(A, n):
    """`_reduce_ndarray` of a square matrix of up to `_TAKE_2D` rows or a
    vector of up to `_TAKE_1D` entries, `n` within it: one `take` of the
    kept entries' flat indices -- an index array of the result's own shape,
    cached -- so a fresh C-contiguous array of `A`'s dtype holding the same
    entries, bit for bit; else None (the slices)."""
    shape = A.shape
    N = shape[0] if shape else 0
    if len(shape) == 2:
        if shape[1] != N or N > _TAKE_2D or not 0 <= n < N:
            return None
    elif len(shape) != 1 or N > _TAKE_1D or not 0 <= n < N:
        return None
    key = (len(shape), N, n)
    idx = _TAKE_IDX.get(key)
    if idx is None:
        keep = [k for k in range(N) if k != n]
        if len(shape) == 2:
            idx = numpy.array([i * N + j for i in keep for j in keep],
                              dtype=numpy.intp).reshape(N - 1, N - 1)
        else:
            idx = numpy.array(keep, dtype=numpy.intp)
        idx.setflags(write=False)
        _TAKE_IDX[key] = idx
    return A.take(idx)


def jacobian_structure(cir, iref):
    """The reduced Jacobian's STRUCTURAL pattern (the C stepping loop plan's
    stage 2, 2026-10-10): every position an element of `cir` can stamp --
    the full block over its node map, `G`'s and `C`'s alike (`G + a C` and
    the gmin, shunt and pseudo-transient steps' added diagonal inside it) --
    and the whole diagonal, the reference row and column taken out and the
    rest renumbered as `_reduce_ndarray` does.  `(m, rows, cols)`, sorted by
    column then row (CSC order); None where there is no reference row in
    range.  A superset of every nonzero the circuit's Jacobian can hold,
    whatever its values: a gm that is zero now is in it."""
    n = cir.n
    if not (iref is not None and 0 <= iref < n):
        return None
    ## (every element's block at once: its rows and columns concatenated)
    rc = list(cir._map_indices_2d.values())
    ## (THE BULK ELEMENTS: each bank's blocks, `_bulk`)
    from pycircuit.circuit import _bulk
    for bk, ia, ib in [*_bulk.of(cir, 'G'), *_bulk.of(cir, 'C')]:
        b_rows, b_cols, _v = _bulk.matrix_entries(bk, ia, ib)
        rc.append((b_rows, b_cols))
    flats = [numpy.arange(n, dtype=numpy.intp) * (n + 1)]
    if rc:
        rows = numpy.concatenate([numpy.asarray(a, dtype=numpy.intp) for a, _b in rc])
        cols = numpy.concatenate([numpy.asarray(b, dtype=numpy.intp) for _a, b in rc])
        flats.append(rows * n + cols)
    from pycircuit.circuit import _keys
    r, c = numpy.divmod(_keys.unique(numpy.concatenate(flats)), n)
    keep = (r != iref) & (c != iref)
    r, c = r[keep], c[keep]
    r = r - (r > iref)
    c = c - (c > iref)
    order = numpy.lexsort((r, c))
    return n - 1, r[order], c[order]



def stamped_places(cir, iref, rows, cols, methods=('G', 'C')):
    """Per entry of the reduced structural pattern `(rows, cols)`
    (`jacobian_structure`'s), whether an element of `cir` can stamp it: a
    place in the stamp plan's matrices `methods` -- G and C, a transient's;
    G alone, a DC's (`_stamp_plan._MatrixPlan`: each constant stamp's
    nonzeros, each called element's block).  The others --
    the diagonal only the ladders add to, a constant stamp's zeros -- hold
    zero in every matrix the circuit makes, which KLU's order is tried
    against (`_klu_order`).  None where the plan does not place every
    element, or cannot be made -- and, no plan read, where the circuit's
    branch rows are under `_klu_order.BRANCH_SHARE` of its unknowns below
    `_klu_order.ND_FROM` (from it a nested dissection is tried)."""
    from pycircuit.circuit import _klu_order, _stamp_plan
    n = cir.n
    if len(getattr(cir, 'branches', ())) < _klu_order.BRANCH_SHARE * n and n < _klu_order.ND_FROM:
        return None
    try:
        plan = _stamp_plan._plan_for(cir)
        flats = []
        for m in methods:
            mp = plan.methods.get(m)
            if mp is None:
                mp = plan.methods[m] = _stamp_plan._MatrixPlan(cir, m)
            if any(c[3] < 0 for c in mp.calls):
                return None
            flats.append(numpy.asarray(mp.flat, dtype=numpy.intp))
    except Exception:                                   # noqa: BLE001 -- no plan: no trial
        return None
    from pycircuit.circuit import _keys
    pos = _keys.unique(numpy.concatenate(flats))
    rows = numpy.asarray(rows, dtype=numpy.intp)
    cols = numpy.asarray(cols, dtype=numpy.intp)
    full = (rows + (rows >= iref)) * n + (cols + (cols >= iref))
    return _keys.isin(full, pos)

def remove_row_col(matrices, n, toolkit):
    result = []
    for A in matrices:
        ## The fast path is guarded on the array being a real numpy ndarray.  A
        ## symbolic toolkit hands over sympy matrices, where slicing does not mean
        ## the same thing, so those keep the generic `toolkit.delete` path -- which
        ## is also what any future array type gets until someone measures it.
        reduced = None
        if isinstance(A, numpy.ndarray) and A.dtype != object:
            reduced = _reduce_ndarray(A, n)
        elif type(A).__name__ == 'PatternMatrix':
            ## (THE PACKED LAYOUT, `_packed`: the cut as a gather -- the bytes
            ## the dense cut keeps)
            reduced = A.reduced(n)
        if reduced is None:
            reduced = A
            for axis in range(len(A.shape)):
                reduced = toolkit.delete(reduced, [n], axis=axis)
        result.append(reduced)
    return tuple(result)


def insert_row(x, n, toolkit):
    """``x`` with a zero inserted at index ``n``: the full-width vector from
    the reduced one, the inverse of `remove_row_col` on a vector.

    A numpy float64 vector is copied straight into a fresh one (speed
    round 4, stage C: `np.insert` cost 4.8 us a call, two of them per
    Newton iteration in the limiter alone, against 1 us for the three
    slices -- the same values); anything else keeps the toolkit's
    `concatenate` with a one-element array, which is what every site did.
    The inserted row is +0.0 in both forms.  A vector of up to `_TAKE_1D`
    entries is one indexed copy into zeros (`_insert_small`, speed round
    11)."""
    if type(x) is numpy.ndarray and x.ndim == 1 and x.dtype == numpy.float64:
        if type(n) is int:
            out = _insert_small(x, n)
            if out is not None:
                return out
        out = numpy.empty(x.shape[0] + 1)
        out[:n] = x[:n]
        out[n] = 0.0
        out[n + 1:] = x[n:]
        return out
    return toolkit.concatenate((x[:n], toolkit.array([0.0]), x[n:]))


def _insert_small(x, n):
    """`insert_row` of a float64 vector of up to `_TAKE_1D` entries, `n`
    within it or at its end: zeros, and `x` copied to every position but
    `n` through a cached index -- the same values, bit for bit, the
    inserted one +0.0; else None (the slices)."""
    N = x.shape[0]
    if N > _TAKE_1D or not 0 <= n <= N:
        return None
    key = (0, N, n)
    pos = _TAKE_IDX.get(key)
    if pos is None:
        pos = numpy.array([k if k < n else k + 1 for k in range(N)], dtype=numpy.intp)
        pos.setflags(write=False)
        _TAKE_IDX[key] = pos
    out = numpy.zeros(N + 1)
    out[pos] = x
    return out


class Analysis(sim.Analysis):
    parameters = [Parameter(name='analysis', desc='Analysis name', 
                            default=None),
                  Parameter(name='epar', desc='Environment parameters',
                            default=defaultepar),
                  Parameter(name='nrsolver',
                            desc='Newton-Raphson solver strategy (a NonLinearSolver '
                                 'instance, e.g. StandardNewton(), DampedNewton(), '
                                 'GminSteppingNewton(...)); default StandardNewton()',
                            default=None),
                  Parameter(name='linearsolver',
                            desc='Linear solver strategy (a LinearSolver instance, '
                                 'e.g. DenseSolver(), SuperLUSolver(), AutoSolver()); '
                                 'default AutoSolver(): the dense LAPACK path below '
                                 '250 unknowns or on a dense Jacobian, a sparse LU '
                                 'above (DenseSolver() for the dense path always)',
                            default=None),
                  Parameter(name='scaler',
                            desc='Jacobian scaling strategy (a Scaler instance, e.g. '
                                 'NoneScaler(), RowMaxScaler(), RowL2Scaler(), '
                                 'SinkhornKnoppScaler()); default NoneScaler()',
                            default=None)]

    #: the floor of KLU on the circuit's structure for the default
    #: `AutoSolver` (`linearsolver.MIN_N_FOR_STRUCTURAL_KLU`); None: its
    #: `min_n`, as every analysis but the transient
    _STRUCTURAL_KLU_MIN_N = None
    #: whether the default `AutoSolver` is asked THE SPD REDUCTION's plan
    #: (`_cholklu`: a linear grid's transient matrix on CHOLMOD) -- the
    #: transient's alone (the DC's inductors are shorts)
    _SPD_PLAN = False

    def __init__(self, cir, toolkit=None, **kvargs):
        
        self.parameters = super().parameters + self.parameters
        super().__init__(cir, **kvargs)

        if toolkit is None:
            if cir.toolkit is None:
                toolkit = numeric
            else:
                toolkit = cir.toolkit

        self.toolkit = toolkit

        epar = self.par.epar
        if epar is defaultepar:
            epar = epar.copy()
            self.par.epar = epar
            
        try:
            bypass = self.par.bypass
        except (AttributeError, KeyError):
            bypass = False

        try:
            bypasstol = self.par.bypasstol
        except (AttributeError, KeyError):
            bypasstol = None
            
        ## `bypasstol` (V): the Python devices' own bypass -- the `Diode`'s
        ## cache, a junction voltage within it of the last not evaluated again
        ## -- only where asked for by name, with `bypass`; -1.0: never.  Set,
        ## the memos and the C loops that serve a run decline (a Python
        ## device's values then depend on its history).  The compiled
        ## devices' bypass is the evaluation core's, at the analysis's own
        ## `reltol` and `vabstol` (`Transient._bypass_arm`), and needs no
        ## `bypasstol`.
        if not bypass or bypasstol is None:
            bypasstol = -1.0
        epar.bypasstol = bypasstol

        if hasattr(toolkit, 'setup_analysis'):
            toolkit.setup_analysis(epar)

        ## (a hierarchical circuit is evaluated through its flat view, the
        ## leaves on one level -- `SubCircuit._flat_view`; `circuit` the one
        ## given, which results report against)
        self.circuit = cir
        flat = getattr(cir, '_flat_view', None)
        self.cir = cir if flat is None else flat()
        self.result = None
        self.epar = epar

    def _sync_cir(self):
        """The circuit given, as the analyses evaluate it NOW: its flat view
        rebuilt where its topology changed since this analysis was made
        (`SubCircuit._flat_view`) -- unless `cir` was set to another
        circuit since, which then stands."""
        c = self.__dict__.get('circuit')
        flat = getattr(c, '_flat_view', None)
        if flat is not None and (self.cir is c or getattr(self.cir, '_flat_of', None) is c):
            self.cir = flat()

    def _get_nrsolver(self):
        from pycircuit.circuit.nrsolver import NonLinearSolver, StandardNewton
        solver = getattr(self.par, 'nrsolver', None)
        if solver is None:
            return StandardNewton()
        if not isinstance(solver, NonLinearSolver):
            raise TypeError(
                "nrsolver must be a NonLinearSolver instance (e.g. StandardNewton(), "
                "DampedNewton(), GminSteppingNewton(...)), not %r" % (solver,))
        return solver

    def _get_linearsolver(self):
        from pycircuit.circuit.linearsolver import AutoSolver, LinearSolver
        solver = getattr(self.par, 'linearsolver', None)
        if solver is None:
            ## AUTOSOLVER BY DEFAULT (Andreas, 2026-10-02): dense below 250
            ## unknowns -- exactly the old call -- and a sparse LU above it
            ## on a sparse Jacobian, 1.2-1.6x a transient from ~400 unknowns
            ## (see `linearsolver.MIN_N_FOR_SPARSE`); those circuits' last
            ## bits move.  Until then `DenseSolver`, so that no result moved
            ## unasked.  ONE PER ANALYSIS: it decides dense or sparse on the
            ## first matrix and keeps the decision, and a fresh one per call
            ## would measure the fill again on every solve.
            ## History: `doc/pss_log_260902.md`, 2026-10-02.
            solver = self.__dict__.get('_default_linearsolver')
            if solver is None:
                ## (the circuit's structural pattern, asked for when the first
                ## sparse matrix arrives: a sparse run factors on it with KLU
                ## -- Andreas's decision, 2026-10-10; `AutoSolver`.  The
                ## analysis held WEAKLY: it holds the solver, and a closure
                ## over it would make a cycle -- a solved analysis then waits
                ## for the collector instead of going with its last reference)
                ref = weakref.ref(self)

                def structure():
                    a = ref()
                    return None if a is None else jacobian_structure(
                        a.cir, getattr(a, 'irefnode', None))

                def stamped(rows, cols):
                    a = ref()
                    return None if a is None else stamped_places(
                        a.cir, getattr(a, 'irefnode', None), rows, cols)
                def spd_plan():
                    a = ref()
                    if a is None:
                        return 'gone'
                    from pycircuit.circuit import _cholklu
                    return _cholklu.plan(a.cir, getattr(a, 'irefnode', None))
                solver = self._default_linearsolver = AutoSolver(
                    structure=structure, structural_min_n=self._STRUCTURAL_KLU_MIN_N,
                    stamped=stamped, spd_plan=spd_plan if self._SPD_PLAN else None)
            return solver
        if not isinstance(solver, LinearSolver):
            raise TypeError(
                "linearsolver must be a LinearSolver instance (e.g. DenseSolver(), "
                "SuperLUSolver(), AutoSolver()), not %r" % (solver,))
        return solver

    def _get_scaler(self):
        from pycircuit.circuit.scaler import Scaler, NoneScaler
        scaler = getattr(self.par, 'scaler', None)
        if scaler is None:
            return NoneScaler()
        if not isinstance(scaler, Scaler):
            raise TypeError(
                "scaler must be a Scaler instance (e.g. NoneScaler(), RowMaxScaler(), "
                "RowL2Scaler(), SinkhornKnoppScaler()), not %r" % (scaler,))
        return scaler

def newton_tolerance_vectors(n_nodes, n_branches, iabstol, vabstol, toolkit):
    """The Newton absolute tolerances, per unknown, in BOTH flavours.

    Returns ``(abstol, xtol)``:

    * ``abstol`` tests the RESIDUAL ``f``.  A node row of the residual is a
      current and a branch row is a voltage, hence `iabstol` on nodes and
      `vabstol` on branches.
    * ``xtol`` tests an INCREMENT ``dx``.  An increment on a node is a
      voltage and on a branch is a current, so the two vectors are
      transposed with respect to each other.

    ⚠ Getting the flavours backwards is invisible until someone changes one
    of them, because `iabstol` and `vabstol` SHARED the default 1e-12 (until
    2026-09-19, when `vabstol` became 1e-6 and a swap became visible) -- the
    same class of error the LTE tolerances were separated for.  That is why
    this lives in one place: `Transient`, `JAXTransient` and `PSS` all
    describe these three Parameters to the user with the same words, so
    they had better mean the same thing, and three transcriptions of one
    rule is how they stop meaning it.
    """
    ones_n = toolkit.ones(n_nodes)
    ones_b = toolkit.ones(n_branches)
    abstol = toolkit.concatenate((iabstol * ones_n, vabstol * ones_b))
    xtol = toolkit.concatenate((vabstol * ones_n, iabstol * ones_b))
    return abstol, xtol


def fsolve(f, x0, args=(), full_output=False, maxiter=200,
           xtol=1e-6, reltol=1e-4, abstol=1e-12, toolkit='Numeric', limiter=None,
           line_search=False, floor_detect=False, stall_window=None):
    """Solve a multidimensional non-linear equation with Newton-Raphson's method

    In each iteration the linear system

    M{J(x_n)(x_{n+1}-x_n) + F(xn) = 0

    is solved and a new value for x is obtained x_{n+1}

    ``line_search`` backtracks when the full Newton step does not reduce
    ``||F||``.  Off by default, so every existing caller keeps taking the
    full step.

    ⚠ IT CANNOT CHANGE A SOLVE THAT WAS ALREADY WORKING.  The full step is
    tried FIRST and accepted whenever it improves the residual, which is the
    common case; the halving only runs where the undamped iteration would
    have moved uphill -- and moving uphill is not a step a converging solve
    takes.  What it costs is one extra residual evaluation per rejected
    trial, which for a shooting analysis is a whole traversal, so the budget
    is deliberately small.
    """

    ## Bounded on purpose: each trial costs a residual, and for a shooting
    ## caller that is a full pass over the period.  Four halvings reach
    ## 1/16 of the Newton step, and a direction that is still uphill there
    ## is not one more halving away from being useful.
    _LS_MAX_HALVINGS = 4
    
    converged = False
    ier = 2
    cached = None
    ## ⚠⚠ AN UNIMPROVABLE STEP IS COMMITTED ANYWAY, AND USED TO LEAVE NO TRACE.
    ## When the halvings below all fail to reduce `||F||`, the loop still takes
    ## `x0 + step*xdiff` -- there is no other candidate -- and the convergence
    ## test then scores `F` at the PREVIOUS point, not at the trial.  A solve
    ## whose direction is uphill therefore drifts silently: measured on a
    ## weakly limited LC oscillator (second multiplier 0.99, peer-reported and
    ## reproduced here), trapezoidal's free-period residual RISES with budget,
    ## 6.765e-07 at 25 iterations to 9.011e-07 at 200, with nothing said.
    ##
    ## Counted here rather than acted on: refusing the step would be worse.
    ## A case measured on the reporter's own fixture climbs for ~90 iterations
    ## and THEN descends geometrically to converge by 200, so stopping at the
    ## first unimprovable step would turn a slow success into a failure.  The
    ## count goes out through `infodict` (which every caller in this tree
    ## discards today) so a diagnosis can say what happened; the iteration
    ## itself is bit-for-bit what it was.
    ls_unimproved = 0
    ## ⚠⚠ A SOLVE THAT HAS STOPPED MOVING AND STILL FAILS ITS STEP TEST
    ## (2026-09-19, `floor_detect`).  ⚠ COUNTED, NOT ACTED ON -- like
    ## `ls_unimproved` above, and for a reason that was MEASURED: the first
    ## version of this DECLARED SUCCESS on the signature below, and the suite
    ## refused it twice.
    ##
    ## The signature: the residual test has held for three consecutive
    ## iterations while the step, in units of its tolerance, did NOT contract
    ## (a linearly converging Newton contracts every time).  Two different things
    ## produce it, and the iteration cannot tell them apart -- both are rounding
    ## amplified by the conditioning of `J`:
    ##   * THE ARITHMETIC FLOOR.  A PLL shooting solve reached its solution in
    ##     two iterations (|F| 7e-13) and never moved again, while the step of
    ##     ONE unknown -- a unit sine sampled at its zero crossing, so
    ##     `reltol*|x|` vanishes and only `xtol = 1e-12` is left -- stayed RANDOM
    ##     at 4e-12 .. 1e-09: the rounding of a 1024-step traversal carrying an
    ##     unknown of 3.2e7 (one ulp = 3.7e-09).  142 s and "not converged", for
    ##     an answer `vabstol = 1e-9` delivers in 5.7 s digit for digit.
    ##   * A SINGULAR JACOBIAN.  With a marginal mode (multiplier 1 + 2e-11)
    ##     `I - M` is singular, EVERY point of a manifold satisfies the residual,
    ##     and the step wanders along the null direction.  There is no unique
    ##     solution, and "not converged" is the designed, honest answer.
    ## So the iteration is bit for bit what it was and the signature goes out
    ## through `infodict['step_floor']`; the caller uses it to say WHY a failed
    ## solve failed.  (Modelling the floor instead -- `eps * I_scale` through
    ## `J^-1` -- named the right unknown and under-stated the noise 18x.)
    _floor_q = []
    step_floor = None
    ## ⚠ `stall_window` (2026-09-26): stop when the best `||F||` of the last
    ## `stall_window` iterations is not half the best before them -- a
    ## converging Newton halves its residual far faster.  Off by default;
    ## `PSS` passes it for a free-period attempt it can FALL BACK from (an
    ## 'auto' closing column), whose wandering ran to `maxiterations`
    ## (116 .. 263 s at 300) before the fallback.
    _norms = []
    stalled = False
    for i in range(maxiter):
        if cached is None:
            F, J = f(x0, *args) # TODO: Make sure J is never 0, e.g. by gmin (stepping)
        else:
            F, J = cached
        if stall_window:
            _norms.append(float(toolkit.sqrt(toolkit.sum(F * F))))
            if (len(_norms) > stall_window
                    and min(_norms[-stall_window:])
                    > 0.5 * min(_norms[:-stall_window])):
                stalled = True
                break
        xdiff = toolkit.linearsolver(J, -F)# TODO: Limit xdiff to improve convergence

        x = x0 + xdiff
        cached = None

        if line_search:
            ## ⚠ THE FULL STEP IS TRIED FIRST AND KEPT IF IT IMPROVES, so a
            ## converging solve takes the same steps as the undamped one.
            ##
            ## ⚠ AND THE TRIAL EVALUATION IS CARRIED FORWARD, which is what
            ## makes it affordable.  Evaluating `F` at the trial point and
            ## then letting the NEXT iteration evaluate it again at the same
            ## point doubles the cost of every converging solve -- measured,
            ## 10 -> 20 residual evaluations on a Q=20 resonator, and for a
            ## shooting caller each of those is a full pass over the period.
            ## Cached, the common case costs exactly what the undamped loop
            ## costs and only a REJECTED trial is extra.
            F0 = float(toolkit.sqrt(toolkit.sum(F * F)))
            step = 1.0
            ## ⚠ A TRIAL THAT CANNOT BE EVALUATED IS UPHILL, not the end of
            ## the solve (2026-09-26).  A shooting residual evaluates by
            ## stepping a transient, and a trial state far from the orbit can
            ## make one of its steps diverge: that used to abort the whole
            ## solve from a trial the halving would have pulled back.  Now it
            ## halves; only when no trial in the budget evaluates is the error
            ## raised, as before.  A solve that never met such a trial is
            ## bit-for-bit what it was.
            failure = []

            def trial(xt):
                try:
                    return f(xt, *args)
                except NoConvergenceError as exc:
                    failure[:] = [exc]
                    return None, None
            Ft, Jt = trial(x)
            improved = False
            ## ⚠ A FULL STEP THAT SETTLES IS NOT HALVED (2026-10-23): one
            ## that passes the step test, to a point whose OWN residual
            ## passes the residual test.  At the solution a trial's residual
            ## is rounding, and rounding need not fall: on a Howland
            ## testbench's two-tone PSS it reached 1e-14 in one step, the
            ## next full step (6e-15) did not lower it, and four halvings
            ## were four more traversals of the period, for a verdict a
            ## halved step cannot change (it passes the step test whenever
            ## the full one does) -- Radau's PSS 42.7 -> 20 s.  ⚠ THE TRIAL
            ## IS STILL EVALUATED: the convergence test below judges the
            ## step and the PREVIOUS point's residual, and only the trial
            ## sees the point returned.  On a period map with a jump (a
            ## state reset on a grid point) a 3e-10 step crossed it to a
            ## residual of 8e-3; that trial does not settle, and is halved.
            def settles(Ft, x=x, x0=x0, xdiff=xdiff, J=J):
                return (toolkit.alltrue(
                    abs(xdiff) < reltol * toolkit.maximum(abs(x), abs(x0)) + xtol)
                    and toolkit.alltrue(
                        abs(Ft) < reltol * (toolkit.dot(abs(J), abs(x)) + abs(Ft)) + abstol))
            for _k in range(_LS_MAX_HALVINGS):
                if Ft is not None and (
                        float(toolkit.sqrt(toolkit.sum(Ft * Ft))) < F0
                        or (step == 1.0 and limiter is None and settles(Ft))):
                    improved = True
                    break
                step *= 0.5
                x = x0 + step * xdiff
                Ft, Jt = trial(x)
            else:
                ## the budget ran out; the last trial is still the candidate
                improved = (Ft is not None and
                            float(toolkit.sqrt(toolkit.sum(Ft * Ft))) < F0)
            if Ft is None:
                raise failure[0]
            if not improved:
                ls_unimproved += 1
            xdiff = x - x0          # the step actually taken, for conv_x
            cached = (Ft, Jt)

        if limiter is not None:
            x = limiter(x, x0)
            cached = None           # `x` moved after the trial evaluation

        # KCL Scale: Upper bound of absolute branch currents/voltages
        I_scale = toolkit.dot(abs(J), abs(x)) + abs(F)

        conv_x = toolkit.alltrue(abs(xdiff) < reltol * toolkit.maximum(abs(x), abs(x0)) + xtol)
        conv_f = toolkit.alltrue(abs(F) < reltol * I_scale + abstol)

        if conv_x and conv_f:
            ier = 1
            mesg = "Success"
            break
        if floor_detect:
            if conv_f:
                import numpy as _np
                _tolx = _np.asarray(
                    reltol * toolkit.maximum(abs(x), abs(x0)) + xtol, dtype=float)
                _dx = _np.abs(_np.asarray(xdiff, dtype=float))
                _k = int(_np.argmax(_dx / _tolx))
                _floor_q.append((float(_dx[_k] / _tolx[_k]), _k,
                                 float(_dx[_k]), float(_tolx[_k])))
            else:
                _floor_q = []
            if len(_floor_q) >= 3 and any(
                    _floor_q[-j_][0] >= _floor_q[-j_ - 1][0] for j_ in (1, 2)):
                _w = max(_floor_q[-3:])
                if step_floor is None:
                    step_floor = dict(since=i + 1 - len(_floor_q))
                step_floor.update(index=_w[1], step=_w[2], tol=_w[3],
                                  ratio=_w[0])
            elif not _floor_q:
                step_floor = None
        x0 = x

    if ier == 2:
        mesg = ("Stalled: ||F|| did not halve in %d iterations" % stall_window
                if stalled else "No convergence. xerror = "+str(xdiff))
    
    ## `ls_unimproved`: iterations whose step the line search could not make
    ## better than the point it started from.  Zero on every solve that is
    ## converging normally; non-zero is the signature of a step that is uphill
    ## against the TRUE derivative, which halving cannot cure.  Reported rather
    ## than acted on -- see the note at its declaration.
    infodict = {'ls_unimproved': ls_unimproved, 'step_floor': step_floor,
                'stalled': stalled}
    if full_output:
        return x, infodict, ier, mesg
    else:
        return x


if __name__ == "__main__":
    import doctest
    doctest.testmod()
