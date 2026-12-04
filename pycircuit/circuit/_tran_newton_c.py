"""THE NEWTON SOLVE IN C: a multistep step's Newton -- `_StepNewton._newton`
with `nrsolver.StandardNewton` or `ChordNewton` -- and the converged point's
`jacobian_only`, made in ONE C call (`csrc/newton.c`), bit for bit; pinned
against the Python in `tests/test_pinned_pairs.py`.  Called from
`Transient._solve_timestep` (`solve`); the C stepping loop (`_tran_loop_c`)
drives the same struct.

OWNS.  On the transient: `_newton_c` (its `_Ctx` record: the struct and
buffers, the LAPACK and BLAS addresses, the walk's and KLU's bindings, the
stamped parameter reads `par_rec`, the served mark `served`) and
`_newton_c_no` (a kept decline, `(stamp plan, _paths key)`: a property of
the circuit, `_KEPT`, answered at once while the circuit's dict holds that
plan).  On the circuit's limiter walk (`_hdl_climit._walk_for`): the tables
`limit_walk`'s setup fills (`F`, `PR`, `mirror`), and on each limiting
element its pack `_hdl_cp` where it has none.  On the `StructuralKLU` it
solves with: the full Newton's `refactors`, and the chord's numeric
`_chord` with its counts (`chord_in`, `chord_out`: newton.h's THE CHORD'S
NUMERIC).  `_paths`: `newton_c:<why>` a decline,
`newton_c:bail:<why>` a hand-back, `newton_c:maxiter` the iteration limit
raised from the C, and on a serve `newton_c:served`,
`newton_c:iterations`, `newton_c:jfold`, `newton_c:j_unread`,
`newton_c:sparse`, `newton_c:lte_seed`, `newton_c:first_numeric` -- with the Python's own
`chord:chosen` where the Python would count it.  Switch: `PYCIRCUIT_NEWTON_C=0` (`ENABLED`, read on every
call), and the evaluate core's (`PYCIRCUIT_TRAN_CORE`, `_tran_core.CORE`);
`STATUS` says why the path is off where it is.

ONE CALL.  Per iteration: the evaluate core's own C (`_tran_core.CORE_C`,
through its struct pointer); the reduced `J`, written column-major as
numpy's solve copies it, and `-F`; the LU -- numpy's own `scipy_dgesv_64_`
for the plain Newton, SciPy's `scipy_dgetrf_`/`scipy_dgetrs_` for the dense
chord (SciPy's OpenBLAS, as the Python's chord factors), KLU on the run's
own symbolic analysis for the sparse chord (`_klu_bind`); `x + dx`; the
limiter walk's own driver (`_hdl_climit._WALK_C`) and `dx = x_next - x`
re-taken where a limiter exists; the convergence test in `nrsolver`'s order
(`|J||x|` through numpy's own `scipy_cblas_dgemv64_`) and the chord's
shrink test.  Then, in the same call, the converged point's evaluation:
`jacobian_only`'s G, C and q -- C and q alone where nothing reads the
step's Jacobian (`want_j` False: a fixed multistep run) or where the error
test takes the sparse chord's own numeric (`Transient.lte_jacobian`:
newton.h's `lte_seed`; the serve hands it on as `_lte_fac`, as `_newton`
does).

TRANSACTIONAL.  Nothing is written on the transient or the devices before
the C has converged; anything unusual -- a LAPACK info, a non-finite value,
the walk stopping, a chord break -- rolls back the attempt's one trace (the
step's source-memo entry and its counts), and `_newton` repeats the same
arithmetic from the same seed: the same answer, exception, warning and
statistics.  The full Newton's iteration limit is served:
StandardNewton's exception from the C's last iteration (`_maxiter`), the
trace kept -- what the repeat would raise and leave, as the DC's C
(`_dc_newton_c`) raises it -- unless a damped retry or the rescue is armed.

THE SERVED MARK.  `_newton_c.served` is the watch counter at a call this
path served (with no branch confirmation re-solving after it), None after
any other outcome: the C stepping loop enters only while it equals the
counter now.

DECLINES, before anything is touched (`_paths.no`, `newton_c:<why>`): the
switch (`off`) or the evaluate core's (`core`); no build or no OpenBLAS
(`driver`); a piece of the chain the C stands in for patched or subclassed
(`patched`, `class`: `_chain`); a toolkit that is not numeric (`toolkit`);
an instance shadow of the circuit's passes or of the transient's machinery
(`shadow_cir`, `shadow_tr`); a `provided_function` (`pf`); no step source
memo (`umemo`); a stateful limiter (`stateful`); the continuation rescue or
a caller's solver or scaler (`solver`); a linear solver that is not
`AutoSolver`'s dense or `StructuralKLU` choice (`linsolver`), a KLU not
analysed yet or whose pattern does not hold the core's (`klu`); a circuit the core cannot
serve (`unservable`); a reference row out of range (`iref`); a seed that is
not one finite float64 vector of the circuit's size (`x`); an integrator
outside the core's enum (`formula`); a history row of the wrong shape
(`history`); a limiting element that is not its C kernel (`limit`; kept
where its class has no C limiter at all); the core's readiness (`ready`:
`_Core.probe`, counted once, by the path that follows); a source pass that
raises or gives no float64 vector of the circuit's size (`u`: the
attempt's trace undone).  Between two iterations only the C runs, so
readiness checked once a solve holds for every iteration.  Between two
SOLVES the walk's readiness, the core's and the parameter reads (the solver
options, the linear solver, the tolerances) hold as stamped (`_watch`):
unchecked while no dict they read has changed, what no dict watcher sees
compared on every call.

THE BRANCH CHECK follows as in `_newton`; its screen finds `C` at the
converged point in `_C_cache`.  Where it fires, the confirmation's
speculative solves overwrite the step's state, and `jacobian_only` runs
again after it, as in the Python.

History: `doc/transient_history.md`, `_tran_newton_c.py`.
"""
import operator
import os
from itertools import repeat

import numpy as np

from pycircuit.circuit import _cbuild, _packed, _paths

_PC = _paths.COUNTS
_no = _paths.no

ENABLED = os.environ.get('PYCIRCUIT_NEWTON_C', '1') != '0'
#: the chord's fallback in C (newton.h's THE CHORD'S FALLBACK): a chord that
#: breaks or meets its limit runs the full Newton from its seed there, as
#: `ChordNewton.solve_system` does -- not under a device bypass, where
#: `_C_lookup` serves no cached C (`_load` sets `fb_on`); env
#: `PYCIRCUIT_CHORD_FALLBACK_C=0` hands such a step back
FALLBACK = os.environ.get('PYCIRCUIT_CHORD_FALLBACK_C', '1') != '0'
#: THE PACKED SETS (newton.h): from `SETS_FROM` unknowns a record whose solve
#: is the StructuralKLU on the core's pattern holds its C, Geq and J sets on
#: the pattern, npat values each (`_set_sets`) -- n x n sets, resident whole
#: under huge pages however few entries are written, no more; its write-backs
#: n x n on pattern pages (`_scatter`).  Above the branch certificate's sizes
#: (`BRANCH_CERT_MAX_N`): branch.c's packed screen holds no certificate.  Env
#: `PYCIRCUIT_PACKED_SETS=0` keeps them n x n
SETS = os.environ.get('PYCIRCUIT_PACKED_SETS', '1') != '0'
SETS_FROM = 1024
#: (the record's sets: the first evaluation's, the iterations', the cached C,
#: the fold's)
_SETS = ('J0', 'J', 'C0', 'Geq0', 'C', 'Geq', 'cC', 'Cj', 'Geqj', 'Jj')
STATUS = 'not loaded'

NEWTON_C = _cbuild.csrc('newton.c')
NEWTON_CDEF = _cbuild.csrc('pcx_klu.h') + _cbuild.csrc('newton.h')

#: newton.h's named codes: the C's results (`NEWTON_CONVERGED`, the bails
#: `NEWTON_BAIL_<WHY>`)
_CODES = _cbuild.constants(NEWTON_CDEF)
#: {code: why} of the C's bails: why it handed the solve back
BAIL = _cbuild.bails(_CODES, 'NEWTON_BAIL_')
#: the counts the step's source pass makes (`_source_at`, `cir.u`; the
#: source plan's own, `_stamp_plan._SK`, are added at `_mods`): the
#: attempt's one trace, rolled back with the memo entry when it bails
_U_KEYS = ('umemo:hit', 'umemo:miss', 'umemo:unhashable', 'u:called')

_driver = None
#: the modules and names `solve` reads (`_mods`; `_tran_radau_c` and
#: `_tran_radau_tc` read them too) and the chain it checks (`_chain`),
#: each filled once
_MOD = {}
#: a parameter not stored (`_ParRec.bp_obj`)
_ABSENT = object()
_GETDICT = operator.attrgetter('__dict__')
#: float64 (an exact array's dtype is this object: `is`, then `==`)
_F64 = np.dtype(np.float64)
#: the codes the core and the units share (pcx_abi.h)
_ABI = _cbuild.constants(_cbuild.csrc('pcx_abi.h'))
#: the core's want bit for "these matrices are zero off the pattern"
_WANT_PATTERN = _ABI['PCX_WANT_PATTERN']
#: the passes evaluated at the converged point (`fold_j`): `G` and `C` where an
#: attempt reads the step's Jacobian, `C` alone where none does
FOLD_J = _ABI['PCX_PASS_G'] | _ABI['PCX_PASS_C']
FOLD_C = _ABI['PCX_PASS_C']
_GETPACK = operator.methodcaller('get', '_hdl_cp')
#: the declines that are a property of the circuit: kept with its stamp
#: plan, so the next step declines at its first check
_KEPT = ('unservable', 'stateful', 'limit')


def driver():
    """`(ffi, cfn, LAPACK addresses)` once loaded, or None (`STATUS`)."""
    global _driver, STATUS
    if _driver is None:
        _driver = False
        try:
            ## (scipy's OpenBLAS by name -- the chord's, scipy not imported)
            npl, spl = _cbuild.openblas(np), _cbuild.openblas('scipy')
            if npl is None or spl is None:
                STATUS = "off (numpy's or SciPy's own OpenBLAS not found)"
                return None
            addr = _cbuild.address
            lapack = {'dgesv': addr(npl.scipy_dgesv_64_),
                      'dgemv': addr(npl.scipy_cblas_dgemv64_),
                      ## (the rounding floor's: np.dot of two vectors)
                      'ddot': addr(npl.scipy_cblas_ddot64_),
                      ## (the early abort's back-substitution on dgesv's LU)
                      'dgetrs64': addr(npl.scipy_dgetrs_64_),
                      'dgetrf': addr(spl.scipy_dgetrf_), 'dgetrs': addr(spl.scipy_dgetrs_)}
        except (ImportError, OSError, AttributeError) as e:
            STATUS = f'off ({e})'
            return None
        try:
            ffi, cfn, _key, _cold, _secs = _cbuild.load_unit(NEWTON_C, NEWTON_CDEF, 'pcx_newton')
        except (_cbuild.CompileError, OSError) as e:
            STATUS = f'off ({e})'
            return None
        _driver = (ffi, cfn, lapack)
        STATUS = 'c'
    return _driver or None


def _chain():
    """The machinery `solve` stands in for, as defined -- the transient's
    class and its Newton methods, `nrsolver`'s two loops, the chord's
    settled test and the rounding floor's two helpers, the reference-row
    helpers `_newton` calls, the evaluate core's Python entry -- read once a
    call finds every piece its module's own (`_paths.genuine`); None: not
    yet.  A call then compares what the Python path would call now."""
    if 'chain' not in _MOD:
        from pycircuit.circuit import _tran_core, _tran_newton, nrsolver
        from pycircuit.circuit.transient import Transient as T
        TN, AN = 'pycircuit.circuit._tran_newton', 'pycircuit.circuit.analysis'
        own = ((T, 'Transient', 'pycircuit.circuit.transient'),
               (T._newton, '_StepNewton._newton', TN),
               (T._newton_limiter, '_StepNewton._newton_limiter', TN),
               (T._residual_and_jacobian, '_CompanionModel._residual_and_jacobian',
                'pycircuit.circuit._tran_companion'),
               (T._get_nrsolver, 'Analysis._get_nrsolver', AN),
               (T._get_scaler, 'Analysis._get_scaler', AN),
               (_tran_newton.refnode_removed, 'refnode_removed', 'pycircuit.circuit.dcanalysis'),
               (_tran_newton.remove_row_col, 'remove_row_col', AN),
               (nrsolver.StandardNewton.solve_system, 'StandardNewton.solve_system',
                'pycircuit.circuit.nrsolver'),
               (nrsolver.ChordNewton.solve_system, 'ChordNewton.solve_system',
                'pycircuit.circuit.nrsolver'),
               (nrsolver._chord_settled, '_chord_settled', 'pycircuit.circuit.nrsolver'),
               (_tran_core.evaluate, 'evaluate', 'pycircuit.circuit._tran_core'),
               (nrsolver._step_size, '_step_size', 'pycircuit.circuit.nrsolver'),
               (nrsolver._within_rounding, '_within_rounding', 'pycircuit.circuit.nrsolver'))
        if not all(_paths.genuine(*o) for o in own):
            return None
        _MOD['chain'] = tuple(o for o, _q, _m in own)
        _MOD['chain_mods'] = (_tran_newton, nrsolver.StandardNewton, nrsolver.ChordNewton,
                              _tran_core, nrsolver)
    return _MOD['chain']


def _mods():
    """The modules and names `solve` reads, imported once (a function-level
    `from pycircuit.circuit import ...` runs importlib's `_handle_fromlist`
    on every call)."""
    if not _MOD:
        from pycircuit.circuit import (
            _hdl_climit,
            _limiting,
            _stamp_plan,
            _tran_companion,
            _tran_core,
            _tran_lte_c,
            _watch,
        )
        from pycircuit.circuit.integrator import EulerIntegrator
        from pycircuit.circuit._lte_kernels import bdf2_alphas
        from pycircuit.circuit._tran_newton import LTE_SEED_ITERS, _Factored
        from pycircuit.circuit.dcanalysis import refnode_removed
        from pycircuit.circuit.linearsolver import AutoSolver, StructuralKLU
        from pycircuit.circuit.toolkit import NumericToolkit
        _MOD.update(climit=_hdl_climit, limiting=_limiting, companion=_tran_companion, watch=_watch,
                    plan_for=_stamp_plan._plan_for,
                    core=_tran_core, bdf2_alphas=bdf2_alphas,
                    refnode_removed=refnode_removed, AutoSolver=AutoSolver,
                    StructuralKLU=StructuralKLU,
                    NumericToolkit=NumericToolkit,
                    lte_c=_tran_lte_c, Euler=EulerIntegrator,
                    lte_seed=LTE_SEED_ITERS, Factored=_Factored,
                    u_keys=_U_KEYS + tuple(_stamp_plan._SK['u'].values())
                    + tuple(_stamp_plan._SD.values()))
    return _MOD


class _Ctx:
    """One transient's struct (`s`, a `newton_t`) and buffers (`buf`) for
    one core, size and reference row, set once: a solve copies its inputs
    in and its state out.  The struct's other pointers: the core's struct
    and entry, the LAPACK and BLAS addresses, the walk's tables
    (`_walk_ready`), KLU's arrays and objects (`_klu_bind`), and the cached
    `C` read where it stands from `_cbuild.INPLACE_MIN_ENTRIES` entries
    (`cC_inplace`; else copied into `cC_buf`).  Held as `tr._newton_c`; the
    C loop (`_tran_loop_c`) points its struct at `s` and reads `core`, `klu`
    and `served`; `_tran_radau_c` and `_tran_radau_tc` call `_walk_ready`
    with records of their own whose walk fields are named as here."""

    __slots__ = (
        'buf',
        'cC_buf',
        'cC_inplace',
        'core',
        'ffi',
        'ipiv32',
        'ipiv64',
        'iref',
        'keep',
        'klu',
        'klu_keep',
        'klu_sym',
        'mats',
        'n',
        'par_arms',
        'par_held',
        'par_rec',
        'pk',
        's',
        'served',
        'tol',
        'walk',
        'walk_arms',
        'walk_dicts',
        'walk_els',
        'walk_held',
        'walk_kern',
        'walk_ok',
        'walk_packs',
        'walk_stamp',
        'walk_watch',
    )

    def __init__(self, core, n, iref, ffi, cfn_core, cffi_core, lapack):
        from pycircuit.circuit.nrsolver import FLOOR_ROWS
        m = n - 1
        self.core, self.n, self.iref, self.ffi = core, n, iref, ffi
        self.s = s = ffi.new('newton_t *')
        self.buf = buf = _buffers(core, n)
        self.ipiv64 = np.empty(max(m, 1), dtype=np.int64)
        self.ipiv32 = np.empty(max(m, 1), dtype=np.int32)
        fb = ffi.from_buffer
        self.keep, self.mats = [], {}
        for k, arr in buf.items():
            h = fb('double *', arr)
            if k in _SETS:
                ## (the sets' handles apart: `_set_sets` replaces them)
                self.mats[k] = h
            else:
                self.keep.append(h)
            setattr(s, k, h)
        ## (the cached C's own buffer, where it is copied: below
        ## `_cbuild.INPLACE_MIN_ENTRIES`, or not C-contiguous)
        self.cC_buf = s.cC
        self.cC_inplace = not core.packed and n * n >= _cbuild.INPLACE_MIN_ENTRIES
        s.sets = s.packed = int(core.packed)
        self.pk = None
        ## (THE VECTOR PASSES ON THE POOL, newton.h: the threads the core's are,
        ## kept by `set_threads`, and pool.c's pool -- the iteration's passes over
        ## the vectors split from newton.c's minimum, every byte as one thread
        ## makes it)
        from pycircuit.circuit import _tran_core
        _tran_core._threaded(s)
        s.pool_fn = ffi.cast('void *', _tran_core.pool_address())
        self.keep.append(fb('int64_t *', self.ipiv64))
        s.ipiv64 = self.keep[-1]
        self.keep.append(fb('int *', self.ipiv32))
        s.ipiv32 = self.keep[-1]
        floor = (np.empty(max(m, 1), dtype=np.int64), np.empty(max(m, 1), dtype=np.int64))
        self.keep += [*floor, fb('int64_t *', floor[0]), fb('int64_t *', floor[1])]
        s.ipivf, s.ffail = self.keep[-2:]
        s.floor_rows = FLOOR_ROWS
        for k in ('dgesv', 'dgetrf', 'dgetrs', 'dgemv', 'dgetrs64', 'ddot'):
            setattr(s, k, ffi.cast('void *', lapack[k]))
        s.core = ffi.cast('void *', int(cffi_core.cast('uintptr_t', core.cs)))
        s.core_fn = ffi.cast('void *', int(cffi_core.cast('uintptr_t', cfn_core)))
        s.n, s.iref = n, iref
        s.pattern = _WANT_PATTERN if core.npat else 0
        s.walk_fn = ffi.NULL
        s.wn = 0
        s.klu_sym = ffi.NULL
        self.klu = self.klu_sym = None
        self.klu_keep = ()
        self.tol = None
        self.walk = self.walk_ok = None
        self.walk_els = self.walk_dicts = self.walk_packs = self.walk_kern = ()
        self.walk_stamp, self.walk_arms, self.walk_held = -1, 0, 0
        self.walk_watch = ()
        self.par_rec, self.par_arms, self.par_held = None, 0, 0
        ## (the watch counter at this record's last serve, None after any
        ## other outcome: the stepping loop in C enters only on a serve
        ## nothing watched has moved since -- `_tran_loop_c`)
        self.served = None


def _buffers(core, n):
    """The record's buffers (newton.h).  The n x n ones start at zero: where
    the core writes only the circuit's pattern -- `s.pattern` -- the entries
    off it stay so; on pattern pages, resident only where written
    (`_tran_core.pattern_zeros`).  On THE PACKED LAYOUT the sets npat each
    from the start and no dense buffer (newton.h)."""
    from pycircuit.circuit import _tran_core
    from pycircuit.circuit.nrsolver import FLOOR_ROWS
    m, nn, E = n - 1, (n, n), np.empty

    def Z(shape):
        if core.packed:
            return np.zeros(core.npat if shape == nn else 1)
        return _tran_core.pattern_zeros(int(np.prod(shape))).reshape(shape)

    def D(size):
        return E(1) if core.packed else E(size)
    return {
        'xf': E(n), 'xnf': E(n), 'x0f': E(n), 'A': D(m * m), 'absJ': Z(m * m),
        'b': E(m), 'Fr': E(m), 'x': E(m), 'xn': E(m), 'xd': E(m), 'ax': E(m), 'Is': E(m),
        'F0': E(n), 'F': E(n), 'J0': Z(nn), 'J': Z(nn),
        'C0': Z(nn), 'q0': E(n), 'iq0': E(n), 'Geq0': Z(nn),
        'C': Z(nn), 'q': E(n), 'iq': E(n), 'Geq': Z(nn),
        'q1': E(n), 'q2': E(n), 'iq1': E(n), 'u': E(n),
        'abstol': E(m), 'xtol': E(m), 'xseed': E(n), 'cx': E(n), 'cC': Z(nn),
        'xc': E(n), 'Cj': Z(nn), 'qj': E(n), 'iqj': E(n), 'Geqj': Z(nn), 'Jj': Z(nn),
        ## (the rounding floor's, `nrsolver.FLOOR_ROWS` as the record is made)
        'Tf': D(m * m), 'Ef': E(m * FLOOR_ROWS), 'af': E(m), 'Isf': E(m),
    }


def _set_sets(rec, on):
    """THE PACKED SETS (newton.h): the record's C, Geq and J sets npat values
    each where `on` -- the core's pattern's order -- n x n where not: fresh
    zeros, each pointed at by its field, where the record holds the other
    (every one is written before it is read: a call's evaluations and fold,
    the cached C by `_load`); the cached C then copied, never read where it
    stands."""
    if bool(rec.s.sets) == on:
        return
    n, s, fb = rec.n, rec.s, rec.ffi.from_buffer
    for k in _SETS:
        a = np.zeros(rec.core.npat) if on else _MOD['core'].pattern_zeros(n * n).reshape(n, n)
        rec.buf[k] = a
        rec.mats[k] = h = fb('double *', a)
        setattr(s, k, h)
    rec.cC_buf = s.cC
    rec.cC_inplace = not on and n * n >= _cbuild.INPLACE_MIN_ENTRIES
    s.sets = int(on)


def _scatter(p, pat, n):
    """The n x n matrix of the packed set `p` (the pattern's values, zero
    off it), on pattern pages with the pattern kept (`_tran_core.
    pattern_pages`: `pattern_of` names it, as it names the passes'): the
    Python's state as the n x n record leaves it."""
    out = _MOD['core'].pattern_pages(n, pat)
    out.reshape(-1)[pat] = p
    return out


def _back(rec, name, pat):
    """A set of the converged point as the Python holds it: n x n (copied),
    on pattern pages (the packed sets: `_scatter`), or on THE PACKED
    LAYOUT a PatternMatrix on the plan's pattern (`_tran_core.
    packed_order`: the core's values in its order)."""
    p = rec.buf[name]
    if rec.pk is not None:
        return _packed.PatternMatrix(rec.pk[0], p[rec.pk[1]])
    return p.copy() if pat is None else _scatter(p, pat, rec.n)


def _choice(tr, ls, M):
    """The solver an AutoSolver `ls` gives the C: chosen, or the structure's
    where not yet (`_first_choice`); on THE PACKED LAYOUT KLU on the
    structure whatever the size (`_packed.choice`) -- or None."""
    if type(ls) is not M['AutoSolver']:
        return None
    m = tr.cir.n - 1
    if _packed.active(tr.cir):
        return _packed.choice(ls, m)
    return ls._choice or _first_choice(ls, m)


def _first_choice(ls, m):
    """The AutoSolver not chosen yet: the choice its first matrix would make
    where the structure decides it (`AutoSolver.choose_on_structure`), a
    StructuralKLU analysed as its first factor analyses it (its count, the
    pattern alone) -- or None, the Python's first attempt choosing."""
    ch = ls.choose_on_structure(m)
    if ch is not None and ch is not ls._dense:
        try:
            ch._analysis_begun()    # (a reduction's CHOLMOD analysis may go on ahead)
        except np.linalg.LinAlgError:
            return None
    return ch


def _within(pat, kat, n, iref):
    """Whether every place of the core's pattern `pat` (sorted, each once)
    off the reference row and column is one of the structure's `kat` (each
    once, none on them): `np.isin`'s `all()` counted on the search the
    places in the core's J need -- each of kat's places found in pat is a
    distinct one of pat's off the reference, so all of those are there
    exactly where as many are found.  `(inside, at, found)`: the answer,
    the search's places, its hits."""
    pr, pc = np.divmod(pat, n)
    at = np.minimum(np.searchsorted(pat, kat), len(pat) - 1)
    found = pat[at] == kat
    inside = int(np.count_nonzero(found)) == int(np.count_nonzero((pr != iref) & (pc != iref)))
    return inside, at, found


def _klu_bind(rec, sk):
    """Point the C's sparse solves at `sk`, the run's `StructuralKLU`: its
    pattern's places in the core's full J (`kat`) and in the reduced |J|
    (`kabs`), its analysis and its common, the library's entries, the full
    Newton's validation (its buffers, `REFACTOR_RESIDUAL_TOL`).  False -- declined --
    where it is not analysed yet (its first solve does that) or where the
    core's pattern does not lie within its own: there a nonzero off its
    pattern would go to its fallback in the Python."""
    n, iref = rec.n, rec.iref
    m = n - 1
    if sk.m != m or not sk._symbolic:
        return False
    r, c = np.divmod(sk.take, m)
    kat = np.ascontiguousarray((r + (r >= iref)) * n + (c + (c >= iref)), dtype=np.int64)
    pat = rec.core.arrays['pat']
    inside, at, found = _within(pat, kat, n, iref)
    if not inside:
        return False
    ffi, s = rec.ffi, rec.s
    lib, ct = sk._lib, sk._ct
    addr = _cbuild.address
    kabs = np.ascontiguousarray(sk.take, dtype=np.int64)
    kAx = np.empty(max(sk.nnz, 1))
    ## (the sparse full Newton's: J reduced, zero off the pattern -- on pattern
    ## pages, resident only where written -- and its validation's two vectors:
    ## newton.h)
    R = np.empty(1) if rec.core.packed else _MOD['core'].pattern_zeros(m * m)
    rb, ry = np.empty(m), np.empty(m)
    ## (the chord's numeric's sequence: its residual's sparse verdict's scratch)
    ckt = np.empty(2 * m)
    ## (the iterations' J packed on the core's pattern, PCX_WANT_PACKED, and
    ## each entry's place in it: `kpp`, -1 for an entry off the core's
    ## pattern -- J's +0.0 there)
    kpp = np.full(max(sk.nnz, 1), -1, dtype=np.int64)
    if rec.core.npat:
        kpp[:sk.nnz] = np.where(found, at, -1)
    Jp = np.empty(len(pat) if rec.core.npat else 1)
    keep = (sk, kat, kabs, kAx, ffi.from_buffer('int *', sk.Ap), ffi.from_buffer('int *', sk.Ai),
            ffi.from_buffer('int64_t *', kat), ffi.from_buffer('int64_t *', kabs),
            ffi.from_buffer('double *', kAx), R, rb, ry, ffi.from_buffer('double *', R),
            ffi.from_buffer('double *', rb), ffi.from_buffer('double *', ry), ckt,
            ffi.from_buffer('double *', ckt), kpp, Jp, ffi.from_buffer('int64_t *', kpp),
            ffi.from_buffer('double *', Jp))
    s.knnz = sk.nnz
    s.kAp, s.kAi, s.kat, s.kabs, s.kAx = keep[4:9]
    s.R, s.rb, s.ry = keep[12:15]
    s.ckt = keep[16]
    s.kpp = keep[19] if rec.core.npat else ffi.NULL
    s.Jp = keep[20]
    s.klu_factor, s.klu_solve, s.klu_free, s.klu_refactor, s.klu_tsolve = (
        ffi.cast('void *', addr(f)) for f in (lib.klu_factor, lib.klu_solve, lib.klu_free_numeric,
                                              lib.klu_refactor, lib.klu_tsolve))
    ## (THE KEPT KEYS, csrc/newton.h: the solver's tag entries -- CHOLMOD's
    ## layer has them, KLU none)
    tags = getattr(lib, 'tags', None)
    s.tag_find, s.tag_set, s.tag_clear = (
        [ffi.cast('void *', a) for a in tags] if tags else [ffi.NULL] * 3)
    s.resid_tol = float(sk.REFACTOR_RESIDUAL_TOL)
    g = sk.growth_gate()
    s.klu_rgrowth, s.rg_off, s.rg_keep = ffi.cast('void *', g[0]), g[1], g[2]
    s.klu_common = ffi.cast('void *', ct.addressof(sk._common))
    s.klu_sym = ffi.cast('void *', sk._symbolic)
    ck = s.ck
    ck.kAp, ck.kAi, ck.kAx = s.kAp, s.kAi, s.kAx
    ck.klu_sym, ck.klu_common = s.klu_sym, s.klu_common
    ck.klu_factor, ck.klu_refactor = s.klu_factor, s.klu_refactor
    ck.klu_solve, ck.klu_free = s.klu_solve, s.klu_free
    ck.resid_tol = s.resid_tol
    ck.klu_rgrowth, ck.rg_off, ck.rg_keep = s.klu_rgrowth, s.rg_off, s.rg_keep
    s.growth_one = ck.growth_one = int(sk.growth_one())
    ## (the run numeric's held values, pcx_held.h: the buffers the Python's
    ## `solve` reads and writes -- the chord's own numeric holds none)
    held = (ffi.from_buffer('double *', sk._held_v), ffi.from_buffer('int64_t *', sk._held_st))
    s.held_v, s.held_st = held
    rec.klu, rec.klu_sym, rec.klu_keep = sk, sk._symbolic, keep + held
    return True


def _klu_rules(s, sk):
    """The refactor check's tolerance and the growth's threshold as `sk`
    holds them now -- the full Newton's and the chord's -- read at each call
    as the Python's `solve` reads them (an instance may set its own between
    runs) -- and whether the full Newton's verdict is the solution's
    finiteness (newton.h's THE GROWTH OF ONE: `StructuralKLU.growth_one`)."""
    s.resid_tol = s.ck.resid_tol = float(sk.REFACTOR_RESIDUAL_TOL)
    s.rg_keep = s.ck.rg_keep = float(sk.REFACTOR_RGROWTH_KEEP)
    s.growth_one = s.ck.growth_one = int(sk.growth_one())


def chord_in(rec):
    """The chord's numeric (`StructuralKLU._chord`) handed to the C, its
    counts zeroed (newton.h's THE CHORD'S NUMERIC)."""
    ck, num = rec.s.ck, rec.klu._chord
    ck.klu_num = rec.ffi.cast('void *', num) if num else rec.ffi.NULL
    ck.refactors = ck.factors = ck.pivot_fallbacks = ck.residual_fallbacks = 0
    ck.residual_kept = 0


def chord_out(rec):
    """StructuralKLU as its `chord_factor`s leave it: the numeric the C's
    calls end with, their counts."""
    sk, ck = rec.klu, rec.s.ck
    sk._chord = int(rec.ffi.cast('uintptr_t', ck.klu_num)) or None
    ## (the run's numeric: the chord's fallback may have made it -- newton.h's
    ## THE RUN'S FIRST NUMERIC -- and a hand-back has freed that)
    sk._numeric = int(rec.ffi.cast('uintptr_t', rec.s.klu_num)) or None
    sk.chord_refactors += ck.refactors
    sk.chord_factors += ck.factors
    sk.chord_pivot_fallbacks += ck.pivot_fallbacks
    sk.chord_residual_fallbacks += ck.residual_fallbacks
    sk.chord_residual_kept += ck.residual_kept


class _ParRec:
    """`solve`'s reads of the analysis parameters and of the transient's
    own caches, stamped (`_watch`).  Watched: `tr.par`'s dicts, and
    `tr.epar`'s instance dict and parameter table -- not its values dict:
    the analyses write `analysis_kind` there around every solve's operating
    point (`analysis.analysis_kind`), which would move every stamp's
    counter twice a solve.  The one value read there, `bypasstol`, is
    compared by its object on every call (`bp_obj`); the methods that read
    the parameters and the caches they keep in the transient's dict are
    compared on every call too (`_par_stamped`)."""

    __slots__ = ('analysis', 'bp_obj', 'bypass', 'chord', 'epar', 'f_ls', 'f_tol', 'iref',
                 'ls', 'ls_default', 'maxiter', 'nb', 'nn', 'nrsolver', 'par', 'reltol',
                 'scaler', 'stamp', 'tol', 'tolc')


def _par_stamped(tr, td, par, rec):
    """The stamped record of `solve`'s parameter reads, where it stands:
    its stamp the counter, the same `par` and `epar`, the methods that read
    them (the linear solver's, the tolerances') the class's and not
    shadowed, the transient's caches of them the objects seen, and the
    circuit's size and reference row the same.  (What the reads feed is
    still computed every call: the chord option from the recorded value,
    the bypass test from the recorded tolerance -- their errors and side
    effects where they were.)"""
    P = rec.par_rec if rec is not None else None
    ep = _MOD['watch'].EPOCH
    epar = tr.epar
    if (P is None or ep is None or P.stamp != ep.value or P.par is not par
            or P.epar is not epar or epar._values.get('bypasstol', _ABSENT) is not P.bp_obj):
        return None
    T = type(tr)
    cir = tr.cir
    if (T._get_linearsolver is not P.f_ls or T._newton_tolerances is not P.f_tol
            or '_get_linearsolver' in td or '_newton_tolerances' in td
            or td.get('_default_linearsolver') is not P.ls_default
            or td.get('_newton_tol_cache') is not P.tolc
            or len(cir.nodes) != P.nn or len(cir.branches) != P.nb or tr.irefnode != P.iref):
        return None
    rec.par_held += 1
    return P


def _par_stamp(tr, td, par, rec, before, nrsolver, scaler, ls, tol):
    """Record and stamp `solve`'s parameter reads (after a solve that read
    them in full and passed every check): the values as read, nothing
    computed from them -- a read that raises leaves no record."""
    rec.par_rec = None
    P = _ParRec()
    T, cir = type(tr), tr.cir
    P.par, P.epar = par, tr.epar
    P.f_ls, P.f_tol = T._get_linearsolver, T._newton_tolerances
    P.ls_default = td.get('_default_linearsolver')
    P.tolc = td.get('_newton_tol_cache')
    P.nn, P.nb, P.iref = len(cir.nodes), len(cir.branches), tr.irefnode
    P.nrsolver, P.scaler, P.ls, P.tol = nrsolver, scaler, ls, tol
    try:
        P.chord, P.analysis = par.chord_jacobian, par.analysis
        P.maxiter, P.reltol = par.maxiter, par.reltol
        P.bypass = getattr(tr.epar, 'bypasstol', -1.0)
        ep_values, ep_params = tr.epar._values, tr.epar._parameters
    except Exception:                                          # noqa: BLE001
        return
    if type(ep_values) is not dict or type(ep_params) is not dict:
        return
    ## (`bypasstol` as `getattr` resolved it: `epar`'s instance dict and its
    ## parameter table watched, the value stored for it -- or its absence --
    ## compared on every call)
    P.bp_obj = ep_values.get('bypasstol', _ABSENT)
    dicts = [par.__dict__, tr.epar.__dict__, ep_params]
    v = par.__dict__.get('_values')
    if isinstance(v, dict):
        dicts.append(v)
    W = _MOD['watch']
    rec.par_arms, rec.par_held = W.counted(rec.par_arms, rec.par_held), 0
    P.stamp = W.arm(dicts, before) if rec.par_arms <= W.MAX_ARMS else -1
    rec.par_rec = P


def _walk_fast(rec):
    """The walk's tables still stand as the last full setup left them: each
    class's kernel the one taken, every element's `__dict__` the one seen
    and without a `limit` shadow, every pack the one mirrored -- tuple
    compares and mapped tests, at C speed."""
    for info, kern in rec.walk_kern:
        if info.get('_c_limit') is not kern:
            return False
    dicts = tuple(map(_GETDICT, rec.walk_els))
    if dicts != rec.walk_dicts or any(map(operator.contains, dicts, repeat('limit'))):
        return False
    return all(map(operator.is_, map(_GETPACK, dicts), rec.walk_packs))


def _walk_full(w, ffi):
    """`limit_walk`'s per-element setup without its call and its counts:
    True where every limiting element runs its C kernel."""
    entries, capable, kerns, addr, F, PR, mirror = (
        w.entries, w.capable, w.kerns, w.addr, w.F, w.PR, w.mirror)
    if w.cF is None:
        w.prepare(ffi)
    for e in w.cap_idx:
        el = entries[e][1]
        ck = capable[e].get('_c_limit')
        if ck is not kerns[e] and not w.retake(e, ck, ffi):
            return False
        kern = kerns[e]
        if kern is None:
            return False
        d = el.__dict__
        if 'limit' in d:
            return False
        cp = d.get('_hdl_cp')
        if cp is None:
            try:
                cp = kern.pack(el)
            except (TypeError, ValueError):
                cp = False
            d['_hdl_cp'] = cp
        if cp is False or cp[0].shape[0] < kern.n_p + kern.tail:
            ## (unpackable, or made by another binding: shorter than the
            ## kernel's tail -- `_take_elements`' rule)
            return False
        F[e] = addr[e]
        if cp is not mirror[e]:
            mirror[e] = cp
            PR[e] = cp[0].ctypes.data
    return True


def _walk_ready(tr, rec):
    """The struct's walk for this solve: True, or False where a limiting
    element is not its C kernel.  A structural reason (an element whose
    class has no C limiter at all: a hand-written `limit`) is kept with the
    walk object, so such a circuit declines at its first check; the others
    are re-checked.  As stamped (`_watch`): the walk's elements' dicts,
    their classes' info dicts, the circuit's dict (its plan, which holds the
    walk) and the limiter module's switches unchanged since it was ready,
    and every element's `__dict__` the object seen -- ready again.  Where
    the counter moved, the tables still standing as the last setup left
    them (`_walk_fast`) are ready and stamped again.  `rec` is a `_Ctx`, or
    another unit's record with the same walk fields (`s`, `ffi`, `walk*`:
    `_tran_radau_c`, `_tran_radau_tc`)."""
    hc = _MOD['climit']
    if not (hc.WALK and hc.ENABLED):
        return False
    ep = _MOD['watch'].EPOCH
    if (ep is not None and rec.walk_stamp == ep.value and rec.walk_ok
            and tuple(map(_GETDICT, rec.walk_els)) == rec.walk_dicts):
        rec.walk_held += 1
        return True
    before = _MOD['watch'].now()
    w = hc._walk_for(tr.cir)
    if w is rec.walk:
        if rec.walk_ok is False:
            return False
        if rec.walk_ok and _walk_fast(rec):
            _walk_arm(rec, before)
            return True
    if not w.any_capable or len(w.cap_idx) != len(w.entries):
        rec.walk, rec.walk_ok = w, False
        return False
    drv = hc._walk_drv()
    if drv is None:
        return False
    wffi, wfn = drv
    ok = _walk_full(w, wffi)
    rec.walk, rec.walk_ok = w, (True if ok else None)
    if ok:
        els = tuple(w.entries[e][1] for e in w.cap_idx)
        rec.walk_els = els
        rec.walk_dicts = tuple(map(_GETDICT, els))
        rec.walk_packs = tuple(w.mirror[e] for e in w.cap_idx)
        rec.walk_kern = tuple({id(w.capable[e]): (w.capable[e], w.kerns[e])
                               for e in w.cap_idx}.values())
        s, ffi = rec.s, rec.ffi
        s.walk_fn = ffi.cast('void *', int(wffi.cast('uintptr_t', wfn)))
        s.wF = ffi.cast('void **', w.F.ctypes.data)
        s.wPR = ffi.cast('double **', w.PR.ctypes.data)
        s.wTI = ffi.cast('int64_t *', w.TI.ctypes.data)
        s.wNM = ffi.cast('int64_t *', w.NM.ctypes.data)
        s.wOFF = ffi.cast('int64_t *', w.OFF.ctypes.data)
        s.wK = ffi.cast('int64_t *', w.K.ctypes.data)
        s.wn = len(w.entries)
        ## (the walk's context: its pool, at the core's thread count)
        from pycircuit.circuit import _tran_core
        w.ctx.nthreads = _tran_core.THREADS
        s.wctx = ffi.cast('void *', int(wffi.cast('uintptr_t', w.ctx)))
        infos = {id(c): c for c in w.capable if isinstance(c, dict)}
        rec.walk_watch = (*rec.walk_dicts, *infos.values(), tr.cir.__dict__, hc.__dict__)
        _walk_arm(rec, before)
    else:
        rec.walk_stamp = -1
    return ok


def _walk_arm(rec, before):
    """The walk's stamp, over the dicts its last setup read (`walk_watch`)."""
    W = _MOD['watch']
    rec.walk_arms, rec.walk_held = W.counted(rec.walk_arms, rec.walk_held), 0
    rec.walk_stamp = W.arm(rec.walk_watch, before) if rec.walk_arms <= W.MAX_ARMS else -1


def _undo_source(memo, keys, had, counts):
    """An attempt's one trace, removed (the Newton's, the Radau units'): the
    source memo's entries its calls made -- each key it had not before --
    and the counts they added; the Python makes them again."""
    if memo is not None:
        for key, h in zip(keys, had):
            if not h:
                memo.pop(key, None)
    for k, v in counts.items():
        _PC[k] = v


def _keep(tr, td, M, why):
    """A decline that is a property of the circuit, counted and kept with
    its stamp plan (`_KEPT`): `(plan, its _paths key)`."""
    key = 'newton_c:' + why
    td['_newton_c_no'] = (M['plan_for'](tr.cir), key)
    return _no(key)


def solve(tr, func, t, provided_function, seed, residual, want_j=True):
    """The multistep step's Newton solve, and its converged-point evaluation,
    in C: `(x, fj)` -- `x` the full-width solution as `_newton` returns it,
    `fj` `jacobian_only`'s `(None, J)` at it (`(None, None)`, and no G,
    where `want_j` is False: nothing reads it), or None where it must run
    again (a branch confirmation re-solved) -- or None: declined or handed
    back, nothing left behind, `_newton` runs.

    In order: the checks that decline (`_admit`; module docstring:
    DECLINES); the step's companion (`_companion`); the record and its
    bindings (`_record`); the source pass, the attempt's one trace
    (`_source`); the inputs copied in (`_load`), the parameter reads
    stamped, the call -- a bail undoes the trace (`_undo_source`); the
    serve (`_serve`).  A serve writes the step's state (`_q_cache`,
    `_C_cache`, `_C_pattern` where the core has a pattern, `_iq`, `_Geq`,
    `_Cmat`, `active_integrator`, `_companion_coeffs`, `_effective_method`),
    the statistics' Newton iterations and the counts, runs the branch
    check, and sets the record's `served`."""
    td = tr.__dict__
    last = td.get('_newton_c')
    if last is not None:
        last.served = None
    ## (the error test's held factors are a converged attempt's alone, as
    ## `_newton` drops them)
    td.pop('_lte_fac', None)
    if not ENABLED:
        return _no('newton_c:off')
    ## (THE PACKED LAYOUT, `_packed`: the C mirrors the dense one)
    ## (THE PACKED LAYOUT, `_packed`: its circuit's scope the record on the
    ## pattern; another circuit's scope declines)
    if _packed.any_active() and not _packed.active(tr.cir):
        return _no('newton_c:packed')
    adm = _admit(tr, td, provided_function, seed)
    if adm is None:
        return None    # paths: counted by _admit
    drv, M, P, before, nrsolver, scaler, ls, ch, core, memo = adm
    n, iref = core.n, tr.irefnode
    comp = _companion(tr, M, n)
    if comp is None:
        return None    # paths: counted by _companion
    h, h_last, active, formula, rows, coeffs = comp
    got = _record(tr, td, M, core, drv, P, nrsolver, residual, ls, ch)
    if got is None:
        return None    # paths: counted by _record
    rec, T, chord, sparse = got
    early = _arm(tr, td, M, chord, sparse, active)
    if early is False:
        return _no('newton_c:early')
    ## from here the attempt leaves one trace: the step's source memo
    src = _source(tr, M, P, memo, t, n)
    if src is None:
        return None    # paths: counted by _source
    u, trace = src
    tol = _load(tr, td, rec, P, rows, u, seed, chord)
    s = rec.s
    s.T, s.formula = T, formula
    a0, a1, a2, theta = coeffs
    s.a0, s.a1, s.a2, s.h, s.theta = a0, a1, a2, float(h), float(theta)
    par = tr.par
    if P is None:
        s.maxiter, s.reltol = int(par.maxiter), float(par.reltol)
    else:
        s.maxiter, s.reltol = int(P.maxiter), float(P.reltol)
    s.chord = 1 if chord else 0
    s.fold_j = FOLD_J if want_j else FOLD_C
    ## (the error test on the sparse chord's own numeric where the stepping
    ## loop marked the run: `Transient.lte_jacobian`, `_newton`'s rule)
    s.lte_seed = lte_seed_for(td, M, chord)
    ## (the first iterate taken where the stepping loop marked the run:
    ## `Transient.linear_newton`, `_newton`'s rule)
    s.first_iter = first_iter_for(td, chord)
    if P is None:
        ## (every read above in full, every check passed: stamp them)
        _par_stamp(tr, td, par, rec, before, nrsolver, scaler, ls, tol)
    _arm_set(rec, M, early)
    if sparse:
        chord_in(rec)
    return _held_call(ch if sparse else None, _outcome, tr, td, func, M, P, rec, drv, core, iref,
                      active, h, h_last, chord, sparse, ch, want_j, early, trace, memo)


def _held_call(sk, call, *args):
    """`call(*args)` -- the C call and its outcome -- with the held values
    of `sk`'s run numeric checkpointed (pcx_held.h; None: no sparse solve):
    a hand-back (None) leaves them as found; a serve, or the iteration
    limit's raise, keeps what the C did."""
    from pycircuit.circuit import linearsolver
    own = linearsolver.held_open(sk) if sk is not None else 0
    try:
        out = call(*args)
    except BaseException:
        linearsolver.held_commit(sk, own)
        raise
    (linearsolver.held_back if out is None else linearsolver.held_commit)(sk, own)
    return out


def _outcome(tr, td, func, M, P, rec, drv, core, iref, active, h, h_last, chord, sparse, ch,
             want_j, early, trace, memo):
    """The call and what it leaves (`solve`): the chord's numeric taken back,
    the early abort's stop, a solve not converged (`_unconverged`) or the
    serve (`_serve`)."""
    s = rec.s
    status = drv[1](s)
    if sparse:
        chord_out(rec)
    s.early_lte = rec.ffi.NULL
    if status == _CODES['NEWTON_EARLY']:
        _early(tr, rec, early, chord)
    if early is not None and (status == _CODES['NEWTON_CONVERGED'] or s.fb_limit):
        _PC['early:checks'] += s.early_checks
    if status != _CODES['NEWTON_CONVERGED']:
        return _unconverged(tr, td, rec, P, M, status, chord, trace, memo)
    return _serve(tr, func, M, rec, core, iref, active, h, h_last, chord, sparse, ch, want_j)


def lte_seed_for(td, M, chord):
    """newton.h's `lte_seed` for a call: `_tran_newton.LTE_SEED_ITERS` on the
    chord where the stepping loop marked the run (`_lte_seed`:
    `Transient.lte_jacobian` 'seed'), else 0 -- `_newton`'s rule (the C
    serves no scaler; it holds the sparse chord's factors alone, as
    `_newton` holds a sparse `fac`), which the C loop holds its record to."""
    return M['lte_seed'] if chord and td.get('_lte_seed') else 0


def first_iter_for(td, chord):
    """newton.h's `first_iter` for a call: 1 on the full Newton where the
    stepping loop marked the run (`_first_iterate`: `Transient.linear_newton`,
    its circuit affine), else 0 -- `_newton`'s rule (the chord's fallback
    takes none, as `ChordNewton`'s full Newton is handed none), which the C
    loop holds its record to."""
    return 1 if not chord and td.get('_first_iterate') else 0


def limit_taken(tr):
    """1 where the Newton's iteration limit ends the attempt: no damped retry or
    rescue armed to go on from it, else 0."""
    return int(not getattr(tr, '_continuation_rescue', False)
               and not getattr(tr, '_damped_last_resort', False))


def _unconverged(tr, td, rec, P, M, status, chord, trace, memo):
    """A solve the C did not converge.  THE ITERATION LIMIT IS SERVED: the
    full Newton's exception from the C's last iteration (`_maxiter`), where
    `_newton`'s repeat would raise it and nothing more -- the trace kept, as
    the repeat leaves it.  A chord that falls back to the full Newton in the C
    raises what that raises (`fb_limit`: the chord's numeric and counts as the
    failed solve leaves them); a chord's limit with no fallback, and an armed
    damped retry or rescue after the plain failure, hand back.  Else the trace
    undone and the step handed back, counted."""
    if status == _CODES['NEWTON_BAIL_MAXITER'] and (not chord or rec.s.fb_limit) and limit_taken(tr):
        if chord:
            _PC['chord:chosen'] += 1
        if rec.s.klu_sym != rec.ffi.NULL:
            ## (the full Newton's solves: a refactor of the run's numeric each)
            _count_full(rec.klu, rec.s, int(rec.s.maxiter))
        _maxiter(tr, td, rec, P)
    key, had, cvals = trace
    _undo_source(memo, (key,), (had,), dict(zip(M['u_keys'], cvals)))
    if status == _CODES['NEWTON_BAIL_WALKSTOP']:
        ## (the walk stopped: its tables are taken again next time)
        rec.walk_ok = None
    return _no('newton_c:bail:' + BAIL.get(status, str(status)))


def _count_full(sk, s, solves):
    """The full Newton's `solves` on the run's numeric: a refactor each -- the
    first the factor where this call made it (newton.h's THE RUN'S FIRST
    NUMERIC), none where it held the values (`reused`, pcx_held.h: counted
    in the solver's own state)."""
    if s.num_made:
        _PC['newton_c:first_numeric'] += 1
        sk.factors += 1
        solves -= 1
    sk.refactors += solves - s.reused


def _maxiter(tr, td, rec, P):
    """StandardNewton's exception at its iteration limit, raised from the C's
    last iteration (`nrsolver._standard_failure` on its residual, step and
    iterate, as `_dc_newton_c` raises it), counted (`newton_c:maxiter`), as
    `_newton` reads it -- a message naming a singularity (the worst row's
    node, say) promoted to SingularMatrix; the early-abort arm popped, as
    `_newton` pops it."""
    from pycircuit.circuit.analysis import SingularMatrix
    from pycircuit.circuit.nrsolver import _standard_failure
    td.pop('_early_arm', None)
    par = tr.par if P is None else P
    abstol, xtol = tr._newton_tolerances()[2:]
    buf = rec.buf
    xn = buf['xn'].copy()
    _PC['newton_c:maxiter'] += 1
    ## (the residual's scale `|J| |x_next| + |F|`: the C's last `Is`, made at
    ## the limit, and F)
    e = _standard_failure(buf['Fr'].copy(), buf['xd'].copy(), xn, xn, int(par.maxiter),
                          float(par.reltol), abstol, xtol, tr._reduced_row_names(), tr.toolkit,
                          I_scale=buf['Is'] + np.abs(buf['Fr']))
    if 'Singular' in str(e) or 'linalgerror' in str(e).lower():
        raise SingularMatrix(str(e)) from e
    raise e


def _admit(tr, td, provided_function, seed):
    """The checks that decline, in order (module docstring: DECLINES) --
    `(the driver, the modules, the stamped reads or None, the watch counter
    before them, nrsolver, scaler, the linear solver, its choice, the core,
    the source memo)`, or None: declined (counted)."""
    cd = tr.cir.__dict__
    kept = td.get('_newton_c_no')
    if kept is not None:
        ## (the circuit's own reason, under the plan its dict holds -- a stale
        ## plan is replaced at the next evaluation, which follows: until then
        ## the decline runs the Python Newton, never another answer)
        if cd.get('_stamp_plan') is kept[0]:
            return _no(kept[1])
        del td['_newton_c_no']
    drv = _driver or driver()
    if not drv:
        return _no('newton_c:driver')
    M = _MOD or _mods()
    ## (the machinery the C stands in for, as defined: a subclass, or a
    ## piece patched on its class or module, takes the Python Newton)
    chain = M.get('chain') or _chain()
    if chain is None:
        return _no('newton_c:patched')
    T = chain[0]
    if type(tr) is not T:
        return _no('newton_c:class')
    tn, SN, CN, tcm, nrs = M['chain_mods']
    if (T._newton, T._newton_limiter, T._residual_and_jacobian, T._get_nrsolver,
            T._get_scaler, tn.refnode_removed, tn.remove_row_col, SN.solve_system,
            CN.solve_system, nrs._chord_settled, tcm.evaluate, nrs._step_size,
            nrs._within_rounding) != chain[1:]:
        return _no('newton_c:patched')
    if type(tr.toolkit) is not M['NumericToolkit']:
        return _no('newton_c:toolkit')
    if 'G' in cd or 'C' in cd or 'i' in cd or 'q' in cd or 'limit' in cd:
        return _no('newton_c:shadow_cir')
    if ('get_diff' in td or '_companion_at' in td or '_C_at_state' in td or '_C_lookup' in td
            or '_source_at' in td or '_newton' in td or '_newton_limiter' in td
            or '_branch_after_solve' in td):
        return _no('newton_c:shadow_tr')
    if provided_function is not None:
        return _no('newton_c:pf')
    memo = td.get('_u_memo')
    if memo is None or not M['companion'].U_MEMO:
        return _no('newton_c:umemo')
    if M['limiting'].CIRCUIT_LEVEL:
        return _no('newton_c:stateful')
    if td.get('_stateful_lims'):
        return _keep(tr, td, M, 'stateful')
    par = tr.par
    ## (the parameter reads, as stamped where they stand: `_par_stamped`)
    P = _par_stamped(tr, td, par, td.get('_newton_c'))
    before = None
    if P is None:
        before = M['watch'].now()
        nrsolver, scaler = par.nrsolver, getattr(par, 'scaler', None)
    else:
        nrsolver, scaler = P.nrsolver, P.scaler
    if getattr(tr, '_continuation_rescue', False) or nrsolver is not None or scaler is not None:
        return _no('newton_c:solver')
    ls = tr._get_linearsolver() if P is None else P.ls
    ## (LAPACK as the Python's, or KLU on the circuit's pattern -- the sparse
    ## chord, `_klu_bind`; not chosen yet, the structure's: `_choice`)
    ch = _choice(tr, ls, M)
    if ch is None or not (ch is ls._dense or type(ch) is M['StructuralKLU']):
        return _no('newton_c:linsolver')
    tc = M['core']
    if not tc.CORE:
        ## (built on the evaluate core: its switch is this path's too)
        return _no('newton_c:core')
    core = tc.core_for(tr)
    if core is None:
        return _keep(tr, td, M, 'unservable')
    n, iref = core.n, tr.irefnode
    if not (0 <= iref < n) or n < 2:
        return _no('newton_c:iref')
    if not (type(seed) is np.ndarray and (seed.dtype is _F64 or seed.dtype == np.float64) and seed.ndim == 1
            and seed.shape[0] == n and np.isfinite(seed).all()):
        return _no('newton_c:x')
    return drv, M, P, before, nrsolver, scaler, ls, ch, core, memo


def _companion(tr, M, n):
    """The step's companion, set up as `get_diff` sets it up -- the same
    lines as `_tran_core._companion`'s, kept twice on purpose (why:
    `doc/transient_history.md`, `_tran_core.evaluate`; a change here is a
    change there): `(h, h_last, the active integrator, its formula, (q1,
    q2, iq1), (a0, a1, a2, theta))`, or None: declined (counted)."""
    tc = M['core']
    h = tr._dt
    h_last = tr._dt_last if tr._dt_last is not None else h
    active = tr.base_integrator.check_order_drop(h, h_last, tr._is_first_step)
    formula = tc.FORMULA.get(type(active).__name__)
    if formula is None:
        return _no('newton_c:formula')
    q1 = tc._row(tr._qlast[0], n)
    q2 = tc._row(tr._qlast[1], n) if formula == tc._GEAR2 else q1
    iq1 = tc._row(tr._iqlast[0], n) if formula in tc._IQ_FORMS else q1
    if q1 is None or q2 is None or iq1 is None:
        return _no('newton_c:history')
    a0 = a1 = a2 = theta = 0.0
    if formula == tc._GEAR2:
        a0, a1, a2 = M['bdf2_alphas'](h, h_last)
    elif formula == tc._THETA:
        theta = active.theta_at(h)
    return h, h_last, active, formula, (q1, q2, iq1), (a0, a1, a2, theta)


def _record(tr, td, M, core, drv, P, nrsolver, residual, ls, ch):
    """The record (`_Ctx`, made again for another core, size or reference
    row) and its bindings: the walk where anything limits, the core's
    readiness, the chord, KLU -- `(the record, the temperature, chord,
    sparse)`, or None: declined (counted)."""
    ffi, _cfn, lapack = drv
    n, iref = core.n, tr.irefnode
    ## (whether anything limits: what the genuine `_newton_limiter` -- the
    ## chain `_admit` checks holds it so -- answers by its memo, read without
    ## building the closure it returns; the method only where the memo is
    ## unset.  A limiting element whose class has no C limiter at all --
    ## PSP's -- is a property of the circuit: `_walk_ready` finds it, kept)
    _has = getattr(tr, '_has_limiters', None)
    has_limiter = bool(_has) if _has is not None else tr._newton_limiter() is not None
    rec = td.get('_newton_c')
    if rec is None or rec.core is not core or rec.n != n or rec.iref != iref:
        cffi_core, cfn_core, _dg = M['core'].driver()
        rec = _Ctx(core, n, iref, ffi, cfn_core, cffi_core, lapack)
        td['_newton_c'] = rec
        if core.packed:
            rec.pk = M['core'].packed_order(core, tr.cir)
    if core.packed and rec.pk is None:
        return _no('newton_c:pattern')
    s = rec.s
    if has_limiter:
        if not _walk_ready(tr, rec):
            if rec.walk_ok is False:
                return _keep(tr, td, M, 'limit')
            return _no('newton_c:limit')
    elif s.wn:
        s.walk_fn = ffi.NULL
        s.wn = 0
        rec.walk = rec.walk_ok = None
    T = core.probe(tr.epar)
    if T.__class__ is str:
        return _no('newton_c:ready')
    par = tr.par
    chord = bool(residual is not None and nrsolver is None
                 and tr._newton_option(par.chord_jacobian if P is None else P.chord,
                                       'chord_jacobian'))
    sparse = ch is not ls._dense
    if sparse:
        ## (the full Newton's sparse solve refactors the run's own numeric,
        ## validated by its residual: newton.h's THE SPARSE FULL NEWTON)
        if (rec.klu is not ch or ch._symbolic != rec.klu_sym) and not _klu_bind(rec, ch):
            return _no('newton_c:klu')
        ## (the run's numeric as it stands: the Python's solves replace it;
        ## none yet, the full Newton's first solve makes it as
        ## `StructuralKLU._solve`'s first does -- newton.h's THE RUN'S FIRST
        ## NUMERIC)
        num = ch._numeric
        s.klu_num = ffi.cast('void *', num) if num else ffi.NULL
        _klu_rules(s, ch)
    elif rec.klu is not None:
        s.klu_sym = ffi.NULL
        rec.klu = rec.klu_sym = None
        rec.klu_keep = ()
    if core.packed and not sparse:
        return _no('newton_c:packed_dense')
    _set_sets(rec, bool(core.packed or (sparse and SETS and rec.core.npat
                                         and rec.n >= SETS_FROM)))
    return rec, T, chord, sparse


def _source(tr, M, P, memo, t, n):
    """The source pass at the step's end, the attempt's one trace in the
    source memo `memo`: `(u, (its key, whether the memo held it, the counts
    before))` -- what `_undo_source` takes back -- or None: declined
    (counted), the trace undone."""
    key = (t, tr.par.analysis if P is None else P.analysis)
    try:
        had = key in memo
    except TypeError:
        return _no('newton_c:u')
    ## (the counts before the pass, as values -- their dict made only to
    ## roll back, which a served attempt never does)
    u_keys = M['u_keys']
    cvals = tuple(map(_PC.get, u_keys, repeat(0)))
    try:
        u = tr._source_at(t, None)
    except Exception:                                          # noqa: BLE001
        ## (the pass raises again in `_newton`, where it raised before)
        _undo_source(memo, (key,), (had,), dict(zip(u_keys, cvals)))
        return _no('newton_c:u')
    if not (type(u) is np.ndarray and (u.dtype is _F64 or u.dtype == np.float64) and u.ndim == 1
            and u.shape[0] == n):
        _undo_source(memo, (key,), (had,), dict(zip(u_keys, cvals)))
        return _no('newton_c:u')
    return u, (key, had, cvals)


def _bypassing(tr, P):
    """A device bypass on (`bypasstol` >= 0): `_C_lookup` serves no cached C."""
    return float((getattr(tr.epar, 'bypasstol', -1.0) if P is None else P.bypass) or -1.0) >= 0.0


def _load(tr, td, rec, P, rows, u, seed, chord):
    """The record's inputs: the tolerances (copied when they move), the
    history rows, u, the seed, and `_C_lookup`'s cached state at the seed
    (the multistep memo is empty; no stateful limiter -- declined -- and no
    bypass: its other routes); the chord's fallback here (`fb_on`) where
    `_C_lookup` would serve it.  Returns the tolerances."""
    rec.s.limit_ok = limit_taken(tr)
    s, buf = rec.s, rec.buf
    tol = tr._newton_tolerances() if P is None else P.tol
    if tol is not rec.tol:
        rec.tol = tol
        buf['abstol'][...] = tol[2]
        buf['xtol'][...] = tol[3]
    q1, q2, iq1 = rows
    np.copyto(buf['q1'], q1)
    np.copyto(buf['q2'], q2)
    np.copyto(buf['iq1'], iq1)
    np.copyto(buf['u'], u)
    np.copyto(buf['xseed'], seed)
    cached = td.get('_C_cache')
    s.have_cache = 0
    bypass = _bypassing(tr, P)
    s.fb_on = int(chord and FALLBACK and not bypass)
    if cached is not None and not bypass and rec.pk is not None:
        ## (THE PACKED LAYOUT: the cache's C on the plan's pattern, gathered
        ## into the core's order)
        cxa, cCa = cached
        if (type(cxa) is np.ndarray and cxa.shape == (rec.n,) and type(cCa) is _packed.PatternMatrix
                and cCa.pat is rec.pk[0]):
            np.copyto(buf['cx'], cxa)
            np.take(cCa.v, rec.pk[2], out=buf['cC'])
            s.have_cache = 1
    elif cached is not None and not bypass:
        cxa, cCa = cached
        n = rec.n
        if (type(cxa) is np.ndarray and cxa.shape == (n,) and type(cCa) is np.ndarray
                and (cCa.dtype is _F64 or cCa.dtype == np.float64) and cCa.shape == (n, n)):
            np.copyto(buf['cx'], cxa)
            ## (the cached C read where it stands -- the C only reads it: an
            ## n x n copy a call saved -- else copied, `INPLACE_MIN_ENTRIES`;
            ## packed, its pattern's values)
            if s.sets:
                np.take(cCa.reshape(-1), rec.core.arrays['pat'], out=buf['cC'])
            elif rec.cC_inplace and cCa.flags.c_contiguous:
                s.cC = rec.ffi.from_buffer('double *', cCa)
            else:
                np.copyto(buf['cC'], cCa)
                if rec.cC_inplace:
                    s.cC = rec.cC_buf
            s.have_cache = 1
    return tol


def _arm(tr, td, M, chord, sparse, active):
    """THE EARLY ABORT (`Transient.early_abort`): an attempt the loop armed
    (`tr._early_arm`) is checked at its first iterate by newton.c, on an
    error-test context filled for it (`_tran_lte_c.early_context`) -- not on
    the full Newton of a sparse matrix or a 2nd-order step with no third
    point, where `_newton` makes no estimate either.  `(the context, the
    attempt's inputs, euler, the threshold)`, None: not armed, or False: the
    context declined -- the Python Newton makes the check."""
    arm = td.get('_early_arm')
    if (arm is None or not (chord or not sparse)
            or (tr._dt_last2 is None and type(active) is not M['Euler'])):
        return None
    got = M['lte_c'].early_context(tr, arm, active)
    return False if got is None else (*got, float(arm.th))


def _arm_set(rec, M, early):
    """The Newton record armed with `_arm`'s context, or not (`early_lte`
    NULL): the context's struct and lte.c's entry, by address -- another
    unit's cffi made them."""
    s = rec.s
    if early is None:
        s.early_lte = rec.ffi.NULL
        return
    lffi, lcfn, _dgesv = M['lte_c'].driver()
    s.early_lte = rec.ffi.cast('void *', int(lffi.cast('uintptr_t', early[0].s)))
    s.early_lte_fn = rec.ffi.cast('void *', int(lffi.cast('uintptr_t', lcfn)))
    s.early_th = early[3]


def _early(tr, rec, early, chord):
    """The early abort's stop (NEWTON_EARLY): the counts the Python Newton
    makes up to its abort -- the chord chosen, the check and the abort (the
    sparse chord's numeric's: `chord_out`) -- and the statistics' iteration
    (the trace is the attempt's: nothing repeats it), then the abort
    `_newton` raises: the estimate, the attempt's error-test inputs, its
    exponent's denominator."""
    from pycircuit.circuit._tran_newton import _EarlyAbort
    s = rec.s
    iters = int(s.iters)
    if chord:
        _PC['chord:chosen'] += 1
    _PC['newton_c:iterations'] += iters
    _PC['early:checks'] += 1
    _PC['early:aborts'] += 1
    stats = getattr(tr, 'statistics', None)
    if stats is not None:
        stats.newton_iterations += iters
    _ctx, inputs, euler, _th = early
    raise _EarlyAbort(float(s.early_err), inputs, 2.0 if euler else 3.0)


def _serve(tr, func, M, rec, core, iref, active, h, h_last, chord, sparse, ch, want_j):
    """Converged: the counts, the statistics' iterations, the converged
    point's state written as `_newton` and `get_diff` leave it, the branch
    check -- `(x, fj)`, `fj` None where the confirmation re-solved (the
    record's `served` set otherwise)."""
    s, buf = rec.s, rec.buf
    iters = int(s.iters)
    if chord:
        _PC['chord:chosen'] += 1
    if sparse:
        if not chord:
            ## (the full Newton's solves: a refactor of the run's numeric each,
            ## the first a factor where this call made it; the chord's counts:
            ## `chord_out`)
            _count_full(ch, s, iters)
        _PC['newton_c:sparse'] += 1
    _PC['newton_c:served'] += 1
    _PC['newton_c:iterations'] += iters
    _PC['newton_c:jfold'] += 1
    if not want_j:
        _PC['newton_c:j_unread'] += 1
    stats = getattr(tr, 'statistics', None)
    if stats is not None:
        stats.newton_iterations += iters
    if s.fallbacks:
        ## (the chord fell back here: `_newton`'s `chord_fallbacks`; the full
        ## Newton's solves a refactor of the run's numeric each)
        _PC['newton_c:fallbacks'] += 1
        if stats is not None:
            stats.chord_fallbacks += 1
        if sparse:
            _count_full(ch, s, int(s.fb_iters))
    x_res = buf['x'].copy()
    ## (the full-width solution the C wrote at the converged point, the
    ## reference row's +0.0 in its place: `insert_row`'s array, byte for
    ## byte -- every serve evaluates the converged point, `fold_j` never 0)
    x = buf['xc'].copy()
    pat = core.arrays['pat'] if s.sets else None
    Cj = _back(rec, 'Cj', pat)
    tr._q_cache = (x, buf['qj'].copy())
    tr._C_cache = (x, Cj)
    if core.npat and rec.pk is None:
        ## (written on the core's pattern: the branch screen reads only it)
        tr._C_pattern = (Cj, core.arrays['pat'])
    ## (the step's companion left as `get_diff` leaves it -- the same writes
    ## as `_tran_core._leave`'s; `transient._RUN_STATE`'s 'step' block)
    tr._iq = buf['iqj'].copy()
    tr._Geq = _back(rec, 'Geqj', pat)
    tr._Cmat = Cj
    tr.active_integrator = active
    tr._companion_coeffs = active.companion_coefficients(h, h_last)
    tr._effective_method = type(active).__name__
    if s.lte_held:
        ## (the error test takes the sparse chord's own numeric of the seed's
        ## J, as `ChordNewton.fac`: `_newton`'s `_lte_fac`; Jj not made)
        tr._lte_fac = M['Factored'](ch.chord_held())
        _PC['newton_c:lte_seed'] += 1
        fj = (None, None)
    else:
        fj = (None, _back(rec, 'Jj', pat)) if want_j else (None, None)
    if tr._branch_on():
        target = stats if stats is not None else tr
        before = getattr(target, 'branch_screens', 0)
        tr._branch_after_solve(M['refnode_removed'](func, iref, tr.toolkit), x_res)
        if getattr(target, 'branch_screens', 0) != before:
            ## the confirmation re-solved: `jacobian_only` again, after it
            fj = None
    if fj is not None:
        rec.served = M['watch'].now()
    return x, fj
