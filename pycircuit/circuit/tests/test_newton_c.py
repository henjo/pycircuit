"""The multistep Newton solve in C (`_tran_newton_c`, speed round 8, stage
4): bit for bit `_newton` and `jacobian_only`, its declines before anything
is touched, its bails without a trace."""
import warnings

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from pycircuit.circuit import _packed, _paths, _tran_newton_c, circuit
from pycircuit.circuit import elements_hdl as eh
from pycircuit.circuit.elements import (
    VS,
    C,
    Diode,
    R,
    SubCircuit,
    VSin,
    gnd,
)
from pycircuit.circuit.integrator import (
    EulerIntegrator,
    Gear2Integrator,
    TrapezoidalIntegrator,
)
from pycircuit.circuit.transient import Transient


@pytest.fixture(autouse=True)
def _dense_layout(monkeypatch):
    """The dense layout: the packed one's threshold (`_packed.PACKED_FROM`)
    above every circuit here -- the paths these tests take are the dense
    layout's, and their circuits of 151 unknowns or more would take the
    packed one."""
    monkeypatch.setattr(_packed, 'PACKED_FROM', 1 << 30)


def _mos_chain(n=4, va=0.6, rl=5e3, cap=None):
    c = SubCircuit()
    c.add_node('vdd')
    c['vdd'] = VS('vdd', gnd, v=1.8)
    c.add_node('g0')
    c['vg'] = VSin('g0', gnd, v=0.9, va=va, freq=1e6)
    for k in range(n):
        c.add_node(f'd{k}')
        c[f'rl{k}'] = R('vdd', f'd{k}', r=rl)
        c[f'M{k}'] = eh.MosLevel1Hdl(f'd{k}', f'g{k}' if k == 0 else f'd{k - 1}', gnd, gnd)
        if cap:
            c[f'c{k}'] = C(f'd{k}', gnd, c=cap)
    return c


def _gp_chain(n=3, va=0.05):
    c = SubCircuit()
    c.add_node('vcc')
    c['vcc'] = VS('vcc', gnd, v=3.0)
    c.add_node('in')
    c['vin'] = VSin('in', gnd, v=0.75, va=va, freq=1e6)
    prev = 'in'
    for k in range(n):
        c.add_node(f'b{k}')
        c.add_node(f'c{k}')
        c[f'rb{k}'] = R(prev, f'b{k}', r=1e4)
        c[f'rc{k}'] = R('vcc', f'c{k}', r=1e3)
        c[f'Q{k}'] = eh.GummelPoonNpnHdl(f'c{k}', f'b{k}', gnd)
        prev = f'c{k}'
    return c


def _run(build, on, **kw):
    """`(x bytes, time bytes, statistics, warnings, path counts)` of one
    transient with the C solve on or off."""
    old = _tran_newton_c.ENABLED
    _tran_newton_c.ENABLED = on
    before = _paths.snapshot()
    try:
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter('always')
            ## (a finalizer's warning is not the run's: a file another test left in
            ## a reference cycle closes whenever the collector runs -- inside either
            ## run, 2026-10-04)
            warnings.simplefilter('ignore', ResourceWarning)
            tr = Transient(build(), toolkit=circuit.numeric, **kw.pop('make', {}))
            res = tr.solve(**kw)
    finally:
        _tran_newton_c.ENABLED = old
    st_ = {k: getattr(tr.statistics, k) for k in tr.statistics.__slots__
           if 'seconds' not in k} if hasattr(tr.statistics, '__slots__') else \
        {k: v for k, v in vars(tr.statistics).items() if 'seconds' not in k}
    return (np.asarray(res.x, float).tobytes(), np.asarray(res.sweep_values, float).tobytes(),
            st_, sorted(str(w.message) for w in W), _paths.since(before))


def _same(build, served_min=1, **kw):
    a = _run(build, False, **dict(kw))
    b = _run(build, True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1], 'the solution moved'
    assert a[2] == b[2], ('the statistics moved', a[2], b[2])
    assert a[3] == b[3], 'the warnings moved'
    assert b[4].get('newton_c:served', 0) >= served_min, b[4]
    return a, b


@pytest.mark.parametrize('fixed', [True, False])
def test_the_plain_newton_is_the_python_one(fixed):
    """MOS level 1 (no chord): fixed steps and the default adaptive gear."""
    kw = {'tend': 2e-6, 'timestep': 2e-8}
    if fixed:
        kw['fixed_timestep'] = True
    _same(_mos_chain, **kw)


@pytest.mark.parametrize('fixed', [True, False])
def test_the_chord_is_the_python_one(fixed):
    """Gummel-Poon with the chord (SciPy's LU, called from C)."""
    kw = {'tend': 2e-6, 'timestep': 2e-8, 'make': {'chord_jacobian': True}}
    if fixed:
        kw['fixed_timestep'] = True
    a, b = _same(_gp_chain, **kw)
    assert b[4].get('chord:chosen', 0) == a[4].get('chord:chosen', 0) > 0


@pytest.mark.parametrize('integ', [Gear2Integrator, EulerIntegrator, TrapezoidalIntegrator])
def test_every_companion_and_a_capacitive_chain(integ):
    """The core's companion enum, on a chain with capacitors (the branch
    screen reads the converged point's `C` from the C solve)."""
    _same(lambda: _mos_chain(cap=1e-13), tend=1.5e-6, timestep=2e-8,
          make={'integrator': integ()})


@settings(max_examples=12, deadline=None)
@given(n=st.integers(1, 5), va=st.floats(0.05, 0.9), rl=st.floats(1e3, 2e4),
       cap=st.sampled_from([None, 1e-14, 1e-12]))
def test_drawn_chains_are_the_python_ones(n, va, rl, cap):
    _same(lambda: _mos_chain(n, va, rl, cap), served_min=0, tend=1e-6, timestep=2e-8)


def test_a_bail_leaves_no_trace(monkeypatch):
    """Every C solve runs to its end and then hands the step back (its
    entry wrapped to report a non-finite iterate): the Python Newton
    repeats each one -- the same answer, statistics, warnings, and every
    count but the bail's own (the source memo's entry and counts rolled
    back).  (Not `maxiter`: that one is raised from the C.)"""
    drv = _tran_newton_c.driver()
    if drv is None:
        pytest.skip(f'the C solve is off: {_tran_newton_c.STATUS}')
    ffi, cfn, lapack = drv
    ## (once first, unmeasured: a process's first C build counts its
    ## `once:` keys in whichever run comes first)
    _run(_mos_chain, False, tend=6e-7, timestep=2e-8)
    a = _run(_mos_chain, False, tend=6e-7, timestep=2e-8)

    def bailing(s):
        cfn(s)
        return 2
    monkeypatch.setattr(_tran_newton_c, '_driver', (ffi, bailing, lapack))
    b = _run(_mos_chain, True, tend=6e-7, timestep=2e-8)
    assert a[:4] == b[:4]
    assert b[4].get('newton_c:served', 0) == 0 and b[4].get('newton_c:bail:x', 0) > 10
    rest = {k: v for k, v in b[4].items() if not k.startswith('newton_c:')}
    assert rest == {k: v for k, v in a[4].items() if not k.startswith('newton_c:')}


def test_the_iteration_limit_is_raised_from_the_c():
    """A full Newton stopped at `maxiter` with every iterate finite raises
    StandardNewton's exception from the C's last iteration -- no Python
    repeat -- and the run is the Python's: the same answer, statistics and
    warnings, the C counting `newton_c:maxiter` and handing nothing back.
    A `maxiter` of 1 for the transient alone (its operating point given):
    steps fail, and the controller retries them smaller."""
    from pycircuit.circuit.dcanalysis import DC
    if _tran_newton_c.driver() is None:
        pytest.skip(f'the C solve is off: {_tran_newton_c.STATUS}')
    x0 = DC(_mos_chain()).solve().x
    kw = {'tend': 6e-7, 'timestep': 2e-8, 'x0': x0, 'make': {'maxiter': 1}}
    a = _run(_mos_chain, False, **dict(kw))
    b = _run(_mos_chain, True, **dict(kw))
    assert a[:4] == b[:4]
    assert b[4].get('newton_c:maxiter', 0) > 0, b[4]
    assert b[4].get('newton_c:bail:maxiter', 0) == 0, b[4]


def test_the_declines():
    """A stateful limiter (`Diode`) and a provided function: today's
    Newton, counted -- the circuit's reason once, kept with its plan."""
    def diode():
        c = _mos_chain(2)
        c['D'] = Diode('d0', gnd)
        return c
    _, b = _same(diode, served_min=0, tend=4e-7, timestep=2e-8)
    assert b[4].get('newton_c:stateful', 0) > 0 and b[4].get('newton_c:served', 0) == 0
    before = _paths.snapshot()
    Transient(_mos_chain(2), toolkit=circuit.numeric, uic=True).solve(
        tend=2e-7, timestep=2e-8, provided_function=lambda t: 0.0)
    d = _paths.since(before)
    assert d.get('newton_c:pf', 0) > 0 and d.get('newton_c:served', 0) == 0


def test_an_instance_shadow_of_the_newton_is_honoured():
    """A caller wrapping `_newton` on the instance expects its calls."""
    tr = Transient(_mos_chain(2), toolkit=circuit.numeric)
    calls = []
    real = tr._newton

    def wrapped(*a, **k):
        calls.append(1)
        return real(*a, **k)
    tr._newton = wrapped
    tr.solve(tend=2e-7, timestep=2e-8)
    assert len(calls) >= 10


def test_a_class_patch_and_a_subclass_take_the_python_newton(monkeypatch):
    """`_newton` patched on the class, or overridden by a subclass: today's
    Newton runs, every step, counted (the C stood in for both until
    2026-10-04)."""
    calls = []
    real = Transient._newton

    def counting(self, *a, **k):
        calls.append(1)
        return real(self, *a, **k)
    monkeypatch.setattr(Transient, '_newton', counting)
    before = _paths.snapshot()
    Transient(_mos_chain(2), toolkit=circuit.numeric).solve(tend=4e-7, timestep=2e-8,
                                                            fixed_timestep=True)
    d = _paths.since(before)
    assert len(calls) >= 15 and d.get('newton_c:served', 0) == 0, d
    assert d.get('newton_c:patched', 0) >= 15
    monkeypatch.undo()

    class Mine(Transient):
        def _newton(self, *a, **k):
            calls.append(2)
            return super()._newton(*a, **k)
    before = _paths.snapshot()
    Mine(_mos_chain(2), toolkit=circuit.numeric).solve(tend=4e-7, timestep=2e-8,
                                                       fixed_timestep=True)
    d = _paths.since(before)
    assert calls.count(2) >= 15 and d.get('newton_c:class', 0) >= 15, d


def test_the_c_solve_serves_the_multistep_step():
    if _tran_newton_c.driver() is None:
        pytest.skip(f'the C solve is off: {_tran_newton_c.STATUS}')
    before = _paths.snapshot()
    Transient(_mos_chain(), toolkit=circuit.numeric).solve(tend=1e-6, timestep=2e-8,
                                                            fixed_timestep=True)
    d = _paths.since(before)
    assert d.get('newton_c:served', 0) >= 40
    assert d.get('newton_c:jfold', 0) == d.get('newton_c:served', 0)


## -- the sparse chord (the C loop plan's stage 2, step d) ------------------

def _sparse_chain():
    """A 250-stage MOS chain with capacitors: 254 unknowns, a sparse run --
    `StructuralKLU`, the chord."""
    return _mos_chain(250, cap=1e-13)


def _sparse_run(on, **kw):
    old = _tran_newton_c.ENABLED
    _tran_newton_c.ENABLED = on
    before = _paths.snapshot()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            tr = Transient(_sparse_chain(), toolkit=circuit.numeric, **kw.pop('make', {}))
            res = tr.solve(**kw)
    finally:
        _tran_newton_c.ENABLED = old
    sk = tr._get_linearsolver()._choice
    st_ = tr.statistics
    return ((np.asarray(res.x, float).tobytes(), np.asarray(res.sweep_values, float).tobytes(),
             st_.accepted_steps, st_.rejected_steps, st_.newton_iterations),
            (type(sk).__name__, sk.analyses, sk.factors, sk.refactors, sk.numerics, sk.foreign,
             sk.chord_refactors, sk.chord_factors, sk.chord_pivot_fallbacks,
             sk.chord_residual_fallbacks, sk.chord_residual_kept, sk.residual_kept),
            _paths.since(before))


@pytest.mark.parametrize('integ, fixed', [(Gear2Integrator, False), (TrapezoidalIntegrator, False),
                                          (EulerIntegrator, False), (Gear2Integrator, True)])
def test_the_sparse_chord_is_the_python_one(integ, fixed):
    """KLU from C on `StructuralKLU`'s own analysis: the same bytes, steps
    and iterations, and the solver's counts the same (the numeric the C
    makes counted as the Python's `factor`)."""
    kw = {'tend': 8e-9, 'timestep': 2e-10, 'make': {'integrator': integ()}}
    if fixed:
        kw['fixed_timestep'] = True
    a = _sparse_run(False, **dict(kw, make=dict(kw['make'])))
    kw['make'] = {'integrator': integ()}
    b = _sparse_run(True, **kw)
    assert a[0] == b[0]
    assert a[1] == b[1] and a[1][0] == 'StructuralKLU'
    assert b[2].get('newton_c:sparse', 0) > 10 and a[2].get('newton_c:sparse', 0) == 0


@pytest.mark.parametrize('edge', ['at', 'below'])
def test_the_sparse_full_newtons_validation_sums_in_the_csc_order(edge, monkeypatch):
    """The sparse full Newton's refactor validation (newton.c's
    `sparse_full`: the bound where it decides, else `A x` by the CSC kernel
    on KLU's arrays -- `StructuralKLU._csc_residual`), its tolerance at the
    largest residual a fixed-step run validates (each validation holds, the
    largest beyond the bound's reach) or one ulp below it (that one fails: a
    hand-back, the Python's fresh factor): the run the Python's, byte for
    byte and count for count; at the residual nothing handed back, below it
    one fresh factor -- a validation summing in another order parts from the
    Python's at one edge or the other."""
    from pycircuit.circuit import linearsolver
    kw = {'tend': 4e-9, 'timestep': 2e-10, 'fixed_timestep': True}
    seen = []
    real = linearsolver.StructuralKLU._csc_residual

    def spy(self, Ax, rhs, x):
        cols = self._csc_cols()
        r = np.bincount(self.Ai, weights=Ax * x[cols], minlength=self.m) - rhs
        seen.append(float(np.abs(r).max()) / max(float(np.abs(rhs).max()), 1e-300))
        return real(self, Ax, rhs, x)
    with monkeypatch.context() as mp:
        mp.setattr(linearsolver.StructuralKLU, '_csc_residual', spy)
        mp.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL', float('inf'))
        _sparse_run(False, make={'chord_jacobian': False}, **kw)
    top = max(seen)
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL',
                        top if edge == 'at' else float(np.nextafter(top, 0.0)))
    ## (the residual's verdict alone: none kept on its growth)
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RGROWTH_KEEP', float('inf'))
    a = _sparse_run(False, make={'chord_jacobian': False}, **kw)
    b = _sparse_run(True, make={'chord_jacobian': False}, **kw)
    assert a[0] == b[0] and a[1] == b[1]
    ## (the factors: the run's first, and below the edge the fresh one)
    assert a[1][2] == (1 if edge == 'at' else 2), a[1]
    bails = sum(v for k, v in b[2].items() if k.startswith(('newton_c:bail', 'loop_c:bail')))
    assert (bails == 0) == (edge == 'at') and b[2].get('newton_c:sparse', 0) > 10, b[2]


def test_a_sparse_bail_leaves_no_trace(monkeypatch):
    """Every sparse C solve runs to its end -- its numeric made and freed
    -- and hands the step back: the Python's answer and counts."""
    drv = _tran_newton_c.driver()
    if drv is None:
        pytest.skip(f'the C solve is off: {_tran_newton_c.STATUS}')
    ffi, cfn, lapack = drv
    kw = {'tend': 4e-9, 'timestep': 2e-10}
    a = _sparse_run(False, **dict(kw))
    ## (the first attempt the Python's, as before the C served it -- roadmap
    ## 269: a first attempt's chord numeric is the C's own, and the stand-in
    ## below, which reports a hand-back after a converged solve, would keep
    ## it where a real hand-back frees it -- `pcx_klu_finish`)
    monkeypatch.setattr(_tran_newton_c, '_first_choice', lambda ls, m: None)

    def bailing(s):
        cfn(s)
        ## (a hand-back's chord counts: none -- newton.h's THE CHORD'S
        ## NUMERIC; no fallback here, so the numeric is the entry's,
        ## refactored in place on its pivot order)
        ck = s.ck
        ck.refactors = ck.factors = ck.pivot_fallbacks = ck.residual_fallbacks = 0
        return 2
    monkeypatch.setattr(_tran_newton_c, '_driver', (ffi, bailing, lapack))
    b = _sparse_run(True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1]
    assert a[1][6] > 10 and a[1][8:10] == (0, 0)
    assert b[2].get('newton_c:served', 0) == 0 and b[2].get('newton_c:bail:x', 0) > 10


## -- the chord's numeric (roadmap 244) --------------------------------------

@pytest.mark.parametrize('tol', [1e-16, 1.5e-16])
def test_the_chord_s_residual_fallbacks_in_c_are_the_python_s(tol, monkeypatch):
    """The chord's numeric (`StructuralKLU.chord_factor`) under a validation
    tight enough to refuse some refactors: the C makes those fresh factors
    itself (no KLU hand-back), and where the loop stops in an attempt whose
    Newton it served (`loop_c:bail:lte`) it takes the attempt's numeric back
    (loop.c's `ck_back`) -- the bytes and every count the Python's.  The
    validation the CSC kernel's sums (`StructuralKLU._csc_residual`): five
    refactors refused at 1e-16 (14 such stops), three at 1.5e-16 (nine),
    none from 2e-16."""
    from pycircuit.circuit import linearsolver
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL', tol)
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RGROWTH_KEEP', float('inf'))
    kw = {'tend': 8e-9, 'timestep': 2e-10}
    a = _sparse_run(False, **dict(kw))
    b = _sparse_run(True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1]
    assert a[1][9] > 0 and a[1][6] > a[1][9] and a[1][7] == a[1][9] + 1
    assert b[2].get('loop_c:bail:lte', 0) > 0 and b[2].get('newton_c:served', 0) > 10
    assert not any(k.startswith('newton_c:bail:klu') for k in b[2]), b[2]


@pytest.mark.parametrize('tol', [1e-16, 1.5e-16])
def test_the_chord_s_refactors_kept_on_their_growth_in_c_are_the_python_s(tol, monkeypatch):
    """The same tight validation with THE REFACTOR KEPT ON ITS GROWTH: the
    refactors it refuses kept (none a stale pivot order) -- by the C as by
    the Python, no fresh factor and nothing handed back (no error test's
    fallback either: the loop stops nowhere); the bytes and every count the
    Python's."""
    from pycircuit.circuit import linearsolver
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL', tol)
    kw = {'tend': 8e-9, 'timestep': 2e-10}
    a = _sparse_run(False, **dict(kw))
    b = _sparse_run(True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1]
    assert a[1][10] > 0 and a[1][9] == 0, a[1]
    assert b[2].get('newton_c:served', 0) > 10 and b[2].get('loop_c:steps', 0) > 10, b[2]
    assert not any(k.startswith(('newton_c:bail:klu', 'loop_c:bail')) for k in b[2]), b[2]


def test_a_chord_refactor_refused_in_c_is_factored_as_the_python_s(monkeypatch):
    """KLU's refactor refusing the chord's numeric on about a quarter of the
    matrices -- a stand-in keyed on the values (their CRC), so the Python's
    and the C's refuse the same ones, as a zero pivot would: the C makes
    the fresh factors itself, the run and every count the Python's."""
    import ctypes
    import zlib

    from pycircuit.circuit import linearsolver
    c_void_p = ctypes.c_void_p
    lib = linearsolver.KLUSolver()._lib
    real = ctypes.CFUNCTYPE(ctypes.c_int, *(c_void_p,) * 6)(
        ctypes.cast(lib.klu_refactor, c_void_p).value)
    nnz = []

    def refusing(Ap, Ai, Ax, sym, num, common):
        vals = (ctypes.c_double * nnz[0]).from_address(Ax)
        if zlib.crc32(bytes(vals)) % 4 == 0:
            return 0
        return real(Ap, Ai, Ax, sym, num, common)
    stand_in = ctypes.CFUNCTYPE(ctypes.c_int, *(c_void_p,) * 6)(refusing)

    class _Lib:
        def __init__(self, lib):
            self._l = lib

        def __getattr__(self, name):
            return getattr(self._l, name)

        def klu_refactor(self, Ap, Ai, Ax, sym, num, common):
            return stand_in(*(ctypes.cast(p, c_void_p).value for p in (Ap, Ai, Ax)), sym.value,
                            num.value, ctypes.addressof(common._obj))
    make = linearsolver._ChordNumeric._make

    def making(self, rhs):
        sk = self._solver
        nnz[:] = [sk.nnz]
        lib, sk._lib = sk._lib, _Lib(sk._lib)
        try:
            return make(self, rhs)
        finally:
            sk._lib = lib
    bind = _tran_newton_c._klu_bind

    def binding(rec, sk):
        ok = bind(rec, sk)
        if ok:
            nnz[:] = [sk.nnz]
            rec.s.ck.klu_refactor = rec.ffi.cast('void *', ctypes.cast(stand_in, c_void_p).value)
        return ok
    monkeypatch.setattr(linearsolver._ChordNumeric, '_make', making)
    monkeypatch.setattr(_tran_newton_c, '_klu_bind', binding)
    kw = {'tend': 8e-9, 'timestep': 2e-10}
    a = _sparse_run(False, **dict(kw))
    b = _sparse_run(True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1]
    assert a[1][8] > 3 and a[1][6] > a[1][8] and a[1][7] == a[1][8] + 1 and a[1][9] == 0
    assert b[2].get('newton_c:served', 0) > 10
    assert not any(k.startswith('newton_c:bail:klu') for k in b[2]), b[2]


def test_a_chord_solve_handed_back_after_a_fresh_factor_leaves_the_entry(monkeypatch):
    """The C's chord solve failing after a fresh factor -- a stand-in for
    the first solve's klu_solve that refuses, on about half the right-hand
    sides (their CRC), a numeric that is not the call's entry -- under a
    validation that refuses some refactors: each such solve is handed back
    (`klu_solve`) with a numeric made in the call, and the hand-back frees
    it (the numerics live at the end the solvers' own, `_counted`) and
    leaves the chord's numeric and counts as at its entry (newton.c's
    `pcx_newton`): the Python's repeat is the run, byte for byte and count
    for count."""
    import ctypes
    import zlib

    from pycircuit.circuit import linearsolver
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL', 1e-16)
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RGROWTH_KEEP', float('inf'))
    c_void_p, c_int = ctypes.c_void_p, ctypes.c_int
    proto = ctypes.CFUNCTYPE(c_int, c_void_p, c_void_p, c_int, c_int, c_void_p, c_void_p)
    real = proto(ctypes.cast(linearsolver.KLUSolver()._lib.klu_solve, c_void_p).value)
    recs = []

    def failing(sym, num, m, nrhs, b, common):
        ck = recs[0].s.ck
        entry = int(recs[0].ffi.cast('uintptr_t', ck.klu_num))
        if num != entry and zlib.crc32(bytes((ctypes.c_double * m).from_address(b))) % 2 == 0:
            return 0
        return real(sym, num, m, nrhs, b, common)
    stand_in = proto(failing)
    bind = _tran_newton_c._klu_bind

    def binding(rec, sk):
        ok = bind(rec, sk)
        if ok:
            recs[:] = [rec]
            rec.s.ck.klu_solve = rec.ffi.cast('void *', ctypes.cast(stand_in, c_void_p).value)
        return ok
    kw = {'tend': 8e-9, 'timestep': 2e-10}
    a = _sparse_run(False, **dict(kw))
    made = _counted(monkeypatch)
    monkeypatch.setattr(_tran_newton_c, '_klu_bind', binding)
    b = _sparse_run(True, **dict(kw))
    _only_their_own_live(made)
    assert a[0] == b[0] and a[1] == b[1]
    assert a[1][9] > 0
    assert b[2].get('newton_c:bail:klu_solve', 0) > 3 and b[2].get('newton_c:served', 0) > 10


def _crc_failing_solve(pick):
    """A klu_solve stand-in refusing, on about half the right-hand sides
    (their CRC), the numerics `pick(num)` names: `(stand-in, its address)`."""
    import ctypes
    import zlib

    from pycircuit.circuit import linearsolver
    c_void_p, c_int = ctypes.c_void_p, ctypes.c_int
    proto = ctypes.CFUNCTYPE(c_int, c_void_p, c_void_p, c_int, c_int, c_void_p, c_void_p)
    real = proto(ctypes.cast(linearsolver.KLUSolver()._lib.klu_solve, c_void_p).value)

    def failing(sym, num, m, nrhs, b, common):
        if pick(num) and zlib.crc32(bytes((ctypes.c_double * m).from_address(b))) % 2 == 0:
            return 0
        return real(sym, num, m, nrhs, b, common)
    stand_in = proto(failing)
    return stand_in, ctypes.cast(stand_in, c_void_p).value


@pytest.mark.parametrize('loop', [True, False], ids=['loop', 'no-loop'])
def test_a_hand_back_takes_the_chord_s_kept_refactors_back(loop, monkeypatch):
    """THE REFACTOR KEPT ON ITS GROWTH under a validation that refuses some
    of the chord's refactors (kept, none stale), the C's chord solves
    failing on about half the right-hand sides: each such call handed back
    (`klu_solve`) after its refactor was kept, and `pcx_newton` takes the
    kept count back with the rest -- with the C loop off, its own restore
    alone (the loop's `ck_back` restores an attempt's too) -- the Python's
    repeat is the run, byte for byte and count for count."""
    from pycircuit.circuit import _tran_loop_c, linearsolver
    monkeypatch.setattr(_tran_loop_c, 'ENABLED', loop)
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL', 1e-16)
    _alive, addr = _crc_failing_solve(lambda num: True)   # (the callback the C calls: held)
    bind = _tran_newton_c._klu_bind

    def binding(rec, sk):
        ok = bind(rec, sk)
        if ok:
            rec.s.ck.klu_solve = rec.ffi.cast('void *', addr)
        return ok
    kw = {'tend': 8e-9, 'timestep': 2e-10}
    a = _sparse_run(False, **dict(kw))
    monkeypatch.setattr(_tran_newton_c, '_klu_bind', binding)
    b = _sparse_run(True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1]
    assert a[1][10] > 0 and a[1][9] == 0, a[1]
    assert b[2].get('newton_c:bail:klu_solve', 0) > 3 and b[2].get('newton_c:served', 0) > 10


def test_a_hand_back_takes_the_run_numeric_s_kept_solves_back(monkeypatch):
    """The full Newton (no chord) under a validation that refuses its
    refactors (kept on their growth, none stale), its C solves failing on
    about half the right-hand sides: each such call handed back after a kept
    solve, and the held state's checkpoint takes the kept count back with
    the rest (pcx_held.h `pcx_held_back`, `linearsolver.held_back`) -- the
    Python's repeat is the run, byte for byte and count for count."""
    from pycircuit.circuit import linearsolver
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL', 1e-16)
    _alive, addr = _crc_failing_solve(lambda num: True)   # (the callback the C calls: held)
    bind = _tran_newton_c._klu_bind

    def binding(rec, sk):
        ok = bind(rec, sk)
        if ok:
            rec.s.klu_solve = rec.ffi.cast('void *', addr)
        return ok
    kw = {'tend': 8e-9, 'timestep': 2e-10, 'make': {'chord_jacobian': False}}
    a = _sparse_run(False, **dict(kw))
    monkeypatch.setattr(_tran_newton_c, '_klu_bind', binding)
    b = _sparse_run(True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1]
    assert a[1][11] > 0, a[1]
    assert b[2].get('newton_c:bail:klu_solve', 0) > 3 and b[2].get('newton_c:served', 0) > 10, b[2]


def test_the_loop_reads_the_growth_threshold_at_each_run(monkeypatch):
    """Two runs of one transient on its StructuralKLU, every validation
    refused (a tolerance of -1): the first with the refactors kept on their
    growth, the second with the threshold out of reach -- the C Newton reads
    the tolerance and the threshold at each call (`_tran_newton_c.
    _klu_rules`; bound once, it validated the second run against the first
    run's tolerance), so the second falls back as the Python's does: both
    runs and the counts the Python's."""
    from pycircuit.circuit import _tran_loop_c

    def runs(on):
        monkeypatch.setattr(_tran_newton_c, 'ENABLED', on)
        monkeypatch.setattr(_tran_loop_c, 'ENABLED', on)
        before = _paths.snapshot()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            tr = Transient(_sparse_chain(), toolkit=circuit.numeric, chord_jacobian=False)
            out = [np.asarray(tr.solve(tend=4e-9, timestep=2e-10).x, float).tobytes()]
            sk = tr._get_linearsolver()._choice
            sk.REFACTOR_RESIDUAL_TOL = -1.0
            out.append(np.asarray(tr.solve(tend=4e-9, timestep=2e-10).x, float).tobytes())
            kept = (sk.residual_kept, sk.residual_fallbacks)
            sk.REFACTOR_RGROWTH_KEEP = np.inf
            out.append(np.asarray(tr.solve(tend=4e-9, timestep=2e-10).x, float).tobytes())
        return out, kept, (sk.residual_kept, sk.residual_fallbacks, sk.factors), _paths.since(before)
    a = runs(False)
    b = runs(True)
    assert a[:3] == b[:3], (a[1:3], b[1:3])
    assert a[1][0] > 0 and a[2][1] > 0, (a[1], a[2])
    assert b[3].get('loop_c:steps', 0) > 10 and b[3].get('lte_c:sparse_served', 0) > 0, b[3]


def test_a_loop_stop_takes_the_attempt_s_kept_refactors_back(monkeypatch):
    """The same kept chord refactors, the C loop's error test failing its
    solve on about half the right-hand sides: the loop stops in attempts
    whose Newton it served (`loop_c:bail:lte`) and takes the attempt's kept
    count back with its numeric (loop.c's `ck_back`) -- the run the
    Python's, byte for byte and count for count."""
    from pycircuit.circuit import _tran_lte_c, linearsolver
    monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL', 1e-16)
    _alive, addr = _crc_failing_solve(lambda num: True)   # (the callback the C calls: held)
    bind = _tran_lte_c._klu_bind

    def binding(ctx, sk):
        ok = bind(ctx, sk)
        if ok:
            ctx.s.klu_solve = ctx.ffi.cast('void *', addr)
        return ok
    kw = {'tend': 8e-9, 'timestep': 2e-10}
    a = _sparse_run(False, **dict(kw))
    monkeypatch.setattr(_tran_lte_c, '_klu_bind', binding)
    b = _sparse_run(True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1]
    assert a[1][10] > 0, a[1]
    assert b[2].get('loop_c:bail:lte', 0) > 3 and b[2].get('newton_c:served', 0) > 10, b[2]


def _counted(monkeypatch, fail=None):
    """Every StructuralKLU made from here on calling a library that counts
    its numerics (test_radau_tc's `_KLULib`: the C binds its entries too),
    its refactor refused where `fail(values)`: the list of them."""
    from pycircuit.circuit import linearsolver
    from pycircuit.circuit.tests.test_radau_tc import _KLULib
    made = []
    init = linearsolver.StructuralKLU.__init__

    def counted(self, *a, **k):
        init(self, *a, **k)
        self._lib = _KLULib(self, fail)
        made.append(self)
    monkeypatch.setattr(linearsolver.StructuralKLU, '__init__', counted)
    return made


def _only_their_own_live(made):
    """The numerics live are the solvers' own (`_chord`, `_numeric`)."""
    import gc
    gc.collect()
    assert made and all(sk._lib.live == {p for p in (sk._chord, sk._numeric) if p}
                        for sk in made), [(sk._lib.live, sk._chord, sk._numeric) for sk in made]


@pytest.mark.parametrize('tol, refuse', [(1e-16, False), (None, True)], ids=['residual', 'pivot'])
def test_the_chord_s_numerics_are_freed_as_the_python_s(tol, refuse, monkeypatch):
    """Every numeric the chord makes is freed where another replaces it --
    the C's as the Python's, and where the loop takes an attempt back
    (`ck_back`: the numeric its Newton made freed, the entry kept) -- so at
    the run's end the numerics live are the solvers' own (`_chord`,
    `_numeric`), counted by a library both call (test_radau_tc's
    `_KLULib`), the fallbacks a tight validation's or a refused refactor's
    (on the values' CRC)."""
    import zlib

    from pycircuit.circuit import linearsolver
    if tol is not None:
        monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RESIDUAL_TOL', tol)
        monkeypatch.setattr(linearsolver.StructuralKLU, 'REFACTOR_RGROWTH_KEEP', float('inf'))

    def fail(ax):
        return refuse and zlib.crc32(ax.tobytes()) % 4 == 0
    made = _counted(monkeypatch, fail)
    kw = {'tend': 8e-9, 'timestep': 2e-10}
    got = []
    for on in (False, True):
        made.clear()
        got.append(_sparse_run(on, **dict(kw)))
        _only_their_own_live(made)
    a, b = got
    assert a[0] == b[0] and a[1] == b[1]
    assert (a[1][9] if tol else a[1][8]) > 3
    assert b[2].get('newton_c:served', 0) > 10


def test_a_core_pattern_outside_the_klu_pattern_declines(monkeypatch):
    """The core's pattern given an entry KLU's does not hold (two drains
    no element joins; the core writes its zero there): the C declines
    (`newton_c:klu`) -- in the Python a nonzero there would go to the
    solver's fallback -- and the run is the Python's."""
    from pycircuit.circuit import _tran_core
    orig = _tran_core._Core.__init__

    def init(self, cir, *a, **k):
        orig(self, cir, *a, **k)
        n = self.n
        extra = cir.get_node_index('d10') * n + cir.get_node_index('d200')
        pat = np.ascontiguousarray(np.append(self.arrays['pat'], extra), dtype=np.int64)
        self.arrays['pat'] = pat
        self.handles.append(self.ffi.from_buffer('int64_t *', pat))
        self.cs.pat = self.handles[-1]
        self.npat += 1
        self.cs.npat = self.npat
    monkeypatch.setattr(_tran_core._Core, '__init__', init)
    kw = {'tend': 4e-9, 'timestep': 2e-10}
    a = _sparse_run(False, **dict(kw))
    b = _sparse_run(True, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1]
    assert b[2].get('newton_c:klu', 0) > 0 and b[2].get('newton_c:sparse', 0) == 0


def test_the_sparse_comparison_sees_a_planted_difference(monkeypatch):
    """Alive: the first drain's diagonal read from the second's place in J
    (the C's maps planted: `kat` in the full J, `kpp` in J packed on the
    core's pattern) -- another run."""
    bind = _tran_newton_c._klu_bind

    def planted(rec, sk):
        if not bind(rec, sk):
            return False
        kat, kpp, n = rec.klu_keep[1], rec.klu_keep[17], rec.n
        cir = planted.cir
        d0, d1 = (cir.get_node_index(k) * (n + 1) for k in ('d0', 'd1'))
        k0, k1 = np.nonzero(kat == d0)[0][0], np.nonzero(kat == d1)[0][0]
        kat[k0], kpp[k0] = d1, kpp[k1]
        return True
    kw = {'tend': 4e-9, 'timestep': 2e-10}
    a = _sparse_run(True, **dict(kw))
    planted.cir = _sparse_chain()
    monkeypatch.setattr(_tran_newton_c, '_klu_bind', planted)
    b = _sparse_run(True, **dict(kw))
    assert a[0] != b[0]


## -- the full Newton's rounding floor (roadmap 197) -------------------------

def _companion_chain(cells):
    """Per cell a VCVS setting `b{k}` to 0.7 V(s{k}) -- `s{k}` a divider's
    node, fed by the cell before -- and 354 pF on `b{k}`: at a femtosecond
    step the capacitor's companion makes the VCVS's current a ~2e-4 A
    difference of ~6e5 A terms, and its update meets the rounding of its
    residual (`nrsolver._within_rounding`).  One cell: a dense run; 16:
    StructuralKLU."""
    from pycircuit.circuit.elements import VCVS
    c = SubCircuit()
    c['v'] = VSin('in', gnd, v=1.65, va=0.1, freq=1e6)
    prev = 'in'
    for k in range(cells):
        c[f'r1{k}'] = R(prev, f's{k}', r=1e3)
        c[f'r2{k}'] = R(f's{k}', gnd, r=3e3)
        c[f'e{k}'] = VCVS(f's{k}', gnd, f'b{k}', gnd, g=0.7)
        c[f'c{k}'] = C(f'b{k}', gnd, c=354e-12)
        prev = f'b{k}'
    return c


@pytest.mark.parametrize('cells', [1, 16])
def test_the_rounding_floor_is_the_python_one(cells, monkeypatch):
    """The full Newton's rounding floor in C (newton.c's `floor_holds`: the
    rows of J^-1 by numpy's dgesv of J^T, or by klu_tsolve on the step's
    numeric): twenty femtosecond steps, the same bytes, statistics and
    warnings as the Python's -- whose Newtons the floor converged."""
    from pycircuit.circuit import nrsolver
    if _tran_newton_c.driver() is None:
        pytest.skip(f'the C solve is off: {_tran_newton_c.STATUS}')
    kw = {'tend': 2e-14, 'timestep': 1e-15, 'fixed_timestep': True,
          'make': {'reltol': 1e-9, 'iabstol': 1e-13, 'vabstol': 1e-12}}
    seen, orig = [], nrsolver._within_rounding

    def within(*a):
        seen.append(orig(*a))
        return seen[-1]
    monkeypatch.setattr(nrsolver, '_within_rounding', within)
    a = _run(lambda: _companion_chain(cells), False, **dict(kw, make=dict(kw['make'])))
    monkeypatch.setattr(nrsolver, '_within_rounding', orig)
    b = _run(lambda: _companion_chain(cells), True, **kw)
    assert a[0] == b[0] and a[1] == b[1] and a[2] == b[2] and a[3] == b[3]
    assert sum(seen) >= 10, seen
    ## (every attempt, the first among them on the dense solve -- roadmap
    ## 269; on the sparse one too, its first solve making the run's numeric)
    assert b[4].get('newton_c:served', 0) == 20, b[4]
    assert (b[4].get('newton_c:sparse', 0) > 0) == (cells > 1), b[4]
    assert b[4].get('newton_c:first_numeric', 0) == (1 if cells > 1 else 0), b[4]


def _widened(cir, iref, st):
    """The structure with four entries no stamp writes (the matrix's
    corners): KLU entries off the core's pattern -- J's +0.0 there."""
    m, rows, cols = st
    have = set(zip(np.asarray(rows).tolist(), np.asarray(cols).tolist()))
    extra = [e for e in ((0, m - 1), (m - 1, 0), (1, m - 2), (m - 2, 1)) if e not in have]
    assert len(extra) == 4
    rows, cols = np.asarray(rows), np.asarray(cols)
    rows = np.concatenate([rows, np.array([e[0] for e in extra], dtype=rows.dtype)])
    cols = np.concatenate([cols, np.array([e[1] for e in extra], dtype=cols.dtype)])
    ## (in the structure's own order: by column, then row)
    order = np.lexsort((rows, cols))
    return m, rows[order], cols[order]


def test_klu_entries_off_the_cores_pattern_are_the_dense_js_zero():
    """The iterations' J packed on the core's pattern (PCX_WANT_PACKED) and
    KLU's values gathered from it: an entry the core's pattern lacks is
    J's +0.0 -- the run on a structure widened by four such entries the
    Python's, its bytes, steps, iterations and solver counts."""
    from pycircuit.circuit.tests.test_radau_tc import _klu
    if _tran_newton_c.driver() is None:
        pytest.skip(f'the C solve is off: {_tran_newton_c.STATUS}')
    from pycircuit.circuit import linearsolver as LS

    def run(on):
        old = _tran_newton_c.ENABLED
        _tran_newton_c.ENABLED = on
        before = _paths.snapshot()
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                tr = Transient(_sparse_chain(), toolkit=circuit.numeric)
                _klu(pattern=_widened)(tr)
                res = tr.solve(tend=4e-9, timestep=2e-10)
        finally:
            _tran_newton_c.ENABLED = old
        sk = tr._get_linearsolver()._choice
        st_ = tr.statistics
        assert type(sk) is LS.StructuralKLU and sk.nnz > 0
        return ((np.asarray(res.x, float).tobytes(), st_.accepted_steps, st_.rejected_steps,
                 st_.newton_iterations),
                (sk.factors, sk.refactors, sk.chord_refactors, sk.chord_factors),
                _paths.since(before))
    a, b = run(False), run(True)
    assert a[:2] == b[:2]
    assert b[2].get('newton_c:sparse', 0) > 10, b[2]


def test_the_pattern_check_is_isin_s_answer():
    """`_klu_bind`'s check (`_tran_newton_c._within`) answers as
    `np.isin(pat_off_reference, kat).all()` -- the core's places inside the
    structure's, one of them missing from it, the structure holding places
    the core has not -- and its hits are the search's: `kpp`'s."""
    rng = np.random.default_rng(7)
    n, iref = 40, 3
    answers = set()
    for trial in range(36):
        pat = np.unique(np.concatenate([rng.integers(0, n * n, 300), np.arange(n) * (n + 1)]))
        pr, pc = np.divmod(pat, n)
        off = pat[(pr != iref) & (pc != iref)]
        extra = rng.integers(0, n * n, 50)
        er, ec = np.divmod(extra, n)
        kat = np.union1d(off, extra[(er != iref) & (ec != iref)])
        if trial % 2:
            kat = kat[kat != off[rng.integers(off.size)]]
        kat = rng.permutation(kat)
        want = bool(np.isin(off, kat).all())
        inside, at, found = _tran_newton_c._within(pat, kat, n, iref)
        assert inside == want, trial
        assert np.array_equal(found, pat[at] == kat)
        answers.add(want)
    assert answers == {True, False}
