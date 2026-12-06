"""Radau's transform Newton in C (`_tran_radau_tc`, speed round 10, B3.3):
the cost transform's simplified Newton loop (`_transform_loop`) in one C
call.  Its stages, the source memo, the kept LU's and the complex solver's
state and the warnings are the Python loop's -- on whole transients and a
PSS, and on one captured step driven from drawn seeds, step sizes and
entering charges; every hand-back (a non-finite stage, a floating-point
exception numpy reports, a singular real factor, a failed refactor, the
residual check, the walk stopping) leaves the Python loop to answer as
before, with no trace; maxiter is the Python's False and an underflow
numpy ignores is served; numpy's complex product read, not assumed, and
SciPy's sparse product too -- where it is the residual check's own a
residual inside the band's product term is decided in C; the inputs
it keeps from step to step set again wherever they change (B3.5); and
the declines.  The real factor on the circuit's StructuralKLU (no dense LU
kept): each solve its sequence, its zero pivots and residual fallbacks, a
nonzero off its pattern declined, its numerics -- and alive."""
import ctypes
import gc
import math
import warnings
import zlib

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from pycircuit.circuit import _hdl_climit, _paths, _tran_tcloop_c, circuit
from pycircuit.circuit import _tran_radau_tc as TC
from pycircuit.circuit import linearsolver as LS
from pycircuit.circuit._tran_radau import _RadauStages
from pycircuit.circuit.analysis import jacobian_structure
from pycircuit.circuit.elements import gnd
from pycircuit.circuit.integrator import RadauIIA3Integrator
from pycircuit.circuit.tests.test_loop_c import _pulsed
from pycircuit.circuit.tests.test_newton_c import _mos_chain
from pycircuit.circuit.tests.test_psp_limit_c import _stage
from pycircuit.circuit.transient import Transient

DBL_MAX = float(np.finfo(float).max)


def _on():
    try:
        LS.ComplexKLUSolver()
    except ImportError as e:
        pytest.skip(f'libklu not available: {e}')
    if TC.driver() is None:
        pytest.skip(f'the transform C is off: {TC.STATUS}')


def _run(build, on, make=None, **kw):
    old = TC.ENABLED
    TC.ENABLED = on
    try:
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter('always')
            warnings.simplefilter('ignore', ResourceWarning)
            tr = _run.last = Transient(build(), toolkit=circuit.numeric,
                                       integrator=RadauIIA3Integrator(), **(make or {}))
            before = _paths.snapshot()
            res = tr.solve(**kw)
            d = _paths.since(before)
    finally:
        TC.ENABLED = old
    st_ = {k: getattr(tr.statistics, k) for k in tr.statistics.__slots__ if 'seconds' not in k}
    return (np.asarray(res.x, float).tobytes(), np.asarray(res.sweep_values, float).tobytes(),
            st_, sorted(str(w.message) for w in W)), d


CASES = {
    'psp': (_stage, {}),
    'psp-transform': (_stage, {'radau_transform': True}),
    'mos-transform': (_mos_chain, {'radau_transform': True}),
    'mos-caps-transform': (lambda: _mos_chain(cap=1e-13), {'radau_transform': True}),
    ## (past the core's fill: its pattern, the end passes on it)
    'pulse-40-transform': (lambda: _pulsed(40), {'radau_transform': True}),
}


@pytest.mark.parametrize('fixed', [True, False], ids=['fixed', 'adaptive'])
@pytest.mark.parametrize('case', list(CASES))
def test_a_radau_transient_is_the_same_with_the_c_off(case, fixed):
    _on()
    build, make = CASES[case]
    kw = {'tend': 6e-7, 'timestep': 2e-8}
    if fixed:
        kw['fixed_timestep'] = True
    a, _da = _run(build, False, make, **dict(kw))
    b, db = _run(build, True, make, **dict(kw))
    assert a[0] == b[0] and a[1] == b[1], 'the solution moved'
    assert a[2] == b[2], ('the statistics moved', a[2], b[2])
    assert a[3] == b[3], 'the warnings moved'
    assert db.get('radau_tc:served', 0) > 0, db


def test_a_radau_pss_is_the_same_with_the_c_off():
    """PSS's default method on a PSP circuit: the transform under 'auto'."""
    _on()
    from pycircuit.circuit.shooting import PSS

    def run(on):
        old = TC.ENABLED
        TC.ENABLED = on
        try:
            with warnings.catch_warnings(record=True) as W:
                warnings.simplefilter('always')
                warnings.simplefilter('ignore', ResourceWarning)
                p = PSS(_stage(), method='radau', reltol=1e-8)
                before = _paths.snapshot()
                p.solve(period=1e-6, timestep=1e-6 / 40, maxiterations=60)
                d = _paths.since(before)
        finally:
            TC.ENABLED = old
        wf = p.waveform
        return (np.asarray(wf[0], float).tobytes(), np.asarray(wf[1], float).tobytes(),
                sorted(str(w.message) for w in W)), d
    a, _da = run(False)
    b, db = run(True)
    assert a == b
    assert db.get('radau_tc:served', 0) > 0, db


## -- one step's loop, captured: drawn seeds, steps and charges -------------------------

def _captured(build=_stage, steps=4, **make):
    """A radau transient on the transform path whose last step's loop was
    kept: the C's arguments, the step's frozen inputs `(Cr, Gr, h)` and a
    copy of the source memo as the loop found it."""
    tr = Transient(build(), toolkit=circuit.numeric, integrator=RadauIIA3Integrator(), **make)
    got = {}
    real_fz = tr._radau_frozen
    real_tc = TC.solve

    def spy_fz(Cr, Gr, h):
        got.update(Cr=np.array(Cr), Gr=np.array(Gr), h=h)
        return real_fz(Cr, Gr, h)

    def spy_tc(tr_, ctx, fz, seed, src, pf, lims, nobypass, reltol, abstol, maxit):
        got.update(ctx=ctx, seed=[np.array(y, dtype=float) for y in seed], src=src,
                   u=dict(tr_.__dict__['_u_memo']), tols=(reltol, abstol, maxit))
        return real_tc(tr_, ctx, fz, seed, src, pf, lims, nobypass, reltol, abstol, maxit)
    tr._radau_frozen = spy_fz
    TC.solve = spy_tc
    try:
        tr.solve(tend=steps * 2e-8, timestep=2e-8, fixed_timestep=True)
    finally:
        TC.solve = real_tc
        del tr._radau_frozen
    assert 'ctx' in got, 'the transform path did not run'
    return tr, got


#: (only this module's captured-step tests read it: a captured transient is
#: recorded against the test that made it)
_CAP = {}


def _cap():
    if 'psp' not in _CAP:
        _CAP['psp'] = _captured()
    return _CAP['psp']


def _seed(dx=None):
    Y = [np.array(y, dtype=float) for y in _cap()[1]['seed']]
    if dx is not None:
        for j, d in dx.items():
            Y[j] = Y[j] + d
    return Y


#: a KLU entry that fails (returns 0), for the C's pointers alone
_FAIL6 = ctypes.CFUNCTYPE(ctypes.c_int, *([ctypes.c_void_p] * 6))(lambda *a: 0)


def _attempt(seed, on, h=None, qn=None, Cr=None, Gr=None, maxit=None, tol=None,
             zero_record=False, fail=None, amat=None, under=None):
    """The captured step's loop from `seed`, as `_rk_step_transformed` runs
    it -- the C, and the Python loop where the C declines or hands back --
    the C on or off, from one state: the source memo as the loop found it,
    a fresh kept LU and a fresh complex solver primed as the step before
    leaves it (the record analysed and factored; its next call refactors).
    The stages' bytes (or the exception, or 'noconv'), the source memo and
    its counts, both factorisations' state, the warnings with their lines;
    and every count.  `amat` the tableau the loop reads (`ctx.Amat`),
    `under` numpy's underflow mode around it."""
    tr, got = _cap()
    ctx = got['ctx']
    reltol, abstol, maxit0 = got['tols']
    h0, qn0, A0 = ctx.h, ctx.qn, ctx.Amat
    h = h0 if h is None else h
    tr.__dict__['_u_memo'] = dict(got['u'])
    zs = tr._radau_zsolver = LS.ComplexKLUSolver()
    old = TC.ENABLED
    before = _paths.snapshot()
    try:
        ctx.h = h
        if qn is not None:
            ctx.qn = qn
        if amat is not None:
            ctx.Amat = amat
        with warnings.catch_warnings(record=True) as W, np.errstate(under=under or 'ignore'):
            warnings.simplefilter('always')
            warnings.simplefilter('ignore', ResourceWarning)
            fz = tr._radau_frozen(got['Cr'] if Cr is None else Cr,
                                  got['Gr'] if Gr is None else Gr, h)
            if fz is not None and fz.prep is not None:
                zs.solve_prepared(fz.prep, np.ones(fz.m, dtype=complex))
                if zero_record:
                    fz.prep[4][:] = 0.0
            if tol is not None:
                zs.REFACTOR_RESIDUAL_TOL = tol
            if fail is not None:
                ## (the C's refactor or solve planted as failing; the Python's
                ## own calls are the library's)
                ref = ctypes.cast(zs._lib.klu_z_refactor, ctypes.c_void_p).value
                sol = ctypes.cast(zs._lib.klu_z_solve, ctypes.c_void_p).value
                bad = ctypes.cast(_FAIL6, ctypes.c_void_p).value
                TC._MOD['klu'] = (zs._lib, bad if fail == 'refactor' else ref,
                                  bad if fail == 'solve' else sol,
                                  ctypes.cast(zs._lib.klu_z_factor, ctypes.c_void_p).value,
                                  ctypes.cast(zs._lib.klu_z_free_numeric, ctypes.c_void_p).value)
            Y = [np.array(y, dtype=float) for y in seed]
            TC.ENABLED = on
            try:
                Yc = TC.solve(tr, ctx, fz, Y, got['src'], None, [], True, reltol, abstol,
                              maxit0 if maxit is None else maxit)
                if Yc is False:
                    out = 'noconv'
                elif Yc is not None:
                    out = [y.tobytes() for y in Yc]
                elif tr._transform_loop(ctx, fz, Y, [None] * 3, [], None, None, reltol,
                                        abstol, maxit0 if maxit is None else maxit):
                    out = [y.tobytes() for y in Y]
                else:
                    out = 'noconv'
            except Exception as e:                             # noqa: BLE001
                out = (type(e).__name__, str(e))
            finally:
                TC.ENABLED = old
                if fail is not None:
                    TC._MOD.pop('klu', None)
    finally:
        ctx.h, ctx.qn, ctx.Amat = h0, qn0, A0
    d = _paths.since(before)
    um = sorted((repr(k), np.asarray(v).tobytes())
                for k, v in tr.__dict__['_u_memo'].items())
    src = {k: v for k, v in d.items() if k.startswith(('umemo:', 'u:', 'src.u:'))}
    fac = None
    if fz is not None:
        fac = (None if fz.lu is None else (fz.lu._info, fz.lu._a[0].tobytes()),
               zs.analyses, zs.factors, zs.refactors, zs.residual_fallbacks,
               zs._fresh is fz.prep)
    return (out, um, src, fac,
            [(w.category.__name__, str(w.message), w.filename, w.lineno) for w in W]), d


def _both(seed, **kw):
    """The captured loop from `seed` with the C off and on: the two
    outcomes and the C run's counts.  A hand-back leaves no trace: every
    count the Python's but the C's own and the once-only ones."""
    _on()
    a, da = _attempt(seed, False, **kw)
    b, db = _attempt(seed, True, **kw)
    if not db.get('radau_tc:served'):
        ## (the factors' C call, `radau.frozen:fold`, counts as the step
        ## size's cache stands: the second attempt finds it made)
        own = lambda d: {k: v for k, v in d.items()
                         if not k.startswith(('radau_tc:', 'once:', 'radau.frozen:fold'))}
        assert own(db) == own(da), (da, db)
    return a, b, db


def _counts(db):
    return {k: v for k, v in db.items() if k.startswith('radau_tc:')}


def _bail(db, why):
    c = _counts(db)
    assert c.get('radau_tc:bail:' + why) == 1 and 'radau_tc:served' not in c, c


def test_the_captured_step_is_served_and_the_pythons():
    a, b, db = _both(_seed())
    assert a == b
    assert _counts(db).get('radau_tc:served') == 1, db
    assert a[3][-1] and a[3][3] >= 1, a[3]          # (the record refactored, and kept)


def test_every_hand_back_answers_as_the_python():
    """Each way the C hands the loop back, planted: the Python loop's
    answer, exception, warnings, memo and factorisations, and the
    hand-back counted."""
    tr, got = _cap()
    n = len(_seed()[0])
    m = n - 1
    ## a non-finite stage: `passes` declines, the Python evaluates
    bad = _seed()
    bad[1][2] = np.nan
    a, b, db = _both(bad)
    assert a == b
    _bail(db, 'nonfinite')
    ## an overflow in the residual: the C's flags; the Python's loop ends at
    ## that non-finite residual (counted in both runs), and numpy prints
    ## nothing (plan 261 L65: it printed from the right-hand side)
    qn = np.where(np.arange(n) % 2, DBL_MAX, -DBL_MAX)
    a, b, db = _both(_seed(), qn=qn)
    assert a == b and db.get('radau.transform:nonfinite') == 1 and not a[4], (a[4], db)
    _bail(db, 'flags')
    ## a singular real factor (its first diagonal entry cancels exactly:
    ## `(gamma/h) 1 + (-(gamma/h))`), the complex one not: numpy's error,
    ## from the Python's first solve
    gam = tr._radau_transform_matrices()[0][0].real / got['ctx'].h
    Gs = np.eye(m)
    Gs[0, 0] = -gam
    a, b, db = _both(_seed(), Cr=np.eye(m), Gr=Gs)
    assert a == b and a[0] == ('LinAlgError', 'Singular matrix'), a[0]
    _bail(db, 'lu')
    ## the record's values zeroed after its factor: KLU's refactor of this
    ## block structure succeeds, its solve is not finite, the residual check
    ## hands back -- and the Python's fallback factor raises
    a, b, db = _both(_seed(), zero_record=True)
    assert a == b and a[0] == ('LinAlgError', 'Singular matrix'), a[0]
    _bail(db, 'residual')
    ## KLU's refactor or solve failing in the C (planted in its pointers
    ## alone; the record not on the structural pattern, where a failed
    ## refactor raises): handed back with nothing left behind, the Python's
    ## answer
    for fail in ('refactor', 'solve'):
        a, b, db = _both(_seed(), fail=fail)
        assert a == b
        _bail(db, 'refactor' if fail == 'refactor' else 'klusolve')


def test_a_residual_failing_outside_the_band_is_served_with_its_fresh_factor():
    """The residual check failing by more than its band (every one: the
    tolerance below zero) is the fallback's, made in C as `solve_prepared`
    makes it -- a fresh factor and the solve again, no check, `_fresh`
    cleared: served, the Python's stages, counts and factorisations."""
    a, b, db = _both(_seed(), tol=-1.0)
    assert a == b and a[3][4] >= 1 and not a[3][-1], a[3]
    assert _counts(db).get('radau_tc:served') == 1, db


def test_maxiter_is_the_pythons_false_not_a_hand_back():
    """A loop that does not converge in maxiter iterations is the Python
    loop's own False (its iterates, so its source memo's hits): served as
    such, and the step raises -- the C does not hand back for the Python
    to repeat every iteration."""
    rng = np.random.default_rng(7)
    n = len(_seed()[0])
    ## (2.0 V scattered: converges in its fifth iteration)
    far = _seed({j: 2.0 * rng.standard_normal(n) for j in range(3)})
    for maxit in (1, 3):
        a, b, db = _both(far, maxit=maxit)
        assert a == b and a[0] == 'noconv', a[0]
        c = _counts(db)
        assert (c.get('radau_tc:noconv') == 1 and c.get('radau_tc:served') == 1
                and c.get('radau_tc:iterations') == maxit
                and not any(k.startswith('radau_tc:bail') for k in c)), c
    assert any(v for k, v in a[2].items() if k == 'umemo:hit'), a[2]


def test_an_underflow_is_served_where_numpy_ignores_it():
    """An underflow in the residual's products (the tableau scaled by
    1e-300: ``h sum A_ij K_j`` subnormal) is not a flag numpy reports under
    its default error state: served, the Python loop's iterates.  Where the
    error state does not ignore it the C declines and the Python warns."""
    _on()
    A0 = _cap()[1]['ctx'].Amat
    amat = A0 * 1e-300
    with np.errstate(under='raise'):
        h = _cap()[1]['ctx'].h
        with pytest.raises(FloatingPointError):
            _ = h * (amat[0, 0] * 1e-4)
    a, b, db = _both(_seed(), amat=amat, maxit=2)
    assert a == b and not a[4], a[4]
    c = _counts(db)
    assert c.get('radau_tc:served') == 1 and not any(k.startswith('radau_tc:bail') for k in c), c
    a, b, db = _both(_seed(), amat=amat, maxit=2, under='warn')
    assert a == b and any('underflow' in w[1] for w in a[4]), a[4]
    c = _counts(db)
    assert c.get('radau_tc:underflow') == 1 and 'radau_tc:served' not in c, c


def test_a_stopped_walk_hands_back_and_is_taken_again():
    """The walk's first entry planted as a stop (its kernel's address 0, so
    every setup takes it): the C hands back (`walkstop`), the Python's walk
    runs the loop's own statement for that element (the same law), and once
    the address is back the next C call takes the tables again and is
    served."""
    _on()
    tr = _cap()[0]
    a, _da = _attempt(_seed(), False)
    w = _hdl_climit._walk_for(tr.cir)
    addr0 = w.addr[0]
    w.addr[0] = 0
    w.F[0] = 0
    try:
        b, db = _attempt(_seed(), True)
    finally:
        w.addr[0] = addr0
        w.F[0] = addr0
    assert a == b
    _bail(db, 'walkstop')
    rec = tr.__dict__['_radau_tc']
    assert rec.walk_ok is None
    c, dc = _attempt(_seed(), True)
    assert c == a and _counts(dc).get('radau_tc:served') == 1, dc


def test_what_the_c_keeps_follows_each_step():
    """The C's kept inputs -- `P` and `V`, the kept LU's addresses, the
    pattern's arrays, KLU's handles -- set again wherever the step's
    change (speed round 10, B3.5): on one context, loops whose step size
    leaves and returns, whose LU is a fresh one while the last one's
    reader lives (a stale address would solve another factor), and whose
    complex factor loses an entry (a stale pattern would mismatch its
    values) -- each the Python loop's, served, and what is kept the
    step's own."""
    _on()
    tr, got = _cap()
    h0 = got['ctx'].h

    def kept():
        rec, zs = tr.__dict__['_radau_tc'], tr._radau_zsolver
        assert rec.p_of is tr._radau_Pc[1] and rec.lu_addr == tr._radau_lu.addr
        assert rec.Ap_obj is zs._csc_last[1] and rec.klu_kk[2:4] == (zs._symbolic, zs._numeric)
        return rec
    marks = []
    for h in (h0, h0 * 0.5, h0 * 0.5, h0):
        a, b, db = _both(_seed(), h=h)
        assert a == b and _counts(db).get('radau_tc:served') == 1, (h, db)
        marks.append(kept().p_of)
    assert marks[1] is not marks[0] and marks[2] is marks[1] and marks[3] is not marks[2]
    ## the last LU's reader alive: the C's LU is another one, at its own address
    addr = kept().lu_addr
    keep = tr._radau_frozen(got['Cr'] * 2.0, got['Gr'], h0)
    assert keep.lu.addr == addr
    a, b, db = _both(_seed())
    assert a == b and _counts(db).get('radau_tc:served') == 1, db
    assert kept().lu_addr != addr and keep.lu._a[0].tobytes() == keep.rf.tobytes()
    ## the complex factor's smallest off-diagonal entry removed: a new pattern
    Cr, Gr = np.array(got['Cr']), np.array(got['Gr'])
    m = Cr.shape[0]
    off = [(abs(Cr[i, j]) + abs(Gr[i, j]), i, j) for i in range(m) for j in range(m)
           if i != j and (Cr[i, j] != 0 or Gr[i, j] != 0)]
    _s, i, j = min(off)
    nnz = int(kept().Ap_obj[-1])
    Cr[i, j] = Gr[i, j] = 0.0
    a, b, db = _both(_seed(), Cr=Cr, Gr=Gr)
    assert a == b and _counts(db).get('radau_tc:served') == 1, db
    assert int(kept().Ap_obj[-1]) == nnz - 1


SCALES = (0.0, 1e-12, 1e-6, 1e-3, 0.05, 0.4, 3.0, 40.0, 1e3, 1e30, 1e150, 1e300)


@settings(deadline=None)
@given(data=st.data())
def test_drawn_seeds_steps_and_charges_are_the_pythons(data):
    _on()
    seed = _seed()
    n = len(seed[0])
    for j in range(3):
        sc = data.draw(st.sampled_from(SCALES))
        if sc:
            for i in data.draw(st.lists(st.integers(0, n - 1), min_size=1, max_size=4)):
                seed[j][i] += sc * data.draw(st.sampled_from((1.0, -1.0, 0.37, -2.5)))
        if data.draw(st.integers(0, 40)) == 0:
            seed[j][data.draw(st.integers(0, n - 1))] = data.draw(
                st.sampled_from((np.nan, np.inf, -np.inf, -0.0)))
    h0 = _cap()[1]['ctx'].h
    h = h0 * data.draw(st.sampled_from((1.0, 1.0, 1.0, 1e-6, 1e-3, 30.0, 1e6, 1e300)))
    qn = None
    if data.draw(st.integers(0, 5)) == 0:
        qn = np.array(_cap()[1]['ctx'].qn, dtype=float)
        qn[data.draw(st.integers(0, n - 1))] = data.draw(st.sampled_from(
            (1e-12, -3.0, 1e300, -DBL_MAX, 1e305)))
    a, b, _db = _both(seed, h=h, qn=qn)
    assert a == b


def test_drawn_seeds_reach_the_c_and_both_its_outcomes():
    """Not vacuous: on a walk of drawn seeds the C serves most loops to
    convergence, over one iteration and several, and some to maxiter (the
    Python's False) -- hand-backs are planted above.  Every eighth loop is
    held to 3 iterations: under PSP's SPICE limiters every draw converges
    inside 11, from seeds of 1e12 V."""
    _on()
    rng = np.random.default_rng(5)
    served = noconv = 0
    iters = set()
    for k in range(48):
        sc = (1e-9, 1e-3, 0.05, 0.5, 2.0, 1e3)[k % 6]
        seed = _seed({j: sc * rng.standard_normal(len(_seed()[0])) for j in range(3)})
        a, b, db = _both(seed, **({'maxit': 3} if k % 8 == 7 else {}))
        assert a == b
        c = _counts(db)
        assert c.get('radau_tc:served') == 1, c
        if c.get('radau_tc:noconv'):
            noconv += 1
        else:
            served += 1
            iters.add(c.get('radau_tc:iterations'))
    assert served >= 24 and noconv >= 1 and len(iters) >= 2, (served, noconv, iters)


## -- numpy's complex product, read ----------------------------------------------------

def test_numpys_complex_product_is_read_not_assumed():
    """`cmul_mode` names the form numpy's own product takes here, and that
    form is numpy's on fresh draws (scalar by vector, every position of
    short vectors, and a real vector cast); the samples it reads tell the
    two forms apart."""
    _on()
    mode = TC.cmul_mode()
    assert mode in (0, 1)
    a, b, _za, _tiny = TC._cmul_samples()
    fused = [math.fma(x.real, y.real, -(x.imag * y.imag)) for x, y in zip(a, b)]
    sep = [x.real * y.real - x.imag * y.imag for x, y in zip(a, b)]
    assert all(f != s for f, s in zip(fused, sep))
    rng = np.random.default_rng(99)
    for L in (1, 2, 3, 5, 6, 7, 9, 16, 17):
        for _ in range(40):
            x = complex(*(rng.standard_normal(2) * 10.0 ** rng.integers(-15, 15, size=2)))
            ys = (rng.standard_normal(L) + 1j * rng.standard_normal(L)) * 10.0 ** rng.integers(
                -15, 15, size=L)
            got = np.complex128(x) * ys
            for t in range(L):
                y = complex(ys[t])
                if mode:
                    want = (math.fma(x.real, y.real, -(x.imag * y.imag)),
                            math.fma(x.real, y.imag, x.imag * y.real))
                else:
                    want = (x.real * y.real - x.imag * y.imag, x.real * y.imag + x.imag * y.real)
                assert TC._same((float(got[t].real), float(got[t].imag)), want), (x, y)


def _mv_of(form):
    """A `csc_matvec` that makes its product in `form` -- 'check' the
    residual check's own, 'fused' its products fused, 'split' a product's
    two halves added one at a time, 'reversed' the columns last to first --
    in Python floats, into `Yx` as SciPy's does."""
    def mv(n_row, n_col, Ap, Ai, Ax, Xx, Yx):
        cols = range(n_col - 1, -1, -1) if form == 'reversed' else range(n_col)
        for j in cols:
            xr, xi = float(Xx[j].real), float(Xx[j].imag)
            for k in range(int(Ap[j]), int(Ap[j + 1])):
                i = int(Ai[k])
                ar, ai = float(Ax[k].real), float(Ax[k].imag)
                yr, yi = float(Yx[i].real), float(Yx[i].imag)
                if form == 'fused':
                    yr += math.fma(ar, xr, -(ai * xi))
                    yi += math.fma(ar, xi, ai * xr)
                elif form == 'split':
                    yr += ar * xr
                    yr -= ai * xi
                    yi += ar * xi
                    yi += ai * xr
                else:
                    yr += ar * xr - ai * xi
                    yi += ar * xi + ai * xr
                Yx[i] = complex(yr, yi)
    return mv


def test_scipys_product_is_read_not_assumed():
    """`product_exact` says whether this process's SciPy `csc_matvec` makes
    the residual check's own product, bit for bit, on `_product_samples` --
    which a product fused, added in halves or taken in another column order
    fails: each such `csc_matvec` is told apart, the check's own form
    passes, and without SciPy's the band stays whole."""
    _on()
    assert TC.product_exact() == TC._makes_the_c_product(LS._csc_matvec())
    assert TC._makes_the_c_product(_mv_of('check'))
    for form in ('fused', 'split', 'reversed'):
        assert not TC._makes_the_c_product(_mv_of(form)), form
    n, Ap, Ai, _data, _x = TC._product_samples()
    assert len(set(np.diff(Ap).tolist())) > 1 and min(np.bincount(Ai, minlength=n)) >= 2


def test_a_product_of_another_form_keeps_the_band_whole(monkeypatch):
    """Where SciPy has no `csc_matvec`, or one making another product, the
    band keeps its product term (`exact` 0), whatever the record."""
    _on()
    for mv in (None, _mv_of('fused')):
        monkeypatch.setattr(TC, '_MOD', {k: v for k, v in TC._MOD.items()
                                         if k not in ('exact', 'mv', 'csc_dot')})
        monkeypatch.setitem(LS._NPLU, 'mv', mv)
        assert TC.product_exact() is False and TC.records_exact() == 0
        monkeypatch.undo()
    assert TC.records_exact() == int(TC.product_exact())


def _residuals(seed):
    """Each residual `solve_prepared` checks in the Python loop's run of the
    captured step from `seed`: ``max|A x - b| / max(max|b|, 1e-300)``."""
    seen = []
    real = LS.ComplexKLUSolver.solve_prepared

    def spy(self, prep, b):
        x = real(self, prep, b)
        rhs = np.asarray(b, dtype=np.complex128).ravel()
        seen.append(float(np.abs(prep[0](x) - rhs).max()) / max(float(np.abs(rhs).max()), 1e-300))
        return x
    LS.ComplexKLUSolver.solve_prepared = spy
    try:
        _attempt(seed, False)
    finally:
        LS.ComplexKLUSolver.solve_prepared = real
    return seen


def test_a_residual_inside_the_products_band_is_decided_in_c(monkeypatch):
    """A residual far inside the tolerance that the band's product term
    cannot decide -- as the fold's cancellation leaves on gm19, mux8 and
    voter25 -- is decided in C where SciPy's product is the check's own: the
    step served, the Python's answer; with the whole band (the product not
    read as the check's) handed back, the Python's answer again."""
    _on()
    if not TC.product_exact():
        pytest.skip("this SciPy's product is not the residual check's own")
    tol = 2.0 * max(_residuals(_seed()))
    a, b, db = _both(_seed(), tol=tol)
    assert a == b and db.get('radau_tc:served') == 1, db
    monkeypatch.setitem(TC._MOD, 'exact', False)
    a2, b2, db2 = _both(_seed(), tol=tol)
    assert a2 == b2 == a
    _bail(db2, 'residual')


def test_a_failing_residual_inside_the_band_is_the_pythons():
    """The tolerance a few ulps under the step's largest residual: that
    residual fails by less than the band -- not decided in C, handed back,
    the Python's fallback; the Python's answer."""
    _on()
    tol = max(_residuals(_seed())) * (1.0 - 4.0 * np.finfo(float).eps)
    a, b, db = _both(_seed(), tol=tol)
    assert a == b
    _bail(db, 'residual')


def test_a_product_of_neither_form_turns_the_path_off(monkeypatch):
    _on()
    monkeypatch.setattr(TC, 'STATUS', TC.STATUS)
    monkeypatch.setitem(TC._MOD, 'cmul', None)
    monkeypatch.setattr(TC, '_driver', None)
    assert TC.driver() is None and 'neither form' in TC.STATUS
    monkeypatch.undo()
    assert TC.driver() is not None


## -- the declines ---------------------------------------------------------------------

def _declined(why, **kw):
    a, b, db = _both(_seed(), **kw)
    assert a == b
    return _counts(db).get('radau_tc:' + why, 0)


def test_the_declines(monkeypatch):
    """Before anything is touched: a patched piece of the loop, an instance
    shadow, a provided function, a stateful limiter, a bypass, a solver not
    analysed for the record, a singular kept LU -- each counted, the Python
    loop's answer."""
    _on()
    tr, got = _cap()
    ctx = got['ctx']
    reltol, abstol, maxit = got['tols']
    ## (the source memo as the loop found it: a finished run drops its own)
    tr.__dict__['_u_memo'] = dict(got['u'])
    fz = tr._radau_frozen(got['Cr'], got['Gr'], ctx.h)
    Y = _seed()

    def no(why, *a, **kw):
        before = _paths.snapshot()
        assert TC.solve(*a, **kw) is None
        assert _paths.since(before).get('radau_tc:' + why) == 1, _paths.since(before)
    args = (tr, ctx, fz, Y, got['src'])
    no('frozen', tr, ctx, None, Y, got['src'], None, [], True, reltol, abstol, maxit)
    no('pf', *args, lambda t: 0.0, [], True, reltol, abstol, maxit)
    no('stateful', *args, None, [object()], True, reltol, abstol, maxit)
    no('bypass', *args, None, [], False, reltol, abstol, maxit)
    ## a solver whose numeric is not of the record's pattern (fresh)
    tr._radau_zsolver = LS.ComplexKLUSolver()
    fz2 = tr._radau_frozen(got['Cr'], got['Gr'], ctx.h)
    no('klu', tr, ctx, fz2, Y, got['src'], None, [], True, reltol, abstol, maxit)
    ## a kept LU found singular
    fz2.zs.solve_prepared(fz2.prep, np.ones(fz2.m, dtype=complex))
    fz2.lu._info = 2
    no('lu', tr, ctx, fz2, Y, got['src'], None, [], True, reltol, abstol, maxit)
    fz2.lu._info = None
    ## a patched piece of the loop, on the class or on the instance
    real = _RadauStages._transform_loop
    monkeypatch.setattr(_RadauStages, '_transform_loop', lambda self, *a: real(self, *a))
    no('patched', tr, ctx, fz2, Y, got['src'], None, [], True, reltol, abstol, maxit)
    monkeypatch.undo()
    tr._transform_loop = tr._transform_loop
    try:
        no('shadow_tr', tr, ctx, fz2, Y, got['src'], None, [], True, reltol, abstol, maxit)
    finally:
        del tr._transform_loop
    monkeypatch.setattr(TC, 'ENABLED', False)
    no('off', tr, ctx, fz2, Y, got['src'], None, [], True, reltol, abstol, maxit)


def test_a_subclass_declines():
    _on()

    class T2(Transient):
        pass
    tr = T2(_stage(), toolkit=circuit.numeric, integrator=RadauIIA3Integrator())
    before = _paths.snapshot()
    tr.solve(tend=1e-7, timestep=2e-8, fixed_timestep=True)
    d = _paths.since(before)
    assert d.get('radau_tc:class', 0) > 0 and 'radau_tc:served' not in d, d


## -- the real factor on the circuit's structural KLU ------------------------------------

class _KLULib:
    """A StructuralKLU's library as the Python and the C both call it (the
    C binds these entries): its numerics counted -- `live`, made by
    klu_factor and not yet freed -- and its klu_refactor failing, as KLU
    reports a zero pivot, on the values `fail` picks (a function of the
    values alone: a stop's repeat meets the same)."""

    def __init__(self, sk, fail=None):
        lib, nnz = sk._lib, sk.nnz
        self._lib, self.live = lib, set()
        ip, dp = ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double)
        vp = ctypes.c_void_p

        @ctypes.CFUNCTYPE(vp, ip, ip, dp, vp, vp)
        def factor(Ap, Ai, Ax, sym, common):
            num = lib.klu_factor(Ap, Ai, Ax, sym, common)
            if num:
                self.live.add(num)
            return num

        @ctypes.CFUNCTYPE(ctypes.c_int, ip, ip, dp, vp, vp, vp)
        def refactor(Ap, Ai, Ax, sym, num, common):
            if fail is not None and fail(np.ctypeslib.as_array(Ax, (nnz,))):
                return 0
            return lib.klu_refactor(Ap, Ai, Ax, sym, num, common)

        @ctypes.CFUNCTYPE(ctypes.c_int, vp, vp)
        def free(handle, common):
            self.live.discard(ctypes.c_void_p.from_address(handle).value)
            return lib.klu_free_numeric(handle, common)
        self.klu_factor, self.klu_refactor, self.klu_free_numeric = factor, refactor, free

    def __getattr__(self, name):
        return getattr(self._lib, name)


class _ZKLULib:
    """A ComplexKLUSolver's library as the Python and the C both call it:
    its numerics counted -- `live`, made by klu_z_factor and not yet freed;
    `made`, the factors made -- and its klu_z_refactor failing, as KLU reports a zero pivot, on the
    values `fail` picks (of the structural record's `nnz` complex values:
    a function of the values alone, so a hand-back's repeat meets the
    same)."""

    def __init__(self, zs, nnz, fail=None):
        lib = zs._lib
        self._lib, self.live = lib, set()
        ip, dp = ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double)
        vp = ctypes.c_void_p

        self.made = 0

        @ctypes.CFUNCTYPE(vp, ip, ip, dp, vp, vp)
        def factor(Ap, Ai, Ax, sym, common):
            num = lib.klu_z_factor(Ap, Ai, Ax, sym, common)
            self.made += 1
            if num:
                self.live.add(num)
            return num

        @ctypes.CFUNCTYPE(ctypes.c_int, ip, ip, dp, vp, vp, vp)
        def refactor(Ap, Ai, Ax, sym, num, common):
            if fail is not None and fail(np.ctypeslib.as_array(Ax, (2 * nnz,))):
                return 0
            return lib.klu_z_refactor(Ap, Ai, Ax, sym, num, common)

        @ctypes.CFUNCTYPE(ctypes.c_int, vp, vp)
        def free(handle, common):
            self.live.discard(ctypes.c_void_p.from_address(handle).value)
            return lib.klu_z_free_numeric(handle, common)
        self.klu_z_factor, self.klu_z_refactor, self.klu_z_free_numeric = factor, refactor, free

    def __getattr__(self, name):
        return getattr(self._lib, name)


def _zklu(fail=None, tol=None):
    """A `_klu()` setup with the transform's complex solver made before the
    run, its library a `_ZKLULib` (the complex record on the structural
    pattern: a failed refactor a zero pivot, the fresh factor's); `tol` its
    residual tolerance."""
    real = _klu()

    def setup(tr):
        real(tr)
        sk = tr.par.linearsolver._select(np.eye(tr.cir.n - 1))
        zs = tr._radau_zsolver = LS.ComplexKLUSolver()
        zs._lib = _ZKLULib(zs, sk.nnz, fail)
        if tol is not None:
            zs.REFACTOR_RESIDUAL_TOL = tol
    return setup


def _zklu_state(tr):
    """The complex solver as the run left it -- its counts; its numerics
    live and whether the one live is the one it holds -- or None where it
    is not a `_zklu` one."""
    zs = tr.__dict__.get('_radau_zsolver')
    if zs is None or type(zs._lib) is not _ZKLULib:
        return None
    return ((zs.analyses, zs.factors, zs.refactors, zs.residual_fallbacks, zs.pivot_fallbacks,
             zs.analyses_freed, zs.factors_freed),
            (len(zs._lib.live), zs._lib.live == {zs._numeric}))


def _klu_chain():
    """The pulsed MOSFET chain at 40 stages: 45 unknowns, sparse enough for
    the structural KLU (`_klu`)."""
    return _pulsed(40)


def _klu(fail=None, tol=None, pattern=None, grow=False):
    """A setup putting the transient on an AutoSolver of its own whose
    choice is the circuit's StructuralKLU (the analyses' floor is 250
    unknowns): the transform's real factor on KLU, chosen before the run,
    its library a `_KLULib`; `tol` its residual tolerance -- the refactors
    it refuses kept on their growth where `grow` (THE REFACTOR KEPT ON ITS
    GROWTH), none else --, `pattern(cir, iref, structure)` the structure it
    is given."""
    def setup(tr):
        cir, iref = tr.cir, tr.irefnode

        def structure():
            st = jacobian_structure(cir, iref)
            return st if pattern is None else pattern(cir, iref, st)
        ls = tr.par.linearsolver = LS.AutoSolver(structure=structure, structural_min_n=8)
        sk = ls._select(np.eye(cir.n - 1))
        assert type(sk) is LS.StructuralKLU
        sk._lib = _KLULib(sk, fail)
        if tol is not None:
            sk.REFACTOR_RESIDUAL_TOL = tol
            if not grow:
                sk.REFACTOR_RGROWTH_KEEP = np.inf        # (none kept on its growth)
    return setup


def _crc(k):
    """A `_KLULib` failure: the refactors whose values' CRC is 0 mod `k`."""
    return lambda ax: zlib.crc32(ax.tobytes()) % k == 0


def _without_gm0(cir, iref, st):
    """The structure without the first MOSFET's gm (row d0, column g0): a
    nonzero off the pattern while the pulse holds it on."""
    m, rows, cols = st
    r, c = (cir.get_node_index(cir.get_node(nm), refnode=gnd) for nm in ('d0', 'g0'))
    keep = ~((rows == r) & (cols == c))
    assert int((~keep).sum()) == 1
    return m, rows[keep], cols[keep]


def _klu_state(tr):
    """The real factor's solver as the run left it -- its counts; its
    numerics live and whether the one live is the one it holds -- or None
    where it is not a `_klu` one."""
    sk = getattr(tr._get_linearsolver(), '_choice', None)
    if type(sk) is not LS.StructuralKLU or type(sk._lib) is not _KLULib:
        return None
    return ((sk.refactors, sk.factors, sk.pivot_fallbacks, sk.residual_fallbacks, sk.foreign,
             sk.analyses, sk.residual_kept), (len(sk._lib.live), sk._lib.live == {sk._numeric}))


#: (the pulse's corners on the KLU chain)
_KLU_PULSE = {'tend': 4e-8, 'timestep': 2.5e-10}


def _klu_run(on, setup, **kw):
    """The KLU chain's run, `setup` one of `_klu`'s, the transform Newton's
    C on or off and the C stepping loop off (its twins: test_tcloop_c): the
    bytes, statistics, warnings and the solver's state; the paths."""
    old = TC.ENABLED, _tran_tcloop_c.ENABLED
    TC.ENABLED, _tran_tcloop_c.ENABLED = on, False
    gc.collect()
    try:
        with warnings.catch_warnings(record=True) as W:
            warnings.simplefilter('always')
            warnings.simplefilter('ignore', ResourceWarning)
            tr = Transient(_klu_chain(), toolkit=circuit.numeric,
                           integrator=RadauIIA3Integrator(), radau_transform=True)
            setup(tr)
            before = _paths.snapshot()
            res = tr.solve(**kw)
            d = _paths.since(before)
    finally:
        TC.ENABLED, _tran_tcloop_c.ENABLED = old
    st_ = {k: getattr(tr.statistics, k) for k in tr.statistics.__slots__ if 'seconds' not in k}
    return (np.asarray(res.x, float).tobytes(), np.asarray(res.sweep_values, float).tobytes(),
            st_, sorted(str(w.message) for w in W), _klu_state(tr), _zklu_state(tr)), d


@pytest.mark.parametrize('name, setup, fixed', [
    ('fixed', _klu(), True),
    ('adaptive', _klu(), False),
    ('residual-every', _klu(tol=-1.0), False),
    ('residual-some', _klu(tol=1e-16), True),
    ('kept-every', _klu(tol=-1.0, grow=True), False),
    ('zero-pivots', _klu(fail=_crc(3)), False),
])
def test_the_real_factor_on_klu_is_the_same_with_the_c_off(name, setup, fixed):
    """The transform's real factor on the circuit's StructuralKLU: each of
    the Newton's real solves in C as `StructuralKLU.solve` makes it -- the
    refactor on the numeric it holds, a zero pivot's and a failed residual's
    fresh factor, the sparse verdict and the dense one -- the run the Python
    loop's: bytes, statistics, warnings, the solver's counts, one numeric
    left and the solver's."""
    _on()
    kw = dict(_KLU_PULSE, fixed_timestep=fixed)
    a, da = _klu_run(True, setup, **kw)
    b, _db = _klu_run(False, setup, **kw)
    assert a == b
    assert da.get('radau_tc:served', 0) > 10, da
    real, numerics = a[4]
    assert numerics == (1, True), numerics
    if name == 'residual-every':
        assert real[3] == real[0] > 0, real
    if name == 'residual-some':
        assert 0 < real[3] < real[0], real
    if name == 'kept-every':
        assert real[6] >= real[0] > 0 and real[3] == 0, real
    if name == 'zero-pivots':
        assert real[2] > 0, real


@pytest.mark.parametrize('name, setup', [
    ('zero-pivots', _zklu(fail=_crc(3))),
    ('residual-every', _zklu(tol=-1.0)),
    ('residual-some', _zklu(tol=3e-16)),
    ('both', _zklu(fail=_crc(5), tol=3e-16)),
])
def test_the_complex_factors_fresh_factors_are_served_and_the_pythons(name, setup):
    """The complex factor on the structural pattern, its refactors failing
    as zero pivots on a third of the records (or a fifth), its residual
    check failing everywhere or somewhere: each fresh factor made in C as
    `solve_prepared` makes it -- not handed back -- the run the Python
    loop's: bytes, statistics, warnings, both solvers' counts, one complex
    numeric left and the solver's."""
    _on()
    a, da = _klu_run(True, setup, **_KLU_PULSE)
    b, _db = _klu_run(False, setup, **_KLU_PULSE)
    assert a == b
    assert da.get('radau_tc:served', 0) > 10, da
    assert not any(k in da for k in ('radau_tc:bail:refactor', 'radau_tc:bail:residual',
                                     'radau_tc:bail:zfactor')), da
    cz, numerics = a[5]
    assert numerics == (1, True), numerics
    if name in ('zero-pivots', 'both'):
        assert cz[4] > 0, cz
    if name == 'residual-every':
        assert cz[3] > 0 and cz[3] == cz[2] - cz[4], cz
    if name in ('residual-some', 'both'):
        assert 0 < cz[3] < cz[2], cz
    assert cz[6] == cz[1] - 1, cz


def _rk_solve_failing(monkeypatch, every):
    """The step's C (its record's struct) planted: its real factor's KLU
    solves made, every `every`-th said failed -- the C hands that call back
    (RADAU_TC_BAIL_KLUREAL); the Python's own solves untouched."""
    bind = TC._rk_bind
    sig = 'int(void *, void *, int, int, double *, void *)'
    calls, done = [], {}

    def planted(rec, sk, fz):
        ok = bind(rec, sk, fz)
        if ok and id(rec.s) not in done:
            k = rec.s.rk
            real = rec.ffi.cast(sig.replace('int(', 'int(*)(', 1), k.klu_solve)

            def solve(sym, num, n, nrhs, B, common):
                r = real(sym, num, n, nrhs, B, common)
                calls.append(1)
                return r if len(calls) % every else 0
            cb = rec.ffi.callback(sig, solve)
            done[id(rec.s)] = (cb, real, rec)
            k.klu_solve = rec.ffi.cast('void *', cb)
        return ok
    monkeypatch.setattr(TC, '_rk_bind', planted)


def test_a_hand_back_after_a_fresh_complex_factor_leaves_the_one_found(monkeypatch):
    """The complex refactors failing as zero pivots on a third of the
    records, the step's C real solves said failed at every second call, on
    a fixed grid (no early abort: a step's first call is no one-iteration
    probe, so a call's zero pivot and a later failed solve meet): the calls
    handed back after a fresh factor leave the numeric they found -- freed
    what they made, counted only its own refactor -- and the Python's repeat
    makes the same factors again; the run the Python's, both solvers'
    counts, one complex numeric left.  The calls that made a fresh factor
    and handed back are counted (the reach)."""
    _on()
    _rk_solve_failing(monkeypatch, 2)
    drv, libs, reach = TC.driver(), [], []
    real_init = _ZKLULib.__init__

    def init(self, *a, **k):
        real_init(self, *a, **k)
        libs.append(self)

    def call(s):
        made = libs[-1].made
        st = drv[1](s)
        if st not in (TC._CODES['RADAU_TC_CONVERGED'], TC._CODES['RADAU_TC_MAXITER']):
            reach.append(libs[-1].made != made)
        return st
    monkeypatch.setattr(_ZKLULib, '__init__', init)
    monkeypatch.setattr(TC, '_driver', (drv[0], call) + tuple(drv[2:]))
    kw = dict(_KLU_PULSE, fixed_timestep=True)
    a, da = _klu_run(True, _zklu(fail=_crc(3)), **kw)
    monkeypatch.undo()
    b, _db = _klu_run(False, _zklu(fail=_crc(3)), **kw)
    assert a == b
    assert sum(reach) > 3 and da.get('radau_tc:served', 0) > 10, (sum(reach), da)
    cz, numerics = a[5]
    assert numerics == (1, True) and cz[4] > 0, a[5]


def test_a_nonzero_off_the_klu_pattern_is_declined():
    """The structure given without the first MOSFET's gm: while the pulse
    holds it on, the real factor has a nonzero off the pattern -- `_ours`
    sends it to the fallback solver and the C declines that step (counted);
    the others served; the same run."""
    _on()
    setup = _klu(pattern=_without_gm0)
    a, da = _klu_run(True, setup, **_KLU_PULSE)
    b, _db = _klu_run(False, setup, **_KLU_PULSE)
    assert a == b
    assert da.get('radau_tc:klu_foreign', 0) > 0 and da.get('radau_tc:served', 0) > 10, da
    assert a[4][0][4] > 0, a[4]


def test_the_klu_values_a_hair_off_is_another_run(monkeypatch):
    """Alive: every nonzero of the real factor's values at the pattern a ulp
    up in the C -- another run.  (One entry's ulp is not seen: the
    simplified Newton's answer is its residual's, the factor only steers
    it; the first, the supply's node, not at all -- its source's branch
    fixes that voltage.)"""
    _on()
    a, _ = _klu_run(False, _klu(), **_KLU_PULSE)
    bind = TC._rk_bind

    def planted(rec, sk, fz):
        ok = bind(rec, sk, fz)
        if ok:
            ax = rec.rk_keep[3]
            nz = ax != 0.0
            ax[nz] = np.nextafter(ax[nz], np.inf)
        return ok
    monkeypatch.setattr(TC, '_rk_bind', planted)
    b, db = _klu_run(True, _klu(), **_KLU_PULSE)
    assert db.get('radau_tc:served', 0) > 10 and (a[0] != b[0] or a[1] != b[1])


def _on_threads(build, make, threads, monkeypatch, **kw):
    """One transform-path run on `threads` threads (`_tran_core.THREADS`), the
    C stepping loop off -- each step's own C call: `(what it made, the
    counts, the first iterations the pool paired)`."""
    from pycircuit.circuit import _tran_core
    with monkeypatch.context() as mp:
        mp.setattr(_tran_core, 'THREADS', threads)
        mp.setattr(_tran_tcloop_c, 'ENABLED', False)
        out, d = _run(build, True, make, **kw)
        tr = _run.last
    ctx = tr.__dict__.get('_radau_tc')
    return out, d, (0 if ctx is None else int(ctx.s.paired))


@pytest.mark.parametrize('case', ['mos-transform', 'pulse-40-transform'])
def test_the_two_factors_side_by_side_are_one_after_the_other(case, monkeypatch):
    """The step's first iteration's real solve and complex refactor as one
    job of the pool (radau_tc.c's `tf_pair`, four threads): the run's bytes,
    statistics, warnings and counts those of the same run on one thread,
    where they are made one after the other -- and the pool made them."""
    _on()
    build, make = CASES[case]
    ## (the corner cut off: the pulse's corners give the pool its paired
    ## first iterations, which the cut's short first steps smooth away)
    make = dict(make or {}, corner_cut=0.0)
    kw = {'tend': 6e-7, 'timestep': 2e-8}
    a, da, pa = _on_threads(build, make, 1, monkeypatch, **kw)
    b, db, pb = _on_threads(build, make, 4, monkeypatch, **kw)
    assert a == b
    assert {k: v for k, v in da.items() if 'pool' not in k} == {k: v for k, v in db.items()
                                                                if 'pool' not in k}
    assert pa == 0 and pb > 0 and db.get('radau_tc:served', 0) > 0, (pa, pb, db)


def test_a_hand_back_beside_the_pools_refactor_answers_as_the_python(monkeypatch):
    """The captured step with its first iteration's two factors side by side
    on the pool (four threads): served, the Python's answer; a singular real
    factor -- the complex refactor made beside it and not counted, the
    Python refactoring before its use -- and the refactor failing, each
    handed back with the Python's answer, counts and factorisations; and
    the pool made them."""
    _on()
    from pycircuit.circuit import _tran_core
    pool = _tran_core.pool_address()
    if not pool:
        pytest.skip('no pool')
    tr, got = _cap()
    ## (the step's C context made again on four threads, the captured one
    ## put back after)
    monkeypatch.setattr(_tran_core, 'THREADS', 4)
    monkeypatch.delitem(tr.__dict__, '_radau_tc', raising=False)
    paired = []

    def both(**kw):
        out = _both(_seed(), **kw)
        rec = tr.__dict__['_radau_tc']
        assert int(rec.s.nthreads) == 4
        paired.append(int(rec.s.paired))
        return out
    a, b, db = both()
    assert a == b and db.get('radau_tc:served') == 1, db
    m = len(_seed()[0]) - 1
    gam = tr._radau_transform_matrices()[0][0].real / got['ctx'].h
    Gs = np.eye(m)
    Gs[0, 0] = -gam
    a, b, db = both(Cr=np.eye(m), Gr=Gs)
    assert a == b and a[0] == ('LinAlgError', 'Singular matrix'), a[0]
    _bail(db, 'lu')
    a, b, db = both(fail='refactor')
    assert a == b
    _bail(db, 'refactor')
    assert paired == sorted(paired) and paired[-1] >= 3, paired
