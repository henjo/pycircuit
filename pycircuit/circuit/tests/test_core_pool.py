"""The evaluation core's vector passes on the pool (core.c's `vec_pool`,
core.h's THE VECTOR PASSES ON THE POOL): from `CORE_VEC_MIN` items a
compact group's products, the companion with the residual and the matrix
entries split in blocks across the pool's threads -- every output byte and
every floating-point flag as one thread leaves them, on a circuit past the
minimum in all three (an RC mesh of 262 x 262 nodes imported as the IBM
grids are: one compact group of 136 764 resistors, the capacitors'
companions, the packed sets), call by call for every formula and want,
and over a whole transient; `vec_n` says the pool made them."""
import ctypes
import warnings

import numpy as np
import pytest

from pycircuit.circuit import _tran_core, spice_import

ABI = _tran_core._ABI
CAP = _tran_core._CAP
MIN = CAP['CORE_VEC_MIN']
K = 262

pytestmark = pytest.mark.skipif(_tran_core.driver() is None or not _tran_core.pool_address(),
                                reason='the evaluation core or the pool did not build')

FE_ALL = 0x3d
_LIBM = ctypes.CDLL('libm.so.6')
_LIBM.fetestexcept.argtypes = _LIBM.feclearexcept.argtypes = [ctypes.c_int]


def _mesh(path):
    """A K x K resistor mesh, a capacitor at every node, driven at a
    corner by a pulse through a resistor."""
    lines = ['* mesh', 'V1 in 0 PULSE(0 1 1e-11 1e-11 1e-11 1e-10 2e-10)', 'Rin in n0_0 10']
    for i in range(K):
        for j in range(K):
            if j + 1 < K:
                lines.append(f'Rh{i}_{j} n{i}_{j} n{i}_{j + 1} 1')
            if i + 1 < K:
                lines.append(f'Rv{i}_{j} n{i}_{j} n{i + 1}_{j} 1')
            lines.append(f'C{i}_{j} n{i}_{j} 0 1e-13')
    lines += ['.tran 1e-12 3e-11', '.end']
    path.write_text('\n'.join(lines) + '\n')
    return path


def _transient(path, threads):
    """The mesh's transient on `threads`: its result's bytes, statistics,
    the core's pool counts."""
    old = _tran_core.set_threads(threads)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            imp = spice_import.import_netlist(str(path), strict=False, merge_shorts=True)
            tr, kw = imp.transient()
            res = tr.solve(**kw)
        ## (the run's own core -- packed, inside its circuit's packed scope -- read
        ## before `core_for` makes the scope's outside one)
        rec = tr.__dict__.get('_tran_core')
        vec = None if rec is None or rec[1] is None else rec[1].vec_n.copy()
        core = _tran_core.core_for(tr)
        st = tr.statistics
        return (np.asarray(res.x, float).tobytes(), np.asarray(res.sweep_values, float).tobytes(),
                (st.accepted_steps, st.rejected_steps, st.newton_iterations), vec, tr, core)
    finally:
        _tran_core.set_threads(old)


@pytest.fixture(scope='module')
def mesh(tmp_path_factory):
    path = _mesh(tmp_path_factory.mktemp('mesh') / 'mesh.spice')
    one = _transient(path, 1)
    core = one[5]
    if core is None or not core.npat:
        pytest.skip('the core does not serve the mesh on a pattern')
    return path, one, core, core.ready(one[4].epar)


def test_the_mesh_reaches_every_pass_minimum(mesh):
    _path, _one, core, _T = mesh
    E = [int(core.cs.g_E[g]) for g in range(int(core.cs.ng)) if int(core.cs.g_cmp[g]) >= 0]
    assert core.n >= MIN and core.npat >= MIN and max(E, default=0) >= MIN


def test_a_transient_on_four_threads_is_the_one_threads(mesh):
    """The waveforms, the time points and the counts the same bytes; the
    one-thread run made nothing on the pool, the four-thread run every
    pass."""
    path, one, _core, _T = mesh
    four = _transient(path, 4)
    assert one[:3] == four[:3]
    assert not one[3].any()
    assert (four[3] > 0).all(), four[3]


def _call(core, T, x, want, formula, Cin, threads, rng):
    """One packed call on `threads`: every output's bytes, the bins', the
    flags raised and the pool counts it added."""
    ffi, cfn, _ = _tran_core.driver()
    fb, dptr, n, npat = ffi.from_buffer, core.dptr, core.n, core.npat
    vec = [rng.standard_normal(n) for _ in range(4)]          # q1, q2, iq1, u
    C, Geq, J = np.zeros(npat), np.zeros(npat), np.zeros(npat)
    q, iq, F = np.full(n, 0.25), np.full(n, 0.5), np.full(n, 0.75)
    bits = want | ABI['PCX_WANT_PATTERN'] | ABI['PCX_WANT_SETS']
    a = (0.7, -0.3, 0.05, 1.3e-10, 0.6)
    before = core.vec_n.copy()
    core.cs.nthreads = threads
    try:
        _LIBM.feclearexcept(FE_ALL)
        cfn(core.cs, fb(dptr, x), T, bits, formula, *a, *(fb(dptr, v) for v in vec),
            fb(dptr, Cin), fb(dptr, C), fb(dptr, q), fb(dptr, iq), fb(dptr, Geq), fb(dptr, F),
            fb(dptr, J))
        flags = _LIBM.fetestexcept(FE_ALL)
    finally:
        core.cs.nthreads = 1
        _LIBM.feclearexcept(FE_ALL)
    outs = tuple(a.tobytes() for a in (C, Geq, J, q, iq, F, core.arrays['binGp'],
                                       core.arrays['bini']))
    return outs, flags, core.vec_n - before


#: each pass's want bit (core.c's `bits`: q's 0, always made)
_PASS_BITS = (ABI['PCX_PASS_G'], ABI['PCX_PASS_C'], ABI['PCX_PASS_I'], 0)


def _products(core, want):
    """The compact groups past the minimum whose pass the call makes."""
    cs = core.cs
    return sum(1 for g in range(int(cs.ng))
               if int(cs.g_cmp[g]) >= 0 and int(cs.g_E[g]) >= MIN
               and (not _PASS_BITS[int(cs.g_pass[g])] or want & _PASS_BITS[int(cs.g_pass[g])]))


FORMULAS = ('PCX_FORMULA_GEAR2', 'PCX_FORMULA_EULER', 'PCX_FORMULA_TRAPEZOIDAL',
            'PCX_FORMULA_THETA', 'PCX_FORMULA_PASSES')
WANTS = {'all': 'PCX_WANT_ALL', 'G and I': ('PCX_PASS_G', 'PCX_PASS_I'),
         'C': ('PCX_PASS_C',), 'I': ('PCX_PASS_I',), 'G packed J': ('PCX_PASS_G', 'PCX_WANT_PACKED'),
         'C packed, no G': ('PCX_PASS_C', 'PCX_WANT_PACKED')}


def _want(key):
    names = WANTS[key]
    return ABI[names] if isinstance(names, str) else sum(ABI[k] for k in names)


@pytest.mark.parametrize('formula', FORMULAS)
@pytest.mark.parametrize('wkey', sorted(WANTS))
def test_a_call_on_four_threads_is_the_one_threads(mesh, formula, wkey):
    """At random states (an absurd scale too: the products overflowing),
    every formula and want: each output's bytes and the flags as one
    thread's; the companion, the entries and the products made on the pool
    where the call makes them."""
    _path, _one, core, T = mesh
    want = _want(wkey)
    rng = np.random.default_rng(373)
    for scale in (1.0, 1e305):
        x = rng.uniform(-1.0, 1.0, core.n) * scale
        x[0] = 0.0
        Cin = rng.standard_normal(core.npat) * 1e-14
        one = _call(core, T, x, want, ABI[formula], Cin, 1, np.random.default_rng(7))
        four = _call(core, T, x, want, ABI[formula], Cin, 4, np.random.default_rng(7))
        assert one[:2] == four[:2]
        assert not one[2].any()
        made = formula != 'PCX_FORMULA_PASSES'
        packed = bool(want & ABI['PCX_WANT_PACKED'])
        entries = made and (not packed or bool(want & ABI['PCX_PASS_G']))
        assert four[2][CAP['CORE_VEC_COMPANION']] == int(made)
        assert four[2][CAP['CORE_VEC_ENTRIES']] == int(entries)
        assert four[2][CAP['CORE_VEC_PRODUCTS']] == _products(core, want), four[2]


def test_below_the_minimum_nothing_is_made_on_the_pool():
    """A small circuit's transient on four threads: no vector pass on the
    pool (every gold deck is far below the minimum)."""
    from pycircuit.circuit import circuit
    from pycircuit.circuit.tests.test_loop_c import _mos
    from pycircuit.circuit.transient import Transient
    old = _tran_core.set_threads(4)
    try:
        tr = Transient(_mos(20, cap=1e-13), toolkit=circuit.numeric)
        tr.solve(tend=4e-8, timestep=2e-8)
    finally:
        _tran_core.set_threads(old)
    rec = tr.__dict__.get('_tran_core')
    assert rec is not None and rec[1] is not None and not rec[1].vec_n.any()


@pytest.fixture(scope='module')
def dense():
    """A 300-stage MOS chain's core (test_core_sets' circuit): n x n past
    the minimum, its pattern and every vector under it."""
    from pycircuit.circuit import circuit
    from pycircuit.circuit.tests.test_core_sets import _circuit
    from pycircuit.circuit.transient import Transient
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        tr = Transient(_circuit(300), toolkit=circuit.numeric)
        tr.solve(tend=2e-9, timestep=1e-9)
    core = _tran_core.core_for(tr)
    if core is None:
        pytest.skip('the core does not serve the chain')
    return core, core.ready(tr.epar)


def _dense_call(core, T, x, want, formula, Cin, threads):
    """One call on the full n x n matrices (no pattern) on `threads`."""
    ffi, cfn, _ = _tran_core.driver()
    fb, dptr, n = ffi.from_buffer, core.dptr, core.n
    rng = np.random.default_rng(7)
    vec = [rng.standard_normal(n) for _ in range(4)]
    C, Geq, J = np.zeros(n * n), np.zeros(n * n), np.zeros(n * n)
    q, iq, F = np.full(n, 0.25), np.full(n, 0.5), np.full(n, 0.75)
    before = core.vec_n.copy()
    core.cs.nthreads = threads
    try:
        _LIBM.feclearexcept(FE_ALL)
        cfn(core.cs, fb(dptr, x), T, want, formula, 0.7, -0.3, 0.05, 1.3e-10, 0.6,
            *(fb(dptr, v) for v in vec), fb(dptr, Cin), fb(dptr, C), fb(dptr, q), fb(dptr, iq),
            fb(dptr, Geq), fb(dptr, F), fb(dptr, J))
        flags = _LIBM.fetestexcept(FE_ALL)
    finally:
        core.cs.nthreads = 1
        _LIBM.feclearexcept(FE_ALL)
    return (tuple(a.tobytes() for a in (C, Geq, J, q, iq, F, core.arrays['binG'])), flags,
            core.vec_n - before)


@pytest.mark.parametrize('formula', FORMULAS[:4])
@pytest.mark.parametrize('wkey', ['all', 'G and I', 'C'])
def test_the_full_matrices_entries_on_four_threads_are_the_one_threads(dense, formula, wkey):
    """No pattern: the entries over all n x n (past the minimum, the
    vectors under it) -- Geq, and J where the call makes G -- as one
    thread's, made on the pool."""
    core, T = dense
    assert core.n * core.n >= MIN > core.n
    rng = np.random.default_rng(374)
    x = rng.uniform(-1.0, 1.0, core.n)
    x[0] = 0.0
    Cin = rng.standard_normal(core.n * core.n) * 1e-14
    one = _dense_call(core, T, x, _want(wkey), ABI[formula], Cin, 1)
    four = _dense_call(core, T, x, _want(wkey), ABI[formula], Cin, 4)
    assert one[:2] == four[:2]
    assert not one[2].any()
    assert list(four[2]) == [0, 0, 1]

