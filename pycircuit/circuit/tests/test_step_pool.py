"""The multistep step's remaining vector passes on the pool (pcx_vpool.h;
loop.c's PCOPY / PFINITE, pred.c's motion, clamp and fit rows, sources.c's
values): from `PCX_VPOOL_MIN` entries in blocks across the pool's threads,
every byte as one thread makes it.  On an RC mesh of 262 x 262 nodes with a
pulsed current source at every node (three timings: the PULSE groups), as
the IBM grids are: a transient on four threads against one, and the
sources' C called on its own table at a step's time, one thread against
four -- u(t) the same bytes, and a source whose value is not finite, at a
block's edges and in the last block, the same first bail; `pooled` says
the pool made the passes."""
import math
import warnings

import numpy as np
import pytest

from pycircuit.circuit import (
    _tran_core,
    _tran_loop_c,
    _tran_pred_c,
    _tran_sources,
    spice_import,
)

K = 262
MIN = 65536
BLOCK = 8192
_C = _tran_sources._CODES

pytestmark = pytest.mark.skipif(_tran_loop_c.driver() is None or not _tran_core.pool_address(),
                                reason='the C loop or the pool did not build')


def _netlist(path):
    """The mesh, a capacitor and a pulsed current source at every node."""
    lines = ['* mesh with loads', 'V1 in 0 PULSE(0 1 1e-11 1e-11 1e-11 1e-10 2e-10)', 'Rin in n0_0 10']
    for i in range(K):
        for j in range(K):
            if j + 1 < K:
                lines.append(f'Rh{i}_{j} n{i}_{j} n{i}_{j + 1} 1')
            if i + 1 < K:
                lines.append(f'Rv{i}_{j} n{i}_{j} n{i + 1}_{j} 1')
            lines.append(f'C{i}_{j} n{i}_{j} 0 1e-13')
            td = (1, 2, 3)[(i + j) % 3] * 1e-11
            lines.append(f'I{i}_{j} n{i}_{j} 0 PULSE(0 {1e-6 * (1 + (i * K + j) % 7)} {td} 1e-11 1e-11 '
                         f'5e-11 2e-10)')
    lines += ['.tran 1e-12 3e-11', '.end']
    path.write_text('\n'.join(lines) + '\n')
    return path


def _run(path, threads):
    """The transient on `threads`: its result's bytes and counts, the
    passes the loops', the predictors' and the sources tables' structs made
    on the pool, and the tables."""
    loops, preds, tabs = [], [], []
    bind, new_state, init = _tran_loop_c._bind_buffers, _tran_pred_c.new_state, _tran_sources.Table.__init__

    def binding(run, *a, **k):
        loops.append(run.s)
        return bind(run, *a, **k)

    def making(*a, **k):
        out = new_state(*a, **k)
        preds.append(out[0])
        return out

    def tabling(self, *a, **k):
        init(self, *a, **k)
        tabs.append(self)
    mp = pytest.MonkeyPatch()
    mp.setattr(_tran_loop_c, '_bind_buffers', binding)
    mp.setattr(_tran_pred_c, 'new_state', making)
    mp.setattr(_tran_sources.Table, '__init__', tabling)
    old = _tran_core.set_threads(threads)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            imp = spice_import.import_netlist(str(path), strict=False, merge_shorts=True)
            tr, kw = imp.transient()
            res = tr.solve(**kw)
    finally:
        _tran_core.set_threads(old)
        mp.undo()
    st = tr.statistics
    pooled = tuple(sum(int(s.pooled) for s in group) for group in (loops, preds, [t.s for t in tabs]))
    return (np.asarray(res.x, float).tobytes(), np.asarray(res.sweep_values, float).tobytes(),
            (st.accepted_steps, st.rejected_steps, st.newton_iterations)), pooled, tabs


@pytest.fixture(scope='module')
def mesh(tmp_path_factory):
    path = _netlist(tmp_path_factory.mktemp('loads') / 'loads.spice')
    return path, _run(path, 1)


def test_a_transient_on_four_threads_is_the_one_threads(mesh):
    """The waveforms, the time points and the counts the same bytes; on
    four threads the loop's copies, the predictor's passes and the sources'
    values made on the pool, on one none."""
    path, (one, pooled1, tabs) = mesh
    four, pooled4, _tabs = _run(path, 4)
    assert max(t.ns for t in tabs) >= MIN
    assert one == four
    assert pooled1 == (0, 0, 0)
    assert all(p > 0 for p in pooled4), pooled4


def _u(tab, t, threads):
    """The table's u(t) on `threads`: (status, bad, out bytes)."""
    s = tab.s
    s.nthreads = threads
    try:
        s.mode, s.t = _C['SOURCES_U'], t
        st = tab.cfn(s)
    finally:
        s.nthreads = 1
    return int(st), int(s.bad), tab.out.tobytes()


@pytest.mark.parametrize('t', [0.0, 1.5e-11, 2.6e-11, 1.37e-10])
def test_u_on_four_threads_is_the_one_threads(mesh, t):
    _path, (_one, _p, tabs) = mesh
    tab = max(tabs, key=lambda x: x.ns)
    before = int(tab.s.pooled)
    one, four = _u(tab, t, 1), _u(tab, t, 4)
    assert one == four and one[0] == _C['SOURCES_DONE']
    assert int(tab.s.pooled) == before + 1


@pytest.mark.parametrize('where', ['before', 'at', 'last'])
def test_a_bad_value_bails_at_the_first_as_on_one_thread(mesh, where):
    """A source's v1 and v2 not finite -- a block's last source, its first, the
    last block's -- and another after it: both threads bail at the first,
    in the sources' order."""
    _path, (_one, _p, tabs) = mesh
    tab = max(tabs, key=lambda x: x.ns)
    par, poff, ns = tab.arrays['par'], tab.arrays['poff'], tab.ns
    k = {'before': 3 * BLOCK - 1, 'at': 3 * BLOCK, 'last': ns - 3}[where]
    later = min(k + 2 * BLOCK, ns - 1)
    saved = par.copy()
    try:
        for j in (later, k):
            par[poff[j]] = par[poff[j] + 1] = math.inf      # (v1, v2: every piece)
        one, four = _u(tab, 1.5e-11, 1), _u(tab, 1.5e-11, 4)
    finally:
        par[...] = saved
    assert one[:2] == four[:2] == (_C['SOURCES_BAIL_VALUE'], k)


def _seeded(path, threads, i):
    """The transient on `threads` with a NaN planted at unknown `i` of the C
    loop's own prediction history and last point before its first entry:
    that entry's status and the Newton contexts' statuses right after it."""
    from pycircuit.circuit import _tran_newton_c
    ffi, cfn = _tran_loop_c.driver()
    seen, newtons = [], []

    def planted(s):
        if not seen:
            n = int(s.n)
            for slot in range(_tran_pred_c._CODES['PRED_HIST_MAX']):
                s.hx[slot * n + i] = math.nan
            s.xlast[i] = math.nan
            st = cfn(s)
            seen.append((int(st), [int(x.status) for x in newtons]))
            return st
        return cfn(s)
    init = _tran_newton_c._Ctx.__init__

    def keeping(self, *a, **k):
        init(self, *a, **k)
        newtons.append(self.s)
    mp = pytest.MonkeyPatch()
    mp.setattr(_tran_loop_c, '_driver', (ffi, planted))
    mp.setattr(_tran_newton_c._Ctx, '__init__', keeping)
    old = _tran_core.set_threads(threads)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            imp = spice_import.import_netlist(str(path), strict=False, merge_shorts=True)
            tr, kw = imp.transient()
            res = tr.solve(**kw)
    finally:
        _tran_core.set_threads(old)
        mp.undo()
    return np.asarray(res.x, float).tobytes(), seen


def test_a_non_finite_seed_is_handed_back_before_the_newton(mesh):
    """A NaN at an unknown inside a block that is not the last, planted in
    the loop's own seed: the loop hands the attempt back at the seed's scan
    -- the Newton never evaluates there (no `x` bail of its own) -- on four
    threads as on one, the same run after it."""
    from pycircuit.circuit import _tran_newton_c
    path = mesh[0]
    one = _seeded(path, 1, 3 * BLOCK + 5)
    four = _seeded(path, 4, 3 * BLOCK + 5)
    assert one[0] == four[0]
    for _x, seen in (one, four):
        assert seen and seen[0][0] == _tran_loop_c._CODES['LOOP_BAIL_NEWTON'], seen
        assert _tran_newton_c._CODES['NEWTON_BAIL_X'] not in seen[0][1], seen
