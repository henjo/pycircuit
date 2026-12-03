"""The C Newton's vector passes on the pool (newton.c's `nv`, newton.h's
THE VECTOR PASSES ON THE POOL): from `NEWTON_VEC_MIN` entries the
iteration's passes over the vectors -- the reference row's drop and
put-back with the full x's scan, F's drop with -F, the finiteness scans,
the copies (the kept factor's values among them), the step -- split in
blocks across the pool's threads, every byte as one thread makes it.  On
the RC mesh of test_core_pool (68 647 unknowns): a transient on four
threads against one, and the hand-backs -- a non-finite seed (`x`), a
non-finite right-hand side (`bnonfinite`) planted in the C's own copy of
an input on its first call, at a block's first entry and in the last,
partial block -- the same course on both; `pooled` says the pool made the
passes."""
import warnings

import numpy as np
import pytest

from pycircuit.circuit import _paths, _tran_core, _tran_newton_c, spice_import
from pycircuit.circuit.tests.test_core_pool import _mesh

MIN = _tran_newton_c._CODES['NEWTON_VEC_MIN']
BLOCK = _tran_newton_c._CODES['NEWTON_VEC_BLOCK']

pytestmark = pytest.mark.skipif(_tran_newton_c.driver() is None or not _tran_core.pool_address(),
                                reason='the C Newton or the pool did not build')


@pytest.fixture(scope='module')
def mesh(tmp_path_factory):
    """The mesh's netlist and its transient on one thread."""
    path = _mesh(tmp_path_factory.mktemp('mesh') / 'mesh.spice')
    return path, _run(path, 1)


def _run(path, threads, plant=None):
    """The mesh's transient on `threads`: its result's bytes, statistics,
    the Newton's path counts, the passes its contexts made on the pool;
    `plant` (buffer, index): a NaN in the C context's own copy of that input
    on its first call."""
    ffi, cfn, lapack = _tran_newton_c.driver()
    calls, structs = [], []

    def first_planted(s):
        ## (the first call alone, then the real entry back: the C loop binds
        ## the Newton's C by its address when it enters)
        getattr(s, plant[0])[plant[1]] = float('nan')
        calls.append(1)
        _tran_newton_c._driver = (ffi, cfn, lapack)
        return cfn(s)
    init = _tran_newton_c._Ctx.__init__

    def keeping(self, *a, **k):
        init(self, *a, **k)
        structs.append(self.s)
    mp = pytest.MonkeyPatch()
    if plant is not None:
        mp.setattr(_tran_newton_c, '_driver', (ffi, first_planted, lapack))
    mp.setattr(_tran_newton_c._Ctx, '__init__', keeping)
    old = _tran_core.set_threads(threads)
    before = _paths.snapshot()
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
    counts = {k: v for k, v in _paths.since(before).items() if k.startswith('newton_c:')}
    return (np.asarray(res.x, float).tobytes(), np.asarray(res.sweep_values, float).tobytes(),
            (st.accepted_steps, st.rejected_steps, st.newton_iterations), counts,
            sum(int(s.pooled) for s in structs), int(structs[0].n) if structs else 0,
            int(structs[0].iref) if structs else -1)


def test_a_transient_on_four_threads_is_the_one_threads(mesh):
    path, one = mesh
    four = _run(path, 4)
    assert one[5] >= MIN
    assert one[:4] == four[:4]
    assert one[3].get('newton_c:served', 0) > 10
    assert one[4] == 0 and four[4] > 0


@pytest.mark.parametrize('where', ['block', 'last'])
@pytest.mark.parametrize('buf, bail', [('xseed', 'newton_c:bail:x'),
                                       ('u', 'newton_c:bail:bnonfinite')])
def test_a_hand_back_is_the_one_threads(mesh, buf, bail, where):
    """A NaN planted at a block's first entry or in the last block: the
    first C solve hands back as on one thread (the Python repeats it), the
    rest served -- the same bytes and counts."""
    path, base = mesh
    n, r = base[5], base[6]
    k = 2 * BLOCK if where == 'block' else n - 2
    k = k + 1 if k == r else k
    one = _run(path, 1, (buf, k))
    four = _run(path, 4, (buf, k))
    assert one[3].get(bail, 0) == 1, one[3]
    assert one[:4] == four[:4]
    assert four[4] > 0
