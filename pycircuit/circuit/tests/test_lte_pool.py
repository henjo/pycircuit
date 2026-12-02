"""The error test's passes on the pool (`lte.c`, lte.h's THE PASSES ON THE
POOL): from `LTE_POOL_MIN` unknowns the passes over the vectors split in
blocks across the pool's threads -- the C with four threads against the C
with one and against numpy's chain, bit for bit, and its hand-backs the
same, at a size above the minimum.

J^-1 Eg by the factors in hand (`lu_mode` KLU) with a solve of this test's
own (cffi's callback: half of Eg, exact), so no matrix of that size is
made; the chain past the solve is `StepController._max_error`'s
(`test_lte_c` pins it to the Python at small sizes).  A block is
`LTE_POOL_BLOCK` unknowns: the cases put the reference row, the node
group's end and each hand-back's entry on a block's edges and inside the
last, partial block."""
import numpy as np
import pytest

from pycircuit.circuit import _tran_core, _tran_lte_c

_C = _tran_lte_c._CODES
BLOCK, MIN = _C['LTE_POOL_BLOCK'], _C['LTE_POOL_MIN']
N = 9 * BLOCK + 1234                 # (ten blocks, the last partial)

pytestmark = pytest.mark.skipif(_tran_lte_c.driver() is None or not _tran_core.pool_address(),
                                reason='no C error test or no pool')


def _inputs(n, seed, kind):
    rng = np.random.default_rng(seed)
    q = rng.normal(size=(4, n)) * 1e-12
    return {'xc': rng.normal(size=n), 'xl': rng.normal(size=n), 'q': q[0], 'ql': q[1:],
            'iq1': rng.normal(size=n) * 1e-3, 'run': np.abs(rng.normal(size=n)) * 2.0,
            'abst': rng.uniform(1e-9, 1e-6, size=n), 'mask': (rng.uniform(size=n) > 0.1) * 1.0,
            'charge': (rng.uniform(size=n) > 0.5) * 1.0, 'kind': kind,
            'h': (1e-11, 1.3e-11, 0.7e-11)}


def _scalars(d):
    h1, h2, h3 = d['h']
    s12, s23 = h1 + h2, h2 + h3
    coef = -0.5 * h1 if d['kind'] == 'euler' else -h1 * (h1 + h2)
    return h1, h2, h3, s12, s23, s12 + h3, coef


def _c(d, opts, threads, inf_at=None):
    """`(status, err hex, out bytes, pooled)` of one C call."""
    ffi, cfn, dgesv = _tran_lte_c.driver()
    n = len(d['xc'])
    ctx = _tran_lte_c._Ctx(ffi, dgesv, n, opts['iref'])
    s, buf = ctx.s, ctx.buf
    for k in ('xc', 'xl', 'q', 'ql', 'iq1', 'run', 'abst', 'mask', 'charge'):
        buf[k][...] = d[k]

    @ffi.callback('int(void *, void *, int, int, double *, void *)')
    def solve(_sym, _num, m, _nrhs, b, _common):
        x = np.frombuffer(ffi.buffer(b, m * 8), dtype=np.float64)
        x *= 0.5
        if inf_at is not None:
            x[inf_at] = np.inf
        return 1

    h1, h2, h3, s12, s23, s123, coef = _scalars(d)
    s.h1, s.h2, s.h3, s.s12, s.s23, s.s123, s.coef = h1, h2, h3, s12, s23, s123, coef
    s.formula = _C['LTE_FORMULA_EULER'] if d['kind'] == 'euler' else _C['LTE_FORMULA_DD3']
    s.relref = _C['LTE_RELREF_' + opts['relref'].upper()]
    s.nn = opts.get('nn', -1)
    s.have_run, s.abs_vec = int(opts['run']), int(opts['abs_vec'])
    s.has_mask, s.has_charge = int(opts['mask']), int(opts['charge'])
    s.reltol, s.abstol, s.trtol, s.chgtol = 1e-3, (0.0 if opts['abs_vec'] else 1e-9), 7.0, 1e-14
    s.under_ok = 1
    s.lu_mode, s.lu_quiet = _C['LTE_LU_KLU'], 0
    s.lu_klu_solve = ffi.cast('void *', solve)
    s.nthreads = threads
    st = cfn(s)
    done = st == _C['LTE_DONE']
    return (st, float(s.err).hex() if done else None,
            buf['out'].tobytes() if done and opts['relref'] != 'pointlocal' else None, s.pooled)


def _numpy(d, opts):
    """`(err hex, out bytes)`: the chain in numpy's operations, in order."""
    n = len(d['xc'])
    h1, h2, h3, s12, s23, s123, coef = _scalars(d)
    q, (q1, q2, q3) = d['q'], d['ql']
    if d['kind'] == 'euler':
        e = coef * ((q - q1) / h1 - d['iq1'])
    else:
        d1, d2, d3 = (q - q1) / h1, (q1 - q2) / h2, (q2 - q3) / h3
        e = coef * (((d1 - d2) / s12 - (d2 - d3) / s23) / s123)
    r = opts['iref']
    lte = np.insert(np.delete(e, r) * 0.5, r, 0.0)
    loc = np.maximum(np.abs(d['xc']), np.abs(d['xl']))
    out = np.maximum(d['run'], loc) if opts['run'] else loc
    if opts['relref'] == 'pointlocal':
        ref = loc
    elif opts['relref'] == 'alllocal':
        ref = out
    else:
        nn = opts.get('nn', -1)
        cut = n if nn <= 0 or nn >= n else nn
        ref = np.empty(n)
        ref[:cut] = np.max(out[:cut])
        if cut < n:
            ref[cut:] = np.max(out[cut:])
    ab = d['abst'] if opts['abs_vec'] else np.full(n, 1e-9)
    if opts['charge']:
        ab = np.where(d['charge'] != 0.0, np.maximum(ab, 1e-14 / h1), ab)
    tq = np.abs(lte) / (7.0 * (1e-3 * ref + ab))
    if opts['mask']:
        tq = np.where(d['mask'], tq, 0.0)
    return float(np.max(tq)).hex(), out.tobytes() if opts['relref'] != 'pointlocal' else None


_OPTS = [
    {'iref': 0, 'relref': 'sigglobal', 'nn': 5 * BLOCK, 'run': True, 'abs_vec': True,
     'mask': False, 'charge': True},
    {'iref': 3 * BLOCK, 'relref': 'sigglobal', 'nn': 5 * BLOCK + 17, 'run': False,
     'abs_vec': False, 'mask': True, 'charge': False},
    {'iref': N - 1, 'relref': 'sigglobal', 'run': True, 'abs_vec': True, 'mask': True,
     'charge': True},
    {'iref': 3 * BLOCK - 1, 'relref': 'alllocal', 'run': True, 'abs_vec': False,
     'mask': False, 'charge': False},
    {'iref': 7, 'relref': 'pointlocal', 'run': False, 'abs_vec': True, 'mask': True,
     'charge': True},
]


@pytest.mark.parametrize('kind', ['gear', 'euler'])
@pytest.mark.parametrize('opts', _OPTS, ids=lambda o: f"{o['relref']}-{o['iref']}")
def test_four_threads_make_the_one_threads_bytes_and_numpys(kind, opts):
    d = _inputs(N, 370, kind)
    one, four = _c(d, opts, 1), _c(d, opts, 4)
    assert one[:3] == four[:3]
    assert one[0] == _C['LTE_DONE']
    assert one[1:3] == _numpy(d, opts)
    assert one[3] == 0 and four[3] >= 6      # (the passes on the pool, counted)


def _bad(d, what, at):
    d = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in d.items()}
    if what == 'nan':
        d['q'][at] = np.nan
    elif what == 'run':
        d['run'][at] = -0.0
    elif what == 'overflow':
        d['q'][at] = 1e300
    elif what == 'tolerance':
        d['abst'][at] = 0.0
        d['xc'][at] = d['xl'][at] = 0.0
    return d


@pytest.mark.parametrize('at', [BLOCK - 1, BLOCK, 5 * BLOCK, N - 2])
@pytest.mark.parametrize('what, why', [('nan', 'NONFINITE'), ('run', 'NONFINITE'),
                                       ('overflow', 'FLAGS'), ('tolerance', 'TOLERANCE'),
                                       ('solution', 'LTE')])
def test_a_hand_back_is_the_one_threads(what, why, at):
    opts = {'iref': 2 * BLOCK, 'relref': 'pointlocal', 'run': True, 'abs_vec': True,
            'mask': False, 'charge': False}
    d = _bad(_inputs(N, 371, 'gear'), what, at)
    inf_at = at if what == 'solution' else None
    one, four = _c(d, opts, 1, inf_at), _c(d, opts, 4, inf_at)
    assert one == (_C['LTE_BAIL_' + why], None, None, 0)
    assert four[:3] == one[:3] and four[3] >= 1


def test_below_the_minimum_one_thread_makes_it():
    opts = dict(_OPTS[0], nn=MIN // 3)
    d = _inputs(MIN - 1, 372, 'gear')
    one, four = _c(d, opts, 1), _c(d, opts, 4)
    assert one == four and four[3] == 0
    assert one[1:3] == _numpy(d, opts)
