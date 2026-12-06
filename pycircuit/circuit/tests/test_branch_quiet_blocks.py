"""THE QUIET BY BLOCKS (`_tran_branch._quiet_by_blocks`, `_BranchCheck.
_branch_svd`): where the screen's cheap level fired and the certificate
proved nothing, the reduced C's blocks -- the connected components of its
nonzeros, their singular values alone -- decide the QUIET verdict where
none of theirs lies within the band ``8 n eps ||C||_F`` of the tolerance
and they count r0 or more; anything else is the dense SVD's, as before.

The claims, in order:

* **sound**: wherever the blocks decide quiet, the dense SVD counts r0 or
  more above the tolerance -- on drawn block matrices with the tolerance
  drawn among and next to their singular values;
* **it declines where it must**: a singular value inside the band, a count
  short of r0, an entry not finite or near overflow (warning nothing) --
  the dense SVD decides;
* **the screen**: quiet by blocks counted `branch.screen:quiet_blocks`, no
  dense SVD; a rank below r0 the dense SVD's verdict with its null
  direction, as numpy's SVD of the same reduced C gives it.
"""
import warnings

import numpy as np
import pytest

from pycircuit.circuit import _paths, _tran_branch_c, circuit
from pycircuit.circuit._tran_branch import _quiet_by_blocks
from pycircuit.circuit.elements import VS, C, R, SubCircuit, gnd
from pycircuit.circuit.transient import Transient

EPS = np.finfo(float).eps


def _blocks(rng, sizes, scale=1.0):
    """A permuted block-diagonal matrix of random blocks of `sizes`, and its
    singular values (each block's, numpy's dense SVD of the whole)."""
    n = sum(sizes)
    A = np.zeros((n, n))
    o = 0
    for k in sizes:
        A[o:o + k, o:o + k] = scale * rng.standard_normal((k, k)) * 10.0 ** rng.uniform(-3, 0)
        o += k
    p = rng.permutation(n)
    A = A[np.ix_(p, p)]
    return A, np.linalg.svd(A, compute_uv=False)


def test_the_blocks_decide_quiet_only_where_the_dense_svd_counts_r0():
    rng = np.random.default_rng(20261206)
    decided = declined = 0
    for _ in range(400):
        sizes = list(rng.integers(1, 6, size=int(rng.integers(2, 12))))
        A, sv = _blocks(rng, sizes)
        n = A.shape[0]
        w = 8.0 * n * EPS * np.linalg.norm(A)
        ## (the tolerance among the singular values, at one, a hair either
        ## side of one, or inside the band)
        k = int(rng.integers(0, n))
        tol = float(sv[k] * rng.choice([0.5, 1.0, 1.0 + 1e-15, 1.0 - 1e-15, 2.0]))
        r0 = int(rng.integers(1, n + 1))
        if _quiet_by_blocks(A, tol, r0):
            decided += 1
            assert int((sv > tol).sum()) >= r0
            assert not ((sv > tol - w) & (sv <= tol + w)).any()
        else:
            declined += 1
    assert decided > 50 and declined > 50, (decided, declined)


def test_a_value_in_the_band_a_short_count_or_a_bad_entry_is_the_dense_svds():
    rng = np.random.default_rng(7)
    A, sv = _blocks(rng, [1, 2, 3, 2, 1])
    n = A.shape[0]
    tol = 0.5 * float(sv[-1])
    assert _quiet_by_blocks(A, tol, n)
    ## (a singular value inside the band: one a few ulps over the tolerance)
    assert not _quiet_by_blocks(A, float(sv[3]) * (1.0 - 4.0 * EPS), 1)
    ## (the count short of r0: the fired verdict needs the dense SVD's U)
    assert not _quiet_by_blocks(A, float(sv[2]) * 1.5, n)
    for bad in (np.nan, np.inf):
        B = A.copy()
        B[0, 0] = bad
        assert not _quiet_by_blocks(B, tol, 1)
    ## (entries near overflow: the band overflows, nothing decided -- and
    ## nothing warned, as the screen warned nothing before)
    B = np.diag([1e300, 1.0, 1e300])
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        assert not _quiet_by_blocks(B, 1e-9, 1)


def _rc():
    c = SubCircuit()
    c['vs'] = VS('a', gnd, v=1.0)
    for k in range(5):
        c[f'r{k}'] = R('a' if k == 0 else f'n{k}', f'n{k + 1}', r=1e3)
        c[f'c{k}'] = C(f'n{k + 1}', gnd, c=1e-12 * (k + 1))
    return c


@pytest.mark.parametrize('rank_drop', [False, True])
def test_the_screens_svd_level_is_quiet_by_blocks_or_the_dense_one(rank_drop):
    """`_branch_svd` on the RC ladder's reduced C: quiet by blocks (counted,
    no dense SVD); with r0 above its rank (a capacitance gone) the dense
    SVD's verdict -- fired, its null direction numpy's."""
    tr = Transient(_rc(), toolkit=circuit.numeric)
    Cm = np.asarray(tr.cir.C(np.zeros(tr.cir.n)), dtype=float)
    n = Cm.shape[0]
    g = _tran_branch_c.ref_index(tr, n)
    keep = np.r_[0:g, g + 1:n] if g >= 0 else np.arange(n)
    U, sv, _Vt = np.linalg.svd(Cm[np.ix_(keep, keep)])
    ref = float(np.abs(Cm).max())
    r = int((sv > tr.BRANCH_SCREEN_TOL * ref).sum())
    r0 = r + 1 if rank_drop else r
    before = _paths.snapshot()
    fired, u = tr._branch_svd(Cm, r0, ref)
    d = _paths.since(before)
    if rank_drop:
        want = np.zeros(n)
        want[keep] = U[:, -1]
        assert fired and u.tobytes() == want.tobytes()
        assert d.get('branch.screen:dense') == 1 and 'branch.screen:quiet_blocks' not in d, d
    else:
        assert (fired, u) == (False, None)
        assert d.get('branch.screen:quiet_blocks') == 1 and 'branch.screen:dense' not in d, d
