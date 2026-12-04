
/* lte.c -- the adaptive error test in C: `StepController._max_error`'s
   chain on one attempt (`_charge_lte`, `_normalised`, `np.max`), bit for
   bit, or handed back.  Its glue is `_tran_lte_c`; the C loop (loop.c)
   calls it too.

   It tests floating-point flags under THE FLAG RULE (pcx_fenv.h, MUST
   KEEP): each operation a test covers stores its result through a buffer
   of the struct, or decides a branch taken before the test.  Its chain
   runs partly under `np.errstate(divide='ignore', invalid='ignore')`,
   so a flag there hands back where numpy would not warn.  An underflow is
   no flag where numpy's error state ignores it (`under_ok`, `lte_flags`):
   J^-1 Eg decays down a long chain to subnormal entries, which numpy
   neither warns of nor treats otherwise.  Every return
   leaves the flags clear, as the chain's last numpy call leaves them.
   The early abort's estimate (`lu_quiet`) tests none: its Python
   (`_StepNewton._early_estimate`) runs under `np.errstate(all='ignore')`,
   so its values are the IEEE ones whatever a flag says, and it warns
   about nothing. */
#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <fenv.h>
#include "pcx_abi.h"
#include "pcx_held.h"
#include "pcx_minmax.h"
#include "pcx_fenv.h"
#include "pcx_dense.h"
#include "pcx_verdict.h"
#include "lte.h"

/* the flags numpy checks after its operations (inexact is not one) */

/* the flags a test hands back on: numpy's, underflow not among them where
   numpy's error state ignores it (`under_ok`: an underflow is then no
   warning, and the values are the IEEE ones either way) */
static int lte_flags(const lte_t *s)
{
    return s->under_ok ? (PCX_FP_FLAGS & ~FE_UNDERFLOW) : PCX_FP_FLAGS;
}

/* every bail: the flags cleared, `why` in `status` and returned */
static long lte_bail(lte_t *s, long why)
{
    feclearexcept(FE_ALL_EXCEPT);
    s->status = why;
    return why;
}

/* THE PASSES ON THE POOL: the non-stage path's passes over the vectors, and
   the quotients on both paths, made block by block -- each element by the
   serial loop's own arithmetic, a block's maximum by a running `>` from its
   first element and the blocks' maxima in block order (no NaN and no -0.0
   reaches one: the tests before them say so, so any order is numpy's
   answer), a scan's verdict the AND of its blocks'.  From LTE_POOL_MIN
   entries, `nthreads` >= 2 and a pool, the blocks (LTE_POOL_BLOCK entries, at
   most LTE_POOL_BLOCKS of them: larger blocks where the vector is) on
   pool.c's pool, which raises its workers' flags in the caller's after the
   call -- so a flag test after a pass sees what one thread raises; else
   one block, the caller alone (the job and its constants: lte.h).  A pass merges the loops a test does not
   separate (the inputs' scan and the estimate, the solution's scan and its
   put-back, the tolerance and its sign test, the quotients and their
   maximum where no mask is read before the flags' test); its hand-back is
   the serial chain's, in its order.  Every byte as one thread makes it */

/* the estimate's inputs finite on [i0, i1) (and a running maximum not
   negative: `inputs_finite`'s vectors), then compute_lte there: 1, or 0 with
   no estimate made */
static int blk_charge(lte_t *s, long i0, long i1)
{
    long i;
    for (i = i0; i < i1; i++)
        if (!(isfinite(s->xc[i]) && isfinite(s->xl[i]) && isfinite(s->q[i])
              && isfinite(s->q1[i]) && isfinite(s->q2[i]) && isfinite(s->q3[i])))
            return 0;
    if (s->have_run)
        for (i = i0; i < i1; i++)
            if (!isfinite(s->run[i]) || signbit(s->run[i])) return 0;
    if (s->abs_vec)
        for (i = i0; i < i1; i++) if (!isfinite(s->abst[i])) return 0;
    if (s->formula == LTE_FORMULA_EULER) {
        for (i = i0; i < i1; i++) if (!isfinite(s->iq1[i])) return 0;
        /* EulerIntegrator.compute_lte: gn = (q - q1) / h, gn - iq1, scaled */
        for (i = i0; i < i1; i++)
            s->lte[i] = s->coef * ((s->q[i] - s->q1[i]) / s->h1 - s->iq1[i]);
        return 1;
    }
    for (i = i0; i < i1; i++) {
        /* third_divided_difference: d1..d3, dd_a, dd_b, then over the sum
           of the three steps -- each a numpy temporary, rounded as here */
        double d1 = (s->q[i] - s->q1[i]) / s->h1;
        double d2 = (s->q1[i] - s->q2[i]) / s->h2;
        double d3 = (s->q2[i] - s->q3[i]) / s->h3;
        double dda = (d1 - d2) / s->s12;
        double ddb = (d2 - d3) / s->s23;
        s->lte[i] = s->coef * ((dda - ddb) / s->s123);
    }
    return 1;
}

/* remove_row_col on `lte` into `b`, the reduced entries [i0, i1) (row r
   out), and their copy into `x` where `xcopy` */
static void blk_drop(lte_t *s, long r, int xcopy, long i0, long i1)
{
    long i, e = i1 < r ? i1 : r;
    for (i = i0; i < e; i++) s->b[i] = s->lte[i];
    for (i = i0 > r ? i0 : r; i < i1; i++) s->b[i] = s->lte[i + 1];
    if (xcopy)
        for (i = i0; i < i1; i++) s->x[i] = s->b[i];
}

/* insert_row of the solution `b` into `lte`, the full entries [i0, i1)
   (+0.0 at row r), the entries of `b` they take finite: 1, or 0 */
static int blk_put(lte_t *s, long r, long i0, long i1)
{
    long i, k0 = i0 - (i0 > r), k1 = i1 - (i1 > r), e = i1 < r ? i1 : r;
    for (i = k0; i < k1; i++) if (!isfinite(s->b[i])) return 0;
    for (i = i0; i < e; i++) s->lte[i] = s->b[i];
    if (i0 <= r && r < i1) s->lte[r] = 0.0;
    for (i = i0 > r + 1 ? i0 : r + 1; i < i1; i++) s->lte[i] = s->b[i - 1];
    return 1;
}

/* `reference` on [i0, i1): _reference's maximum of |x_curr| and |x_last|
   (numpy's maximum, the first where they compare equal: the ternary of
   pcx_np_maximum, on finite values) by relref, folded into the running
   maximum; ALLLOCAL's copy; SIGGLOBAL's groups' maxima over the block */
static void blk_ref(lte_job_t *j, long b, long i0, long i1)
{
    lte_t *s = j->s;
    long i, g;
    for (i = i0; i < i1; i++) {
        double a = fabs(s->xc[i]), c = fabs(s->xl[i]);
        double loc = pcx_np_maximum(a, c);
        if (s->relref == LTE_RELREF_POINTLOCAL) {
            s->ref[i] = loc;
        } else if (s->have_run) {
            double rv = s->run[i];
            s->out[i] = pcx_np_maximum(rv, loc);
        } else {
            s->out[i] = loc;
        }
    }
    if (s->relref == LTE_RELREF_ALLLOCAL) {
        for (i = i0; i < i1; i++) s->ref[i] = s->out[i];
    } else if (s->relref == LTE_RELREF_SIGGLOBAL) {
        for (g = 0; g < 2; g++) {
            long lo = g ? (i0 > j->cut ? i0 : j->cut) : i0;
            long hi = g ? i1 : (i1 < j->cut ? i1 : j->cut);
            double mx;
            j->bhas[g][b] = lo < hi;
            if (lo >= hi) continue;
            mx = s->out[lo];
            for (i = lo + 1; i < hi; i++) if (s->out[i] > mx) mx = s->out[i];
            j->bmax[g][b] = mx;
        }
    }
}

/* `sigglobal_reference`'s broadcast on [i0, i1): each group's maximum */
static void blk_fill(const lte_job_t *j, long i0, long i1)
{
    lte_t *s = j->s;
    long i, e = i1 < j->cut ? i1 : j->cut;
    for (i = i0; i < e; i++) s->ref[i] = j->gmx[0];
    for (i = i0 > j->cut ? i0 : j->cut; i < i1; i++) s->ref[i] = j->gmx[1];
}

/* `charge_floor` and `tolerance` into `tq` on [i0, i1), each positive and
   finite: 1, or 0 */
static int blk_tol(const lte_job_t *j, long i0, long i1)
{
    lte_t *s = j->s;
    long i;
    double ab;
    for (i = i0; i < i1; i++) {
        ab = s->abs_vec ? s->abst[i] : s->abstol;
        if (s->has_charge && s->charge[i] != 0.0) ab = pcx_np_maximum(ab, j->floor);
        s->tq[i] = s->trtol * (s->reltol * s->ref[i] + ab);
    }
    for (i = i0; i < i1; i++) if (!(s->tq[i] > 0.0 && isfinite(s->tq[i]))) return 0;
    return 1;
}

/* the block's maximum of `tq` into `bmax[0][b]`: a running `>` from its
   first entry (no NaN and no -0.0: |lte| / a positive tolerance, or a
   masked +0.0) */
static void blk_max(lte_job_t *j, long b, long i0, long i1)
{
    const double *tq = j->s->tq;
    long i;
    double mx = tq[i0];
    for (i = i0 + 1; i < i1; i++) if (tq[i] > mx) mx = tq[i];
    j->bmax[0][b] = mx;
}

/* `normalised_error`'s quotients |lte| / tol on [i0, i1), and the block's
   maximum where `last` */
static void blk_quot(lte_job_t *j, long b, long i0, long i1)
{
    lte_t *s = j->s;
    long i;
    for (i = i0; i < i1; i++) s->tq[i] = fabs(s->lte[i]) / s->tq[i];
    if (j->last) blk_max(j, b, i0, i1);
}

/* `_normalised`'s mask on [i0, i1) -- an unknown not judged +0.0, as
   `np.where(mask, e, 0.0)` makes it (true where nonzero: -0.0 false, NaN
   true, as `== 0.0` decides) -- then the block's maximum */
static void blk_mask_max(lte_job_t *j, long b, long i0, long i1)
{
    lte_t *s = j->s;
    long i;
    for (i = i0; i < i1; i++) if (s->mask[i] == 0.0) s->tq[i] = 0.0;
    blk_max(j, b, i0, i1);
}

/* the job's blocks [lo, hi) (a pool_range_t) */
static void lte_range(const void *jv, long lo, long hi)
{
    lte_job_t *j = (lte_job_t *) jv;
    lte_t *s = j->s;
    long b;
    for (b = lo; b < hi; b++) {
        long i0 = b * j->blk, i1 = i0 + j->blk < j->len ? i0 + j->blk : j->len;
        switch (j->op) {
        case LTE_PASS_CHARGE: j->bok[b] = (unsigned char) blk_charge(s, i0, i1); break;
        case LTE_PASS_DROP: blk_drop(s, j->r, j->xcopy, i0, i1); break;
        case LTE_PASS_PUT: j->bok[b] = (unsigned char) blk_put(s, j->r, i0, i1); break;
        case LTE_PASS_REF: blk_ref(j, b, i0, i1); break;
        case LTE_PASS_FILL: blk_fill(j, i0, i1); break;
        case LTE_PASS_TOL: j->bok[b] = (unsigned char) blk_tol(j, i0, i1); break;
        case LTE_PASS_QUOT: blk_quot(j, b, i0, i1); break;
        default: blk_mask_max(j, b, i0, i1); break;
        }
    }
}

/* the job's pass over `len` entries: its blocks on the pool, or in order
   on the caller (below the minimum: one block) */
static void lte_run(lte_job_t *j, long len)
{
    lte_t *s = j->s;
    long blk = len;
    if (len >= LTE_POOL_MIN && s->nthreads >= 2 && s->pool_fn) {
        blk = (len + LTE_POOL_BLOCKS - 1) / LTE_POOL_BLOCKS;
        if (blk < LTE_POOL_BLOCK) blk = LTE_POOL_BLOCK;
    }
    j->len = len;
    j->blk = blk > 0 ? blk : 1;
    j->nb = len > 0 ? (len + j->blk - 1) / j->blk : 0;
    if (j->nb > 1 && ((pool_fn_t) s->pool_fn)((void *) lte_range, j, j->nb, s->nthreads)) {
        s->pooled++;
        return;
    }
    lte_range(j, 0, j->nb);
}

/* every block's scan passed: 1, or 0 */
static int lte_all_ok(const lte_job_t *j)
{
    long b;
    for (b = 0; b < j->nb; b++) if (!j->bok[b]) return 0;
    return 1;
}

/* the blocks' maxima, in block order (every block holds an entry) */
static double lte_blocks_max(const lte_job_t *j)
{
    long b;
    double mx = j->bmax[0][0];
    for (b = 1; b < j->nb; b++) if (j->bmax[0][b] > mx) mx = j->bmax[0][b];
    return mx;
}

/* remove_row_col on `lte` into `b` (and `x` where `xcopy`): a pass */
static void drop_pass(lte_t *s, long n, long r, int xcopy)
{
    lte_job_t j;
    j.s = s;
    j.op = LTE_PASS_DROP;
    j.r = r;
    j.xcopy = xcopy;
    lte_run(&j, n - 1);
}

/* StructuralKLU.solve(the reduced J, the reduced Eg) on its refactor path
   (`_ours`, `klu_refactor` on the run's numeric, `klu_solve`, the
   residual's validation; `on_pattern`: the values gathered from J, the
   validation's verdict by the sparse sum's bound where that decides --
   lte.h): 0 with the solution in `b` (m), or why it is handed back -- LTE_BAIL_FOREIGN (a nonzero off the pattern: the
   Python's `_ours` sends the matrix to its fallback solver), LTE_BAIL_KLU
   (the refactor or the solve failed: the Python factors afresh),
   LTE_BAIL_FLAGS, LTE_BAIL_RESIDUAL (the validation failed or is NaN: the
   Python factors afresh).  Assumes the sparse block bound (lte.h) and
   `lte` holding Eg.  Writes `R`, `kAx`, `x`, `y`, `b`, and refactors
   `klu_num` in place: on a hand-back after the refactor the Python's own
   solve refactors it again, from the same values.  Flags: what KLU raised
   is cleared; on 0 the flags hold at most what the last division raised
   (pcx_lte's next test sees it), on a bail the caller clears them. */
/* KLU's values of J (`kAx`): packed (THE PACKED SETS, through `kpp`), on
   the pattern (through `kat`), or reduced and counted (`_ours`).  0, or
   LTE_BAIL_FOREIGN (a nonzero off the pattern; packed off the pattern) */
static long klu_values(lte_t *s, long n, long r)
{
    long m = n - 1, k, nz_r, nz_a = 0;
    /* (no finiteness test of J here: a non-finite entry off the pattern is a
       nonzero the count hands back, and one on it reaches the residual,
       which it makes non-finite -- handed back too) */
    if (s->sets && s->on_pattern) {
        /* (J packed: the core's pattern's values, zero off it) */
        for (k = 0; k < s->knnz; k++) {
            const int64_t p = s->kpp[k];
            s->kAx[k] = p >= 0 ? s->J[p] : 0.0;
        }
        return 0;
    }
    if (s->sets) return LTE_BAIL_FOREIGN;
    if (s->on_pattern) {
        /* (J zero off the pattern: `_ours`'s count holds) */
        for (k = 0; k < s->knnz; k++) s->kAx[k] = s->J[s->kat[k]];
        return 0;
    }
    pcx_reduce_rm(s->J, s->R, n, r);
    s->r_full = 1;
    /* `_ours`: the pattern's values, and as many nonzeros as the matrix
       (`v != 0.0` counts a NaN, as numpy's count_nonzero does) */
    nz_r = pcx_count_nonzero(s->R, m * m);
    for (k = 0; k < s->knnz; k++) {
        double v = s->R[s->ktake[k]];
        s->kAx[k] = v;
        nz_a += v != 0.0;
    }
    return nz_r != nz_a ? LTE_BAIL_FOREIGN : 0;
}

/* THE REFACTOR KEPT ON ITS GROWTH (`StructuralKLU._growth_keeps`): the
   refactored numeric whose validation failed kept where KLU's reciprocal
   pivot growth of it reaches `rg_keep` (pcx_rgrowth_keeps), counted, the
   solution taken; 0 the hand-back as before */
static int lte_kept(lte_t *s, long m)
{
    long i;
    if (!pcx_rgrowth_keeps(s->klu_rgrowth, s->rg_off, s->rg_keep, s->kAp, s->kAi, s->kAx,
                           s->klu_sym, s->klu_num, s->klu_common, s->x, m)) return 0;
    if (s->held_st) s->held_st[PCX_HELD_KEPT]++;
    for (i = 0; i < m; i++) s->b[i] = s->x[i];
    return 1;
}

static long sparse_solve(lte_t *s, long n, long r)
{
    long m = n - 1, i, k, why;
    double max_b = 0.0, max_r = 0.0, scale;
    if ((why = klu_values(s, n, r)) != 0) return why;
    drop_pass(s, n, r, 1);
    /* (none where the numeric holds these very values: pcx_held.h) */
    if (pcx_held_same(s->held_st, s->held_v, s->kAx, s->knnz)) {
        s->reused++;
    } else {
        const int ok = ((klu_refactor_t) s->klu_refactor)(s->kAp, s->kAi, s->kAx, s->klu_sym,
                                                          s->klu_num, s->klu_common);
        pcx_held_refactored(s->held_st, s->held_v, s->kAx, s->knnz, ok);
        if (!ok) return LTE_BAIL_KLU;
    }
    if (!((klu_solve_t) s->klu_solve)(s->klu_sym, s->klu_num, (int) m, 1, s->x, s->klu_common))
        return LTE_BAIL_KLU;
    /* (what KLU raised inside: the Python's ctypes call never sees it) */
    feclearexcept(FE_ALL_EXCEPT);
    if (s->growth_one) {
        /* THE GROWTH OF ONE (lte.h): finite values and solution held or
           kept, not counted; else a failure the growth refuses, handed back */
        for (i = 0; i < m; i++) if (!isfinite(s->x[i])) return LTE_BAIL_RESIDUAL;
        for (k = 0; k < s->knnz; k++) if (!isfinite(s->kAx[k])) return LTE_BAIL_RESIDUAL;
        for (i = 0; i < m; i++) s->b[i] = s->x[i];
        return 0;
    }
    if (s->on_pattern && !s->packed) {
        /* the validation's verdict by the bound where it decides (whatever
           the order) and its sums raised no flag; else the CSC kernel's test
           below, what the sums raised cleared; packed, that test every
           time */
        int v = pcx_resid_sparse(s->kAp, s->kAi, s->kAx, s->resid_tol, s->b, s->x, s->y, s->vt,
                                 s->vt + n, m);
        if (v != PCX_UNDECIDED && !fetestexcept(lte_flags(s))) {
            if (v == PCX_FAILS) return lte_kept(s, m) ? 0 : LTE_BAIL_RESIDUAL;
            for (i = 0; i < m; i++) s->b[i] = s->x[i];
            return 0;
        }
        feclearexcept(FE_ALL_EXCEPT);
        s->vdense++;
    }
    /* the refactor's validation, numpy's operations in their order: `A x`
       by the CSC kernel on KLU's arrays (`StructuralKLU._csc_residual`: one
       order on every layout), then |A x - b|, its maximum, the scale */
    pcx_csc_mv(s->kAp, s->kAi, s->kAx, s->x, s->y, m, 0);
    /* (np.max of |b|: b is finite -- the estimate passed its flag test --
       and no |.| is -0.0, so a running `>` from +0.0 is numpy's maximum
       in any order) */
    for (i = 0; i < m; i++) {
        double a = fabs(s->b[i]);
        if (a > max_b) max_b = a;
    }
    /* (numpy's max propagates a NaN, which a running `>` would drop: a NaN
       fails the test -- the Python's NaN residual fails it -- and the
       refactor's growth decides, `lte_kept`, after the flags' test) */
    for (i = 0; i < m; i++) {
        double d = fabs(s->y[i] - s->b[i]);
        if (isnan(d)) {
            max_r = d;
            break;
        }
        if (d > max_r) max_r = d;
    }
    if (fetestexcept(lte_flags(s))) return LTE_BAIL_FLAGS;
    /* Python's `max(max_b, 1e-300)`: the first argument kept unless the
       second is strictly greater; `not (resid <= tol)` fails a NaN too */
    scale = pcx_py_max(max_b, 1e-300);
    if (!(max_r / scale <= s->resid_tol)) return lte_kept(s, m) ? 0 : LTE_BAIL_RESIDUAL;
    for (i = 0; i < m; i++) s->b[i] = s->x[i];
    return 0;
}

/* every scalar input finite: anything else is the Python chain's.  1, or 0
   (the vectors: `charge_lte`'s pass) */
static int inputs_finite(const lte_t *s)
{
    return isfinite(s->h1) && isfinite(s->h2) && isfinite(s->h3) && isfinite(s->s12)
           && isfinite(s->s23) && isfinite(s->s123) && isfinite(s->coef)
           && isfinite(s->reltol) && isfinite(s->trtol) && isfinite(s->abstol);
}

/* every vector input finite, and a running maximum not negative -- -0.0
   included: a -0.0 could reach sigglobal's np.max, whose pairing of +0.0
   and -0.0 (numpy's reduction is SIMD-paired) a running `>` does not follow
   -- then compute_lte into `lte`, under a cleared-and-tested region of its
   own.  compute_lte: coef * third_divided_difference, numpy's elementwise
   operations in their order (each result stored, so each operation
   precedes the flag test -- the flag rule, above); the step sums and the
   coefficient are the caller's (the glue's, or loop.c's), in the
   integrator's own scalar arithmetic.  The coefficient multiplies last: the
   Python makes the scalar `coef` first (`-h * (h + hl)`, `-(h**2)`,
   `-0.5 * scale`) and multiplies the finished vector by it.  0, or
   LTE_BAIL_NONFINITE (an input), LTE_BAIL_FLAGS */
static long charge_lte(lte_t *s, long n)
{
    lte_job_t j;
    j.s = s;
    j.op = LTE_PASS_CHARGE;
    feclearexcept(FE_ALL_EXCEPT);
    lte_run(&j, n);
    if (!lte_all_ok(&j)) return LTE_BAIL_NONFINITE;
    if (fetestexcept(lte_flags(s)) && !s->lu_quiet) return LTE_BAIL_FLAGS;
    return 0;
}

/* J^-1 Eg by the factors in hand (`lu_mode`: the early abort's, the
   error test's on the seed's factors): the
   reduced Eg back-substituted -- dgetrs on dgesv's LU is numpy's solve of
   that matrix, on dgetrf's SciPy's lu_solve, klu_solve the chord's
   `_KLUNumeric.solve`.  0, or why it is handed back (an info, a KLU failure:
   the flags cleared, as numpy's solve and the ctypes call leave them) */
static long factored_solve(lte_t *s, long n, long r)
{
    long m = n - 1;
    char tr = 'N';
    drop_pass(s, n, r, 0);
    if (s->lu_mode == LTE_LU_GETRS64) {
        int64_t m64 = m, one64 = 1, info64 = 0;
        ((dgetrs64_t) s->lu_dgetrs64)(&tr, &m64, &one64, s->luA, &m64, s->lu_ipiv64, s->b, &m64,
                                      &info64, 1);
        feclearexcept(FE_ALL_EXCEPT);
        if (info64 != 0) return LTE_BAIL_DGESV;
    } else if (s->lu_mode == LTE_LU_GETRS32) {
        int m32 = (int) m, one32 = 1, info32 = 0;
        ((dgetrs32_t) s->lu_dgetrs32)(&tr, &m32, &one32, s->luA, &m32, s->lu_ipiv32, s->b, &m32,
                                      &info32, 1);
        feclearexcept(FE_ALL_EXCEPT);
        if (info32 != 0) return LTE_BAIL_DGESV;
    } else {
        int ok = ((klu_solve_t) s->lu_klu_solve)(s->lu_sym, s->lu_num, (int) m, 1, s->b,
                                                 s->lu_common);
        feclearexcept(FE_ALL_EXCEPT);
        if (!ok) return LTE_BAIL_KLU;
    }
    return 0;
}

/* J^-1 Eg into `lte`, the reference row cut and restored as +0.0: by the
   factors in hand (`lu_mode`, `factored_solve`); dense, numpy's own dgesv
   on the reduced J; sparse, `sparse_solve`.  0, or why it is handed back */
static long solve_lte(lte_t *s, long n, long r)
{
    long m = n - 1;
    int64_t m64 = m, one64 = 1, info64 = 0;
    lte_job_t j;
    /* remove_row_col and numpy's solve: the reduced J column-major (numpy's
       copy for LAPACK), the reduced Eg, numpy's own dgesv */
    if (s->lu_mode) {
        long why = factored_solve(s, n, r);
        if (why) return why;
    } else if (s->klu_sym) {
        long why = sparse_solve(s, n, r);
        if (why) return why;
    } else {
        /* (J packed: the dense solve is the Python's) */
        if (s->sets) return LTE_BAIL_FOREIGN;
        if (!pcx_reduce_cm(s->J, s->A, n, r)) return LTE_BAIL_NONFINITE;
        pcx_drop_ref(s->lte, s->b, n, r);
        ((dgesv64_t) s->dgesv)(&m64, &one64, s->A, &m64, s->ipiv, s->b, &m64, &info64);
        /* (numpy's solve clears what LAPACK raised; an info is its LinAlgError) */
        feclearexcept(FE_ALL_EXCEPT);
        if (info64 != 0) return LTE_BAIL_DGESV;
    }
    /* the full vector, the reference row restored as +0.0 (the Python's
       concatenate of the two halves around [0.0]); a non-finite J^-1 Eg is
       the Python's: its normalised_error makes it +inf, a rejection */
    j.s = s;
    j.op = LTE_PASS_PUT;
    j.r = r;
    lte_run(&j, n);
    return lte_all_ok(&j) ? 0 : LTE_BAIL_LTE;
}

/* `sigglobal_reference` of `src` into `ref`: each unit group's maximum,
   broadcast back -- np.max over values with no NaN and no -0.0 (both
   excluded by the inputs' test), so a running `>` is its answer in any
   order; one group where n_nodes is None, <= 0 or >= n, as the Python
   splits */
static void groups(lte_t *s, long n, const double *src)
{
    long nn = s->nn, lo, hi, g, i;
    long cut = (nn <= 0 || nn >= n) ? n : nn;
    for (g = 0; g < 2; g++) {
        double mx;
        lo = g ? cut : 0;
        hi = g ? n : cut;
        if (lo >= hi) continue;
        mx = src[lo];
        for (i = lo + 1; i < hi; i++) if (src[i] > mx) mx = src[i];
        for (i = lo; i < hi; i++) s->ref[i] = mx;
    }
}

/* `_reference` by `relref` into `ref`, folded into the running maximum
   `out`: numpy's maximum (the first where they compare equal) of |x_curr|
   and |x_last| -- the ternary is numpy's maximum, `(a >= b || isnan(a)) ?
   a : b`, on finite values (fmax would not promise which of two equal
   zeros it keeps) -- and SIGGLOBAL's groups (`groups`' answer: each group's
   maximum from the blocks', broadcast) */
static void reference(lte_t *s, long n)
{
    lte_job_t j;
    long b, g;
    j.s = s;
    j.op = LTE_PASS_REF;
    j.cut = (s->nn <= 0 || s->nn >= n) ? n : s->nn;
    lte_run(&j, n);
    if (s->relref != LTE_RELREF_SIGGLOBAL) return;
    for (g = 0; g < 2; g++) {
        int found = 0;
        double mx = 0.0;
        for (b = 0; b < j.nb; b++) {
            if (!j.bhas[g][b]) continue;
            if (!found || j.bmax[g][b] > mx) mx = j.bmax[g][b];
            found = 1;
        }
        j.gmx[g] = mx;
    }
    j.op = LTE_PASS_FILL;
    lte_run(&j, n);
}

/* the stage family's `_reference` (`_StageSteps._reference`): the running
   maximum over ACCEPTED points -- |x_last| folded in, into `out` -- and this
   judgement's `np.maximum(running, |x_new|)` alone, by relref ('pointlocal':
   `np.maximum(|x_last|, |x_new|)`, the running maximum untouched) */
static void reference_stage(lte_t *s, long n)
{
    long i;
    for (i = 0; i < n; i++) {
        double last = fabs(s->xl[i]), nw = fabs(s->xc[i]);
        if (s->relref == LTE_RELREF_POINTLOCAL) {
            s->ref[i] = pcx_np_maximum(last, nw);
            continue;
        }
        s->out[i] = s->have_run ? pcx_np_maximum(s->run[i], last) : last;
        s->ref[i] = pcx_np_maximum(s->out[i], nw);
    }
    if (s->relref == LTE_RELREF_SIGGLOBAL) groups(s, n, s->ref);
}

/* `charge_floor`, `tolerance` and `normalised_error`'s quotients into `tq`,
   `flags` the ones numpy would warn of; where `err` (the non-stage path),
   `_normalised`'s mask and np.max into it.  `charge_floor`
   (`lte_algebraic='charge'`): on the rows `charge` marks the absolute
   tolerance is np.maximum(abstol, chgtol / h) -- the Python's one division,
   h its `h_curr` -- elsewhere abstol.  Then the tolerance TRTOL (reltol ref
   + abstol) and |lte| / tol, in `tolerance`'s order.  normalised_error's
   two `where`s (0/0 -> 0, NaN -> inf) cannot fire past the tests: every tol
   positive and finite, every |lte| finite.  The mask (`Transient.
   lte_algebraic`) is read after the flags' test, np.max over values with
   no NaN and no negative zero.  0, or why it is handed back */
static long quotients(lte_t *s, long n, int flags, double *err)
{
    lte_job_t j;
    j.s = s;
    j.op = LTE_PASS_TOL;
    j.floor = s->has_charge ? s->chgtol / s->h1 : 0.0;
    lte_run(&j, n);
    if (fetestexcept(flags) && !s->lu_quiet) return LTE_BAIL_FLAGS;
    if (!lte_all_ok(&j)) return LTE_BAIL_TOLERANCE;
    j.op = LTE_PASS_QUOT;
    j.last = err && !s->has_mask;
    lte_run(&j, n);
    if (fetestexcept(flags) && !s->lu_quiet) return LTE_BAIL_FLAGS;
    if (!err) return 0;
    if (s->has_mask) {
        j.op = LTE_PASS_MAX;
        lte_run(&j, n);
    }
    *err = lte_blocks_max(&j);
    return 0;
}

/* `charge_floor`, `tolerance`, `normalised_error`, `_normalised`'s mask and
   `np.max`: `err`.  0, or why it is handed back */
static long normalised_error(lte_t *s, long n)
{
    long why;
    double err;
    if ((why = quotients(s, n, lte_flags(s), &err)) != 0) return why;
    s->err = err;
    return 0;
}

/* the stage family's inputs finite -- and a running maximum not negative,
   as `inputs_finite` asks: anything else is the Python's.  1, or 0 */
static int stage_inputs_finite(const lte_t *s, long n)
{
    long i;
    if (!(isfinite(s->h1) && isfinite(s->reltol) && isfinite(s->trtol) && isfinite(s->abstol)))
        return 0;
    for (i = 0; i < n; i++)
        if (!(isfinite(s->xc[i]) && isfinite(s->xl[i]) && isfinite(s->lte[i]))) return 0;
    if (s->have_run)
        for (i = 0; i < n; i++)
            if (!isfinite(s->run[i]) || signbit(s->run[i])) return 0;
    if (s->abs_vec)
        for (i = 0; i < n; i++) if (!isfinite(s->abst[i])) return 0;
    return 1;
}

/* numpy's pairwise sum of `n` contiguous doubles (`DOUBLE_pairwise_sum`):
   under 8 a running sum from +0.0; to 128 eight accumulators, their tree,
   then the rest; beyond, the halves split at a multiple of 8.  `np.sum` is
   +0.0 plus it (the glue checks it against numpy where it binds) */
static double pairwise_sum(const double *a, long n)
{
    long i, n2;
    double r[8], res;
    if (n < 8) {
        res = 0.0;
        for (i = 0; i < n; i++) res += a[i];
        return res;
    }
    if (n > 128) {
        n2 = n / 2;
        n2 -= n2 % 8;
        return pairwise_sum(a, n2) + pairwise_sum(a + n2, n - n2);
    }
    for (i = 0; i < 8; i++) r[i] = a[i];
    for (i = 8; i < n - (n % 8); i += 8) {
        r[0] += a[i];
        r[1] += a[i + 1];
        r[2] += a[i + 2];
        r[3] += a[i + 3];
        r[4] += a[i + 4];
        r[5] += a[i + 5];
        r[6] += a[i + 6];
        r[7] += a[i + 7];
    }
    res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; i++) res += a[i];
    return res;
}

/* the stage family's `normalised` past the quotients, over the kept
   unknowns (the reference row out, `tq` compacted): the mask multiplied in
   (`ek * mask[keep]`), the squares into `b` (`ek * ek`), the RMS --
   `(np.sum(ek * ek) / len(keep)) ** 0.5`, numpy's sum +0.0 plus its pairwise
   sum, its power C's `pow` -- and `worst`, `np.max(ek)`.  0, or why it is
   handed back (a NaN from the mask: numpy's max keeps it, a running `>`
   would not; a flag numpy would warn of) */
static long stage_norm(lte_t *s, long n, long r, int flags)
{
    long i, k, m = n - 1;
    double worst, sum;
    for (i = 0, k = 0; i < n; i++) {
        if (i == r) continue;
        s->tq[k] = s->has_mask ? s->tq[i] * s->mask[i] : s->tq[i];
        if (isnan(s->tq[k])) return LTE_BAIL_LTE;
        k++;
    }
    for (k = 0; k < m; k++) s->b[k] = s->tq[k] * s->tq[k];
    if (fetestexcept(flags)) return LTE_BAIL_FLAGS;
    sum = 0.0 + pairwise_sum(s->b, m);
    s->err = pow(sum / (double) m, 0.5);
    if (fetestexcept(flags)) return LTE_BAIL_FLAGS;
    /* (np.max: no NaN, and no -0.0 -- |est| / a positive tolerance, a mask
       of 0 or 1 -- so a running `>` is its answer) */
    worst = s->tq[0];
    for (k = 1; k < m; k++) if (s->tq[k] > worst) worst = s->tq[k];
    s->worst = worst;
    return 0;
}

/* the stage family's judgement (LTE_FORMULA_STAGE, lte.h): the estimate
   given, `reference_stage`, the quotients (trtol 1.0: `1.0 * x` is x), then
   `stage_norm`.
   LTE_DONE: `err` the RMS, `worst` the largest, `out` the new running
   maximum (relref not POINTLOCAL) */
static long stage_lte(lte_t *s, long n, long r)
{
    long why;
    int flags = lte_flags(s);
    if (!stage_inputs_finite(s, n)) return lte_bail(s, LTE_BAIL_NONFINITE);
    feclearexcept(FE_ALL_EXCEPT);
    reference_stage(s, n);
    if ((why = quotients(s, n, flags, NULL)) != 0) return lte_bail(s, why);
    if ((why = stage_norm(s, n, r, flags)) != 0) return lte_bail(s, why);
    feclearexcept(FE_ALL_EXCEPT);
    s->status = LTE_DONE;
    return LTE_DONE;
}

/* THE BOUND (lte.h): on the factors in hand where they are the bound's
   solve's, the reference (`out` as the test makes it; `*made` 1), the
   tolerance into `tq` (`charge_floor`'s, `tolerance`'s), and the bound of
   J^-1 Eg against it (lte.h's lte_bound_t); at most `skip_below`: `err`
   the bound, no solve -- 1.  Else 0: the test goes on, the flags as the
   estimate left them */
static int bounded(lte_t *s, long n, long r, int *made)
{
    fexcept_t fl;
    lte_job_t j;
    double b = INFINITY;
    *made = 0;
    if (!(s->skip_below > 0.0) || !s->bound_fn || s->lu_quiet || s->lu_mode != LTE_LU_KLU
        || s->lu_klu_solve != s->bound_solve)
        return 0;
    fegetexceptflag(&fl, FE_ALL_EXCEPT);
    reference(s, n);
    *made = 1;
    j.s = s;
    j.op = LTE_PASS_TOL;
    j.floor = s->has_charge ? s->chgtol / s->h1 : 0.0;
    lte_run(&j, n);
    if (lte_all_ok(&j)) b = ((lte_bound_t) s->bound_fn)(s->lu_sym, s->lu_num, s->lte, r, s->tq);
    fesetexceptflag(&fl, FE_ALL_EXCEPT);
    if (!(b <= s->skip_below)) return 0;
    s->err = b;
    s->bounded = 1;
    return 1;
}

/* `StepController._max_error` on one attempt: `compute_lte` by `formula`,
   `J^-1 Eg` with the reference row cut and restored (dense: numpy's
   `dgesv`; sparse: `sparse_solve`), `_reference` by `relref` folded into
   the running maximum, `tolerance`, `normalised_error`, `_normalised`'s
   mask and `np.max` -- numpy's operations in numpy's order.
   Assumes: the struct as lte.h says it (n >= 2, 0 <= iref < n, every
   pointer valid for its size; sparse, a bound StructuralKLU whose numeric
   exists).
   LTE_DONE: `err` the largest normalised error, `out` the new running
   maximum (relref not POINTLOCAL).
   THE BOUND (lte.h): `err` the bound where it is at most `skip_below`,
   `bounded` 1, no solve (J^-1 Eg not made).
   A bail (enum lte_status): `err` is not written; `out` and the work
   buffers may hold part of the work -- no caller reads them on a bail --
   and the inputs are only read.  Every return leaves the flags clear. */
long pcx_lte(lte_t *s)
{
    long n = s->n, r = s->iref, why;
    int made;
    s->reused = 0;
    s->bounded = 0;
    if (s->formula == LTE_FORMULA_STAGE) return stage_lte(s, n, r);
    if (!inputs_finite(s)) return lte_bail(s, LTE_BAIL_NONFINITE);
    if ((why = charge_lte(s, n)) != 0) return lte_bail(s, why);
    if (bounded(s, n, r, &made)) {
        feclearexcept(FE_ALL_EXCEPT);
        s->status = LTE_DONE;
        return LTE_DONE;
    }
    if ((why = solve_lte(s, n, r)) != 0) return lte_bail(s, why);
    if (!made) reference(s, n);
    if ((why = normalised_error(s, n)) != 0) return lte_bail(s, why);
    feclearexcept(FE_ALL_EXCEPT);
    s->status = LTE_DONE;
    return LTE_DONE;
}
