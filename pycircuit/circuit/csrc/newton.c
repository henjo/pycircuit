
#include <stdint.h>
#include <stddef.h>
#include <float.h>
#include <math.h>
#include <string.h>
#include "pcx_abi.h"
#include "pcx_minmax.h"
#include "pcx_dense.h"
#include "pcx_verdict.h"
#include "pcx_klu.h"
#include "pcx_held.h"
#include "pcx_kluseq.h"
#include "newton.h"
#include "lte.h"

/* THE ITERATION: `StandardNewton.solve_system` (chord 0) or
   `ChordNewton.solve_system` up to its fallback (chord 1), on the reduced
   system `_newton` hands them (`refnode_removed`: each evaluation at
   insert_row(x), the reference row of F and of J's rows and columns
   dropped), and at convergence `jacobian_only` at the converged point.
   Every float operation is the Python's, in its order; where the Python
   would take a course this cannot follow (a non-finite value, a LAPACK or
   KLU failure, a limiter's decline, a chord break, maxiter) it returns a
   bail and the Python repeats the solve.
   Assumes what `pcx_newton` assumes (newton.h).  Returns the status, also left
   in `status`.  NEWTON_CONVERGED: `x` the reduced solution, `iters`, and
   where fold_j is nonzero xc, Cj, qj, iqj, Geqj (and Jj where it has
   PCX_PASS_G).  A bail writes none of xc .. Jj.  Every return: `*num` the
   sparse chord's numeric where it made one (the caller frees it).  Its
   phases come first below, then `iterate`, which runs them. */

/* the result, left in `status` too */
static long finish(newton_t *s, long code)
{
    /* (THE AFFINE STEP's key, newton.h: kept on a converged call alone --
       a hand-back may leave the numeric on other values) */
    if (code != NEWTON_CONVERGED) s->jkey_have = 0;
    s->status = code;
    return code;
}

/* THE VECTOR PASSES ON THE POOL (newton.h's job): each block by the serial
   loops' own expressions -- remove_row_col's drop (`pcx_drop_ref`) and
   insert_row's put-back (`pcx_put_ref`, the full vector's scan after it),
   F's drop with `b = -F_r`, a finiteness scan, a copy, the step `x_next = x
   + b` with `xd = b` and x_next's scan -- a block's verdict 1, or 0 where
   its scan found a value not finite.  From NEWTON_VEC_MIN entries on the
   pool, whose workers' flags are raised in the caller's (pool.c); else one
   block, the caller alone */
static int nv_block(const newton_vec_t *v, long i0, long i1)
{
    long i, r = v->r, e = i1 < r ? i1 : r;
    switch (v->op) {
    case NEWTON_VEC_DROP:
    case NEWTON_VEC_DROPNEG:
        for (i = i0; i < e; i++) v->o[i] = v->a[i];
        for (i = i0 > r ? i0 : r; i < i1; i++) v->o[i] = v->a[i + 1];
        if (v->op == NEWTON_VEC_DROPNEG)
            for (i = i0; i < i1; i++) v->o2[i] = -v->o[i];
        return 1;
    case NEWTON_VEC_PUT:
        for (i = i0; i < e; i++) v->o[i] = v->a[i];
        if (i0 <= r && r < i1) v->o[r] = 0.0;
        for (i = i0 > r + 1 ? i0 : r + 1; i < i1; i++) v->o[i] = v->a[i - 1];
        if (v->scan)
            for (i = i0; i < i1; i++) if (!isfinite(v->o[i])) return 0;
        return 1;
    case NEWTON_VEC_FINITE:
        for (i = i0; i < i1; i++) if (!isfinite(v->a[i])) return 0;
        return 1;
    case NEWTON_VEC_COPY:
        memcpy(v->o + i0, v->a + i0, (size_t) (i1 - i0) * sizeof(double));
        return 1;
    default:   /* NEWTON_VEC_STEP */
        for (i = i0; i < i1; i++) v->o[i] = v->a[i] + v->b[i];
        for (i = i0; i < i1; i++) v->o2[i] = v->b[i];
        for (i = i0; i < i1; i++) if (!isfinite(v->o[i])) return 0;
        return 1;
    }
}

/* the job's blocks [lo, hi) (a pool_range_t) */
static void nv_range(const void *jv, long lo, long hi)
{
    newton_vec_t *v = (newton_vec_t *) jv;
    long b;
    for (b = lo; b < hi; b++) {
        long i0 = b * v->blk, i1 = i0 + v->blk < v->len ? i0 + v->blk : v->len;
        v->bok[b] = (unsigned char) nv_block(v, i0, i1);
    }
}

/* pass `op` over `len` entries -- `a` in, `o` (and `o2`, `b`) as the op
   reads them, `scan` PUT's -- on the pool or the caller: 1 where every
   block's verdict holds, else 0 */
static int nv(newton_t *s, long op, long len, const double *a, const double *b, double *o,
              double *o2, long scan)
{
    newton_vec_t v;
    long nb = 1, k;
    v.op = op, v.r = s->iref, v.len = len, v.blk = len, v.scan = scan;
    v.a = a, v.b = b, v.o = o, v.o2 = o2;
    if (len < 1) return 1;
    if (len >= NEWTON_VEC_MIN && s->nthreads >= 2 && s->pool_fn) {
        v.blk = (len + NEWTON_VEC_BLOCKS - 1) / NEWTON_VEC_BLOCKS;
        if (v.blk < NEWTON_VEC_BLOCK) v.blk = NEWTON_VEC_BLOCK;
        nb = (len + v.blk - 1) / v.blk;
    }
    if (nb > 1 && ((pool_fn_t) s->pool_fn)((void *) nv_range, &v, nb, s->nthreads))
        s->pooled++;
    else
        nv_range(&v, 0, nb);
    for (k = 0; k < nb; k++) if (!v.bok[k]) return 0;
    return 1;
}

/* `_C_lookup`'s equality test of the full seed it evaluates against the
   cached state: elementwise == (`alltrue(x_cached == x)`, a NaN never
   equal), the full seed being insert_row(x) -- +0.0 at the reference, so
   cx[r] is compared with 0.0.  The cached C where it holds (a hit), else
   NULL */
static const double *cache_hit(const newton_t *s, long m, long r)
{
    long i;
    if (!s->have_cache) return 0;
    for (i = 0; i < r; i++) if (!(s->cx[i] == s->x[i])) return 0;
    if (!(s->cx[r] == 0.0)) return 0;
    for (i = r; i < m; i++) if (!(s->cx[i + 1] == s->x[i])) return 0;
    return s->cC;
}

/* THE REFACTOR KEPT ON ITS GROWTH (`StructuralKLU._growth_keeps`): the full
   Newton's refactored numeric whose validation failed kept where KLU's
   reciprocal pivot growth of it reaches `rg_keep` (pcx_rgrowth_keeps),
   counted; 0 the hand-back as before */
static int full_kept(newton_t *s)
{
    if (!pcx_rgrowth_keeps(s->klu_rgrowth, s->rg_off, s->rg_keep, s->kAp, s->kAi, s->kAx,
                           s->klu_sym, s->klu_num, s->klu_common, s->b, s->n - 1)) return 0;
    if (s->held_st) s->held_st[PCX_HELD_KEPT]++;
    return 1;
}

/* The sparse full Newton's solve (newton.h): `StructuralKLU.solve` on its
   refactor path, in `b` -- klu_refactor of the run's numeric (none where it
   holds these very values: pcx_held.h, counted in `reused`), klu_solve,
   then the validation in numpy's operations and order -- its verdict by
   the sparse sum's bound where that decides (pcx_verdict.h: whatever the
   order), else: `A x` by the CSC kernel on KLU's arrays
   (`StructuralKLU._csc_residual`), |A x - rhs|, its maximum (a NaN fails it:
   numpy's max propagates one, and the Python's NaN residual fails its
   test), the scale `max(max |rhs|, 1e-300)` (rhs finite: a running `>`
   from +0.0 is numpy's maximum in any order), `not (resid <= tol)` -- a
   failure kept where the refactor's growth keeps it (`full_kept`) -- on a
   solver whose growth is one (newton.h's THE GROWTH OF ONE) the solution's
   finiteness, the verdict that test and that rule make together.  With
   no numeric yet (newton.h's THE RUN'S FIRST NUMERIC) its first solve:
   `_factor`, klu_solve, no validation.  Every other course is the Python's:
   a non-finite matrix or right-hand side, a singular matrix, a zero pivot,
   a failed solve or validation.  0, or the bail */
static int full_kept(newton_t *s);
static void kept_tag(const newton_t *s);
static long sparse_full(newton_t *s, long m)
{
    long i;
    double max_b = 0.0, max_r = 0.0, scale;
    /* (THE AFFINE STEP: kAx as it was -- scanned when gathered; THE KEPT
       KEYS: a factor's values) */
    if (!s->jkey_held && !s->kept_src && !nv(s, NEWTON_VEC_FINITE, s->knnz, s->kAx, 0, 0, 0, 0))
        return NEWTON_BAIL_JNONFINITE;
    if (!nv(s, NEWTON_VEC_FINITE, m, s->b, 0, 0, 0, 0)) return NEWTON_BAIL_BNONFINITE;
    if (!s->klu_num) {
        pcx_held_lost(s->held_st, s->held_v, s->knnz);
        s->klu_num = ((klu_factor_t) s->klu_factor)(s->kAp, s->kAi, s->kAx, s->klu_sym,
                                                    s->klu_common);
        if (!s->klu_num) return NEWTON_BAIL_KLU_FACTOR;
        s->num_made = 1;
        if (!((klu_solve_t) s->klu_solve)(s->klu_sym, s->klu_num, (int) m, 1, s->b, s->klu_common))
            return NEWTON_BAIL_KLU_SOLVE;
        return 0;
    }
    if (!s->growth_one) nv(s, NEWTON_VEC_COPY, m, s->b, 0, s->rb, 0, 0);
    if (s->jkey_held && s->held_st && s->held_st[PCX_HELD_OK]) {
        /* (THE AFFINE STEP: the numeric holds kAx -- refactored on it, or
           found holding it, by the call that gathered it, and nothing since:
           `pcx_held_same`'s verdict and count without its compare) */
        s->held_st[PCX_HELD_REUSED]++;
        s->reused++;
    } else if (pcx_held_same(s->held_st, s->held_v, s->kAx, s->knnz)) {
        s->reused++;
    } else {
        const int ok = ((klu_refactor_t) s->klu_refactor)(s->kAp, s->kAi, s->kAx, s->klu_sym,
                                                          s->klu_num, s->klu_common);
        pcx_held_refactored(s->held_st, s->held_v, s->kAx, s->knnz, ok);
        if (!ok) return NEWTON_BAIL_KLU_REFACTOR;
    }
    kept_tag(s);
    if (!((klu_solve_t) s->klu_solve)(s->klu_sym, s->klu_num, (int) m, 1, s->b, s->klu_common))
        return NEWTON_BAIL_KLU_SOLVE;
    if (s->growth_one) {
        /* THE GROWTH OF ONE: kAx finite (scanned above, or as gathered, or a
           factor's values), a finite x is held or kept, a non-finite one fails
           and is not kept (pcx_rgrowth_keeps) */
        return nv(s, NEWTON_VEC_FINITE, m, s->b, 0, 0, 0, 0) ? 0 : NEWTON_BAIL_KLU_RESIDUAL;
    }
    /* the validation's verdict by the sparse sum's bound where it decides
       (pcx_verdict.h: whatever the order); else -- packed, every time -- the
       CSC kernel's own value (`StructuralKLU._csc_residual`: one order on
       every layout) */
    if (!s->packed) {
        int v = pcx_resid_sparse(s->kAp, s->kAi, s->kAx, s->resid_tol, s->rb, s->b, s->ry,
                                 s->Is, s->ax, m);
        if (v == PCX_HOLDS) return 0;
        if (v == PCX_FAILS) return full_kept(s) ? 0 : NEWTON_BAIL_KLU_RESIDUAL;
        s->vdense++;
    }
    pcx_csc_mv(s->kAp, s->kAi, s->kAx, s->b, s->ry, m, 0);
    for (i = 0; i < m; i++) {
        double a = fabs(s->rb[i]);
        if (a > max_b) max_b = a;
    }
    for (i = 0; i < m; i++) {
        double d = fabs(s->ry[i] - s->rb[i]);
        if (isnan(d)) return full_kept(s) ? 0 : NEWTON_BAIL_KLU_RESIDUAL;
        if (d > max_r) max_r = d;
    }
    scale = pcx_py_max(max_b, 1e-300);
    if (!(max_r / scale <= s->resid_tol)) return full_kept(s) ? 0 : NEWTON_BAIL_KLU_RESIDUAL;
    return 0;
}

/* The step, in `b` (-F reduced in, the step out), as the Python's solver
   makes it on iteration `it`: the sparse chord (`StructuralKLU.chord_factor`:
   on the first `solve`'s sequence on the chord's numeric, `*num` after it;
   a solve on it every later one), the
   dense chord (SciPy's lu_factor -- dgetrf -- once, lu_solve -- dgetrs, 'N'
   -- every one), the sparse full Newton (`sparse_full`), or the full
   Newton's numpy.linalg.solve (numpy's own dgesv on the column-major copy).
   A non-finite matrix or right-hand side, and any LAPACK info or KLU
   failure, hands back (the Python chord breaks to its fallback; numpy
   raises LinAlgError).  `finite`: the dense J's entries.  0, or the bail */
static long solve_step(newton_t *s, long it, int finite, void **num)
{
    long m = s->n - 1;
    int m32 = (int) m, one32 = 1, info32 = 0;
    int64_t m64 = m, one64 = 1, info64 = 0;
    char trans = 'N';
    if (s->chord && s->klu_sym) {
        if (it == 0) {
            long st;
            if (!nv(s, NEWTON_VEC_FINITE, s->knnz, s->kAx, 0, 0, 0, 0)) return NEWTON_BAIL_JNONFINITE;
            if (!nv(s, NEWTON_VEC_FINITE, m, s->b, 0, 0, 0, 0)) return NEWTON_BAIL_BNONFINITE;
            /* `solve`'s sequence on the chord's numeric: the right-hand side
               kept for the residual (`rb`), the step into `b`; R the dense
               test's scratch (the full Newton's J reduced: not this call's) */
            nv(s, NEWTON_VEC_COPY, m, s->b, 0, s->rb, 0, 0);
            /* (the chord's own numeric: no values held -- pcx_held.h) */
            st = pcx_klu_step(&s->ck, s->rb, s->b, s->ry, s->ckt, m, !s->packed, NULL, NULL,
                              NULL);
            if (st == PCX_KLU_FACTOR) return NEWTON_BAIL_KLU_FACTOR;
            if (st == PCX_KLU_SOLVE) return NEWTON_BAIL_KLU_SOLVE;
            if (st) return NEWTON_BAIL_KLU_RESIDUAL;
            *num = s->ck.klu_out;
            return 0;
        }
        if (!nv(s, NEWTON_VEC_FINITE, m, s->b, 0, 0, 0, 0)) return NEWTON_BAIL_BNONFINITE;
        if (!((klu_solve_t) s->klu_solve)(s->klu_sym, *num, m32, 1, s->b, s->klu_common))
            return NEWTON_BAIL_KLU_SOLVE;
    } else if (s->chord) {
        if (it == 0) {
            if (!finite) return NEWTON_BAIL_JNONFINITE;
            ((dgetrf32_t) s->dgetrf)(&m32, &m32, s->A, &m32, s->ipiv32, &info32);
            if (info32 != 0) return NEWTON_BAIL_GETRF;
        }
        if (!nv(s, NEWTON_VEC_FINITE, m, s->b, 0, 0, 0, 0)) return NEWTON_BAIL_BNONFINITE;
        ((dgetrs32_t) s->dgetrs)(&trans, &m32, &one32, s->A, &m32, s->ipiv32, s->b, &m32,
                               &info32, 1);
        if (info32 != 0) return NEWTON_BAIL_GETRS;
    } else if (s->klu_sym) {
        return sparse_full(s, m);
    } else {
        ((dgesv64_t) s->dgesv)(&m64, &one64, s->A, &m64, s->ipiv64, s->b, &m64, &info64);
        if (info64 != 0) return NEWTON_BAIL_DGESV;
    }
    return 0;
}

/* `xdiff`: `_newton_limiter`'s closure where an element limits -- `cir.limit`
   on insert_row of x_next and of x, the reference dropped after, then
   `xdiff = x_next - x` (x_next limited in place) -- else the step itself.
   0, or the bail (a limiter declined: the walk stopped) */
static long limit_step(newton_t *s, walk_fn_t walk, long n, long r)
{
    long m = n - 1, i, e;
    if (!walk) {
        for (i = 0; i < m; i++) s->xd[i] = s->b[i];
        return 0;
    }
    pcx_put_ref(s->xn, s->xnf, n, r);
    pcx_put_ref(s->x, s->x0f, n, r);
    e = walk(s->wF, s->wPR, s->wTI, s->T, s->wNM, s->wOFF, s->wK, s->xnf, s->x0f, 0, s->wn,
             s->wctx);
    if (e < s->wn) return NEWTON_BAIL_WALKSTOP;
    pcx_drop_ref(s->xnf, s->xn, n, r);
    for (i = 0; i < m; i++) s->xd[i] = s->xn[i] - s->x[i];
    return 0;
}

/* `x_next = x + xdiff`, the limiter (`limit_step`), and a non-finite x_next
   handed back -- the next evaluation would not be the core's, and the
   convergence test reads every |x| and |x_next| finite.  No walk: one pass,
   `xd` the step itself.  0, or the bail */
static long next_x(newton_t *s, walk_fn_t walk, long n, long r)
{
    long m = n - 1, i, st;
    if (!walk) return nv(s, NEWTON_VEC_STEP, m, s->x, s->b, s->xn, s->xd, 0) ? 0 : NEWTON_BAIL_XNEXT;
    for (i = 0; i < m; i++) s->xn[i] = s->x[i] + s->b[i];
    if ((st = limit_step(s, walk, n, r)) != 0) return st;
    for (i = 0; i < m; i++) if (!isfinite(s->xn[i])) return NEWTON_BAIL_XNEXT;
    return 0;
}

/* `absJ` as its readers take it -- the convergence test's dense verdict, the
   rounding floor, the iteration limit's report: none reads it otherwise --
   with |J| on KLU's pattern written in first where the iteration that
   formed J left it due (`evaluate`): the same |kAx| at the same places as
   written at once (zero off them) */
static const double *absj(newton_t *s)
{
    long k;
    if (s->absj_due) {
        for (k = 0; k < s->knnz; k++) s->absJ[s->kabs[k]] = fabs(s->kAx[k]);
        s->absj_due = 0;
    }
    return s->absJ;
}

/* `toolkit.dot(abs(J), ax_next)` into `Is`: numpy's own dgemv on |J|
   (row-major, as np.dot calls it on a C-ordered matrix) -- on THE PACKED
   LAYOUT the CSC kernel on KLU's arrays, `_packed.PatternMatrix.matvec`'s */
static void abs_product(newton_t *s, long m)
{
    if (s->packed)
        pcx_csc_mv(s->kAp, s->kAi, s->kAx, s->ax, s->Is, m, 1);
    else
        ((dgemv64_t) s->dgemv)(PCX_CBLAS_ROW_MAJOR, PCX_CBLAS_NO_TRANS, m, m, 1.0, absj(s), m,
                               s->ax, 1, 0.0, s->Is, 1);
}

/* nrsolver's convergence test, entry by entry, in its operations and
   order: `abs(xdiff) < reltol * maximum(ax_next, abs(x)) + xtol`, then --
   only where that holds: the product feeds nothing else and no flag is
   read here -- `aF < reltol * I_scale + abstol` with `I_scale =
   toolkit.dot(abs(J), ax_next) + aF`: on a KLU path (|J| zero off the
   pattern) its verdict by the sparse sum's bound where that decides
   (pcx_verdict.h), else numpy's own dgemv (row-major, as np.dot calls it on
   a C-ordered matrix) -- written `!(a < b)` so a NaN fails, as numpy's `<`.
   Assumes x and x_next finite (checked) */
static int converged(newton_t *s, long m)
{
    long i;
    int conv_x = 1, conv_f = 1;
    for (i = 0; i < m; i++) {
        double axi = fabs(s->xn[i]), axo = fabs(s->x[i]);
        /* np.maximum(ax_next, abs(x)): both finite here, where this ternary
           is the same value; it would not propagate a NaN as np.maximum
           does */
        double mx = pcx_np_maximum(axi, axo);
        s->ax[i] = axi;
        if (!(fabs(s->xd[i]) < s->reltol * mx + s->xtol[i])) conv_x = 0;
    }
    /* (the residual's test only where the step's holds: its product feeds
       nothing else, and no flag is read here) */
    if (!conv_x) return 0;
    if (s->klu_sym && !s->packed) {
        /* on KLU's pattern (|J| zero off it): the verdict by the sparse
           sum's bound where it decides (pcx_verdict.h); packed, the CSC
           kernel's own value decides, every time */
        int v = pcx_scale_sparse(s->kAp, s->kAi, s->kAx, s->ax, s->Fr, s->reltol, s->abstol,
                                 s->Is, s->ry, m);
        if (v != PCX_UNDECIDED) return v == PCX_HOLDS;
        s->vdense++;
    }
    abs_product(s, m);
    for (i = 0; i < m; i++) {
        double aF = fabs(s->Fr[i]);
        double Is = s->Is[i] + aF;
        if (!(aF < s->reltol * Is + s->abstol[i])) conv_f = 0;
    }
    return conv_f;
}

/* the update's largest entry, `float(np.max(np.abs(xdiff)))`: every |xd|
   finite here, where a scan from -INFINITY is numpy's maximum */
static double step_size(const newton_t *s, long m)
{
    long i;
    double size = -INFINITY;
    for (i = 0; i < m; i++) if (fabs(s->xd[i]) > size) size = fabs(s->xd[i]);
    return size;
}

/* THE ROUNDING FLOOR (`nrsolver._within_rounding`), on a full Newton's
   iteration whose update failed and stopped contracting: the residual's
   test made whole -- |J| |x_next| by numpy's own dgemv, as the test's, and
   `I_scale` (Isf) that plus |F| -- then, where it holds, the unknowns
   failing the update (`np.flatnonzero`'s order), `floor_rows` at a time:
   their rows of J^-1 by `np.linalg.solve(J.T, E)` on a dense J (dgesv on J
   reduced row-major, which is J^T's column-major copy, made afresh for each
   block as numpy's solve makes it; the iteration's J is `J`, the floor
   needing a previous iteration), klu_tsolve on the run's numeric (this
   iteration's refactor) on KLU's; each floor `eps * np.dot(|row|,
   I_scale)` (numpy's DOUBLE_dot: 0.0 plus ddot) and the update within its
   tolerance plus it.  1 where every failing unknown is; 0 at the first
   block with one that is not, and where a solve fails (dgesv's info:
   numpy's LinAlgError; KLU's) */
static int floor_holds(newton_t *s, long m)
{
    long n = s->n, r = s->iref, i, j, c, k = 0, lo, kk;
    abs_product(s, m);
    for (i = 0; i < m; i++) {
        double aF = fabs(s->Fr[i]);
        s->Isf[i] = s->Is[i] + aF;
        if (!(aF < s->reltol * s->Isf[i] + s->abstol[i])) return 0;
    }
    for (i = 0; i < m; i++) {
        double mx = pcx_np_maximum(fabs(s->xn[i]), fabs(s->x[i]));
        if (!(fabs(s->xd[i]) < s->reltol * mx + s->xtol[i])) s->ffail[k++] = i;
    }
    if (k == 0) return 0;
    for (lo = 0; lo < k; lo += s->floor_rows) {
        kk = k - lo < s->floor_rows ? k - lo : s->floor_rows;
        for (j = 0; j < kk * m; j++) s->Ef[j] = 0.0;
        for (c = 0; c < kk; c++) s->Ef[c * m + s->ffail[lo + c]] = 1.0;
        if (s->klu_sym) {
            if (!((klu_solve_t) s->klu_tsolve)(s->klu_sym, s->klu_num, (int) m, (int) kk, s->Ef,
                                               s->klu_common))
                return 0;
        } else {
            int64_t m64 = m, k64 = kk, info64 = 0;
            pcx_reduce_rm(s->J, s->Tf, n, r);
            ((dgesv64_t) s->dgesv)(&m64, &k64, s->Tf, &m64, s->ipivf, s->Ef, &m64, &info64);
            if (info64 != 0) return 0;
        }
        for (c = 0; c < kk; c++) {
            double fl, mx;
            i = s->ffail[lo + c];
            for (j = 0; j < m; j++) s->af[j] = fabs(s->Ef[c * m + j]);
            fl = DBL_EPSILON * (0.0 + ((ddot64_t) s->ddot)(m, s->af, 1, s->Isf, 1));
            mx = pcx_np_maximum(fabs(s->xn[i]), fabs(s->x[i]));
            if (!(fabs(s->xd[i]) < s->reltol * mx + s->xtol[i] + fl)) return 0;
        }
    }
    return 1;
}

/* `jacobian_only` at the converged point x: G, C, q -- C and q alone where
   J is unread (fold_j holds the passes) or the error test takes the seed's
   factors (lte_held: Jj not written).  Cj is both Cin and C: the passes
   always have C, so the companion reads the C just made; F is not written
   (no PCX_PASS_I) */
static void fold(newton_t *s, core_fn_t core, long n)
{
    long want = s->lte_held ? PCX_PASS_C : s->fold_j;
    /* (THE AFFINE C: Cj holding the run's one C, q alone -- Geqj from it) */
    if (s->lte_affine && s->cj_held) {
        want &= ~PCX_PASS_C;
        s->c_spared++;
    }
    s->c_made = (want & PCX_PASS_C) != 0;
    nv(s, NEWTON_VEC_PUT, n, s->x, 0, s->xc, 0, 0);
    core(s->core, s->xc, s->T,
         want | s->pattern | (s->sets ? PCX_WANT_SETS : 0),
         s->formula,
         s->a0, s->a1, s->a2, s->h,
         s->theta, s->q1, s->q2, s->iq1, s->u, s->Cj, s->Cj, s->qj, s->iqj, s->Geqj, s->F,
         s->Jj);
}

/* the chord's contraction test: `size = float(np.max(np.abs(xdiff)))` --
   np.max propagates a NaN, which a plain `>` scan would skip; from
   -INFINITY, below any |v| -- then `not np.isfinite(size) or not size <
   prev`, as the Python spells it.  1: the chord breaks; else `prev` is the
   size */
static int chord_breaks(const newton_t *s, long m, double *prev, int *have_prev)
{
    long i;
    double size = -INFINITY;
    for (i = 0; i < m; i++) {
        double v = fabs(s->xd[i]);
        if (isnan(v)) { size = v; break; }
        if (v > size) size = v;
    }
    if (!isfinite(size) || (*have_prev && !(size < *prev))) return 1;
    *prev = size;
    *have_prev = 1;
    return 0;
}

/* `_chord_settled`'s dominant component of the increment just taken:
   `int(np.argmax(np.abs(xdiff) / tol))`, tol the update
   test's (`reltol * np.maximum(ax_next, abs(x)) + xtol`), the first of
   equal maxima as the strict `>` scan finds it (every |xd| is finite here:
   the contraction test passed); `d` its increment, for the next iteration */
static long chord_dominant(const newton_t *s, long m, double *d)
{
    long i, k = 0;
    double best = -1.0;
    for (i = 0; i < m; i++) {
        double mx = pcx_np_maximum(fabs(s->xn[i]), fabs(s->x[i]));
        double w = fabs(s->xd[i]) / (s->reltol * mx + s->xtol[i]);
        if (w > best) { best = w; k = i; }
    }
    *d = s->xd[k];
    return k;
}

/* `_chord_settled`: 1 where an iterate the update test accepts is settled
   -- lambda (this increment over the last at the last's dominant component
   `k`, its increment `d`) under 1/2, or under 1 with max |xd|/tol x
   lambda/(1-lambda) under 1; the same operations in the same order */
static int chord_settled(const newton_t *s, long m, long k, double d)
{
    long i;
    double lam, w = 0.0;
    if (d == 0.0) return 1;
    lam = s->xd[k] / d;
    if (lam < 0.5) return 1;
    if (!(lam < 1.0)) return 0;
    for (i = 0; i < m; i++) {
        double mx = pcx_np_maximum(fabs(s->xn[i]), fabs(s->x[i]));
        double v = fabs(s->xd[i]) / (s->reltol * mx + s->xtol[i]);
        if (v > w) w = v;
    }
    return w * (lam / (1.0 - lam)) < 1.0;
}

/* THE AFFINE STEP's held J (newton.h): 1 where this evaluation takes the J
   kAx holds -- the loop's call, the first iterate's run, the sparse full
   Newton's first evaluation on the pattern, the key the last gather's --
   in `jkey_held`, which `sparse_full` reads too */
static int jkey_take(newton_t *s, long it, int full)
{
    s->jkey_held = s->affine && it == 0 && full && s->first_iter && !s->chord && s->klu_sym
                   && s->pattern && s->jkey_have && s->jkey_formula == s->formula
                   && s->jkey_a0 == s->a0 && s->jkey_h == s->h && s->jkey_theta == s->theta;
    return (int) s->jkey_held;
}

/* the gather's turn (THE AFFINE STEP, newton.h): 0 where kAx is held, else 1
   with the key of the J about to be gathered -- the loop's call's first
   evaluation where the first iterate is taken, else none */
static int jkey_gather(newton_t *s, long it)
{
    if (s->jkey_held) return 0;
    s->jkey_have = s->affine && it == 0 && s->first_iter && !s->chord;
    s->jkey_formula = s->formula;
    s->jkey_a0 = s->a0;
    s->jkey_h = s->h;
    s->jkey_theta = s->theta;
    return 1;
}

/* THE KEPT KEYS (newton.h): 1 where this evaluation takes the J values of
   the kept factor its key's tag names (`kept_src`) -- the affine step's
   conditions but the last gather's key: the loop's call, the first
   iterate's run, the sparse full Newton's first evaluation on the pattern,
   a numeric to look in */
static int kept_take(newton_t *s, long it, int full)
{
    double key[4];
    if (!(s->kept_keys && s->tag_find && s->affine && it == 0 && full && s->first_iter && !s->chord
          && s->klu_sym && s->pattern && s->klu_num)) return 0;
    key[0] = (double) s->formula;
    key[1] = s->a0;
    key[2] = s->h;
    key[3] = s->theta;
    s->kept_src = ((pcx_tag_find_t) s->tag_find)(s->klu_num, key);
    s->kept_held = s->kept_src != 0;
    return (int) s->kept_held;
}

/* THE KEPT KEYS: the numeric -- a factor of kAx now -- tagged with kAx's key
   where the loop's call gathered (or held) one */
static void kept_tag(const newton_t *s)
{
    double key[4];
    if (!(s->kept_keys && s->tag_set && s->jkey_have)) return;
    key[0] = (double) s->jkey_formula;
    key[1] = s->jkey_a0;
    key[2] = s->jkey_h;
    key[3] = s->jkey_theta;
    ((pcx_tag_set_t) s->tag_set)(s->klu_num, key);
}

/* the pattern's values into kAx (|J| on it made where read, `absj`): a kept
   factor's (THE KEPT KEYS -- their key then the one kAx holds, as a gather
   keys it), none where THE AFFINE STEP holds them, else J's -- packed
   (`kpp`, the core's pattern), or through `kat` */
static void gather(newton_t *s, long it, int packed, const double *J)
{
    long k;
    if (s->kept_src) {
        nv(s, NEWTON_VEC_COPY, s->knnz, s->kept_src, 0, s->kAx, 0, 0);
        (void) jkey_gather(s, it);
    } else if (jkey_gather(s, it) && packed) {
        for (k = 0; k < s->knnz; k++) {
            const int64_t p = s->kpp[k];
            s->kAx[k] = p >= 0 ? s->Jp[p] : 0.0;
        }
    } else if (!s->jkey_held) {
        for (k = 0; k < s->knnz; k++) s->kAx[k] = J[s->kat[k]];
    }
}

/* THE AFFINE STEP's error test (newton.h): 1 where the loop's call took the
   first iterate on the sparse full Newton and the fold feeds a test -- the
   test then solves on the Newton's own numeric (`lte_held`) */
/* THE AFFINE C (newton.h): the affine step's conditions on the call --
   `affine_test`'s, the iteration's apart */
static int affine_c(const newton_t *s)
{
    return s->affine && s->first_iter && !s->chord && !s->walk_fn && s->klu_sym;
}

/* the first evaluation's C where the call holds one: the chord fallback's
   (`cin`), the cache's at its own point (`cache_hit`), or THE AFFINE C's --
   the cache's C the run's one, at any seed (counted in `c_spared`); else
   NULL: the evaluation makes C */
static const double *first_c(newton_t *s, const double *cin, long m, long r)
{
    const double *c = cin ? cin : cache_hit(s, m, r);
    if (!c && s->have_cache && s->cc_held && affine_c(s)) {
        c = s->cC;
        s->c_spared++;
    }
    return c;
}

static int affine_test(newton_t *s, long it, walk_fn_t walk)
{
    s->lte_affine = s->affine && it == 0 && s->first_iter && !s->chord && !walk && s->fold_j
                    && s->klu_sym;
    return (int) s->lte_affine;
}

/* One evaluation at insert_row(x) (`_tran_core.evaluate`): the
   iteration's buffers (the first's kept apart -- the chord's companion and
   the write-back read them), the full x, the core's passes -- every one
   where J is formed (`full`), else the chord's `residual_only` -- then the
   right-hand side `-F_s` and, formed, J reduced for the solve and |J| for
   the test (`finite`: every entry of J finite).  0, or the status to stop
   with */
/* THE EARLY ABORT's check (newton.h): the error test on the first iterate
   -- `xf`, its q -- by the factors the solve holds, the record's x, q and
   factorisation put back after the one call.  1 over `early_th` (`early_err`
   set), else 0 (a hand-back of the test is no abort: the Python's
   `_early_estimate` makes none there either) */
static int early(newton_t *s, const double *q, void *num)
{
    lte_t *le = (lte_t *) s->early_lte;
    const double *xc0 = le->xc, *q0 = le->q;
    long st;
    le->xc = s->xf;
    le->q = q;
    le->lu_mode = s->chord ? (s->klu_sym ? LTE_LU_KLU : LTE_LU_GETRS32) : LTE_LU_GETRS64;
    le->lu_quiet = 1;
    le->luA = s->A;
    le->lu_ipiv64 = s->ipiv64;
    le->lu_ipiv32 = s->ipiv32;
    le->lu_num = num;
    le->lu_sym = s->klu_sym;
    le->lu_common = s->klu_common;
    le->lu_klu_solve = s->klu_solve;
    le->lu_dgetrs64 = s->dgetrs64;
    le->lu_dgetrs32 = s->dgetrs;
    st = ((__typeof__(&pcx_lte)) s->early_lte_fn)(le);
    le->lu_mode = LTE_LU_NONE;
    le->lu_quiet = 0;
    le->xc = xc0;
    le->q = q0;
    if (st != LTE_DONE) return 0;
    s->early_checks = 1;
    if (!(le->err > s->early_th)) return 0;
    s->early_err = le->err;
    return 1;
}

static long evaluate(newton_t *s, long it, int full, long first_bits, const double *Cin0,
                     int *finite, void *num)
{
    long n = s->n, m = n - 1, r = s->iref, k;
    core_fn_t core = (core_fn_t) s->core_fn;
    const double *Cin;
    long bits;
    int packed;
    double *F, *J, *C, *q, *iq, *Geq;
    if (it == 0) { F = s->F0; J = s->J0; C = s->C0; q = s->q0; iq = s->iq0; Geq = s->Geq0; }
    else { F = s->F; J = s->J; C = s->C; q = s->q; iq = s->iq; Geq = s->Geq; }
    /* insert_row: the full x of this evaluation; a non-finite one hands
       back (`_tran_core.evaluate` declines one: the Python's course is
       not the core's) */
    if (!nv(s, NEWTON_VEC_PUT, n, s->x, 0, s->xf, 0, 1)) return NEWTON_BAIL_X;
    if (full) {
        bits = (it == 0) ? first_bits : PCX_WANT_ALL;
        Cin = (it == 0 && Cin0) ? Cin0 : C;
    } else {
        /* the chord's `residual_only` (i, q), its companion from the
           held C: the cache's, else the first evaluation's -- what
           `tr._Cmat` holds after the first */
        bits = PCX_PASS_I;
        Cin = Cin0 ? Cin0 : s->C0;
    }
    /* (on KLU's pattern, J packed on the core's and no Geq: `kpp`, `Jp`) */
    packed = s->klu_sym && s->pattern && s->kpp;
    /* (THE AFFINE STEP, newton.h: kAx holds this attempt's J -- its key the
       last gather's -- or THE KEPT KEYS: a kept factor's values are its J;
       so the core makes no G pass and no J: PCX_WANT_PACKED with no
       PCX_PASS_G writes neither Geq nor J) */
    s->kept_src = 0;
    if (jkey_take(s, it, full) || kept_take(s, it, full))
        bits = (bits & ~PCX_PASS_G) | PCX_WANT_PACKED;
    core(s->core, s->xf, s->T,
         bits | s->pattern | (packed ? PCX_WANT_PACKED : 0) | (s->sets ? PCX_WANT_SETS : 0),
         s->formula,
         s->a0, s->a1, s->a2, s->h, s->theta,
         s->q1, s->q2, s->iq1, s->u, Cin, C, q, iq, Geq, F, packed ? s->Jp : J);
    /* the first iterate evaluated, the seed's factors still in place (A is
       written below, the numeric only by the next solve): the early abort's
       check where armed -- the chord on its factors, the full Newton dense */
    if (it == 1 && s->early_lte && (s->chord || !s->klu_sym) && early(s, q, num))
        return NEWTON_EARLY;
    /* `-F_s`: F reduced, negated (no scaler: `_tran_newton_c` declines
       one, and NoneScaler's leaves J and F as they are) */
    nv(s, NEWTON_VEC_DROPNEG, m, F, 0, s->Fr, s->b, 0);
    if (full && s->klu_sym) {
        /* the pattern's values (`gather`), the full Newton's validation
           reading J reduced itself (`R`) */
        gather(s, it, packed, J);
        s->absj_due = 1;
        /* (on the pattern the full Newton's reduced J -- `R`, zero off the
           pattern -- is made where its validation's dense test reads it:
           `sparse_full`) */
        if (!s->chord && !s->pattern) {
            /* (no pattern: J reduced whole, and `_ours`'s count -- as many
               nonzeros as the pattern's values, `v != 0.0` counting a NaN
               as numpy's count_nonzero does) */
            long nz_a = 0;
            pcx_reduce_rm(J, s->R, n, r);
            for (k = 0; k < s->knnz; k++) nz_a += s->kAx[k] != 0.0;
            if (pcx_count_nonzero(s->R, m * m) != nz_a) return NEWTON_BAIL_KLU_FOREIGN;
        }
    } else if (full) {
        /* remove_row_col of J: A column-major, the copy numpy's solve
           (and SciPy's lu_factor) hands LAPACK, so LAPACK factors the
           same matrix in the same layout; absJ row-major, `abs(J)` as
           the convergence test's dgemv reads it */
        *finite = pcx_reduce_cm_abs(J, s->A, s->absJ, n, r);
    }
    return 0;
}

/* The Newton loop (`StandardNewton` / `ChordNewton.solve_system` on the
   reduced system `_newton` hands them): per iteration the evaluation at
   insert_row(x) (`evaluate`: the core's residual, and J where the
   iteration forms it), the step (`solve_step`), x_next and the limiter
   (`limit_step`), the convergence test (`converged` -- none on the first
   iterate where `first_iter` takes it, newton.h -- a chord's also
   `chord_settled`, the full Newton's stalled update its rounding floor --
   `step_size`, `floor_holds` -- then `jacobian_only` there: `fold`), the
   chord's contraction (`chord_breaks`) and its dominant component
   (`chord_dominant`).  Contract: THE ITERATION, at the top of this file.
   `cin`: the first evaluation's C where the caller knows it (the chord's
   fallback), else the cache's (`cache_hit`); `c0`, where given, the C the
   first evaluation used */
static long iterate(newton_t *s, void **num, const double *cin, const double **c0)
{
    long n = s->n, m = n - 1, r = s->iref, it, st;
    int finite = 1;   /* the last full iteration's J: every entry finite */
    core_fn_t core = (core_fn_t) s->core_fn;
    walk_fn_t walk = (walk_fn_t) s->walk_fn;
    double prev = 0.0;   /* the chord's last step size (`prev`) */
    int have_prev = 0;   /* (`prev is not None`) */
    long dom = -1;       /* the last increment's dominant component (`prev_dx`; none: -1) */
    double dom_d = 0.0;  /* its increment */
    double size_prev = 0.0;  /* the full Newton's last update's largest entry (`size_prev`) */
    int have_size = 0;       /* (`size_prev is not None`) */
    const double *Cin0;  /* cC where the full seed equals cx (a cache hit), else NULL */
    long first_bits;     /* the first evaluation's want bits */
    s->iters = 0;
    s->lte_held = s->lte_affine = s->jkey_held = s->kept_held = 0;
    s->kept_src = 0;
    s->c_made = s->c_spared = 0;
    s->early_checks = 0;
    s->status = NEWTON_RUNNING;
    /* the seed, reduced (remove_row_col); a hit evaluates without the C
       pass, its C the cached one: as `_tran_core.evaluate` drops its C bit
       on `_C_lookup`'s hit */
    nv(s, NEWTON_VEC_DROP, m, s->xseed, 0, s->x, 0, 0);
    Cin0 = first_c(s, cin, m, r);
    if (c0) *c0 = Cin0 ? Cin0 : s->C0;
    first_bits = Cin0 ? (PCX_PASS_G | PCX_PASS_I) : PCX_WANT_ALL;
    for (it = 0; it < s->maxiter; it++) {
        /* J evaluated: every iteration of the full Newton, the chord's first */
        int full = (it == 0) || !s->chord;
        if ((st = evaluate(s, it, full, first_bits, Cin0, &finite, *num)) != 0)
            return finish(s, st);
        if ((st = solve_step(s, it, finite, num)) != 0) return finish(s, st);
        if ((st = next_x(s, walk, n, r)) != 0) return finish(s, st);
        /* (THE FIRST ITERATE ACCEPTED, newton.h `first_iter`: the full
           Newton's first iterate on an affine residual, untested) */
        st = (it == 0 && s->first_iter && !s->chord && !walk) ? 1 : converged(s, m);
        /* the Python's count: `i + 1`, the chord's `done` */
        s->iters = it + 1;
        /* (and a chord iterate settled: `_chord_settled`) */
        if (st && s->chord && dom >= 0 && !chord_settled(s, m, dom, dom_d)) st = 0;
        /* (or the full Newton's update stalled -- not under half the last
           one's largest entry -- within the rounding floor) */
        if (!st && !s->chord) {
            double size = step_size(s, m);
            if (have_size && !(size < 0.5 * size_prev) && floor_holds(s, m)) st = 1;
            size_prev = size;
            have_size = 1;
        }
        if (st) {
            nv(s, NEWTON_VEC_COPY, m, s->xn, 0, s->x, 0, 0);
            /* (the error test on the seed's factors: the sparse chord
               converged within `lte_seed` iterations -- its numeric is this
               call's) */
            s->lte_held = s->fold_j && s->chord && s->klu_sym && s->lte_seed > 0
                          && s->iters <= s->lte_seed;
            /* (THE AFFINE STEP's: on the Newton's own numeric) */
            if (affine_test(s, it, walk)) s->lte_held = 1;
            if (s->fold_j) fold(s, core, n);
            return finish(s, NEWTON_CONVERGED);
        }
        if (s->chord && chord_breaks(s, m, &prev, &have_prev))
            return finish(s, NEWTON_BAIL_CHORDBREAK);
        if (s->chord) dom = chord_dominant(s, m, &dom_d);
        /* `x = x_next` */
        nv(s, NEWTON_VEC_COPY, m, s->xn, 0, s->x, 0, 0);
    }
    /* the last iteration's residual scale |J| |x_next| (its test made it
       only where the update's held), for the iteration limit's report
       (`nrsolver._worst_row_report`): as the test's */
    abs_product(s, m);
    return finish(s, NEWTON_BAIL_MAXITER);
}

/* THE CHORD'S FALLBACK (newton.h): the full Newton from the same seed, its
   first evaluation's C the chord's first (`c0`), the early check disarmed
   (the chord made the one `judged` makes) -- `iters` the chord's and its own,
   the chord's early checks kept.  Its status */
static long fallback(newton_t *s, const double *c0)
{
    void *none = 0;   /* (the full Newton holds no chord numeric) */
    void *lte = s->early_lte;
    const long done = s->iters, checks = s->early_checks;
    long st;
    s->chord = 0;
    s->early_lte = 0;
    st = iterate(s, &none, c0, 0);
    s->chord = 1;
    s->early_lte = lte;
    s->early_checks = checks;
    if (st != NEWTON_CONVERGED) return st;
    s->fb_iters = s->iters;
    s->iters += done;
    s->fallbacks = 1;
    return st;
}

/* the entry (contract: newton.h): the sparse chord's numeric as the
   outcome leaves it (THE CHORD'S NUMERIC) -- a hand-back's counts as they
   were, the Python's repeat makes its own */
long pcx_newton(newton_t *s)
{
    void *num = 0;
    pcx_klu_t *k = &s->ck;
    const long r0 = k->refactors, f0 = k->factors, p0 = k->pivot_fallbacks,
               q0 = k->residual_fallbacks, k0 = k->residual_kept;
    long status;
    const double *c0 = 0;
    k->klu_out = k->klu_num;
    s->fallbacks = s->fb_iters = s->num_made = 0;
    s->reused = 0;
    status = iterate(s, &num, 0, &c0);
    s->fb_limit = 0;
    if (s->chord && s->fb_on && (status == NEWTON_BAIL_CHORDBREAK || status == NEWTON_BAIL_MAXITER)
        && (!s->early_lte || s->iters >= 2)) {
        status = fallback(s, c0);
        s->fb_limit = status == NEWTON_BAIL_MAXITER && s->limit_ok;
    }
    if (s->chord && s->klu_sym) {
        const int back = status != NEWTON_CONVERGED && status != NEWTON_EARLY && !s->fb_limit;
        if (back || !s->ck_defer) pcx_klu_finish(k, back);
        k->klu_num = k->klu_out;
        if (back) {
            if (s->num_made) {
                pcx_klu_free(k, s->klu_num);
                s->klu_num = 0;
                s->num_made = 0;
            }
            k->refactors = r0;
            k->factors = f0;
            k->pivot_fallbacks = p0;
            k->residual_fallbacks = q0;
            k->residual_kept = k0;
        }
    }
    return status;
}
