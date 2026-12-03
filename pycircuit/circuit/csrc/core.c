
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "pcx_abi.h"
#include "core.h"
/* passes 0 G, 1 C, 2 i, 3 q; their want bits pcx_pass (pcx_abi.h).  A class
   with a fused group (z_fn) is evaluated once a call, before the passes,
   for every pass the call wants, into its staging (zst, in vals); each
   pass then pulls its bins from the values its slots read (`one_pass`) --
   the bins as the slots' bincount makes them.  b_fz, a batch's group (-1:
   none) */
/* a ztab row: core.h's `core_ztab` names its columns */
/* `body` for each matrix entry the call writes (`sets`: the packed sets'
   entries, `s` the pattern's index; `patt`: the pattern's; else all n x n),
   `s` the entry's index in the call's matrices.  It captures from the
   function: `sets`, `patt`, `pk` (the pattern's cursor), `s` (assigned: the
   entry's index -- not a struct), `c` (the core: npat, pat) and `n`.  The
   entries off the pattern are left as the caller's buffers hold them
   (zero) */
#define EACH_ENTRY(body) do { \
        if (sets) { for (s = 0; s < c->npat; s++) { body; } } \
        else if (patt) { for (pk = 0; pk < c->npat; pk++) { s = c->pat[pk]; body; } } \
        else { for (s = 0; s < n * n; s++) { body; } } \
    } while (0)
/* J packed (PCX_WANT_PACKED): for each pattern entry, `J[pk] = bG[s] +
   (geq)`, `geq` the companion's entry at `s` as the formula makes it -- the
   same operations as `Geq[s] = geq` then `J[s] = bG[s] + Geq[s]` -- and no
   Geq; `s` the pattern's entry, or (`sets`) its index.  It captures `sets`,
   `pk`, `s`, `c`, `bG` and `J` */
#define PACKED_J(geq) do { \
        for (pk = 0; pk < c->npat; pk++) { s = sets ? pk : c->pat[pk]; J[pk] = bG[s] + (geq); } \
    } while (0)
/* THE BYPASS (core.h's bp_ fields).  `within`: `now` lies within the
   bypass's tolerance of `then` (a NaN never does) */
static int within(const hdl_core_t *c, double now, double then)
{
    double a = fabs(now), b = fabs(then);
    return fabs(now - then) <= c->bp_rt * (a > b ? a : b) + c->bp_vn;
}

/* y = y0 + M d, M k x k row-major: a bypassed element's output, linear at
   its reference */
static void linear(const double *y0, const double *M, const double *d, long k, double *y)
{
    long r, j;
    for (r = 0; r < k; r++) {
        double t = y0[r];
        for (j = 0; j < k; j++) t += M[r * k + j] * d[j];
        y[r] = t;
    }
}

/* element e of group z at its inputs X: 1 where it is bypassed -- its
   passes `zw` made from its reference, linear at X, into its staging rows
   (G and C the reference's, copied where another call's are there) -- 0
   where it is to be evaluated */
static int bypassed(const hdl_core_t *c, long z, long zw, long e, const double *X, double T,
                    double *G, double *C, double *I, double *Q)
{
    const int64_t *zt = c->ztab + ZT_WIDTH * z;
    long k = zt[ZT_K], g = zt[ZT_PR] + e, j;
    const double *R, *Gr, *Cr;
    double dX[CORE_MAX_INPUTS];
    if (!c->bp_st[g] || c->bp_T[g] != T) return 0;
    R = c->bp_ref + c->bp_at[z] + e * (3 * k + 2 * k * k);
    if (!within(c, X[0], R[0])) return 0;
    for (j = 1; j < k; j++)
        if (!within(c, X[j] - X[0], R[j] - R[0])) return 0;
    Gr = R + 3 * k;
    Cr = Gr + k * k;
    for (j = 0; j < k; j++) dX[j] = X[j] - R[j];
    if (zw & PCX_PASS_I) linear(R + k, Gr, dX, k, I);
    if (zw & PCX_PASS_Q) linear(R + 2 * k, Cr, dX, k, Q);
    if ((zw & (PCX_PASS_G | PCX_PASS_C)) && c->bp_st[g] == 2) {
        memcpy(G, Gr, sizeof(double) * (size_t) (k * k));
        memcpy(C, Cr, sizeof(double) * (size_t) (k * k));
        c->bp_st[g] = 1;
    }
    c->bp_n[g]++;
    return 1;
}

/* element e of group z after its kernel made the passes `zw` at X: a full
   evaluation (every pass its group has) is its reference -- inputs, i, q,
   G, C and the temperature; a partial one that wrote G or C leaves the
   staging's another call's */
static void bypass_keep(const hdl_core_t *c, long z, long zw, long e, const double *X, double T,
                        const double *G, const double *C, const double *I, const double *Q)
{
    const int64_t *zt = c->ztab + ZT_WIDTH * z;
    long k = zt[ZT_K], g = zt[ZT_PR] + e;
    double *R;
    if ((zw & zt[ZT_PASSES]) != zt[ZT_PASSES]) {
        if ((zw & (PCX_PASS_G | PCX_PASS_C)) && c->bp_st[g]) c->bp_st[g] = 2;
        return;
    }
    R = c->bp_ref + c->bp_at[z] + e * (3 * k + 2 * k * k);
    memcpy(R, X, sizeof(double) * (size_t) k);
    memcpy(R + k, I, sizeof(double) * (size_t) k);
    memcpy(R + 2 * k, Q, sizeof(double) * (size_t) k);
    memcpy(R + 3 * k, G, sizeof(double) * (size_t) (k * k));
    memcpy(R + 3 * k + k * k, C, sizeof(double) * (size_t) (k * k));
    c->bp_T[g] = T;
    c->bp_st[g] = 1;
}

/* one element of fused group z into its staging rows, for the passes `zw`:
   its inputs gathered into X, the temperature into its parameter row (as
   the batches' driver, pass.c, writes it), its kernel -- a function of
   those alone, writing its own rows (any thread may make it) -- or, the
   bypass armed, its reference's linear outputs where it is bypassed */
static void fused_element(const hdl_core_t *c, long z, long zw, long e, const double *x,
                          double T, double *X)
{
    const int64_t *zt = c->ztab + ZT_WIDTH * z;
    long k = zt[ZT_K], ti = zt[ZT_TI], j;
    const int64_t *NM = c->NMall + zt[ZT_NM];
    double **PR = c->PRall + zt[ZT_PR], *st = c->zst;
    double *G = st + zt[ZT_G_AT] + e * zt[ZT_G_LEN], *C = st + zt[ZT_C_AT] + e * zt[ZT_C_LEN],
           *I = st + zt[ZT_I_AT] + e * zt[ZT_I_LEN], *Q = st + zt[ZT_Q_AT] + e * zt[ZT_Q_LEN];
    const int bp = c->bp_at && c->bp_at[z] >= 0;
    for (j = 0; j < k; j++) X[j] = x[NM[e * k + j]];
    if (ti >= 0) PR[e][ti] = T;
    if (bp && bypassed(c, z, zw, e, X, T, G, C, I, Q)) return;
    ((fused_fn_t) c->z_fn[z])(X, PR[e], zw, G, C, I, Q);
    if (bp) bypass_keep(c, z, zw, e, X, T, G, C, I, Q);
}

/* the passes this call makes that group z covers (q always); 0 where its
   fused kernel does not serve or the call makes none of them */
static long group_want(const hdl_core_t *c, long z, long want)
{
    if (!c->z_fn[z]) return 0;
    return ((want & PCX_WANT_ALL) | PCX_PASS_Q) & c->ztab[ZT_WIDTH * z + ZT_PASSES];
}

/* THE THREADS: a call's fused-group elements on `nthreads` threads (the
   pool, pool.c's `pcx_pool`, through `pool_fn`) where they reach POOL_MIN.
   Each element is `fused_element` on the same inputs whatever the thread,
   into its own rows; the bins are summed after by the caller, in their
   order: every byte as one thread makes it, the flags the threads raise
   raised in the caller's (pool.c). */
/* (POOL_MIN measured on the gold decks, four threads against one: ring's
   34 elements a call 1.65x, nand's 25 1.31x, gm3's 30 1.14x; at 8, the
   decks of 11-14 elements 1.00-1.15x -- below 16 no thread is started) */
enum { POOL_MIN = 16 };
_Static_assert(sizeof(((core_pool_job_t *) 0)->zl) == CORE_POOL_ZMAX * sizeof(long),
               "the pool job's rows are CORE_POOL_ZMAX wide");

/* the pool job's elements [lo, hi) (pool_range_t): each its group's kernel
   (a chunk's elements come in rising order: the group cursor only moves on) */
static void fused_range(const void *jv, long lo, long hi)
{
    const core_pool_job_t *j = (const core_pool_job_t *) jv;
    double X[CORE_MAX_INPUTS];
    long r = 0, i;
    for (i = lo; i < hi; i++) {
        while (i >= j->off[r + 1]) r++;
        fused_element(j->c, j->zl[r], j->zw[r], i - j->off[r], j->x, j->T, X);
    }
}

/* the fused groups on the pool: 1 where it made them, 0 where the caller
   makes them alone (too few elements, too many groups, no pool, the pool
   another caller's or not running) */
static int pool_groups(const hdl_core_t *c, const double *x, double T, long want)
{
    core_pool_job_t j;
    long z, zw, total = 0;
    if (!c->pool_fn || c->nz > CORE_POOL_ZMAX) return 0;
    for (z = 0; z < c->nz; z++)
        if (group_want(c, z, want)) total += c->ztab[ZT_WIDTH * z + ZT_NE];
    if (total < POOL_MIN) return 0;
    j.c = c;
    j.x = x;
    j.T = T;
    for (z = 0, j.nr = 0, total = 0; z < c->nz; z++) {
        if (!(zw = group_want(c, z, want))) continue;
        j.zl[j.nr] = z;
        j.zw[j.nr] = zw;
        j.off[j.nr++] = total;
        total += c->ztab[ZT_WIDTH * z + ZT_NE];
    }
    j.off[j.nr] = j.total = total;
    return (int) ((pool_fn_t) c->pool_fn)((void *) fused_range, &j, total, c->nthreads);
}

/* the fused groups this call wants into their staging (`zst`): each
   group's kernel once an element (`fused_element`), for every pass it
   covers that the call makes (q always) -- on the pool where it serves */
static void fused_groups(const hdl_core_t *c, const double *x, double T, long want, double *X)
{
    long z, e, zw;
    if (c->nthreads > 1 && pool_groups(c, x, T, want)) return;
    for (z = 0; z < c->nz; z++) {
        if (!(zw = group_want(c, z, want))) continue;
        for (e = 0; e < c->ztab[ZT_WIDTH * z + ZT_NE]; e++) fused_element(c, z, zw, e, x, T, X);
    }
}

/* batch b of pass m where it makes its outputs itself -- outside a group,
   or its group's kernel not serving the call (`fused_groups` made the rest):
   its class's kernel per element for pass m alone (its inputs gathered, the
   temperature into its parameter row), the outputs into the element's rows
   of vals (`orowall`), where the pass's slots read them */
static void batch_into(const hdl_core_t *c, long b, long m, const double *x, double T,
                       double *X)
{
    long e, j;
    long ne = c->b_ne[b], k = c->b_k[b], ti = c->b_ti[b], fz = c->b_fz[b];
    fused_fn_t f = (fused_fn_t) c->b_fn[b];
    const int64_t *NM = c->NMall + c->b_nmoff[b], *orow = c->orowall + c->b_ooff[b];
    double **PR = c->PRall + c->b_proff[b], *o;
    if (fz >= 0 && c->z_fn[fz]) return;
    for (e = 0; e < ne; e++) {
        for (j = 0; j < k; j++) X[j] = x[NM[e * k + j]];
        if (ti >= 0) PR[e][ti] = T;
        o = c->vals + orow[e];
        f(X, PR[e], 1L << m, o, o, o, o);
    }
}

/* THE SMALL PRODUCTS: a k x k row-major product, k 2 or 3, as OpenBLAS's
   dgemv makes it (the row's middle term, the first fused onto it, then the
   third; added into the zeroed y) -- taken only where `small_gemv` says this
   process's dgemv was checked to make exactly that (`_tran_core`); the
   multiplication alone is never contracted (-ffp-contract=off) and `0.0 +`
   keeps a -0.0's sign as the zeroed y's addition does */
static void small_gemv(const double *S, const double *x, long k, double *y)
{
    long r;
    for (r = 0; r < k; r++) {
        const double *a = S + r * k;
        double t = a[1] * x[1];
        t = fma(a[0], x[0], t);
        if (k == 3) t = fma(a[2], x[2], t);
        y[r] = 0.0 + t;
    }
}

/* THE COMPACT GROUPS (core.h): a compact group's E products -- each stamp
   {g, -g, -g, g} from its index, `small_gemv`'s operations on them (-g
   exact): the bytes of its stamps' doubles */
static void compact_products(const uint16_t *gi, const double *gtab, const int32_t *I,
                             const double *x, double *Y, long E)
{
    long e;
    for (e = 0; e < E; e++) {
        const double g = gtab[gi[e]], ng = -g;
        const double x0 = x[I[2 * e]], x1 = x[I[2 * e + 1]];
        double t = ng * x1;
        t = fma(g, x0, t);
        Y[2 * e] = 0.0 + t;
        t = g * x1;
        t = fma(ng, x0, t);
        Y[2 * e + 1] = 0.0 + t;
    }
}

/* THE VECTOR PASSES ON THE POOL: a compact group's products, the companion
   with the residual, and the matrix entries, each in blocks on the pool's
   threads from CORE_VEC_MIN items (core.h's `core_vec_job_t`) -- each item
   by the serial loop's own expression into its own outputs, no item
   reading another's, so every byte is the one thread's, and the flags the
   threads raise are raised in the caller's (pool.c).  Below the minimum, or
   where the pool does not serve, the serial loops in pcx_core alone */

/* the companion's `iq` on the unknowns [j0, j1) by the formula, then F
   there where the call makes it -- pcx_core's serial loops' expressions */
static void vec_companion(const core_vec_job_t *v, long j0, long j1)
{
    const double *q = v->q, *q1 = v->q1;
    double *iq = v->iq;
    long j;
    if (v->formula == PCX_FORMULA_GEAR2) {
        for (j = j0; j < j1; j++) iq[j] = (v->a0 * q[j] + v->a1 * q1[j]) + v->a2 * v->q2[j];
    } else if (v->formula == PCX_FORMULA_EULER) {
        for (j = j0; j < j1; j++) iq[j] = (q[j] - q1[j]) / v->h;
    } else if (v->formula == PCX_FORMULA_TRAPEZOIDAL) {
        for (j = j0; j < j1; j++) iq[j] = (2.0 * (q[j] - q1[j])) / v->h - v->iq1[j];
    } else {
        for (j = j0; j < j1; j++) iq[j] = (q[j] - q1[j]) / v->th - v->w * v->iq1[j];
    }
    if (v->want & PCX_PASS_I)
        for (j = j0; j < j1; j++) v->F[j] = (v->c->bini[j] + iq[j]) + v->u[j];
}

/* the matrix entries [k0, k1) -- the packed sets' or all n x n, where an
   entry's index is its place (EACH_ENTRY's `s`, PACKED_J's `pk`): the
   companion's entry by the formula, then packed `J[s] = bG[s] + geq`
   (PACKED_J), else `Geq[s] = geq` and, where the call makes G, `J[s] =
   bG[s] + Geq[s]` */
static void vec_entries(const core_vec_job_t *v, long k0, long k1)
{
    long s;
    for (s = k0; s < k1; s++) {
        const double cs = v->Cs[s];
        double g;
        if (v->formula == PCX_FORMULA_GEAR2) g = v->a0 * cs;
        else if (v->formula == PCX_FORMULA_EULER) g = cs / v->h;
        else if (v->formula == PCX_FORMULA_TRAPEZOIDAL) g = (2.0 * cs) / v->h;
        else g = cs / v->th;
        if (v->packed) {
            v->J[s] = v->bG[s] + g;
        } else {
            v->Geq[s] = g;
            if (v->want & PCX_PASS_G) v->J[s] = v->bG[s] + v->Geq[s];
        }
    }
}

/* the job's blocks [lo, hi) (a pool_range_t) */
static void vec_range(const void *jv, long lo, long hi)
{
    const core_vec_job_t *v = (const core_vec_job_t *) jv;
    long b;
    for (b = lo; b < hi; b++) {
        long i0 = b * v->blk, i1 = i0 + v->blk < v->len ? i0 + v->blk : v->len;
        if (v->op == CORE_VEC_PRODUCTS)
            compact_products(v->gi + i0, v->gtab, v->I + 2 * i0, v->x, v->Y + 2 * i0, i1 - i0);
        else if (v->op == CORE_VEC_COMPANION)
            vec_companion(v, i0, i1);
        else
            vec_entries(v, i0, i1);
    }
}

/* pass `op` of `len` items on the pool: 1 where it made it, 0 where the
   caller makes it alone (below the minimum, one thread, no pool, the pool
   another caller's) */
static int vec_pool(const hdl_core_t *c, core_vec_job_t *v, long op, long len)
{
    long blk;
    if (len < CORE_VEC_MIN || c->nthreads < 2 || !c->pool_fn) return 0;
    blk = (len + CORE_VEC_BLOCKS - 1) / CORE_VEC_BLOCKS;
    if (blk < CORE_VEC_BLOCK) blk = CORE_VEC_BLOCK;
    v->c = c;
    v->op = op;
    v->len = len;
    v->blk = blk;
    if (!((pool_fn_t) c->pool_fn)((void *) vec_range, v, (len + blk - 1) / blk, c->nthreads))
        return 0;
    if (c->vec_n) c->vec_n[op]++;
    return 1;
}

/* pcx_core's companion with F and its entries on the pool where they serve
   (`vec_pool`), the job filled from the call: bit 1 where the companion
   was made, bit 2 the entries -- the entries in the packed sets or over
   all n x n (the pattern's in an n x n buffer reach the minimum only at
   several GB: the serial loop's).  Theta's two scalars only for theta:
   another formula's theta may be 0, whose division the serial code never
   makes */
static int vec_passes(const hdl_core_t *c, core_vec_job_t *v, long formula, long want, int sets,
                      int patt, int packed, const double *a, double theta, const double *const *in,
                      double *const *out)
{
    int made;
    v->formula = formula;
    v->want = want;
    v->packed = packed;
    v->a0 = a[0], v->a1 = a[1], v->a2 = a[2], v->h = a[3];
    v->th = v->w = 0.0;
    if (formula == PCX_FORMULA_THETA) v->th = theta * a[3], v->w = (1.0 - theta) / theta;
    v->q = in[0], v->q1 = in[1], v->q2 = in[2], v->iq1 = in[3], v->u = in[4];
    v->Cs = in[5], v->bG = in[6];
    v->iq = out[0], v->F = out[1], v->Geq = out[2], v->J = out[3];
    made = vec_pool(c, v, CORE_VEC_COMPANION, c->n);
    if ((sets || !patt) && (!packed || (want & PCX_PASS_G))
        && vec_pool(c, v, CORE_VEC_ENTRIES, sets ? c->npat : c->n * c->n))
        made |= 2;
    return made;
}

/* pass m's constant groups: each element's product into the group's
   products in vals (`g_yoff`), where the slots they fill read them -- a
   compact group's by its indices (`compact_products`) */
static void groups_into(const hdl_core_t *c, long m, const double *x, double *xg)
{
    dgemv64_t gemv = (dgemv64_t) c->dgemv;
    long g, e, j;
    for (g = 0; g < c->ng; g++) {
        /* a constant group: `np.dot(S, x[I])` per element through
           numpy's own dgemv, the routine np.dot calls (the plan's
           batched np.matmul is taken only where `_matmul_ok` found it
           equal to that; else the core is Unservable) -- or its
           operation order where checked (`small_gemv`) */
        if (c->g_pass[g] != m) continue;
        long E = c->g_E[g], k = c->g_k[g];
        const double *S = c->Sall + c->g_soff[g];
        const int32_t *I = c->Iall + c->g_ioff[g];
        double *Y = c->vals + c->g_yoff[g];
        if (c->g_cmp[g] >= 0) {
            core_vec_job_t v;
            v.gi = c->Gidx + c->g_cmp[g];
            v.gtab = c->Gtab + c->g_tab[g];
            v.I = I;
            v.x = x;
            v.Y = Y;
            if (!vec_pool(c, &v, CORE_VEC_PRODUCTS, E)) compact_products(v.gi, v.gtab, I, x, Y, E);
            continue;
        }
        for (e = 0; e < E; e++) {
            for (j = 0; j < k; j++) xg[j] = x[I[e * k + j]];
            if ((k == 2 || k == 3) && (c->small_gemv & (1L << k)))
                small_gemv(S + e * k * k, xg, k, Y + e * k);
            else
                gemv(PCX_CBLAS_ROW_MAJOR, PCX_CBLAS_NO_TRANS, k, k, 1.0, S + e * k * k, k, xg, 1, 0.0,
                     Y + e * k, 1);
        }
    }
}

/* a run of `nb` bins of `cnt` sources each (core.h's THE PULL): each bin
   from +0.0, its sources' values added in order, one store.  The counts up
   to four written out, a longer one a loop of `cnt` turns -- the same for
   every bin of the run: no branch that a bin's count decides (a loop
   whose length changed bin by bin mispredicted its exit at most bins, and
   left the predictor that much worse for the code after it) */
static void pull_run(const double *V, const int32_t *ix, const int64_t *wb, double *bin, long cnt,
                     long nb)
{
    long q, k;
    switch (cnt) {
    case 0:
        for (q = 0; q < nb; q++) bin[wb[q]] = 0.0;
        break;
    case 1:
        for (q = 0; q < nb; q++) bin[wb[q]] = 0.0 + V[ix[q]];
        break;
    case 2:
        for (q = 0; q < nb; q++, ix += 2) bin[wb[q]] = (0.0 + V[ix[0]]) + V[ix[1]];
        break;
    case 3:
        for (q = 0; q < nb; q++, ix += 3)
            bin[wb[q]] = ((0.0 + V[ix[0]]) + V[ix[1]]) + V[ix[2]];
        break;
    case 4:
        for (q = 0; q < nb; q++, ix += 4)
            bin[wb[q]] = (((0.0 + V[ix[0]]) + V[ix[1]]) + V[ix[2]]) + V[ix[3]];
        break;
    default:
        for (q = 0; q < nb; q++, ix += cnt) {
            double t = 0.0;
            for (k = 0; k < cnt; k++) t += V[ix[k]];
            bin[wb[q]] = t;
        }
    }
}

/* THE PULL ON THE POOL: each written bin is one store of its own sum, its
   sources' values in their order whatever the thread -- so the pass's bins,
   in blocks of PULL_BLOCK, split across the pool's threads are every byte
   the one thread makes (the flags the threads raise raised in the caller's,
   pool.c).  From PULL_POOL_MIN bins a pass, its runs (CORE_PULL_RMAX at most)
   mapped once a call; else, or where the pool does not serve, one thread */
enum { PULL_BLOCK = 256, PULL_POOL_MIN = 4096 };

/* the bins [lo, hi) of the pass, run by run */
static void pull_bins(const core_pull_job_t *j, long lo, long hi)
{
    long r = 0;
    while (lo >= j->boff[r + 1]) r++;
    while (lo < hi) {
        long cnt = j->run[2 * r], end = hi < j->boff[r + 1] ? hi : j->boff[r + 1];
        pull_run(j->V, j->ix + j->xoff[r] + (lo - j->boff[r]) * cnt, j->wb + lo, j->bin, cnt,
                 end - lo);
        lo = end;
        r++;
    }
}

/* the pool job's blocks [lo, hi) (pool_range_t) */
static void pull_range(const void *jv, long lo, long hi)
{
    const core_pull_job_t *j = (const core_pull_job_t *) jv;
    long b1 = hi * PULL_BLOCK;
    pull_bins(j, lo * PULL_BLOCK, b1 < j->total ? b1 : j->total);
}

/* the pass's pull on the pool: 1 where it made it, 0 where the caller makes
   it alone (too few bins, too many runs, no pool, the pool not serving) */
static int pull_pool(const hdl_core_t *c, const int64_t *run, const int32_t *ix,
                     const int64_t *wb, double *bin, long nr)
{
    core_pull_job_t j;
    long r;
    if (c->nthreads < 2 || !c->pool_fn || nr > CORE_PULL_RMAX) return 0;
    j.boff[0] = j.xoff[0] = 0;
    for (r = 0; r < nr; r++) {
        j.boff[r + 1] = j.boff[r] + run[2 * r + 1];
        j.xoff[r + 1] = j.xoff[r] + run[2 * r] * run[2 * r + 1];
    }
    j.total = j.boff[nr];
    if (j.total < PULL_POOL_MIN) return 0;
    j.V = c->vals;
    j.bin = bin;
    j.run = run;
    j.ix = ix;
    j.wb = wb;
    j.nr = nr;
    return (int) ((pool_fn_t) c->pool_fn)((void *) pull_range, &j,
                                          (j.total + PULL_BLOCK - 1) / PULL_BLOCK, c->nthreads);
}

/* pass m (0 G, 1 C, 2 i, 3 q) into its bins `bin`: the values its slots
   read made -- the batches that make their own (`batch_into`), the constant
   groups (`groups_into`); the templates are set once, the groups' staging by
   `fused_groups` -- then THE PULL, run by run (`pull_run`): each written bin
   from +0.0, its slots' values added in slot order, one store --
   `np.bincount(flat, weights=slots, minlength=nbins)`'s sums in its order:
   a bin started at its first value would keep a lone -0.0 (bincount's is
   +0.0), and another order rounds differently.  A matrix pass whose
   caller's buffer is not zero off the pattern (`patt` clear where there is
   one) has every entry zeroed first */
static void one_pass(const hdl_core_t *c, long m, const double *x, double T, double *bin,
                     int patt, int sets, double *X, double *xg)
{
    const int64_t *run = c->runall + 2 * c->pr_off[m];
    const int64_t *wb = (sets && m < 2 ? c->wpall : c->wball) + c->pl_off[m];
    const int32_t *ix = c->ixall + c->px_off[m];
    long n = c->n, b, r, nr = c->pr_off[m + 1] - c->pr_off[m];
    for (b = 0; b < c->nb; b++)
        if (c->b_pass[b] == m) batch_into(c, b, m, x, T, X);
    groups_into(c, m, x, xg);
    if (m < 2 && c->npat && !patt) memset(bin, 0, (size_t) (n * n) * sizeof(double));
    if (pull_pool(c, run, ix, wb, bin, nr)) return;
    for (r = 0; r < nr; r++) {
        long cnt = run[2 * r], nb = run[2 * r + 1];
        pull_run(c->vals, ix, wb, bin, cnt, nb);
        ix += cnt * nb;
        wb += nb;
    }
}

/* the entry (contract: core.h) */
long pcx_core(const hdl_core_t *c, const double *x, double T, long want, long formula,
            double a0, double a1, double a2, double h, double theta,
            const double *q1, const double *q2, const double *iq1, const double *u,
            const double *Cin, double *C, double *q, double *iq, double *Geq,
            double *F, double *J)
{
    /* sizes `_Core.__init__` holds every element to (it refuses, as
       Unservable, core.h's `core_cap`): an element's inputs, a group's
       x[I] */
    double X[CORE_MAX_INPUTS], xg[CORE_MAX_INPUTS];
    /* each pass's bins: G's and i's the core's own, C's and q's the
       caller's */
    /* the matrices packed (THE PACKED SETS): only with the pattern */
    const int sets = (want & PCX_WANT_PATTERN) && c->npat && (want & PCX_WANT_SETS);
    /* G's bins: the packed ones with the sets, binG untouched */
    double *bG = sets ? c->binGp : c->binG;
    double *bins[4] = {bG, C, c->bini, q};
    /* each pass's want bit; q's 0: always made */
    const long bits[4] = {PCX_PASS_G, PCX_PASS_C, PCX_PASS_I, 0};
    /* (`s`: an entry of a matrix -- an index) */
    long n = c->n, m, j, s, pk;
    /* the matrices' entries this call writes: the pattern's where the caller
       asks (its matrices zero off the pattern, which no stamp reaches), or
       every one */
    const int patt = (want & PCX_WANT_PATTERN) && c->npat;
    /* J packed on the pattern, no Geq (PCX_WANT_PACKED): only with it */
    const int packed = patt && (want & PCX_WANT_PACKED);
    const double *Cs;
    core_vec_job_t v;              /* the vector passes' job */
    int made;                      /* which of them the pool made */
    fused_groups(c, x, T, want, X);
    for (m = 0; m < 4; m++)
        if (!bits[m] || (want & bits[m])) one_pass(c, m, x, T, bins[m], patt, sets, X, xg);
    /* formula 4: the passes alone (`passes`: G in binG, i in bini, C and q
       in the caller's buffers) -- no companion, no residual, no Jacobian */
    if (formula == PCX_FORMULA_PASSES) return 0;
    /* the companion's C: the one just made, else the caller's held one
       (`_C_lookup`'s hit, the chord's held C, `residual_only`'s `_Cmat`) */
    Cs = (want & PCX_PASS_C) ? C : Cin;
    /* THE VECTOR PASSES ON THE POOL (above): what they made, the serial
       loops below the rest */
    {
        const double ac[4] = {a0, a1, a2, h};
        const double *const in[7] = {q, q1, q2, iq1, u, Cs, bG};
        double *const out[4] = {iq, F, Geq, J};
        made = vec_passes(c, &v, formula, want, sets, patt, packed, ac, theta, in, out);
    }
    /* the companions as `_lte_kernels` writes them, in Python's
       left-to-right order: the parentheses below are the ones Python's
       evaluation puts there, and another grouping rounds differently */
    if (formula == PCX_FORMULA_GEAR2) {
        /* `a0 * q + a1 * q1 + a2 * q2`, `a0 * C` */
        if (!(made & 1)) for (j = 0; j < n; j++) iq[j] = (a0 * q[j] + a1 * q1[j]) + a2 * q2[j];
        if (!(made & 2) && !packed) EACH_ENTRY(Geq[s] = a0 * Cs[s]);
        else if (!(made & 2) && (want & PCX_PASS_G)) PACKED_J(a0 * Cs[s]);
    } else if (formula == PCX_FORMULA_EULER) {
        /* `(q - q1) / h`, `C / h` */
        if (!(made & 1)) for (j = 0; j < n; j++) iq[j] = (q[j] - q1[j]) / h;
        if (!(made & 2) && !packed) EACH_ENTRY(Geq[s] = Cs[s] / h);
        else if (!(made & 2) && (want & PCX_PASS_G)) PACKED_J(Cs[s] / h);
    } else if (formula == PCX_FORMULA_TRAPEZOIDAL) {
        /* `2.0 * (q - q1) / h - iq1`, `2.0 * C / h` */
        if (!(made & 1)) for (j = 0; j < n; j++) iq[j] = (2.0 * (q[j] - q1[j])) / h - iq1[j];
        if (!(made & 2) && !packed) EACH_ENTRY(Geq[s] = (2.0 * Cs[s]) / h);
        else if (!(made & 2) && (want & PCX_PASS_G)) PACKED_J((2.0 * Cs[s]) / h);
    } else {  /* PCX_FORMULA_THETA */
        /* `th = theta * h`, `(q - q1) / th - ((1.0 - theta) / theta) * iq1`,
           `C / th`: the two scalars once, as Python computes them before
           the array operations */
        double th = theta * h, w = (1.0 - theta) / theta;
        if (!(made & 1)) for (j = 0; j < n; j++) iq[j] = (q[j] - q1[j]) / th - w * iq1[j];
        if (!(made & 2) && !packed) EACH_ENTRY(Geq[s] = Cs[s] / th);
        else if (!(made & 2) && (want & PCX_PASS_G)) PACKED_J(Cs[s] / th);
    }
    /* `f = (i + iq) + u`, `J = G + Geq` (packed: made above) */
    if ((want & PCX_PASS_I) && !(made & 1)) for (j = 0; j < n; j++) F[j] = (c->bini[j] + iq[j]) + u[j];
    if ((want & PCX_PASS_G) && !packed && !(made & 2)) EACH_ENTRY(J[s] = bG[s] + Geq[s]);
    return 0;
}
