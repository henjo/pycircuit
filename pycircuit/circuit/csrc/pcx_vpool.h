/* pcx_vpool.h -- THE VECTOR PASSES ON THE POOL, shared: a copy of n doubles
 * and a finiteness scan of n doubles in blocks across a pool's threads
 * (pool.c's `pcx_pool`, a pool_fn_t) from PCX_VPOOL_MIN entries -- each
 * block a memcpy of its own entries or a scan of them, so every byte is
 * the one thread's and a scan's verdict the AND of its blocks'; below the
 * minimum, with fewer than two threads, no pool or the pool busy, one
 * block on the caller.  A unit includes it after pcx_abi.h and <string.h>
 * and <math.h> (expanded in place by `_cbuild.csrc`, so a unit's pinned
 * pair sees it); its struct holds `pool_fn`, `nthreads` and a `pooled`
 * count the calls take. */

enum pcx_vpool { PCX_VPOOL_MIN = 65536, PCX_VPOOL_BLOCK = 8192, PCX_VPOOL_BLOCKS = 1024 };
enum pcx_vpool_op { PCX_VPOOL_COPY = 0, PCX_VPOOL_FINITE = 1 };
typedef struct {
    long op;                                /* the pass, enum pcx_vpool_op */
    long len, blk;                          /* the entries, a block's */
    double *dst;                            /* COPY: the destination */
    const double *src;                      /* the source (FINITE: the vector scanned) */
    unsigned char bok[PCX_VPOOL_BLOCKS];    /* FINITE: each block's verdict */
} pcx_vpool_t;

/* the job's blocks [lo, hi) (a pool_range_t) */
static inline void pcx_vpool_range(const void *jv, long lo, long hi)
{
    pcx_vpool_t *v = (pcx_vpool_t *) jv;
    long b, i;
    for (b = lo; b < hi; b++) {
        long i0 = b * v->blk, i1 = i0 + v->blk < v->len ? i0 + v->blk : v->len;
        if (v->op == PCX_VPOOL_COPY) {
            memcpy(v->dst + i0, v->src + i0, (size_t) (i1 - i0) * sizeof(double));
            continue;
        }
        v->bok[b] = 1;
        for (i = i0; i < i1; i++)
            if (!isfinite(v->src[i])) {
                v->bok[b] = 0;
                break;
            }
    }
}

/* a pass of `n` entries in blocks: its block size into `*blk` and the
   blocks' count -- one block (of all n) below the minimum, with fewer than
   two threads or no pool */
static inline long pcx_vpool_blocks(const void *pool_fn, long nthreads, long n, long *blk)
{
    long b = n;
    if (n >= PCX_VPOOL_MIN && nthreads >= 2 && pool_fn) {
        b = (n + PCX_VPOOL_BLOCKS - 1) / PCX_VPOOL_BLOCKS;
        if (b < PCX_VPOOL_BLOCK) b = PCX_VPOOL_BLOCK;
    }
    *blk = b > 0 ? b : 1;
    return n > 0 ? (n + *blk - 1) / *blk : 0;
}

/* a job's `nb` blocks (its `range`, a pool_range_t, over block indices) on
   the pool -- `*pooled` counted -- or, one block or the pool not serving,
   in order on the caller */
static inline void pcx_vpool_go(void *pool_fn, long nthreads, long *pooled, void *range, void *job,
                                long nb)
{
    if (nb > 1 && ((pool_fn_t) pool_fn)(range, job, nb, nthreads))
        ++*pooled;
    else
        ((pool_range_t) range)(job, 0, nb);
}

/* pass `op` over `n` entries on the pool or the caller: 1 where every
   block's scan holds (a copy: 1); `*pooled` counts the calls the pool made */
static inline int pcx_vpool_run(void *pool_fn, long nthreads, long *pooled, long op, double *dst,
                                const double *src, long n)
{
    pcx_vpool_t v;
    long nb, k;
    v.op = op, v.len = n, v.dst = dst, v.src = src;
    nb = pcx_vpool_blocks(pool_fn, nthreads, n, &v.blk);
    pcx_vpool_go(pool_fn, nthreads, pooled, (void *) pcx_vpool_range, &v, nb);
    if (op == PCX_VPOOL_COPY) return 1;
    for (k = 0; k < nb; k++) if (!v.bok[k]) return 0;
    return 1;
}
