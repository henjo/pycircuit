/* radau_tc.h -- the transformed Radau stage solve's state and entry: the interface `_tran_radau_tc` loads
 * radau_tc.c through.  cffi lays the struct out from this text and
 * radau_tc.c includes it, so the compiler checks the entry against it.
 *
 * One struct per transient, core, size and reference row: `_tran_radau_tc._Ctx`
 * makes it and its buffers (kept on the transient as `_radau_tc`), `solve` fills
 * the per-call fields, writes the factorisations' state back and reads the
 * outputs.  Sizes: n the full unknowns, m = n - 1 the reduced ones (row
 * `iref` dropped).  Arrays are C order (row-major) unless said otherwise;
 * a complex array is (re, im) pairs of doubles. */
typedef struct {
    /* wiring, set once by `_Ctx.__init__`: the evaluate core's struct
       (`core.cs`) and its entry (core.c's `pcx_core`, a core_fn_t, called with
       formula 4: the passes alone) */
    const void *core;
    void *core_fn;
    /* per call (`solve`): the temperature the core and the walk evaluate
       at (`core.probe`) */
    double T;
    /* wiring, set once: the core's own i bin (formula 4 leaves i there,
       n); max(n*n, 1) zeros for the core's arguments a call neither reads
       nor writes; `bits`, the iterations' want bits (`_tran_core._PASS_BITS`
       'q' | 'i': i -- q is always made) */
    const double *bini;
    double *dummy;
    long bits;
    /* wiring: the limiter walk (walk.c's `pcx_walk`, a walk_fn_t, and its
       tables; `wn` its elements), set by `_tran_newton_c._walk_ready` where
       the circuit limits; walk_fn NULL and wn 0 where it does not */
    void *walk_fn; void **wF; double **wPR; const int64_t *wTI, *wNM, *wOFF, *wK; long wn;
    void *wctx;           /* the walk's context (walk.h's walk_ctx_t), or NULL */
    /* wiring: numpy's own OpenBLAS `dgesv` and `dgetrs` (64-bit integers:
       dgesv64_t, dgetrs64_t), set once (`linearsolver._numpy_lapack`); the
       complex KLU's `klu_z_refactor` and `klu_z_solve` (klu_refactor_t,
       klu_solve_t), set when the solver's library or handles change */
    void *dgesv; void *dgetrs; void *klu_refactor; void *klu_solve;
    /* the complex factor's `ComplexKLUSolver` handles (`_symbolic`,
       `_numeric`, its `_common`), set when they change (`rec.klu_kk`).
       (newton.h and lte.h name their KLU bindings klu_sym, kAp, ...) */
    void *Symbolic; void *Numeric; void *Common;
    /* the step's record (`_FrozenTransform.prep`): the complex factor in
       CSC, Ap (m + 1) and Ai (nnz) set when those arrays change, Ax (nnz
       complex) every call -- what KLU refactors and the residual check
       multiplies */
    int *Ap; int *Ai; double *Ax;
    /* n, iref (0 <= iref < n, n >= 2) set once by `_Ctx.__init__`; maxiter
       per call; fused set once: numpy's complex product's form (`cmul_mode`:
       1 fused, 0 two products and a sum) */
    long n, iref, maxiter, fused;
    /* per call: the step; the convergence test's tolerances
       (`_stages_converged`); rtol, the residual check's tolerance
       (`ComplexKLUSolver.REFACTOR_RESIDUAL_TOL`) */
    double h, reltol, abstol, rtol;
    /* per call: 1 where the record's product is SciPy's `csc_matvec` and
       `product_exact` found this process's to make the check's own -- a
       zero vector, column by column, two products and their difference or
       sum, each rounded -- bit for bit: the band is then its `abs` term
       alone and `sum_j |A_kj| |x_j|` is not made; 0, the whole band */
    long exact;
    /* the tableau's A, A[3 i + j] = A_ij, set when its bytes change */
    double A[9];
    /* `_FrozenTransform.p`: P's entries P00 P01 P02 P10 P11 P12, complex,
       set when the step's tuple changes */
    double p[12];
    /* `_FrozenTransform.v`, per stage i: V[i,0].real, then V[i,1]'s re and
       im, set with p */
    double v[9];
    /* per-call inputs, the glue's buffers (`_Ctx.buf`) filled by `solve`:
       qn (n) the charge at x_n; u (3 x n) the sources at the three stage
       times; seed (3 x n) the stages the loop starts from */
    const double *qn, *u, *seed;
    /* the real factor's kept LU (`linearsolver.NumpyLU`): lu_a (m x m,
       column-major) and lu_ipiv (m) by their addresses (`lu.addr`), set when
       they change.  lu_info, in and out each call: -1 no factors yet (lu_a
       holds the factor; the first solve's dgesv factors it in place), 0
       factors kept (dgetrs); after a dgesv, its info -- `solve` writes it
       back to `NumpyLU._info`, on a bail too */
    double *lu_a; int64_t *lu_ipiv; int64_t lu_info;
    /* klu_fresh, in: 1 where the numeric already holds this record's
       refactor (`ComplexKLUSolver._fresh is prep`), so none is made; set 1
       by the refactor and by a zero pivot's fresh factor, 0 by a failed
       residual's (THE COMPLEX FACTOR'S FRESH FACTORS, below); out as the
       outcome leaves it.  refactored, out: the refactors made, failed ones
       too -- a bail the numeric found's own alone (`z_ref0`) -- `solve` adds
       them to `refactors` */
    long klu_fresh, refactored;
    /* THE REAL FACTOR ON KLU (`rk_on` 1): where `_radau_frozen` keeps no
       dense LU -- the analysis solver an AutoSolver whose choice is the
       circuit's `StructuralKLU` -- each real solve is that solver's `solve`
       (pcx_kluseq.h's `pcx_klu_kept`): `rk.kAx` the real factor's values in
       its pattern's order (taken once a call: the factor is frozen), a
       refactor of the numeric it holds (none where `rk_held`: `solve_kept`),
       a fresh factor on a zero pivot,
       klu_solve, and after a refactor the residual's verdict -- the sparse
       sum with its rounding bound where it decides, else the CSC kernel's
       test -- with a fresh factor where it fails.  `rk.klu_num` its numeric at entry; on return
       `rk.klu_out` as `pcx_klu_finish` leaves it -- a bail the entry's (any
       other freed: the Python loop makes the sequence again from it), else
       the sequence's -- and the counts this call's.  `rk_y` (m) and `rk_t`
       (2 m) its work.  `rk_on` 0: the kept LU above.  `rk_hold` 1 (the C
       stepping loop's): the numeric and the counts the caller's -- a call
       neither starts them nor finishes them, the caller's attempt does */
    long rk_on, rk_hold;
    /* (the residual's verdicts its bound left to the CSC kernel's test,
       pcx_kluseq.h's `dense`: the caller's to read and reset) */
    long rk_dense;
    /* `_FrozenTransform.kept` (CALL/OUT): the numeric holds the refactor of
       `rk.kAx` a real solve of the step made -- each real solve then
       `solve_kept` (`pcx_klu_kept`), and leaves it as that leaves it */
    long rk_held;
    /* CTX: the pool (pool.c's `pcx_pool`, `_tran_core.pool_address`) and its
       threads (`_tran_core.THREADS`): the step's first iteration's real solve
       and complex refactor side by side (radau_tc.c's `tf_pair`) where it
       runs and more than one thread is asked for; NULL or 1, one after the
       other */
    void *pool_fn;
    long nthreads;
    /* OUT: the first iterations the pool made side by side, over the
       struct's life (what the tests read) */
    long paired;
    pcx_klu_t rk;
    double *rk_y, *rk_t;
    /* work and outputs (`_Ctx.buf`): Y (3 x n) the stages -- the seed
       copied in, the converged stages out; Yp (3 x n) the stages before the
       update; q, iv, K, F (3 x n) the stages' q and i, -(i + u), the full
       residual; R (3 m) the reduced residual; b0 (m) the real right-hand
       side; x0 (m) rhs0's imaginary part (made, then dropped), then the real
       solve w0; r1 (m complex) the complex right-hand side; x1 (m complex)
       its solve w1; y1 (m complex) A w1 and ab (m) sum_j |A_kj| |w1_j|, the
       residual check's; dY (3 m) the update; stp (n) one stage's limited
       step; tolv (2) reltol * ynorm, then plus abstol (stored: see
       radau_tc.c) */
    double *Y, *Yp, *q, *iv, *K, *F, *R, *b0, *x0, *r1, *x1, *y1, *ab, *dY, *stp, *tolv;
    /* outputs, set by pcx_radau_tc on every call: iters (the iterations
       completed), status (a radau_tc_status, also pcx_radau_tc's result) */
    long iters, status;
    /* the step's end passes (`_stage_end_passes`'s calls, made after
       convergence).  binG, wiring set once: the core's own G bin.  end_bits,
       per call: the last stage's want bits (7: G, C, i; 0: none made);
       end_cg, per call: 3 (C, G) at the first two stages where the shooting
       reads them, else 0 -- each with PCX_WANT_PATTERN where the core has a
       pattern (`pat`, `npat` entries of n x n, wiring): the core then writes
       C at its entries alone and G is copied from the bin at them, the
       buffers zero off it (as every C and G of the circuit is); end_done,
       out: 1 where they were made */
    const double *binG; long end_bits, end_cg, end_done;
    const int64_t *pat; long npat;
    /* the end passes' outputs (`_Ctx.buf`), read where end_done: the last
       stage's e_q, e_i (n), e_C, e_G (n x n); the first two stages' e_C01,
       e_G01 (2 x n x n); e_q01 (n) the q those two calls make (q is always
       made), not read */
    double *e_q, *e_i, *e_C, *e_G, *e_C01, *e_G01, *e_q01;
    /* PACKED (the C stepping loop's `tc_packed`, end_cg 0): e_C and e_G
       the pattern's values in its order (`npat`) -- the end's C made into
       `cs` (n x n, zero off the pattern, written on it alone) and gathered
       from it, G gathered from the bin */
    long packed;
    double *cs;
    /* THE PACKED SETS (`sets` 1, where `packed`): the end passes ask the core
       for them (PCX_WANT_SETS) -- the end's C written packed into e_C, G read
       from the core's packed bin `binGp` (npat, the pattern's order) */
    long sets;
    const double *binGp;
    /* THE HELD VALUES (pcx_held.h): StructuralKLU's `_held_v` and
       `_held_st` where `rk` is bound to its run numeric (NULL: the rule off);
       OWN `held_own`, whether this call opened the checkpoint */
    double *held_v;
    int64_t *held_st;
    long held_own;
    /* THE COMPLEX FACTOR'S FRESH FACTORS (`ComplexKLUSolver._factor_afresh`):
       where the record is on the structural pattern (`zstruct` 1, CTX) a
       failed refactor is a zero pivot -- a fresh factor on the analysis held
       (`pivot_fallbacks`), the numeric then holding the record's factor --
       elsewhere a hand-back (the Python raises); and a residual the check
       FAILS outside its band a fresh factor and the solve again
       (`residual_fallbacks`), no check after.  THE NUMERIC, as pcx_klu.h's:
       `z_num` (CALL) the numeric found, kept unfreed until the outcome;
       `Numeric` through the call the one the solves use.  A served outcome
       leaves the made one in `Numeric` (`z_num` freed where replaced: each
       fresh factor frees one, `factors_freed`), a bail the one found (any
       made freed), `refactored` and `klu_fresh` then the found one's alone:
       the Python's loop makes the same refactors and factors again from it.
       `z_hold` 1 (CTX, the C stepping loop's): the numeric the caller's --
       a call neither starts it nor finishes it, the caller's attempt does.
       `klu_zfactor`, `klu_zfree` (CTX): `klu_z_factor` (klu_factor_t) and
       `klu_z_free_numeric` (klu_free_numeric_t).  OUT, the call's:
       `z_factors` the fresh factors, `z_pivot` and `z_resid` their causes,
       `z_ref0` 1 where the numeric found was refactored (it holds the
       record's refactor) */
    void *klu_zfactor, *klu_zfree;
    long zstruct, z_hold;
    void *z_num;
    long z_factors, z_pivot, z_resid, z_ref0;
} radau_tf_t;

/* the step's two factors as a job of the pool (radau_tc.c's `tf_pair`): its
   transform, the real factor's size and each item's outcome */
typedef struct {
    radau_tf_t *s;        /* the transform */
    long m;               /* the reduced size */
    long real;            /* OUT: the real solve's -- 0, or its bail */
    int complex;          /* OUT: the complex refactor's -- KLU's ok */
} tf_pair_t;

/* the iteration's two solves as a job of the pool (radau_tc.c's
   `tf_solves`): its transform, the real factor's size and each item's
   outcome */
typedef struct {
    radau_tf_t *s;        /* the transform */
    long m;               /* the reduced size */
    long real;            /* OUT: the real solve's -- 0, or its bail */
    long complex;         /* OUT: the complex solve's and its check's -- 0, or the bail */
} tf_solves_t;
long pcx_radau_tc(radau_tf_t *s);

/* pcx_radau_tc's result, left in `status` too (`_tran_radau_tc.BAIL` names the
   bails from these).  CONVERGED and MAXITER are the loop's own outcomes,
   served.  A bail hands the loop back: the glue reads the status and the
   factorisations' state (lu_info, refactored), and the Python loop runs
   from the same seed: */
enum radau_tc_status {
    RADAU_TC_RUNNING = 0,
    RADAU_TC_CONVERGED = 1,
    RADAU_TC_BAIL_NONFINITE = 2, /* an input or a stage not finite */
    RADAU_TC_BAIL_FLAGS = 3,     /* a floating-point flag in the C's own arithmetic (TC_FLAGS) */
    RADAU_TC_BAIL_RHS = 4,       /* a real right-hand side not finite (the analysis solver's) */
    RADAU_TC_BAIL_LU = 5,        /* the real block's factorisation: singular (dgesv's info) */
    RADAU_TC_BAIL_REFACTOR = 6,  /* KLU's refactorisation failed off the structural pattern */
    RADAU_TC_BAIL_KLUSOLVE = 7,  /* KLU's solve failed */
    RADAU_TC_BAIL_RESIDUAL = 8,  /* the complex block's residual check not decided, or not
                                    finite (a flag) */
    RADAU_TC_BAIL_STEP = 9,      /* a step not finite */
    RADAU_TC_BAIL_WALKSTOP = 10, /* a limiter declined: the walk stopped */
    RADAU_TC_MAXITER = 11,       /* no convergence in maxiter: the Python loop's False */
    RADAU_TC_BAIL_KLUREAL = 12,  /* the real factor's KLU (`rk_on`): a fresh factor singular,
                                    its solve failed, a flag numpy reports in its residual */
    RADAU_TC_BAIL_ZFACTOR = 13   /* the complex factor's fresh factor singular (the Python's
                                    LinAlgError) */
};
