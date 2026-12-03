/* newton.h -- the C Newton's record and entry: the interface `_tran_newton_c`
 * loads newton.c through.  cffi lays the struct out from this text and
 * newton.c includes it, so the compiler checks the entry against it.
 *
 * One `newton_t` per `_tran_newton_c._Ctx` (one evaluation core, one size
 * n, one reference row iref).  Sizes: n is the full system, m = n - 1 the
 * reduced one (the reference row and column removed, as
 * `analysis.remove_row_col` removes them); an n x n matrix is row-major, as
 * numpy's C-ordered arrays.  A buffer is a numpy array the `_Ctx` allocates
 * once and keeps (`_Ctx.buf`; its n x n ones start at zero) unless its
 * field says otherwise.
 *
 * WHO SETS WHAT -- the tag that opens a field's comment:
 *   CTX   `_tran_newton_c._Ctx.__init__`, once a record;
 *   WALK  `_tran_newton_c._walk_ready` (`solve` clears walk_fn and wn where
 *         nothing limits);
 *   KLU   `_tran_newton_c._klu_bind` (`solve` clears klu_sym on a dense
 *         choice);
 *   CALL  `_tran_newton_c.solve`, before every entry;
 *   OWN   newton.c, during the call: its scratch, its outputs, the status.
 * LOOP marks the 18 fields csrc/loop.c sets before each of its attempts:
 * formula, a0, a1, a2, h, theta (0.0), q1, q2, iq1, u, xseed, have_cache,
 * cx, cC, Cj, Geqj, cc_held, cj_held (these two read only with `affine`,
 * which the loop clears at its exit).  It points those pointers at its own buffers (its
 * rings, the source table's output, the predictor's output or its last
 * point, its two C and Geq buffers); `_tran_loop_c` saves the ten pointer
 * and flag ones (q1, q2, iq1, u, xseed, cx, cC, Cj, Geqj, have_cache)
 * before its call and restores them after, and `solve` sets the six
 * scalars anew every call.  Every other field the loop takes as the last
 * served `solve` left it (T, maxiter, reltol, chord, fold_j, lte_seed,
 * first_iter, abstol, xtol, the walk, the sparse chord) -- but `ck_defer`, which it sets for each
 * call and clears after, `affine`, set and cleared around its multistep attempts, and the chord's
 * numeric `ck`, which it takes back
 * to an attempt's entry where it stops in that attempt (loop.h). */
typedef struct {
    /* THE CORE (CTX): `_tran_core._Core.cs` and core.c's entry */
    const void *core;     /* the core's hdl_core_t */
    void *core_fn;        /* core.c's `pcx_core` (core_fn_t, pcx_abi.h) */
    /* THE COMPANION (CALL; LOOP sets all but T): the integrator
       `check_order_drop` chose and its scalars, as `_tran_core.evaluate`
       sets them up */
    double T;             /* the temperature (`_Core.probe`'s), written into
                             each element's parameter row at its slot */
    long formula;         /* PCX_FORMULA_* (pcx_abi.h) */
    double a0, a1, a2,    /* gear2's `bdf2_alphas` (0.0 for the others) */
           h, theta;      /* the step; theta's `theta_at(h)` (else 0.0) */
    /* THE HISTORY AND THE SOURCES (CALL: CTX buffers `solve` copies into;
       LOOP points them at its rings and its source table's output) */
    const double *q1,     /* (n) the charge one step back */
                 *q2,     /* (n) two steps back: read by gear2 alone */
                 *iq1,    /* (n) the companion current one step back: read
                             by trapezoidal and theta alone */
                 *u;      /* (n) the sources at the step's end */
    /* THE LIMITER WALK (WALK): walk.c's entry and the tables of the
       circuit's walk object (`_hdl_climit`: these point into its arrays,
       not the record's); walk_fn NULL and wn 0 where nothing limits */
    void *walk_fn;        /* walk.c's `pcx_walk` (walk_fn_t, pcx_abi.h) */
    void **wF;            /* (wn) each element's C limiter (lim_fn_t; 0
                             stops the walk there) */
    double **wPR;         /* (wn) its parameter row */
    const int64_t *wTI,   /* (wn) the temperature's slot in it (-1: none) */
                  *wNM,   /* the node maps, concatenated */
                  *wOFF,  /* (wn) its node map's offset in wNM */
                  *wK;    /* (wn) its node count */
    long wn;              /* the walk's elements */
    void *wctx;           /* the walk's context (walk.h's walk_ctx_t: its
                             pool and buffers), or NULL: the walk alone */
    /* LAPACK AND BLAS (CTX, from `_tran_newton_c.driver`): numpy's own
       `scipy_dgesv_64_` (numpy.linalg.solve's: the full Newton) and
       `scipy_cblas_dgemv64_` (np.dot's), SciPy's `scipy_dgetrf_` and
       `scipy_dgetrs_` (lu_factor's and lu_solve's: the dense chord) */
    void *dgesv, *dgetrf, *dgetrs, *dgemv;
    long n,               /* CTX: the full size (n >= 2) */
         iref,            /* CTX: the reference row, 0 <= iref < n */
         maxiter,         /* CALL: `par.maxiter` */
         chord;           /* CALL: 1 the chord (`ChordNewton`), 0 the full
                             Newton (`StandardNewton`) */
    double reltol;        /* CALL: `par.reltol` */
    const double *abstol, *xtol;  /* (m) CTX buffers: `_newton_tolerances()`
                                     [2] and [3], copied in by `solve` when
                                     it reads another tuple than the last */
    const double *xseed;  /* CALL, LOOP: (n) the seed, full */
    /* `_C_lookup`'s cached state (CALL: the transient's `_C_cache`, the
       last evaluated point; LOOP: its last attempt's) */
    const double *cx,     /* (n) its x */
                 *cC;     /* (n x n) its C, read only: `solve` points it at
                             the transient's `_C_cache` array itself (n x n
                             >= INPLACE_MIN_ENTRIES and C-ordered) or at the
                             record's copy */
    long have_cache;      /* CALL, LOOP: 1 where cx and cC hold a state */
    /* THE EVALUATIONS' OUTPUTS (OWN, CTX buffers; C, Geq, J n x n and
       q, iq, F n): the first iteration's (C0 .. J0) apart from the later
       ones' (C .. J) -- a chord's later residuals read C0 as the held C
       where the seed missed the cache */
    double *C0, *q0, *iq0, *Geq0, *F0, *J0;
    double *C, *q, *iq, *Geq, *F, *J;
    /* NEWTON.C'S SCRATCH (OWN, CTX buffers) */
    double *xf,           /* (n) the full x of an evaluation (insert_row) */
           *xnf, *x0f;    /* (n) the walk's full x_next (limited in place)
                             and x */
    double *A,            /* (m x m, column-major) the reduced J as numpy's
                             solve and SciPy's lu_factor copy it for LAPACK,
                             then its LU in place (the chord's: held) */
           *absJ;         /* (m x m, row-major) |J| reduced, the convergence
                             test's (the chord's: held from its first
                             iteration; on KLU's pattern made at its first
                             read, `absj_due`); zero where nothing writes it */
    double *b,            /* (m) -F reduced, then the solve's dx in place */
           *Fr,           /* (m) F reduced */
           *x,            /* (m) the iterate: the reduced seed at entry, the
                             solution on NEWTON_CONVERGED (`solve` reads it) */
           *xn,           /* (m) x + dx, limited where the walk runs */
           *xd,           /* (m) the step taken: xn - x (limited), else dx */
           *ax,           /* (m) |xn| */
           *Is;           /* (m) |J| |xn| (dgemv); the verdicts' sums
                             (pcx_verdict.h: with `ry`, or `ax` in the
                             validation, as their counts); on
                             NEWTON_BAIL_MAXITER the last iteration's |J| |xn|
                             (as after the rounding floor's test) */
    int64_t *ipiv64;      /* (m) dgesv's pivots */
    int *ipiv32;          /* (m) dgetrf's, held for the chord's dgetrs */
    /* OUTPUTS AND STATUS (OWN) */
    long iters,           /* the iterations made: the Python's count */
         status;          /* the result (enum newton_status), as returned */
    long vdense;          /* OUT, added to: the verdicts on a KLU path the sparse
                             bound left to the whole computation (pcx_verdict.h):
                             the convergence test's dgemv, the validation's CSC
                             kernel */
    /* THE CONVERGED POINT: `jacobian_only` there, in the same call.  xc ..
       Jj are written only on NEWTON_CONVERGED with fold_j nonzero, and hold
       until the next Newton call (`solve` copies them out; loop.c copies
       xc, qj, iqj and alternates its own two Cj and Geqj buffers) */
    long fold_j;          /* CALL: its passes, a PCX_PASS_* mask, not a
                             flag: G | C (3) where the step's J is read, C
                             (2) where nothing reads it; 0: no evaluation */
    /* THE ERROR TEST ON THE SEED'S FACTORS (`Transient.lte_jacobian`
       'seed'): a sparse chord (KLU) that converged within `lte_seed`
       iterations has its converged point evaluated for C (and q) alone --
       Jj not written -- and its error test takes J^-1 by the chord's own
       numeric of the seed's J (`ck`), which the call leaves in place */
    long lte_seed;        /* CALL: the iterations (`_tran_newton.LTE_SEED_ITERS`)
                             where armed (the chord), 0: never -- held on the
                             sparse chord alone */
    long lte_held;        /* OWN: 1 where this call's converged point was
                             evaluated so, else 0 */
    double *xc,           /* OWN (n): the converged point, full: insert_row
                             of x, +0.0 at iref */
           *Cj,           /* OWN (n x n): C there (LOOP points it at one
                             of its own two) */
           *qj,           /* OWN (n): q there */
           *iqj,          /* OWN (n): the companion's iq there */
           *Geqj,         /* OWN (n x n): its Geq there (LOOP likewise) */
           *Jj;           /* OWN (n x n): J = G + Geq there, written only
                             where fold_j has PCX_PASS_G */
    long pattern;   /* CTX: PCX_WANT_PATTERN where the core writes only the
                       pattern's entries (these buffers zero off it), else 0 */
    /* THE SPARSE CHORD (KLU): where `klu_sym` is set, the chord factors and
       solves with KLU on the circuit's structural pattern --
       `StructuralKLU`'s own analysis and common, so the factors are the
       ones its `factor` makes -- in place of LAPACK.  (The full Newton on
       KLU: THE SPARSE FULL NEWTON below.)  The arrays are the
       StructuralKLU's own or the bind's (`_Ctx.klu_keep`). */
    long knnz;            /* the pattern's entries */
    int *kAp, *kAi;       /* the pattern in CSC (StructuralKLU's Ap, Ai) */
    const int64_t *kat,   /* (knnz) each entry's place in the core's full
                             n x n J */
                  *kabs;  /* (knnz) and in the reduced, row-major |J| (absJ:
                             zero off the pattern) */
    double *kAx;          /* (knnz) OWN: the entries' values, J's at the
                             first iteration */
    const int64_t *kpp;   /* (knnz) each entry's index in the core's pattern,
                             -1 where it has none (J's +0.0 there); NULL: J
                             dense (no pattern) */
    double *Jp;           /* (the pattern's count) OWN: an iteration's J packed
                             on the core's pattern (PCX_WANT_PACKED: the
                             iterations on KLU read J only at its entries and
                             never their Geq -- the step's write-backs read the
                             fold's) */
    long absj_due;        /* OWN: 1 while |kAx| is not yet in `absJ` -- the
                             iteration formed J; its first read scatters it
                             (newton.c's `absj`) */
    void *klu_sym,        /* its symbolic analysis; NULL: LAPACK's path */
         *klu_common,     /* its klu_common (KLU's calls write it) */
         *klu_factor,     /* KLU's klu_factor (klu_factor_t, pcx_abi.h) */
         *klu_solve,      /* klu_solve (klu_solve_t) */
         *klu_free;       /* klu_free_numeric (klu_free_numeric_t) */
    /* THE CHORD'S NUMERIC (`StructuralKLU.chord_factor`): the sparse
       chord's first solve is `StructuralKLU.solve`'s sequence (pcx_kluseq.h's
       `pcx_klu_step`) on the numeric the chord keeps from step to step -- a
       refactor on its pivot order, a fresh factor where none is held, at a
       zero pivot or a failed residual -- every later iteration a solve on
       it.  `ck.klu_num` is its `_chord` at a call's entry; every call
       leaves there the one the next starts from: a served solve
       (NEWTON_CONVERGED, NEWTON_EARLY, or `fb_limit`) the numeric it ended with (the
       entry's freed where another replaced it), a hand-back the entry's
       and its counts as they were (pcx_klu.h's THE NUMERIC).  `ck` shares
       the pattern, analysis, common and entries above (`_klu_bind`).
       `ck_defer` set, a served solve frees nothing: the entry stays the
       caller's to free or take back (loop.c's attempt, which the Python
       repeats from its entry where the loop stops in it). */
    pcx_klu_t ck;
    double *ckt;          /* (2 m) the residual's sparse verdict's scratch */
    long ck_defer;        /* CALL: 1 the caller keeps the entry (loop.c), else 0 */
    /* THE SPARSE FULL NEWTON (KLU, chord 0): each iteration's solve is
       `StructuralKLU.solve` on its refactor path -- klu_refactor of the
       RUN's numeric (`klu_num`: the StructuralKLU's own, which its every
       solve refactors), klu_solve, the refactor's validation (`A x` by the
       CSC kernel on KLU's arrays, `StructuralKLU._csc_residual`, against
       `resid_tol`) -- and it hands back
       where the Python takes another course: a zero pivot, a failed or NaN
       validation (the Python factors afresh), a non-finite
       matrix or right-hand side.  A refactor writes the numeric's values,
       never its pivot order, so the Python's repeat from the same seed
       refactors it again from the same values.  `R` is J reduced whole where
       `pattern` is not set, `_ours`'s count made on it (a nonzero off the
       pattern: the Python's fallback solver, handed back); where it is (the
       core writes the pattern alone, J zero off it) the values are gathered
       and `R` unread. */
    void *klu_num,        /* CALL: the run's numeric (`StructuralKLU._numeric`), NULL: none yet */
         *klu_refactor;   /* KLU: klu_refactor (klu_refactor_t) */
    double *R,            /* (m x m, row-major) J reduced, off the pattern (unread on it) */
           *rb,           /* (m) OWN: the right-hand side, kept for the validation */
           *ry;           /* (m) OWN: A x, the validation's */
    double resid_tol;     /* KLU: `StructuralKLU.REFACTOR_RESIDUAL_TOL` */
    /* THE EARLY ABORT (`Transient.early_abort`; the caller arms it for one
       call, NULL `early_lte` otherwise): at the solve's evaluation of its
       first iterate -- x1 and its q -- the error test (`early_lte`, an lte_t
       its caller filled for the attempt but x, q and J; `early_lte_fn`, lte.c's
       `pcx_lte`) by the seed's factorisation the solve holds (dgesv's LU:
       `dgetrs64`; the dense chord's: `dgetrs`; the sparse chord's numeric) --
       above `early_th`, the solve stops there with NEWTON_EARLY.  Not on the
       full Newton of a sparse matrix (no factors held) */
    void *early_lte;      /* CALL: the error test's record, or NULL: not armed */
    void *early_lte_fn;   /* CALL: its entry (pcx_lte) */
    double early_th;      /* CALL: the threshold */
    double early_err;     /* OWN: the estimate, on NEWTON_EARLY */
    long early_checks;    /* OWN: 1 where this call's estimate was made, else 0 */
    void *dgetrs64;       /* CTX: numpy's own `scipy_dgetrs_64_` (dgetrs64_t), on
                             dgesv's LU */
    /* THE ROUNDING FLOOR (`nrsolver._within_rounding`, the full Newton's
       fourth condition: newton.c's `floor_holds`): the failing unknowns'
       rows of J^-1 by one transposed solve -- numpy's dgesv of J^T (its
       column-major copy is J's row-major one), or klu_tsolve on the run's
       numeric -- and each floor by numpy's own ddot.  Its buffers: CTX */
    void *ddot;           /* CTX: numpy's own `scipy_cblas_ddot64_` (ddot64_t) */
    void *klu_tsolve;     /* KLU: klu_tsolve (klu_solve_t) */
    long floor_rows;      /* CTX: `nrsolver.FLOOR_ROWS` as the record was
                             made, the rows solved for at a time */
    double *Tf,           /* (m x m, row-major) J reduced: J^T column-major
                             for dgesv, then its LU */
           *Ef,           /* (m x floor_rows, column-major) a block of the
                             failing unknowns' unit vectors, then their rows
                             of J^-1 */
           *af,           /* (m) one row's magnitudes */
           *Isf;          /* (m) I_scale = |J| |x_next| + |F| */
    int64_t *ipivf,       /* (m) the transposed dgesv's pivots */
            *ffail;       /* (m) the failing unknowns, in order */
    /* THE CHORD'S FALLBACK (`ChordNewton.solve_system`'s `fallback`): where
       the chord breaks (NEWTON_BAIL_CHORDBREAK) or meets its limit
       (NEWTON_BAIL_MAXITER) after two evaluations or more -- an armed early
       abort checked the second, and `_newton`'s `judged` checks none past it
       -- the full Newton from the same seed here: its first evaluation the C
       of the chord's first (`_C_lookup` finds it: the chord's residual-only
       evaluations leave the cache), no early check; `iters` the chord's and
       its own.  Any other bail, or the fallback's own, hands back as before */
    long fb_on;           /* CALL: the fallback here (the glue: the chord, no
                             device bypass) */
    long fallbacks;       /* OWN: 1 where this call converged by the fallback,
                             else 0 */
    long fb_iters;        /* OWN: the fallback's own iterations (a sparse run's
                             numeric refactored that many times) */
    /* THE PACKED SETS (core.h; the glue's `_sets_on`, KLU on the core's
       pattern): C0, C, cC, Cj, Geq0, Geq, Geqj, J0, J and Jj hold the core's
       pattern's values in its order, npat each, and every core call asks for
       them (PCX_WANT_SETS) -- the same values at the same entries */
    long sets;            /* CTX: 1 packed, 0 n x n */
    /* THE FALLBACK'S ITERATION LIMIT: `ChordNewton` falls back from the same
       seed and raises what its full Newton raises, so a repeat of the attempt
       could only reproduce this.  Where the caller takes the limit itself
       (`limit_ok`), the chord's numeric and counts stay as made, as the failed
       solve leaves them; else, as any hand-back, as they were */
    long limit_ok;        /* CALL: 1 the caller rejects or raises at the limit, else 0 */
    long fb_limit;        /* OWN: 1 where the fallback stopped at its limit and
                             `limit_ok`, else 0 */
    /* THE RUN'S FIRST NUMERIC: nothing has made `klu_num` at a run's first
       full Newton, nor, under the seed's error test, when a chord's first
       fallback comes.  Its first solve is
       `StructuralKLU._solve`'s first: `_factor` of this matrix, klu_solve, no
       validation, and `klu_num` holds it after, for the caller to hand on
       (`chord_out`): a factor where every other iteration counts a refactor.
       A hand-back frees it -- the Python's repeat factors the same values, as
       a refactor would not promise -- and leaves `klu_num` NULL as it was */
    long num_made;        /* OWN: 1 where this call made `klu_num`, else 0 */
    /* THE HELD VALUES (pcx_held.h): StructuralKLU's `_held_v` and
       `_held_st` where the record is bound to its run numeric (NULL: the
       rule off) -- the checkpoint the glue's, or the C loop's an attempt;
       OUT `reused`, this call's refactors not made (the values held) */
    double *held_v;
    int64_t *held_st;
    long reused;
    /* THE PACKED LAYOUT (`_packed`; CTX): 1 where the record holds no dense
       matrix -- KLU always, J packed on the core's pattern (`kpp`, `Jp`),
       the sets packed -- and the verdicts' dense tests are THE CSC KERNEL
       on KLU's arrays (pcx_kluseq.h `pcx_csc_mv`, the reference's order at
       size): the convergence scale |J| |x_next| (`abs_product`: the test,
       the rounding floor, the iteration limit's report), the full Newton's
       refactor residual (`sparse_full`) and the chord's, at once; R,
       absJ, A and Tf unread */
    long packed;
    /* THE REFACTOR KEPT ON ITS GROWTH (`StructuralKLU.growth_gate`): the full
       Newton's refactor (`sparse_full`) whose validation failed kept where
       KLU's reciprocal pivot growth of it reaches `rg_keep` -- klu_rgrowth
       (NULL: the rule off), the common's offset of its result (-1: off) --
       those kept counted in the run numeric's held state (pcx_held.h), the
       chord's in `ck` */
    void *klu_rgrowth;
    long rg_off;
    double rg_keep;
    /* THE FIRST ITERATE ACCEPTED (`Transient.linear_newton`): on a circuit
       whose step residual is affine in x -- every stamp constant, nothing
       limiting (`Transient._affine`) -- the full Newton's first iterate is
       the step's solution to the solve's rounding, and is taken as it is:
       no convergence test, no second evaluation.  The chord and a limiting
       walk never; a non-finite iterate hands back before it, as ever */
    long first_iter;      /* CALL: 1 where the stepping loop marked the run
                             (`_tran_newton_c.first_iter_for`), else 0 */
    /* THE AFFINE STEP (`_tran_newton.AFFINE_STEP`): on an attempt the C
       stepping loop serves where the first iterate is taken (`first_iter`:
       every stamp constant, nothing limiting), what the affine residual
       would make again the same is not made again.  The error test solves
       on the full Newton's own numeric (`lte_held`, `klu_num`: J at the
       converged point is the seed's, bit for bit) and the fold makes C and
       q alone; and an evaluation whose J is the one kAx holds -- the same
       key: the companion's formula, a0, h and theta, which alone move an
       affine circuit's J (Gear-2's `a0 C`, Euler's `C / h`, the trapezoid's
       `2 C / h`, theta's `C / (theta h)`) -- forms none: no G pass, no gather, no finiteness scan,
       no held-value compare (the numeric holds those values: the key is
       gathered by the loop's calls alone, and dropped by any other gather,
       any status but NEWTON_CONVERGED and the loop's entry).  The answers
       are the same bytes either way */
    long affine;          /* CALL: 1 while the loop's multistep attempts run with
                             the affine step on (loop.c, `loop_t.affine`), else 0 */
    long lte_affine;      /* OWN: 1 where `lte_held` is the affine step's */
    long jkey_have;       /* OWN (the loop clears it at its entry): 1 where kAx
                             holds the J of the key below, gathered by a call
                             of the loop's */
    long jkey_formula;    /* OWN: that J's formula (PCX_FORMULA_*) */
    double jkey_a0;       /* OWN: its a0 (Gear-2's; 0.0 for the others) */
    double jkey_h;        /* OWN: its h (Euler's, the trapezoid's and theta's
                             companions read h, not a0) */
    long jkey_held;       /* OWN: 1 where this call's evaluation took kAx as it
                             was (the key the same), else 0 */
    double jkey_theta;    /* OWN: the key's theta (theta's companion reads it) */
    /* THE KEPT KEYS (`_tran_newton.KEPT_KEYS`): beside the affine step, an
       evaluation whose key (the one above) a kept factor's tag carries --
       the CHOLMOD layer tags its numeric and each slot with the key of the J
       it is a factor of (`_cholklu`'s THE KEPT KEYS) -- takes that factor's
       J values into kAx: no G pass, no J, no gather, no finiteness scan (a
       factor's values are finite); the refactor then finds that factor by
       its values' compare, as it would the formed J's.  An affine circuit's
       J is its key's alone, so the answers are the same bytes either way.
       The numeric is tagged after a refactor (or reuse) of a J the loop's
       calls gathered with a key; the loop drops every tag at its entry but
       where it holds them from its last (loop.h's `kept_hold`) */
    long kept_keys;       /* CALL: 1 while the loop's multistep attempts run with
                             the kept keys on (loop.c, `loop_t.kept_keys`), else 0 */
    void *tag_find, *tag_set, *tag_clear;   /* the run: `_cholklu`'s
                             `ck_tag_find`, `ck_tag_set`, `ck_tag_clear`
                             (pcx_tag_*_t); NULL: a solver with none (KLU) */
    long kept_held;       /* OWN: 1 where this call's evaluation took a kept
                             factor's J values by its key, else 0 */
    const double *kept_src;   /* OWN: those values, this evaluation's (NULL: none) */
    /* THE GROWTH OF ONE (`StructuralKLU.growth_one`): a solver whose growth
       entry reports 1.0 for every factor (`_cholklu`'s: a Cholesky has no
       pivot order to go stale), its offset known and `rg_keep` <= 1.0 --
       there a refactored solve's validation fails only to be kept wherever
       kAx and x are finite, and fails unkept wherever x is not (each column
       of a factored matrix holds a nonzero), so `sparse_full` takes x's
       finiteness for the verdict and makes no residual */
    long growth_one;      /* CALL: 1 on such a solver (`_tran_newton_c._klu_rules`), else 0 */
    /* THE AFFINE C (`Transient._affine`: the stamp plan's C one matrix for
       every x, t and epar): on the affine step's attempts (`affine_test`'s
       conditions) a C buffer of the loop's that a fold on the affine step
       made since the loop's entry holds the run's one C -- the bytes any C
       pass would make -- so the first evaluation takes the cache's C at any
       seed where cC holds it, and the fold makes q alone where Cj does.
       Read only with `affine` (the loop's multistep attempts) */
    long cc_held;         /* LOOP: 1 where cC holds that C, else 0 */
    long cj_held;         /* LOOP: 1 where Cj holds it, else 0 */
    long c_made;          /* OWN: 1 where this call's fold made a C pass into Cj */
    long c_spared;        /* OWN: the C passes the held C spared this call (0-2) */
    /* THE VECTOR PASSES ON THE POOL (newton.c's `nv`): from NEWTON_VEC_MIN
       entries the iteration's passes over the vectors -- the reference row's
       drop and put-back, F's drop with -F, the finiteness scans, the copies,
       the step -- in blocks across `nthreads` threads of pool.c's pool
       (`pool_fn`, a pool_fn_t: `_tran_core.pool_address`); NULL or fewer
       than two threads, the caller alone.  Every byte as one thread makes it.
       [ctx]: `_Ctx` sets both, `_tran_core.set_threads` keeps the count */
    long nthreads;
    void *pool_fn;
    long pooled;          /* OUT, added to: the passes made on the pool */
} newton_t;

/* THE VECTOR PASSES ON THE POOL's job (newton.c's `nv`): one pass over a
   vector's entries in blocks -- NEWTON_VEC_BLOCK entries (more where the
   vector has more than NEWTON_VEC_BLOCKS of them), on the pool from
   NEWTON_VEC_MIN entries -- each element by the serial loop's expression,
   a scan's verdict the AND of its blocks' */
enum newton_vec { NEWTON_VEC_MIN = 65536, NEWTON_VEC_BLOCK = 8192, NEWTON_VEC_BLOCKS = 1024 };
enum newton_vec_op {
    NEWTON_VEC_DROP = 0, NEWTON_VEC_DROPNEG = 1, NEWTON_VEC_PUT = 2, NEWTON_VEC_FINITE = 3,
    NEWTON_VEC_COPY = 4, NEWTON_VEC_STEP = 5
};
typedef struct {
    long op;                   /* the pass, enum newton_vec_op */
    long r;                    /* the reference row (DROP, DROPNEG, PUT) */
    long len, blk;             /* the pass's entries, a block's */
    long scan;                 /* PUT: the full vector's finiteness verdict too */
    const double *a;           /* the input (STEP: x) */
    const double *b;           /* STEP: the step */
    double *o;                 /* the output (STEP: x_next) */
    double *o2;                /* DROPNEG: -F reduced (b); STEP: the step's copy (xd) */
    unsigned char bok[NEWTON_VEC_BLOCKS];   /* each block's verdict */
} newton_vec_t;

/* THE KEPT KEYS' entries (newton_t's `tag_find`, `tag_set`, `tag_clear`) */
typedef const double *(*pcx_tag_find_t)(void *, const double *);
typedef void (*pcx_tag_set_t)(void *, const double *);
typedef void (*pcx_tag_clear_t)(void *);
/* THE SOLVE: `_newton`'s Newton on the reduced system -- `StandardNewton`
   (chord 0), or `ChordNewton` up to its fallback (chord 1) -- and
   `jacobian_only` at the converged point (fold_j), bit for bit.
   Assumes every CTX and CALL field set (WALK and KLU where used), the
   core ready for this call (`_Core.probe`, the caller's), and the n x n
   buffers zero off the circuit's pattern where `pattern` is set.
   Returns the status, also left in `status`.  NEWTON_CONVERGED: x, iters,
   lte_held and (fold_j) the converged point's fields written -- Jj where
   G was evaluated there.  A bail writes none
   of xc .. Jj: only the OWN scratch, x, iters, status and the other OWN
   fields.  Either way the call writes, outside the record, what the
   Python's evaluation writes -- each element's parameter row at its
   temperature slot (the core's and the walk's kernels) -- the core's own
   scratch, and on the sparse chord KLU's common and the chord's numeric
   (`ck`: THE CHORD'S NUMERIC). */
long pcx_newton(newton_t *s);

/* pcx_newton's result, left in `status` too (`_tran_newton_c.BAIL` names the
   bails from these).  Every code from 2 is a hand-back: `_tran_newton_c`
   rolls the attempt's trace back and the Python Newton repeats the solve
   from the same seed (loop.c stops, LOOP_BAIL_NEWTON: the attempt is the
   Python's -- but for the full Newton's limit on an adaptive step, which
   loop.c rejects as the Python's `take` rejects the exception). */
enum newton_status {
    NEWTON_RUNNING = 0,          /* in `status` while it runs; never returned */
    NEWTON_CONVERGED = 1,
    NEWTON_BAIL_X = 2,           /* an iterate not finite */
    NEWTON_BAIL_JNONFINITE = 3,  /* the chord's Jacobian not finite */
    NEWTON_BAIL_GETRF = 4,       /* the chord's factorisation: singular */
    NEWTON_BAIL_BNONFINITE = 5,  /* a chord step's right-hand side not finite */
    NEWTON_BAIL_GETRS = 6,       /* the chord's solve failed */
    NEWTON_BAIL_DGESV = 7,       /* a full step's solve: singular */
    NEWTON_BAIL_WALKSTOP = 8,    /* a limiter declined: the walk stopped */
    NEWTON_BAIL_XNEXT = 9,       /* the next iterate not finite */
    NEWTON_BAIL_CHORDBREAK = 10, /* the chord's steps stopped shrinking */
    NEWTON_BAIL_MAXITER = 11,    /* no convergence in maxiter */
    NEWTON_BAIL_KLU_FACTOR = 12, /* the sparse chord's factorisation: singular */
    NEWTON_BAIL_KLU_SOLVE = 13,  /* the sparse chord's solve failed */
    NEWTON_EARLY = 14,           /* the early abort's estimate over `early_th`: the
                                    attempt abandoned (not a hand-back) */
    NEWTON_BAIL_KLU_REFACTOR = 16,  /* its refactor met a zero pivot (the
                                       Python factors afresh) */
    NEWTON_BAIL_KLU_RESIDUAL = 17,  /* its validation failed or is NaN (the
                                       Python factors afresh) */
    NEWTON_BAIL_KLU_FOREIGN = 18    /* its matrix has a nonzero off the
                                       pattern (`_ours`: the Python's fallback
                                       solver) */
};
