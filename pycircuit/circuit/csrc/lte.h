/* lte.h -- the C error test's state and entry: the interface `_tran_lte_c` loads
 * lte.c through.  cffi lays the struct out from this text and
 * lte.c includes it, so the compiler checks the entry against it.
 *
 * WHO SETS WHAT.  `_tran_lte_c._Ctx` makes one struct per controller, size
 * and reference row: it sets `n` and `iref`, points every pointer below at a
 * buffer of its own (the sizes are given per field; m = n - 1 is the reduced
 * size) and sets `dgesv`; `_tran_lte_c._klu_bind` sets the sparse block.
 * Then one of two callers fills the rest:
 *   - `_tran_lte_c.max_error` (one Python error test): every [run] and
 *     [step] field at each call, copying the inputs into the context's
 *     buffers (`J` it may instead point at the caller's array where it
 *     stands);
 *   - the C loop: `_tran_loop_c._bind` sets the [run] fields once a run, on
 *     a context of the run's own, and loop.c sets the [step] fields at each
 *     attempt, re-pointing the [step] pointers at its own and the Newton's
 *     buffers.
 * And the early abort (`Transient.early_abort`): the C loop's `take` or
 * `_tran_lte_c.early_context` fills a context for an attempt but its x, q
 * and J; newton.c's check at the first iterate points `xc` and `q` at the
 * iterate's, sets the factorisation (`lu_mode`, the THE EARLY ABORT'S
 * SOLVE block) and puts all three back after its one call.
 * pcx_lte reads the inputs and writes the work buffers, `out`, `err` and
 * `status` -- lte.c says what holds after a bail. */

/* THE BOUND's entry (below: `bound_fn`; `_cholklu`'s `ck_bound`): the
   largest bound / tol over the rows for a numeric's J, `e` and `tol` the
   unreduced vectors and the reference row; INFINITY where it has none */
typedef double (*lte_bound_t)(void *sym, void *num, const double *e, long r, const double *tol);

typedef struct {
    long n,                     /* [ctx] unknowns: J is n x n, each vector n */
        iref,                   /* [ctx] the reference row, 0 <= iref < n: cut
                                   from J and Eg for the solve, restored as +0.0 */
        nn,                     /* [run] `n_nodes`: sigglobal's first unit group
                                   is the first nn unknowns (the node voltages),
                                   one group where <= 0 or >= n (the glue's -1:
                                   None) */
        relref,                 /* [run] the reference: enum lte_relref */
        have_run,               /* [step] 1: `run` holds the controller's running
                                   maximum, 0: none yet (the reference starts
                                   from this point's own) */
        abs_vec,                /* [run] 1: the absolute tolerance per unknown,
                                   `abst`, 0: the scalar `abstol` */
        has_mask,               /* [run] 1: only the unknowns `mask` marks are
                                   judged (`Transient.lte_algebraic`) */
        has_charge,             /* [run] 1: on the unknowns `charge` marks the
                                   absolute tolerance is at least chgtol / h1
                                   (`stepcontroller.charge_floor`,
                                   `lte_algebraic='charge'`) */
        formula;                /* [step] the estimate: enum lte_formula */
    double h1, h2, h3,          /* [step] h_curr, h_last, h_last2 (Euler reads h1
                                   alone, the callers pass 0.0 for the others) */
        s12, s23, s123,         /* [step] the divided difference's step sums
                                   h1 + h2, h2 + h3, s12 + h3, made by the caller
                                   in that order (0.0 for Euler) */
        coef,                   /* [step] the estimate's coefficient, made by the
                                   caller in the integrator's scalar arithmetic */
        reltol, abstol, trtol;  /* [run] the tolerance TRTOL (reltol ref + abstol):
                                   trtol is TRTOL; `abstol` is 0.0 where abs_vec */
    double chgtol;              /* [run] `lte_chgtol`, read where has_charge */
    const double *xc, *xl,      /* [step] x_curr, x_last (n each) */
        *q, *q1, *q2, *q3,      /* [step] q_curr and the three past charges, most
                                   recent first (n each) */
        *iq1,                   /* [step] the last companion current iq_last[0]
                                   (n; read for Euler only) */
        *J,                     /* [step] the Jacobian, n x n row-major; only read */
        *run,                   /* [step] the running maximum (n), read where
                                   have_run: finite and not negative, or handed
                                   back */
        *abst,                  /* [run] the absolute tolerance per unknown (n),
                                   read where abs_vec */
        *mask;                  /* [run] n: an unknown is judged where its entry
                                   is nonzero (a NaN counts); read where has_mask */
    const double *charge;       /* [run] n: an unknown's absolute tolerance is
                                   floored where its entry is nonzero -- read
                                   where has_charge */
    /* work buffers and the one output vector: the context's own (`_Ctx`),
       pointed at once; their contents are this call's */
    double *A,                  /* m x m: the reduced J column-major, LAPACK's
                                   layout (the dense path) */
        *b,                     /* m: the reduced Eg, solved in place into the
                                   reduced J^-1 Eg */
        *lte,                   /* n: Eg, then the full J^-1 Eg (+0.0 at iref) */
        *ref,                   /* n: the tolerance's reference, by relref */
        *out,                   /* OUT, n: the new running maximum (relref not
                                   POINTLOCAL), which the caller keeps as
                                   `_ref_running`; read on LTE_DONE only */
        *tq;                    /* n: the tolerance, then |lte| / it */
    int64_t *ipiv;              /* m: dgesv's pivots */
    void *dgesv;                /* [ctx] numpy's own `scipy_dgesv_64_` (dgesv64_t) */
    double err;                 /* OUT: the largest normalised error (STAGE: their
                                   RMS); written on LTE_DONE only */
    double worst;               /* OUT, STAGE: the largest normalised error;
                                   written on LTE_DONE only */
    long status;                /* OUT: pcx_lte's result, enum lte_status */
    /* THE SPARSE SOLVE: where `klu_sym` is set, J^-1 Eg is
       `StructuralKLU.solve`'s -- the reduced J row-major
       (`R`, remove_row_col's copy), its pattern's values (`kAx`, by `ktake`:
       a matrix with a nonzero off the pattern is handed back, its fallback
       solver is the Python's), `klu_refactor` on the run's numeric
       (`klu_num`), `klu_solve`, and the refactor's validation -- max|A x - b|
       / max(max|b|, 1e-300) <= `resid_tol`, A x by the CSC kernel on KLU's
       arrays (`StructuralKLU._csc_residual`), on a solver whose growth is
       one the finiteness of the values and x (THE GROWTH OF ONE, below); a
       failure is handed back too (the Python alone factors again).  Set by
       `_tran_lte_c._klu_bind` once a binding (the buffers are the binding's
       own), but `klu_num` and `resid_tol`: `max_error` sets both at each
       call, `_tran_loop_c` both once a run and `klu_num` again at each loop
       entry.  `klu_sym` NULL (`_Ctx`; `max_error` for a run with no sparse
       solver) selects the dense path */
    long knnz;                  /* the pattern's entries */
    int *kAp, *kAi;             /* the pattern in CSC (StructuralKLU's Ap, Ai) */
    const int64_t *ktake;       /* knnz: each pattern entry's place in R */
    double *kAx,                /* work, knnz (at least 1): the pattern's values,
                                   KLU's Ax */
        *R,                     /* work, m x m: the reduced J row-major */
        *x,                     /* work, m: the solution, KLU's in place */
        *y,                     /* work, m: A x, for the validation */
        resid_tol;              /* the validation's bound,
                                   StructuralKLU.REFACTOR_RESIDUAL_TOL */
    void *klu_sym,              /* KLU's symbolic analysis; NULL: the dense path */
        *klu_num,               /* the run's KLU numeric, refactored in place
                                   (the C loop's NULL until the Python's first
                                   full test makes it: loop.c hands that test
                                   back) */
        *klu_common,            /* the solver's KLU common block */
        *klu_refactor, *klu_solve;  /* KLU's entries (klu_refactor_t, klu_solve_t) */
    /* ON THE PATTERN (the C loop's: `J` is its Newton's, which the core writes
       on its pattern alone -- zero off it -- and the pattern lies within
       KLU's): the values gathered from J by `kat`, no reduce and no count;
       the validation's verdict by the sparse sum's bound (pcx_verdict.h),
       the dense test -- R scattered from the values -- where it does not
       decide (`vdense`) */
    long on_pattern;
    const int64_t *kat;         /* knnz: each pattern entry's place in the full J */
    double *vt;                 /* work, 2 n: the bound's sums and counts */
    long vdense;                /* OUT, added to: the dense tests made */
    /* THE SOLVE BY THE FACTORS IN HAND: with `lu_mode` set, J^-1 Eg is by a
       factorisation in hand -- the Newton's own, of the seed's J -- and `J`
       is not read.  The early abort's (`Transient.early_abort`; newton.c's
       check at the first iterate, `lu_quiet` 1) and the error test's on the
       seed's factors (`Transient.lte_jacobian` 'seed'; loop.c's
       `error_test`, `lu_quiet` 0).  Each sets these for its one call and
       puts `lu_mode` and `lu_quiet` back to 0; zero elsewhere (the
       context's struct is made zeroed) */
    long lu_mode;               /* enum lte_lu */
    long lu_quiet;              /* 1: no flag tested -- the early abort's
                                   Python runs under np.errstate(all='ignore');
                                   0: tested as the full test's */
    const double *luA;          /* m x m: the LU in LAPACK's layout (GETRS64, GETRS32) */
    const int64_t *lu_ipiv64;   /* m: dgesv's pivots (GETRS64) */
    const int *lu_ipiv32;       /* m: dgetrf's pivots (GETRS32) */
    void *lu_num;               /* the chord's KLU numeric (KLU) */
    void *lu_sym;               /* its symbolic analysis (KLU) */
    void *lu_common;            /* its KLU common block (KLU) */
    void *lu_klu_solve;         /* klu_solve, klu_solve_t (KLU) */
    void *lu_dgetrs64;          /* numpy's own `scipy_dgetrs_64_`, dgetrs64_t (GETRS64) */
    void *lu_dgetrs32;          /* SciPy's `scipy_dgetrs_`, dgetrs32_t (GETRS32) */
    long under_ok;              /* [run] numpy ignores underflow
                                   (`func._underflow_ignored`): an underflow is
                                   not a flag it would warn of (0: every flag
                                   hands back) */
    /* THE PACKED SETS (newton.h's: the C loop's Newton on them): `J` packed
       on the core's pattern, npat values in its order -- the KLU values
       through `kpp` (each pattern entry of KLU's: its index in J, -1 for one
       off the core's pattern, +0.0); only on the pattern and on KLU (the
       dense paths hand back: LTE_BAIL_FOREIGN) */
    long sets;                  /* [step] 1: J packed */
    const int64_t *kpp;         /* knnz: each KLU entry's index in packed J, or -1 */
    /* `R` (m x m): J's dense reduce where J is not on the pattern (`r_full`
       set), read by the gather and its count; the validation reads no R */
    long r_full;                /* OWN: 1 where R holds a dense reduce */
    /* THE HELD VALUES (pcx_held.h): StructuralKLU's `_held_v` and
       `_held_st` where the record is bound to its run numeric (NULL: the
       rule off) -- the checkpoint the glue's, or the C loop's an attempt;
       OUT `reused`, this call's refactors not made (the values held) */
    double *held_v;
    int64_t *held_st;
    long reused;
    /* THE PACKED LAYOUT (`_packed`; [ctx]): 1 where the context holds no
       dense matrix -- J packed (`sets`, `kpp`), KLU always -- and the
       refactor's validation, where its bound does not decide, is THE CSC
       KERNEL on KLU's arrays (pcx_verdict.h `pcx_csc_mv`, the reference's
       order at size); R and A unread */
    long packed;
    /* THE REFACTOR KEPT ON ITS GROWTH (`StructuralKLU.growth_gate`): the
       sparse solve's refactor whose validation failed kept where KLU's
       reciprocal pivot growth of it reaches `rg_keep` -- klu_rgrowth (NULL:
       the rule off), the common's offset of its result (-1: off) -- those
       kept counted in the run numeric's held state (pcx_held.h) */
    void *klu_rgrowth;
    long rg_off;
    double rg_keep;
    /* THE GROWTH OF ONE (`StructuralKLU.growth_one`, newton.h's): 1 on a
       solver whose growth entry reports 1.0 for every factor -- there the
       sparse solve's verdict is its values' and its solution's finiteness,
       no residual made -- else 0; set with `rg_keep` */
    long growth_one;
    /* THE PASSES ON THE POOL (lte.c): from LTE_POOL_MIN unknowns the
       non-stage path's passes over the vectors split in blocks across
       `nthreads` threads -- the caller one of them -- of pool.c's pool
       (`pool_fn`, a pool_fn_t: `_tran_core.pool_address`); NULL or fewer than
       two threads, the caller alone.  Every byte as one thread makes it.
       [ctx]: `_Ctx` sets both, `_tran_core.set_threads` keeps the count */
    long nthreads;
    void *pool_fn;
    long pooled;                /* OUT, added to: the passes made on the pool */
    /* THE BOUND (`_cholklu`'s note): the multistep test on the factors in
       hand (`lu_mode` LTE_LU_KLU, not the early abort's: `lu_quiet` 0) where
       `lu_klu_solve` is `bound_solve` -- the solve whose numerics the bound
       reads -- makes the reference, the tolerance, and `bound_fn`'s bound of
       J^-1 Eg against it (lte_bound_t, above); at most `skip_below`, `err`
       is that bound and no solve is made, `bounded` 1.  [run] `bound_fn`,
       `bound_solve`: the C loop's glue (NULL: none); [step] `skip_below`:
       loop.c's, half the error under which the law decides as at none (0:
       never) */
    void *bound_fn, *bound_solve;
    double skip_below;
    long bounded;               /* OUT: 1 where this call skipped its solve on the bound */
} lte_t;
long pcx_lte(lte_t *s);

/* THE PASSES ON THE POOL's job (lte.c): a pass over a vector's entries in
   blocks -- LTE_POOL_BLOCK entries (more where the vector has more than
   LTE_POOL_BLOCKS of them), on the pool from LTE_POOL_MIN entries -- each
   block's verdict and maxima by its index */
enum lte_pool { LTE_POOL_BLOCK = 8192, LTE_POOL_MIN = 65536, LTE_POOL_BLOCKS = 1024 };
enum lte_pass {
    LTE_PASS_CHARGE = 0, LTE_PASS_DROP = 1, LTE_PASS_PUT = 2, LTE_PASS_REF = 3, LTE_PASS_FILL = 4,
    LTE_PASS_TOL = 5, LTE_PASS_QUOT = 6, LTE_PASS_MAX = 7
};

typedef struct {
    lte_t *s;                  /* the error test's state */
    int op;                    /* the pass, enum lte_pass */
    long r;                    /* the reference row (LTE_PASS_DROP, LTE_PASS_PUT) */
    long len, blk, nb;         /* the pass's entries, a block's, the blocks */
    int xcopy;                 /* LTE_PASS_DROP: the reduced vector into `x` too */
    int last;                  /* LTE_PASS_QUOT: each block's maximum too */
    long cut;                  /* LTE_PASS_REF, LTE_PASS_FILL: sigglobal's first group's
                                  end */
    double floor;              /* LTE_PASS_TOL: the charge floor, chgtol / h1 */
    double gmx[2];             /* LTE_PASS_FILL: each group's maximum */
    double bmax[2][LTE_POOL_BLOCKS];          /* each block's maxima (by group) */
    unsigned char bhas[2][LTE_POOL_BLOCKS];   /* LTE_PASS_REF: the block holds the
                                                 group */
    unsigned char bok[LTE_POOL_BLOCKS];       /* a scan's verdict, by block */
} lte_job_t;

/* pcx_lte's result, left in `status` too (`_tran_lte_c.BAIL` names the
   bails from these): */
enum lte_status {
    LTE_DONE = 1,                /* `err` and `out` are the answer */
    LTE_BAIL_NONFINITE = 2,      /* an input not finite */
    LTE_BAIL_FLAGS = 3,          /* a floating-point flag numpy would raise on */
    LTE_BAIL_DGESV = 4,          /* the divided difference's solve: singular */
    LTE_BAIL_LTE = 5,            /* the estimate not finite */
    LTE_BAIL_TOLERANCE = 6,      /* a tolerance not positive and finite */
    LTE_BAIL_FOREIGN = 7,        /* the sparse solve: a nonzero off the pattern */
    LTE_BAIL_KLU = 8,            /* the sparse solve: KLU's refactor or solve failed */
    LTE_BAIL_RESIDUAL = 9        /* the sparse solve: the refactor's residual too large */
};
/* `lu_mode`: J^-1 Eg by the matrix J (NONE), or by factors in hand (the early
   abort's): dgetrs on dgesv's LU (numpy's solve of the same matrix, bit for
   bit), on dgetrf's (SciPy's lu_solve), or klu_solve on a numeric */
enum lte_lu {
    LTE_LU_NONE = 0,
    LTE_LU_GETRS64 = 1,
    LTE_LU_GETRS32 = 2,
    LTE_LU_KLU = 3
};
/* `formula`, the estimate (the integrator's `compute_lte`): `coef` the
   glue's, in the integrator's own scalar arithmetic */
enum lte_formula {
    LTE_FORMULA_DD3 = 0,         /* gear, trapezoid: coef * the third divided
                                    difference of the charge (q, q1..q3) */
    LTE_FORMULA_EULER = 1,       /* Euler: coef * ((q - q1) / h1 - iq1) */
    LTE_FORMULA_STAGE = 2        /* the stage family's judgement
                                    (`_StageSteps.normalised`): the estimate
                                    given in `lte` (n, +0.0 at iref), its own
                                    reference -- the running maximum over
                                    accepted points (`xl`), `out`, and this
                                    judgement's against `xc` -- the tolerance
                                    with trtol 1.0, the mask multiplied in,
                                    then over the kept unknowns the RMS (`err`)
                                    and the largest (`worst`); `b` the squares.
                                    Only h1, reltol, trtol, abstol, xc, xl,
                                    lte, run, abst, mask, charge read */
};
/* `relref`, the reference the tolerance scales (Transient's `relref`) */
enum lte_relref {
    LTE_RELREF_POINTLOCAL = 0,   /* this point's own |x| */
    LTE_RELREF_ALLLOCAL = 1,     /* each unknown's running maximum */
    LTE_RELREF_SIGGLOBAL = 2     /* each unit group's running maximum (any other) */
};
