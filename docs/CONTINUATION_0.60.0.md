# v0.60.0 — Studentized joint wild-cluster bootstrap and durable joint confidence regions

This release extends the **joint linear restriction** interfaces for zero-inflated Poisson
(ZIP), zero-inflated NB2 (ZINB), hurdle Poisson and hurdle NB2, including hurdle
models whose zero process uses censored NB2. The implementation is in
`src/count_restricted.f90` with public type-bound wrappers in
`zero_inflated.f90` and `hurdle.f90`.

## New interfaces

```fortran
! Fit must have cov_type='cluster' and one-way integer group identifiers.
boot = fit%joint_restricted_wild_bootstrap(R, r, &
    statistic='studentized', n_reps=999, seed=2473)

boot = fit%joint_restricted_wild_bootstrap(R, r, &
    statistic='studentized', n_reps=199, seed=2473, &
    checkpoint_file='joint_boot', checkpoint_every=25)

! Run again in another process, with the same data, model and settings:
boot = fit%joint_restricted_wild_bootstrap(R, r, &
    statistic='studentized', n_reps=999, seed=2473, &
    checkpoint_file='joint_boot', resume_checkpoint=.true., checkpoint_every=25)

region = fit%joint_wild_confidence_region(R, candidate_targets, &
    statistic='studentized', n_reps=999, seed=2473, &
    checkpoint_file='joint_region', resume_checkpoint=.true.)
```

- `R` is a real `(q,p)` full-row-rank restriction matrix; `r` is a real `(q)`
  vector of null targets; `candidate_targets` is real `(q,m)` with null vectors
  in **columns**. Parameter order is that of `fit%params`.
- `statistic` is `fixed` (the original v0.59.0 default) or `studentized`.
  Invalid strings return a nonzero status; existing calls remain unchanged.
- `checkpoint_file` is a file prefix. Two alternating files `<prefix>.0` and
  `<prefix>.1` store the state of a single null test. For an inverted region,
  each candidate uses `<prefix>.joint_000001.0`, etc. A resumed region is tied
  to the **entire originally provided candidate matrix**, not just each target.
- `checkpoint_every` specifies attempts between durable saves (default 25).
  `resume_checkpoint=.true.` recovers an existing valid state and permits
  **increasing** `n_reps`, but not decreasing it. All other model and optimizer
  options must agree with those used to create the checkpoint.

The `count_joint_wild_results` type now provides `statistic`,
`checkpoint_loaded`, `checkpoint_written`, and `n_reused_reps` in addition to
its existing statistics and failure counts. `count_joint_region_results` adds
`n_reused_reps(:)` and `n_reused_total`.

## Studentized Wald statistic

For the observed fit, the Wald statistic remains

```
W = (R theta_hat - r)' [R V_hat R']^{-1} (R theta_hat - r).
```

For **each successful cluster-weighted nonlinear bootstrap refit**, the
studentized method numerically differentiates the weighted *analytic* score,
constructs the refitted observed information, and computes a new cluster
sandwich covariance. Writing `B_b = J_b^{-1}` for the inverse weighted
information and `s_g,b` for the sum of weighted individual scores in original
cluster `g`, let `c_g,b = s_g,b - average_g(s_g,b)`. Then

```
V_b = [G/(G-1)] [(n-1)/(n-p)] B_b (sum_g c_g,b c_g,b') B_b'
W_b = (R theta_b - r)' [R V_b R']^{-1} (R theta_b - r).
```

Here `G` is the original number of clusters, `n` is the original observation
count, and `p` is the fitted number of parameters. Centering the cluster scores
is important because the null-score linear correction in the reweighted
likelihood generally leaves a nonzero **raw** score sum. The formula uses the
same CR1 convention as the preexisting scalar studentized bootstrap.

The option `statistic='fixed'` retains the original v0.59.0 method, using
`V_hat` in every bootstrap quadratic. Neither version resamples count
observations; the bootstrap uses nonnegative 0/2 cluster-level likelihood
weights and null-score correction. The studentized option is *not* a guarantee
of valid inference with few clusters; singular or indefinite refitted
information and covariance matrices cause a failed draw, not a manufactured
statistic. The p-value remains `(1 + number of successful draws W_b >= W) /
(1 + number of successful draws)`. The existing >=90% success rule applies.
A p-value after any failures is conditional on those successful draws.

## Restart integrity and limitations

- Checkpoints store all attempted joint Wald draws, including failed draws
  as NaN, the constrained estimate, its log likelihood, the RNG state,
  generation, and model/configuration descriptors.
- A CRC-64-protected pair of alternating files protects against an incomplete
  most recent write. Recovery selects the newest valid matching slot.
  This checksum detects accidental corruption; it is **not** a security feature.
- Resumption validates exact original internal estimates and covariance,
  response, model design/context, group IDs, restriction matrix, target,
  seed, optimizer iterations and tolerance, confidence level, and statistic.
- Files use compiler-native binary stream representation and are intended
  for reuse with compatible builds, not as a portable interchange format.
- Joint checkpointing operates on *per-null* tests. An inverted region retains
  its supplied candidate grid (no new adaptive geometry or certified
  simultaneous error budgeting is claimed). If a previous run ended partway
  through the candidate matrix, existing tested candidates may be resumed
  while later candidates start afresh.
- The joint wild bootstrap supports **one-way** cluster fits and linear
  constraints on regression coefficients. Wild-bootstrap constraints on
  internally log-transformed NB2 dispersion parameters remain unsupported;
  the standalone asymptotic joint Wald method may test such parameters.
- More than a small number of bootstrap replications is necessary for
  publication-quality p-values or confidence-region inversion.

## Numerical checks

The new `test/test_count_joint_resume.f90` and
`tools/verify_count_joint_resume_gfortran.sh` exercise:

1. Joint `q=2` ZIP studentized refitting, finite statistics, and replay.
2. A `q=1` equivalence against the existing scalar bootstrap-t method:
   `W_b = t_b**2`, using the independently implemented scalar covariance.
3. A 19-draw checkpoint resumed to 39 draws **across separate executions**:
   identical statistics, p-value, and failure counts compared with an
   uninterrupted 39-draw execution.
4. Corruption of the newer checkpoint generation, followed by exact recovery
   of 30 intact draws and regeneration of the last nine.
5. Changed-seed and changed-grid rejection.
6. Resuming the same two-candidate joint confidence region from 19 to
   39 draws each, reusing 38 candidate-specific attempts.

`test/test_count_joint.f90` additionally checks studentized joint bootstraps
for ZINB-2 and both default-zero-process hurdle count models, retaining the
original fixed-covariance tests.

On the frozen 240-observation ZIP example with 23 clusters, the new demo
produced:

| Quantity | Initial run | Resumed run |
| --- | ---: | ---: |
| Requested studentized draws | 19 | 39 |
| Successful refits | 19 | 38 |
| Previously attempted draws reused | 0 | 19 |
| Studentized bootstrap p-value | 0.600000 | 0.538462 |
| Per-candidate region draws reused (2 candidates) | 0 | 38 |

These 19/39-draw results serve only as deterministic smoke checks, not as
high-precision inferential estimates.

## Run

```bash
cd statsmodels-fortran-portable
bash tools/verify_count_joint_resume_gfortran.sh
bash tools/verify_count_joint_gfortran.sh
fpm test
fpm run --example count_joint_studentized_checkpoint -- init
fpm run --example count_joint_studentized_checkpoint -- resume
```

For the BLAS/LAPACK variant, use `cd statsmodels-fortran` and the same
verification commands. The GNU Fortran verification scripts do not require
FPM; BLAS/LAPACK system libraries are needed in that variant. FPM itself was
not available during this development.

## Suggested next development

Extend the joint confidence region to an **adaptive multivariate candidate
search with simultaneous Monte Carlo error control**. Keep covariance
studentization and checkpointing opt-in; evaluate methods for few-cluster
inference carefully before using them for empirical conclusions.
