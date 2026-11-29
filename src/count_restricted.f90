! SPDX-License-Identifier: MIT
! Null-imposed nonlinear wild-gradient bootstrap for independently fitted count models.
module statsmodels_count_restricted
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_incomplete_gamma, only: gammaincc
    use scifort_incomplete_beta, only: betainc
    implicit none
    private
    integer, parameter :: dp=real64
    public :: count_restricted_wild_results, count_restricted_wild_refit
    public :: count_bootstrap_confidence_set, count_invert_restricted_wild
    public :: count_parametric_lr_results, count_parametric_lr_refit, count_simulate_model
    public :: count_invert_parametric_lr, count_mc_sequential_bounds, count_mc_alpha_spend
    public :: count_joint_wald_results, count_joint_wild_results, count_joint_region_results
    public :: count_joint_wald_test, count_joint_wild_refit, count_joint_invert_wild

    type :: count_joint_wald_results
        !! Joint H0: R*theta=r, with parameter-scale covariance.
        integer :: n_restrictions=0             !! q, number of linear hypotheses
        integer :: denominator_df=0              !! approximate cluster F denominator df (0 means chi-square)
        real(dp) :: wald=0.0_dp                  !! quadratic Wald statistic, q*F
        real(dp) :: fvalue=0.0_dp                !! Wald / q
        real(dp) :: pvalue=1.0_dp                !! F(q,G-1) approximation if clustered; else chi-square
        real(dp) :: pvalue_chisq=1.0_dp          !! chi-square(q) upper-tail probability regardless of cov_type
        real(dp), allocatable :: contrasts(:)     !! R*estimate-r, length q
        real(dp), allocatable :: contrast_cov(:,:) !! R * covariance * R^T, q by q
        integer :: status=1                      !! 0 success
        character(len=160) :: message='Not calculated' !! diagnostics
    end type count_joint_wald_results

    type :: count_joint_wild_results
        !! Cluster-weighted nonlinear null refits: fixed-information or studentized.
        type(count_joint_wald_results) :: asymptotic !! original Wald reference result
        real(dp) :: observed_wald=0.0_dp          !! original W, computed with unrestricted covariance
        real(dp) :: restricted_llf=0.0_dp          !! observed loglike at H0 constrained MLE
        real(dp) :: restricted_gradient_inf=0.0_dp !! projected score infinity norm
        real(dp) :: pvalue=1.0_dp                !! plus-one calibrated bootstrap p-value
        real(dp) :: critical_value=0.0_dp       !! empirical W* quantile at confidence_level
        real(dp) :: confidence_level=0.95_dp    !! confidence-region nominal coverage
        real(dp), allocatable :: restricted_params(:) !! constrained MLE, INTERNAL scale
        real(dp), allocatable :: bootstrap_wald(:) !! successful W* draws; refitted covariance if studentized
        character(len=12) :: statistic='fixed'     !! fixed (default) or studentized
        logical :: checkpoint_loaded=.false.     !! validated saved state reused
        logical :: checkpoint_written=.false.    !! updated two-slot checkpoint committed
        integer :: n_reused_reps=0                !! attempted draws recovered on resume
        logical :: null_accepted=.false.        !! true if pvalue > 1-confidence_level
        integer :: n_reps=0, n_success=0, n_failed=0, n_groups=0
        integer :: status=1
        character(len=160) :: message='Not calculated'
    end type count_joint_wild_results

    type :: count_joint_region_results
        !! Confidence-region membership for explicitly supplied null vectors.
        real(dp), allocatable :: targets(:,:)    !! q by m proposed null vectors
        real(dp), allocatable :: pvalues(:)      !! m bootstrap p-values; NaN on failures
        logical, allocatable :: accepted(:)      !! m accepted candidate nulls
        integer, allocatable :: test_status(:)   !! m test statuses
        integer, allocatable :: n_failed(:)      !! m failed nonlinear refits
        real(dp) :: confidence_level=0.95_dp
        integer :: n_evaluated=0, status=1
        integer :: n_reused_total=0          !! attempted bootstrap draws reused across candidates
        integer, allocatable :: n_reused_reps(:) !! reused draws per candidate
        ! The fields below are populated in adaptive Monte Carlo mode only.
        real(dp), allocatable :: mc_lower(:)       !! anytime CS bound on ideal bootstrap exceedance probability
        real(dp), allocatable :: mc_upper(:)       !! upper CS bound, treating failed refits as unknown outcomes
        real(dp), allocatable :: mc_risk(:)        !! allocated MC error rate at each evaluated null
        logical, allocatable :: certified_accept(:) !! CS entirely above the null-test alpha
        logical, allocatable :: certified_reject(:) !! CS entirely below alpha
        logical, allocatable :: provisional_accepted(:) !! plus-one p-value classification, not certified
        integer, allocatable :: n_attempted(:)    !! attempted wild draws, including failures
        integer, allocatable :: n_extreme(:)      !! successful draws with W* >= observed W
        integer, allocatable :: edges(:,:)        !! (2,E) remaining user-defined candidate-graph edges
        integer :: n_refinements=0                !! adaptively inserted edge midpoints
        integer :: n_total_attempted=0           !! aggregate draws on all evaluated nulls
        integer :: n_certified=0                  !! certified decisions across evaluated nulls
        integer :: n_uncertain=0                  !! decisions not certified by the CS
        integer :: n_budget_skipped=0            !! potential edge insertions blocked by shared budget
        logical :: simultaneous_control=.false. !! familywise MC risk spending over evaluation order
        logical :: global_budget_exhausted=.false. !! shared cap prevents additional draws
        logical :: checkpoint_loaded=.false.    !! validated adaptive scheduler loaded from disk
        logical :: checkpoint_written=.false.   !! new durable generation committed
        integer :: n_checkpoint_reused=0        !! attempted refits restored at entry (not recomputed)
        integer :: checkpoint_generation=0      !! current durable snapshot generation
        character(len=160) :: message='Not calculated'
    end type count_joint_region_results

    type :: count_restricted_wild_results
        !! One-coefficient null test with nonlinear refits of cluster-weighted likelihoods.
        real(dp) :: estimate=0.0_dp            !! unrestricted coefficient on reported scale
        real(dp) :: null_value=0.0_dp          !! hypothesized reported-scale coefficient
        real(dp) :: observed_deviation=0.0_dp  !! absolute difference of estimate from null
        real(dp) :: pvalue=1.0_dp              !! bootstrap two-sided null-test p value
        real(dp) :: critical_deviation=0.0_dp  !! null absolute-score or coefficient quantile (see statistic)
        real(dp) :: bootstrap_sd=0.0_dp        !! SD of bootstrap scores, or coefficients for coefficient mode
        real(dp) :: restricted_llf=0.0_dp      !! true log likelihood at constrained MLE
        real(dp) :: confidence_level=0.95_dp  !! empirical critical deviation coverage
        real(dp), allocatable :: restricted_params(:) !! restricted estimates, reported scale
        real(dp), allocatable :: bootstrap_params(:)  !! coefficient draws when statistic='coefficient'
        real(dp), allocatable :: bootstrap_scores(:)  !! null-centered profile-score draws for statistic='score'
        real(dp) :: observed_score=0.0_dp       !! restricted-model raw score of tested coefficient
        real(dp) :: observed_se=0.0_dp          !! reported-scale original cluster SE, studentized mode only
        real(dp) :: observed_t=0.0_dp           !! signed original t statistic, studentized mode only
        real(dp), allocatable :: bootstrap_se(:) !! refitted weighted cluster SE for successful studentized draws
        real(dp), allocatable :: bootstrap_t(:)  !! studentized centered-null coefficient draws
        character(len=12) :: statistic='score' !! score, coefficient, or studentized (experimental)
        integer :: parameter_index=0          !! 1-based index in fit%params
        integer :: n_groups=0                 !! distinct independent clusters
        integer :: n_reps=0                   !! requested multiplier draws
        integer :: n_success=0                !! successful weighted-likelihood refits
        integer :: n_failed=0                 !! failed nonlinear refits
        integer :: status=1                   !! 0 success, otherwise diagnostics in message
        logical :: checkpoint_loaded=.false. !! prior successful draws reused from disk
        logical :: checkpoint_written=.false. !! a new checkpoint generation was committed
        integer :: n_reused_reps=0 !! attempted draws recovered on entry
        character(len=160) :: message='Not calculated'
    end type count_restricted_wild_results

    type :: count_bootstrap_confidence_set
        !! Grid-based inversion of a nonlinear null-constrained bootstrap test.
        !! Boundary brackets are determined on the supplied grid, NOT exact roots.
        real(dp), allocatable :: null_grid(:)          !! strictly increasing hypothesized values, reported scale
        real(dp), allocatable :: pvalues(:)            !! bootstrap p-values, NaN where refits failed
        logical, allocatable :: accepted(:)            !! p >= 1 - confidence_level at successful grid points
        integer, allocatable :: test_status(:)         !! individual null-test status; zero means success
        integer, allocatable :: n_success(:)           !! successful bootstrap draws at each grid point
        real(dp), allocatable :: grid_lower(:)         !! first accepted grid point in each component
        real(dp), allocatable :: grid_upper(:)         !! last accepted grid point in each component
        real(dp), allocatable :: lower_bracket(:,:)    !! (component,2) rejected/accepted left bracket
        real(dp), allocatable :: upper_bracket(:,:)    !! (component,2) accepted/rejected right bracket
        real(dp), allocatable :: interval_lower(:)    !! midpoint of left bracket; NaN if unbracketed
        real(dp), allocatable :: interval_upper(:)    !! midpoint of right bracket; NaN if unbracketed
        logical, allocatable :: lower_unbracketed(:)   !! accepted component touches left edge
        logical, allocatable :: upper_unbracketed(:)   !! accepted component touches right edge
        real(dp) :: confidence_level=0.95_dp           !! test-inversion nominal coverage
        integer :: n_components=0                     !! disjoint runs of accepted grid points
        integer :: n_failed_tests=0                   !! tests that did not return valid p-values
        integer :: n_evaluated=0                      !! initial plus refinement null tests
        integer :: n_refinements=0                    !! number of inserted bisection nulls
        real(dp) :: boundary_tol=0.0_dp              !! target bracket width; zero means no refinement
        logical :: resolution_met=.false.            !! every finite boundary bracket meets requested width
        integer :: status=1                           !! 0 bracketed, single component; 2 warnings; 3 incomplete
        character(len=160) :: message='Not calculated' !! important limits and failure reasons
        ! These diagnostic arrays are allocated by parametric LR inversion only.
        real(dp), allocatable :: mc_standard_error(:) !! estimated binomial simulation SE of corrected p
        real(dp), allocatable :: mc_ci_lower(:)      !! 95% Wilson interval for underlying null tail probability
        real(dp), allocatable :: mc_ci_upper(:)      !! 95% Wilson interval for underlying null tail probability
        logical, allocatable :: decision_uncertain(:) !! MC interval spans alpha=1-confidence_level
        integer, allocatable :: n_extreme(:)        !! simulated LR >= observed LR
        integer, allocatable :: n_failed_reps(:)    !! simulated sample refit failures for each null
        integer :: n_mc_uncertain=0                 !! valid grid tests with ambiguous MC decision
        ! Sequential simulations diagnostics, used only with adaptive_reps=.true.
        logical :: adaptive_replications=.false.    !! allocate extra samples at uncertain nulls
        integer :: initial_reps=0                  !! baseline simulations at each null
        integer :: max_reps=0                      !! cap on attempted samples per null
        integer :: batch_reps=0                    !! increment of attempted samples per check
        integer :: n_total_simulations=0          !! total attempted simulations over all nulls
        integer :: n_extra_simulations=0          !! simulations beyond baseline per null
        integer :: n_budget_exhausted=0           !! MC-uncertain nulls reaching their cap
        integer, allocatable :: n_reps_used(:)     !! attempted simulations per evaluated null
        real(dp), allocatable :: mc_seq_ci_lower(:) !! anytime-valid MC lower bound at mc_error_rate
        real(dp), allocatable :: mc_seq_ci_upper(:) !! anytime-valid MC upper bound at mc_error_rate
        character(len=16) :: mc_sequence='none'     !! 'beta_mixture', 'hoeffding', or 'none'
        real(dp) :: mc_error_rate=0.05_dp          !! pointwise or simultaneous total MC error budget
        character(len=16) :: mc_control='pointwise' !! 'pointwise' (default) or 'simultaneous'
        integer, allocatable :: mc_evaluation_order(:) !! allocation order, stable across grid insertions
        integer, allocatable :: mc_stream_seed(:) !! per-null bootstrap PRNG seed for reproducibility
        real(dp), allocatable :: mc_null_error_rate(:) !! risk assigned to each evaluated null
        integer :: n_mc_resolved=0             !! successful nulls whose MC decisions exclude alpha
        logical, allocatable :: mc_certified_accept(:) !! lower CS bound > test alpha (MC-certified accept)
        logical, allocatable :: mc_certified_reject(:) !! upper CS bound < test alpha (MC-certified reject)
        logical :: certification_aware=.false.    !! use only certified decisions to form CI components/brackets
        logical, allocatable :: provisional_accepted(:) !! unverified p-value classification in aware mode
        integer :: n_priority_batches=0         !! extra cached batches targeted at uncertain boundary nulls
        integer :: n_blocked_refinements=0      !! provisional edges not eligible for certified midpoint insertion
        integer :: n_blocked_boundaries=0       !! reported component edges without certified rejection neighbor
        integer :: n_certified_boundaries=0     !! two-sided finite certified rejection/acceptance brackets
        logical :: global_rep_budget=.false.    !! shared cap on attempted synthetic datasets across nulls
        integer :: max_total_reps=0             !! shared cap; zero when disabled
        integer :: total_reps_remaining=0       !! unused attempted-simulation budget on return
        integer :: n_budget_skipped_refinements=0 !! candidate midpoints skipped when pilot budget unavailable
        logical :: global_budget_exhausted=.false. !! true if the shared simulation cap was reached
        character(len=16) :: test_method='wild'    !! 'wild' or 'parametric_lr'
        logical :: checkpoint_loaded=.false.       !! validated grid-state checkpoint was reused
        logical :: checkpoint_written=.false.      !! latest grid state was persisted
        integer :: n_reused_simulations=0           !! saved simulation attempts before this invocation
    end type count_bootstrap_confidence_set

    type :: count_parametric_lr_results
        !! Parametric LR test calibrated using simulated count outcomes under H0.
        real(dp) :: estimate=0.0_dp             !! unrestricted point estimate (reported scale)
        real(dp) :: null_value=0.0_dp           !! tested null (reported scale)
        real(dp) :: observed_lr=0.0_dp          !! 2*(unrestricted - restricted observed loglike)
        real(dp) :: restricted_llf=0.0_dp       !! loglike for observed constrained model
        real(dp) :: unrestricted_llf=0.0_dp     !! original unrestricted observed loglike
        real(dp) :: pvalue=1.0_dp               !! MC p-value with +1 correction
        real(dp) :: critical_value=0.0_dp       !! percentile of null simulated LR
        real(dp) :: confidence_level=0.95_dp    !! percentile level
        real(dp), allocatable :: restricted_params(:) !! null-constrained MLE, on reported scale for tested alpha
        real(dp), allocatable :: bootstrap_lr(:) !! LR statistics for successful synthetic outcomes
        integer :: parameter_index=0            !! 1-based parameter position
        integer :: n_reps=0                    !! requested synthetic samples
        integer :: n_success=0                 !! samples yielding both valid constrained and full refits
        integer :: n_failed=0                  !! samples with invalid generation or refitting
        integer :: n_extreme=0                 !! successful synthetic LR values >= observed statistic
        real(dp) :: mc_standard_error=0.0_dp  !! Jeffreys-smoothed binomial MC SE (nonzero at endpoints)
        real(dp) :: mc_ci_lower=0.0_dp         !! 95% Wilson interval on underlying LR-tail probability
        real(dp) :: mc_ci_upper=1.0_dp         !! 95% Wilson interval on underlying LR-tail probability
        logical :: decision_stable=.false.    !! Wilson interval entirely above/below significance cutoff
        real(dp) :: pvalue_resolution=1.0_dp  !! minimum positive p-value given successful draws
        integer :: n_reused_reps=0             !! prior simulated draws reused from a persistent checkpoint
        logical :: checkpoint_loaded=.false.   !! true if an existing checkpoint was validated and read
        logical :: checkpoint_written=.false.  !! true if an updated checkpoint was saved
        integer :: status=1                    !! 0 valid inference, otherwise message
        character(len=160) :: message='Not calculated' !! failure/reliability reason
    end type count_parametric_lr_results


    type :: count_joint_checkpoint_state
        !! Attempt-indexed joint refits retain failed draws and Park-Miller state.
        integer :: generation=0, n_attempted=0, rng_state=0
        real(dp) :: restricted_llf=0.0_dp
        real(dp), allocatable :: theta0(:)    !! restricted internal coefficients
        real(dp), allocatable :: values(:)    !! joint Wald draws; NaN indicates failure
    end type count_joint_checkpoint_state

    type :: count_joint_region_checkpoint_state
        !! Entire adaptive scheduler, including per-null attempted draws and PRNG states.
        integer :: generation=0, initial_nodes=0, refinements=0, spent=0, skipped=0
        integer :: saved_cap=0
        logical :: budget_exhausted=.false.
        real(dp), allocatable :: nodes(:,:), probs(:), lo(:), hi(:), risk(:)
        integer, allocatable :: graph(:,:), tried(:), failed(:), extreme(:), status(:), reused(:)
        logical, allocatable :: ca(:), cr(:), provisional(:), visited(:)
        type(count_joint_checkpoint_state), allocatable :: cache(:)
    end type count_joint_region_checkpoint_state

    type :: count_wild_checkpoint_state
        !! Attempt-indexed results preserve failed draws and exact PRNG continuation.
        integer :: generation=0
        integer :: n_attempted=0
        integer :: rng_state=0
        real(dp) :: restricted_llf=0.0_dp
        real(dp) :: observed_score=0.0_dp
        real(dp), allocatable :: theta0(:)
        real(dp), allocatable :: values(:) !! one coefficient/score per attempted draw; NaN on failure
        real(dp), allocatable :: ses(:)    !! refitted SE for studentized draws; NaN otherwise
    end type count_wild_checkpoint_state

    type :: count_parametric_lr_state
        !! Internal continuation cache for one fixed null hypothesis.
        !! Increasing the budget preserves earlier simulation draws.
        logical :: initialized=.false.
        logical :: exp_scale=.false.
        integer :: parameter_index=0
        integer :: initial_seed=0
        integer :: rng_state=0
        integer :: n_attempted=0
        integer :: n_success=0
        integer :: generation=0                !! monotonically increasing two-slot checkpoint generation
        real(dp), allocatable :: attempt_lr(:) !! one LR per attempted draw; NaN denotes failed refit
        real(dp) :: null_internal=0.0_dp
        real(dp) :: observed_lr=0.0_dp
        real(dp) :: restricted_llf=0.0_dp
        real(dp) :: unrestricted_llf=0.0_dp
        real(dp), allocatable :: restricted_theta(:)
        real(dp), allocatable :: successful_lr(:)
    end type count_parametric_lr_state


    type :: count_ci_checkpoint_state
        !! Complete adaptive inversion state, persisted together in alternating files.
        integer :: generation=0,phase=1,round_done=0,m=0,eval_serial=0,total_spent=0
        integer :: n_priority_batches=0,n_blocked_refinements=0,n_budget_skipped_refinements=0
        integer :: saved_shared_cap=0
        real(dp), allocatable :: grid(:),pvalues(:),mcse(:),mclo(:),mchi(:),seqlo(:),seqhi(:),risk(:)
        integer, allocatable :: status(:),nsuccess(:),extreme(:),failedrep(:),attempted(:),eval_order(:),seed(:),priority(:)
        logical, allocatable :: accepted(:),ambiguous(:),certaccept(:),certreject(:)
        type(count_parametric_lr_state), allocatable :: state(:)
    end type count_ci_checkpoint_state

    abstract interface
        subroutine count_loglike_callback(theta,ll,score,valid,score_obs,ll_obs)
            import dp
            real(dp), intent(in) :: theta(:)                    !! internal parameter vector
            real(dp), intent(out) :: ll                         !! sample log likelihood
            real(dp), allocatable, intent(out) :: score(:)      !! analytic total score
            logical, intent(out) :: valid                       !! admissible parameter
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! n by p scores
            real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! n log likelihood values
        end subroutine count_loglike_callback
    end interface
    abstract interface
        subroutine count_data_loglike_callback(y,theta,ll,score,valid)
            import dp
            real(dp), intent(in) :: y(:)                    !! observed or simulated count responses
            real(dp), intent(in) :: theta(:)                !! internal-scale parameters
            real(dp), intent(out) :: ll                     !! sample log likelihood
            real(dp), allocatable, intent(out) :: score(:)  !! full analytic score
            logical, intent(out) :: valid                   !! finite admissible objective and score
        end subroutine count_data_loglike_callback
        subroutine count_data_simulate_callback(theta,rng,y,valid)
            import dp
            real(dp), intent(in) :: theta(:)                !! null-constrained internal parameters
            integer, intent(inout) :: rng                   !! independently updated deterministic RNG state
            real(dp), allocatable, intent(out) :: y(:)      !! synthetic nonnegative integer count sample
            logical, intent(out) :: valid                   !! simulation succeeded
        end subroutine count_data_simulate_callback
    end interface
contains
    subroutine invoke_count_data_loglike(callback,y,theta,ll,score,valid)
        !! Module-level explicit interface for a host-associated callback.
        !! Work around gfortran versions which mistakenly diagnose a call to
        !! the host-associated PROCEDURE dummy from an internal subroutine as
        !! an implicit-interface call with -Werror=implicit-interface.
        procedure(count_data_loglike_callback) :: callback !! model likelihood and score
        real(dp), intent(in) :: y(:)                      !! observed/simulated counts
        real(dp), intent(in) :: theta(:)                  !! internal parameters
        real(dp), intent(out) :: ll                      !! log likelihood
        real(dp), allocatable, intent(out) :: score(:)    !! log likelihood gradient
        logical, intent(out) :: valid                   !! finite objective and score
        call callback(y,theta,ll,score,valid)
    end subroutine invoke_count_data_loglike

    function count_restricted_wild_refit(start,index,null_internal,exp_scale,groups,loglike, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,observed_se, &
        checkpoint_file,resume_checkpoint,checkpoint_every,checkpoint_context,checkpoint_y) result(out)
        !! Estimate a restricted null MLE, then refit the likelihood with
        !! observation weights 1+w_g (0 or 2) for Rademacher cluster signs.
        !! In score mode each null-constrained refit supplies a centered
        !! profile-score draw; coefficient mode uses an additional null-score
        !! linear correction and an unrestricted nonlinear refit.
        !! Neither mode simulates new outcomes or constructs a bootstrap-t test.
        real(dp), intent(in) :: start(:)                 !! unrestricted internal-scale coefficients
        integer, intent(in) :: index                   !! restricted parameter, 1-based
        real(dp), intent(in) :: null_internal          !! null value on internal (log-dispersion) scale
        logical, intent(in) :: exp_scale               !! return exp(theta(index)) for dispersion
        integer, intent(in) :: groups(:)               !! one-way cluster IDs, n rows
        procedure(count_loglike_callback) :: loglike   !! fitted count model's analytic loglike/score
        integer, optional, intent(in) :: n_reps        !! Rademacher draws, default 199, minimum 19
        integer, optional, intent(in) :: seed          !! Park-Miller seed, default 20261114
        real(dp), optional, intent(in) :: confidence_level !! critical quantile, default 0.95
        integer, optional, intent(in) :: max_iter      !! BFGS cap per nonlinear refit (default 180)
        real(dp), optional, intent(in) :: tol          !! free-score infinity tolerance, default 1e-5
        character(len=*), optional, intent(in) :: statistic !! score, coefficient, or studentized
        real(dp), optional, intent(in) :: observed_se !! original reported-scale cluster SE; required for studentized
        character(len=*), optional, intent(in) :: checkpoint_file !! two-slot durable wild-refit path
        logical, optional, intent(in) :: resume_checkpoint !! continue prior draws without repeating them
        integer, optional, intent(in) :: checkpoint_every !! attempted draws between writes (default 25)
        real(dp), optional, intent(in) :: checkpoint_context(:) !! model family, designs, offsets
        real(dp), optional, intent(in) :: checkpoint_y(:) !! original responses; validated on restart
        type(count_restricted_wild_results) :: out     !! null-specific bootstrap inference
        real(dp), allocatable :: theta0(:),theta(:),total(:),indiv(:,:),tilt(:), &
            score(:),draws(:),sorted_draws(:),weight_obs(:),weight_group(:),scores_boot(:,:),ll_boot(:), &
            se_draws(:),t_draws(:)
        integer, allocatable :: labels(:)
        integer :: n,p,ng,g,i,b,iterations,rng,limit,nhits,slot,first_new,checkpoint_stride
        integer :: initial_seed
        real(dp) :: level,tolerance,u,gradnorm,ll,obs
        logical :: converged,valid,score_method,studentized,valid_se,checkpoint_ok,do_resume,use_checkpoint
        type(count_wild_checkpoint_state) :: wild_state
        character(len=160) :: checkpoint_message
        real(dp) :: se_value
        p=size(start)
        n=size(groups)
        if (p<2 .or. n<=p .or. index<1 .or. index>p .or. .not. all(ieee_is_finite(start)) .or. &
            .not. ieee_is_finite(null_internal)) then
            out%message='Restricted wild refit: invalid parameter index, dimensions or coefficients'
            return
        end if
        ng=0
        allocate(labels(n))
        do i=1,n
            do g=1,ng
                if (labels(g)==groups(i)) exit
            end do
            if (g>ng) then
                ng=ng+1
                labels(ng)=groups(i)
            end if
        end do
        if (ng<2) then
            out%message='Restricted wild refit: at least two independent clusters required'
            return
        end if
        iterations=199
        if (present(n_reps)) iterations=n_reps
        if (iterations<19) then
            out%message='Restricted wild refit: n_reps must be at least 19'
            return
        end if
        rng=20261114
        if (present(seed)) rng=seed
        if (rng<1 .or. rng>=2147483647) then
            out%message='Restricted wild refit: seed must be in [1,2147483646]'
            return
        end if
        initial_seed=rng
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        if (.not. ieee_is_finite(level) .or. level<=0.0_dp .or. level>=1.0_dp) then
            out%message='Restricted wild refit: confidence_level must be in (0,1)'
            return
        end if
        limit=180
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-5_dp
        if (present(tol)) tolerance=tol
        if (limit<1 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            out%message='Restricted wild refit: max_iter and tol must be positive'
            return
        end if
        score_method=.true.
        studentized=.false.
        if (present(statistic)) then
            select case(statistic)
            case('score')
                score_method=.true.
            case('coefficient')
                score_method=.false.
            case('studentized')
                score_method=.false.
                studentized=.true.
            case default
                out%message="Restricted wild refit: statistic must be score, coefficient or studentized"
                return
            end select
        end if
        if (score_method) then
            out%statistic='score'
        else if (studentized) then
            out%statistic='studentized'
            if (.not. present(observed_se)) then
                out%message='Restricted wild refit: observed_se required for studentized statistic'
                return
            end if
            if (.not. ieee_is_finite(observed_se)) then
                out%message='Restricted wild refit: observed_se is not finite'
                return
            end if
            if (observed_se<=0.0_dp) then
                out%message='Restricted wild refit: observed_se must be positive'
                return
            end if
            out%observed_se=observed_se
        else
            out%statistic='coefficient'
        end if
        out%parameter_index=index
        out%n_groups=ng
        out%n_reps=iterations
        out%confidence_level=level
        out%estimate=start(index)
        if (exp_scale) out%estimate=exp(out%estimate)
        out%null_value=null_internal
        if (exp_scale) out%null_value=exp(null_internal)
        obs=abs(out%estimate-out%null_value)
        out%observed_deviation=obs
        if (studentized) then
            out%observed_t=(out%estimate-out%null_value)/observed_se
            out%observed_deviation=abs(out%observed_t)
        end if
        use_checkpoint=present(checkpoint_file)
        do_resume=.false.
        if (present(resume_checkpoint)) do_resume=resume_checkpoint
        checkpoint_stride=25
        if (present(checkpoint_every)) checkpoint_stride=checkpoint_every
        if (.not.use_checkpoint .and. (present(resume_checkpoint) .or. present(checkpoint_every) .or. &
            present(checkpoint_context) .or. present(checkpoint_y))) then
            out%message='Restricted wild checkpoint: checkpoint_file is required'
            return
        end if
        if (use_checkpoint) then
            if (.not.present(checkpoint_y) .or. .not.present(checkpoint_context)) then
                out%message='Restricted wild checkpoint: original response and model context required'
                return
            end if
            if (len_trim(checkpoint_file)==0 .or. checkpoint_stride<1) then
                out%message='Restricted wild checkpoint: invalid path or checkpoint_every'
                return
            end if
            if (size(checkpoint_y)/=n) then
                out%message='Restricted wild checkpoint: response length mismatch'
                return
            end if
            if (do_resume) then
                call read_wild_checkpoint(checkpoint_file,start,checkpoint_y,checkpoint_context, &
                    groups,index,null_internal,exp_scale,rng,limit,tolerance,level,out%statistic,out%observed_se, &
                    wild_state,checkpoint_ok,checkpoint_message)
                if (.not.checkpoint_ok) then
                    out%message=checkpoint_message
                    return
                end if
                if (wild_state%n_attempted>iterations) then
                    out%message='Restricted wild checkpoint: n_reps cannot decrease on resumption'
                    return
                end if
                out%checkpoint_loaded=.true.
                out%n_reused_reps=wild_state%n_attempted
                rng=wild_state%rng_state
            else
                call reset_lr_checkpoint(checkpoint_file,checkpoint_ok,checkpoint_message)
                if (.not.checkpoint_ok) then
                    out%message=checkpoint_message
                    return
                end if
            end if
        end if
        allocate(tilt(p),draws(iterations),weight_group(ng),weight_obs(n))
        tilt=0.0_dp
        draws=ieee_value(0.0_dp,ieee_quiet_nan)
        if (studentized) then
            allocate(se_draws(iterations),t_draws(iterations))
            se_draws=ieee_value(0.0_dp,ieee_quiet_nan)
        end if
        theta0=start
        theta0(index)=null_internal
        first_new=1
        if (use_checkpoint.and.do_resume) then
            theta0=wild_state%theta0
            draws(:wild_state%n_attempted)=wild_state%values
            if (studentized) se_draws(:wild_state%n_attempted)=wild_state%ses
            first_new=wild_state%n_attempted+1
        else
            call optimize_callback(loglike,theta0,tilt,index,null_internal,limit,tolerance,gradnorm,converged)
            if (.not. converged) then
                out%message='Restricted wild refit: constrained null MLE failed to converge'
                return
            end if
        end if
        call loglike(theta0,ll,total,valid,indiv)
        if (.not. valid) then
            out%message='Restricted wild refit: invalid likelihood at null MLE'
            return
        end if
        if (size(indiv,1)/=n .or. size(indiv,2)/=p .or. .not. all(ieee_is_finite(indiv))) then
            out%message='Restricted wild refit: observation scores have wrong shape or are nonfinite'
            return
        end if
        out%restricted_llf=ll
        out%observed_score=total(index)
        if (score_method) out%observed_deviation=abs(out%observed_score)
        out%restricted_params=theta0
        if (exp_scale) out%restricted_params(index)=exp(theta0(index))
        ! All arrays are indexed by attempted draw, including failures. This
        ! makes a resumed run bit-identical to one uninterrupted execution.
        do b=first_new,iterations
            do g=1,ng
                call next_uniform(rng,u)
                weight_group(g)=merge(0.0_dp,2.0_dp,u<0.5_dp)
            end do
            do i=1,n
                do g=1,ng
                    if (labels(g)==groups(i)) exit
                end do
                weight_obs(i)=weight_group(g)
            end do
            theta=theta0
            if (score_method) then
                tilt=0.0_dp
                call optimize_callback(loglike,theta,tilt,index,null_internal, &
                    limit,tolerance,gradnorm,converged,weight_obs)
                if (converged) then
                    call loglike(theta,ll,score,valid,scores_boot,ll_boot)
                    if (valid) draws(b)=dot_product(weight_obs,scores_boot(:,index))-total(index)
                end if
            else
                tilt=-total
                call optimize_callback(loglike,theta,tilt,0,0.0_dp, &
                    limit,tolerance,gradnorm,converged,weight_obs)
                if (converged) then
                    valid_se=.true.
                    if (studentized) then
                        call refitted_cluster_se(loglike,theta,index,exp_scale,groups,weight_obs, &
                            weight_group,se_value,valid_se)
                    end if
                    if (valid_se) then
                        draws(b)=theta(index)
                        if (exp_scale) draws(b)=exp(draws(b))
                        if (studentized) se_draws(b)=se_value
                    end if
                end if
            end if
            if (use_checkpoint) then
                if (mod(b,checkpoint_stride)==0 .or. b==iterations) then
                    wild_state%n_attempted=b
                    wild_state%rng_state=rng
                    wild_state%theta0=theta0
                    wild_state%restricted_llf=out%restricted_llf
                    wild_state%observed_score=out%observed_score
                    wild_state%values=draws(:b)
                    if (studentized) then
                        wild_state%ses=se_draws(:b)
                    else
                        wild_state%ses=draws(:b)*0.0_dp
                    end if
                    call write_wild_checkpoint(checkpoint_file,start,checkpoint_y,checkpoint_context, &
                        groups,index,null_internal,exp_scale, &
                        initial_seed,limit,tolerance,level,out%statistic, &
                        out%observed_se,wild_state,checkpoint_ok,checkpoint_message)
                    if (.not.checkpoint_ok) then
                        out%message=checkpoint_message
                        return
                    end if
                    out%checkpoint_written=.true.
                end if
            end if
        end do
        out%n_success=count(ieee_is_finite(draws))
        if (out%n_success>0) then
            if (studentized) then
                t_draws(:out%n_success)=pack((draws-out%null_value)/se_draws,ieee_is_finite(draws))
                se_draws=pack(se_draws,ieee_is_finite(draws))
            end if
            draws=pack(draws,ieee_is_finite(draws))
        end if
        out%n_failed=iterations-out%n_success
        if (out%n_success<max(10,ceiling(0.90_dp*real(iterations,dp)))) then
            out%message='Restricted wild refit: too many failed nonlinear bootstrap fits'
            return
        end if
        if (score_method) then
            out%bootstrap_scores=draws(:out%n_success)
            sorted_draws=abs(out%bootstrap_scores)
        else
            out%bootstrap_params=draws(:out%n_success)
            if (studentized) then
                out%bootstrap_se=se_draws(:out%n_success)
                out%bootstrap_t=t_draws(:out%n_success)
                sorted_draws=abs(out%bootstrap_t)
            else
                sorted_draws=abs(out%bootstrap_params-out%null_value)
            end if
        end if
        out%bootstrap_sd=0.0_dp
        if (studentized) then
            if (out%n_success>1) out%bootstrap_sd=sqrt(sum((t_draws(:out%n_success) &
                -sum(t_draws(:out%n_success))/real(out%n_success,dp))**2)/real(out%n_success-1,dp))
        else
            if (out%n_success>1) out%bootstrap_sd=sqrt(sum((draws(:out%n_success) &
                -sum(draws(:out%n_success))/real(out%n_success,dp))**2)/real(out%n_success-1,dp))
        end if
        nhits=count(sorted_draws>=out%observed_deviation)
        out%pvalue=real(nhits+1,dp)/real(out%n_success+1,dp)
        call sort_ascending(sorted_draws)
        slot=max(1,min(out%n_success,ceiling(level*real(out%n_success+1,dp))))
        out%critical_deviation=sorted_draws(slot)
        out%status=0
        if (out%n_failed>0) then
            out%message='OK (some nonlinear refits failed; p value conditions on successful draws)'
        else
            out%message='OK (null-imposed, cluster-weighted nonlinear refit bootstrap)'
        end if
    end function count_restricted_wild_refit

    function count_invert_restricted_wild(start,index,exp_scale,groups,loglike,null_grid, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,observed_se,boundary_tol,max_refinements, &
        checkpoint_file,resume_checkpoint,checkpoint_context,checkpoint_y,checkpoint_every) result(out)
        !! Invert repeated cluster-weighted null tests on the CALLER'S grid.
        !! Common random numbers (same seed) facilitate reproducible comparisons.
        !! Returned brackets, not the midpoints, describe precision of CI limits.
        real(dp), intent(in) :: start(:)       !! unrestricted internal-scale fit
        integer, intent(in) :: index          !! parameter index, 1-based
        logical, intent(in) :: exp_scale      !! tested parameter is exponentiated NB2 alpha
        integer, intent(in) :: groups(:)      !! one-way integer cluster IDs
        procedure(count_loglike_callback) :: loglike !! model likelihood callback
        real(dp), intent(in) :: null_grid(:)  !! tested values, strictly increasing, reported scale
        integer, optional, intent(in) :: n_reps !! refits for EACH grid point
        integer, optional, intent(in) :: seed   !! same random signs at each grid point
        real(dp), optional, intent(in) :: confidence_level !! 1-alpha, default 0.95
        integer, optional, intent(in) :: max_iter !! optimizer cap per refit
        real(dp), optional, intent(in) :: tol   !! optimizer free gradient tolerance
        character(len=*), optional, intent(in) :: statistic !! score/coefficient/studentized
        real(dp), optional, intent(in) :: observed_se !! required for studentized
        real(dp), optional, intent(in) :: boundary_tol !! positive target width on reported parameter scale
        integer, optional, intent(in) :: max_refinements !! max bisection rounds, default 8 if tolerance provided
        character(len=*), optional, intent(in) :: checkpoint_file !! cache prefix for all evaluated nulls
        logical, optional, intent(in) :: resume_checkpoint !! rebuild grid from cached per-null results
        real(dp), optional, intent(in) :: checkpoint_context(:) !! source model/design context
        real(dp), optional, intent(in) :: checkpoint_y(:) !! original count response for restart validation
        integer, optional, intent(in) :: checkpoint_every !! draws between saved batches
        type(count_bootstrap_confidence_set) :: out !! inverted null-test confidence set
        type(count_restricted_wild_results) :: test_result
        integer :: i,n,k,left,right,components,failed,m,capacity,rounds,round_i,added
        integer, allocatable :: work_status(:),work_nsuccess(:)
        real(dp), allocatable :: work_grid(:),work_pvalues(:)
        logical, allocatable :: work_accepted(:)
        real(dp) :: target,level,nan_value,width_target,midpoint
        logical :: use_checkpoint,do_resume,has0,has1,checkpoint_problem,point_resume
        real(dp), allocatable :: full_context(:)
        character(len=16) :: point_id
        character(len=:), allocatable :: point_path
        character(len=160) :: checkpoint_problem_message
        n=size(null_grid)
        if (n<3 .or. index<1 .or. index>size(start)) then
            out%message='Confidence set: supply >=3 grid points and a valid parameter index'
            return
        end if
        if (.not. all(ieee_is_finite(null_grid))) then
            out%message='Confidence set: null_grid must be finite'
            return
        end if
        if (any(null_grid(2:n)<=null_grid(1:n-1))) then
            out%message='Confidence set: null_grid must be strictly increasing'
            return
        end if
        if (exp_scale) then
            if (any(null_grid<=0.0_dp)) then
                out%message='Confidence set: NB2 dispersion grid must be positive'
                return
            end if
        end if
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        if (.not. ieee_is_finite(level) .or. level<=0.0_dp .or. level>=1.0_dp) then
            out%message='Confidence set: confidence_level must be in (0,1)'
            return
        end if
        out%confidence_level=level
        width_target=0.0_dp
        rounds=0
        if (present(boundary_tol)) then
            width_target=boundary_tol
            if (.not. ieee_is_finite(width_target) .or. width_target<=0.0_dp) then
                out%message='Confidence set: boundary_tol must be finite and positive'
                return
            end if
            rounds=8
        end if
        if (present(max_refinements)) then
            rounds=max_refinements
            if (rounds<0 .or. rounds>30) then
                out%message='Confidence set: max_refinements must be in [0,30]'
                return
            end if
            if (rounds>0 .and. width_target==0.0_dp) then
                out%message='Confidence set: boundary_tol required for positive max_refinements'
                return
            end if
        end if
        use_checkpoint=present(checkpoint_file)
        do_resume=.false.
        if (present(resume_checkpoint)) do_resume=resume_checkpoint
        checkpoint_problem=.false.
        checkpoint_problem_message=''
        if (.not.use_checkpoint .and. (present(resume_checkpoint) .or. present(checkpoint_context) .or. &
            present(checkpoint_y) .or. present(checkpoint_every))) then
            out%message='Restricted wild CI: checkpoint_file required for restart options'
            return
        end if
        if (use_checkpoint) then
            if (.not.present(checkpoint_context) .or. .not.present(checkpoint_y)) then
                out%message='Restricted wild CI: original response and model context are required'
                return
            end if
            if (len_trim(checkpoint_file)==0) then
                out%message='Restricted wild CI: checkpoint path is empty'
                return
            end if
            ! All per-null files share this fingerprint of the ORIGINAL grid,
            ! refinement settings and fitted model, preventing mixed runs.
            full_context=[checkpoint_context,real(n,dp),null_grid,width_target,real(rounds,dp)]
            if (do_resume) then
                write(point_id,'(Z16.16)') transfer(null_grid(1),0_int64)
                point_path=trim(checkpoint_file)//'.wild_'//point_id
                inquire(file=point_path//'.0',exist=has0)
                inquire(file=point_path//'.1',exist=has1)
                if (.not.(has0.or.has1)) then
                    out%message='Restricted wild CI: initial checkpoint is absent; cannot resume'
                    return
                end if
            end if
        end if
        nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
        capacity=n+rounds*(n-1)
        allocate(work_grid(capacity),work_pvalues(capacity),work_accepted(capacity), &
            work_status(capacity),work_nsuccess(capacity))
        m=n
        work_grid(:m)=null_grid
        work_pvalues=nan_value
        work_accepted=.false.
        work_status=1
        work_nsuccess=0
        do i=1,n
            call evaluate_one(i)
            if (checkpoint_problem) then
                out%message=checkpoint_problem_message
                return
            end if
        end do
        ! A common RNG seed at EVERY proposed null reduces Monte Carlo
        ! jitter at the boundaries. We never refit previously tested nulls.
        do round_i=1,rounds
            added=0
            i=1
            do while (i<m)
                if (work_status(i)/=0 .or. work_status(i+1)/=0) then
                    i=i+1
                    cycle
                end if
                if (work_accepted(i).eqv.work_accepted(i+1)) then
                    i=i+1
                    cycle
                end if
                if (work_grid(i+1)-work_grid(i)<=width_target) then
                    i=i+1
                    cycle
                end if
                midpoint=0.5_dp*work_grid(i)+0.5_dp*work_grid(i+1)
                if (midpoint<=work_grid(i) .or. midpoint>=work_grid(i+1)) then
                    i=i+1
                    cycle
                end if
                if (m>=capacity) exit
                work_grid(i+2:m+1)=work_grid(i+1:m)
                work_pvalues(i+2:m+1)=work_pvalues(i+1:m)
                work_accepted(i+2:m+1)=work_accepted(i+1:m)
                work_status(i+2:m+1)=work_status(i+1:m)
                work_nsuccess(i+2:m+1)=work_nsuccess(i+1:m)
                m=m+1
                work_grid(i+1)=midpoint
                call evaluate_one(i+1)
                if (checkpoint_problem) then
                    out%message=checkpoint_problem_message
                    return
                end if
                added=added+1
                i=i+2 ! process each OLD boundary only once per round
            end do
            if (added==0) exit
        end do
        out%null_grid=work_grid(:m)
        out%pvalues=work_pvalues(:m)
        out%accepted=work_accepted(:m)
        out%test_status=work_status(:m)
        out%n_success=work_nsuccess(:m)
        out%n_evaluated=m
        out%n_refinements=m-n
        out%boundary_tol=width_target
        failed=count(out%test_status/=0)
        out%n_failed_tests=failed
        components=0
        do i=1,m
            if (.not. out%accepted(i)) cycle
            if (i==1) then
                components=components+1
            else if (.not. out%accepted(i-1)) then
                components=components+1
            end if
        end do
        out%n_components=components
        allocate(out%grid_lower(components),out%grid_upper(components), &
            out%lower_bracket(components,2),out%upper_bracket(components,2), &
            out%interval_lower(components),out%interval_upper(components), &
            out%lower_unbracketed(components),out%upper_unbracketed(components))
        out%lower_bracket=nan_value
        out%upper_bracket=nan_value
        out%interval_lower=nan_value
        out%interval_upper=nan_value
        out%lower_unbracketed=.false.
        out%upper_unbracketed=.false.
        k=0
        i=1
        do while (i<=m)
            if (.not. out%accepted(i)) then
                i=i+1
                cycle
            end if
            k=k+1
            left=i
            do while (i<m)
                if (.not. out%accepted(i+1)) exit
                i=i+1
            end do
            right=i
            out%grid_lower(k)=out%null_grid(left)
            out%grid_upper(k)=out%null_grid(right)
            out%lower_unbracketed(k)=(left==1)
            out%upper_unbracketed(k)=(right==m)
            if (left>1) then
                if (out%test_status(left-1)==0) then
                    out%lower_bracket(k,:)=[out%null_grid(left-1),out%null_grid(left)]
                    out%interval_lower(k)=0.5_dp*out%null_grid(left-1)+0.5_dp*out%null_grid(left)
                end if
            end if
            if (right<m) then
                if (out%test_status(right+1)==0) then
                    out%upper_bracket(k,:)=[out%null_grid(right),out%null_grid(right+1)]
                    out%interval_upper(k)=0.5_dp*out%null_grid(right)+0.5_dp*out%null_grid(right+1)
                end if
            end if
            i=i+1
        end do
        out%resolution_met=.true.
        if (width_target>0.0_dp) then
            do k=1,components
                if (.not. all(ieee_is_finite(out%lower_bracket(k,:))) .or. &
                    .not. all(ieee_is_finite(out%upper_bracket(k,:)))) then
                    out%resolution_met=.false.
                    cycle
                end if
                if (out%lower_bracket(k,2)-out%lower_bracket(k,1)>width_target .or. &
                    out%upper_bracket(k,2)-out%upper_bracket(k,1)>width_target) out%resolution_met=.false.
            end do
        end if
        if (failed>0) then
            out%status=3
            out%message='Confidence set incomplete: some null tests failed; do not infer boundaries across gaps'
        else if (components==0) then
            out%status=2
            out%message='No accepted grid points; enlarge/refine grid or check inference assumptions'
        else if (components>1) then
            out%status=2
            out%message='Disjoint accepted grid regions; return all components and refine near boundaries'
        else if (out%lower_unbracketed(1) .or. out%upper_unbracketed(1)) then
            out%status=2
            out%message='Confidence set reaches the grid edge; extend grid before reporting CI limits'
        else if (.not. all(ieee_is_finite(out%lower_bracket)) .or. &
            .not. all(ieee_is_finite(out%upper_bracket))) then
            out%status=3
            out%message='Confidence set: boundary adjacent to failed null test'
        else if (width_target>0.0_dp .and. .not. out%resolution_met) then
            out%status=2
            out%message='Confidence set boundary refinement exhausted before target width'
        else
            out%status=0
            out%message='OK: grid-inverted limits; use boundary brackets for precision'
        end if
    contains
        subroutine evaluate_one(position)
            integer, intent(in) :: position !! index of proposed reported-scale null
            target=work_grid(position)
            if (exp_scale) target=log(target)
            if (use_checkpoint) then
                write(point_id,'(Z16.16)') transfer(work_grid(position),0_int64)
                point_path=trim(checkpoint_file)//'.wild_'//point_id
                inquire(file=point_path//'.0',exist=has0)
                inquire(file=point_path//'.1',exist=has1)
                point_resume=do_resume.and.(has0.or.has1)
                test_result=count_restricted_wild_refit(start,index,target,exp_scale,groups,loglike, &
                    n_reps=n_reps,seed=seed,confidence_level=level,max_iter=max_iter,tol=tol, &
                    statistic=statistic,observed_se=observed_se,checkpoint_file=point_path, &
                    resume_checkpoint=point_resume,checkpoint_every=checkpoint_every, &
                    checkpoint_context=full_context,checkpoint_y=checkpoint_y)
                if (test_result%checkpoint_loaded) then
                    out%checkpoint_loaded=.true.
                    out%n_reused_simulations=out%n_reused_simulations+test_result%n_reused_reps
                end if
                if (test_result%checkpoint_written) out%checkpoint_written=.true.
                if (point_resume .and. .not.test_result%checkpoint_loaded) then
                    checkpoint_problem=.true.
                    checkpoint_problem_message=test_result%message
                end if
            else
                test_result=count_restricted_wild_refit(start,index,target,exp_scale,groups,loglike, &
                    n_reps=n_reps,seed=seed,confidence_level=level,max_iter=max_iter,tol=tol, &
                    statistic=statistic,observed_se=observed_se)
            end if
            work_status(position)=test_result%status
            work_nsuccess(position)=test_result%n_success
            work_pvalues(position)=nan_value
            work_accepted(position)=.false.
            if (test_result%status/=0) return
            work_pvalues(position)=test_result%pvalue
            work_accepted(position)=test_result%pvalue>=1.0_dp-level
        end subroutine evaluate_one
    end function count_invert_restricted_wild


    recursive function count_parametric_lr_refit(start,index,null_internal,exp_scale,original_y,loglike_data, &
        simulate,n_reps,seed,confidence_level,max_iter,tol,state,checkpoint_file,resume_checkpoint, &
        checkpoint_context,checkpoint_every) result(out)
        !! Monte Carlo likelihood-ratio test under the null-constrained
        !! PARAMETRIC model, with independently simulated integer count data.
        !! Every successful replicate refits both restricted and unrestricted MLEs.
        real(dp), intent(in) :: start(:)              !! unrestricted fit parameters, internal coordinates
        integer, intent(in) :: index                  !! tested coefficient position (1 based)
        real(dp), intent(in) :: null_internal         !! null value, log scale for NB2 dispersion
        logical, intent(in) :: exp_scale              !! return tested dispersion in original positive units
        real(dp), intent(in) :: original_y(:)         !! original nonnegative integer count observations
        procedure(count_data_loglike_callback) :: loglike_data !! likelihood and score for arbitrary y
        procedure(count_data_simulate_callback) :: simulate    !! parametric sampler for given coefficients
        integer, optional, intent(in) :: n_reps       !! bootstrap data sets; default 199, at least 19
        integer, optional, intent(in) :: seed         !! Park-Miller seed in [1,2147483646]
        real(dp), optional, intent(in) :: confidence_level !! quantile level, default 0.95
        integer, optional, intent(in) :: max_iter     !! BFGS maximum number of steps per refit
        real(dp), optional, intent(in) :: tol         !! BFGS infinity-score convergence tolerance
        type(count_parametric_lr_state), optional, intent(inout) :: state !! internal null continuation cache
        character(len=*), optional, intent(in) :: checkpoint_file !! optional two-slot on-disk LR cache base path
        logical, optional, intent(in) :: resume_checkpoint !! load existing cache rather than start a fresh run
        real(dp), optional, intent(in) :: checkpoint_context(:) !! model design arrays and family identifier
        integer, optional, intent(in) :: checkpoint_every !! attempted draws between durable saves; default 25
        type(count_parametric_lr_results) :: out     !! null Monte Carlo LR inference
        real(dp), allocatable :: sample_y(:),theta0(:),theta_b(:),theta_b0(:),tilt(:), &
            scores(:), draws(:), sorted_draws(:)
        integer :: rng,b,iterations,limit,nhits,slot,first_new,initial_seed,step_size,stage,prior_attempted, &
            checkpoint_start_count
        type(count_parametric_lr_state) :: saved_state
        logical :: checkpoint_ok,do_resume
        character(len=160) :: checkpoint_message
        real(dp) :: ll_unrest,ll_null,ll_bnull,ll_bfull,gradnorm,tolerance,level,mc_phat
        logical :: valid,converged,resume
        if (index<1 .or. index>size(start) .or. size(start)<2 .or. &
            size(original_y)<=size(start)) then
            out%message='Parametric LR: invalid parameter index or dimensions'
            return
        end if
        if (.not. all(ieee_is_finite(start)) .or. .not. ieee_is_finite(null_internal) .or. &
            .not. all(ieee_is_finite(original_y))) then
            out%message='Parametric LR: parameters and counts must be finite'
            return
        end if
        if (any(original_y<0.0_dp) .or. any(original_y>real(huge(1),dp))) then
            out%message='Parametric LR: counts must be nonnegative, within integer range'
            return
        end if
        if (any(original_y/=real(int(original_y),dp))) then
            out%message='Parametric LR: response must have integer counts'
            return
        end if
        iterations=199
        if (present(n_reps)) iterations=n_reps
        if (iterations<19) then
            out%message='Parametric LR: n_reps must be at least 19'
            return
        end if
        rng=20261114
        if (present(seed)) rng=seed
        initial_seed=rng
        if (rng<1 .or. rng>=2147483647) then
            out%message='Parametric LR: seed must be in [1,2147483646]'
            return
        end if
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        if (.not. ieee_is_finite(level) .or. level<=0.0_dp .or. level>=1.0_dp) then
            out%message='Parametric LR: confidence_level must be in (0,1)'
            return
        end if
        limit=180
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-5_dp
        if (present(tol)) tolerance=tol
        if (limit<1 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            out%message='Parametric LR: max_iter and tol must be positive'
            return
        end if
        ! Persistent checkpointing is opt-in; it is entirely outside the
        ! ordinary in-memory continuation path.  Each durable batch is saved
        ! to alternating files, so a torn write cannot destroy the last good
        ! checkpoint.  The model design is included in its validation record.
        if (present(checkpoint_file)) then
            if (present(state) .or. .not.present(checkpoint_context)) then
                out%message='Parametric LR checkpoint requires context and cannot combine with in-memory state'
                return
            end if
            if (len_trim(checkpoint_file)==0) then
                out%message='Parametric LR checkpoint: path must not be empty'
                return
            end if
            do_resume=.false.
            if (present(resume_checkpoint)) do_resume=resume_checkpoint
            step_size=25
            if (present(checkpoint_every)) step_size=checkpoint_every
            if (step_size<19) then
                out%message='Parametric LR checkpoint_every must be at least 19'
                return
            end if
            if (do_resume) then
                call read_lr_checkpoint(checkpoint_file,start,original_y,checkpoint_context,index, &
                    null_internal,exp_scale,initial_seed,limit,tolerance,saved_state,checkpoint_ok,checkpoint_message)
                if (.not.checkpoint_ok) then
                    out%message=checkpoint_message
                    return
                end if
            else
                ! Reset both slots explicitly to avoid resurrecting an older
                ! generation after a new run starts with the same base name.
                call reset_lr_checkpoint(checkpoint_file,checkpoint_ok,checkpoint_message)
                if (.not.checkpoint_ok) then
                    out%message=checkpoint_message
                    return
                end if
            end if
            checkpoint_start_count=saved_state%n_attempted
            prior_attempted=saved_state%n_attempted
            stage=min(iterations,max(19,prior_attempted))
            do
                out=count_parametric_lr_refit(start,index,null_internal,exp_scale,original_y,loglike_data, &
                    simulate,n_reps=stage,seed=initial_seed,confidence_level=level, &
                    max_iter=limit,tol=tolerance,state=saved_state)
                if (.not.saved_state%initialized) exit
                ! No new draws are needed if a larger checkpoint exists; the
                ! per-attempt record permits exact prefix replay.
                if (saved_state%n_attempted>prior_attempted) then
                    call write_lr_checkpoint(checkpoint_file,start,original_y,checkpoint_context,index, &
                        null_internal,exp_scale,initial_seed,limit,tolerance,saved_state, &
                        checkpoint_ok,checkpoint_message)
                    if (.not.checkpoint_ok) then
                        out%status=5
                        out%message=checkpoint_message
                        return
                    end if
                    out%checkpoint_written=.true.
                end if
                prior_attempted=saved_state%n_attempted
                if (stage>=iterations) exit
                if (prior_attempted<stage) exit
                stage=min(iterations,stage+step_size)
            end do
            out%checkpoint_loaded=do_resume
            ! Counts reused from the checkpoint on entry, rather than
            ! in-memory reuse across the current call's durable batches.
            if (do_resume) out%n_reused_reps=min(iterations,checkpoint_start_count)
            return
        else if (present(resume_checkpoint) .or. present(checkpoint_context) .or. present(checkpoint_every)) then
            out%message='Parametric LR checkpoint options require checkpoint_file'
            return
        end if
        out%parameter_index=index
        out%n_reps=iterations
        out%confidence_level=level
        out%estimate=start(index)
        out%null_value=null_internal
        if (exp_scale) then
            out%estimate=exp(start(index))
            out%null_value=exp(null_internal)
        end if
        allocate(sample_y(size(original_y)),tilt(size(start)),draws(iterations))
        tilt=0.0_dp
        sample_y=original_y
        first_new=1
        resume=.false.
        if (present(state)) then
            if (state%initialized) then
                if (state%parameter_index/=index .or. state%null_internal/=null_internal .or. &
                    (state%exp_scale.neqv.exp_scale) .or. state%initial_seed/=initial_seed .or. &
                    .not.allocated(state%attempt_lr)) then
                    out%message='Parametric LR: invalid continuation state'
                    return
                end if
                resume=.true.
                rng=state%rng_state
                theta0=state%restricted_theta
                ll_null=state%restricted_llf
                ll_unrest=state%unrestricted_llf
                out%observed_lr=state%observed_lr
                if (iterations<state%n_attempted) then
                    ! Reproduce *exactly* the earlier prefix, including failed
                    ! simulations, without changing the saved RNG state.
                    out%n_success=count(ieee_is_finite(state%attempt_lr(:iterations)))
                    if (out%n_success>0) draws(:out%n_success)= &
                        pack(state%attempt_lr(:iterations),ieee_is_finite(state%attempt_lr(:iterations)))
                else
                    out%n_success=state%n_success
                    if (out%n_success>0) draws(:out%n_success)=state%successful_lr
                end if
                first_new=state%n_attempted+1
                if (iterations>state%n_attempted) then
                    ! Resize while preserving every prior attempt outcome.
                    state%attempt_lr=[state%attempt_lr, &
                        spread(ieee_value(0.0_dp,ieee_quiet_nan),1,iterations-state%n_attempted)]
                end if
            end if
        end if
        if (.not. resume) then
            theta0=start
            theta0(index)=null_internal
            call optimize_callback(likelihood,theta0,tilt,index,null_internal,limit,tolerance,gradnorm,converged)
            if (.not. converged) then
                out%message='Parametric LR: null-constrained observed fit failed'
                return
            end if
            call likelihood(theta0,ll_null,scores,valid)
            if (.not. valid) then
                out%message='Parametric LR: observed null likelihood invalid'
                return
            end if
            call likelihood(start,ll_unrest,scores,valid)
            if (.not. valid) then
                out%message='Parametric LR: unrestricted observed likelihood invalid'
                return
            end if
            out%observed_lr=max(0.0_dp,2.0_dp*(ll_unrest-ll_null))
            if (present(state)) then
                state%initialized=.true.
                state%parameter_index=index
                state%null_internal=null_internal
                state%exp_scale=exp_scale
                state%initial_seed=initial_seed
                state%restricted_theta=theta0
                state%restricted_llf=ll_null
                state%unrestricted_llf=ll_unrest
                state%observed_lr=out%observed_lr
                allocate(state%attempt_lr(iterations))
                state%attempt_lr=ieee_value(0.0_dp,ieee_quiet_nan)
            end if
        end if
        out%restricted_llf=ll_null
        out%unrestricted_llf=ll_unrest
        out%restricted_params=theta0
        if (exp_scale) out%restricted_params(index)=exp(theta0(index))
        do b=first_new,iterations
            call simulate(theta0,rng,sample_y,valid)
            if (.not. valid) cycle
            if (.not. allocated(sample_y)) cycle
            if (size(sample_y)/=size(original_y)) cycle
            if (.not. all(ieee_is_finite(sample_y))) cycle
            if (any(sample_y<0.0_dp) .or. any(sample_y>real(huge(1),dp))) cycle
            if (any(sample_y/=real(int(sample_y),dp))) cycle
            theta_b0=theta0
            call optimize_callback(likelihood,theta_b0,tilt,index,null_internal, &
                limit,tolerance,gradnorm,converged)
            if (.not. converged) cycle
            call likelihood(theta_b0,ll_bnull,scores,valid)
            if (.not. valid) cycle
            theta_b=theta_b0
            call optimize_callback(likelihood,theta_b,tilt,0,0.0_dp,limit,tolerance,gradnorm,converged)
            if (.not. converged) cycle
            call likelihood(theta_b,ll_bfull,scores,valid)
            if (.not. valid) cycle
            out%n_success=out%n_success+1
            draws(out%n_success)=max(0.0_dp,2.0_dp*(ll_bfull-ll_bnull))
            if (present(state)) state%attempt_lr(b)=draws(out%n_success)
        end do
        ! Save all successful draws even when the success-rate threshold is
        ! missed, so a later call never duplicates simulations or refits.
        if (present(state)) then
            if (iterations>=state%n_attempted) then
                state%n_attempted=iterations
                state%n_success=out%n_success
                state%rng_state=rng
                state%successful_lr=draws(:out%n_success)
            end if
        end if
        out%n_failed=iterations-out%n_success
        if (out%n_success<max(10,ceiling(0.90_dp*real(iterations,dp)))) then
            out%message='Parametric LR: too many failed simulated-data refits'
            return
        end if
        out%bootstrap_lr=draws(:out%n_success)
        nhits=count(out%bootstrap_lr>=out%observed_lr)
        out%n_extreme=nhits
        out%pvalue_resolution=1.0_dp/real(out%n_success+1,dp)
        out%pvalue=real(nhits+1,dp)*out%pvalue_resolution
        ! Avoid the pathological zero plug-in SE when all draws either
        ! exceed the observed LR or none do. Wilson bounds are primary.
        mc_phat=(real(nhits,dp)+0.5_dp)/real(out%n_success+1,dp)
        out%mc_standard_error=sqrt(mc_phat*(1.0_dp-mc_phat)/real(out%n_success+1,dp))
        call mc_wilson_95(nhits,out%n_success,out%mc_ci_lower,out%mc_ci_upper)
        out%decision_stable=(out%mc_ci_lower>1.0_dp-level .or. out%mc_ci_upper<1.0_dp-level)
        sorted_draws=out%bootstrap_lr
        call sort_ascending(sorted_draws)
        slot=max(1,min(out%n_success,ceiling(level*real(out%n_success+1,dp))))
        out%critical_value=sorted_draws(slot)
        out%status=0
        if (out%n_failed>0) then
            out%message='OK (parametric null LR; p-value conditional on successful refits)'
        else
            out%message='OK (parametric null LR with simulated count outcomes)'
        end if
    contains
        subroutine likelihood(theta,ll,score,valid,score_obs,ll_obs)
            real(dp), intent(in) :: theta(:)               !! internal coefficient vector
            real(dp), intent(out) :: ll                    !! log likelihood for current data
            real(dp), allocatable, intent(out) :: score(:) !! analytic likelihood gradient
            logical, intent(out) :: valid                 !! finite objective and gradient
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! unused observation scores
            real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! unused contributions
            call invoke_count_data_loglike(loglike_data,sample_y,theta,ll,score,valid)
            if (present(score_obs)) allocate(score_obs(size(sample_y),size(theta)),source=0.0_dp)
            if (present(ll_obs)) allocate(ll_obs(size(sample_y)),source=0.0_dp)
        end subroutine likelihood
    end function count_parametric_lr_refit


    function count_invert_parametric_lr(start,index,exp_scale,original_y,loglike_data,simulate,null_grid, &
        n_reps,seed,confidence_level,max_iter,tol,boundary_tol,max_refinements, &
        adaptive_reps,max_reps,batch_reps,mc_sequence,mc_error_rate,mc_control, &
        certification_aware,max_total_reps,checkpoint_file,resume_checkpoint,checkpoint_context) result(out)
        !! Invert genuine synthetic-response, null-constrained LR bootstrap tests.
        !! The returned acceptance set is an evaluated-grid approximation, and MC
        !! uncertainty is reported independently of boundary resolution.
        real(dp), intent(in) :: start(:)     !! unrestricted model parameters in internal coordinates
        integer, intent(in) :: index        !! tested parameter index, starting at one
        logical, intent(in) :: exp_scale    !! positive dispersion reported on exp(internal) scale
        real(dp), intent(in) :: original_y(:) !! observed count responses
        procedure(count_data_loglike_callback) :: loglike_data !! model score/likelihood at arbitrary y
        procedure(count_data_simulate_callback) :: simulate    !! null-model response sampler
        real(dp), intent(in) :: null_grid(:) !! strictly increasing nulls, on reported parameter scale
        integer, optional, intent(in) :: n_reps !! simulations per null, default 199
        integer, optional, intent(in) :: seed  !! common initial seed at each tested null
        real(dp), optional, intent(in) :: confidence_level !! 1-alpha, default 0.95
        integer, optional, intent(in) :: max_iter !! nonlinear optimizer cap per refit
        real(dp), optional, intent(in) :: tol  !! nonlinear gradient convergence tolerance
        real(dp), optional, intent(in) :: boundary_tol !! target bracket width in reported units
        integer, optional, intent(in) :: max_refinements !! midpoint rounds, default 8 if tolerance given
        logical, optional, intent(in) :: adaptive_reps !! allocate extra simulations to MC-ambiguous nulls
        integer, optional, intent(in) :: max_reps !! total attempted samples cap per null when adaptive
        integer, optional, intent(in) :: batch_reps !! additional simulations per sequential check
        character(len=*), optional, intent(in) :: mc_sequence !! beta_mixture (default) or hoeffding
        real(dp), optional, intent(in) :: mc_error_rate !! pointwise risk, or global family risk in simultaneous mode
        character(len=*), optional, intent(in) :: mc_control !! 'pointwise' (default) or 'simultaneous'
        logical, optional, intent(in) :: certification_aware !! certify boundaries before refining; default false
        integer, optional, intent(in) :: max_total_reps !! shared cap on all attempted synthetic samples; opt-in
        character(len=*), optional, intent(in) :: checkpoint_file !! two-slot full confidence-set checkpoint base path
        logical, optional, intent(in) :: resume_checkpoint !! restore a matching saved inversion
        real(dp), optional, intent(in) :: checkpoint_context(:) !! full model family and design signature
        type(count_bootstrap_confidence_set) :: out !! confidence-set grid, brackets and MC diagnostics
        type(count_parametric_lr_results) :: test_result
        integer :: i,n,k,left,right,components,failed,m,capacity,rounds,round_i,added
        integer :: baseline,budget,batch,nlooks,next_attempts,attempted,eval_serial,stream_seed,base_seed
        integer :: shared_cap,total_spent,reserve_for_midpoint
        integer, allocatable :: work_status(:),work_nsuccess(:),work_extreme(:),work_failedrep(:),work_attempted(:), &
            work_eval_order(:),work_seed(:),work_priority_calls(:)
        real(dp), allocatable :: work_grid(:),work_pvalues(:),work_mcse(:),work_mclo(:),work_mchi(:)
        real(dp), allocatable :: work_seqlo(:),work_seqhi(:),work_mc_risk(:)
        logical, allocatable :: work_accepted(:),work_ambiguous(:),work_certaccept(:),work_certreject(:)
        type(count_parametric_lr_state), allocatable :: work_state(:)
        type(count_ci_checkpoint_state) :: snapshot
        integer :: phase,round_done,checkpoint_generation,stored_cap,start_round
        integer :: ci_maxiter
        real(dp) :: ci_tol
        logical :: use_checkpoint,do_resume,checkpoint_ok,extend_budget
        character(len=160) :: checkpoint_message
        real(dp) :: target,level,nan_value,width_target,midpoint,alpha,mc_risk
        character(len=16) :: selected_sequence,selected_control
        logical :: adaptive,aware,cert_pair,global_budget
        n=size(null_grid)
        if (n<3 .or. index<1 .or. index>size(start)) then
            out%message='Parametric LR confidence set: supply >=3 grid points and a valid parameter index'
            return
        end if
        if (.not. all(ieee_is_finite(null_grid))) then
            out%message='Parametric LR confidence set: null_grid must be finite'
            return
        end if
        if (any(null_grid(2:n)<=null_grid(1:n-1))) then
            out%message='Parametric LR confidence set: null_grid must be strictly increasing'
            return
        end if
        if (exp_scale) then
            if (any(null_grid<=0.0_dp)) then
                out%message='Parametric LR confidence set: NB2 dispersion grid must be positive'
                return
            end if
        end if
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        if (.not. ieee_is_finite(level) .or. level<=0.0_dp .or. level>=1.0_dp) then
            out%message='Parametric LR confidence set: confidence_level must be in (0,1)'
            return
        end if
        out%confidence_level=level
        width_target=0.0_dp
        rounds=0
        if (present(boundary_tol)) then
            width_target=boundary_tol
            if (.not. ieee_is_finite(width_target) .or. width_target<=0.0_dp) then
                out%message='Parametric LR confidence set: boundary_tol must be finite and positive'
                return
            end if
            rounds=8
        end if
        if (present(max_refinements)) then
            rounds=max_refinements
            if (rounds<0 .or. rounds>30) then
                out%message='Parametric LR confidence set: max_refinements must be in [0,30]'
                return
            end if
            if (rounds>0 .and. width_target==0.0_dp) then
                out%message='Parametric LR confidence set: boundary_tol required for positive max_refinements'
                return
            end if
        end if
        adaptive=.false.
        if (present(adaptive_reps)) adaptive=adaptive_reps
        selected_sequence='beta_mixture'
        if (present(mc_sequence)) selected_sequence=trim(adjustl(mc_sequence))
        mc_risk=0.05_dp
        if (present(mc_error_rate)) mc_risk=mc_error_rate
        if (.not. ieee_is_finite(mc_risk) .or. mc_risk<=0.0_dp .or. mc_risk>=1.0_dp) then
            out%message='Parametric LR CI: mc_error_rate must be strictly between zero and one'
            return
        end if
        selected_control='pointwise'
        if (present(mc_control)) selected_control=trim(adjustl(mc_control))
        if (selected_control/='pointwise' .and. selected_control/='simultaneous') then
            out%message='Parametric LR CI: mc_control must be pointwise or simultaneous'
            return
        end if
        aware=.false.
        if (present(certification_aware)) aware=certification_aware
        if (aware .and. (selected_control/='simultaneous' .or. .not.adaptive)) then
            out%message='Parametric LR CI: certification_aware requires simultaneous MC control and adaptive_reps'
            return
        end if
        if (selected_control=='simultaneous' .and. .not.adaptive) then
            out%message='Parametric LR CI: simultaneous MC control requires adaptive_reps=.true.'
            return
        end if
        global_budget=present(max_total_reps)
        if (global_budget .and. (.not.aware .or. .not.adaptive .or. selected_control/='simultaneous')) then
            out%message='Parametric LR CI: max_total_reps requires adaptive, simultaneous, certification-aware mode'
            return
        end if
        if (selected_sequence/='beta_mixture' .and. selected_sequence/='hoeffding') then
            out%message='Parametric LR CI: mc_sequence must be beta_mixture or hoeffding'
            return
        end if
        if (.not.adaptive .and. (present(mc_sequence) .or. present(mc_error_rate))) then
            out%message='Parametric LR CI: mc_sequence/mc_error_rate require adaptive_reps=.true.'
            return
        end if
        baseline=199
        if (present(n_reps)) baseline=n_reps
        if (adaptive) then
            if (baseline<19 .or. baseline>100000) then
                out%message='Parametric LR adaptive CI: n_reps must be between 19 and 100000'
                return
            end if
            budget=min(100000,4*baseline)
            if (present(max_reps)) budget=max_reps
            batch=baseline
            if (present(batch_reps)) batch=batch_reps
            if (budget<baseline .or. budget>100000 .or. batch<1) then
                out%message='Parametric LR adaptive CI: max_reps must be >= n_reps and <= 100000; batch_reps >= 1'
                return
            end if
        else
            if (present(max_reps) .or. present(batch_reps)) then
                out%message='Parametric LR CI: max_reps/batch_reps require adaptive_reps=.true.'
                return
            end if
            budget=baseline
            batch=0
        end if
        ! Require enough capacity for the supplied grid pilots. Later midpoints
        ! may be omitted when the shared budget cannot fund another full pilot.
        shared_cap=0
        total_spent=0
        reserve_for_midpoint=0
        if (global_budget) then
            shared_cap=max_total_reps
            if (shared_cap<1 .or. shared_cap>100000000) then
                out%message='Parametric LR CI: max_total_reps must be in [1,100000000]'
                return
            end if
            if (int(shared_cap,int64)<int(n,int64)*int(baseline,int64)) then
                out%message='Parametric LR CI: max_total_reps must fund n_reps for every initial grid point'
                return
            end if
        end if
        nlooks=1
        if (adaptive) nlooks=1+(budget-baseline+max(1,batch)-1)/max(1,batch)
        alpha=1.0_dp-level
        out%adaptive_replications=adaptive
        if (adaptive) out%mc_sequence=selected_sequence
        out%mc_error_rate=mc_risk
        out%mc_control=selected_control
        out%certification_aware=aware
        out%global_rep_budget=global_budget
        out%max_total_reps=shared_cap
        out%initial_reps=baseline
        out%max_reps=budget
        out%batch_reps=batch
        base_seed=20261114
        if (present(seed)) base_seed=seed
        if (base_seed<1 .or. base_seed>=2147483647) then
            out%message='Parametric LR CI: seed must be in [1,2147483646]'
            return
        end if
        use_checkpoint=present(checkpoint_file)
        do_resume=.false.
        if (present(resume_checkpoint)) do_resume=resume_checkpoint
        if (.not.use_checkpoint .and. (present(resume_checkpoint).or.present(checkpoint_context))) then
            out%message='CI checkpoint options require checkpoint_file'
            return
        end if
        if (use_checkpoint) then
            if (.not.present(checkpoint_context)) then
                out%message='CI checkpoint requires the full model context'
                return
            end if
            if (len_trim(checkpoint_file)==0) then
                out%message='CI checkpoint filename must be nonempty'
                return
            end if
            if (.not.(adaptive.and.aware.and.global_budget.and.selected_control=='simultaneous')) then
                out%message='CI checkpoint requires adaptive, simultaneous, certified shared-budget inference'
                return
            end if
        end if
        ci_maxiter=180
        if (present(max_iter)) ci_maxiter=max_iter
        ci_tol=1.0e-5_dp
        if (present(tol)) ci_tol=tol
        if (ci_maxiter<1 .or. .not.ieee_is_finite(ci_tol) .or. ci_tol<=0.0_dp) then
            out%message='CI checkpoint: invalid optimizer settings'
            return
        end if
        phase=1
        round_done=0
        checkpoint_generation=0
        stored_cap=shared_cap
        extend_budget=.false.
        eval_serial=0
        nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
        capacity=n+rounds*(n-1)
        if (use_checkpoint .and. do_resume) then
            call read_ci_checkpoint(checkpoint_file,start,original_y,checkpoint_context,null_grid, &
                index,exp_scale,base_seed,ci_maxiter,ci_tol,baseline,budget,batch,rounds,level, &
                width_target,mc_risk,selected_sequence,selected_control,shared_cap,snapshot, &
                checkpoint_ok,checkpoint_message)
            if (.not.checkpoint_ok) then
                out%message=checkpoint_message
                return
            end if
            capacity=max(capacity,snapshot%m+rounds*max(1,snapshot%m-1))
            stored_cap=snapshot%saved_shared_cap
            extend_budget=(shared_cap>stored_cap)
        else if (use_checkpoint) then
            call reset_lr_checkpoint(checkpoint_file,checkpoint_ok,checkpoint_message)
            if (.not.checkpoint_ok) then
                out%message=checkpoint_message
                return
            end if
        end if
        allocate(work_grid(capacity),work_pvalues(capacity),work_accepted(capacity), &
            work_status(capacity),work_nsuccess(capacity), &
            work_mcse(capacity),work_mclo(capacity),work_mchi(capacity),work_ambiguous(capacity), &
            work_certaccept(capacity),work_certreject(capacity), &
            work_extreme(capacity),work_failedrep(capacity),work_attempted(capacity), &
            work_seqlo(capacity),work_seqhi(capacity),work_state(capacity), &
            work_eval_order(capacity),work_mc_risk(capacity),work_seed(capacity),work_priority_calls(capacity))
        m=n
        work_grid(:m)=null_grid
        work_pvalues=nan_value
        work_accepted=.false.
        work_status=1
        work_nsuccess=0
        work_mcse=nan_value
        work_mclo=nan_value
        work_mchi=nan_value
        work_ambiguous=.false.
        work_certaccept=.false.
        work_certreject=.false.
        work_extreme=0
        work_failedrep=0
        work_attempted=0
        work_seqlo=nan_value
        work_seqhi=nan_value
        work_eval_order=0
        work_priority_calls=0
        work_seed=0
        work_mc_risk=nan_value
        if (do_resume) then
            m=snapshot%m
            phase=snapshot%phase
            round_done=snapshot%round_done
            checkpoint_generation=snapshot%generation
            eval_serial=snapshot%eval_serial
            total_spent=snapshot%total_spent
            out%n_priority_batches=snapshot%n_priority_batches
            out%n_blocked_refinements=snapshot%n_blocked_refinements
            out%n_budget_skipped_refinements=snapshot%n_budget_skipped_refinements
            work_grid(:m)=snapshot%grid
            work_pvalues(:m)=snapshot%pvalues
            work_mcse(:m)=snapshot%mcse
            work_mclo(:m)=snapshot%mclo
            work_mchi(:m)=snapshot%mchi
            work_seqlo(:m)=snapshot%seqlo
            work_seqhi(:m)=snapshot%seqhi
            work_mc_risk(:m)=snapshot%risk
            work_status(:m)=snapshot%status
            work_nsuccess(:m)=snapshot%nsuccess
            work_extreme(:m)=snapshot%extreme
            work_failedrep(:m)=snapshot%failedrep
            work_attempted(:m)=snapshot%attempted
            work_eval_order(:m)=snapshot%eval_order
            work_seed(:m)=snapshot%seed
            work_priority_calls(:m)=snapshot%priority
            work_accepted(:m)=snapshot%accepted
            work_ambiguous(:m)=snapshot%ambiguous
            work_certaccept(:m)=snapshot%certaccept
            work_certreject(:m)=snapshot%certreject
            work_state(:m)=snapshot%state
            out%checkpoint_loaded=.true.
            out%n_reused_simulations=total_spent
            ! A completed run with a larger budget may revisit ambiguous
            ! boundaries. All prior evaluations and RNG streams remain fixed.
            if (phase==4 .and. extend_budget) then
                phase=2
                round_done=0
            end if
        end if
        if (phase==1) then
            do i=1,n
                if (work_eval_order(i)/=0) cycle
                call evaluate_one(i)
                if (use_checkpoint) call persist_snapshot(1,0)
                if (out%status==5) return
            end do
            phase=2
            if (use_checkpoint) call persist_snapshot(2,0)
            if (out%status==5) return
        end if
        ! Certification-aware mode begins with independent pilot simulations.
        ! Spend additional draws at ambiguous boundaries before proposing any
        ! new null; never bisect a boundary inferred only from noisy p-values.
        if (phase==2) then
            if (aware) call resolve_boundary_nulls()
            phase=3
            if (use_checkpoint) call persist_snapshot(3,round_done)
            if (out%status==5) return
        end if
        ! A common RNG seed at EVERY proposed null reduces Monte Carlo
        ! jitter at the boundaries. We never refit previously tested nulls.
        start_round=round_done+1
        if (phase==4) start_round=rounds+1
        do round_i=start_round,rounds
            added=0
            i=1
            do while (i<m)
                if (work_status(i)/=0 .or. work_status(i+1)/=0) then
                    i=i+1
                    cycle
                end if
                if (aware) then
                    cert_pair=(work_certaccept(i).and.work_certreject(i+1)).or. &
                        (work_certreject(i).and.work_certaccept(i+1))
                    if (.not.cert_pair) then
                        if (work_accepted(i).neqv.work_accepted(i+1)) &
                            out%n_blocked_refinements=out%n_blocked_refinements+1
                        i=i+1
                        cycle
                    end if
                else if (work_accepted(i).eqv.work_accepted(i+1)) then
                    i=i+1
                    cycle
                end if
                if (work_grid(i+1)-work_grid(i)<=width_target) then
                    i=i+1
                    cycle
                end if
                midpoint=0.5_dp*work_grid(i)+0.5_dp*work_grid(i+1)
                if (midpoint<=work_grid(i) .or. midpoint>=work_grid(i+1)) then
                    i=i+1
                    cycle
                end if
                if (m>=capacity) exit
                if (global_budget) then
                    if (shared_cap-total_spent<baseline) then
                        out%n_budget_skipped_refinements=out%n_budget_skipped_refinements+1
                        i=i+1
                        cycle
                    end if
                end if
                work_grid(i+2:m+1)=work_grid(i+1:m)
                work_pvalues(i+2:m+1)=work_pvalues(i+1:m)
                work_accepted(i+2:m+1)=work_accepted(i+1:m)
                work_status(i+2:m+1)=work_status(i+1:m)
                work_nsuccess(i+2:m+1)=work_nsuccess(i+1:m)
                work_mcse(i+2:m+1)=work_mcse(i+1:m)
                work_mclo(i+2:m+1)=work_mclo(i+1:m)
                work_mchi(i+2:m+1)=work_mchi(i+1:m)
                work_ambiguous(i+2:m+1)=work_ambiguous(i+1:m)
                work_certaccept(i+2:m+1)=work_certaccept(i+1:m)
                work_certreject(i+2:m+1)=work_certreject(i+1:m)
                work_extreme(i+2:m+1)=work_extreme(i+1:m)
                work_failedrep(i+2:m+1)=work_failedrep(i+1:m)
                work_attempted(i+2:m+1)=work_attempted(i+1:m)
                work_seqlo(i+2:m+1)=work_seqlo(i+1:m)
                work_seqhi(i+2:m+1)=work_seqhi(i+1:m)
                work_eval_order(i+2:m+1)=work_eval_order(i+1:m)
                work_priority_calls(i+2:m+1)=work_priority_calls(i+1:m)
                work_seed(i+2:m+1)=work_seed(i+1:m)
                work_mc_risk(i+2:m+1)=work_mc_risk(i+1:m)
                work_state(i+2:m+1)=work_state(i+1:m)
                ! The inserted null must NOT inherit the right endpoint's RNG
                ! and restricted-fit cache after the array shift.
                work_state(i+1)=count_parametric_lr_state()
                m=m+1
                work_grid(i+1)=midpoint
                work_attempted(i+1)=0
                work_priority_calls(i+1)=0
                call evaluate_one(i+1)
                added=added+1
                if (use_checkpoint) call persist_snapshot(3,round_done)
                if (out%status==5) return
                i=i+2 ! process each OLD boundary only once per round
            end do
            if (aware) call resolve_boundary_nulls()
            round_done=round_i
            if (use_checkpoint) call persist_snapshot(3,round_done)
            if (out%status==5) return
            if (added==0) exit
        end do
        phase=4
        if (use_checkpoint) call persist_snapshot(4,round_done)
        if (out%status==5) return
        out%null_grid=work_grid(:m)
        out%pvalues=work_pvalues(:m)
        if (aware) then
            ! The public accepted set is certified only. Provisional p-value
            ! classifications remain available for inspection, never brackets.
            out%accepted=work_certaccept(:m)
            out%provisional_accepted=work_accepted(:m)
        else
            out%accepted=work_accepted(:m)
        end if
        out%test_status=work_status(:m)
        out%n_success=work_nsuccess(:m)
        out%mc_standard_error=work_mcse(:m)
        out%mc_ci_lower=work_mclo(:m)
        out%mc_ci_upper=work_mchi(:m)
        out%decision_uncertain=work_ambiguous(:m)
        if (adaptive) then
            out%mc_certified_accept=work_certaccept(:m)
            out%mc_certified_reject=work_certreject(:m)
        end if
        out%n_extreme=work_extreme(:m)
        out%n_failed_reps=work_failedrep(:m)
        out%n_reps_used=work_attempted(:m)
        if (adaptive) then
            out%mc_evaluation_order=work_eval_order(:m)
            out%mc_stream_seed=work_seed(:m)
            out%mc_null_error_rate=work_mc_risk(:m)
        end if
        if (adaptive) then
            out%mc_seq_ci_lower=work_seqlo(:m)
            out%mc_seq_ci_upper=work_seqhi(:m)
        end if
        out%n_total_simulations=sum(work_attempted(:m))
        if (global_budget) then
            out%total_reps_remaining=shared_cap-out%n_total_simulations
            out%global_budget_exhausted=out%total_reps_remaining==0
        end if
        out%n_extra_simulations=sum(max(0,work_attempted(:m)-baseline))
        out%n_mc_uncertain=count(work_ambiguous(:m).and.work_status(:m)==0)
        out%n_mc_resolved=count(.not.work_ambiguous(:m).and.work_status(:m)==0)
        out%n_budget_exhausted=count(work_ambiguous(:m).and.work_status(:m)==0.and.work_attempted(:m)>=budget)
        out%test_method='parametric_lr'
        out%n_evaluated=m
        out%n_refinements=m-n
        out%boundary_tol=width_target
        failed=count(out%test_status/=0)
        out%n_failed_tests=failed
        components=0
        do i=1,m
            if (.not. out%accepted(i)) cycle
            if (i==1) then
                components=components+1
            else if (.not. out%accepted(i-1)) then
                components=components+1
            end if
        end do
        out%n_components=components
        allocate(out%grid_lower(components),out%grid_upper(components), &
            out%lower_bracket(components,2),out%upper_bracket(components,2), &
            out%interval_lower(components),out%interval_upper(components), &
            out%lower_unbracketed(components),out%upper_unbracketed(components))
        out%lower_bracket=nan_value
        out%upper_bracket=nan_value
        out%interval_lower=nan_value
        out%interval_upper=nan_value
        out%lower_unbracketed=.false.
        out%upper_unbracketed=.false.
        k=0
        i=1
        do while (i<=m)
            if (.not. out%accepted(i)) then
                i=i+1
                cycle
            end if
            k=k+1
            left=i
            do while (i<m)
                if (.not. out%accepted(i+1)) exit
                i=i+1
            end do
            right=i
            out%grid_lower(k)=out%null_grid(left)
            out%grid_upper(k)=out%null_grid(right)
            out%lower_unbracketed(k)=(left==1)
            out%upper_unbracketed(k)=(right==m)
            if (left>1) then
                if (out%test_status(left-1)==0 .and. &
                    (.not.aware .or. work_certreject(left-1))) then
                    out%lower_bracket(k,:)=[out%null_grid(left-1),out%null_grid(left)]
                    out%interval_lower(k)=0.5_dp*out%null_grid(left-1)+0.5_dp*out%null_grid(left)
                    if (aware) out%n_certified_boundaries=out%n_certified_boundaries+1
                else if (aware) then
                    out%n_blocked_boundaries=out%n_blocked_boundaries+1
                end if
            end if
            if (right<m) then
                if (out%test_status(right+1)==0 .and. &
                    (.not.aware .or. work_certreject(right+1))) then
                    out%upper_bracket(k,:)=[out%null_grid(right),out%null_grid(right+1)]
                    out%interval_upper(k)=0.5_dp*out%null_grid(right)+0.5_dp*out%null_grid(right+1)
                    if (aware) out%n_certified_boundaries=out%n_certified_boundaries+1
                else if (aware) then
                    out%n_blocked_boundaries=out%n_blocked_boundaries+1
                end if
            end if
            i=i+1
        end do
        out%resolution_met=.true.
        if (aware .and. (out%n_blocked_boundaries>0 .or. components==0)) out%resolution_met=.false.
        if (width_target>0.0_dp) then
            do k=1,components
                if (.not. all(ieee_is_finite(out%lower_bracket(k,:))) .or. &
                    .not. all(ieee_is_finite(out%upper_bracket(k,:)))) then
                    out%resolution_met=.false.
                    cycle
                end if
                if (out%lower_bracket(k,2)-out%lower_bracket(k,1)>width_target .or. &
                    out%upper_bracket(k,2)-out%upper_bracket(k,1)>width_target) out%resolution_met=.false.
            end do
        end if
        if (failed>0) then
            out%status=3
            out%message='Parametric LR confidence set incomplete: some null tests failed; do not infer boundaries across gaps'
        else if (components==0) then
            out%status=2
            if (aware) then
                if (global_budget) then
                    out%message='No MC-certified accepted nulls within shared simulation budget'
                else
                    out%message='No MC-certified accepted nulls; increase max_reps before constructing a confidence set'
                end if
            else
                out%message='No accepted parametric LR grid points; expand grid or raise simulation count'
            end if
        else if (aware .and. out%n_blocked_boundaries>0) then
            out%status=3
            if (global_budget .and. out%global_budget_exhausted) then
                out%message='Certification-aware CI incomplete: shared simulation budget exhausted at unresolved boundaries'
            else
                out%message='Certification-aware CI incomplete: unresolved nulls block certified boundary brackets'
            end if
        else if (components>1) then
            out%status=2
            out%message='Disjoint accepted grid regions; return all components and refine near boundaries'
        else if (out%lower_unbracketed(1) .or. out%upper_unbracketed(1)) then
            out%status=2
            out%message='Parametric LR confidence set reaches the grid edge; extend grid before reporting CI limits'
        else if (.not. all(ieee_is_finite(out%lower_bracket)) .or. &
            .not. all(ieee_is_finite(out%upper_bracket))) then
            out%status=3
            out%message='Parametric LR confidence set: boundary adjacent to failed null test'
        else if (width_target>0.0_dp .and. .not. out%resolution_met) then
            out%status=2
            if (global_budget .and. out%n_budget_skipped_refinements>0) then
                out%message='Parametric LR confidence set: shared simulation budget prevents further boundary pilots'
            else
                out%message='Parametric LR confidence set boundary refinement exhausted before target width'
            end if
        else if (out%n_budget_exhausted>0) then
            out%status=2
            out%message='Parametric LR CI MC-ambiguous: adaptive simulation budget exhausted at some nulls'
        else if (out%n_mc_uncertain>0) then
            out%status=2
            out%message='Parametric LR CI MC-ambiguous: increase n_reps before trusting acceptance boundaries'
        else
            out%status=0
            out%message='OK: parametric LR inversion; report boundary brackets and MC uncertainty'
        end if
    contains
        subroutine persist_snapshot(current_phase,finished_round)
            integer, intent(in) :: current_phase !! resumable stage: pilots, scheduling, refinement, complete
            integer, intent(in) :: finished_round !! number of completed refinement rounds
            if (.not.use_checkpoint) return
            snapshot%phase=current_phase
            snapshot%round_done=finished_round
            snapshot%m=m
            snapshot%eval_serial=eval_serial
            snapshot%total_spent=total_spent
            snapshot%n_priority_batches=out%n_priority_batches
            snapshot%n_blocked_refinements=out%n_blocked_refinements
            snapshot%n_budget_skipped_refinements=out%n_budget_skipped_refinements
            snapshot%saved_shared_cap=shared_cap
            snapshot%generation=checkpoint_generation
            snapshot%grid=work_grid(:m)
            snapshot%pvalues=work_pvalues(:m)
            snapshot%mcse=work_mcse(:m)
            snapshot%mclo=work_mclo(:m)
            snapshot%mchi=work_mchi(:m)
            snapshot%seqlo=work_seqlo(:m)
            snapshot%seqhi=work_seqhi(:m)
            snapshot%risk=work_mc_risk(:m)
            snapshot%status=work_status(:m)
            snapshot%nsuccess=work_nsuccess(:m)
            snapshot%extreme=work_extreme(:m)
            snapshot%failedrep=work_failedrep(:m)
            snapshot%attempted=work_attempted(:m)
            snapshot%eval_order=work_eval_order(:m)
            snapshot%seed=work_seed(:m)
            snapshot%priority=work_priority_calls(:m)
            snapshot%accepted=work_accepted(:m)
            snapshot%ambiguous=work_ambiguous(:m)
            snapshot%certaccept=work_certaccept(:m)
            snapshot%certreject=work_certreject(:m)
            snapshot%state=work_state(:m)
            call write_ci_checkpoint(checkpoint_file,start,original_y,checkpoint_context,null_grid, &
                index,exp_scale,base_seed,ci_maxiter,ci_tol,baseline,budget,batch,rounds,level, &
                width_target,mc_risk,selected_sequence,selected_control,snapshot,checkpoint_ok,checkpoint_message)
            if (.not.checkpoint_ok) then
                out%status=5
                out%message=checkpoint_message
                return
            end if
            checkpoint_generation=snapshot%generation
            out%checkpoint_written=.true.
        end subroutine persist_snapshot

        subroutine evaluate_one(position)
            integer, intent(in) :: position !! proposed reported-scale null index
            eval_serial=eval_serial+1
            work_eval_order(position)=eval_serial
            work_mc_risk(position)=mc_risk
            stream_seed=base_seed
            if (selected_control=='simultaneous') then
                ! Sum_{j>=1} 1/(j*(j+1)) = 1. Spend error in the order
                ! nulls are FIRST proposed, not their mutable sorted position.
                ! The next null may be chosen using all earlier MC outcomes.
                work_mc_risk(position)=count_mc_alpha_spend(eval_serial,mc_risk)
                ! Do not reuse a common random-number stream at adaptively
                ! chosen nulls: fresh deterministically keyed streams are needed
                ! for conditional coverage of each new MC confidence sequence.
                stream_seed=count_mc_stream_seed(base_seed,eval_serial)
            end if
            work_seed(position)=stream_seed
            target=work_grid(position)
            if (exp_scale) target=log(target)
            if (adaptive) then
                test_result=count_parametric_lr_refit(start,index,target,exp_scale,original_y,loglike_data,simulate, &
                    n_reps=baseline,seed=stream_seed,confidence_level=level,max_iter=max_iter,tol=tol, &
                    state=work_state(position))
            else
                test_result=count_parametric_lr_refit(start,index,target,exp_scale,original_y,loglike_data,simulate, &
                    n_reps=n_reps,seed=stream_seed,confidence_level=level,max_iter=max_iter,tol=tol)
            end if
            if (adaptive) then
                ! A partial pilot may exceed the 10% failed-refit threshold.
                ! Continue the cached stream to see whether that rate recovers;
                ! an invalid observed null fit has no initialized cache.
                do while (test_result%status/=0)
                    if (.not. work_state(position)%initialized) exit
                    if (work_state(position)%n_attempted>=budget) exit
                    if (work_state(position)%n_attempted==0) exit
                    attempted=work_state(position)%n_attempted
                    next_attempts=min(budget,attempted+batch)
                    if (global_budget) next_attempts=min(next_attempts,shared_cap-total_spent)
                    if (next_attempts<=attempted) exit
                    test_result=count_parametric_lr_refit(start,index,target,exp_scale,original_y,loglike_data, &
                        simulate,n_reps=next_attempts,seed=stream_seed,confidence_level=level,max_iter=max_iter,tol=tol, &
                        state=work_state(position))
                    if (work_state(position)%n_attempted<=attempted) exit
                end do
            end if
            if (adaptive .and. test_result%status==0) then
                call sequential_bounds(test_result,work_seqlo(position),work_seqhi(position),work_mc_risk(position))
                do while (.not.aware .and. work_seqlo(position)<=alpha .and. work_seqhi(position)>=alpha .and. &
                          test_result%n_reps<budget)
                    next_attempts=min(budget,test_result%n_reps+batch)
                    test_result=count_parametric_lr_refit(start,index,target,exp_scale,original_y,loglike_data, &
                        simulate,n_reps=next_attempts,seed=stream_seed,confidence_level=level,max_iter=max_iter,tol=tol, &
                        state=work_state(position))
                    if (test_result%status/=0) exit
                    call sequential_bounds(test_result,work_seqlo(position),work_seqhi(position),work_mc_risk(position))
                end do
            end if
            call record_one(position,test_result)
        end subroutine evaluate_one

        subroutine resolve_boundary_nulls()
            !! Allocate additional draws to uncertain points next to a candidate
            !! acceptance boundary. No new null is inserted until BOTH neighbors
            !! have opposite certified decisions. Nearby non-boundary points keep
            !! their pilot simulation budget, improving efficiency.
            integer :: edge,position,pass
            logical :: did_extend
            if (global_budget) then
                call resolve_shared_budget()
                return
            end if
            do pass=1,2
                did_extend=.false.
                do edge=1,m-1
                    if (work_status(edge)/=0 .or. work_status(edge+1)/=0) cycle
                    if (work_accepted(edge).eqv.work_accepted(edge+1)) cycle
                    do position=edge,edge+1
                        if (work_certaccept(position).or.work_certreject(position)) cycle
                        do while (work_attempted(position)<budget)
                            call extend_one(position)
                            did_extend=.true.
                            if (work_status(position)/=0) exit
                            if (work_certaccept(position).or.work_certreject(position)) exit
                        end do
                    end do
                end do
                if (.not.did_extend) exit
            end do
        end subroutine resolve_boundary_nulls

        subroutine resolve_shared_budget()
            !! Allocate ONE cached batch at a time under a shared budget.
            !! Spread effort across unresolved candidate boundary nulls;
            !! give priority to those with fewer previous batches, using the
            !! widest provisional boundary as a deterministic tie breaker.
            integer :: edge,position,best,best_calls
            real(dp) :: span,best_span
            do while (total_spent<shared_cap)
                reserve_for_midpoint=0
                if (rounds>0 .and. width_target>0.0_dp .and. &
                    shared_cap-total_spent>=baseline) then
                    do edge=1,m-1
                        if (work_status(edge)/=0 .or. work_status(edge+1)/=0) cycle
                        cert_pair=(work_certaccept(edge).and.work_certreject(edge+1)).or. &
                            (work_certreject(edge).and.work_certaccept(edge+1))
                        if (cert_pair .and. work_grid(edge+1)-work_grid(edge)>width_target) then
                            reserve_for_midpoint=baseline
                            exit
                        end if
                    end do
                end if
                if (shared_cap-total_spent<=reserve_for_midpoint) exit
                best=0
                best_calls=huge(1)
                best_span=-1.0_dp
                do edge=1,m-1
                    if (work_status(edge)/=0 .or. work_status(edge+1)/=0) cycle
                    if (work_accepted(edge).eqv.work_accepted(edge+1)) cycle
                    span=work_grid(edge+1)-work_grid(edge)
                    do position=edge,edge+1
                        if (work_certaccept(position).or.work_certreject(position)) cycle
                        if (.not.work_state(position)%initialized) cycle
                        if (work_attempted(position)>=budget) cycle
                        if (work_priority_calls(position)<best_calls .or. &
                            (work_priority_calls(position)==best_calls .and. span>best_span)) then
                            best=position
                            best_calls=work_priority_calls(position)
                            best_span=span
                        end if
                    end do
                end do
                if (best==0) exit
                call extend_one(best)
                work_priority_calls(best)=work_priority_calls(best)+1
                if (use_checkpoint) call persist_snapshot(phase,round_done)
                if (out%status==5) exit
                if (work_status(best)/=0) cycle
            end do
            reserve_for_midpoint=0
        end subroutine resolve_shared_budget

        subroutine extend_one(position)
            !! Reuse the existing constrained fit and RNG state; the risk
            !! allocation and evaluation order must never change on continuation.
            integer, intent(in) :: position !! existing uncertain null grid index
            integer :: next_n,previous_n
            previous_n=work_state(position)%n_attempted
            if (.not.work_state(position)%initialized .or. previous_n>=budget) return
            next_n=min(budget,previous_n+batch)
            if (global_budget) &
                next_n=min(next_n,previous_n+max(0,shared_cap-total_spent-reserve_for_midpoint))
            if (next_n<=previous_n) return
            target=work_grid(position)
            if (exp_scale) target=log(target)
            test_result=count_parametric_lr_refit(start,index,target,exp_scale,original_y,loglike_data,simulate, &
                n_reps=next_n,seed=work_seed(position),confidence_level=level,max_iter=max_iter,tol=tol, &
                state=work_state(position))
            out%n_priority_batches=out%n_priority_batches+1
            call record_one(position,test_result)
            if (work_state(position)%n_attempted<=previous_n) then
                ! Retain the number actually simulated; an optimizer stall is
                ! not evidence of additional bootstrap replications.
                work_status(position)=4
                work_certaccept(position)=.false.
                work_certreject(position)=.false.
                work_ambiguous(position)=.true.
            end if
        end subroutine extend_one

        subroutine record_one(position,test)
            integer, intent(in) :: position !! existing null grid position
            type(count_parametric_lr_results), intent(in) :: test !! latest incremental fit result
            if (adaptive) then
                work_seqlo(position)=nan_value
                work_seqhi(position)=nan_value
                if (test%status==0) &
                    call sequential_bounds(test,work_seqlo(position),work_seqhi(position),work_mc_risk(position))
            end if
            ! An invalid observed constrained fit generated zero bootstrap data.
            if (global_budget) total_spent=total_spent+max(0, &
                test%n_success+test%n_failed-work_attempted(position))
            work_attempted(position)=test%n_success+test%n_failed
            work_status(position)=test%status
            work_nsuccess(position)=test%n_success
            work_failedrep(position)=test%n_failed
            work_extreme(position)=test%n_extreme
            work_pvalues(position)=nan_value
            work_mcse(position)=nan_value
            work_mclo(position)=nan_value
            work_mchi(position)=nan_value
            work_accepted(position)=.false.
            work_ambiguous(position)=.false.
            work_certaccept(position)=.false.
            work_certreject(position)=.false.
            if (test%status/=0) return
            work_pvalues(position)=test%pvalue
            work_mcse(position)=test%mc_standard_error
            work_mclo(position)=test%mc_ci_lower
            work_mchi(position)=test%mc_ci_upper
            work_accepted(position)=test%pvalue>=alpha
            if (adaptive) then
                work_certaccept(position)=work_seqlo(position)>alpha
                work_certreject(position)=work_seqhi(position)<alpha
                work_ambiguous(position)=.not.(work_certaccept(position).or.work_certreject(position))
            else
                work_ambiguous(position)=.not.test%decision_stable
            end if
        end subroutine record_one

        subroutine sequential_bounds(test,lower,upper,point_risk)
            !! Anytime-valid beta-binomial mixture (or legacy Hoeffding).
            !! All failures are treated as unknown Bernoulli outcomes, not dropped.
            !! Each null receives its own risk allocation when simultaneous.
            type(count_parametric_lr_results), intent(in) :: test !! completed simulated samples
            real(dp), intent(out) :: lower                  !! conservative lower tail bound
            real(dp), intent(out) :: upper                  !! conservative upper tail bound
            real(dp), intent(in) :: point_risk               !! per-null MC error budget
            call count_mc_sequential_bounds(test%n_extreme,test%n_reps,test%n_failed,lower,upper, &
                method=selected_sequence,mc_error_rate=point_risk,nlooks=nlooks)
        end subroutine sequential_bounds
    end function count_invert_parametric_lr

    pure function count_mc_alpha_spend(order,family_risk) result(risk)
        !! Infinite familywise MC-error allocation for adaptively selected nulls.
        !! For all j>=1, delta_j=delta/(j*(j+1)); sum_j delta_j=delta.
        !! A fresh MC stream must be used for each null chosen using earlier
        !! simulated data, otherwise the conditional Ville argument fails.
        integer, intent(in) :: order          !! one-based *evaluation* order
        real(dp), intent(in) :: family_risk  !! overall MC error rate in (0,1)
        real(dp) :: risk                    !! allocated confidence-sequence risk
        real(dp) :: j
        risk=0.0_dp
        if (order<1 .or. .not.ieee_is_finite(family_risk)) return
        if (family_risk<=0.0_dp .or. family_risk>=1.0_dp) return
        j=real(order,dp)
        risk=family_risk/(j*(j+1.0_dp))
    end function count_mc_alpha_spend

    pure function count_mc_stream_seed(seed,order) result(key)
        !! Reproducible distinct Park-Miller initial states keyed by evaluation
        !! serial number; do not share an entire stream with the next null.
        !! Arithmetic is int64 to avoid overflow. Pseudorandom independence is
        !! an assumption of the Monte Carlo calibration, not a PRNG guarantee.
        integer, intent(in) :: seed  !! valid user-provided initial seed
        integer, intent(in) :: order !! one-based global null-evaluation order
        integer :: key              !! Park-Miller seed in [1,2147483646]
        integer(int64), parameter :: modulus=2147483646_int64
        key=int(1_int64+modulo(int(seed,int64)*104729_int64+ &
            int(order,int64)*1000003_int64,modulus))
    end function count_mc_stream_seed

    subroutine count_mc_sequential_bounds(n_extreme,n_attempted,n_failed,lower,upper, &
        method,mc_error_rate,nlooks)
        !! Time-uniform confidence sequence for the underlying LR exceedance rate.
        !! Valid when attempted bootstrap datasets are independent conditional on
        !! the fitted null. A failed refit has an unobserved exceedance indicator.
        !! Lower/upper bracket it by zero/one rather than discarding the failure.
        integer, intent(in) :: n_extreme       !! successful null LR exceedances
        integer, intent(in) :: n_attempted     !! total simulated responses, including failures
        integer, intent(in) :: n_failed        !! failures among the attempted responses
        real(dp), intent(out) :: lower         !! conservative lower bound
        real(dp), intent(out) :: upper         !! conservative upper bound
        character(len=*), optional, intent(in) :: method !! beta_mixture (default) or hoeffding
        real(dp), optional, intent(in) :: mc_error_rate !! total confidence-sequence error, default 0.05
        integer, optional, intent(in) :: nlooks !! planned looks, used only by legacy Hoeffding
        real(dp) :: risk,half_width,dummy_l,dummy_u
        integer :: checks
        character(len=16) :: selection
        lower=0.0_dp
        upper=1.0_dp
        if (n_attempted<1 .or. n_failed<0 .or. n_failed>n_attempted) return
        if (n_extreme<0 .or. n_extreme>n_attempted-n_failed) return
        selection='beta_mixture'
        if (present(method)) selection=trim(adjustl(method))
        risk=0.05_dp
        if (present(mc_error_rate)) risk=mc_error_rate
        if (.not.ieee_is_finite(risk) .or. risk<=0.0_dp .or. risk>=1.0_dp) return
        select case (selection)
        case ('beta_mixture')
            ! Jeffreys Beta(1/2,1/2) prior yields the nonnegative mixture
            ! likelihood-ratio martingale M_n(q) under Bernoulli(q). Ville's
            ! inequality gives simultaneous coverage over ALL n>=1, without
            ! predeclaring a maximum replication count or look schedule.
            ! The unknown ideal success count is ALWAYS in [hits,hits+failed].
            ! For fixed n, the mixture CS endpoints are nondecreasing in the
            ! success count. Hence this envelope contains the (unobservable)
            ! ideal confidence sequence pathwise, at every time n, even when
            ! refits fail adaptively. The full risk applies: NO Bonferroni is
            ! needed and the method stays time-uniform over arbitrary looks.
            call beta_binomial_mixture_cs(n_extreme,n_attempted,risk,lower,dummy_u)
            call beta_binomial_mixture_cs(n_extreme+n_failed,n_attempted,risk,dummy_l,upper)
        case ('hoeffding')
            checks=1
            if (present(nlooks)) checks=nlooks
            if (checks<1) return
            half_width=sqrt(log(2.0_dp*real(checks,dp)/risk)/(2.0_dp*real(n_attempted,dp)))
            lower=max(0.0_dp,real(n_extreme,dp)/real(n_attempted,dp)-half_width)
            upper=min(1.0_dp,real(n_extreme+n_failed,dp)/real(n_attempted,dp)+half_width)
        end select
    end subroutine count_mc_sequential_bounds

    subroutine beta_binomial_mixture_cs(hits,n,risk,lower,upper)
        !! Exact inversion of a Jeffreys-prior beta-binomial mixture e-process.
        !! M_n(q) = B(hits+1/2,n-hits+1/2) /
        !!          (B(1/2,1/2) * q**hits * (1-q)**(n-hits)).
        !! {q : log M_n(q) < log(1/risk)} is an anytime-valid CS via Ville.
        integer, intent(in) :: hits           !! Bernoulli successes, 0 through n
        integer, intent(in) :: n              !! number of independent attempts
        real(dp), intent(in) :: risk         !! total anytime-valid error bound in (0,1)
        real(dp), intent(out) :: lower       !! left endpoint
        real(dp), intent(out) :: upper       !! right endpoint
        integer :: iter
        real(dp) :: pivot,l,r,mid,cutoff,log_integral
        lower=0.0_dp
        upper=1.0_dp
        if (n<=0 .or. hits<0 .or. hits>n) return
        if (.not.ieee_is_finite(risk) .or. risk<=0.0_dp .or. risk>=1.0_dp) return
        cutoff=-log(risk)
        log_integral=log_gamma(real(hits,dp)+0.5_dp)+ &
            log_gamma(real(n-hits,dp)+0.5_dp)-log_gamma(real(n+1,dp))- &
            (2.0_dp*log_gamma(0.5_dp)-log_gamma(1.0_dp))
        pivot=real(hits,dp)/real(n,dp)
        if (hits>0) then
            l=0.0_dp
            r=pivot
            do iter=1,65
                mid=0.5_dp*l+0.5_dp*r
                if (log_mixture(mid)>cutoff) then
                    l=mid
                else
                    r=mid
                end if
            end do
            lower=r
        end if
        if (hits<n) then
            l=pivot
            r=1.0_dp
            do iter=1,65
                mid=0.5_dp*l+0.5_dp*r
                if (log_mixture(mid)>cutoff) then
                    r=mid
                else
                    l=mid
                end if
            end do
            upper=l
        end if
    contains
        pure function log_mixture(q) result(value)
            real(dp), intent(in) :: q  !! trial Bernoulli success probability
            real(dp) :: value         !! log mixture martingale
            if (q<=0.0_dp) then
                value=log_integral
                if (hits>0) value=huge(1.0_dp)
            else if (q>=1.0_dp) then
                value=log_integral
                if (hits<n) value=huge(1.0_dp)
            else
                value=log_integral-real(hits,dp)*log(q)-real(n-hits,dp)*log(1.0_dp-q)
            end if
        end function log_mixture
    end subroutine beta_binomial_mixture_cs

    subroutine mc_wilson_95(nhits,n,lower,upper)
        !! Binomial Wilson interval for the underlying LR tail probability.
        !! Uses raw exceedances, not the +1 Monte Carlo p-value correction.
        integer, intent(in) :: nhits   !! successes among valid independent simulations
        integer, intent(in) :: n       !! valid simulation count, n > 0
        real(dp), intent(out) :: lower !! lower confidence bound, 95%
        real(dp), intent(out) :: upper !! upper confidence bound, 95%
        real(dp), parameter :: z=1.959963984540054_dp
        real(dp) :: phat,denom,center,half,nn
        if (n<=0 .or. nhits<0 .or. nhits>n) then
            lower=0.0_dp
            upper=1.0_dp
            return
        end if
        nn=real(n,dp)
        phat=real(nhits,dp)/nn
        denom=1.0_dp+z*z/nn
        center=(phat+0.5_dp*z*z/nn)/denom
        half=z*sqrt(phat*(1.0_dp-phat)/nn+0.25_dp*z*z/(nn*nn))/denom
        lower=max(0.0_dp,center-half)
        upper=min(1.0_dp,center+half)
    end subroutine mc_wilson_95

    subroutine count_simulate_model(theta,x,z,off,model,zero_nb,rng,y,valid,pzero,inflation)
        !! Simulate independent ZIP, ZINB-P or hurdle count outcomes under a
        !! fixed internal-scale parameter vector; no approximate normal count draws.
        real(dp), intent(in) :: theta(:)        !! internal parameter vector
        real(dp), intent(in) :: x(:,:)          !! count design, n by k
        real(dp), intent(in) :: z(:,:)          !! zero/inflation design, n by q
        real(dp), intent(in) :: off(:)          !! log-offset plus log-exposure, n
        character(len=*), intent(in) :: model  !! zip, zinb1, zinb2, hpoisson or hnb2
        logical, intent(in) :: zero_nb         !! use NB2 censored zero gate (hurdle only)
        integer, intent(inout) :: rng          !! Park-Miller RNG state
        real(dp), allocatable, intent(out) :: y(:) !! simulated nonnegative integer counts
        logical, intent(out) :: valid          !! false if parameters/sampling are unsafe
        integer, optional, intent(in) :: pzero !! gate NB power, default 2 when zero_nb
        character(len=*), optional, intent(in) :: inflation !! logit or probit for zero-inflated models
        real(dp) :: mu,eta_gate,eta_count,pi0,alpha0,alpha_count,lambda,u,p0
        integer :: n,k,q,i,ibeta,nextra,j,kdraw,pz
        logical :: hurdle,ok,probit
        valid=.false.
        probit=.false.
        if (present(inflation)) then
            if (inflation/='logit'.and.inflation/='probit') return
            probit=inflation=='probit'
        end if
        n=size(x,1)
        k=size(x,2)
        q=size(z,2)
        if (n<1 .or. size(z,1)/=n .or. size(off)/=n) return
        if (.not. all(ieee_is_finite(theta)) .or. .not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(z)) .or. .not. all(ieee_is_finite(off))) return
        hurdle=model=='hpoisson' .or. model=='hnb2' .or. model=='hnb1'
        pz=2
        if (present(pzero)) pz=pzero
        if (zero_nb .and. pz/=1 .and. pz/=2) return
        if (.not. hurdle .and. model/='zip' .and. model/='zinb2' .and. model/='zinb1') return
        nextra=0
        if (hurdle .and. zero_nb) nextra=1
        ibeta=q+nextra+1
        j=ibeta+k-1
        if (size(theta)/=j+merge(1,0,model=='hnb1' .or. model=='hnb2' .or. model=='zinb2' .or. model=='zinb1')) return
        alpha0=0.0_dp
        alpha_count=0.0_dp
        if (nextra==1) then
            if (theta(q+1)<-12.0_dp .or. theta(q+1)>5.0_dp) return
            alpha0=exp(theta(q+1))
        end if
        if (model=='hnb1' .or. model=='hnb2' .or. model=='zinb2' .or. model=='zinb1') then
            if (theta(j+1)<-12.0_dp .or. theta(j+1)>5.0_dp) return
            alpha_count=exp(theta(j+1))
        end if
        allocate(y(n))
        do i=1,n
            eta_gate=dot_product(z(i,:),theta(1:q))
            eta_count=dot_product(x(i,:),theta(ibeta:j))+off(i)
            if (hurdle) eta_gate=eta_gate+off(i)
            if (.not. ieee_is_finite(eta_gate) .or. .not. ieee_is_finite(eta_count)) return
            if (abs(eta_count)>24.0_dp .or. abs(eta_gate)>24.0_dp) return
            mu=exp(eta_count)
            if (mu>1.0e6_dp) return ! bound the sampling domain
            call next_uniform(rng,u)
            if (hurdle) then
                lambda=exp(eta_gate)
                if (alpha0==0.0_dp) then
                    p0=exp(-lambda)
                else if (pz==1) then
                    p0=exp(-lambda*log(1.0_dp+alpha0)/alpha0)
                else
                    p0=exp(-log(1.0_dp+alpha0*lambda)/alpha0)
                end if
                if (u<p0) then
                    y(i)=0.0_dp
                    cycle
                end if
                if (model=='hnb1') then
                    call draw_zero_truncated(mu,alpha_count/mu,rng,kdraw,ok)
                else
                    call draw_zero_truncated(mu,alpha_count,rng,kdraw,ok)
                end if
            else
                if (probit) then
                    pi0=0.5_dp*erfc(-eta_gate/sqrt(2.0_dp))
                else if (eta_gate>=0.0_dp) then
                    pi0=1.0_dp/(1.0_dp+exp(-eta_gate))
                else
                    pi0=exp(eta_gate)/(1.0_dp+exp(eta_gate))
                end if
                if (u<pi0) then
                    y(i)=0.0_dp
                    cycle
                end if
                if (model=='zinb1') then
                    call draw_base_count(mu,alpha_count/mu,rng,kdraw,ok)
                else
                    call draw_base_count(mu,alpha_count,rng,kdraw,ok)
                end if
            end if
            if (.not. ok) return
            y(i)=real(kdraw,dp)
        end do
        valid=.true.
    end subroutine count_simulate_model

    subroutine draw_zero_truncated(mu,alpha,rng,k,valid)
        !! Draw base count conditional on Y>0. Use inverted conditional
        !! recurrence for tiny means to avoid potentially huge rejection costs.
        real(dp), intent(in) :: mu               !! unconditional count mean
        real(dp), intent(in) :: alpha            !! NB2 dispersion; zero for Poisson
        integer, intent(inout) :: rng            !! local RNG state
        integer, intent(out) :: k                !! strictly positive count
        logical, intent(out) :: valid            !! true if sampled
        real(dp) :: logp0,p0,pone,pk,u,cdf,r,q
        integer :: attempt
        valid=.false.
        k=0
        if (mu<=0.1_dp) then
            if (alpha==0.0_dp) then
                logp0=-mu
                pone=exp(logp0)*mu
            else
                logp0=-log(1.0_dp+alpha*mu)/alpha
                pone=exp(logp0)*mu/(1.0_dp+alpha*mu)
            end if
            p0=exp(logp0)
            r=1.0_dp
            if (abs(logp0)<1.0e-4_dp) then
                ! Stable 1-exp(t) at small negative t.
                r=-logp0*(1.0_dp+0.5_dp*logp0+logp0**2/6.0_dp+logp0**3/24.0_dp)
            else
                r=1.0_dp-p0
            end if
            if (r<=0.0_dp) return
            call next_uniform(rng,u)
            pk=pone/r
            cdf=pk
            k=1
            do while (u>cdf .and. k<100000)
                if (alpha==0.0_dp) then
                    pk=pk*mu/real(k+1,dp)
                else
                    q=alpha*mu/(1.0_dp+alpha*mu)
                    pk=pk*(real(k,dp)+1.0_dp/alpha)*q/real(k+1,dp)
                end if
                k=k+1
                cdf=cdf+pk
            end do
            valid=(k<100000)
            return
        end if
        do attempt=1,100000
            call draw_base_count(mu,alpha,rng,k,valid)
            if (.not. valid) return
            if (k>0) return
        end do
        valid=.false.
    end subroutine draw_zero_truncated

    subroutine draw_base_count(mu,alpha,rng,k,valid)
        !! Exact Poisson sampler (Knuth/PTRS) or gamma-Poisson NB2 mixture.
        real(dp), intent(in) :: mu               !! nonnegative mean
        real(dp), intent(in) :: alpha            !! NB2 dispersion; zero for Poisson
        integer, intent(inout) :: rng            !! local RNG state
        integer, intent(out) :: k                !! sampled count
        logical, intent(out) :: valid            !! sampling succeeded
        real(dp) :: rate,shape,gamma_value
        valid=.false.
        k=0
        rate=mu
        if (alpha>0.0_dp) then
            shape=1.0_dp/alpha
            call draw_gamma(shape,rng,gamma_value,valid)
            if (.not. valid) return
            rate=alpha*mu*gamma_value
        end if
        call draw_poisson(rate,rng,k,valid)
    end subroutine draw_base_count

    subroutine draw_poisson(lambda,rng,k,valid)
        !! Knuth below 30; PTRS transformed rejection above (Hörmann 1993).
        real(dp), intent(in) :: lambda            !! Poisson mean
        integer, intent(inout) :: rng            !! RNG state
        integer, intent(out) :: k                 !! sampled count
        logical, intent(out) :: valid            !! true for finite safe count
        real(dp) :: product,u,v,l,b,a,inv_alpha,vr,us,trial,threshold
        integer :: attempt
        valid=.false.
        k=0
        if (.not. ieee_is_finite(lambda) .or. lambda<0.0_dp) return
        if (lambda==0.0_dp) then
            valid=.true.
            return
        end if
        if (lambda>1.0e7_dp) return
        if (lambda<30.0_dp) then
            l=exp(-lambda)
            product=1.0_dp
            do
                call next_uniform(rng,u)
                product=product*u
                if (product<=l) exit
                k=k+1
            end do
            valid=.true.
            return
        end if
        b=0.931_dp+2.53_dp*sqrt(lambda)
        a=-0.059_dp+0.02483_dp*b
        inv_alpha=1.1239_dp+1.1328_dp/(b-3.4_dp)
        vr=0.9277_dp-3.6224_dp/(b-2.0_dp)
        do attempt=1,100000
            call next_uniform(rng,u)
            call next_uniform(rng,v)
            u=u-0.5_dp
            us=0.5_dp-abs(u)
            if (us<=0.0_dp) cycle
            trial=(2.0_dp*a/us+b)*u+lambda+0.43_dp
            if (trial<0.0_dp .or. trial>real(huge(k)-1,dp)) cycle
            k=int(floor(trial))
            if (us>=0.07_dp .and. v<=vr) then
                valid=.true.
                return
            end if
            if (us<0.013_dp .and. v>us) cycle
            threshold=-lambda+real(k,dp)*log(lambda)-log_gamma(real(k,dp)+1.0_dp)
            if (log(v*inv_alpha/(a/(us*us)+b))<=threshold) then
                valid=.true.
                return
            end if
        end do
    end subroutine draw_poisson

    subroutine draw_gamma(shape,rng,value,valid)
        !! Marsaglia-Tsang shape/rate representation: Gamma(shape, scale=1).
        real(dp), intent(in) :: shape            !! strictly positive shape
        integer, intent(inout) :: rng            !! RNG state
        real(dp), intent(out) :: value           !! gamma variate, unit scale
        logical, intent(out) :: valid            !! true if sampled
        real(dp) :: d,c,z,v,u1,u2,extra
        integer :: attempt
        valid=.false.
        value=0.0_dp
        if (shape<=0.0_dp .or. .not. ieee_is_finite(shape)) return
        extra=1.0_dp
        if (shape<1.0_dp) then
            call next_uniform(rng,u1)
            extra=u1**(1.0_dp/shape)
            d=shape+1.0_dp-1.0_dp/3.0_dp
        else
            d=shape-1.0_dp/3.0_dp
        end if
        c=1.0_dp/sqrt(9.0_dp*d)
        do attempt=1,100000
            call next_uniform(rng,u1)
            call next_uniform(rng,u2)
            z=sqrt(-2.0_dp*log(u1))*cos(2.0_dp*acos(-1.0_dp)*u2)
            v=1.0_dp+c*z
            if (v<=0.0_dp) cycle
            v=v*v*v
            call next_uniform(rng,u1)
            if (u1<1.0_dp-0.0331_dp*z**4 .or. &
                log(u1)<0.5_dp*z*z+d*(1.0_dp-v+log(v))) then
                value=extra*d*v
                valid=ieee_is_finite(value) .and. value>=0.0_dp
                return
            end if
        end do
    end subroutine draw_gamma

    subroutine refitted_cluster_se(loglike,theta,index,exp_scale,groups,weights,cluster_weights,se,valid_se)
        !! Numerically differentiate the REWEIGHTED analytic likelihood score.
        !! Sandwich bread and cluster meat are both evaluated at each refitted
        !! parameter vector; no reuse of original-fit covariance is allowed.
        procedure(count_loglike_callback) :: loglike !! analytic scores and individual scores
        real(dp), intent(in) :: theta(:)       !! weighted unrestricted internal coordinates
        integer, intent(in) :: index           !! tested parameter index
        logical, intent(in) :: exp_scale       !! report dispersion on positive alpha scale
        integer, intent(in) :: groups(:)       !! original signed cluster IDs
        real(dp), intent(in) :: weights(:)     !! (n) 0 or 2 cluster-level likelihood weights
        real(dp), intent(in) :: cluster_weights(:) !! (G) 0 or 2 for distinct groups
        real(dp), intent(out) :: se           !! robust SE on reported parameter scale
        logical, intent(out) :: valid_se     !! covariance is finite and positive
        real(dp), allocatable :: hess(:,:),bread(:,:),cov(:,:),trial(:), &
            score_p(:),score_m(:),score(:),score_ind(:,:),grouped(:,:),centered(:,:)
        integer, allocatable :: labels(:)
        real(dp) :: h,ll,scale
        integer :: i,j,p,n_active,g_active,n,ng,g
        logical :: ok
        valid_se=.false.
        se=0.0_dp
        p=size(theta)
        n=size(groups)
        n_active=count(weights>0.0_dp)
        g_active=count(cluster_weights>0.0_dp)
        if (n_active<=p .or. g_active<2) return
        if (size(weights)/=n) return
        allocate(hess(p,p),trial(p))
        do j=1,p
            h=max(1.0e-5_dp,1.0e-4_dp*max(1.0_dp,abs(theta(j))))
            trial=theta
            trial(j)=theta(j)+h
            call loglike(trial,ll,score,ok,score_ind)
            if (.not. ok) return
            if (size(score_ind,1)/=n .or. size(score_ind,2)/=p) return
            score_p=matmul(weights,score_ind)
            trial(j)=theta(j)-h
            call loglike(trial,ll,score,ok,score_ind)
            if (.not. ok) return
            if (size(score_ind,1)/=n .or. size(score_ind,2)/=p) return
            score_m=matmul(weights,score_ind)
            hess(:,j)=-(score_p-score_m)/(2.0_dp*h)
        end do
        hess=0.5_dp*(hess+transpose(hess))
        if (.not. all(ieee_is_finite(hess))) return
        call inverse_positive_definite(hess,bread,ok)
        if (.not. ok) return
        call loglike(theta,ll,score,ok,score_ind)
        if (.not. ok) return
        ! The penalized weighted-refit score has a constant null-score tilt,
        ! so the weighted raw cluster scores do not generally sum to zero.
        ! Center them to obtain cluster contributions to the *adjusted*
        ! estimating equations. Both absent and selected clusters matter.
        ng=size(cluster_weights)
        allocate(grouped(ng,p),labels(ng))
        grouped=0.0_dp
        g_active=0
        do i=1,n
            do g=1,g_active
                if (labels(g)==groups(i)) exit
            end do
            if (g>g_active) then
                g_active=g_active+1
                labels(g_active)=groups(i)
            end if
            grouped(g,:)=grouped(g,:)+weights(i)*score_ind(i,:)
        end do
        if (g_active/=ng) return
        grouped=grouped-spread(sum(grouped,dim=1)/real(ng,dp),1,ng)
        centered=matmul(grouped,bread)
        cov=matmul(transpose(centered),centered)
        ! CR1 uses the original independent clusters and observations.
        scale=real(ng,dp)/real(ng-1,dp) * &
            real(n-1,dp)/real(n-p,dp)
        cov=cov*scale
        if (.not. all(ieee_is_finite(cov))) return
        if (cov(index,index)<=0.0_dp) return
        se=sqrt(cov(index,index))
        if (exp_scale) se=exp(theta(index))*se
        valid_se=ieee_is_finite(se) .and. se>0.0_dp
    end subroutine refitted_cluster_se

    subroutine refitted_cluster_contrast(loglike,theta,restriction,groups,weights, &
        cluster_weights,contrast_cov,valid_cov)
        !! Full CR1 sandwich in the INTERNAL coordinates of a weighted null-score
        !! corrected refit. All original clusters participate in score centering;
        !! restrictions must exclude internally log-transformed dispersion columns.
        procedure(count_loglike_callback) :: loglike !! log likelihood with analytic individual scores
        real(dp), intent(in) :: theta(:)             !! (p) refitted internal coefficients
        real(dp), intent(in) :: restriction(:,:)     !! (q,p) linear regression contrasts
        integer, intent(in) :: groups(:)            !! (n) original independent cluster IDs
        real(dp), intent(in) :: weights(:)          !! (n) nonnegative likelihood weights
        real(dp), intent(in) :: cluster_weights(:)  !! (G) group weights in first-occurrence order
        real(dp), allocatable, intent(out) :: contrast_cov(:,:) !! (q,q) refitted CR1 sandwich
        logical, intent(out) :: valid_cov          !! finite positive-definite contrast covariance
        real(dp), allocatable :: hess(:,:),bread(:,:),trial(:),score(:),score_ind(:,:), &
            score_p(:),score_m(:),grouped(:,:),proj(:,:),cov(:,:)
        integer, allocatable :: labels(:)
        real(dp) :: h,ll,scale
        integer :: p,n,ng,i,j,g,n_found
        logical :: ok
        valid_cov=.false.
        p=size(theta)
        n=size(groups)
        ng=size(cluster_weights)
        if (p<1 .or. n<=p .or. ng<=2 .or. size(weights)/=n) return
        if (size(restriction,2)/=p .or. size(restriction,1)<1) return
        if (count(weights>0.0_dp)<=p .or. count(cluster_weights>0.0_dp)<2) return
        if (.not.all(ieee_is_finite(weights))) return
        allocate(hess(p,p),trial(p))
        do j=1,p
            h=max(1.0e-5_dp,1.0e-4_dp*max(1.0_dp,abs(theta(j))))
            trial=theta
            trial(j)=theta(j)+h
            call loglike(trial,ll,score,ok,score_ind)
            if (.not.ok) return
            if (size(score_ind,1)/=n .or. size(score_ind,2)/=p) return
            score_p=matmul(weights,score_ind)
            trial(j)=theta(j)-h
            call loglike(trial,ll,score,ok,score_ind)
            if (.not.ok) return
            if (size(score_ind,1)/=n .or. size(score_ind,2)/=p) return
            score_m=matmul(weights,score_ind)
            hess(:,j)=-(score_p-score_m)/(2.0_dp*h)
        end do
        hess=0.5_dp*(hess+transpose(hess))
        if (.not.all(ieee_is_finite(hess))) return
        call inverse_positive_definite(hess,bread,ok)
        if (.not.ok) return
        call loglike(theta,ll,score,ok,score_ind)
        if (.not.ok) return
        if (size(score_ind,1)/=n .or. size(score_ind,2)/=p) return
        allocate(grouped(ng,p),labels(ng))
        grouped=0.0_dp
        n_found=0
        do i=1,n
            do g=1,n_found
                if (labels(g)==groups(i)) exit
            end do
            if (g>n_found) then
                n_found=n_found+1
                if (n_found>ng) return
                labels(n_found)=groups(i)
            end if
            grouped(g,:)=grouped(g,:)+weights(i)*score_ind(i,:)
        end do
        if (n_found/=ng) return
        ! The null-score tilt makes the weighted raw score sum nonzero.
        ! Center each independent cluster contribution to the adjusted score.
        grouped=grouped-spread(sum(grouped,dim=1)/real(ng,dp),1,ng)
        proj=matmul(matmul(grouped,bread),transpose(restriction))
        scale=real(ng,dp)/real(ng-1,dp)*real(n-1,dp)/real(n-p,dp)
        cov=matmul(transpose(proj),proj)*scale
        cov=0.5_dp*(cov+transpose(cov))
        if (.not.all(ieee_is_finite(cov))) return
        block
            real(dp), allocatable :: inv(:,:)
            call inverse_positive_definite(cov,inv,ok)
        end block
        if (.not.ok) return
        contrast_cov=cov
        valid_cov=.true.
    end subroutine refitted_cluster_contrast

    subroutine inverse_positive_definite(a,ainv,valid)
        !! Cholesky solve with explicit finite/positive pivot checks. Avoids
        !! quietly inverting an indefinite or singular observed information.
        real(dp), intent(in) :: a(:,:)        !! symmetric information matrix
        real(dp), allocatable, intent(out) :: ainv(:,:) !! inverse, only valid on success
        logical, intent(out) :: valid         !! true when positive-definite and finite
        real(dp), allocatable :: lower(:,:),y(:),x(:)
        real(dp) :: pivot,eps
        integer :: i,j,k,n
        n=size(a,1)
        valid=.false.
        if (size(a,2)/=n) return
        if (.not. all(ieee_is_finite(a))) return
        allocate(lower(n,n),ainv(n,n),y(n),x(n))
        lower=0.0_dp
        ainv=0.0_dp
        eps=1.0e-11_dp*max(1.0_dp,maxval(abs(a)))
        do i=1,n
            do j=1,i
                pivot=a(i,j)
                do k=1,j-1
                    pivot=pivot-lower(i,k)*lower(j,k)
                end do
                if (i==j) then
                    if (.not. ieee_is_finite(pivot) .or. pivot<=eps) return
                    lower(i,j)=sqrt(pivot)
                else
                    lower(i,j)=pivot/lower(j,j)
                end if
            end do
        end do
        do k=1,n
            y=0.0_dp
            x=0.0_dp
            do i=1,n
                pivot=0.0_dp
                if (i==k) pivot=1.0_dp
                do j=1,i-1
                    pivot=pivot-lower(i,j)*y(j)
                end do
                y(i)=pivot/lower(i,i)
            end do
            do i=n,1,-1
                pivot=y(i)
                do j=i+1,n
                    pivot=pivot-lower(j,i)*x(j)
                end do
                x(i)=pivot/lower(i,i)
            end do
            ainv(:,k)=x
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
        valid=all(ieee_is_finite(ainv))
    end subroutine inverse_positive_definite

    subroutine optimize_callback(loglike,theta,tilt,fixed_index,fixed_value,maxit,tol,gradnorm,success,weights)
        !! Damped BFGS over the free coordinates, with optional fixed coefficient.
        procedure(count_loglike_callback) :: loglike   !! likelihood and analytic score
        real(dp), intent(inout) :: theta(:)          !! initial/final internal parameters
        real(dp), intent(in) :: tilt(:)              !! constant perturbation of loglike gradient
        integer, intent(in) :: fixed_index          !! zero for unrestricted, otherwise fixed coordinate
        real(dp), intent(in) :: fixed_value          !! value when fixed_index > 0
        integer, intent(in) :: maxit                 !! maximum BFGS updates
        real(dp), intent(in) :: tol                  !! convergence tolerance
        real(dp), intent(out) :: gradnorm            !! final free-score maximum
        logical, intent(out) :: success              !! optimizer converged
        real(dp), optional, intent(in) :: weights(:)    !! (n) nonnegative cluster likelihood weights
        integer, allocatable :: free(:)
        real(dp), allocatable :: hinv(:,:),identity(:,:),tmp(:,:),direction(:),g(:),gnew(:), &
            trial(:),stepvec(:),delta(:),score(:),score_new(:),baseline(:),score_obs(:,:),ll_obs(:)
        real(dp) :: ll,llnew,step,deriv,ys,rho,obj,objnew
        integer :: i,j,k,it,attempt,p
        logical :: valid,valid_new,accepted
        p=size(theta)
        k=p
        if (fixed_index>0) k=p-1
        allocate(free(k),identity(k,k),hinv(k,k))
        j=0
        do i=1,p
            if (i==fixed_index) cycle
            j=j+1
            free(j)=i
        end do
        identity=0.0_dp
        do i=1,k
            identity(i,i)=1.0_dp
        end do
        hinv=identity
        if (fixed_index>0) theta(fixed_index)=fixed_value
        baseline=theta
        success=.false.
        gradnorm=huge(1.0_dp)
        call weighted_loglike(theta,ll,score,valid)
        if (.not. valid) return
        obj=ll+dot_product(tilt,theta-baseline)
        g=-score(free)-tilt(free)
        do it=1,maxit
            gradnorm=maxval(abs(g))
            if (gradnorm<=tol) then
                success=.true.
                return
            end if
            direction=-matmul(hinv,g)
            deriv=dot_product(g,direction)
            if (deriv>=-1.0e-13_dp*max(1.0_dp,dot_product(g,g))) then
                hinv=identity
                direction=-g
                deriv=-dot_product(g,g)
            end if
            step=1.0_dp
            accepted=.false.
            do attempt=1,55
                trial=theta
                trial(free)=theta(free)+step*direction
                call weighted_loglike(trial,llnew,score_new,valid_new)
                if (valid_new) then
                    objnew=llnew+dot_product(tilt,trial-baseline)
                    if (-objnew<=-obj+1.0e-4_dp*step*deriv) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not. accepted) then
                if (gradnorm<=max(tol,1.0e-5_dp)) success=.true.
                return
            end if
            gnew=-score_new(free)-tilt(free)
            stepvec=trial(free)-theta(free)
            delta=gnew-g
            ys=dot_product(delta,stepvec)
            if (ys>1.0e-13_dp*max(1.0_dp,sqrt(dot_product(delta,delta)*dot_product(stepvec,stepvec)))) then
                rho=1.0_dp/ys
                tmp=identity-rho*spread(stepvec,2,k)*spread(delta,1,k)
                hinv=matmul(tmp,matmul(hinv,transpose(tmp)))+rho*spread(stepvec,2,k)*spread(stepvec,1,k)
            else
                hinv=identity
            end if
            theta=trial
            obj=objnew
            g=gnew
            if (maxval(abs(stepvec))<=2.0e-11_dp*(1.0_dp+maxval(abs(theta(free)))) .and. &
                maxval(abs(g))<=max(tol,1.0e-5_dp)) then
                success=.true.
                gradnorm=maxval(abs(g))
                return
            end if
        end do
        gradnorm=maxval(abs(g))
        if (gradnorm<=tol) success=.true.
    contains
        subroutine weighted_loglike(coef,ll_value,grad,valid_value)
            real(dp), intent(in) :: coef(:)               !! trial coefficients
            real(dp), intent(out) :: ll_value             !! weighted log likelihood
            real(dp), allocatable, intent(out) :: grad(:)  !! weighted likelihood score
            logical, intent(out) :: valid_value           !! admissible trial
            if (present(weights)) then
                call loglike(coef,ll_value,grad,valid_value,score_obs,ll_obs)
                if (.not. valid_value) return
                if (size(weights)/=size(ll_obs)) then
                    valid_value=.false.
                    return
                end if
                ll_value=dot_product(weights,ll_obs)
                grad=matmul(weights,score_obs)
            else
                call loglike(coef,ll_value,grad,valid_value)
            end if
        end subroutine weighted_loglike
    end subroutine optimize_callback

    subroutine next_uniform(state,value)
        !! Schrage Park-Miller RNG; does not affect Fortran random_number state.
        integer, intent(inout) :: state             !! Park-Miller seed
        real(dp), intent(out) :: value              !! uniform (0,1)
        integer :: hi,lo,t
        hi=state/127773
        lo=mod(state,127773)
        t=16807*lo-2836*hi
        if (t<=0) t=t+2147483647
        state=t
        value=real(state,dp)/2147483647.0_dp
    end subroutine next_uniform

    subroutine sort_ascending(a)
        !! Insertion sort; number of bootstrap draws is moderate.
        real(dp), intent(inout) :: a(:)             !! sorted in place
        integer :: i,j
        real(dp) :: v
        do i=2,size(a)
            v=a(i)
            j=i-1
            do while(j>=1)
                if (a(j)<=v) exit
                a(j+1)=a(j)
                j=j-1
            end do
            a(j+1)=v
        end do
    end subroutine sort_ascending

    subroutine write_ci_checkpoint(path,start,y,context,initial_grid,index,exp_scale,seed,limit,tolerance, &
        baseline,budget,batch,rounds,level,width,risk,sequence,control,snapshot,ok,message)
        !! Persist the COMPLETE adaptive inversion, not just one null hypothesis.
        !! The previous alternating slot survives any incomplete replacement.
        character(len=*), intent(in) :: path !! checkpoint base filename, excluding .0/.1
        real(dp), intent(in) :: start(:) !! fitted internal coefficients
        real(dp), intent(in) :: y(:) !! observed count responses
        real(dp), intent(in) :: context(:) !! complete model signature, including design and offsets
        real(dp), intent(in) :: initial_grid(:) !! original user-supplied test grid
        integer, intent(in) :: index !! parameter tested, one-based
        logical, intent(in) :: exp_scale !! true when tested dispersion is log-transformed
        integer, intent(in) :: seed !! original random seed
        integer, intent(in) :: limit !! optimizer iteration limit
        real(dp), intent(in) :: tolerance !! optimizer tolerance
        integer, intent(in) :: baseline !! pilot replicates per null
        integer, intent(in) :: budget !! per-null replicate cap
        integer, intent(in) :: batch !! incremental replicate count
        integer, intent(in) :: rounds !! maximum midpoint refinement rounds
        real(dp), intent(in) :: level !! confidence level
        real(dp), intent(in) :: width !! requested boundary bracket width
        real(dp), intent(in) :: risk !! simultaneous MC error budget
        character(len=*), intent(in) :: sequence !! beta_mixture or hoeffding
        character(len=*), intent(in) :: control !! simultaneous
        type(count_ci_checkpoint_state), intent(inout) :: snapshot !! state saved as one coherent generation
        logical, intent(out) :: ok !! file was flushed and checksum written
        character(len=*), intent(out) :: message !! failure or OK
        character(len=24), parameter :: magic='SMF-CI-CHECKPOINT-0001'
        character(len=:), allocatable :: filename
        integer :: unit,ios,i,generation,slot
        integer(int64) :: digest
        character(len=16) :: trimmed_sequence,trimmed_control
        logical :: checked
        ok=.false.
        message='CI checkpoint: failed to write state'
        if (snapshot%m<1 .or. snapshot%total_spent/=sum(snapshot%attempted)) then
            message='CI checkpoint: inconsistent attempted simulation count'
            return
        end if
        trimmed_sequence=sequence
        trimmed_control=control
        generation=snapshot%generation+1
        slot=mod(generation,2)
        filename=trim(path)//'.'//achar(iachar('0')+slot)
        open(newunit=unit,file=filename,status='replace',access='stream',form='unformatted', &
            action='write',iostat=ios)
        if (ios/=0) return
        write(unit,iostat=ios) magic
        if (ios==0) write(unit,iostat=ios) generation,snapshot%phase,snapshot%round_done, &
            snapshot%m,snapshot%eval_serial,snapshot%total_spent,snapshot%n_priority_batches, &
            snapshot%n_blocked_refinements,snapshot%n_budget_skipped_refinements,snapshot%saved_shared_cap
        if (ios==0) write(unit,iostat=ios) size(initial_grid),size(start),size(y),size(context), &
            baseline,budget,batch,rounds,index,seed,limit
        if (ios==0) write(unit,iostat=ios) exp_scale,level,width,risk,tolerance, &
            trimmed_sequence,trimmed_control
        if (ios==0) write(unit,iostat=ios) start,y,context,initial_grid
        if (ios==0) write(unit,iostat=ios) snapshot%grid,snapshot%pvalues,snapshot%mcse, &
            snapshot%mclo,snapshot%mchi,snapshot%seqlo,snapshot%seqhi,snapshot%risk
        if (ios==0) write(unit,iostat=ios) snapshot%status,snapshot%nsuccess,snapshot%extreme, &
            snapshot%failedrep,snapshot%attempted,snapshot%eval_order,snapshot%seed,snapshot%priority
        if (ios==0) write(unit,iostat=ios) snapshot%accepted,snapshot%ambiguous, &
            snapshot%certaccept,snapshot%certreject
        do i=1,snapshot%m
            if (ios/=0) exit
            write(unit,iostat=ios) snapshot%state(i)%initialized
            if (ios/=0) exit
            if (.not.snapshot%state(i)%initialized) cycle
            if (ios==0) write(unit,iostat=ios) snapshot%state(i)%exp_scale, &
                snapshot%state(i)%parameter_index,snapshot%state(i)%initial_seed, &
                snapshot%state(i)%rng_state,snapshot%state(i)%n_attempted, &
                snapshot%state(i)%n_success,snapshot%state(i)%generation
            if (ios==0) write(unit,iostat=ios) snapshot%state(i)%null_internal, &
                snapshot%state(i)%observed_lr,snapshot%state(i)%restricted_llf, &
                snapshot%state(i)%unrestricted_llf
            if (ios==0) write(unit,iostat=ios) snapshot%state(i)%restricted_theta, &
                snapshot%state(i)%attempt_lr(:snapshot%state(i)%n_attempted)
        end do
        if (ios==0) flush(unit,iostat=ios)
        if (ios/=0) then
            close(unit,status='delete',iostat=ios)
            return
        end if
        close(unit,iostat=ios)
        if (ios/=0) return
        call ci_checksum(filename,.false.,checked,digest)
        if (.not.checked) return
        open(newunit=unit,file=filename,status='old',position='append',access='stream', &
            form='unformatted',action='write',iostat=ios)
        if (ios/=0) return
        write(unit,iostat=ios) digest
        if (ios==0) flush(unit,iostat=ios)
        close(unit)
        if (ios/=0) return
        snapshot%generation=generation
        ok=.true.
        message='OK'
    end subroutine write_ci_checkpoint

    subroutine read_ci_checkpoint(path,start,y,context,initial_grid,index,exp_scale,seed,limit,tolerance, &
        baseline,budget,batch,rounds,level,width,risk,sequence,control,requested_cap,snapshot,ok,message)
        !! Pick newest fully checksummed checkpoint that matches model and settings.
        !! A newer torn-write slot is ignored in favor of the prior generation.
        character(len=*), intent(in) :: path !! checkpoint base filename
        real(dp), intent(in) :: start(:) !! fitted internal coefficients
        real(dp), intent(in) :: y(:) !! original response
        real(dp), intent(in) :: context(:) !! design, exposure and model family signature
        real(dp), intent(in) :: initial_grid(:) !! original proposed nulls
        integer, intent(in) :: index !! parameter position
        logical, intent(in) :: exp_scale !! report dispersion in exponentiated coordinates
        integer, intent(in) :: seed !! original random seed
        integer, intent(in) :: limit !! optimization iterations
        real(dp), intent(in) :: tolerance !! optimization tolerance
        integer, intent(in) :: baseline !! pilot simulations
        integer, intent(in) :: budget !! maximum per-null simulations
        integer, intent(in) :: batch !! extra batch size
        integer, intent(in) :: rounds !! number of midpoint passes
        real(dp), intent(in) :: level !! confidence level
        real(dp), intent(in) :: width !! boundary width
        real(dp), intent(in) :: risk !! familywise MC risk
        character(len=*), intent(in) :: sequence !! MC confidence sequence type
        character(len=*), intent(in) :: control !! pointwise or simultaneous
        integer, intent(in) :: requested_cap !! max_total_reps for current execution
        type(count_ci_checkpoint_state), intent(out) :: snapshot !! most recent matching saved state
        logical, intent(out) :: ok !! at least one valid matching generation was found
        character(len=*), intent(out) :: message !! status
        character(len=24), parameter :: magic='SMF-CI-CHECKPOINT-0001'
        character(len=24) :: read_magic
        character(len=16) :: stored_sequence,stored_control
        character(len=:), allocatable :: filename
        real(dp), allocatable :: stored_start(:),stored_y(:),stored_context(:),stored_grid(:)
        type(count_ci_checkpoint_state) :: candidate
        integer :: slot,unit,ios,n0,p,ny,nc,sbaseline,sbudget,sbatch,srounds,sindex,sseed,slimit,i,na,ns
        integer :: previous_gen
        real(dp) :: slevel,swidth,srisk,stolerance
        logical :: exists,valid_digest,stored_scale,valid_state
        integer(int64) :: digest
        ok=.false.
        previous_gen=0
        message='CI checkpoint: missing, damaged, or inconsistent model/options'
        do slot=0,1
            filename=trim(path)//'.'//achar(iachar('0')+slot)
            inquire(file=filename,exist=exists,iostat=ios)
            if (ios/=0 .or. .not.exists) cycle
            call ci_checksum(filename,.true.,valid_digest,digest)
            if (.not.valid_digest) cycle
            open(newunit=unit,file=filename,status='old',access='stream',form='unformatted', &
                action='read',iostat=ios)
            if (ios/=0) cycle
            read(unit,iostat=ios) read_magic
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (read_magic/=magic) then
                close(unit)
                cycle
            end if
            candidate=count_ci_checkpoint_state()
            read(unit,iostat=ios) candidate%generation,candidate%phase,candidate%round_done, &
                candidate%m,candidate%eval_serial,candidate%total_spent,candidate%n_priority_batches, &
                candidate%n_blocked_refinements,candidate%n_budget_skipped_refinements,candidate%saved_shared_cap
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (candidate%generation<=previous_gen .or. candidate%generation<1 .or. &
                candidate%phase<1 .or. candidate%phase>4 .or. candidate%round_done<0 .or. &
                candidate%round_done>rounds .or. candidate%m<size(initial_grid) .or. &
                candidate%m>100000 .or. candidate%total_spent<0 .or. &
                candidate%saved_shared_cap>requested_cap .or. candidate%saved_shared_cap<1 .or. &
                candidate%total_spent>candidate%saved_shared_cap) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) n0,p,ny,nc,sbaseline,sbudget,sbatch,srounds,sindex,sseed,slimit
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (n0/=size(initial_grid) .or. p/=size(start) .or. ny/=size(y) .or. nc/=size(context) .or. &
                sbaseline/=baseline .or. sbudget/=budget .or. sbatch/=batch .or. srounds/=rounds .or. &
                sindex/=index .or. sseed/=seed .or. slimit/=limit) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) stored_scale,slevel,swidth,srisk,stolerance,stored_sequence,stored_control
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if ((stored_scale.neqv.exp_scale) .or. slevel/=level .or. swidth/=width .or. &
                srisk/=risk .or. stolerance/=tolerance .or. stored_sequence/=sequence .or. &
                stored_control/=control) then
                close(unit)
                cycle
            end if
            allocate(stored_start(p),stored_y(ny),stored_context(nc),stored_grid(n0))
            read(unit,iostat=ios) stored_start,stored_y,stored_context,stored_grid
            if (ios/=0) then
                close(unit)
                deallocate(stored_start,stored_y,stored_context,stored_grid)
                cycle
            end if
            if (.not.all(start==stored_start) .or. .not.all(y==stored_y) .or. &
                .not.all(context==stored_context) .or. .not.all(initial_grid==stored_grid)) then
                close(unit)
                deallocate(stored_start,stored_y,stored_context,stored_grid)
                cycle
            end if
            deallocate(stored_start,stored_y,stored_context,stored_grid)
            allocate(candidate%grid(candidate%m),candidate%pvalues(candidate%m), &
                candidate%mcse(candidate%m),candidate%mclo(candidate%m),candidate%mchi(candidate%m), &
                candidate%seqlo(candidate%m),candidate%seqhi(candidate%m),candidate%risk(candidate%m), &
                candidate%status(candidate%m),candidate%nsuccess(candidate%m),candidate%extreme(candidate%m), &
                candidate%failedrep(candidate%m),candidate%attempted(candidate%m), &
                candidate%eval_order(candidate%m),candidate%seed(candidate%m),candidate%priority(candidate%m), &
                candidate%accepted(candidate%m),candidate%ambiguous(candidate%m), &
                candidate%certaccept(candidate%m),candidate%certreject(candidate%m),candidate%state(candidate%m))
            read(unit,iostat=ios) candidate%grid,candidate%pvalues,candidate%mcse, &
                candidate%mclo,candidate%mchi,candidate%seqlo,candidate%seqhi,candidate%risk
            if (ios==0) read(unit,iostat=ios) candidate%status,candidate%nsuccess,candidate%extreme, &
                candidate%failedrep,candidate%attempted,candidate%eval_order,candidate%seed,candidate%priority
            if (ios==0) read(unit,iostat=ios) candidate%accepted,candidate%ambiguous, &
                candidate%certaccept,candidate%certreject
            if (ios/=0) then
                close(unit)
                cycle
            end if
            valid_state=.true.
            do i=1,candidate%m
                read(unit,iostat=ios) candidate%state(i)%initialized
                if (ios/=0) exit
                if (.not.candidate%state(i)%initialized) cycle
                read(unit,iostat=ios) candidate%state(i)%exp_scale,candidate%state(i)%parameter_index, &
                    candidate%state(i)%initial_seed,candidate%state(i)%rng_state, &
                    candidate%state(i)%n_attempted,candidate%state(i)%n_success,candidate%state(i)%generation
                if (ios/=0) exit
                na=candidate%state(i)%n_attempted
                ns=candidate%state(i)%n_success
                if (na<19 .or. na>budget .or. ns<0 .or. ns>na) then
                    valid_state=.false.
                    exit
                end if
                read(unit,iostat=ios) candidate%state(i)%null_internal, &
                    candidate%state(i)%observed_lr,candidate%state(i)%restricted_llf, &
                    candidate%state(i)%unrestricted_llf
                if (ios/=0) exit
                allocate(candidate%state(i)%restricted_theta(p),candidate%state(i)%attempt_lr(na))
                read(unit,iostat=ios) candidate%state(i)%restricted_theta,candidate%state(i)%attempt_lr
                if (ios/=0) exit
                if (ns/=count(ieee_is_finite(candidate%state(i)%attempt_lr)) .or. &
                    candidate%state(i)%initial_seed/=candidate%seed(i) .or. &
                    candidate%state(i)%parameter_index/=index .or. &
                    (candidate%state(i)%exp_scale.neqv.exp_scale) .or. &
                    candidate%state(i)%rng_state<1 .or. candidate%state(i)%rng_state>=2147483647) then
                    valid_state=.false.
                    exit
                end if
                candidate%state(i)%successful_lr=pack(candidate%state(i)%attempt_lr, &
                    ieee_is_finite(candidate%state(i)%attempt_lr))
            end do
            close(unit)
            if (ios/=0 .or. .not.valid_state) cycle
            if (any(candidate%grid(2:candidate%m)<=candidate%grid(1:candidate%m-1)) .or. &
                .not.all(ieee_is_finite(candidate%grid)) .or. &
                any(candidate%attempted<0) .or. sum(candidate%attempted)/=candidate%total_spent .or. &
                maxval(candidate%eval_order)>candidate%eval_serial .or. &
                candidate%eval_serial<count(candidate%eval_order>0) .or. &
                any(candidate%attempted>budget) .or. &
                any(candidate%priority<0)) cycle
            valid_state=.true.
            do i=1,candidate%m
                if (candidate%state(i)%initialized) then
                    if (candidate%attempted(i)/=candidate%state(i)%n_attempted) valid_state=.false.
                else
                    if (candidate%attempted(i)/=0) valid_state=.false.
                end if
            end do
            if (.not.valid_state) cycle
            snapshot=candidate
            previous_gen=candidate%generation
            ok=.true.
            message='OK'
        end do
    end subroutine read_ci_checkpoint

    subroutine ci_checksum(path,has_tail,ok,digest)
        !! CRC-64/ECMA-182 of the payload; only accidental damage detection.
        !! Checksumming before parsing prevents allocation from corrupt lengths.
        use, intrinsic :: iso_fortran_env, only: int8
        character(len=*), intent(in) :: path !! binary stream filename
        logical, intent(in) :: has_tail !! true for files ending with an eight-byte CRC
        logical, intent(out) :: ok !! read succeeded and CRC matches, if applicable
        integer(int64), intent(out) :: digest !! computed CRC-64 checksum
        integer(int8), allocatable :: bytes(:)
        integer(int64) :: length,stored_crc,poly,octet
        integer :: unit,ios,i,j
        ok=.false.
        digest=0_int64
        inquire(file=path,size=length,iostat=ios)
        if (ios/=0) return
        if (length<128_int64 .or. length>536870912_int64) return
        if (has_tail) length=length-8_int64
        if (length<128_int64) return
        allocate(bytes(int(length)))
        open(newunit=unit,file=path,status='old',access='stream',form='unformatted', &
            action='read',iostat=ios)
        if (ios/=0) return
        read(unit,iostat=ios) bytes
        if (ios==0 .and. has_tail) read(unit,iostat=ios) stored_crc
        close(unit)
        if (ios/=0) return
        poly=int(z'42F0E1EBA9EA3693',int64)
        do i=1,size(bytes)
            octet=iand(int(bytes(i),int64),255_int64)
            digest=ieor(digest,shiftl(octet,56))
            do j=1,8
                if (btest(digest,63)) then
                    digest=ieor(shiftl(digest,1),poly)
                else
                    digest=shiftl(digest,1)
                end if
            end do
        end do
        if (has_tail) then
            if (stored_crc/=digest) return
        end if
        ok=.true.
    end subroutine ci_checksum

    subroutine reset_lr_checkpoint(path,ok,message)
        !! Begin a new durable series; never allow old higher generations to be reloaded.
        character(len=*), intent(in) :: path         !! checkpoint base path, excluding slot extension
        logical, intent(out) :: ok                   !! both previous files removed successfully
        character(len=*), intent(out) :: message     !! file-system diagnostic
        character(len=:), allocatable :: filename
        integer :: slot,unit,ios
        logical :: exists
        ok=.false.
        message='Parametric LR checkpoint: cannot reset old state'
        do slot=0,1
            filename=trim(path)//'.'//achar(iachar('0')+slot)
            inquire(file=filename,exist=exists,iostat=ios)
            if (ios/=0) return
            if (.not.exists) cycle
            open(newunit=unit,file=filename,status='old',iostat=ios)
            if (ios/=0) return
            close(unit,status='delete',iostat=ios)
            if (ios/=0) return
        end do
        ok=.true.
        message='OK'
    end subroutine reset_lr_checkpoint

    subroutine write_lr_checkpoint(path,start,y,context,index,null_internal,exp_scale,seed,limit,tolerance,state, &
        ok,message)
        !! Durably replace one alternating checkpoint slot. Other slot is untouched.
        !! This is intended for local filesystems, not concurrent writers or network FS.
        character(len=*), intent(in) :: path          !! checkpoint base path
        real(dp), intent(in) :: start(:)              !! original fitted internal coefficients
        real(dp), intent(in) :: y(:)                  !! original response, exact match required on read
        real(dp), intent(in) :: context(:)            !! flattened design matrices, offsets, family identifier
        integer, intent(in) :: index                  !! tested 1-based parameter position
        real(dp), intent(in) :: null_internal         !! null coefficient in internal coordinates
        logical, intent(in) :: exp_scale              !! positive dispersion uses logarithmic internal scale
        integer, intent(in) :: seed                   !! initial RNG seed
        integer, intent(in) :: limit                  !! optimizer iteration limit
        real(dp), intent(in) :: tolerance             !! optimizer convergence tolerance
        type(count_parametric_lr_state), intent(inout) :: state !! cached fit, PRNG and per-attempt LR values
        logical, intent(out) :: ok                    !! all file operations succeeded
        character(len=*), intent(out) :: message      !! I/O error explanation
        character(len=24), parameter :: magic='SMF-LR-CHECKPOINT-0001'
        character(len=:), allocatable :: filename
        integer :: unit,ios,slot,generation
        integer(int64) :: digest
        ok=.false.
        message='Parametric LR checkpoint: write failed'
        if (.not.state%initialized .or. .not.allocated(state%attempt_lr) .or. &
            .not.allocated(state%restricted_theta) .or. state%n_attempted<19) then
            message='Parametric LR checkpoint: state is not initialized'
            return
        end if
        if (size(state%attempt_lr)/=state%n_attempted) return
        generation=state%generation+1
        slot=mod(generation,2)
        filename=trim(path)//'.'//achar(iachar('0')+slot)
        open(newunit=unit,file=filename,status='replace',access='stream',form='unformatted',action='write',iostat=ios)
        if (ios/=0) return
        digest=lr_checkpoint_digest(start,y,context,index,null_internal,exp_scale,seed,limit,tolerance, &
            state%restricted_theta,state%attempt_lr,state%rng_state,state%observed_lr, &
            state%restricted_llf,state%unrestricted_llf,generation)
        write(unit,iostat=ios) magic
        if (ios==0) write(unit,iostat=ios) generation,size(start),size(y),size(context),state%n_attempted
        if (ios==0) write(unit,iostat=ios) index,exp_scale,seed,limit,tolerance,null_internal
        if (ios==0) write(unit,iostat=ios) start,y,context
        if (ios==0) write(unit,iostat=ios) state%rng_state,state%observed_lr, &
            state%restricted_llf,state%unrestricted_llf
        if (ios==0) write(unit,iostat=ios) state%restricted_theta,state%attempt_lr
        if (ios==0) write(unit,iostat=ios) digest
        if (ios==0) flush(unit,iostat=ios)
        if (ios/=0) then
            close(unit,status='delete',iostat=ios)
            return
        end if
        close(unit,iostat=ios)
        if (ios/=0) return
        state%generation=generation
        ok=.true.
        message='OK'
    end subroutine write_lr_checkpoint

    subroutine read_lr_checkpoint(path,start,y,context,index,null_internal,exp_scale,seed,limit,tolerance,state, &
        ok,message)
        !! Prefer newest verified slot; tolerate an interrupted write of the other slot.
        character(len=*), intent(in) :: path          !! checkpoint base path
        real(dp), intent(in) :: start(:)              !! current fitted internal coefficients
        real(dp), intent(in) :: y(:)                  !! current observed count vector
        real(dp), intent(in) :: context(:)            !! current model design and family signature
        integer, intent(in) :: index                  !! tested parameter index
        real(dp), intent(in) :: null_internal         !! null on internal scale
        logical, intent(in) :: exp_scale              !! exponential reported parameter scale
        integer, intent(in) :: seed                   !! expected original seed
        integer, intent(in) :: limit                  !! expected optimizer iteration limit
        real(dp), intent(in) :: tolerance             !! expected optimization convergence tolerance
        type(count_parametric_lr_state), intent(out) :: state !! validated cached continuation
        logical, intent(out) :: ok                    !! at least one verified matching slot
        character(len=*), intent(out) :: message      !! validation status
        character(len=24), parameter :: magic='SMF-LR-CHECKPOINT-0001'
        character(len=24) :: read_magic
        character(len=:), allocatable :: filename
        real(dp), allocatable :: past_start(:),past_y(:),past_context(:),theta(:),attempts(:)
        type(count_parametric_lr_state) :: candidate
        integer :: slot,unit,ios,generation,p,n,c,na,stored_index,stored_seed,stored_limit,stored_rng
        integer(int64) :: stored_digest,computed_digest
        real(dp) :: stored_tol,stored_null,observed_lr,ll_null,ll_unrest
        logical :: exists,stored_scale
        ok=.false.
        message='Parametric LR checkpoint: no valid matching checkpoint (missing, changed, or damaged)'
        do slot=0,1
            filename=trim(path)//'.'//achar(iachar('0')+slot)
            inquire(file=filename,exist=exists,iostat=ios)
            if (ios/=0 .or. .not.exists) cycle
            open(newunit=unit,file=filename,status='old',access='stream',form='unformatted',action='read',iostat=ios)
            if (ios/=0) cycle
            read(unit,iostat=ios) read_magic
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (read_magic/=magic) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) generation,p,n,c,na
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (generation<=0 .or. p/=size(start) .or. n/=size(y) .or. c/=size(context) .or. &
                na<19 .or. na>100000 .or. (ok.and.generation<=state%generation)) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) stored_index,stored_scale,stored_seed,stored_limit,stored_tol,stored_null
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (stored_index/=index .or. (stored_scale.neqv.exp_scale) .or. stored_seed/=seed .or. &
                stored_limit/=limit .or. stored_tol/=tolerance .or. stored_null/=null_internal) then
                close(unit)
                cycle
            end if
            allocate(past_start(p),past_y(n),past_context(c),theta(p),attempts(na))
            read(unit,iostat=ios) past_start,past_y,past_context
            if (ios==0) read(unit,iostat=ios) stored_rng,observed_lr,ll_null,ll_unrest
            if (ios==0) read(unit,iostat=ios) theta,attempts
            if (ios==0) read(unit,iostat=ios) stored_digest
            close(unit)
            if (ios/=0) then
                deallocate(past_start,past_y,past_context,theta,attempts)
                cycle
            end if
            if (.not.all(past_start==start) .or. .not.all(past_y==y) .or. .not.all(past_context==context)) then
                deallocate(past_start,past_y,past_context,theta,attempts)
                cycle
            end if
            computed_digest=lr_checkpoint_digest(start,y,context,index,null_internal,exp_scale,seed,limit,tolerance, &
                theta,attempts,stored_rng,observed_lr,ll_null,ll_unrest,generation)
            if (stored_digest/=computed_digest .or. stored_rng<1 .or. stored_rng>=2147483647 .or. &
                .not.all(ieee_is_finite(theta)) .or. .not.ieee_is_finite(observed_lr) .or. &
                .not.ieee_is_finite(ll_null) .or. .not.ieee_is_finite(ll_unrest)) then
                deallocate(past_start,past_y,past_context,theta,attempts)
                cycle
            end if
            candidate=count_parametric_lr_state()
            candidate%initialized=.true.
            candidate%generation=generation
            candidate%parameter_index=index
            candidate%null_internal=null_internal
            candidate%exp_scale=exp_scale
            candidate%initial_seed=seed
            candidate%rng_state=stored_rng
            candidate%n_attempted=na
            candidate%n_success=count(ieee_is_finite(attempts))
            candidate%restricted_theta=theta
            candidate%attempt_lr=attempts
            candidate%successful_lr=pack(attempts,ieee_is_finite(attempts))
            candidate%observed_lr=observed_lr
            candidate%restricted_llf=ll_null
            candidate%unrestricted_llf=ll_unrest
            state=candidate
            ok=.true.
            message='OK'
            deallocate(past_start,past_y,past_context,theta,attempts)
        end do
    end subroutine read_lr_checkpoint

    pure function lr_checkpoint_digest(start,y,context,index,null_internal,exp_scale,seed,limit,tolerance, &
        theta,attempts,rng,observed_lr,ll_null,ll_unrest,generation) result(digest)
        !! Noncryptographic bit-pattern integrity checksum for accidental damage.
        real(dp), intent(in) :: start(:),y(:),context(:),null_internal,tolerance
        real(dp), intent(in) :: theta(:),attempts(:),observed_lr,ll_null,ll_unrest
        integer, intent(in) :: index,seed,limit,rng,generation
        logical, intent(in) :: exp_scale
        integer(int64) :: digest
        integer :: j
        digest=int(z'8EA50C73D41B62F9',int64)
        call mix(real(index,dp))
        call mix(real(seed,dp))
        call mix(real(limit,dp))
        call mix(real(rng,dp))
        call mix(real(generation,dp))
        call mix(real(size(start),dp))
        call mix(real(size(y),dp))
        call mix(real(size(context),dp))
        call mix(real(size(attempts),dp))
        if (exp_scale) call mix(1.0_dp)
        call mix(null_internal)
        call mix(tolerance)
        call mix(observed_lr)
        call mix(ll_null)
        call mix(ll_unrest)
        do j=1,size(start)
            call mix(start(j))
        end do
        do j=1,size(y)
            call mix(y(j))
        end do
        do j=1,size(context)
            call mix(context(j))
        end do
        do j=1,size(theta)
            call mix(theta(j))
        end do
        do j=1,size(attempts)
            call mix(attempts(j))
        end do
    contains
        pure subroutine mix(v)
            real(dp), intent(in) :: v
            integer(int64) :: bits
            bits=transfer(v,bits)
            digest=ieor(ishftc(digest,11),ieor(bits,ishftc(bits,29)))
        end subroutine mix
    end function lr_checkpoint_digest

    subroutine write_wild_checkpoint(path,start,y,context,groups,index,null_internal,exp_scale, &
        seed,limit,tolerance,level,statistic,observed_se,state,ok,message)
        !! Alternate two CRC-64 checked local checkpoints; never overwrite both at once.
        character(len=*), intent(in) :: path !! base filename without the .0/.1 suffix
        real(dp), intent(in) :: start(:) !! original unrestricted internal parameters
        real(dp), intent(in) :: y(:) !! original responses
        real(dp), intent(in) :: context(:) !! model type, predictors and offset
        integer, intent(in) :: groups(:) !! original cluster IDs in observation order
        integer, intent(in) :: index !! tested coefficient position
        real(dp), intent(in) :: null_internal !! null on internal parameter scale
        logical, intent(in) :: exp_scale !! whether tested coefficient is a dispersion
        integer, intent(in) :: seed !! original Park-Miller seed
        integer, intent(in) :: limit !! BFGS iterations per refit
        real(dp), intent(in) :: tolerance !! BFGS tolerance
        real(dp), intent(in) :: level !! nominal test level
        character(len=*), intent(in) :: statistic !! score/coefficient/studentized
        real(dp), intent(in) :: observed_se !! original cluster SE for studentized mode
        type(count_wild_checkpoint_state), intent(inout) :: state !! attempted draws and RNG state
        logical, intent(out) :: ok !! written and checksummed
        character(len=*), intent(out) :: message !! status diagnostic
        character(len=24), parameter :: magic='SMF-WILD-RESTART-0001   '
        character(len=12) :: method
        character(len=:), allocatable :: filename
        integer :: unit,ios,generation,slot
        integer(int64) :: digest
        logical :: checked
        ok=.false.
        message='Restricted wild checkpoint: write failed'
        if (state%n_attempted<1 .or. .not.allocated(state%theta0) .or. &
            .not.allocated(state%values) .or. .not.allocated(state%ses)) return
        if (size(state%values)/=state%n_attempted .or. size(state%ses)/=state%n_attempted .or. &
            size(state%theta0)/=size(start) .or. size(groups)/=size(y)) return
        method=statistic
        generation=state%generation+1
        slot=mod(generation,2)
        filename=trim(path)//'.'//achar(iachar('0')+slot)
        open(newunit=unit,file=filename,status='replace',access='stream',form='unformatted', &
            action='write',iostat=ios)
        if (ios/=0) return
        write(unit,iostat=ios) magic
        if (ios==0) write(unit,iostat=ios) generation,size(start),size(y),size(context), &
            state%n_attempted,state%rng_state
        if (ios==0) write(unit,iostat=ios) index,exp_scale,seed,limit,tolerance,null_internal, &
            level,method,observed_se
        if (ios==0) write(unit,iostat=ios) start,y,context,groups
        if (ios==0) write(unit,iostat=ios) state%restricted_llf,state%observed_score, &
            state%theta0,state%values,state%ses
        if (ios==0) flush(unit,iostat=ios)
        if (ios/=0) then
            close(unit,status='delete',iostat=ios)
            return
        end if
        close(unit,iostat=ios)
        if (ios/=0) return
        call ci_checksum(filename,.false.,checked,digest)
        if (.not.checked) return
        open(newunit=unit,file=filename,status='old',position='append',access='stream', &
            form='unformatted',action='write',iostat=ios)
        if (ios/=0) return
        write(unit,iostat=ios) digest
        if (ios==0) flush(unit,iostat=ios)
        close(unit)
        if (ios/=0) return
        state%generation=generation
        ok=.true.
        message='OK'
    end subroutine write_wild_checkpoint

    subroutine read_wild_checkpoint(path,start,y,context,groups,index,null_internal,exp_scale, &
        seed,limit,tolerance,level,statistic,observed_se,state,ok,message)
        !! Reject changed fits/settings and corrupt files, then select the newest valid slot.
        character(len=*), intent(in) :: path !! checkpoint prefix
        real(dp), intent(in) :: start(:) !! original unrestricted internal parameters
        real(dp), intent(in) :: y(:) !! original responses
        real(dp), intent(in) :: context(:) !! model, designs and offsets
        integer, intent(in) :: groups(:) !! original clusters
        integer, intent(in) :: index !! coefficient position
        real(dp), intent(in) :: null_internal !! internal constrained value
        logical, intent(in) :: exp_scale !! dispersion parameter indicator
        integer, intent(in) :: seed !! original RNG seed
        integer, intent(in) :: limit !! optimizer iterations
        real(dp), intent(in) :: tolerance !! optimizer tolerance
        real(dp), intent(in) :: level !! confidence level
        character(len=*), intent(in) :: statistic !! selected wild statistic
        real(dp), intent(in) :: observed_se !! studentized original SE, or 0
        type(count_wild_checkpoint_state), intent(out) :: state !! latest valid saved draws
        logical, intent(out) :: ok !! whether a matching checkpoint exists
        character(len=*), intent(out) :: message !! explanation if no match
        character(len=24), parameter :: magic='SMF-WILD-RESTART-0001   '
        character(len=24) :: read_magic
        character(len=12) :: stored_method
        character(len=:), allocatable :: filename
        type(count_wild_checkpoint_state) :: candidate
        real(dp), allocatable :: prev_start(:),prev_y(:),prev_context(:)
        integer, allocatable :: prev_groups(:)
        integer :: slot,unit,ios,generation,p,n,c,attempted,rng,stored_index,stored_seed,stored_limit
        integer(int64) :: digest
        real(dp) :: stored_tol,stored_null,stored_level,stored_se
        logical :: exists,valid_checksum,stored_scale,valid_draws
        ok=.false.
        message='Restricted wild checkpoint: no valid matching state (missing, changed or damaged)'
        if (size(groups)/=size(y)) return
        do slot=0,1
            filename=trim(path)//'.'//achar(iachar('0')+slot)
            inquire(file=filename,exist=exists,iostat=ios)
            if (ios/=0 .or. .not.exists) cycle
            call ci_checksum(filename,.true.,valid_checksum,digest)
            if (.not.valid_checksum) cycle
            open(newunit=unit,file=filename,status='old',access='stream',form='unformatted', &
                action='read',iostat=ios)
            if (ios/=0) cycle
            read(unit,iostat=ios) read_magic
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (read_magic/=magic) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) generation,p,n,c,attempted,rng
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (generation<1 .or. (ok.and.generation<=state%generation) .or. &
                p/=size(start) .or. n/=size(y) .or. c/=size(context) .or. &
                attempted<1 .or. attempted>1000000 .or. rng<1 .or. rng>=2147483647) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) stored_index,stored_scale,stored_seed,stored_limit, &
                stored_tol,stored_null,stored_level,stored_method,stored_se
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (stored_index/=index .or. (stored_scale.neqv.exp_scale) .or. stored_seed/=seed .or. &
                stored_limit/=limit .or. stored_tol/=tolerance .or. stored_null/=null_internal .or. &
                stored_level/=level .or. stored_method/=statistic .or. stored_se/=observed_se) then
                close(unit)
                cycle
            end if
            allocate(prev_start(p),prev_y(n),prev_context(c),prev_groups(n))
            read(unit,iostat=ios) prev_start,prev_y,prev_context,prev_groups
            if (ios/=0) then
                close(unit)
                deallocate(prev_start,prev_y,prev_context,prev_groups)
                cycle
            end if
            if (.not.all(prev_start==start) .or. .not.all(prev_y==y) .or. &
                .not.all(prev_context==context) .or. .not.all(prev_groups==groups)) then
                close(unit)
                deallocate(prev_start,prev_y,prev_context,prev_groups)
                cycle
            end if
            deallocate(prev_start,prev_y,prev_context,prev_groups)
            candidate=count_wild_checkpoint_state()
            allocate(candidate%theta0(p),candidate%values(attempted),candidate%ses(attempted))
            read(unit,iostat=ios) candidate%restricted_llf,candidate%observed_score, &
                candidate%theta0,candidate%values,candidate%ses
            close(unit)
            if (ios/=0) cycle
            valid_draws=.true.
            if (any(ieee_is_finite(candidate%values).and..not.ieee_is_finite(candidate%ses)) .and. &
                statistic=='studentized') valid_draws=.false.
            if (statistic=='studentized') then
                if (any(pack(candidate%ses,ieee_is_finite(candidate%values))<=0.0_dp)) valid_draws=.false.
            end if
            if (.not.valid_draws .or. .not.all(ieee_is_finite(candidate%theta0)) .or. &
                candidate%theta0(index)/=null_internal .or. &
                .not.ieee_is_finite(candidate%restricted_llf) .or. &
                .not.ieee_is_finite(candidate%observed_score)) cycle
            candidate%generation=generation
            candidate%n_attempted=attempted
            candidate%rng_state=rng
            state=candidate
            ok=.true.
            message='OK'
        end do
    end subroutine read_wild_checkpoint

    subroutine write_joint_region_checkpoint(path,start,covariance,restriction,targets,initial_edges, &
        groups,y,context,seed,limit,tolerance,method,pilot,ceiling_reps,batch,refinement_cap, &
        level,width,mc_risk,grow,simultaneous,snapshot,ok,message)
        !! CRC-protected two-slot snapshot of the adaptive multivariate scheduler.
        !! Do not use concurrently from multiple processes or on an untrusted filesystem.
        character(len=*), intent(in) :: path !! checkpoint prefix, without .0/.1
        real(dp), intent(in) :: start(:) !! original internal regression coefficients
        real(dp), intent(in) :: covariance(:,:) !! original fitted covariance
        real(dp), intent(in) :: restriction(:,:) !! original restriction matrix
        real(dp), intent(in) :: targets(:,:) !! original grid, without inserted midpoints
        integer, intent(in) :: initial_edges(:,:) !! original (2,E) adjacency
        integer, intent(in) :: groups(:) !! per-observation cluster IDs
        real(dp), intent(in) :: y(:) !! original observed response
        real(dp), intent(in) :: context(:) !! model family, design and offsets
        integer, intent(in) :: seed !! root PRNG seed
        integer, intent(in) :: limit !! maximum nonlinear refit iterations
        real(dp), intent(in) :: tolerance !! nonlinear refit convergence tolerance
        character(len=*), intent(in) :: method !! fixed or studentized
        integer, intent(in) :: pilot !! initial draws per null
        integer, intent(in) :: ceiling_reps !! per-null draw cap
        integer, intent(in) :: batch !! additional draws per continuation
        integer, intent(in) :: refinement_cap !! number of allowed midpoint insertions
        real(dp), intent(in) :: level !! nominal confidence level
        real(dp), intent(in) :: width !! edge refinement minimum length
        real(dp), intent(in) :: mc_risk !! total or pointwise MC error budget
        logical, intent(in) :: grow !! adaptive repetition allocation enabled
        logical, intent(in) :: simultaneous !! simultaneous MC risk allocation enabled
        type(count_joint_region_checkpoint_state), intent(inout) :: snapshot !! complete scheduler state
        logical, intent(out) :: ok !! CRC-protected generation committed
        character(len=*), intent(out) :: message !! failure diagnostics
        character(len=24), parameter :: magic='SMF-JOINT-REGION-0001'
        character(len=12) :: recorded_method
        character(len=:), allocatable :: filename
        integer :: unit,ios,generation,slot,i,nn,ne
        integer(int64) :: digest
        logical :: checked
        ok=.false.
        message='Adaptive joint checkpoint: failed to save scheduler'
        nn=size(snapshot%nodes,2)
        ne=size(snapshot%graph,2)
        if (snapshot%spent/=sum(snapshot%tried) .or. &
            snapshot%refinements/=nn-size(targets,2)) then
            message='Adaptive joint checkpoint: inconsistent scheduler accounting'
            return
        end if
        recorded_method=method
        generation=snapshot%generation+1
        slot=mod(generation,2)
        filename=trim(path)//'.'//achar(iachar('0')+slot)
        open(newunit=unit,file=filename,status='replace',access='stream',form='unformatted', &
            action='write',iostat=ios)
        if (ios/=0) return
        write(unit,iostat=ios) magic
        if (ios==0) write(unit,iostat=ios) generation,size(start),size(restriction,1), &
            size(groups),size(context),size(targets,2),size(initial_edges,2),nn,ne
        if (ios==0) write(unit,iostat=ios) seed,limit,pilot,ceiling_reps,batch,refinement_cap, &
            snapshot%saved_cap,snapshot%spent,snapshot%refinements,snapshot%skipped
        if (ios==0) write(unit,iostat=ios) tolerance,level,width,mc_risk,recorded_method, &
            grow,simultaneous,snapshot%budget_exhausted
        if (ios==0) write(unit,iostat=ios) start,covariance,restriction,targets,initial_edges, &
            groups,y,context
        if (ios==0) write(unit,iostat=ios) snapshot%nodes,snapshot%graph
        if (ios==0) write(unit,iostat=ios) snapshot%tried,snapshot%failed,snapshot%extreme, &
            snapshot%status,snapshot%reused
        if (ios==0) write(unit,iostat=ios) snapshot%probs,snapshot%lo,snapshot%hi,snapshot%risk
        if (ios==0) write(unit,iostat=ios) snapshot%ca,snapshot%cr,snapshot%provisional, &
            snapshot%visited
        do i=1,nn
            if (ios/=0) exit
            write(unit,iostat=ios) snapshot%cache(i)%n_attempted, &
                snapshot%cache(i)%rng_state,snapshot%cache(i)%restricted_llf
            if (ios/=0) exit
            if (snapshot%cache(i)%n_attempted>0) then
                write(unit,iostat=ios) snapshot%cache(i)%theta0,snapshot%cache(i)%values
            end if
        end do
        if (ios==0) flush(unit,iostat=ios)
        if (ios/=0) then
            close(unit,status='delete',iostat=ios)
            return
        end if
        close(unit,iostat=ios)
        if (ios/=0) return
        call ci_checksum(filename,.false.,checked,digest)
        if (.not.checked) return
        open(newunit=unit,file=filename,status='old',position='append',access='stream', &
            form='unformatted',action='write',iostat=ios)
        if (ios/=0) return
        write(unit,iostat=ios) digest
        if (ios==0) flush(unit,iostat=ios)
        close(unit)
        if (ios/=0) return
        snapshot%generation=generation
        ok=.true.
        message='OK'
    end subroutine write_joint_region_checkpoint

    subroutine read_joint_region_checkpoint(path,start,covariance,restriction,targets,initial_edges, &
        groups,y,context,seed,limit,tolerance,method,pilot,ceiling_reps,batch,refinement_cap, &
        level,width,mc_risk,grow,simultaneous,requested_cap,snapshot,ok,message)
        !! Restore the newest CRC-valid matching scheduler; older slot is fallback.
        !! The global draw cap may increase, but all inference settings are fixed.
        character(len=*), intent(in) :: path !! checkpoint prefix, excluding slot
        real(dp), intent(in) :: start(:) !! original unrestricted coefficients
        real(dp), intent(in) :: covariance(:,:) !! original covariance
        real(dp), intent(in) :: restriction(:,:) !! original linear restrictions
        real(dp), intent(in) :: targets(:,:) !! original null grid
        integer, intent(in) :: initial_edges(:,:) !! original graph edges
        integer, intent(in) :: groups(:) !! original observation clusters
        real(dp), intent(in) :: y(:) !! observed outcome vector
        real(dp), intent(in) :: context(:) !! model design and offset signature
        integer, intent(in) :: seed !! root random seed
        integer, intent(in) :: limit !! refit optimization limit
        real(dp), intent(in) :: tolerance !! refit convergence tolerance
        character(len=*), intent(in) :: method !! refit statistic
        integer, intent(in) :: pilot !! original pilot draws per null
        integer, intent(in) :: ceiling_reps !! original per-null maximum
        integer, intent(in) :: batch !! original adaptive batch size
        integer, intent(in) :: refinement_cap !! original refinement count limit
        real(dp), intent(in) :: level !! confidence level
        real(dp), intent(in) :: width !! edge refinement tolerance
        real(dp), intent(in) :: mc_risk !! MC risk budget
        logical, intent(in) :: grow !! adaptive draws option
        logical, intent(in) :: simultaneous !! simultaneous or pointwise control
        integer, intent(in) :: requested_cap !! current global budget, may be larger
        type(count_joint_region_checkpoint_state), intent(out) :: snapshot !! recovered cache
        logical, intent(out) :: ok !! found a coherent matching generation
        character(len=*), intent(out) :: message !! failure details
        character(len=24), parameter :: magic='SMF-JOINT-REGION-0001'
        character(len=24) :: read_magic
        character(len=12) :: stored_method
        character(len=:), allocatable :: filename
        type(count_joint_region_checkpoint_state) :: candidate
        real(dp), allocatable :: old_start(:),old_cov(:,:),old_r(:,:),old_targets(:,:), &
            old_y(:),old_context(:)
        integer, allocatable :: old_groups(:),old_edges(:,:)
        integer :: unit,ios,slot,generation,p,q,n,c,m,ne0,nn,ne,stored_seed, &
            stored_limit,stored_pilot,stored_ceiling,stored_batch,stored_refine, &
            stored_cap,stored_spent,stored_refinements,stored_skipped,i,na,rng
        integer(int64) :: digest
        real(dp) :: stored_tol,stored_level,stored_width,stored_risk
        logical :: exists,valid_checksum,stored_grow,stored_simultaneous,stored_exhausted,valid_state
        ok=.false.
        message='Adaptive joint checkpoint: missing, corrupted, or incompatible saved state'
        if (size(groups)/=size(y)) return
        do slot=0,1
            filename=trim(path)//'.'//achar(iachar('0')+slot)
            inquire(file=filename,exist=exists,iostat=ios)
            if (ios/=0.or..not.exists) cycle
            call ci_checksum(filename,.true.,valid_checksum,digest)
            if (.not.valid_checksum) cycle
            open(newunit=unit,file=filename,status='old',access='stream',form='unformatted', &
                action='read',iostat=ios)
            if (ios/=0) cycle
            read(unit,iostat=ios) read_magic
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (read_magic/=magic) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) generation,p,q,n,c,m,ne0,nn,ne
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (generation<1.or.(ok.and.generation<=snapshot%generation).or. &
                p/=size(start).or.q/=size(restriction,1).or.n/=size(groups).or. &
                c/=size(context).or.m/=size(targets,2).or.ne0/=size(initial_edges,2).or. &
                nn<m.or.nn>m+refinement_cap.or.nn>100000.or. &
                ne/=ne0+nn-m.or.ne<0.or.ne>100000) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) stored_seed,stored_limit,stored_pilot,stored_ceiling, &
                stored_batch,stored_refine,stored_cap,stored_spent,stored_refinements,stored_skipped
            if (ios==0) read(unit,iostat=ios) stored_tol,stored_level,stored_width,stored_risk, &
                stored_method,stored_grow,stored_simultaneous,stored_exhausted
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (stored_seed/=seed.or.stored_limit/=limit.or.stored_pilot/=pilot.or. &
                stored_ceiling/=ceiling_reps.or.stored_batch/=batch.or. &
                stored_refine/=refinement_cap.or.stored_tol/=tolerance.or. &
                stored_level/=level.or.stored_width/=width.or.stored_risk/=mc_risk.or. &
                stored_method/=method.or.(stored_grow.neqv.grow).or. &
                (stored_simultaneous.neqv.simultaneous).or.stored_cap<stored_spent.or. &
                stored_spent>requested_cap.or.stored_skipped<0.or. &
                stored_refinements/=nn-m.or.stored_cap>requested_cap) then
                close(unit)
                cycle
            end if
            allocate(old_start(p),old_cov(p,p),old_r(q,p),old_targets(q,m), &
                old_edges(2,ne0),old_groups(n),old_y(n),old_context(c))
            read(unit,iostat=ios) old_start,old_cov,old_r,old_targets,old_edges, &
                old_groups,old_y,old_context
            if (ios/=0) then
                close(unit)
                deallocate(old_start,old_cov,old_r,old_targets,old_edges,old_groups,old_y,old_context)
                cycle
            end if
            valid_state=all(old_start==start).and.all(old_cov==covariance).and. &
                all(old_r==restriction).and.all(old_targets==targets).and. &
                all(old_edges==initial_edges).and.all(old_groups==groups).and. &
                all(old_y==y).and.all(old_context==context)
            deallocate(old_start,old_cov,old_r,old_targets,old_edges,old_groups,old_y,old_context)
            if (.not.valid_state) then
                close(unit)
                cycle
            end if
            candidate=count_joint_region_checkpoint_state()
            candidate%generation=generation
            candidate%initial_nodes=m
            candidate%refinements=stored_refinements
            candidate%spent=stored_spent
            candidate%skipped=stored_skipped
            candidate%saved_cap=stored_cap
            candidate%budget_exhausted=stored_exhausted
            allocate(candidate%nodes(q,nn),candidate%graph(2,ne),candidate%cache(nn), &
                candidate%tried(nn),candidate%failed(nn),candidate%extreme(nn), &
                candidate%status(nn),candidate%reused(nn),candidate%probs(nn), &
                candidate%lo(nn),candidate%hi(nn),candidate%risk(nn), &
                candidate%ca(nn),candidate%cr(nn),candidate%provisional(nn),candidate%visited(nn))
            read(unit,iostat=ios) candidate%nodes,candidate%graph
            if (ios==0) read(unit,iostat=ios) candidate%tried,candidate%failed, &
                candidate%extreme,candidate%status,candidate%reused
            if (ios==0) read(unit,iostat=ios) candidate%probs,candidate%lo,candidate%hi,candidate%risk
            if (ios==0) read(unit,iostat=ios) candidate%ca,candidate%cr, &
                candidate%provisional,candidate%visited
            if (ios/=0) then
                close(unit)
                cycle
            end if
            valid_state=all(candidate%nodes(:,1:m)==targets).and. &
                all(ieee_is_finite(candidate%nodes)).and. &
                all(candidate%tried>=0).and.all(candidate%tried<=ceiling_reps).and. &
                all(candidate%failed>=0).and.all(candidate%failed<=candidate%tried).and. &
                all(candidate%extreme>=0).and. &
                all(candidate%extreme<=candidate%tried-candidate%failed).and. &
                all(candidate%reused>=0).and. &
                sum(int(candidate%tried,int64))==int(candidate%spent,int64).and. &
                all(candidate%graph>=1).and.all(candidate%graph<=nn).and. &
                all(candidate%graph(1,:)/=candidate%graph(2,:)).and. &
                all(ieee_is_finite(candidate%lo)).and.all(ieee_is_finite(candidate%hi)).and. &
                all(candidate%lo>=0.0_dp).and.all(candidate%hi<=1.0_dp).and. &
                all(candidate%lo<=candidate%hi).and. &
                all(candidate%risk>0.0_dp).and.all(candidate%risk<1.0_dp).and. &
                all(candidate%visited(m+1:)).and. &
                all(candidate%visited.or.candidate%tried==0)
            do i=1,nn
                if (.not.valid_state) exit
                if (simultaneous) then
                    if (candidate%risk(i)/=count_mc_alpha_spend(i,mc_risk)) valid_state=.false.
                else
                    if (candidate%risk(i)/=mc_risk) valid_state=.false.
                end if
                read(unit,iostat=ios) na,rng,candidate%cache(i)%restricted_llf
                if (ios/=0) exit
                if (na/=candidate%tried(i).or.na<0.or.na>ceiling_reps) then
                    valid_state=.false.
                    exit
                end if
                candidate%cache(i)%n_attempted=na
                candidate%cache(i)%rng_state=rng
                if (na>0) then
                    if (rng<1.or.rng>=2147483647) then
                        valid_state=.false.
                        exit
                    end if
                    allocate(candidate%cache(i)%theta0(p),candidate%cache(i)%values(na))
                    read(unit,iostat=ios) candidate%cache(i)%theta0,candidate%cache(i)%values
                    if (ios/=0) exit
                    if (.not.all(ieee_is_finite(candidate%cache(i)%theta0))) valid_state=.false.
                    if (.not.ieee_is_finite(candidate%cache(i)%restricted_llf)) valid_state=.false.
                    if (maxval(abs(matmul(restriction,candidate%cache(i)%theta0)- &
                        candidate%nodes(:,i)))>1.0e-6_dp) valid_state=.false.
                    if (candidate%failed(i)/=na-count(ieee_is_finite(candidate%cache(i)%values))) &
                        valid_state=.false.
                end if
            end do
            close(unit)
            if (ios/=0.or..not.valid_state) cycle
            snapshot=candidate
            ok=.true.
            message='OK'
        end do
    end subroutine read_joint_region_checkpoint

    subroutine write_joint_checkpoint(path,start,covariance,restriction,target,groups,y,context, &
        seed,limit,tolerance,level,method,state,ok,message)
        !! Persist attempted (including failed) joint draws in alternating slots.
        character(len=*), intent(in) :: path        !! checkpoint base prefix
        real(dp), intent(in) :: start(:)           !! original internal estimates
        real(dp), intent(in) :: covariance(:,:)    !! original fit covariance
        real(dp), intent(in) :: restriction(:,:)   !! (q,p) restrictions
        real(dp), intent(in) :: target(:)          !! (q) hypothesized null vector
        integer, intent(in) :: groups(:)           !! (n) independent cluster labels
        real(dp), intent(in) :: y(:)               !! original response
        real(dp), intent(in) :: context(:)         !! original model type, design and offsets
        integer, intent(in) :: seed               !! original Park-Miller seed
        integer, intent(in) :: limit              !! optimizer iteration cap
        real(dp), intent(in) :: tolerance         !! optimizer score tolerance
        real(dp), intent(in) :: level             !! confidence level
        character(len=*), intent(in) :: method     !! fixed or studentized
        type(count_joint_checkpoint_state), intent(inout) :: state !! cached draw state
        logical, intent(out) :: ok                 !! successful CRC-protected commit
        character(len=*), intent(out) :: message  !! diagnostic
        character(len=24), parameter :: magic='SMF-JOINT-RESTART-0001'
        character(len=12) :: recorded_method
        character(len=:), allocatable :: filename
        integer :: unit,ios,generation,slot
        integer(int64) :: digest
        logical :: checked
        ok=.false.
        message='Joint bootstrap checkpoint: write failed'
        if (state%n_attempted<1 .or. .not.allocated(state%theta0) .or. &
            .not.allocated(state%values)) return
        if (size(state%values)/=state%n_attempted .or. &
            size(state%theta0)/=size(start) .or. size(groups)/=size(y)) return
        recorded_method=method
        generation=state%generation+1
        slot=mod(generation,2)
        filename=trim(path)//'.'//achar(iachar('0')+slot)
        open(newunit=unit,file=filename,status='replace',access='stream',form='unformatted', &
            action='write',iostat=ios)
        if (ios/=0) return
        write(unit,iostat=ios) magic
        if (ios==0) write(unit,iostat=ios) generation,size(start),size(target),size(y), &
            size(context),state%n_attempted,state%rng_state
        if (ios==0) write(unit,iostat=ios) seed,limit,tolerance,level,recorded_method
        if (ios==0) write(unit,iostat=ios) start,covariance,restriction,target,groups,y,context
        if (ios==0) write(unit,iostat=ios) state%restricted_llf,state%theta0,state%values
        if (ios==0) flush(unit,iostat=ios)
        if (ios/=0) then
            close(unit,status='delete',iostat=ios)
            return
        end if
        close(unit,iostat=ios)
        if (ios/=0) return
        call ci_checksum(filename,.false.,checked,digest)
        if (.not.checked) return
        open(newunit=unit,file=filename,status='old',position='append',access='stream', &
            form='unformatted',action='write',iostat=ios)
        if (ios/=0) return
        write(unit,iostat=ios) digest
        if (ios==0) flush(unit,iostat=ios)
        close(unit)
        if (ios/=0) return
        state%generation=generation
        ok=.true.
        message='OK'
    end subroutine write_joint_checkpoint

    subroutine read_joint_checkpoint(path,start,covariance,restriction,target,groups,y,context, &
        seed,limit,tolerance,level,method,state,ok,message)
        !! Reject model/seed/options mismatch; recover newest CRC-valid slot.
        character(len=*), intent(in) :: path        !! checkpoint base prefix
        real(dp), intent(in) :: start(:)           !! original internal estimates
        real(dp), intent(in) :: covariance(:,:)    !! original fit covariance
        real(dp), intent(in) :: restriction(:,:)   !! (q,p) restrictions
        real(dp), intent(in) :: target(:)          !! (q) null vector
        integer, intent(in) :: groups(:)           !! original cluster memberships
        real(dp), intent(in) :: y(:)               !! original count observations
        real(dp), intent(in) :: context(:)         !! model and design matrix fingerprint
        integer, intent(in) :: seed               !! Park-Miller seed
        integer, intent(in) :: limit              !! nonlinear iteration cap
        real(dp), intent(in) :: tolerance         !! fitting tolerance
        real(dp), intent(in) :: level             !! confidence level
        character(len=*), intent(in) :: method     !! fixed or studentized
        type(count_joint_checkpoint_state), intent(out) :: state !! latest valid checkpoint
        logical, intent(out) :: ok                 !! found matching, intact saved state
        character(len=*), intent(out) :: message  !! diagnostic
        character(len=24), parameter :: magic='SMF-JOINT-RESTART-0001'
        character(len=24) :: read_magic
        character(len=12) :: stored_method
        character(len=:), allocatable :: filename
        type(count_joint_checkpoint_state) :: candidate
        real(dp), allocatable :: old_start(:),old_cov(:,:),old_r(:,:),old_target(:),old_y(:),old_context(:)
        integer, allocatable :: old_groups(:)
        integer :: slot,unit,ios,generation,p,q,n,c,attempted,rng,stored_seed,stored_limit
        integer(int64) :: digest
        real(dp) :: stored_tol,stored_level
        logical :: exists,valid_checksum
        ok=.false.
        message='Joint bootstrap checkpoint: no valid matching state (missing, changed or damaged)'
        if (size(groups)/=size(y)) return
        do slot=0,1
            filename=trim(path)//'.'//achar(iachar('0')+slot)
            inquire(file=filename,exist=exists,iostat=ios)
            if (ios/=0 .or. .not.exists) cycle
            call ci_checksum(filename,.true.,valid_checksum,digest)
            if (.not.valid_checksum) cycle
            open(newunit=unit,file=filename,status='old',access='stream',form='unformatted', &
                action='read',iostat=ios)
            if (ios/=0) cycle
            read(unit,iostat=ios) read_magic
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (read_magic/=magic) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) generation,p,q,n,c,attempted,rng
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (generation<1 .or. (ok.and.generation<=state%generation) .or. &
                p/=size(start) .or. q/=size(target) .or. n/=size(y) .or. &
                c/=size(context) .or. attempted<1 .or. attempted>1000000 .or. &
                rng<1 .or. rng>=2147483647) then
                close(unit)
                cycle
            end if
            read(unit,iostat=ios) stored_seed,stored_limit,stored_tol,stored_level,stored_method
            if (ios/=0) then
                close(unit)
                cycle
            end if
            if (stored_seed/=seed .or. stored_limit/=limit .or. stored_tol/=tolerance .or. &
                stored_level/=level .or. stored_method/=method) then
                close(unit)
                cycle
            end if
            allocate(old_start(p),old_cov(p,p),old_r(q,p),old_target(q), &
                old_groups(n),old_y(n),old_context(c))
            read(unit,iostat=ios) old_start,old_cov,old_r,old_target,old_groups,old_y,old_context
            if (ios/=0) then
                close(unit)
                deallocate(old_start,old_cov,old_r,old_target,old_groups,old_y,old_context)
                cycle
            end if
            if (.not.all(old_start==start) .or. .not.all(old_cov==covariance) .or. &
                .not.all(old_r==restriction) .or. .not.all(old_target==target) .or. &
                .not.all(old_groups==groups) .or. .not.all(old_y==y) .or. &
                .not.all(old_context==context)) then
                close(unit)
                deallocate(old_start,old_cov,old_r,old_target,old_groups,old_y,old_context)
                cycle
            end if
            deallocate(old_start,old_cov,old_r,old_target,old_groups,old_y,old_context)
            candidate=count_joint_checkpoint_state()
            allocate(candidate%theta0(p),candidate%values(attempted))
            read(unit,iostat=ios) candidate%restricted_llf,candidate%theta0,candidate%values
            close(unit)
            if (ios/=0) cycle
            if (.not.ieee_is_finite(candidate%restricted_llf) .or. &
                .not.all(ieee_is_finite(candidate%theta0))) cycle
            if (maxval(abs(matmul(restriction,candidate%theta0)-target))>1.0e-7_dp) cycle
            if (any(ieee_is_finite(candidate%values).and.candidate%values<0.0_dp)) cycle
            candidate%generation=generation
            candidate%n_attempted=attempted
            candidate%rng_state=rng
            state=candidate
            ok=.true.
            message='OK'
        end do
    end subroutine read_joint_checkpoint

    function count_joint_wald_test(params,covariance,restriction,target,denominator_df) result(out)
        !! Joint Wald test R*params=target.  Covariance and parameters must use
        !! the same scale (the public reported alpha scale for NB2 models).
        real(dp), intent(in) :: params(:)              !! (p) fitted parameters, reported scale
        real(dp), intent(in) :: covariance(:,:)        !! (p,p) covariance of reported parameters
        real(dp), intent(in) :: restriction(:,:)       !! (q,p) full-row-rank contrast matrix
        real(dp), intent(in) :: target(:)              !! (q) hypothesized contrast values
        integer, optional, intent(in) :: denominator_df !! optional cluster degrees of freedom
        type(count_joint_wald_results) :: out         !! Wald statistic and reference p-value
        real(dp), allocatable :: inverse(:,:), rrank(:,:), inverse_rank(:,:)
        real(dp) :: w,df,prob
        integer :: q,p
        logical :: valid
        p=size(params)
        q=size(restriction,1)
        if (p<1 .or. q<1 .or. q>p .or. size(restriction,2)/=p .or. size(target)/=q) then
            out%message='Joint Wald: incompatible restriction, target, or parameter dimensions'
            return
        end if
        if (size(covariance,1)/=p .or. size(covariance,2)/=p) then
            out%message='Joint Wald: covariance shape does not match parameter count'
            return
        end if
        if (.not. all(ieee_is_finite(params)) .or. .not. all(ieee_is_finite(covariance)) .or. &
            .not. all(ieee_is_finite(restriction)) .or. .not. all(ieee_is_finite(target))) then
            out%message='Joint Wald: nonfinite input'
            return
        end if
        rrank=matmul(restriction,transpose(restriction))
        call inverse_positive_definite(rrank,inverse_rank,valid)
        if (.not.valid) then
            out%message='Joint Wald: restrictions are linearly dependent'
            return
        end if
        out%n_restrictions=q
        out%contrasts=matmul(restriction,params)-target
        out%contrast_cov=matmul(matmul(restriction,covariance),transpose(restriction))
        out%contrast_cov=0.5_dp*(out%contrast_cov+transpose(out%contrast_cov))
        call inverse_positive_definite(out%contrast_cov,inverse,valid)
        if (.not.valid) then
            out%message='Joint Wald: contrast covariance not positive definite'
            return
        end if
        w=dot_product(out%contrasts,matmul(inverse,out%contrasts))
        if (.not.ieee_is_finite(w)) then
            out%message='Joint Wald: nonfinite statistic'
            return
        end if
        out%wald=max(0.0_dp,w)
        out%fvalue=out%wald/real(q,dp)
        out%pvalue_chisq=gammaincc(0.5_dp*real(q,dp),0.5_dp*out%wald)
        out%pvalue=out%pvalue_chisq
        if (present(denominator_df)) then
            if (denominator_df>0) then
                if (denominator_df<=q-1) then
                    out%message='Joint Wald: too few clusters for joint reference inference'
                    return
                end if
                out%denominator_df=denominator_df
                df=real(denominator_df,dp)
                prob=df/(df+out%wald)
                out%pvalue=betainc(0.5_dp*df,0.5_dp*real(q,dp),prob)
            end if
        end if
        if (.not.ieee_is_finite(out%pvalue)) then
            out%message='Joint Wald: nonfinite reference p-value'
            return
        end if
        out%pvalue=max(0.0_dp,min(1.0_dp,out%pvalue))
        out%status=0
        out%message='OK (chi-square or approximate cluster F reference)'
    end function count_joint_wald_test

    function count_joint_wild_refit(start,covariance,restriction,target,groups,loglike, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,checkpoint_file, &
        resume_checkpoint,checkpoint_every,checkpoint_context,checkpoint_y,cache_state) result(out)
        !! Null-constrained, cluster-weighted nonlinear bootstrap of the joint
        !! Wald statistic.  By default uses fixed original contrast covariance;
        !! statistic='studentized' instead recalculates cluster sandwich covariance
        !! from each weighted nonlinear refit. R uses internal coefficients.
        !! The caller must prohibit R columns for log-transformed dispersion.
        real(dp), intent(in) :: start(:)             !! (p) unrestricted internal parameter vector
        real(dp), intent(in) :: covariance(:,:)      !! (p,p) original covariance; linear restricted columns only
        real(dp), intent(in) :: restriction(:,:)     !! (q,p) full-row-rank linear restrictions
        real(dp), intent(in) :: target(:)            !! (q) null values of R*theta
        integer, intent(in) :: groups(:)            !! (n) group IDs, arbitrary integers
        procedure(count_loglike_callback) :: loglike !! fitted likelihood and per-observation scores
        integer, optional, intent(in) :: n_reps     !! default 199, minimum 19
        integer, optional, intent(in) :: seed       !! local Park-Miller seed
        real(dp), optional, intent(in) :: confidence_level !! empirical quantile, default 0.95
        integer, optional, intent(in) :: max_iter   !! refit maximum BFGS iterations
        real(dp), optional, intent(in) :: tol       !! free-score tolerance
        character(len=*), optional, intent(in) :: statistic !! fixed (default) or studentized
        character(len=*), optional, intent(in) :: checkpoint_file !! two-slot durable checkpoint prefix
        logical, optional, intent(in) :: resume_checkpoint !! continue saved attempts
        integer, optional, intent(in) :: checkpoint_every !! save after this many new draws
        real(dp), optional, intent(in) :: checkpoint_context(:) !! original designs, type and offsets
        real(dp), optional, intent(in) :: checkpoint_y(:) !! original count data
        type(count_joint_checkpoint_state), optional, intent(inout) :: cache_state !! in-memory exact continuation
        type(count_joint_wild_results) :: out      !! joint null test, distribution and acceptance
        real(dp), allocatable :: theta0(:),theta(:),particular(:),basis(:,:), projector(:,:), &
            rr_inverse(:,:),rr(:,:),contrast_inverse(:,:),v(:),tmp(:),free(:),tilt(:), &
            total(:),score(:),indiv(:,:),llobs(:),weight_group(:),weight_obs(:), &
            attempts(:),good(:),sorted(:),contrast(:),draw_cov(:,:),draw_inverse(:,:)
        integer, allocatable :: labels(:),obs_group(:)
        integer :: p,q,n,ng,g,i,j,k,b,ntries,rng,limit,rank,slot,nhits,initial_seed, &
            first_new,checkpoint_stride
        real(dp) :: u,level,tolerance,gradnorm,ll,norm
        logical :: valid,converged,valid_cov,studentized,use_checkpoint,do_resume,checkpoint_ok,from_cache
        character(len=160) :: checkpoint_message
        type(count_joint_checkpoint_state) :: joint_state
        p=size(start)
        q=size(restriction,1)
        n=size(groups)
        if (p<2 .or. q<1 .or. q>p .or. n<=p .or. size(restriction,2)/=p .or. &
            size(target)/=q .or. size(covariance,1)/=p .or. size(covariance,2)/=p) then
            out%message='Joint wild bootstrap: invalid parameter/restriction/cluster dimensions'
            return
        end if
        if (.not.all(ieee_is_finite(start)) .or. .not.all(ieee_is_finite(restriction)) .or. &
            .not.all(ieee_is_finite(target))) then
            out%message='Joint wild bootstrap: nonfinite coefficients or restrictions'
            return
        end if
        allocate(labels(n),obs_group(n))
        ng=0
        do i=1,n
            do g=1,ng
                if (labels(g)==groups(i)) exit
            end do
            if (g>ng) then
                ng=ng+1
                labels(ng)=groups(i)
            end if
            obs_group(i)=g
        end do
        out%n_groups=ng
        if (ng<=max(2,q)) then
            out%message='Joint wild bootstrap: need more independent clusters than restrictions'
            return
        end if
        out%statistic='fixed'
        if (present(statistic)) then
            select case(trim(adjustl(statistic)))
            case('fixed','studentized')
                out%statistic=trim(adjustl(statistic))
            case default
                out%message='Joint wild bootstrap: statistic must be fixed or studentized'
                return
            end select
        end if
        studentized=out%statistic=='studentized'
        ntries=199
        if (present(n_reps)) ntries=n_reps
        if (ntries<19) then
            out%message='Joint wild bootstrap: n_reps must be at least 19'
            return
        end if
        rng=20261114
        if (present(seed)) rng=seed
        if (rng<1 .or. rng>=2147483647) then
            out%message='Joint wild bootstrap: seed outside Park-Miller range'
            return
        end if
        initial_seed=rng
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        if (.not.ieee_is_finite(level) .or. level<=0.0_dp .or. level>=1.0_dp) then
            out%message='Joint wild bootstrap: confidence_level must be in (0,1)'
            return
        end if
        limit=180
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-5_dp
        if (present(tol)) tolerance=tol
        if (limit<1 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            out%message='Joint wild bootstrap: max_iter and tol must be positive'
            return
        end if
        use_checkpoint=present(checkpoint_file)
        from_cache=.false.
        if (present(cache_state)) then
            if (use_checkpoint) then
                out%message='Joint wild bootstrap: memory and disk continuation cannot be combined'
                return
            end if
            from_cache=cache_state%n_attempted>0
            if (from_cache) then
                if (.not.allocated(cache_state%values) .or. .not.allocated(cache_state%theta0)) then
                    out%message='Joint wild bootstrap: incomplete in-memory continuation'
                    return
                end if
                if (cache_state%n_attempted>ntries .or. &
                    size(cache_state%values)/=cache_state%n_attempted .or. &
                    size(cache_state%theta0)/=p) then
                    out%message='Joint wild bootstrap: inconsistent in-memory continuation'
                    return
                end if
                out%n_reused_reps=cache_state%n_attempted
                rng=cache_state%rng_state
            end if
        end if
        do_resume=.false.
        if (present(resume_checkpoint)) do_resume=resume_checkpoint
        if (.not.use_checkpoint .and. (present(resume_checkpoint) .or. &
            present(checkpoint_every) .or. present(checkpoint_context) .or. &
            present(checkpoint_y))) then
            out%message='Joint bootstrap: checkpoint_file required for restart options'
            return
        end if
        checkpoint_stride=25
        if (present(checkpoint_every)) checkpoint_stride=checkpoint_every
        if (checkpoint_stride<1) then
            out%message='Joint bootstrap: checkpoint_every must be positive'
            return
        end if
        if (use_checkpoint) then
            if (.not.present(checkpoint_context) .or. .not.present(checkpoint_y)) then
                out%message='Joint bootstrap: original response and model context required for restart'
                return
            end if
            if (len_trim(checkpoint_file)==0) then
                out%message='Joint bootstrap: checkpoint_file must not be empty'
                return
            end if
            if (size(checkpoint_y)/=n) then
                out%message='Joint bootstrap: saved response length does not match cluster count'
                return
            end if
            if (do_resume) then
                call read_joint_checkpoint(checkpoint_file,start,covariance,restriction,target,groups, &
                    checkpoint_y,checkpoint_context,initial_seed,limit,tolerance,level, &
                    out%statistic,joint_state,checkpoint_ok,checkpoint_message)
                if (.not.checkpoint_ok) then
                    out%message=checkpoint_message
                    return
                end if
                if (joint_state%n_attempted>ntries) then
                    out%message='Joint bootstrap: n_reps cannot decrease on resumption'
                    return
                end if
                out%checkpoint_loaded=.true.
                out%n_reused_reps=joint_state%n_attempted
                rng=joint_state%rng_state
            else
                call reset_lr_checkpoint(checkpoint_file,checkpoint_ok,checkpoint_message)
                if (.not.checkpoint_ok) then
                    out%message=checkpoint_message
                    return
                end if
            end if
        end if
        out%asymptotic=count_joint_wald_test(start,covariance,restriction,target,ng-1)
        if (out%asymptotic%status/=0) then
            out%message=out%asymptotic%message
            return
        end if
        out%observed_wald=out%asymptotic%wald
        out%n_reps=ntries
        out%confidence_level=level
        rr=matmul(restriction,transpose(restriction))
        call inverse_positive_definite(rr,rr_inverse,valid)
        if (.not.valid) then
            out%message='Joint wild bootstrap: restriction rows must be independent'
            return
        end if
        particular=start-matmul(transpose(restriction), &
            matmul(rr_inverse,matmul(restriction,start)-target))
        allocate(projector(p,p))
        projector=0.0_dp
        do i=1,p
            projector(i,i)=1.0_dp
        end do
        projector=projector-matmul(transpose(restriction),matmul(rr_inverse,restriction))
        k=p-q
        allocate(basis(p,k))
        rank=0
        do j=1,p
            v=projector(:,j)
            do i=1,rank
                v=v-dot_product(basis(:,i),v)*basis(:,i)
            end do
            ! A second pass stabilizes the nullspace basis for nearly collinear columns.
            do i=1,rank
                v=v-dot_product(basis(:,i),v)*basis(:,i)
            end do
            norm=sqrt(dot_product(v,v))
            if (norm>1.0e-8_dp .and. rank<k) then
                rank=rank+1
                basis(:,rank)=v/norm
            end if
        end do
        if (rank/=k) then
            out%message='Joint wild bootstrap: could not construct restriction nullspace'
            return
        end if
        if (k>0 .and. .not.(use_checkpoint.and.do_resume) .and. .not.from_cache) then
            allocate(free(k))
            free=matmul(transpose(basis),start-particular)
            allocate(tmp(k))
            tmp=0.0_dp
            call optimize_callback(reduced_likelihood,free,tmp,0,0.0_dp, &
                limit,tolerance,gradnorm,converged)
            if (.not.converged) then
                out%message='Joint wild bootstrap: null-constrained MLE failed to converge'
                return
            end if
            theta0=particular+matmul(basis,free)
        else if (use_checkpoint.and.do_resume) then
            theta0=joint_state%theta0
        else if (from_cache) then
            theta0=cache_state%theta0
        else
            theta0=particular
        end if
        if (maxval(abs(matmul(restriction,theta0)-target))>1.0e-7_dp) then
            out%message='Joint wild bootstrap: constrained fit violates restrictions'
            return
        end if
        call loglike(theta0,ll,total,valid,indiv)
        if (.not.valid) then
            out%message='Joint wild bootstrap: invalid score at restricted MLE'
            return
        end if
        if (size(indiv,1)/=n .or. size(indiv,2)/=p .or. .not.all(ieee_is_finite(indiv))) then
            out%message='Joint wild bootstrap: observation scores invalid'
            return
        end if
        if (from_cache) then
            if (abs(ll-cache_state%restricted_llf)>1.0e-8_dp*max(1.0_dp,abs(ll))) then
                out%message='Joint bootstrap: cached restricted likelihood changed'
                return
            end if
        end if
        if (use_checkpoint.and.do_resume) then
            if (abs(ll-joint_state%restricted_llf)>1.0e-8_dp*max(1.0_dp,abs(ll))) then
                out%message='Joint bootstrap: restricted likelihood changed since checkpoint'
                return
            end if
        end if
        out%restricted_llf=ll
        out%restricted_params=theta0
        out%restricted_gradient_inf=0.0_dp
        if (k>0) out%restricted_gradient_inf=maxval(abs(matmul(transpose(basis),total)))
        ! This also checks the original contrast covariance. In studentized mode
        ! it is replaced draw by draw by a reestimated cluster covariance.
        call inverse_positive_definite(out%asymptotic%contrast_cov,contrast_inverse,valid)
        if (.not.valid) then
            out%message='Joint wild bootstrap: singular contrast covariance'
            return
        end if
        allocate(attempts(ntries),weight_group(ng),weight_obs(n),tilt(p))
        attempts=ieee_value(0.0_dp,ieee_quiet_nan)
        first_new=1
        if (use_checkpoint.and.do_resume) then
            attempts(:joint_state%n_attempted)=joint_state%values
            first_new=joint_state%n_attempted+1
        else if (from_cache) then
            attempts(:cache_state%n_attempted)=cache_state%values
            first_new=cache_state%n_attempted+1
        end if
        tilt=-total
        do b=first_new,ntries
            do g=1,ng
                call next_uniform(rng,u)
                weight_group(g)=merge(0.0_dp,2.0_dp,u<0.5_dp)
            end do
            do i=1,n
                weight_obs(i)=weight_group(obs_group(i))
            end do
            theta=theta0
            call optimize_callback(loglike,theta,tilt,0,0.0_dp, &
                limit,tolerance,gradnorm,converged,weight_obs)
            if (converged .and. studentized) then
                call refitted_cluster_contrast(loglike,theta,restriction,groups,weight_obs, &
                    weight_group,draw_cov,valid_cov)
                if (valid_cov) call inverse_positive_definite(draw_cov,draw_inverse,valid_cov)
                converged=converged.and.valid_cov
            end if
            if (converged) then
                contrast=matmul(restriction,theta)-target
                if (studentized) then
                    u=dot_product(contrast,matmul(draw_inverse,contrast))
                else
                    u=dot_product(contrast,matmul(contrast_inverse,contrast))
                end if
                if (ieee_is_finite(u) .and. u>=0.0_dp) attempts(b)=u
            end if
            if (use_checkpoint) then
                if (mod(b,checkpoint_stride)==0 .or. b==ntries) then
                    joint_state%n_attempted=b
                    joint_state%rng_state=rng
                    joint_state%theta0=theta0
                    joint_state%restricted_llf=out%restricted_llf
                    joint_state%values=attempts(:b)
                    call write_joint_checkpoint(checkpoint_file,start,covariance,restriction,target, &
                        groups,checkpoint_y,checkpoint_context,initial_seed,limit,tolerance,level, &
                        out%statistic,joint_state,checkpoint_ok,checkpoint_message)
                    if (.not.checkpoint_ok) then
                        out%message=checkpoint_message
                        return
                    end if
                    out%checkpoint_written=.true.
                end if
            end if
        end do
        if (present(cache_state)) then
            cache_state%n_attempted=ntries
            cache_state%rng_state=rng
            cache_state%theta0=theta0
            cache_state%restricted_llf=out%restricted_llf
            cache_state%values=attempts
        end if
        out%n_success=count(ieee_is_finite(attempts))
        out%n_failed=ntries-out%n_success
        if (out%n_success<max(10,ceiling(0.90_dp*real(ntries,dp)))) then
            out%message='Joint wild bootstrap: too many failed nonlinear refits'
            return
        end if
        good=pack(attempts,ieee_is_finite(attempts))
        out%bootstrap_wald=good
        nhits=count(good>=out%observed_wald)
        out%pvalue=real(nhits+1,dp)/real(out%n_success+1,dp)
        sorted=good
        call sort_ascending(sorted)
        slot=max(1,min(out%n_success,ceiling(level*real(out%n_success+1,dp))))
        out%critical_value=sorted(slot)
        out%null_accepted=(out%pvalue>1.0_dp-level)
        out%status=0
        if (out%n_failed>0) then
            out%message='OK (failed refits excluded; bootstrap p-value conditional on successes)'
        else
            if (studentized) then
                out%message='OK (studentized joint wild-cluster refitted sandwich bootstrap)'
            else
                out%message='OK (null-constrained nonlinear wild-cluster Wald bootstrap)'
            end if
        end if
    contains
        subroutine reduced_likelihood(coef,ll_value,gradient,valid_value,score_obs,ll_obs)
            !! Callback for the restriction nullspace; only nuisance directions remain.
            real(dp), intent(in) :: coef(:)             !! (k) free nullspace coefficients
            real(dp), intent(out) :: ll_value           !! profile log likelihood
            real(dp), allocatable, intent(out) :: gradient(:) !! reduced score
            logical, intent(out) :: valid_value        !! finite projected likelihood
            real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! n by k score
            real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! per-observation loglike
            real(dp), allocatable :: full_score(:),individual(:,:)
            real(dp), allocatable :: full_llobs(:)
            real(dp), allocatable :: full_theta(:)
            full_theta=particular+matmul(basis,coef)
            if (present(score_obs).and.present(ll_obs)) then
                call loglike(full_theta,ll_value,full_score,valid_value,individual,full_llobs)
                if (.not.valid_value) return
                score_obs=matmul(individual,basis)
                ll_obs=full_llobs
            else
                call loglike(full_theta,ll_value,full_score,valid_value)
                if (.not.valid_value) return
            end if
            gradient=matmul(transpose(basis),full_score)
        end subroutine reduced_likelihood
    end function count_joint_wild_refit

    function count_joint_invert_wild(start,covariance,restriction,targets,groups,loglike, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,checkpoint_file, &
        resume_checkpoint,checkpoint_every,checkpoint_context,checkpoint_y, &
        adaptive_reps,max_reps,batch_reps,mc_control,mc_error_rate, &
        edges,max_refinements,boundary_tol,max_total_reps) result(region)
        !! Grid inversion: each column of targets is a separate joint null.
        !! This is not a rectangular confidence band or a convex-hull estimate.
        real(dp), intent(in) :: start(:)              !! unrestricted internal parameter vector
        real(dp), intent(in) :: covariance(:,:)       !! selected covariance, reported scale
        real(dp), intent(in) :: restriction(:,:)      !! (q,p) contrasts
        real(dp), intent(in) :: targets(:,:)          !! (q,m) candidate null vectors
        integer, intent(in) :: groups(:)             !! (n) cluster IDs
        procedure(count_loglike_callback) :: loglike !! likelihood callback
        integer, optional, intent(in) :: n_reps      !! default 199 bootstrap draws per null
        integer, optional, intent(in) :: seed        !! local deterministic RNG seed
        real(dp), optional, intent(in) :: confidence_level !! test inversion coverage
        integer, optional, intent(in) :: max_iter    !! optimizer iterations per refit
        real(dp), optional, intent(in) :: tol        !! optimizer tolerance
        character(len=*), optional, intent(in) :: statistic !! fixed or studentized
        character(len=*), optional, intent(in) :: checkpoint_file !! per-candidate checkpoint prefix
        logical, optional, intent(in) :: resume_checkpoint !! reuse saved draws for tested candidates
        integer, optional, intent(in) :: checkpoint_every !! attempted refits per saved batch
        real(dp), optional, intent(in) :: checkpoint_context(:) !! fitted model and design context
        real(dp), optional, intent(in) :: checkpoint_y(:) !! original count outcomes
        logical, optional, intent(in) :: adaptive_reps !! enable per-null batch continuation
        integer, optional, intent(in) :: max_reps !! maximum attempted draws for each null
        integer, optional, intent(in) :: batch_reps !! attempts in an additional MC batch
        character(len=*), optional, intent(in) :: mc_control !! pointwise or simultaneous CS
        real(dp), optional, intent(in) :: mc_error_rate !! MC failure probability, not test alpha
        integer, optional, intent(in) :: edges(:,:) !! (2,E), user-defined adjacent candidate indices
        integer, optional, intent(in) :: max_refinements !! maximum certified-edge bisections
        real(dp), optional, intent(in) :: boundary_tol !! minimum Euclidean edge length for bisection
        integer, optional, intent(in) :: max_total_reps !! aggregate attempted-draw cap
        type(count_joint_region_results) :: region  !! per-candidate membership and failure flags
        type(count_joint_wild_results) :: test       !! one joint test per candidate null
        real(dp) :: level
        integer :: j,m,q
        logical :: use_checkpoint,do_resume,has0,has1,point_resume
        real(dp), allocatable :: full_context(:)
        character(len=16) :: point_id
        character(len=:), allocatable :: point_path
        if (present(adaptive_reps) .or. present(max_reps) .or. present(batch_reps) .or. &
            present(mc_control) .or. present(mc_error_rate) .or. present(edges) .or. &
            present(max_refinements) .or. present(boundary_tol) .or. present(max_total_reps)) then
            region=count_joint_invert_adaptive(start,covariance,restriction,targets,groups,loglike, &
                n_reps,seed,confidence_level,max_iter,tol,statistic,adaptive_reps,max_reps, &
                batch_reps,mc_control,mc_error_rate,edges,max_refinements,boundary_tol,max_total_reps, &
                checkpoint_file,resume_checkpoint,checkpoint_every,checkpoint_context,checkpoint_y)
            return
        end if
        q=size(restriction,1)
        m=size(targets,2)
        if (m<1 .or. q<1 .or. size(targets,1)/=q .or. &
            .not.all(ieee_is_finite(targets))) then
            region%message='Joint confidence region: invalid candidate null matrix'
            return
        end if
        use_checkpoint=present(checkpoint_file)
        do_resume=.false.
        if (present(resume_checkpoint)) do_resume=resume_checkpoint
        if (.not.use_checkpoint .and. (present(resume_checkpoint) .or. &
            present(checkpoint_every) .or. present(checkpoint_context) .or. &
            present(checkpoint_y))) then
            region%message='Joint region: checkpoint_file required for restart options'
            return
        end if
        if (use_checkpoint) then
            if (.not.present(checkpoint_context) .or. .not.present(checkpoint_y)) then
                region%message='Joint region: model data and context required for restart'
                return
            end if
            if (len_trim(checkpoint_file)==0) then
                region%message='Joint region: checkpoint_file must not be empty'
                return
            end if
            ! Every point binds its cache to the ENTIRE candidate matrix,
            ! not only its target; reordering or changing the grid is rejected.
            full_context=[checkpoint_context,real(q,dp),real(m,dp),reshape(targets,[q*m])]
            if (do_resume) then
                point_path=trim(checkpoint_file)//'.joint_000001'
                inquire(file=point_path//'.0',exist=has0)
                inquire(file=point_path//'.1',exist=has1)
                if (.not.(has0.or.has1)) then
                    region%message='Joint region: initial checkpoint missing; cannot resume'
                    return
                end if
            end if
        end if
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        allocate(region%targets(q,m),region%pvalues(m),region%accepted(m), &
            region%test_status(m),region%n_failed(m))
        region%targets=targets
        region%accepted=.false.
        region%pvalues=ieee_value(0.0_dp,ieee_quiet_nan)
        region%test_status=1
        region%n_evaluated=m
        region%confidence_level=level
        allocate(region%n_reused_reps(m))
        region%n_reused_reps=0
        do j=1,m
            if (use_checkpoint) then
                write(point_id,'(I6.6)') j
                point_path=trim(checkpoint_file)//'.joint_'//trim(point_id)
                inquire(file=point_path//'.0',exist=has0)
                inquire(file=point_path//'.1',exist=has1)
                point_resume=do_resume.and.(has0.or.has1)
                test=count_joint_wild_refit(start,covariance,restriction,targets(:,j),groups,loglike, &
                    n_reps=n_reps,seed=seed,confidence_level=level,max_iter=max_iter,tol=tol, &
                    statistic=statistic,checkpoint_file=point_path,resume_checkpoint=point_resume, &
                    checkpoint_every=checkpoint_every,checkpoint_context=full_context,checkpoint_y=checkpoint_y)
            else
                test=count_joint_wild_refit(start,covariance,restriction,targets(:,j),groups,loglike, &
                    n_reps=n_reps,seed=seed,confidence_level=level,max_iter=max_iter,tol=tol, &
                    statistic=statistic)
            end if
            region%n_reused_reps(j)=test%n_reused_reps
            region%n_reused_total=region%n_reused_total+test%n_reused_reps
            region%test_status(j)=test%status
            region%n_failed(j)=test%n_failed
            if (test%status/=0) cycle
            region%pvalues(j)=test%pvalue
            region%accepted(j)=test%null_accepted
        end do
        if (all(region%test_status==0)) then
            region%status=0
            region%message='OK (bootstrap inversion on supplied candidate null vectors)'
        else
            region%status=2
            region%message='Joint confidence region: some nonlinear null tests failed'
        end if
    end function count_joint_invert_wild

    function count_joint_invert_adaptive(start,covariance,restriction,targets,groups,loglike, &
        n_reps,seed,confidence_level,max_iter,tol,statistic,adaptive_reps,max_reps, &
        batch_reps,mc_control,mc_error_rate,edges,max_refinements,boundary_tol,max_total_reps, &
        checkpoint_file,resume_checkpoint,checkpoint_every,checkpoint_context,checkpoint_y) result(region)
        !! Adaptive evaluation of an explicitly supplied multivariate candidate graph.
        !! MC certification concerns bootstrap-tail decision error, NOT region coverage.
        !! Edge bisection is permitted only between certified opposite decisions.
        real(dp), intent(in) :: start(:)              !! (p) fitted internal regression parameters
        real(dp), intent(in) :: covariance(:,:)       !! (p,p) selected covariance on internal scale
        real(dp), intent(in) :: restriction(:,:)      !! (q,p) full-rank linear restrictions
        real(dp), intent(in) :: targets(:,:)          !! (q,m) initial candidate null vectors
        integer, intent(in) :: groups(:)             !! (n) one-way clustering labels
        procedure(count_loglike_callback) :: loglike !! analytic log-likelihood and score
        integer, optional, intent(in) :: n_reps       !! pilot attempted draws, minimum 19
        integer, optional, intent(in) :: seed         !! root PRNG seed (distinct derived stream per null)
        real(dp), optional, intent(in) :: confidence_level !! nominal confidence level
        integer, optional, intent(in) :: max_iter     !! BFGS cap
        real(dp), optional, intent(in) :: tol         !! convergence tolerance
        character(len=*), optional, intent(in) :: statistic !! fixed or studentized
        logical, optional, intent(in) :: adaptive_reps !! grow MC batches on uncertified hypotheses
        integer, optional, intent(in) :: max_reps     !! per-null limit on attempted draws
        integer, optional, intent(in) :: batch_reps   !! additional attempted draws per step
        character(len=*), optional, intent(in) :: mc_control !! simultaneous or pointwise
        real(dp), optional, intent(in) :: mc_error_rate !! total error probability, NOT test size
        integer, optional, intent(in) :: edges(:,:)  !! (2,E), user-defined candidate adjacency
        integer, optional, intent(in) :: max_refinements !! certified-edge midpoint limit
        real(dp), optional, intent(in) :: boundary_tol !! minimum Euclidean edge length to bisect
        integer, optional, intent(in) :: max_total_reps !! global attempted-simulation cap
        character(len=*), optional, intent(in) :: checkpoint_file !! two-slot adaptive scheduler checkpoint prefix
        logical, optional, intent(in) :: resume_checkpoint !! require matching checkpoint to resume
        integer, optional, intent(in) :: checkpoint_every !! minimum new draws between durable snapshots
        real(dp), optional, intent(in) :: checkpoint_context(:) !! full fitted model design and offsets
        real(dp), optional, intent(in) :: checkpoint_y(:) !! original observed response
        type(count_joint_region_results) :: region  !! results for all evaluated points
        type(count_joint_checkpoint_state), allocatable :: cache(:)
        type(count_joint_region_checkpoint_state) :: snapshot
        real(dp), allocatable :: nodes(:,:),probs(:),lo(:),hi(:),risk(:),mid(:)
        integer, allocatable :: graph(:,:),graph_initial(:,:),tried(:),failed(:),extreme(:),status(:),reused(:)
        logical, allocatable :: ca(:),cr(:),provisional(:),visited(:)
        integer :: m,q,initial,ceiling_reps,step,base_seed,total_cap,spent,insert_limit, &
            j,e,i,k,pick,next_reps,refinements,point,edge_select,skipped, &
            limit,checkpoint_stride,last_saved_spent,last_saved_refinements,last_saved_skipped
        real(dp) :: alpha,level,family_risk,tol_edge,length,best_length,tolerance
        logical :: grow,simultaneous,budget_exhausted,duplicate,use_checkpoint,do_resume,checkpoint_ok, &
            last_saved_budget_exhausted
        character(len=16) :: control
        character(len=12) :: method
        character(len=160) :: checkpoint_message
        m=size(targets,2)
        q=size(restriction,1)
        if (m<1 .or. q<1 .or. size(targets,1)/=q .or. &
            .not.all(ieee_is_finite(targets))) then
            region%message='Adaptive joint region: invalid candidate null matrix'
            return
        end if
        initial=199
        if (present(n_reps)) initial=n_reps
        grow=.false.
        if (present(adaptive_reps)) grow=adaptive_reps
        ceiling_reps=initial
        if (grow) ceiling_reps=max(initial,999)
        if (present(max_reps)) ceiling_reps=max_reps
        step=20
        if (present(batch_reps)) step=batch_reps
        level=0.95_dp
        if (present(confidence_level)) level=confidence_level
        family_risk=0.05_dp
        if (present(mc_error_rate)) family_risk=mc_error_rate
        control='simultaneous'
        if (present(mc_control)) control=trim(adjustl(mc_control))
        simultaneous=control=='simultaneous'
        if (control/='simultaneous' .and. control/='pointwise') then
            region%message='Adaptive joint region: mc_control must be simultaneous or pointwise'
            return
        end if
        if (initial<19 .or. ceiling_reps<initial .or. step<1 .or. &
            .not.ieee_is_finite(level) .or. level<=0.0_dp .or. level>=1.0_dp .or. &
            .not.ieee_is_finite(family_risk) .or. family_risk<=0.0_dp .or. family_risk>=1.0_dp) then
            region%message='Adaptive joint region: invalid replication limits or error probabilities'
            return
        end if
        base_seed=20261114
        if (present(seed)) base_seed=seed
        if (base_seed<1 .or. base_seed>=2147483647) then
            region%message='Adaptive joint region: seed outside Park-Miller range'
            return
        end if
        insert_limit=0
        if (present(max_refinements)) insert_limit=max_refinements
        tol_edge=0.0_dp
        if (present(boundary_tol)) tol_edge=boundary_tol
        if (insert_limit<0 .or. .not.ieee_is_finite(tol_edge) .or. tol_edge<0.0_dp) then
            region%message='Adaptive joint region: invalid refinement options'
            return
        end if
        allocate(graph(2,0))
        if (present(edges)) then
            if (size(edges,1)/=2) then
                region%message='Adaptive joint region: edges must be (2,E)'
                return
            end if
            if (any(edges<1) .or. any(edges>m)) then
                region%message='Adaptive joint region: edge index outside candidate range'
                return
            end if
            if (any(edges(1,:)==edges(2,:))) then
                region%message='Adaptive joint region: self-connected edge'
                return
            end if
            graph=edges
        end if
        if (insert_limit>0 .and. size(graph,2)==0) then
            region%message='Adaptive joint region: supply edges for certified bisection'
            return
        end if
        graph_initial=graph
        total_cap=huge(0)-100
        if (present(max_total_reps)) total_cap=max_total_reps
        if (total_cap<1 .or. int(initial,int64)*int(m,int64)>int(total_cap,int64)) then
            region%message='Adaptive joint region: shared budget cannot fund the initial grid'
            return
        end if
        use_checkpoint=present(checkpoint_file)
        do_resume=.false.
        if (present(resume_checkpoint)) do_resume=resume_checkpoint
        if (.not.use_checkpoint.and.(present(resume_checkpoint).or.present(checkpoint_every).or. &
            present(checkpoint_context).or.present(checkpoint_y))) then
            region%message='Adaptive joint checkpoint: checkpoint_file required'
            return
        end if
        checkpoint_stride=max(1,initial)
        if (present(checkpoint_every)) checkpoint_stride=checkpoint_every
        if (checkpoint_stride<1) then
            region%message='Adaptive joint checkpoint: checkpoint_every must be positive'
            return
        end if
        limit=180
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-5_dp
        if (present(tol)) tolerance=tol
        method='fixed'
        if (present(statistic)) method=trim(adjustl(statistic))
        if (limit<1 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp .or. &
            (method/='fixed'.and.method/='studentized')) then
            region%message='Adaptive joint checkpoint: invalid optimizer settings or statistic'
            return
        end if
        if (use_checkpoint) then
            if (.not.present(checkpoint_y).or..not.present(checkpoint_context)) then
                region%message='Adaptive joint checkpoint: fitted model data and context required'
                return
            end if
            if (len_trim(checkpoint_file)==0 .or. size(checkpoint_y)/=size(groups)) then
                region%message='Adaptive joint checkpoint: invalid file prefix or response length'
                return
            end if
            if (do_resume) then
                call read_joint_region_checkpoint(checkpoint_file,start,covariance,restriction,targets, &
                    graph,groups,checkpoint_y,checkpoint_context,base_seed,limit,tolerance,method, &
                    initial,ceiling_reps,step,insert_limit,level,tol_edge,family_risk, &
                    grow,simultaneous,total_cap,snapshot,checkpoint_ok,checkpoint_message)
                if (.not.checkpoint_ok) then
                    region%message=checkpoint_message
                    return
                end if
                region%checkpoint_loaded=.true.
                region%n_checkpoint_reused=snapshot%spent
            else
                call reset_lr_checkpoint(checkpoint_file,checkpoint_ok,checkpoint_message)
                if (.not.checkpoint_ok) then
                    region%message='Adaptive joint checkpoint: failed to reset old files'
                    return
                end if
            end if
        end if
        alpha=1.0_dp-level
        nodes=targets
        allocate(cache(m),tried(m),failed(m),extreme(m),status(m),reused(m), &
            probs(m),lo(m),hi(m),risk(m),ca(m),cr(m),provisional(m),visited(m))
        tried=0
        failed=0
        extreme=0
        status=1
        reused=0
        probs=ieee_value(0.0_dp,ieee_quiet_nan)
        lo=0.0_dp
        hi=1.0_dp
        ca=.false.
        cr=.false.
        provisional=.false.
        visited=.false.
        spent=0
        refinements=0
        skipped=0
        budget_exhausted=.false.
        last_saved_spent=0
        last_saved_refinements=0
        last_saved_skipped=0
        last_saved_budget_exhausted=.false.
        if (use_checkpoint.and.do_resume) then
            nodes=snapshot%nodes
            graph=snapshot%graph
            cache=snapshot%cache
            tried=snapshot%tried
            failed=snapshot%failed
            extreme=snapshot%extreme
            status=snapshot%status
            reused=snapshot%reused
            probs=snapshot%probs
            lo=snapshot%lo
            hi=snapshot%hi
            risk=snapshot%risk
            ca=snapshot%ca
            cr=snapshot%cr
            provisional=snapshot%provisional
            visited=snapshot%visited
            spent=snapshot%spent
            refinements=snapshot%refinements
            skipped=snapshot%skipped
            budget_exhausted=snapshot%budget_exhausted
            if (total_cap>snapshot%saved_cap) budget_exhausted=.false.
            last_saved_spent=spent
            last_saved_refinements=refinements
            last_saved_skipped=skipped
            last_saved_budget_exhausted=snapshot%budget_exhausted
        else
            do j=1,m
                if (simultaneous) then
                    risk(j)=count_mc_alpha_spend(j,family_risk)
                else
                    risk(j)=family_risk
                end if
            end do
        end if
        ! An interrupted initial-grid evaluation may have saved only a prefix.
        ! Continue the remaining pilot nulls before any scheduling or subdivision.
        do j=1,m
            if (visited(j)) cycle
            call evaluate(j,initial)
            if (use_checkpoint) then
                call save_state(.false.,checkpoint_ok)
                if (.not.checkpoint_ok) then
                    region%message=checkpoint_message
                    return
                end if
            end if
        end do
        do
            pick=0
            if (grow .and. spent<total_cap) then
                ! Prioritize uncertain points adjacent to certified opposite or
                ! decided points. Equal attempt counts use evaluation order.
                do point=1,2
                    do j=1,size(nodes,2)
                        if (.not.visited(j) .or. status(j)/=0 .or. ca(j) .or. cr(j)) cycle
                        if (tried(j)>=ceiling_reps) cycle
                        if (point==1 .and. .not.is_edge_frontier(j)) cycle
                        if (pick==0) then
                            pick=j
                        else if (tried(j)<tried(pick)) then
                            pick=j
                        end if
                    end do
                    if (pick/=0) exit
                end do
            end if
            if (pick/=0) then
                next_reps=min(ceiling_reps,tried(pick)+step, &
                    tried(pick)+total_cap-spent)
                if (next_reps>tried(pick)) then
                    call evaluate(pick,next_reps)
                    if (use_checkpoint) then
                        call save_state(.false.,checkpoint_ok)
                        if (.not.checkpoint_ok) then
                            region%message=checkpoint_message
                            return
                        end if
                    end if
                    cycle
                end if
            end if
            if (refinements>=insert_limit) exit
            edge_select=0
            best_length=tol_edge
            do e=1,size(graph,2)
                i=graph(1,e)
                k=graph(2,e)
                if (.not.((ca(i).and.cr(k)).or.(cr(i).and.ca(k)))) cycle
                length=sqrt(sum((nodes(:,i)-nodes(:,k))**2))
                if (length>best_length) then
                    mid=0.5_dp*(nodes(:,i)+nodes(:,k))
                    duplicate=.false.
                    do j=1,size(nodes,2)
                        if (maxval(abs(nodes(:,j)-mid))<1.0e-12_dp) duplicate=.true.
                    end do
                    if (duplicate) cycle
                    best_length=length
                    edge_select=e
                end if
            end do
            if (edge_select==0) exit
            if (total_cap-spent<initial) then
                skipped=skipped+1
                budget_exhausted=.true.
                exit
            end if
            i=graph(1,edge_select)
            k=graph(2,edge_select)
            mid=0.5_dp*(nodes(:,i)+nodes(:,k))
            nodes=reshape([reshape(nodes,[size(nodes)]),mid],[q,size(nodes,2)+1])
            cache=[cache,count_joint_checkpoint_state()]
            tried=[tried,0]
            failed=[failed,0]
            extreme=[extreme,0]
            status=[status,1]
            reused=[reused,0]
            probs=[probs,ieee_value(0.0_dp,ieee_quiet_nan)]
            lo=[lo,0.0_dp]
            hi=[hi,1.0_dp]
            ca=[ca,.false.]
            cr=[cr,.false.]
            provisional=[provisional,.false.]
            visited=[visited,.false.]
            j=size(nodes,2)
            if (simultaneous) then
                risk=[risk,count_mc_alpha_spend(j,family_risk)]
            else
                risk=[risk,family_risk]
            end if
            graph(:,edge_select)=[i,j]
            graph=reshape([reshape(graph,[size(graph)]),j,k],[2,size(graph,2)+1])
            refinements=refinements+1
            call evaluate(j,initial)
            if (use_checkpoint) then
                call save_state(.false.,checkpoint_ok)
                if (.not.checkpoint_ok) then
                    region%message=checkpoint_message
                    return
                end if
            end if
        end do
        if (use_checkpoint) then
            call save_state(.true.,checkpoint_ok)
            if (.not.checkpoint_ok) then
                region%message=checkpoint_message
                return
            end if
        end if
        region%targets=nodes
        region%pvalues=probs
        region%accepted=ca
        region%test_status=status
        region%n_failed=failed
        region%n_reused_reps=reused
        region%mc_lower=lo
        region%mc_upper=hi
        region%mc_risk=risk
        region%certified_accept=ca
        region%certified_reject=cr
        region%provisional_accepted=provisional
        region%n_attempted=tried
        region%n_extreme=extreme
        region%edges=graph
        region%confidence_level=level
        region%n_evaluated=size(nodes,2)
        region%n_refinements=refinements
        region%n_total_attempted=spent
        region%n_reused_total=sum(reused)
        if (use_checkpoint) region%checkpoint_generation=snapshot%generation
        region%n_certified=count(ca.or.cr)
        region%n_uncertain=size(nodes,2)-region%n_certified
        region%simultaneous_control=simultaneous
        region%n_budget_skipped=skipped
        region%global_budget_exhausted=budget_exhausted.or. &
            (spent>=total_cap .and. region%n_uncertain>0)
        if (region%n_uncertain==0 .and. all(status==0)) then
            region%status=0
            region%message='OK (candidate decisions MC-certified; edges are sampled, not continuous region)'
        else
            region%status=2
            region%message='Joint region incomplete: uncertified candidates or failed nonlinear refits'
        end if
    contains
        subroutine save_state(force,ok)
            !! Commit a coherent scheduler snapshot after completed MC batches.
            logical, intent(in) :: force !! flush pending batches and inserted midpoints
            logical, intent(out) :: ok !! successful durability step
            ok=.true.
            if (.not.force.and.spent-last_saved_spent<checkpoint_stride .and. &
                refinements==last_saved_refinements) return
            if (force.and.spent==last_saved_spent.and.refinements==last_saved_refinements.and. &
                skipped==last_saved_skipped.and. &
                (budget_exhausted.eqv.last_saved_budget_exhausted)) return
            snapshot%initial_nodes=m
            snapshot%spent=spent
            snapshot%refinements=refinements
            snapshot%skipped=skipped
            snapshot%saved_cap=total_cap
            snapshot%budget_exhausted=budget_exhausted
            snapshot%nodes=nodes
            snapshot%graph=graph
            snapshot%cache=cache
            snapshot%tried=tried
            snapshot%failed=failed
            snapshot%extreme=extreme
            snapshot%status=status
            snapshot%reused=reused
            snapshot%probs=probs
            snapshot%lo=lo
            snapshot%hi=hi
            snapshot%risk=risk
            snapshot%ca=ca
            snapshot%cr=cr
            snapshot%provisional=provisional
            snapshot%visited=visited
            call write_joint_region_checkpoint(checkpoint_file,start,covariance,restriction,targets, &
                graph_initial,groups,checkpoint_y,checkpoint_context,base_seed,limit,tolerance,method, &
                initial,ceiling_reps,step,insert_limit,level,tol_edge,family_risk,grow,simultaneous, &
                snapshot,ok,checkpoint_message)
            if (ok) then
                region%checkpoint_written=.true.
                last_saved_spent=spent
                last_saved_refinements=refinements
                last_saved_skipped=skipped
                last_saved_budget_exhausted=budget_exhausted
            end if
        end subroutine save_state

        subroutine evaluate(index,requested)
            !! Resume exactly from the cached draw and Park-Miller state.
            integer, intent(in) :: index     !! one-based evaluation order
            integer, intent(in) :: requested !! cumulative attempted draws
            type(count_joint_wild_results) :: test
            integer :: previous,nhits,successes
            previous=tried(index)
            test=count_joint_wild_refit(start,covariance,restriction,nodes(:,index),groups,loglike, &
                n_reps=requested,seed=count_mc_stream_seed(base_seed,index), &
                confidence_level=level,max_iter=max_iter,tol=tol,statistic=statistic, &
                cache_state=cache(index))
            tried(index)=cache(index)%n_attempted
            spent=spent+tried(index)-previous
            reused(index)=reused(index)+test%n_reused_reps
            status(index)=test%status
            visited(index)=.true.
            if (tried(index)<1) return
            successes=count(ieee_is_finite(cache(index)%values))
            failed(index)=tried(index)-successes
            nhits=count(ieee_is_finite(cache(index)%values).and. &
                cache(index)%values>=test%observed_wald)
            extreme(index)=nhits
            if (test%status/=0) return
            probs(index)=real(nhits+1,dp)/real(successes+1,dp)
            provisional(index)=probs(index)>alpha
            call count_mc_sequential_bounds(nhits,tried(index),failed(index), &
                lo(index),hi(index),method='beta_mixture',mc_error_rate=risk(index))
            ca(index)=lo(index)>alpha
            cr(index)=hi(index)<alpha
        end subroutine evaluate

        logical function is_edge_frontier(index)
            !! A candidate is a frontier point when an adjacent point is certified.
            integer, intent(in) :: index !! evaluation point
            integer :: edge,neighbor
            is_edge_frontier=.false.
            do edge=1,size(graph,2)
                if (graph(1,edge)==index) then
                    neighbor=graph(2,edge)
                else if (graph(2,edge)==index) then
                    neighbor=graph(1,edge)
                else
                    cycle
                end if
                if (ca(neighbor).or.cr(neighbor)) then
                    is_edge_frontier=.true.
                    return
                end if
            end do
        end function is_edge_frontier
    end function count_joint_invert_adaptive
end module statsmodels_count_restricted
