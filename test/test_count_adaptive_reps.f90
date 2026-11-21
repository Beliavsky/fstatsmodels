! SPDX-License-Identifier: MIT
! v0.51: sequential allocation of parametric LR samples without duplicate draws.
program test_count_adaptive_reps
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, &
        zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_results
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set, count_parametric_lr_results, &
        count_mc_sequential_bounds
    implicit none
    integer, parameter :: dp=real64, nzi=240, nh=360
    integer, parameter :: count_zip(nzi)=[ &
        1, 1, 3, 1, 0, 2, 0, 0, 0, 0, 4, 3, 0, 1, &
        1, 2, 0, 1, 2, 0, 2, 2, 0, 0, 3, 0, 3, 0, &
        0, 0, 1, 4, 1, 4, 5, 3, 0, 0, 0, 0, 0, 0, &
        0, 2, 0, 4, 1, 0, 0, 0, 4, 3, 5, 1, 0, 0, &
        1, 1, 0, 0, 1, 2, 0, 1, 0, 1, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 0, 2, 0, &
        0, 1, 1, 0, 1, 0, 1, 0, 2, 0, 0, 0, 0, 0, &
        0, 1, 0, 1, 0, 1, 2, 1, 1, 1, 0, 0, 0, 5, &
        4, 2, 3, 0, 2, 0, 6, 2, 0, 0, 0, 1, 5, 0, &
        4, 0, 0, 7, 0, 0, 0, 2, 3, 0, 0, 0, 0, 3, &
        0, 0, 4, 1, 2, 0, 1, 1, 0, 2, 4, 0, 0, 0, &
        0, 3, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, &
        0, 1, 0, 1, 0, 0, 1, 2, 0, 2, 0, 1, 3, 0, &
        0, 1, 0, 0, 0, 0, 1, 2, 0, 0, 2, 0, 0, 1, &
        0, 2, 1, 1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 3, &
        1, 4, 0, 4, 3, 0, 4, 0, 0, 3, 0, 0, 0, 2, &
        0, 2, 0, 2, 4, 2, 0, 0, 0, 2, 0, 0, 0, 0, &
        0, 0     ]
    integer, parameter :: count_hp(nh)=[ &
        0, 1, 0, 0, 0, 1, 2, 1, 0, 2, 0, 0, 2, 2, 2, &
        1, 2, 3, 2, 2, 0, 0, 3, 2, 0, 2, 1, 3, 4, 1, &
        2, 4, 2, 5, 1, 0, 3, 6, 5, 0, 4, 1, 0, 4, 3, &
        4, 1, 2, 4, 4, 4, 1, 2, 2, 5, 4, 5, 2, 3, 1, &
        0, 1, 3, 2, 2, 3, 2, 0, 5, 0, 4, 2, 0, 1, 2, &
        0, 2, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 1, 2, &
        1, 0, 1, 3, 2, 4, 0, 1, 0, 0, 0, 0, 0, 0, 0, &
        0, 2, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 1, &
        1, 1, 1, 2, 0, 0, 0, 0, 1, 0, 1, 1, 1, 2, 0, &
        0, 3, 3, 1, 0, 1, 1, 0, 0, 2, 1, 6, 0, 2, 3, &
        1, 3, 4, 4, 2, 3, 1, 1, 1, 2, 4, 3, 4, 2, 5, &
        1, 7, 4, 6, 4, 1, 0, 3, 5, 5, 3, 3, 6, 4, 5, &
        2, 9, 6, 8, 2, 4, 5, 5, 5, 3, 0, 0, 3, 8, 2, &
        2, 0, 7, 1, 4, 0, 3, 3, 2, 1, 1, 0, 5, 2, 0, &
        2, 0, 0, 1, 1, 1, 0, 0, 2, 0, 2, 2, 2, 2, 1, &
        0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 2, 1, 0, &
        0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, &
        1, 1, 1, 1, 1, 0, 0, 1, 2, 0, 4, 0, 1, 0, 1, &
        0, 0, 3, 0, 2, 0, 3, 3, 3, 0, 2, 2, 2, 3, 4, &
        5, 2, 2, 2, 2, 1, 1, 3, 7, 6, 0, 3, 2, 3, 3, &
        2, 1, 3, 4, 3, 1, 4, 4, 6, 6, 9, 6, 3, 3, 2, &
        5, 0, 2, 2, 3, 4, 2, 4, 5, 2, 3, 2, 5, 1, 2, &
        4, 1, 2, 2, 1, 0, 3, 0, 7, 1, 4, 5, 1, 3, 5, &
        1, 1, 3, 4, 1, 2, 4, 1, 1, 2, 0, 2, 0, 0, 1 &
        ]
    integer, parameter :: count_zinb(nzi)=[ &
        0, 0, 0, 0, 1, 0, 0, 2, 0, 2, 2, 2, 0, 4, &
        1, 2, 2, 0, 3, 3, 0, 1, 0, 0, 1, 0, 0, 3, &
        5, 3, 4, 2, 5, 0, 0, 0, 7, 0, 12, 0, 0, 2, &
        3, 0, 2, 1, 0, 3, 3, 0, 0, 5, 0, 0, 0, 0, &
        0, 3, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 2, 0, &
        3, 0, 0, 1, 0, 0, 0, 0, 0, 3, 1, 3, 1, 1, &
        0, 1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 6, &
        2, 13, 0, 0, 0, 0, 0, 4, 20, 6, 4, 0, 8, 2, &
        3, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 1, 3, &
        0, 3, 0, 1, 0, 0, 0, 0, 5, 2, 2, 1, 2, 0, &
        5, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, &
        3, 0, 0, 1, 2, 1, 0, 0, 0, 0, 1, 0, 0, 1, &
        0, 1, 1, 1, 0, 0, 2, 1, 1, 0, 1, 1, 0, 0, &
        0, 0, 3, 0, 0, 0, 2, 0, 2, 0, 0, 5, 5, 0, &
        0, 0, 1, 0, 0, 0, 7, 10, 2, 0, 0, 3, 10, 2, &
        0, 0, 0, 2, 0, 9, 0, 1, 0, 2, 0, 0, 0, 2, &
        0, 4     ]
    integer, parameter :: count_hnb(nh)=[ &
        0, 1, 0, 5, 2, 0, 3, 6, 0, 0, 0, 1, 0, 2, 1, &
        0, 0, 3, 0, 1, 2, 2, 0, 1, 0, 14, 10, 0, 0, 10, &
        2, 2, 0, 9, 6, 5, 3, 0, 10, 0, 7, 0, 0, 8, 3, &
        0, 0, 8, 2, 8, 5, 0, 5, 10, 3, 0, 1, 6, 13, 5, &
        2, 1, 16, 7, 1, 3, 2, 0, 1, 5, 2, 0, 3, 2, 3, &
        0, 1, 0, 3, 0, 0, 2, 1, 0, 4, 0, 3, 0, 4, 1, &
        1, 0, 2, 2, 0, 0, 0, 0, 0, 2, 0, 0, 7, 2, 0, &
        0, 0, 0, 5, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, &
        0, 4, 1, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 8, 0, &
        0, 1, 0, 1, 0, 1, 0, 0, 1, 3, 8, 3, 0, 1, 6, &
        0, 0, 3, 1, 12, 5, 0, 4, 4, 1, 2, 3, 3, 4, 1, &
        2, 3, 5, 7, 4, 0, 6, 1, 8, 1, 2, 5, 10, 9, 13, &
        0, 1, 2, 40, 2, 7, 4, 7, 5, 1, 11, 11, 7, 2, 2, &
        0, 0, 2, 1, 9, 4, 1, 8, 2, 13, 2, 4, 3, 1, 16, &
        0, 0, 0, 0, 4, 0, 1, 0, 1, 3, 1, 2, 1, 0, 3, &
        1, 1, 2, 0, 0, 0, 2, 1, 0, 0, 0, 0, 2, 0, 0, &
        0, 1, 0, 1, 2, 3, 0, 0, 0, 5, 2, 2, 0, 0, 0, &
        1, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 6, 0, 2, &
        1, 1, 4, 1, 4, 0, 3, 3, 2, 2, 0, 1, 3, 0, 2, &
        4, 1, 2, 3, 3, 2, 8, 5, 0, 1, 0, 6, 3, 8, 2, &
        4, 10, 32, 2, 0, 0, 5, 20, 4, 9, 0, 10, 5, 14, 2, &
        0, 10, 3, 1, 19, 1, 4, 0, 6, 0, 11, 1, 1, 3, 4, &
        0, 1, 13, 2, 1, 0, 4, 2, 9, 1, 11, 11, 0, 0, 16, &
        0, 0, 1, 1, 1, 1, 4, 1, 0, 2, 2, 1, 1, 2, 0 &
        ]
    real(dp) :: x(nzi,3),z(nzi,2),xh(nh,3),t,grid(3),level,alpha,hw,clo,chi
    integer :: i,j,nlooks,nsamples,nsaved
    type(zero_inflated_results) :: zip,zinb
    type(hurdle_results) :: hp
    type(count_bootstrap_confidence_set) :: ci,again,fixed,refined,invalid,hci,mixture
    type(count_parametric_lr_results) :: b
    level=0.80_dp
    alpha=1.0_dp-level
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    zip=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (zip%status/=0) error stop 'ZIP fit failed'
    grid=zip%params(4)+zip%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    ci=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543,confidence_level=level, &
        max_iter=250,tol=1.0e-4_dp,adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        mc_sequence='hoeffding')
    if (.not. allocated(ci%n_reps_used)) error stop 'Missing adaptive count diagnostics'
    if (.not. ci%adaptive_replications .or. ci%initial_reps/=19 .or. ci%max_reps/=39 .or. &
        ci%batch_reps/=10) error stop 'Adaptive settings not retained'
    if (any(ci%test_status/=0)) error stop 'Adaptive ZIP null tests failed'
    if (any(ci%n_reps_used<19) .or. any(ci%n_reps_used>39)) error stop 'Sample cap violated'
    if (all(ci%n_reps_used==39)) error stop 'No simulation savings at easy nulls'
    if (.not. any(ci%n_reps_used>19)) error stop 'No extra samples allocated at uncertain nulls'
    if (sum(ci%n_reps_used)/=ci%n_total_simulations) error stop 'Total attempted simulations wrong'
    if (ci%n_extra_simulations/=sum(ci%n_reps_used-19)) error stop 'Extra simulations wrong'
    if (ci%n_total_simulations>=39*ci%n_evaluated) error stop 'Adaptive allocation not efficient'
    if (.not.allocated(ci%mc_seq_ci_lower) .or. .not.allocated(ci%mc_seq_ci_upper)) &
        error stop 'Missing sequential decision bounds'
    if (size(ci%mc_seq_ci_lower)/=ci%n_evaluated) error stop 'Sequential bounds array wrong size'
    nlooks=3 ! Baseline 19, then checks after 29 and 39 attempted samples.
    do j=1,ci%n_evaluated
        nsamples=ci%n_reps_used(j)
        b=zip%parametric_lr_bootstrap(4,null_value=ci%null_grid(j),n_reps=nsamples, &
            seed=76543,confidence_level=level,max_iter=250,tol=1.0e-4_dp)
        if (b%status/=0) error stop 'One-shot comparison null fit failed'
        if (ci%pvalues(j)/=b%pvalue .or. ci%n_success(j)/=b%n_success .or. &
            ci%n_failed_reps(j)/=b%n_failed .or. ci%n_extreme(j)/=b%n_extreme .or. &
            ci%mc_standard_error(j)/=b%mc_standard_error .or. &
            ci%mc_ci_lower(j)/=b%mc_ci_lower .or. ci%mc_ci_upper(j)/=b%mc_ci_upper) &
            error stop 'Batch continuation differs from one-shot bootstrap'
        hw=sqrt(log(2.0_dp*real(nlooks,dp)/0.05_dp)/(2.0_dp*real(nsamples,dp)))
        clo=max(0.0_dp,real(b%n_extreme,dp)/real(nsamples,dp)-hw)
        chi=min(1.0_dp,real(b%n_extreme+b%n_failed,dp)/real(nsamples,dp)+hw)
        if (abs(ci%mc_seq_ci_lower(j)-clo)>1.0e-14_dp .or. &
            abs(ci%mc_seq_ci_upper(j)-chi)>1.0e-14_dp) error stop 'Sequential interval incorrect'
        if (ci%decision_uncertain(j).neqv.(clo<=alpha.and.chi>=alpha)) &
            error stop 'Sequential stop decision inconsistent with bounds'
    end do
    if (ci%n_budget_exhausted/=count(ci%decision_uncertain.and.ci%n_reps_used==39)) &
        error stop 'Budget exhaustion diagnostics incorrect'
    again=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543,confidence_level=level, &
        max_iter=250,tol=1.0e-4_dp,adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        mc_sequence='hoeffding')
    if (any(again%n_reps_used/=ci%n_reps_used) .or. any(again%pvalues/=ci%pvalues)) &
        error stop 'Adaptive results are not reproducible'
    fixed=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543,confidence_level=level, &
        max_iter=250,tol=1.0e-4_dp)
    if (fixed%adaptive_replications .or. allocated(fixed%mc_seq_ci_lower)) &
        error stop 'Fixed-rep behavior changed'
    if (any(fixed%n_reps_used/=19)) error stop 'Fixed replication count wrong'
    if (fixed%pvalues(2)/=1.0_dp) error stop 'MLE null must be accepted in fixed baseline'
    refined=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=level,max_iter=250,tol=1.0e-4_dp, &
        boundary_tol=0.3_dp*zip%bse(4),max_refinements=2, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10)
    if (refined%n_evaluated<4) error stop 'Adaptive null refinement did not run'
    if (any(refined%n_reps_used>39) .or. &
        any(refined%n_reps_used<19.and.refined%test_status==0)) &
        error stop 'Refined adaptive sample budget invalid'
    if (any(refined%null_grid(2:)<=refined%null_grid(:refined%n_evaluated-1))) &
        error stop 'Refined grid not sorted'
    if (refined%n_total_simulations/=sum(refined%n_reps_used)) &
        error stop 'Refined total does not include inserted nulls'
    do j=1,refined%n_evaluated
        if (refined%test_status(j)/=0 .and. refined%n_success(j)==0 .and. &
            refined%n_failed_reps(j)==0) then
            if (refined%n_reps_used(j)/=0) error stop 'Failed observed null fit counted as simulated data'
        end if
    end do
    if (any(refined%test_status/=0)) then
        if (refined%n_failed_tests/=count(refined%test_status/=0)) error stop 'Failure tally mismatch'
        if (refined%status/=3) error stop 'Failure not flagged at confidence-set level'
    end if
    invalid=zip%parametric_lr_confidence_set(4,grid,n_reps=19, &
        adaptive_reps=.true.,max_reps=18)
    if (invalid%status==0 .or. allocated(invalid%pvalues)) error stop 'Accepted max_reps < n_reps'
    invalid=zip%parametric_lr_confidence_set(4,grid,n_reps=19, &
        adaptive_reps=.true.,max_reps=39,batch_reps=0)
    if (invalid%status==0 .or. allocated(invalid%pvalues)) error stop 'Accepted zero batch size'
    invalid=zip%parametric_lr_confidence_set(4,grid,n_reps=19,max_reps=39)
    if (invalid%status==0 .or. allocated(invalid%pvalues)) error stop 'Accepted max_reps without adaptive switch'
    ! All model-specific wrappers use the same adaptive engine.
    zinb=zero_inflated_negative_binomial_fit(real(count_zinb,dp),x,exog_infl=z)
    if (zinb%status/=0) error stop 'ZINB fit failed'
    hci=zinb%parametric_lr_confidence_set(size(zinb%params),zinb%alpha*[0.9_dp,1.0_dp,1.1_dp], &
        n_reps=19,seed=19361,confidence_level=level,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5)
    if (any(hci%test_status/=0) .or. any(hci%n_reps_used/=19)) &
        error stop 'Adaptive ZINB positive-dispersion grid failed'
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
    end do
    hp=hurdle_poisson_fit(real(count_hp,dp),xh)
    if (hp%status/=0) error stop 'Hurdle fit failed'
    hci=hp%parametric_lr_confidence_set(5,hp%params(5)+hp%bse(5)*[-2.5_dp,0.0_dp,2.5_dp], &
        n_reps=19,seed=19847,confidence_level=level,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=19,batch_reps=5)
    if (any(hci%test_status/=0) .or. any(hci%n_reps_used/=19)) &
        error stop 'Adaptive hurdle interface failed'
    ! New default: anytime-valid beta-binomial mixture bounds; the legacy
    ! Hoeffding checks above intentionally request mc_sequence='hoeffding'.
    mixture=zip%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543,confidence_level=level, &
        max_iter=250,tol=1.0e-4_dp,adaptive_reps=.true.,max_reps=39,batch_reps=10)
    if (mixture%mc_sequence/='beta_mixture' .or. mixture%mc_error_rate/=0.05_dp) &
        error stop 'Default beta-mixture sequence not selected'
    if (any(mixture%test_status/=0)) error stop 'Default beta-mixture null refit failed'
    do j=1,mixture%n_evaluated
        call count_mc_sequential_bounds(mixture%n_extreme(j),mixture%n_reps_used(j), &
            mixture%n_failed_reps(j),clo,chi)
        if (abs(mixture%mc_seq_ci_lower(j)-clo)>1.0e-14_dp .or. &
            abs(mixture%mc_seq_ci_upper(j)-chi)>1.0e-14_dp) &
            error stop 'Beta-mixture refit does not use selected sequential bounds'
    end do
    invalid=zip%parametric_lr_confidence_set(4,grid,n_reps=19,adaptive_reps=.true., &
        mc_sequence='unknown')
    if (invalid%status==0 .or. allocated(invalid%pvalues)) &
        error stop 'Unknown confidence-sequence method accepted'
    invalid=zip%parametric_lr_confidence_set(4,grid,n_reps=19,adaptive_reps=.true., &
        mc_error_rate=0.0_dp)
    if (invalid%status==0 .or. allocated(invalid%pvalues)) &
        error stop 'Invalid confidence-sequence error probability accepted'
    nsaved=39*ci%n_evaluated-ci%n_total_simulations
    print '(a,i0,a,i0,a,i0)', 'Adaptive parametric LR passed: nulls=',ci%n_evaluated, &
        ' attempted=',ci%n_total_simulations,' saved=',nsaved
end program test_count_adaptive_reps
