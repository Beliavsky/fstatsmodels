! SPDX-License-Identifier: MIT
! v0.50: confidence-set inversion using genuinely simulated counts.
program count_parametric_lr_ci
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_results, &
        count_parametric_lr_results, count_bootstrap_confidence_set
    implicit none
    integer, parameter :: dp=real64,nzi=240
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
    real(dp) :: x(nzi,3),z(nzi,2),t,grid(5)
    integer :: i,k
    type(zero_inflated_results) :: fit
    type(count_parametric_lr_results) :: lr
    type(count_bootstrap_confidence_set) :: ci
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit%status/=0) error stop 'ZIP fit failed'
    lr=fit%parametric_lr_bootstrap(4,null_value=fit%params(4)-0.1_dp, &
        n_reps=99,seed=19361,confidence_level=0.90_dp,max_iter=250,tol=1.0e-4_dp)
    if (lr%status/=0) error stop 'Parametric LR bootstrap failed'
    print '(a,f9.5)', 'LR p-value with +1 correction: ',lr%pvalue
    print '(a,2f9.5)', '95% MC Wilson bounds (raw exceedance fraction): ',lr%mc_ci_lower,lr%mc_ci_upper
    print '(a,i0,a,i0)', 'Extreme simulated LR: ',lr%n_extreme,'/',lr%n_success
    print '(a,l1)', 'MC decision stable at alpha=0.10: ',lr%decision_stable
    print '(a,f9.5)', 'Smallest attainable MC p-value: ',lr%pvalue_resolution
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,-1.5_dp,0.0_dp,1.5_dp,3.0_dp]
    ci=fit%parametric_lr_confidence_set(4,grid,n_reps=99,seed=19361, &
        confidence_level=0.90_dp,boundary_tol=0.25_dp*fit%bse(4), &
        max_refinements=4,max_iter=250,tol=1.0e-4_dp)
    print '(a)', trim(ci%message)
    print '(a,i0,a,i0)', 'Null tests: ',ci%n_evaluated,'; MC-ambiguous decisions: ',ci%n_mc_uncertain
    print '(a,l1)', 'Bracket-width target reached: ',ci%resolution_met
    print '(a)', '     null        p_MC       lower95     upper95     stable'
    do i=1,ci%n_evaluated
        if (ci%test_status(i)/=0) then
            print '(f11.5,a)', ci%null_grid(i),'  null refit failed'
        else
            print '(4f11.5,l8)', ci%null_grid(i),ci%pvalues(i),ci%mc_ci_lower(i), &
                ci%mc_ci_upper(i),.not.ci%decision_uncertain(i)
        end if
    end do
    do k=1,ci%n_components
        print '(a,i0)', 'Accepted component: ',k
        if (.not.ci%lower_unbracketed(k)) print '(a,2f12.6)', 'Left boundary bracket: ',ci%lower_bracket(k,:)
        if (.not.ci%upper_unbracketed(k)) print '(a,2f12.6)', 'Right boundary bracket: ',ci%upper_bracket(k,:)
    end do
    if (ci%n_mc_uncertain>0) &
        print '(a)', 'Caution: increase bootstrap repetitions before reporting the confidence limits.'
end program count_parametric_lr_ci
