! SPDX-License-Identifier: MIT
! v0.50: confidence-set inversion using genuinely simulated counts.
program count_parametric_adaptive_reps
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
    real(dp) :: x(nzi,3),z(nzi,2),t,grid(3)
    integer :: i
    type(zero_inflated_results) :: fit
    type(count_bootstrap_confidence_set) :: ci
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit%status/=0) error stop 'ZIP fit failed'
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    ci=fit%parametric_lr_confidence_set(4,grid,n_reps=19,seed=76543, &
        confidence_level=0.80_dp,adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        max_iter=250,tol=1.0e-4_dp)
    print '(a)', 'Adaptive parametric LR inversion for ZIP (illustrative)'
    print '(a)', trim(ci%message)
    print '(a,i0,a,i0)', 'Null hypotheses: ',ci%n_evaluated,'; simulation cap per null: ',ci%max_reps
    print '(a,i0,a,i0)', 'Actual simulated datasets: ',ci%n_total_simulations, &
        '; extra datasets allocated after pilots: ',ci%n_extra_simulations
    print '(a,i0)', 'Nulls that exhausted the budget while ambiguous: ',ci%n_budget_exhausted
    print '(a)', '     Null     Samples    p-value    Seq lower    Seq upper    Uncertain'
    do i=1,ci%n_evaluated
        if (ci%test_status(i)/=0) then
            print '(f10.5,2x,a)', ci%null_grid(i),'null refit failed'
        else
            print '(f10.5,i9,3f12.5,l10)',ci%null_grid(i),ci%n_reps_used(i), &
                ci%pvalues(i),ci%mc_seq_ci_lower(i),ci%mc_seq_ci_upper(i),ci%decision_uncertain(i)
        end if
    end do
    print '(a)', 'The 95% sequential bounds apply per null, not simultaneously to all tested nulls.'
    print '(a)', 'This pilot uses few simulations; unresolved decisions should not be reported as final CI limits.'
end program count_parametric_adaptive_reps
