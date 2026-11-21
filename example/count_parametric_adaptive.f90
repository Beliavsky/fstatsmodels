! SPDX-License-Identifier: MIT
! v0.49: adaptive wild-confidence inversion and synthetic-response parametric LR.
program count_parametric_adaptive
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_results, &
        count_bootstrap_confidence_set, count_parametric_lr_results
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
    integer :: i,group_id(nzi)
    type(zero_inflated_results) :: fit_cluster,fit_independent
    type(count_bootstrap_confidence_set) :: ci
    type(count_parametric_lr_results) :: b

    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        group_id(i)=-101+137*mod(7*i+3,23)
    end do
    z=x(:,1:2)
    fit_cluster=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z, &
        cov_type='cluster',groups=group_id)
    if (fit_cluster%status/=0) error stop 'Clustered ZIP did not fit'
    grid=fit_cluster%params(4)+fit_cluster%bse(4)*[-3.0_dp,-1.5_dp,0.0_dp,1.5_dp,3.0_dp]
    ci=fit_cluster%restricted_wild_confidence_set(4,grid, &
        n_reps=39,seed=1271,confidence_level=0.90_dp, &
        boundary_tol=0.1_dp*fit_cluster%bse(4),max_refinements=8, &
        max_iter=250,tol=1.0e-4_dp)
    print '(a)', 'Adaptive restricted wild-score confidence set (experimental)'
    print '(a,i0)', 'Initial grid points: ',size(grid)
    print '(a,i0)', 'Additional boundary null tests: ',ci%n_refinements
    print '(a,l1)', 'Target bracket width met: ',ci%resolution_met
    print '(a)', trim(ci%message)
    if (ci%n_components>0 .and. ci%status==0) then
        print '(a,2f10.5)', 'Boundary bracket midpoints: ',ci%interval_lower(1),ci%interval_upper(1)
        print '(a,2f10.5)', 'Left bracket: ',ci%lower_bracket(1,:)
        print '(a,2f10.5)', 'Right bracket: ',ci%upper_bracket(1,:)
    end if

    fit_independent=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit_independent%status/=0) error stop 'Independent ZIP did not fit'
    b=fit_independent%parametric_lr_bootstrap(4, &
        null_value=fit_independent%params(4)-0.1_dp, &
        n_reps=99,seed=19361,max_iter=250,tol=1.0e-4_dp)
    print '(a)', 'Synthetic-count parametric LR bootstrap (assumes independent rows)'
    print '(a)', trim(b%message)
    print '(a,i0,a,i0)', 'Successful simulated-data refits: ',b%n_success,'/',b%n_reps
    if (b%status==0) then
        print '(a,f10.5)', 'Observed LR: ',b%observed_lr
        print '(a,f10.5)', 'Monte Carlo p-value: ',b%pvalue
        print '(a,f10.5)', '95% bootstrap LR critical value: ',b%critical_value
    end if
end program count_parametric_adaptive
