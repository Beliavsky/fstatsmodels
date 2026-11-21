! SPDX-License-Identifier: MIT
! v0.48: null-test confidence set and experimental refitted bootstrap-t.
program count_bootstrap_confidence
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_results, &
        count_restricted_wild_results, count_bootstrap_confidence_set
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
    integer :: i,groups(nzi)
    type(zero_inflated_results) :: fit
    type(count_restricted_wild_results) :: boot
    type(count_bootstrap_confidence_set) :: ci

    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        groups(i)=-101+137*mod(7*i+3,23)
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z, &
        cov_type='cluster',groups=groups)
    if (fit%status/=0) error stop 'ZIP original fit failed'

    ! The null is a reported-scale count coefficient, not a column number.
    boot=fit%restricted_wild_bootstrap(parameter_index=4, &
        null_value=fit%params(4)-0.1_dp,n_reps=39,seed=1271, &
        statistic='studentized',max_iter=250,tol=1.0e-4_dp)
    print '(a)', 'Experimental reweighted-likelihood bootstrap-t'
    print '(a,f10.5)', 'Observed t: ',boot%observed_t
    print '(a,i0,a,i0)', 'Successful replications: ',boot%n_success,'/',boot%n_reps
    print '(a)', trim(boot%message)
    if (boot%status==0) then
        print '(a,f9.5)', 'Bootstrap-t p-value: ',boot%pvalue
        print '(a,f9.5)', 'Bootstrap |t| critical value: ',boot%critical_deviation
    end if

    ! A coarse inversion only brackets the interval boundaries. Refine the
    ! grid and increase n_reps before treating the interval as publishable.
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,-1.5_dp,0.0_dp,1.5_dp,3.0_dp]
    ci=fit%restricted_wild_confidence_set(parameter_index=4, &
        null_grid=grid,n_reps=39,seed=1271,confidence_level=0.90_dp, &
        max_iter=250,tol=1.0e-4_dp)
    print '(a)', 'Grid-inverted 90% null-test confidence set'
    print '(a)', trim(ci%message)
    do i=1,size(grid)
        if (ci%test_status(i)==0) then
            print '(a,f9.4,a,f8.4,a,l1)', '  null = ',grid(i), &
                ' p = ',ci%pvalues(i),' accepted = ',ci%accepted(i)
        else
            print '(a,f9.4,a)', '  null = ',grid(i), ' did not converge'
        end if
    end do
    do i=1,ci%n_components
        print '(a,i0,a,2f9.4)', '  component ',i,': accepted grid span ', &
            ci%grid_lower(i),ci%grid_upper(i)
        if (.not. ci%lower_unbracketed(i) .and. .not. ci%upper_unbracketed(i)) then
            print '(a,2f9.4)', '  approximate boundary midpoints: ', &
                ci%interval_lower(i),ci%interval_upper(i)
        end if
    end do
end program count_bootstrap_confidence
