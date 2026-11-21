! SPDX-License-Identifier: MIT
! Durable checkpoint for an entire adaptive ZIP likelihood-ratio confidence set.
program count_ci_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_results,zero_inflated_poisson_fit
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set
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
    real(dp) :: x(nzi,3),z(nzi,2),grid(3),t
    integer :: i,requested
    type(zero_inflated_results) :: fit
    type(count_bootstrap_confidence_set) :: ci
    character(len=20) :: mode
    logical :: do_resume

    call get_command_argument(1,mode)
    select case(trim(mode))
    case('init')
        requested=57
        do_resume=.false.
    case('resume')
        requested=120
        do_resume=.true.
    case default
        print *, 'Usage: fpm run --example count_ci_checkpoint -- init'
        print *, 'Then:  fpm run --example count_ci_checkpoint -- resume'
        stop 2
    end select
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit%status/=0) error stop 'ZIP initial fit did not converge'
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    ci=fit%parametric_lr_confidence_set(4,grid, &
        n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10, &
        boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        certification_aware=.true.,max_total_reps=requested, &
        checkpoint_file='count_ci_demo',resume_checkpoint=do_resume)
    if (.not.ci%checkpoint_written) then
        print *, trim(ci%message)
        error stop 'Adaptive CI checkpoint was not saved'
    end if
    print '(a,i0)', 'Total attempted synthetic datasets: ',ci%n_total_simulations
    print '(a,i0)', 'Previously attempted datasets reused: ',ci%n_reused_simulations
    print '(a,i0)', 'Evaluated null hypotheses: ',ci%n_evaluated
    print '(a,i0)', 'Global MC risk-budget evaluations: ',size(ci%mc_null_error_rate)
    print '(a,i0)', 'Certified decisions: ',ci%n_mc_resolved
    print '(a,i0)', 'Unresolved decisions: ',ci%n_mc_uncertain
    print '(a,l1)', 'Loaded checkpoint: ',ci%checkpoint_loaded
    print '(a,l1)', 'Wrote checkpoint: ',ci%checkpoint_written
    print '(a)',trim(ci%message)
    print '(a)', 'This is a demonstration with very few Monte Carlo replications.'
end program count_ci_checkpoint
