! SPDX-License-Identifier: MIT
! Start with 'init', then run the program again with 'resume'.
program count_lr_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_results,zero_inflated_poisson_fit
    use statsmodels_count_restricted, only: count_parametric_lr_results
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
    real(dp) :: x(nzi,3),z(nzi,2),t
    integer :: i,requested
    type(zero_inflated_results) :: fit
    type(count_parametric_lr_results) :: boot
    character(len=20) :: mode
    logical :: do_resume

    call get_command_argument(1,mode)
    select case(trim(mode))
    case('init')
        requested=19
        do_resume=.false.
    case('resume')
        requested=39
        do_resume=.true.
    case default
        print *, 'Usage: fpm run --example count_lr_checkpoint -- init'
        print *, 'Then:  fpm run --example count_lr_checkpoint -- resume'
        stop 2
    end select
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit%status/=0) error stop 'ZIP initial fit did not converge'
    boot=fit%parametric_lr_bootstrap(4,0.5_dp, &
        n_reps=requested,seed=76543,max_iter=250,tol=1.0e-4_dp, &
        checkpoint_file='count_lr_demo',resume_checkpoint=do_resume,checkpoint_every=19)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'Parametric LR checkpoint example failed'
    end if
    print '(a,i0)', 'Attempted bootstrap datasets: ',boot%n_reps
    print '(a,i0)', 'Reused from previous process: ',boot%n_reused_reps
    print '(a,i0)', 'Successful refits: ',boot%n_success
    print '(a,f9.6)', 'Likelihood-ratio p-value: ',boot%pvalue
    print '(a,l1)', 'Loaded checkpoint: ',boot%checkpoint_loaded
    print '(a,l1)', 'Wrote checkpoint: ',boot%checkpoint_written
end program count_lr_checkpoint
