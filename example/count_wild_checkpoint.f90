! SPDX-License-Identifier: MIT
! Demonstrate restarting the restricted wild-cluster bootstrap after a program exit.
program count_wild_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_count_restricted, only: count_restricted_wild_results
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
    integer :: i,groups(nzi),reps
    character(len=32) :: mode
    type(zero_inflated_results) :: fit
    type(count_restricted_wild_results) :: boot
    call get_command_argument(1,mode)
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        groups(i)=-101+137*mod(7*i+3,23)
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z, &
        cov_type='cluster',groups=groups)
    if (fit%status/=0) error stop 'Original clustered ZIP fit failed'
    select case(trim(mode))
    case('init')
        reps=19
        boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4), &
            n_reps=reps,seed=76543,max_iter=250,tol=1.0e-4_dp, &
            statistic='studentized',checkpoint_file='wild_zip_example',checkpoint_every=10)
    case('resume')
        reps=39
        boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4), &
            n_reps=reps,seed=76543,max_iter=250,tol=1.0e-4_dp, &
            statistic='studentized',checkpoint_file='wild_zip_example', &
            resume_checkpoint=.true.,checkpoint_every=10)
    case default
        print '(a)', 'Usage: fpm run --example count_wild_checkpoint -- init | resume'
        stop 1
    end select
    print '(a,i0)', 'Bootstrap attempted draws: ',boot%n_reps
    print '(a,i0)', 'Previously saved draws reused: ',boot%n_reused_reps
    print '(a,i0)', 'Successful refits: ',boot%n_success
    print '(a,l1)', 'Checkpoint loaded: ',boot%checkpoint_loaded
    print '(a,l1)', 'Checkpoint written: ',boot%checkpoint_written
    print '(a,f10.6)', 'Bootstrap p-value: ',boot%pvalue
    print '(a)', trim(boot%message)
    if (boot%status/=0) error stop 'Restricted wild bootstrap returned incomplete inference'
end program count_wild_checkpoint
