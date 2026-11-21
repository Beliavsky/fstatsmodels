! SPDX-License-Identifier: MIT
! Demonstrate joint studentized bootstrap and per-candidate durable checkpointing.
! Run init first, then resume in a separate execution.
program count_joint_studentized_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_count_restricted, only: count_joint_wild_results,count_joint_region_results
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
    real(dp) :: x(nzi,3), z(nzi,2), r(2,5),target(2),candidates(2,2),t
    integer :: i,grp(nzi),reps
    logical :: restart
    character(len=40) :: phase
    type(zero_inflated_results) :: fit
    type(count_joint_wild_results) :: boot
    type(count_joint_region_results) :: region
    phase='init'
    if (command_argument_count()>0) call get_command_argument(1,phase)
    select case(trim(phase))
    case('init')
        reps=19
        restart=.false.
    case('resume')
        reps=39
        restart=.true.
    case default
        error stop 'Use init or resume'
    end select
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        grp(i)=-101+137*mod(7*i+3,23)
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z, &
        cov_type='cluster',groups=grp)
    if (fit%status/=0) error stop 'ZIP fit failed'
    r=0.0_dp
    r(1,2)=1.0_dp
    r(1,4)=0.35_dp
    r(2,4)=1.0_dp
    target=matmul(r,fit%params)+[0.10_dp,-0.10_dp]
    boot=fit%joint_restricted_wild_bootstrap(r,target,statistic='studentized', &
        n_reps=reps,seed=2473,max_iter=250,tol=1.0e-4_dp, &
        checkpoint_file='joint_demo',resume_checkpoint=restart,checkpoint_every=10)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'Joint studentized bootstrap failed'
    end if
    candidates(:,1)=target
    candidates(:,2)=target+[0.10_dp,0.10_dp]
    region=fit%joint_wild_confidence_region(r,candidates,statistic='fixed', &
        n_reps=reps,seed=2473,max_iter=250,tol=1.0e-4_dp, &
        checkpoint_file='joint_region_demo',resume_checkpoint=restart,checkpoint_every=10)
    if (region%status/=0) then
        print *,trim(region%message)
        error stop 'Joint region inversion failed'
    end if
    print '(a,a)', 'Execution: ',trim(phase)
    print '(a,a)', 'Joint statistic: ',trim(boot%statistic)
    print '(a,i0,a,i0)', 'Successful/attempted refits: ',boot%n_success,'/',boot%n_reps
    print '(a,i0)', 'Saved studentized refits reused: ',boot%n_reused_reps
    print '(a,f10.6)', 'Studentized bootstrap p-value: ',boot%pvalue
    print '(a,i0)', 'Grid bootstrap refits reused: ',region%n_reused_total
    print '(a,2f12.6)', 'Candidate p-values: ',region%pvalues
    print '(a,2l4)', 'Candidate accepted: ',region%accepted
    if (restart.and.boot%n_reused_reps/=19) error stop 'Restart should reuse 19 studentized refits'
    if (restart.and.region%n_reused_total/=38) error stop 'Restart should reuse 38 candidate refits'
end program count_joint_studentized_checkpoint
