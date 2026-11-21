! SPDX-License-Identifier: MIT
! Frozen-data hurdle-Poisson integration test for durable adaptive joint regions.
program test_count_joint_hurdle_adaptive_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_results
    use statsmodels_count_restricted, only: count_joint_region_results
    implicit none
    integer, parameter :: dp=real64, nh=360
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
    real(dp) :: x(nh,3),z(nh,2),t
    real(dp), allocatable :: r(:,:),targets(:,:),baseline(:)
    integer :: groups(nh),i,p,cap
    logical :: resume
    character(len=16) :: phase
    type(hurdle_results) :: fit
    type(count_joint_region_results) :: region,reference
    phase='init'
    if (command_argument_count()>0) call get_command_argument(1,phase)
    resume=trim(phase)=='resume'
    cap=38
    if (resume) cap=58
    do i=1,nh
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
        groups(i)=-101+137*mod(7*i+3,23)
    end do
    z=x(:,1:2)
    fit=hurdle_poisson_fit(real(count_hp,dp),x,exog_zero=z,cov_type='cluster',groups=groups)
    if (fit%status/=0) error stop 'Hurdle Poisson setup fit failed'
    p=size(fit%params)
    allocate(r(2,p),targets(2,2),baseline(2))
    r=0.0_dp
    r(1,2)=1.0_dp
    r(2,fit%n_zero+2)=1.0_dp
    baseline=matmul(r,fit%params)
    targets(:,1)=baseline
    targets(:,2)=baseline+[0.10_dp,-0.10_dp]
    region=fit%joint_wild_confidence_region(r,targets, &
        n_reps=19,max_reps=29,batch_reps=10,adaptive_reps=.true., &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        max_total_reps=cap,seed=2473,max_iter=250,tol=1.0e-4_dp, &
        checkpoint_file='joint_hurdle_adaptive',resume_checkpoint=resume,checkpoint_every=19)
    if (region%n_total_attempted>cap.or.region%n_evaluated/=2) then
        print *,trim(region%message)
        error stop 'Hurdle checkpoint bad result'
    end if
    if (resume) then
        if (.not.region%checkpoint_loaded.or.region%n_checkpoint_reused/=38) &
            error stop 'Hurdle checkpoint not loaded'
        reference=fit%joint_wild_confidence_region(r,targets, &
            n_reps=19,max_reps=29,batch_reps=10,adaptive_reps=.true., &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            max_total_reps=cap,seed=2473,max_iter=250,tol=1.0e-4_dp)
        if (region%n_total_attempted/=reference%n_total_attempted.or. &
            any(region%n_attempted/=reference%n_attempted).or. &
            any(region%pvalues/=reference%pvalues).or. &
            any(region%mc_lower/=reference%mc_lower)) &
            error stop 'Hurdle restart differs from uninterrupted reference'
    else
        if (.not.region%checkpoint_written.or.region%checkpoint_loaded) &
            error stop 'Hurdle initial checkpoint not saved'
    end if
    print *, 'Hurdle adaptive restart:',trim(phase),region%n_checkpoint_reused, &
        region%n_total_attempted,trim(region%message)
end program test_count_joint_hurdle_adaptive_checkpoint
