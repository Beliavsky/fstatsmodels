! SPDX-License-Identifier: MIT
! Persistent exact-trajectory parametric LR checkpoint: execute in separate processes.
program test_count_lr_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit,zero_inflated_results
    use statsmodels_count_restricted, only: count_parametric_lr_results
    use statsmodels_hurdle, only: hurdle_poisson_fit,hurdle_results
    implicit none
    integer, parameter :: dp=real64,nzi=240,nh=360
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
    real(dp) :: x(nzi,3),z(nzi,2),xh(nh,3),hnull,t
    integer :: i,u
    type(hurdle_results) :: hurdle
    type(zero_inflated_results) :: fit, altered
    type(count_parametric_lr_results) :: first, resumed, reference, earlier, invalid
    character(len=16) :: mode
    character(len=*), parameter :: path='test_count_lr_checkpoint_state'
    if (command_argument_count()==0) then
        call run_checkpoint_phases()
        stop
    end if
    call get_command_argument(1,mode)
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
    if (fit%status/=0) error stop 'ZIP initial fit failed'
    select case(trim(mode))
    case('initialize')
        first=fit%parametric_lr_bootstrap(4,0.5_dp,n_reps=19,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=path,checkpoint_every=19)
        if (first%status/=0) then
            print *, trim(first%message)
            error stop 'Initial checkpoint bootstrap failed'
        end if
        if (.not.first%checkpoint_written .or. first%checkpoint_loaded) &
            error stop 'Initial checkpoint diagnostics wrong'
        print *, 'Initialized checkpoint (19 draws)'
    case('resume')
        resumed=fit%parametric_lr_bootstrap(4,0.5_dp,n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=path,resume_checkpoint=.true.,checkpoint_every=19)
        if (resumed%status/=0) then
            print *, trim(resumed%message)
            error stop 'Resumed checkpoint failed'
        end if
        reference=fit%parametric_lr_bootstrap(4,0.5_dp,n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp)
        if (reference%status/=0) error stop 'Reference fit failed'
        if (.not.resumed%checkpoint_loaded .or. .not.resumed%checkpoint_written .or. &
            resumed%n_reused_reps/=19) error stop 'Invalid resumed diagnostics'
        if (resumed%n_success/=reference%n_success .or. resumed%n_failed/=reference%n_failed) &
            error stop 'Resumed and uninterrupted draw counts differ'
        if (any(resumed%bootstrap_lr/=reference%bootstrap_lr)) &
            error stop 'Resumed LR statistics differ from uninterrupted reference'
        if (resumed%pvalue/=reference%pvalue .or. resumed%observed_lr/=reference%observed_lr) &
            error stop 'Resumed LR inference differs from reference'
        earlier=fit%parametric_lr_bootstrap(4,0.5_dp,n_reps=19,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=path,resume_checkpoint=.true.)
        if (earlier%status/=0) error stop 'Historical prefix replay failed'
        if (earlier%n_reused_reps/=19) error stop 'Historical prefix reuse diagnostics wrong'
        if (any(earlier%bootstrap_lr/=reference%bootstrap_lr(:earlier%n_success))) &
            error stop 'Historical prefix differs'
        invalid=fit%parametric_lr_bootstrap(4,0.5_dp,n_reps=39,seed=76544, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=path,resume_checkpoint=.true.)
        if (invalid%status==0) error stop 'Changed RNG seed accepted'
        invalid=fit%parametric_lr_bootstrap(4,0.5_dp,n_reps=39,seed=76543, &
            max_iter=250,tol=2.0e-4_dp,checkpoint_file=path,resume_checkpoint=.true.)
        if (invalid%status==0) error stop 'Changed optimizer tolerance accepted'
        x(1,2)=x(1,2)+0.01_dp
        altered=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
        if (altered%status/=0) error stop 'Modified ZIP fit failed'
        invalid=altered%parametric_lr_bootstrap(4,0.5_dp,n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=path,resume_checkpoint=.true.)
        if (invalid%status==0) error stop 'Changed predictors accepted'
        print *, 'Cross-process resume, exact replay, and context validation PASS'
    case('torn')
        ! Generation 3 is the latest after the 19 -> 38 -> 39 run.
        ! The independently committed generation 2 must recover its prefix.
        open(newunit=u,file=path//'.1',status='replace',access='stream',form='unformatted')
        write(u) 'bad'
        close(u)
        resumed=fit%parametric_lr_bootstrap(4,0.5_dp,n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=path,resume_checkpoint=.true.,checkpoint_every=19)
        reference=fit%parametric_lr_bootstrap(4,0.5_dp,n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp)
        if (resumed%status/=0 .or. resumed%n_reused_reps/=38) &
            error stop 'Torn slot did not recover previous generation'
        if (any(resumed%bootstrap_lr/=reference%bootstrap_lr)) &
            error stop 'Torn checkpoint recovery changed bootstrap draws'
        print *, 'Recovered from damaged newer checkpoint slot PASS'
    case('initialize_h','resume_h')
        do i=1,nh
            t=real(i,dp)
            xh(i,:)=[1.0_dp,sin(t/21.0_dp)+t/400.0_dp,cos(t/15.0_dp)]
        end do
        hurdle=hurdle_poisson_fit(real(count_hp,dp),xh)
        if (hurdle%status/=0) error stop 'Hurdle initial fit failed'
        hnull=hurdle%params(5)-0.1_dp
        if (trim(mode)=='initialize_h') then
            first=hurdle%parametric_lr_bootstrap(5,null_value=hnull,n_reps=19,seed=19361, &
                max_iter=250,tol=1.0e-4_dp,checkpoint_file=path//'_h',checkpoint_every=19)
            if (first%status/=0 .or. .not.first%checkpoint_written) then
                print *, trim(first%message)
                error stop 'Hurdle first checkpoint failed'
            end if
            print *, 'Hurdle first checkpoint PASS'
        else
            resumed=hurdle%parametric_lr_bootstrap(5,null_value=hnull,n_reps=29,seed=19361, &
                max_iter=250,tol=1.0e-4_dp,checkpoint_file=path//'_h', &
                resume_checkpoint=.true.,checkpoint_every=19)
            reference=hurdle%parametric_lr_bootstrap(5,null_value=hnull,n_reps=29,seed=19361, &
                max_iter=250,tol=1.0e-4_dp)
            if (resumed%status/=0 .or. reference%status/=0) then
                print *, trim(resumed%message), trim(reference%message)
                error stop 'Hurdle second checkpoint failed'
            end if
            if (resumed%n_reused_reps/=19 .or. any(resumed%bootstrap_lr/=reference%bootstrap_lr)) &
                error stop 'Hurdle resumed draws differ from uninterrupted draws'
            print *, 'Hurdle exact cross-process resume PASS'
        end if
    case default
        error stop 'Usage: test_count_lr_checkpoint initialize|resume|torn|initialize_h|resume_h'
    end select
contains
    subroutine run_checkpoint_phases()
        ! Each phase runs in a fresh process to verify persistent restart state.
        character(len=4096) :: executable, command
        integer :: phase, exit_status, command_status
        character(len=24), parameter :: phases(*)=[character(len=24) :: &
            'initialize', &
            'resume', &
            'torn', &
            'initialize_h', &
            'resume_h']
        call get_command_argument(0,executable,status=command_status)
        if (command_status/=0) error stop 'Cannot locate checkpoint test executable'
        do phase=1,size(phases)
            command='"'//trim(executable)//'" '//trim(phases(phase))
            call execute_command_line(trim(command),exitstat=exit_status,cmdstat=command_status)
            if (command_status/=0) error stop 'Cannot launch checkpoint test phase'
            if (exit_status/=0) error stop 'Checkpoint test phase failed'
        end do
        print *, 'Checkpoint test: all restart phases passed'
    end subroutine run_checkpoint_phases
end program test_count_lr_checkpoint
