! SPDX-License-Identifier: MIT
! v0.55: shared bootstrap budget across all evaluated null hypotheses.
program test_count_ci_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_results
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set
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
    real(dp) :: x(nzi,3),z(nzi,2),grid(3),xh(nh,3),hgrid(3),t
    integer :: i,u,gen0,gen1,gen,slot
    character(len=24) :: magic
    character(len=24) :: mode
    character(len=*), parameter :: checkpoint='count_ci_checkpoint_zip'
    type(zero_inflated_results) :: fit,changed
    type(hurdle_results) :: hurdle
    type(count_bootstrap_confidence_set) :: ci,ref,other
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
    if (fit%status/=0) error stop 'ZIP regression failed'
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    select case(trim(mode))
    case('init')
        ci=zip_ci(57,.false.)
        if (.not.ci%checkpoint_written .or. ci%checkpoint_loaded) error stop 'Failed to create new CI checkpoint'
        if (ci%n_total_simulations/=57 .or. ci%n_evaluated/=3) error stop 'Initial pilot stage incorrect'
        print *, 'Checkpoint initialized with 57 simulations and three nulls'
    case('resume')
        ci=zip_ci(120,.true.)
        if (.not.ci%checkpoint_loaded .or. .not.ci%checkpoint_written) &
            error stop 'Resumption did not load and save full CI state'
        if (ci%n_reused_simulations/=57) error stop 'Saved pilots not reused'
        if (ci%n_total_simulations>120 .or. ci%n_total_simulations<57) &
            error stop 'Resumption violated shared simulation cap'
        if (any(ci%mc_stream_seed<=0)) error stop 'Original seeds were not retained'
        if (count(ci%mc_evaluation_order==1)/=1 .or. &
            count(ci%mc_evaluation_order==2)/=1 .or. &
            count(ci%mc_evaluation_order==3)/=1) error stop 'Original error-spending identities changed'
        other=zip_ci(120,.true.)
        if (.not.other%checkpoint_loaded .or. other%n_reused_simulations/=ci%n_total_simulations) &
            error stop 'Idempotent resume failed to reuse completed simulations'
        if (other%n_total_simulations/=ci%n_total_simulations .or. &
            size(other%null_grid)/=size(ci%null_grid)) error stop 'Idempotent restart changed result'
        if (any(other%null_grid/=ci%null_grid) .or. &
            any(other%n_reps_used/=ci%n_reps_used) .or. &
            any(other%mc_evaluation_order/=ci%mc_evaluation_order) .or. &
            any(other%mc_stream_seed/=ci%mc_stream_seed) .or. &
            any(other%mc_certified_accept.neqv.ci%mc_certified_accept)) &
            error stop 'Idempotent restart changed confidence-set statistics'
        other=fit%parametric_lr_confidence_set(4,grid, &
            n_reps=19,seed=76544,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10, &
            boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            certification_aware=.true.,max_total_reps=120, &
            checkpoint_file=checkpoint,resume_checkpoint=.true.)
        if (other%status==0 .or. allocated(other%null_grid)) error stop 'Changed random seed accepted'
        other=fit%parametric_lr_confidence_set(4,grid, &
            n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=2.0e-4_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10, &
            boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            certification_aware=.true.,max_total_reps=120, &
            checkpoint_file=checkpoint,resume_checkpoint=.true.)
        if (other%status==0 .or. allocated(other%null_grid)) error stop 'Changed tolerance accepted'
        other=zip_ci(100,.true.)
        if (other%status==0 .or. allocated(other%null_grid)) error stop 'Reduced shared budget accepted'
        grid(1)=grid(1)-0.01_dp
        other=zip_ci(120,.true.)
        if (other%status==0 .or. allocated(other%null_grid)) error stop 'Changed original null grid accepted'
        grid(1)=grid(1)+0.01_dp
        x(1,2)=x(1,2)+0.01_dp
        changed=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z)
        if (changed%status/=0) error stop 'Changed model fit failed'
        other=changed%parametric_lr_confidence_set(4,grid, &
            n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10, &
            boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            certification_aware=.true.,max_total_reps=120, &
            checkpoint_file=checkpoint,resume_checkpoint=.true.)
        if (other%status==0 .or. allocated(other%null_grid)) error stop 'Changed design accepted'
        print *, 'Cross-process full CI resume; exact idempotence, settings validation PASS'
    case('torn')
        open(newunit=u,file=checkpoint//'.0',status='old',access='stream',form='unformatted')
        read(u) magic
        read(u) gen0
        close(u)
        open(newunit=u,file=checkpoint//'.1',status='old',access='stream',form='unformatted')
        read(u) magic
        read(u) gen1
        close(u)
        slot=0
        if (gen1>gen0) slot=1
        if (slot==0) then
            open(newunit=u,file=checkpoint//'.0',status='replace',access='stream',form='unformatted')
        else
            open(newunit=u,file=checkpoint//'.1',status='replace',access='stream',form='unformatted')
        end if
        write(u) 'corrupted'
        close(u)
        ci=zip_ci(150,.true.)
        if (.not.ci%checkpoint_loaded .or. ci%n_reused_simulations<57 .or. &
            ci%n_total_simulations>150) error stop 'Torn slot recovery failed'
        print *, 'Restored previous generation after corrupted newest slot PASS'
    case('hurdle_init','hurdle_resume')
        do i=1,nh
            t=real(i,dp)
            xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
        end do
        hurdle=hurdle_poisson_fit(real(count_hp,dp),xh)
        if (hurdle%status/=0) error stop 'Hurdle fit failed'
        hgrid=hurdle%params(5)+hurdle%bse(5)*[-2.5_dp,0.0_dp,2.5_dp]
        ci=hurdle%parametric_lr_confidence_set(5,hgrid,n_reps=19,seed=19847, &
            confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
            adaptive_reps=.true.,max_reps=19,batch_reps=5, &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            certification_aware=.true.,max_total_reps=57, &
            checkpoint_file='count_ci_checkpoint_hurdle', &
            resume_checkpoint=(trim(mode)=='hurdle_resume'))
        if (ci%n_total_simulations/=57) error stop 'Hurdle saved attempt count incorrect'
        if (trim(mode)=='hurdle_resume') then
            if (.not.ci%checkpoint_loaded .or. ci%n_reused_simulations/=57) &
                error stop 'Hurdle restart did not reuse exact simulations'
        else
            if (.not.ci%checkpoint_written) error stop 'Hurdle checkpoint missing'
        end if
        print *, 'Hurdle confidence-set checkpoint PASS'
    case default
        error stop 'Expected init, resume, torn, hurdle_init, hurdle_resume'
    end select
contains
    subroutine run_checkpoint_phases()
        ! Each phase runs in a fresh process to verify persistent restart state.
        character(len=4096) :: executable, command
        integer :: phase, exit_status, command_status
        character(len=24), parameter :: phases(*)=[character(len=24) :: &
            'init', &
            'resume', &
            'torn', &
            'hurdle_init', &
            'hurdle_resume']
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
    function zip_ci(cap,resume) result(result)
        integer, intent(in) :: cap !! current global simulation allowance
        logical, intent(in) :: resume !! load previous checkpoint
        type(count_bootstrap_confidence_set) :: result !! full inversion with cached null states
        result=fit%parametric_lr_confidence_set(4,grid, &
            n_reps=19,seed=76543,confidence_level=0.80_dp,max_iter=250,tol=1.0e-4_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10, &
            boundary_tol=0.3_dp*fit%bse(4),max_refinements=2, &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            certification_aware=.true.,max_total_reps=cap, &
            checkpoint_file=checkpoint,resume_checkpoint=resume)
    end function zip_ci
end program test_count_ci_checkpoint
