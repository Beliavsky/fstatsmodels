! SPDX-License-Identifier: MIT
! v0.55: shared bootstrap budget across all evaluated null hypotheses.
program test_count_wild_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_negative_binomial_fit, zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_results
    use statsmodels_count_restricted, only: count_bootstrap_confidence_set, count_restricted_wild_results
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
    integer, parameter :: count_zinb(nzi)=[ &
        0, 0, 0, 0, 1, 0, 0, 2, 0, 2, 2, 2, 0, 4, &
        1, 2, 2, 0, 3, 3, 0, 1, 0, 0, 1, 0, 0, 3, &
        5, 3, 4, 2, 5, 0, 0, 0, 7, 0, 12, 0, 0, 2, &
        3, 0, 2, 1, 0, 3, 3, 0, 0, 5, 0, 0, 0, 0, &
        0, 3, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0, 0, 0, &
        0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 2, 0, &
        3, 0, 0, 1, 0, 0, 0, 0, 0, 3, 1, 3, 1, 1, &
        0, 1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 6, &
        2, 13, 0, 0, 0, 0, 0, 4, 20, 6, 4, 0, 8, 2, &
        3, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 1, 3, &
        0, 3, 0, 1, 0, 0, 0, 0, 5, 2, 2, 1, 2, 0, &
        5, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, &
        3, 0, 0, 1, 2, 1, 0, 0, 0, 0, 1, 0, 0, 1, &
        0, 1, 1, 1, 0, 0, 2, 1, 1, 0, 1, 1, 0, 0, &
        0, 0, 3, 0, 0, 0, 2, 0, 2, 0, 0, 5, 5, 0, &
        0, 0, 1, 0, 0, 0, 7, 10, 2, 0, 0, 3, 10, 2, &
        0, 0, 0, 2, 0, 9, 0, 1, 0, 2, 0, 0, 0, 2, &
        0, 4     ]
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
    integer :: i,u,gen0,gen1,gen,slot,grpzi(nzi),grph(nh)
    character(len=24) :: magic
    character(len=24) :: mode
    character(len=*), parameter :: checkpoint='count_wild_checkpoint_zip'
    type(zero_inflated_results) :: fit,changed,zinb
    type(hurdle_results) :: hurdle
    type(count_bootstrap_confidence_set) :: ci,ref,other
    type(count_restricted_wild_results) :: boot,baseline,changed_boot
    if (command_argument_count()==0) then
        call run_checkpoint_phases()
        stop
    end if
    call get_command_argument(1,mode)
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        grpzi(i)=-101+137*mod(7*i+3,23)
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z, &
        cov_type='cluster',groups=grpzi)
    if (fit%status/=0) error stop 'ZIP cluster regression failed'
    grid=fit%params(4)+fit%bse(4)*[-3.0_dp,0.0_dp,3.0_dp]
    select case(trim(mode))
    case('score_init')
        boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=19,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=checkpoint,checkpoint_every=19)
        if (.not.boot%checkpoint_written .or. boot%checkpoint_loaded) error stop 'Score init not written'
        if (boot%n_reps/=19 .or. boot%status/=0) then
            print *,boot%message
            error stop 'Score initialization invalid'
        end if
        print *, 'Score init PASS'
    case('score_resume')
        boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=checkpoint,resume_checkpoint=.true., &
            checkpoint_every=10)
        baseline=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp)
        if (boot%status/=baseline%status .or. boot%status/=0) then
            print *, boot%message, baseline%message
            error stop 'Score continuation failed'
        end if
        if (.not.boot%checkpoint_loaded .or. boot%n_reused_reps/=19) error stop 'Score not reused'
        if (boot%pvalue/=baseline%pvalue .or. &
            any(boot%bootstrap_scores/=baseline%bootstrap_scores)) error stop 'Score exact draw mismatch'
        changed_boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=76544, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=checkpoint,resume_checkpoint=.true.)
        if (changed_boot%checkpoint_loaded .or. changed_boot%status==0) &
            error stop 'Changed random seed accepted'
        changed_boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=76543, &
            max_iter=250,tol=2.0e-4_dp,checkpoint_file=checkpoint,resume_checkpoint=.true.)
        if (changed_boot%checkpoint_loaded .or. changed_boot%status==0) &
            error stop 'Changed optimizer accepted'
        changed_boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=19,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=checkpoint,resume_checkpoint=.true.)
        if (changed_boot%checkpoint_loaded .or. changed_boot%status==0) &
            error stop 'Decreasing requested bootstrap attempts should fail'
        print *, 'Score cross-process exact replay and input validation PASS'
    case('torn')
        ! Damage whichever two-slot checkpoint is newest and verify the older
        ! generation is used to regenerate the omitted attempted draws.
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
        open(newunit=u,file=checkpoint//'.'//achar(iachar('0')+slot), &
            status='old',access='stream',form='unformatted',action='write')
        write(u) 'BROKEN-WILD-CHECKPOINT!'
        close(u)
        boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,checkpoint_file=checkpoint,resume_checkpoint=.true.)
        baseline=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=76543, &
            max_iter=250,tol=1.0e-4_dp)
        if (.not.boot%checkpoint_loaded .or. boot%status/=0 .or. &
            any(boot%bootstrap_scores/=baseline%bootstrap_scores)) error stop 'Torn-slot fallback failed'
        print *, 'Damaged newer slot recovery PASS, reused:',boot%n_reused_reps
    case('failures_init','failures_resume')
        ! This fixed seed/null can produce failed constrained nonlinear refits.
        ! Their NaN placeholders must survive a restart in the same positions.
        if (trim(mode)=='failures_init') then
            boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4), &
                n_reps=19,seed=2473,checkpoint_file='count_wild_failed',checkpoint_every=19)
            if (.not.boot%checkpoint_written) error stop 'Initial attempted draws not checkpointed'
        else
            boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4), &
                n_reps=39,seed=2473,checkpoint_file='count_wild_failed',resume_checkpoint=.true.)
            baseline=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=2473)
            if (.not.boot%checkpoint_loaded .or. boot%n_reused_reps/=19 .or. &
                boot%n_failed/=baseline%n_failed .or. boot%n_success/=baseline%n_success .or. &
                boot%status/=baseline%status) error stop 'Failed attempts were not restored correctly'
            if (boot%status==0) then
                if (boot%pvalue/=baseline%pvalue .or. &
                    any(boot%bootstrap_scores/=baseline%bootstrap_scores)) &
                    error stop 'Successful draws changed after recovering failures'
            end if
        end if
        print *, 'Failed-refit exact replay PASS',boot%n_success,'/',boot%n_reps
    case('student_init')
        boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=19,seed=76543, &
            statistic='studentized',max_iter=250,tol=1.0e-4_dp, &
            checkpoint_file='count_wild_student',checkpoint_every=19)
        if (.not.boot%checkpoint_written) error stop 'Studentized init not written'
        print *, 'Studentized init:',boot%n_success,boot%message
    case('student_resume')
        boot=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=76543, &
            statistic='studentized',max_iter=250,tol=1.0e-4_dp, &
            checkpoint_file='count_wild_student',resume_checkpoint=.true.)
        baseline=fit%restricted_wild_bootstrap(4,null_value=fit%params(4),n_reps=39,seed=76543, &
            statistic='studentized',max_iter=250,tol=1.0e-4_dp)
        if (.not.boot%checkpoint_loaded .or. boot%n_reused_reps/=19) error stop 'Studentized resume missed'
        if (boot%status/=baseline%status .or. boot%n_success/=baseline%n_success) &
            error stop 'Studentized refits inconsistent'
        if (boot%status==0) then
            if (any(boot%bootstrap_t/=baseline%bootstrap_t) .or. &
                any(boot%bootstrap_se/=baseline%bootstrap_se) .or. &
                boot%pvalue/=baseline%pvalue) error stop 'Studentized exact replay differs'
        end if
        print *, 'Studentized cross-process exact replay PASS',boot%n_success
    case('zinb_init','zinb_resume')
        zinb=zero_inflated_negative_binomial_fit(real(count_zinb,dp),x,exog_infl=z, &
            cov_type='cluster',groups=grpzi)
        if (zinb%status/=0) error stop 'ZINB fit failed'
        if (trim(mode)=='zinb_init') then
            boot=zinb%restricted_wild_bootstrap(size(zinb%params),null_value=zinb%alpha, &
                n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp, &
                checkpoint_file='count_wild_zinb_alpha',checkpoint_every=19)
            if (.not.boot%checkpoint_written .or. boot%status/=0) error stop 'ZINB alpha initial checkpoint failed'
        else
            boot=zinb%restricted_wild_bootstrap(size(zinb%params),null_value=zinb%alpha, &
                n_reps=39,seed=2473,max_iter=250,tol=1.0e-4_dp, &
                checkpoint_file='count_wild_zinb_alpha',resume_checkpoint=.true.)
            baseline=zinb%restricted_wild_bootstrap(size(zinb%params),null_value=zinb%alpha, &
                n_reps=39,seed=2473,max_iter=250,tol=1.0e-4_dp)
            if (.not.boot%checkpoint_loaded .or. boot%status/=baseline%status) &
                error stop 'ZINB alpha checkpoint did not resume'
            if (boot%n_success/=baseline%n_success) error stop 'ZINB alpha successful draw count changed'
            if (boot%status==0) then
                if (boot%pvalue/=baseline%pvalue .or. &
                    any(boot%bootstrap_scores/=baseline%bootstrap_scores)) &
                    error stop 'ZINB alpha score drawings differ from one-shot'
            end if
        end if
        print *, 'ZINB dispersion restart PASS: ',trim(mode),boot%n_success
    case('ci_init')
        ci=fit%restricted_wild_confidence_set(4,grid,n_reps=19,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,statistic='score', &
            boundary_tol=0.5_dp*fit%bse(4),max_refinements=1, &
            checkpoint_file='count_wild_ci')
        if (.not.ci%checkpoint_written .or. ci%checkpoint_loaded) error stop 'CI init not written'
        print *, 'CI init tests:',ci%n_evaluated
    case('ci_resume')
        ci=fit%restricted_wild_confidence_set(4,grid,n_reps=19,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,statistic='score', &
            boundary_tol=0.5_dp*fit%bse(4),max_refinements=1, &
            checkpoint_file='count_wild_ci',resume_checkpoint=.true.)
        ref=fit%restricted_wild_confidence_set(4,grid,n_reps=19,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,statistic='score', &
            boundary_tol=0.5_dp*fit%bse(4),max_refinements=1)
        if (.not.ci%checkpoint_loaded .or. ci%n_reused_simulations/=19*ci%n_evaluated) &
            error stop 'Full CI did not reuse all cached nulls'
        if (size(ci%null_grid)/=size(ref%null_grid)) error stop 'CI grid length changed'
        if (any(ci%null_grid/=ref%null_grid) .or. any(ci%pvalues/=ref%pvalues)) &
            error stop 'Grid values do not match one-shot inversion'
        grid(2)=grid(2)+0.1_dp
        other=fit%restricted_wild_confidence_set(4,grid,n_reps=19,seed=76543, &
            max_iter=250,tol=1.0e-4_dp,statistic='score', &
            boundary_tol=0.5_dp*fit%bse(4),max_refinements=1, &
            checkpoint_file='count_wild_ci',resume_checkpoint=.true.)
        if (other%checkpoint_loaded .or. other%status==0) error stop 'Changed CI grid accepted'
        print *, 'Full CI restart and exact grid reconstruction PASS',ci%n_evaluated
    case('hurdle_init','hurdle_resume')
        do i=1,nh
            t=real(i,dp)
            xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
            grph(i)=-101+137*mod(7*i+3,23)
        end do
        hurdle=hurdle_poisson_fit(real(count_hp,dp),xh,cov_type='cluster',groups=grph)
        if (hurdle%status/=0) error stop 'Hurdle original regression failed'
        if (trim(mode)=='hurdle_init') then
            boot=hurdle%restricted_wild_bootstrap(5,null_value=hurdle%params(5),n_reps=19, &
                seed=76543,max_iter=250,tol=1.0e-4_dp, &
                checkpoint_file='count_wild_hurdle',checkpoint_every=19)
            if (.not.boot%checkpoint_written) error stop 'Hurdle init not written'
        else
            boot=hurdle%restricted_wild_bootstrap(5,null_value=hurdle%params(5),n_reps=39, &
                seed=76543,max_iter=250,tol=1.0e-4_dp, &
                checkpoint_file='count_wild_hurdle',resume_checkpoint=.true.)
            baseline=hurdle%restricted_wild_bootstrap(5,null_value=hurdle%params(5), &
                n_reps=39,seed=76543,max_iter=250,tol=1.0e-4_dp)
            if (.not.boot%checkpoint_loaded .or. boot%status/=baseline%status .or. &
                boot%n_success/=baseline%n_success) error stop 'Hurdle restart inconsistent'
            if (boot%status==0) then
                if (boot%pvalue/=baseline%pvalue .or. &
                    any(boot%bootstrap_scores/=baseline%bootstrap_scores)) &
                    error stop 'Hurdle exact replay mismatch'
            end if
        end if
        print *, 'Hurdle restart test PASS',trim(mode)
    case default
        error stop 'Use score_init/score_resume/student_init/student_resume/ci_init/ci_resume/hurdle_init/hurdle_resume'
    end select
contains
    subroutine run_checkpoint_phases()
        ! Each phase runs in a fresh process to verify persistent restart state.
        character(len=4096) :: executable, command
        integer :: phase, exit_status, command_status
        character(len=24), parameter :: phases(*)=[character(len=24) :: &
            'score_init', &
            'score_resume', &
            'torn', &
            'failures_init', &
            'failures_resume', &
            'student_init', &
            'student_resume', &
            'zinb_init', &
            'zinb_resume', &
            'ci_init', &
            'ci_resume', &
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
end program test_count_wild_checkpoint
