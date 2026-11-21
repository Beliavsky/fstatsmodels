! SPDX-License-Identifier: MIT
! Adaptive multivariate Monte Carlo certification, caching and graph refinement.
program test_count_joint_adaptive_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_count_restricted, only: count_joint_region_results, count_joint_wild_results, &
        count_joint_invert_wild, count_joint_wild_refit, count_mc_alpha_spend
    implicit none
    integer, parameter :: dp=real64, n=96, p=3
    real(dp) :: x(n,p),y(n),start(p),covariance(p,p),r(2,p),candidates(2,3), &
        initial(2),t
    integer :: groups(n),i,j
    integer :: graph(2,1),base_seed,key
    type(count_joint_region_results) :: region,reference,repeat,invalid
    character(len=32) :: phase
    logical :: interrupt_mode
    integer :: reused_expected
    type(count_joint_wild_results) :: direct
    phase='init'
    if (command_argument_count()>0) call get_command_argument(1,phase)
    interrupt_mode=trim(phase)=='partial'
    base_seed=78531
    start=[0.4_dp,-0.2_dp,0.1_dp]
    covariance=0.0_dp
    do j=1,p
        covariance(j,j)=0.04_dp
    end do
    r=0.0_dp
    r(1,1)=1.0_dp
    r(2,2)=1.0_dp
    do i=1,n
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t*0.13_dp)+0.008_dp*t, &
            cos(t*0.21_dp)+0.12_dp*sin(t*0.05_dp)]
        y(i)=dot_product(x(i,:),start)+0.10_dp*sin(t*0.47_dp)
        groups(i)=100+7*mod(i,24)
    end do
    initial=matmul(r,start)
    candidates(:,1)=initial
    candidates(:,2)=initial+[1.5_dp,1.5_dp]
    candidates(:,3)=initial+[0.25_dp,-0.10_dp]
    graph(:,1)=[1,2]

    select case(trim(phase))
    case('init','partial')
        region=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
            n_reps=19,seed=base_seed,confidence_level=0.5_dp, &
            mc_control='simultaneous',mc_error_rate=0.30_dp, &
            edges=graph,max_refinements=2,boundary_tol=0.05_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10,max_total_reps=76, &
            checkpoint_file='joint_adaptive_test',checkpoint_every=19, &
            checkpoint_y=y,checkpoint_context=reshape(x,[size(x)]))
        if (trim(phase)=='partial') error stop 'Intentional callback interruption did not occur'
        if (.not.region%checkpoint_written.or.region%checkpoint_loaded) &
            error stop 'Initial scheduler was not saved'
        if (region%n_total_attempted/=76.or.region%n_evaluated/=4) &
            error stop 'Staged initial scheduler is wrong'
        print *, 'Initial scheduler checkpoint:',region%checkpoint_generation, &
            region%n_total_attempted,region%n_refinements
    case('resume','recover','partial_resume','same')
        region=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
            n_reps=19,seed=base_seed,confidence_level=0.5_dp, &
            mc_control='simultaneous',mc_error_rate=0.30_dp, &
            edges=graph,max_refinements=2,boundary_tol=0.05_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10,max_total_reps=180, &
            checkpoint_file='joint_adaptive_test',resume_checkpoint=.true.,checkpoint_every=19, &
            checkpoint_y=y,checkpoint_context=reshape(x,[size(x)]))
        reference=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
            n_reps=19,seed=base_seed,confidence_level=0.5_dp, &
            mc_control='simultaneous',mc_error_rate=0.30_dp, &
            edges=graph,max_refinements=2,boundary_tol=0.05_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10,max_total_reps=180)
        if (.not.region%checkpoint_loaded) error stop 'Saved scheduler not restored'
        if (region%status/=reference%status.or.region%n_refinements/=reference%n_refinements.or. &
            region%n_total_attempted/=reference%n_total_attempted.or. &
            any(region%n_attempted/=reference%n_attempted).or. &
            any(region%test_status/=reference%test_status).or. &
            any(region%certified_accept.neqv.reference%certified_accept).or. &
            any(region%certified_reject.neqv.reference%certified_reject).or. &
            any(region%pvalues/=reference%pvalues).or. &
            any(region%mc_lower/=reference%mc_lower).or. &
            any(region%mc_upper/=reference%mc_upper).or. &
            any(region%targets/=reference%targets).or. &
            any(region%edges/=reference%edges)) error stop 'Restart differs from uninterrupted run'
        reused_expected=76
        if (trim(phase)=='partial_resume') reused_expected=19
        if (trim(phase)=='same') reused_expected=reference%n_total_attempted
        if (region%n_checkpoint_reused/=reused_expected) then
            print *, 'Expected, actual reused:',reused_expected,region%n_checkpoint_reused
            error stop 'Saved bootstrap draws not reused exactly'
        end if
        if (trim(phase)=='same'.and.region%checkpoint_written) &
            error stop 'Idempotent restart rewrote checkpoint unnecessarily'
        if (trim(phase)=='resume'.and..not.region%checkpoint_written) &
            error stop 'Extended scheduler not written'
        print *, 'Restarted scheduler:',trim(phase),region%n_checkpoint_reused, &
            region%n_total_attempted,region%n_refinements,region%checkpoint_generation
    case('damage')
        ! Damages only the latest slot, leaving the older intact for recovery.
        call corrupt_newest('joint_adaptive_test')
    case('invalid')
        invalid=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
            n_reps=19,seed=base_seed+1,confidence_level=0.5_dp, &
            mc_control='simultaneous',mc_error_rate=0.30_dp, &
            edges=graph,max_refinements=2,boundary_tol=0.05_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10,max_total_reps=180, &
            checkpoint_file='joint_adaptive_test',resume_checkpoint=.true., &
            checkpoint_y=y,checkpoint_context=reshape(x,[size(x)]))
        if (invalid%checkpoint_loaded.or.invalid%status==0) error stop 'Changed seed accepted'
        invalid=count_joint_invert_wild(start,covariance,r,candidates+0.01_dp,groups,likelihood, &
            n_reps=19,seed=base_seed,confidence_level=0.5_dp, &
            mc_control='simultaneous',mc_error_rate=0.30_dp, &
            edges=graph,max_refinements=2,boundary_tol=0.05_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10,max_total_reps=180, &
            checkpoint_file='joint_adaptive_test',resume_checkpoint=.true., &
            checkpoint_y=y,checkpoint_context=reshape(x,[size(x)]))
        if (invalid%checkpoint_loaded.or.invalid%status==0) error stop 'Changed grid accepted'
        invalid=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
            n_reps=19,seed=base_seed,confidence_level=0.5_dp, &
            mc_control='simultaneous',mc_error_rate=0.30_dp, &
            edges=graph,max_refinements=2,boundary_tol=0.05_dp, &
            adaptive_reps=.true.,max_reps=39,batch_reps=10,max_total_reps=57, &
            checkpoint_file='joint_adaptive_test',resume_checkpoint=.true., &
            checkpoint_y=y,checkpoint_context=reshape(x,[size(x)]))
        if (invalid%checkpoint_loaded.or.invalid%status==0) error stop 'Reduced budget accepted'
        print *, 'Changed seed, initial grid and reduced budget correctly rejected'
    case('student_init')
        region=count_joint_invert_wild(start,covariance,r,candidates(:,1:2),groups,likelihood, &
            n_reps=19,seed=base_seed,confidence_level=0.95_dp, &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            adaptive_reps=.true.,max_reps=29,batch_reps=10,max_total_reps=38, &
            statistic='studentized',checkpoint_file='joint_adaptive_student', &
            checkpoint_y=y,checkpoint_context=reshape(x,[size(x)]))
        if (region%n_total_attempted/=38.or..not.region%checkpoint_written) &
            error stop 'Studentized initial checkpoint failed'
    case('student_resume')
        region=count_joint_invert_wild(start,covariance,r,candidates(:,1:2),groups,likelihood, &
            n_reps=19,seed=base_seed,confidence_level=0.95_dp, &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            adaptive_reps=.true.,max_reps=29,batch_reps=10,max_total_reps=58, &
            statistic='studentized',checkpoint_file='joint_adaptive_student', &
            resume_checkpoint=.true.,checkpoint_y=y,checkpoint_context=reshape(x,[size(x)]))
        reference=count_joint_invert_wild(start,covariance,r,candidates(:,1:2),groups,likelihood, &
            n_reps=19,seed=base_seed,confidence_level=0.95_dp, &
            mc_control='simultaneous',mc_error_rate=0.05_dp, &
            adaptive_reps=.true.,max_reps=29,batch_reps=10,max_total_reps=58, &
            statistic='studentized')
        if (.not.region%checkpoint_loaded.or.region%n_checkpoint_reused/=38.or. &
            region%n_total_attempted/=reference%n_total_attempted.or. &
            any(region%n_attempted/=reference%n_attempted).or. &
            any(region%pvalues/=reference%pvalues)) &
            error stop 'Studentized scheduler restart disagrees with uninterrupted draw sequence'
        print *, 'Studentized scheduler resumed exactly:',region%n_checkpoint_reused, &
            region%n_total_attempted
    case default
        error stop 'Unknown test mode'
    end select
    print *, 'Adaptive multivariate joint checkpoint PASS'
contains
    subroutine corrupt_newest(prefix)
        character(len=*), intent(in) :: prefix !! saved two-slot checkpoint name
        character(len=24) :: magic
        character(len=:), allocatable :: filename
        integer :: slot,unit,ios,gen,high_slot,high_gen
        logical :: exists
        high_gen=-1
        high_slot=-1
        do slot=0,1
            filename=trim(prefix)//'.'//achar(iachar('0')+slot)
            inquire(file=filename,exist=exists)
            if (.not.exists) cycle
            open(newunit=unit,file=filename,status='old',access='stream',form='unformatted', &
                action='read',iostat=ios)
            if (ios/=0) cycle
            read(unit,iostat=ios) magic
            if (ios==0) read(unit,iostat=ios) gen
            close(unit)
            if (ios/=0) cycle
            if (gen>high_gen) then
                high_gen=gen
                high_slot=slot
            end if
        end do
        if (high_slot<0) error stop 'No checkpoint available for corruption test'
        filename=trim(prefix)//'.'//achar(iachar('0')+high_slot)
        open(newunit=unit,file=filename,status='old',access='stream',form='unformatted', &
            action='write',iostat=ios)
        if (ios/=0) error stop 'Cannot open checkpoint for corruption test'
        write(unit,pos=1,iostat=ios) 'corrupt!'
        close(unit)
        if (ios/=0) error stop 'Cannot corrupt checkpoint'
        print *, 'Damaged latest checkpoint generation',high_gen
    end subroutine corrupt_newest

    subroutine likelihood(theta,ll,score,valid,score_obs,ll_obs)
        real(dp), intent(in) :: theta(:)           !! (p) regression coefficients
        real(dp), intent(out) :: ll                !! total Gaussian mock log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! full observed likelihood gradient
        logical, intent(out) :: valid              !! true for finite likelihood
        real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! n by p scores
        real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! per-observation contributions
        real(dp) :: errors(n)
        integer :: h
        if (interrupt_mode) then
            if (maxval(abs(matmul(r,theta)-candidates(:,2)))<1.0e-9_dp) &
                error stop 'Intentional interruption after first saved null'
        end if
        errors=y-matmul(x,theta)
        ll=-0.5_dp*dot_product(errors,errors)
        score=matmul(transpose(x),errors)
        valid=ieee_is_finite(ll).and.all(ieee_is_finite(score))
        if (present(score_obs)) then
            allocate(score_obs(n,p))
            do h=1,n
                score_obs(h,:)=errors(h)*x(h,:)
            end do
        end if
        if (present(ll_obs)) ll_obs=-0.5_dp*errors**2
    end subroutine likelihood
end program test_count_joint_adaptive_checkpoint
