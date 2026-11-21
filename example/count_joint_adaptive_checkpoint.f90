! SPDX-License-Identifier: MIT
! Illustrates a q=2 restriction spanning inflation and count coefficients.
program count_joint_adaptive_checkpoint
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_count_restricted, only: count_joint_region_results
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
    real(dp), allocatable :: r(:,:), target(:),candidates(:,:)
    integer :: i,groups(nzi),p,j
    integer :: links(2,2),total_cap
    logical :: resume
    character(len=16) :: phase
    type(zero_inflated_results) :: fit
    type(count_joint_region_results) :: region
    phase='init'
    if (command_argument_count()>0) call get_command_argument(1,phase)
    select case(trim(phase))
    case('init')
        resume=.false.
        total_cap=57
    case('resume')
        resume=.true.
        total_cap=155
    case default
        error stop 'Use init or resume'
    end select
    do i=1,nzi
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        groups(i)=-101+137*mod(7*i+3,23)
    end do
    z=x(:,1:2)
    fit=zero_inflated_poisson_fit(real(count_zip,dp),x,exog_infl=z, &
        cov_type='cluster',groups=groups)
    if (fit%status/=0) error stop 'ZIP example fit failed'
    p=size(fit%params)
    allocate(r(2,p),target(2),candidates(2,3))
    r=0.0_dp
    r(1,2)=1.0_dp
    r(2,4)=1.0_dp
    target=matmul(r,fit%params)
    candidates(:,1)=target
    candidates(:,2)=target+[0.20_dp,-0.20_dp]
    candidates(:,3)=target+[-0.20_dp,0.20_dp]
    links(:,1)=[1,2]
    links(:,2)=[1,3]
    region=fit%joint_wild_confidence_region(r,candidates, &
        statistic='fixed',n_reps=19,max_reps=39,batch_reps=10, &
        seed=2473,confidence_level=0.95_dp,max_iter=250,tol=1.0e-4_dp, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        adaptive_reps=.true.,edges=links,max_refinements=2, &
        boundary_tol=0.025_dp,max_total_reps=total_cap, &
        checkpoint_file='count_joint_region_demo',resume_checkpoint=resume,checkpoint_every=19)
    print '(a,l1)', 'Loaded scheduler checkpoint: ',region%checkpoint_loaded
    print '(a,l1)', 'Wrote scheduler checkpoint: ',region%checkpoint_written
    print '(a,i0)', 'Saved bootstrap draws reused: ',region%n_checkpoint_reused
    print '(a,i0)', 'Checkpoint generation: ',region%checkpoint_generation
    print '(a,i0)', 'Evaluated candidate nulls: ',region%n_evaluated
    print '(a,i0)', 'Certified decisions: ',region%n_certified
    print '(a,i0)', 'Still unresolved: ',region%n_uncertain
    print '(a,i0)', 'Certified edge refinements: ',region%n_refinements
    print '(a,i0)', 'Attempted bootstrap refits: ',region%n_total_attempted
    print '(a,l1)', 'Global Monte Carlo control: ',region%simultaneous_control
    do j=1,region%n_evaluated
        print '(a,i0,a,2f10.5,a,i0,a,2f10.5)', 'Null ',j,':',region%targets(:,j), &
            ', draws=',region%n_attempted(j),', MC bounds=',region%mc_lower(j),region%mc_upper(j)
    end do
    if (region%status/=0 .and. region%status/=2) then
        print *,trim(region%message)
        error stop 'Adaptive joint ZIP example: invalid result'
    end if
    if (region%n_total_attempted>total_cap) error stop 'Global simulation cap exceeded'
    if (region%n_evaluated<3) error stop 'Initial candidates missing'
    if (sum(region%mc_risk)>=0.05_dp) error stop 'Simultaneous MC allocation exceeded'
    if (resume.and.(.not.region%checkpoint_loaded.or.region%n_checkpoint_reused/=57)) &
        error stop 'ZIP checkpoint resume did not reuse previous draws'
    if (.not.resume.and.(region%checkpoint_loaded.or..not.region%checkpoint_written)) &
        error stop 'ZIP initial scheduler checkpoint failed'
    print *,trim(region%message)
end program count_joint_adaptive_checkpoint
