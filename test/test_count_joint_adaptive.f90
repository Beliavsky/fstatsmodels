! SPDX-License-Identifier: MIT
! Adaptive multivariate Monte Carlo certification, caching and graph refinement.
program test_count_joint_adaptive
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
    type(count_joint_region_results) :: region,repeat,legacy,short,continued,studentized,invalid
    type(count_joint_wild_results) :: direct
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

    region=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
        n_reps=19,seed=base_seed,confidence_level=0.5_dp, &
        mc_control='simultaneous',mc_error_rate=0.30_dp, &
        edges=graph,max_refinements=2,boundary_tol=0.05_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10,max_total_reps=180)
    print *, 'Adaptive graph: ',region%status,region%n_evaluated,region%n_refinements, &
        region%n_total_attempted,region%n_certified,region%n_uncertain
    if (region%status/=0 .and. region%status/=2) error stop 'Joint adaptive run rejected'
    if (region%n_refinements<1 .or. region%n_refinements>2) error stop 'Certified edge not subdivided'
    if (.not.region%certified_accept(1)) error stop 'Central null not accepted'
    if (.not.region%certified_reject(2)) error stop 'Far null not rejected'
    if (sum(region%mc_risk)>=0.30_dp) error stop 'Exceeded simultaneous MC budget'
    if (region%n_total_attempted/=sum(region%n_attempted)) error stop 'Bad draw accounting'
    if (.not.all(region%n_attempted>=19)) error stop 'Unfunded candidate evaluation'
    repeat=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
        n_reps=19,seed=base_seed,confidence_level=0.5_dp, &
        mc_control='simultaneous',mc_error_rate=0.30_dp, &
        edges=graph,max_refinements=2,boundary_tol=0.05_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10,max_total_reps=180)
    if (repeat%n_total_attempted/=region%n_total_attempted .or. &
        repeat%n_refinements/=region%n_refinements .or. &
        any(repeat%n_attempted/=region%n_attempted)) error stop 'Adaptive replay differs'
    if (any(repeat%pvalues/=region%pvalues)) error stop 'Adaptive p-values not reproducible'
    if (maxval(abs(repeat%targets-region%targets))>0.0_dp) error stop 'Adaptive candidates changed'
    if (any(repeat%mc_lower/=region%mc_lower) .or. any(repeat%mc_upper/=region%mc_upper)) &
        error stop 'Adaptive confidence-sequence replay differs'

    ! A stringent significance cutoff forces MC continuation at the remote null.
    continued=count_joint_invert_wild(start,covariance,r,candidates(:,1:2),groups,likelihood, &
        n_reps=19,seed=base_seed,confidence_level=0.95_dp, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        adaptive_reps=.true.,max_reps=39,batch_reps=10)
    print *, 'Adaptive continuation: ',continued%n_attempted,continued%n_reused_total
    if (continued%n_reused_total<19) error stop 'No attempted draws reused'
    if (continued%n_total_attempted/=sum(continued%n_attempted)) error stop 'Continuation double-counts draws'
    do j=1,2
        key=int(1_int64+modulo(int(base_seed,int64)*104729_int64+ &
            int(j,int64)*1000003_int64,2147483646_int64))
        direct=count_joint_wild_refit(start,covariance,r,candidates(:,j),groups,likelihood, &
            n_reps=continued%n_attempted(j),seed=key,confidence_level=0.95_dp)
        if (direct%status/=0 .or. continued%test_status(j)/=0) error stop 'Direct/bootstrap test failed'
        if (direct%pvalue/=continued%pvalues(j)) error stop 'Cached and uninterrupted draws differ'
    end do

    ! The same in-memory continuation mechanism works with reestimated
    ! studentized covariance matrices, not just fixed Wald quadratic draws.
    studentized=count_joint_invert_wild(start,covariance,r,candidates(:,1:2),groups,likelihood, &
        n_reps=19,seed=base_seed,confidence_level=0.95_dp, &
        mc_control='simultaneous',mc_error_rate=0.05_dp, &
        adaptive_reps=.true.,max_reps=29,batch_reps=10,statistic='studentized')
    if (studentized%n_evaluated/=2 .or. studentized%n_total_attempted>58) &
        error stop 'Studentized joint allocation incorrect'
    if (any(studentized%n_attempted<19)) error stop 'Studentized null lacks pilot draws'
    print *, 'Studentized adaptive draws: ',studentized%n_attempted
    short=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
        n_reps=19,seed=base_seed,confidence_level=0.5_dp, &
        mc_control='simultaneous',mc_error_rate=0.30_dp, &
        edges=graph,max_refinements=2,adaptive_reps=.false.,max_total_reps=57)
    if (short%n_total_attempted/=57 .or. short%n_refinements/=0 .or. &
        short%n_budget_skipped<1) error stop 'Budget did not block refinement'
    invalid=count_joint_invert_wild(start,covariance,r,candidates(:,1:2),groups,likelihood, &
        n_reps=19,mc_control='pointwise',mc_error_rate=0.10_dp)
    if (invalid%status/=0 .and. invalid%status/=2) error stop 'Pointwise CS failed'
    if (any(abs(invalid%mc_risk-0.10_dp)>1.0e-14_dp) .or. &
        invalid%simultaneous_control) error stop 'Pointwise allocation incorrect'
    invalid=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
        n_reps=19,mc_control='simultaneous',max_total_reps=38)
    if (invalid%status==0) error stop 'Budget smaller than initial grid accepted'
    invalid=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
        n_reps=19,edges=reshape([1,4],[2,1]),max_refinements=1)
    if (invalid%status==0) error stop 'Invalid graph accepted'
    invalid=count_joint_invert_wild(start,covariance,r,candidates,groups,likelihood, &
        n_reps=19,edges=graph,max_refinements=1,checkpoint_file='unsupported')
    if (invalid%status==0) error stop 'Unsupported mixed checkpoint mode accepted'

    ! Omitting the opt-in arguments preserves v0.60.0's legacy grid inversion.
    legacy=count_joint_invert_wild(start,covariance,r,candidates(:,1:2),groups,likelihood, &
        n_reps=19,seed=base_seed,confidence_level=0.5_dp)
    if (legacy%n_evaluated/=2 .or. allocated(legacy%mc_risk)) error stop 'Legacy interface changed'
    if (legacy%status/=0) error stop 'Legacy joint region stopped working'
    if (abs(count_mc_alpha_spend(1,0.3_dp)-0.15_dp)>1.0e-12_dp) &
        error stop 'Familywise risk schedule changed'
    print *, 'Adaptive multivariate joint region and exact MC continuation PASS'
contains
    subroutine likelihood(theta,ll,score,valid,score_obs,ll_obs)
        real(dp), intent(in) :: theta(:)           !! (p) regression coefficients
        real(dp), intent(out) :: ll                !! total Gaussian mock log likelihood
        real(dp), allocatable, intent(out) :: score(:) !! full observed likelihood gradient
        logical, intent(out) :: valid              !! true for finite likelihood
        real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! n by p scores
        real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! per-observation contributions
        real(dp) :: errors(n)
        integer :: h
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
end program test_count_joint_adaptive
