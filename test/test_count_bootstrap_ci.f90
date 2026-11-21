! SPDX-License-Identifier: MIT
! Reference tests for studentized, nonlinear refit and grid-inverted wild tests.
program test_count_bootstrap_ci
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_count_restricted, only: count_restricted_wild_refit, &
        count_restricted_wild_results, count_invert_restricted_wild, count_bootstrap_confidence_set
    use statsmodels_zero_inflated, only: zero_inflated_results, zero_inflated_poisson_fit
    use statsmodels_hurdle, only: hurdle_results, hurdle_poisson_fit
    implicit none
    integer, parameter :: dp=real64,n=120,ng=20,nzi=240,nh=360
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

    real(dp) :: x(n,2),y(n),beta(2),se(2),xtx(2,2),xty(2),det, &
        raw(n,2),t,grid(7),xzi(nzi,3),zzi(nzi,2),xh(nh,3)
    integer :: i,g,clusters(n),grpzi(nzi),grph(nh)
    type(count_restricted_wild_results) :: b,again,invalid
    type(count_bootstrap_confidence_set) :: ci,ci_again
    type(zero_inflated_results) :: zip
    type(hurdle_results) :: hurdle
    do i=1,n
        t=real(i,dp)
        g=mod(7*i+3,ng)
        clusters(i)=-300+13*g
        x(i,:)=[1.0_dp,sin(t/7.0_dp)+t/100.0_dp]
        y(i)=0.7_dp+0.8_dp*x(i,2)+0.20_dp*sin(real(g,dp)/2.0_dp)+ &
            0.24_dp*sin(t*0.93_dp)+0.15_dp*cos(t/11.0_dp)
    end do
    xtx=matmul(transpose(x),x)
    xty=matmul(transpose(x),y)
    det=xtx(1,1)*xtx(2,2)-xtx(1,2)*xtx(2,1)
    beta(1)=(xtx(2,2)*xty(1)-xtx(1,2)*xty(2))/det
    beta(2)=(xtx(1,1)*xty(2)-xtx(2,1)*xty(1))/det
    ! The original cluster covariance is independently evaluated using
    ! the closed-form Gaussian Hessian and grouped analytic scores.
    do i=1,n
        raw(i,:)=x(i,:)*(y(i)-dot_product(x(i,:),beta))
    end do
    call gaussian_cluster_se(raw,x,clusters,se)
    if (any(se<=0.0_dp)) error stop 'Gaussian original SE must be positive'
    b=count_restricted_wild_refit(beta,2,beta(2)-0.2_dp,.false.,clusters,gaussian_like, &
        n_reps=39,seed=1271,statistic='studentized',observed_se=se(2),tol=1.0e-4_dp)
    if (b%status/=0) then
        print *, trim(b%message),b%n_success,b%n_failed
        error stop 'Gaussian studentized bootstrap failed'
    end if
    if (b%statistic/='studentized') error stop 'Wrong studentized mode'
    if (.not. allocated(b%bootstrap_t) .or. .not. allocated(b%bootstrap_se)) &
        error stop 'Missing refitted bootstrap t or se'
    if (b%n_success<36) error stop 'Too many studentized refits failed'
    if (.not. all(ieee_is_finite(b%bootstrap_t))) error stop 'Nonfinite bootstrap t'
    if (any(b%bootstrap_se<=0.0_dp)) error stop 'Nonpositive refitted robust SE'
    if (maxval(abs(b%bootstrap_t-(b%bootstrap_params-(beta(2)-0.2_dp))/b%bootstrap_se))>1.0e-12_dp) &
        error stop 'Studentized t should use refitted SE'
    if (abs(b%observed_t-0.2_dp/se(2))>1.0e-10_dp) error stop 'Observed t incorrect'
    ! Independent NumPy closed-form weighted Gaussian regression reference.
    if (maxval(abs(b%bootstrap_se(:6)-[0.07820821_dp,0.04845298_dp,0.03789085_dp, &
        0.07372392_dp,0.13882348_dp,0.08943499_dp]))>4.0e-5_dp) &
        error stop 'Studentized standard errors disagree with independent NumPy reference'
    if (maxval(abs(b%bootstrap_t(:6)-[-0.60494724_dp,-0.21245865_dp,0.67543742_dp, &
        -0.55491083_dp,-1.10711101_dp,-1.26535615_dp]))>4.0e-5_dp) &
        error stop 'Studentized statistics disagree with independent NumPy reference'
    if (abs(b%pvalue-0.025_dp)>1.0e-12_dp) error stop 'Independent studentized p-value mismatch'
    again=count_restricted_wild_refit(beta,2,beta(2)-0.2_dp,.false.,clusters,gaussian_like, &
        n_reps=39,seed=1271,statistic='studentized',observed_se=se(2),tol=1.0e-4_dp)
    if (again%status/=0) error stop 'Repeat studentized fit failed'
    if (any(b%bootstrap_t/=again%bootstrap_t)) error stop 'Studentized RNG not reproducible'
    if (any(b%bootstrap_se/=again%bootstrap_se)) error stop 'Studentized SE not reproducible'
    invalid=count_restricted_wild_refit(beta,2,beta(2),.false.,clusters,gaussian_like, &
        n_reps=19,statistic='studentized')
    if (invalid%status==0) error stop 'Missing observed_se validation'

    grid=beta(2)+se(2)*[-5.0_dp,-3.0_dp,-1.0_dp,0.0_dp,1.0_dp,3.0_dp,5.0_dp]
    ci=count_invert_restricted_wild(beta,2,.false.,clusters,gaussian_like,grid, &
        n_reps=39,seed=1271,confidence_level=0.90_dp,tol=1.0e-4_dp)
    if (maxval(abs(ci%pvalues-[0.025_dp,0.025_dp,0.275_dp,1.0_dp, &
        0.35_dp,0.025_dp,0.025_dp]))>1.0e-12_dp) &
        error stop 'Inverted score tests disagree with independent NumPy reference'
    if (ci%n_failed_tests/=0) error stop 'Gaussian CI grid refits failed'
    ! Adaptive refinement reuses initial grid decisions and bisects only
    ! rejected/accepted transitions. A 0.2*SE boundary tolerance should
    ! require several additional null tests without replacing initial pvals.
    ci_again=count_invert_restricted_wild(beta,2,.false.,clusters,gaussian_like,grid, &
        n_reps=39,seed=1271,confidence_level=0.90_dp,tol=1.0e-4_dp, &
        boundary_tol=0.2_dp*se(2),max_refinements=8)
    if (ci_again%n_refinements<2 .or. ci_again%n_evaluated/=7+ci_again%n_refinements) &
        error stop 'Adaptive inversion did not evaluate inserted midpoints'
    if (ci_again%n_failed_tests/=0) error stop 'Adaptive inversion refit failed'
    if (maxval(abs(ci_again%null_grid(2:)-ci_again%null_grid(:size(ci_again%null_grid)-1)))<=0.0_dp) &
        error stop 'Adaptive grid lost ordering'
    do i=1,7
        if (.not. any(ci_again%null_grid==grid(i))) error stop 'Adaptive inversion lost initial grid point'
    end do
    if (ci_again%status==0) then
        if (.not. ci_again%resolution_met) error stop 'Adaptive boundary tolerance ignored'
        if (maxval(ci_again%lower_bracket(:,2)-ci_again%lower_bracket(:,1))>0.2_dp*se(2)) &
            error stop 'Adaptive lower boundary still too coarse'
        if (maxval(ci_again%upper_bracket(:,2)-ci_again%upper_bracket(:,1))>0.2_dp*se(2)) &
            error stop 'Adaptive upper boundary still too coarse'
    end if
    ci_again=count_invert_restricted_wild(beta,2,.false.,clusters,gaussian_like,grid, &
        n_reps=19,seed=1271,boundary_tol=-1.0_dp)
    if (ci_again%status==0) error stop 'Accepted invalid adaptive tolerance'

    if (.not. ci%accepted(4)) error stop 'MLE null must be accepted'
    if (ci%accepted(1) .or. ci%accepted(7)) error stop 'Far nulls must be rejected'
    if (ci%n_components/=1 .or. ci%status/=0) then
        print *, trim(ci%message),ci%n_components,ci%pvalues
        error stop 'Gaussian confidence interval should be bounded and connected'
    end if
    if (any(.not. ieee_is_finite(ci%lower_bracket)) .or. &
        any(.not. ieee_is_finite(ci%upper_bracket))) &
        error stop 'Gaussian confidence interval missing brackets'
    if (ci%interval_lower(1)>beta(2) .or. ci%interval_upper(1)<beta(2)) &
        error stop 'Grid confidence set should include MLE'
    ! Positive-scale dispersion analog: test exp(theta) against positive nulls.
    b=count_restricted_wild_refit(beta,2,beta(2)-0.2_dp,.true.,clusters,gaussian_like, &
        n_reps=19,seed=1271,statistic='studentized', &
        observed_se=exp(beta(2))*se(2),tol=1.0e-4_dp)
    if (b%status/=0) error stop 'Positive-parameter studentized inference failed'
    if (maxval(abs(b%bootstrap_t-(b%bootstrap_params-exp(beta(2)-0.2_dp)) / &
        b%bootstrap_se))>1.0e-12_dp) error stop 'Positive-scale t transform mismatch'
    ci_again=count_invert_restricted_wild(beta,2,.true.,clusters,gaussian_like,exp(grid), &
        n_reps=19,seed=1271,confidence_level=0.90_dp,tol=1.0e-4_dp)
    if (ci_again%n_failed_tests/=0) error stop 'Positive-scale confidence-set inversion failed'
    if (.not. ci_again%accepted(4)) error stop 'Positive-scale MLE null not accepted'
    ci_again=count_invert_restricted_wild(beta,2,.false.,clusters,gaussian_like,grid, &
        n_reps=39,seed=1271,confidence_level=0.90_dp,tol=1.0e-4_dp)
    if (any(ci%pvalues/=ci_again%pvalues)) error stop 'Grid inversion RNG differs'
    invalid=count_restricted_wild_refit(beta,2,beta(2),.false.,clusters,gaussian_like, &
        n_reps=19,statistic='studentized',observed_se=0.0_dp)
    if (invalid%status==0) error stop 'Nonpositive observed SE accepted'
    ci_again=count_invert_restricted_wild(beta,2,.false.,clusters,gaussian_like,grid([1,3,2,4,5,6,7]),n_reps=19)
    if (ci_again%status==0) error stop 'Unsorted confidence-set grid was accepted'
    ci_again=count_invert_restricted_wild(beta,2,.true.,clusters,gaussian_like, &
        [-1.0_dp,1.0_dp,2.0_dp],n_reps=19)
    if (ci_again%status==0) error stop 'Invalid dispersion grid was accepted'

    ! Exercise the public model methods, with real count-model likelihoods.
    do i=1,nzi
        t=real(i,dp)
        xzi(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        grpzi(i)=-101+137*mod(7*i+3,23)
    end do
    zzi=xzi(:,1:2)
    zip=zero_inflated_poisson_fit(real(count_zip,dp),xzi,exog_infl=zzi, &
        cov_type='cluster',groups=grpzi)
    if (zip%status/=0) error stop 'ZIP original fit failed'
    b=zip%restricted_wild_bootstrap(4,zip%params(4)+0.1_dp,n_reps=19,seed=2473, &
        statistic='studentized',tol=1.0e-4_dp,max_iter=250)
    if (b%status/=0) then
        print *, 'ZIP studentized:',trim(b%message),b%n_success
        error stop 'ZIP studentized bootstrap failed'
    end if
    ci=zip%restricted_wild_confidence_set(4,zip%params(4)+[-0.2_dp,0.0_dp,0.2_dp], &
        n_reps=19,seed=2473,tol=1.0e-4_dp,max_iter=250)
    if (ci%n_failed_tests/=0 .or. .not. ci%accepted(2)) then
        print *, ci%pvalues,ci%test_status
        error stop 'ZIP confidence-set grid failed'
    end if
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
        grph(i)=-101+137*mod(7*i+3,23)
    end do
    hurdle=hurdle_poisson_fit(real(count_hp,dp),xh,cov_type='cluster',groups=grph)
    if (hurdle%status/=0) error stop 'Hurdle original fit failed'
    ci=hurdle%restricted_wild_confidence_set(5,hurdle%params(5)+[-0.1_dp,0.0_dp,0.1_dp], &
        n_reps=19,seed=2473,tol=1.0e-4_dp,max_iter=250)
    if (ci%n_failed_tests/=0 .or. .not. ci%accepted(2)) then
        print *, ci%pvalues,ci%test_status
        error stop 'Hurdle confidence-set grid failed'
    end if
    print *, 'Studentized refit and grid-inverted count-model confidence sets passed'
contains
    subroutine gaussian_like(theta,ll,score,valid,score_obs,ll_obs)
        real(dp), intent(in) :: theta(:)       !! (2) internal Gaussian regression coefficients
        real(dp), intent(out) :: ll            !! Gaussian log likelihood (unit variance)
        real(dp), allocatable, intent(out) :: score(:) !! sample gradient
        logical, intent(out) :: valid          !! finite log likelihood and gradient
        real(dp), allocatable, optional, intent(out) :: score_obs(:,:) !! (n,2)
        real(dp), allocatable, optional, intent(out) :: ll_obs(:) !! (n)
        real(dp) :: resid(n)
        integer :: k
        resid=y-matmul(x,theta)
        ll=-0.5_dp*dot_product(resid,resid)
        score=matmul(resid,x)
        valid=all(ieee_is_finite(resid))
        if (present(score_obs)) then
            allocate(score_obs(n,2))
            do k=1,n
                score_obs(k,:)=resid(k)*x(k,:)
            end do
        end if
        if (present(ll_obs)) ll_obs=-0.5_dp*resid**2
    end subroutine gaussian_like

    subroutine gaussian_cluster_se(scores,design,groups,standard_errors)
        real(dp), intent(in) :: scores(:,:)  !! Gaussian scores at OLS solution
        real(dp), intent(in) :: design(:,:)  !! original regressor matrix
        integer, intent(in) :: groups(:)   !! arbitrary integer cluster labels
        real(dp), intent(out) :: standard_errors(2) !! CR1 standard errors
        real(dp) :: bread(2,2),meat(2,2),sg(2),var(2,2),d
        integer :: g,j,i
        bread=matmul(transpose(design),design)
        d=bread(1,1)*bread(2,2)-bread(1,2)**2
        bread=reshape([bread(2,2),-bread(2,1),-bread(1,2),bread(1,1)]/d,[2,2])
        meat=0.0_dp
        do g=0,ng-1
            sg=0.0_dp
            do i=1,n
                if (groups(i)==-300+13*g) sg=sg+scores(i,:)
            end do
            do i=1,2
                do j=1,2
                    meat(i,j)=meat(i,j)+sg(i)*sg(j)
                end do
            end do
        end do
        var=matmul(bread,matmul(meat,bread))*real(ng,dp)/real(ng-1,dp)* &
            real(n-1,dp)/real(n-2,dp)
        standard_errors=sqrt([var(1,1),var(2,2)])
    end subroutine gaussian_cluster_se
end program test_count_bootstrap_ci
