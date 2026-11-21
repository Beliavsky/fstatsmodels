! SPDX-License-Identifier: MIT
! Illustrates a q=2 restriction spanning inflation and count coefficients.
program count_joint_restrictions
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, zero_inflated_results
    use statsmodels_count_restricted, only: count_joint_wald_results, &
        count_joint_wild_results, count_joint_region_results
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
    integer :: i,groups(nzi),p
    type(zero_inflated_results) :: fit
    type(count_joint_wald_results) :: wald
    type(count_joint_wild_results) :: boot
    type(count_joint_region_results) :: region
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
    allocate(r(2,p),target(2),candidates(2,2))
    r=0.0_dp
    r(1,2)=1.0_dp
    r(2,4)=1.0_dp
    target=matmul(r,fit%params)+[0.10_dp,-0.10_dp]
    wald=fit%joint_wald_test(r,target)
    if (wald%status/=0) error stop 'Joint Wald example failed'
    boot=fit%joint_restricted_wild_bootstrap(r,target,n_reps=39,seed=2473, &
        max_iter=250,tol=1.0e-4_dp)
    if (boot%status/=0) then
        print *,trim(boot%message)
        error stop 'Joint wild bootstrap example failed'
    end if
    candidates(:,1)=matmul(r,fit%params)
    candidates(:,2)=target
    region=fit%joint_wild_confidence_region(r,candidates,n_reps=19,seed=2473, &
        max_iter=250,tol=1.0e-4_dp)
    if (region%status/=0) then
        print *,trim(region%message)
        error stop 'Joint wild confidence region example failed'
    end if
    print '(a,i0)', 'Number of restrictions: ',wald%n_restrictions
    print '(a,f12.6)', 'Joint Wald statistic: ',wald%wald
    print '(a,f12.6)', 'Cluster approximate F p-value: ',wald%pvalue
    print '(a,f12.6)', 'Nonlinear wild bootstrap p-value: ',boot%pvalue
    print '(a,i0,a,i0)', 'Successful bootstrap draws: ',boot%n_success,'/',boot%n_reps
    print '(a,*(f12.6))', 'Candidate null 1 (fitted): ',candidates(:,1)
    print '(a,*(f12.6))', 'Candidate null 2 (shifted): ',candidates(:,2)
    print '(a,*(f12.6))', 'Region membership p-values: ',region%pvalues
    print '(a,*(l4))', 'Accepted nulls (95%): ',region%accepted
end program count_joint_restrictions
