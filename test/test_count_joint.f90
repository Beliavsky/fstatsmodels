! SPDX-License-Identifier: MIT
! Joint linear restrictions for ZIP, ZINB, hurdle Poisson and hurdle NB2.
program test_count_joint
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_zero_inflated, only: zero_inflated_poisson_fit, &
        zero_inflated_negative_binomial_fit, zero_inflated_results
    use statsmodels_hurdle, only: hurdle_poisson_fit, hurdle_negative_binomial_fit, hurdle_results
    use statsmodels_count_restricted, only: count_joint_wald_results, count_joint_wild_results, &
        count_joint_region_results, count_joint_wald_test, count_restricted_wild_results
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
    integer, parameter :: count_hnb(nh)=[ &
        0, 1, 0, 5, 2, 0, 3, 6, 0, 0, 0, 1, 0, 2, 1, &
        0, 0, 3, 0, 1, 2, 2, 0, 1, 0, 14, 10, 0, 0, 10, &
        2, 2, 0, 9, 6, 5, 3, 0, 10, 0, 7, 0, 0, 8, 3, &
        0, 0, 8, 2, 8, 5, 0, 5, 10, 3, 0, 1, 6, 13, 5, &
        2, 1, 16, 7, 1, 3, 2, 0, 1, 5, 2, 0, 3, 2, 3, &
        0, 1, 0, 3, 0, 0, 2, 1, 0, 4, 0, 3, 0, 4, 1, &
        1, 0, 2, 2, 0, 0, 0, 0, 0, 2, 0, 0, 7, 2, 0, &
        0, 0, 0, 5, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, &
        0, 4, 1, 2, 0, 0, 0, 2, 0, 0, 0, 2, 0, 8, 0, &
        0, 1, 0, 1, 0, 1, 0, 0, 1, 3, 8, 3, 0, 1, 6, &
        0, 0, 3, 1, 12, 5, 0, 4, 4, 1, 2, 3, 3, 4, 1, &
        2, 3, 5, 7, 4, 0, 6, 1, 8, 1, 2, 5, 10, 9, 13, &
        0, 1, 2, 40, 2, 7, 4, 7, 5, 1, 11, 11, 7, 2, 2, &
        0, 0, 2, 1, 9, 4, 1, 8, 2, 13, 2, 4, 3, 1, 16, &
        0, 0, 0, 0, 4, 0, 1, 0, 1, 3, 1, 2, 1, 0, 3, &
        1, 1, 2, 0, 0, 0, 2, 1, 0, 0, 0, 0, 2, 0, 0, &
        0, 1, 0, 1, 2, 3, 0, 0, 0, 5, 2, 2, 0, 0, 0, &
        1, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 6, 0, 2, &
        1, 1, 4, 1, 4, 0, 3, 3, 2, 2, 0, 1, 3, 0, 2, &
        4, 1, 2, 3, 3, 2, 8, 5, 0, 1, 0, 6, 3, 8, 2, &
        4, 10, 32, 2, 0, 0, 5, 20, 4, 9, 0, 10, 5, 14, 2, &
        0, 10, 3, 1, 19, 1, 4, 0, 6, 0, 11, 1, 1, 3, 4, &
        0, 1, 13, 2, 1, 0, 4, 2, 9, 1, 11, 11, 0, 0, 16, &
        0, 0, 1, 1, 1, 1, 4, 1, 0, 2, 2, 1, 1, 2, 0 &
        ]
    real(dp) :: xzi(nzi,3), zzi(nzi,2), xh(nh,3), zh(nh,2), t
    real(dp), allocatable :: r(:,:), target(:), one(:,:), candidates(:,:), cov(:,:)
    real(dp) :: reference, a, b, c, determinant
    integer :: i,grpzi(nzi),grph(nh),p
    type(zero_inflated_results) :: zip,zinb
    type(hurdle_results) :: hp,hnb
    type(count_joint_wald_results) :: w,w0
    type(count_joint_wild_results) :: joint,repeat_test,bad,studentized_check
    type(count_joint_region_results) :: region
    type(count_restricted_wild_results) :: scalar
    ! Independent NumPy/SciPy reference for a non-coordinate q=2 contrast.
    block
        real(dp) :: beta(3),vc(3,3),rtest(2,3)
        beta=[1.0_dp,0.5_dp,-0.4_dp]
        vc=reshape([0.09_dp,0.012_dp,-0.006_dp, &
            0.012_dp,0.16_dp,0.02_dp,-0.006_dp,0.02_dp,0.04_dp],[3,3])
        rtest=reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp,1.0_dp,-2.0_dp],[2,3])
        w=count_joint_wald_test(beta,vc,rtest,[0.0_dp,0.0_dp],22)
        if (w%status/=0) error stop 'Reference 2D Wald failed'
        if (abs(w%wald-12.6546773238602732_dp)>1.0e-10_dp) error stop 'NumPy joint Wald mismatch'
        if (abs(w%pvalue_chisq-0.0017867826798385_dp)>1.0e-12_dp) &
            error stop 'SciPy chi-square mismatch'
        if (abs(w%pvalue-0.0067494601197150_dp)>1.0e-12_dp) &
            error stop 'SciPy clustered F mismatch'
    end block
    do i=1,nzi
        t=real(i,dp)
        xzi(i,:)=[1.0_dp,sin(t/17.0_dp)+t/270.0_dp,cos(t/13.0_dp)+t/360.0_dp]
        grpzi(i)=-101+137*mod(7*i+3,23)
    end do
    zzi=xzi(:,1:2)
    do i=1,nh
        t=real(i,dp)
        xh(i,:)=[1.0_dp,sin(t/23.0_dp)+t/750.0_dp,cos(t/19.0_dp)-t/800.0_dp]
        grph(i)=-101+137*mod(7*i+3,23)
    end do
    zh=xh(:,1:2)
    zip=zero_inflated_poisson_fit(real(count_zip,dp),xzi,exog_infl=zzi, &
        cov_type='cluster',groups=grpzi)
    if (zip%status/=0) error stop 'ZIP fit failed'
    p=size(zip%params)
    allocate(r(2,p),target(2),one(1,p),candidates(2,2))
    r=0.0_dp
    r(1,2)=1.0_dp
    r(1,4)=0.35_dp
    r(2,4)=1.0_dp
    target=matmul(r,zip%params)
    w0=zip%joint_wald_test(r,target)
    if (w0%status/=0 .or. abs(w0%wald)>1.0e-11_dp) error stop 'Wald fitted null'
    w=zip%joint_wald_test(r,target+[0.10_dp,-0.20_dp])
    if (w%status/=0) error stop 'Joint Wald nonzero null'
    cov=matmul(matmul(r,zip%cov_params),transpose(r))
    a=cov(1,1)
    b=cov(1,2)
    c=cov(2,2)
    determinant=a*c-b*b
    reference=(c*0.10_dp**2+2.0_dp*b*0.10_dp*0.20_dp+a*0.20_dp**2)/determinant
    if (abs(w%wald-reference)>5.0e-10_dp) error stop 'Independent two-dimensional Wald reference'
    if (w%denominator_df/=22 .or. w%pvalue>=w0%pvalue .or. w%pvalue<=0.0_dp) &
        error stop 'Cluster F reference calculation'
    w=zip%joint_wald_test(r,[target(1)])
    if (w%status==0) error stop 'Bad null dimensions not rejected'
    ! Use SPREAD to make exactly duplicate restriction rows.
    w=zip%joint_wald_test(spread(r(1,:),1,2),[target(1),target(1)])
    if (w%status==0) error stop 'Dependent restrictions not rejected'
    joint=zip%joint_restricted_wild_bootstrap(r,target, &
        n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    if (joint%status/=0) then
        print *, trim(joint%message)
        error stop 'Joint ZIP bootstrap failed'
    end if
    if (maxval(abs(matmul(r,joint%restricted_params)-target))>1.0e-9_dp) &
        error stop 'Constrained solution does not satisfy both restrictions'
    if (abs(joint%restricted_llf-zip%llf)>1.0e-3_dp) error stop 'Null at original fit gave wrong likelihood'
    if (joint%pvalue/=1.0_dp .or. joint%n_success+joint%n_failed/=19) &
        error stop 'ZIP joint bootstrap accounting'
    repeat_test=zip%joint_restricted_wild_bootstrap(r,target, &
        n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    if (repeat_test%status/=0 .or. repeat_test%pvalue/=joint%pvalue) &
        error stop 'Joint bootstrap not deterministic'
    if (any(joint%bootstrap_wald/=repeat_test%bootstrap_wald)) error stop 'Joint bootstrap draws changed'
    one=0.0_dp
    one(1,4)=1.0_dp
    joint=zip%joint_restricted_wild_bootstrap(one,[zip%params(4)+0.1_dp], &
        n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    scalar=zip%restricted_wild_bootstrap(4,null_value=zip%params(4)+0.1_dp, &
        statistic='coefficient',n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    if (joint%status/=0 .or. scalar%status/=0) error stop 'Scalar comparison test failed'
    if (joint%pvalue/=scalar%pvalue) error stop 'Joint q=1 vs scalar coefficient pvalue mismatch'
    candidates(:,1)=target
    candidates(:,2)=target+[0.1_dp,-0.1_dp]
    region=zip%joint_wild_confidence_region(r,candidates, &
        n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    if (region%status/=0) then
        print *, trim(region%message), region%test_status
        error stop 'Joint region ZIP validation'
    end if
    if (.not.region%accepted(1) .or. .not.all(ieee_is_finite(region%pvalues))) &
        error stop 'Joint region membership incorrect'
    if (any(region%targets/=candidates)) error stop 'Joint region grid transposed'
    print *, 'ZIP joint Wald, restricted bootstrap, region PASS, W=',w0%wald
    zinb=zero_inflated_negative_binomial_fit(real(count_zinb,dp),xzi,exog_infl=zzi, &
        cov_type='cluster',groups=grpzi)
    if (zinb%status/=0) error stop 'ZINB fit failed'
    deallocate(r,one,target)
    p=size(zinb%params)
    allocate(r(2,p),target(2),one(1,p))
    r=0.0_dp
    r(1,2)=1.0_dp
    r(2,4)=1.0_dp
    target=matmul(r,zinb%params)
    w0=zinb%joint_wald_test(r,target)
    if (w0%status/=0 .or. w0%wald>1.0e-9_dp) error stop 'ZINB joint Wald'
    one=0.0_dp
    one(1,p)=1.0_dp
    w=zinb%joint_wald_test(one,[zinb%alpha*1.2_dp])
    if (w%status/=0 .or. w%wald<=0.0_dp) error stop 'Wald NB2 alpha on reported scale'
    bad=zinb%joint_restricted_wild_bootstrap(one,[zinb%alpha],n_reps=19)
    if (bad%status==0) error stop 'Bootstrap nonlinear alpha restriction mistakenly accepted'
    joint=zinb%joint_restricted_wild_bootstrap(r,target, &
        n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    if (joint%status/=0) then
        print *, trim(joint%message)
        error stop 'ZINB joint bootstrap failed'
    end if
    if (abs(joint%restricted_llf-zinb%llf)>1.0e-3_dp) error stop 'ZINB null fit mismatch'
    if (abs(joint%restricted_params(p)-zinb%alpha)>1.0e-2_dp) error stop 'ZINB alpha returned wrong scale'
    studentized_check=zinb%joint_restricted_wild_bootstrap(r,target, &
        statistic='studentized',n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    if (studentized_check%status/=0) then
        print *, 'Studentized ZINB: ',trim(studentized_check%message), &
            studentized_check%n_success,studentized_check%n_failed
        error stop 'ZINB joint studentized bootstrap failed'
    end if
    if (.not.all(ieee_is_finite(studentized_check%bootstrap_wald)) .or. &
        any(studentized_check%bootstrap_wald<0.0_dp)) &
        error stop 'ZINB joint studentized Wald statistic invalid'
    print *, 'ZINB joint test PASS'
    hp=hurdle_poisson_fit(real(count_hp,dp),xh,exog_zero=zh, &
        cov_type='cluster',groups=grph)
    if (hp%status/=0) error stop 'Hurdle Poisson fit failed'
    deallocate(r,target)
    p=size(hp%params)
    allocate(r(2,p),target(2))
    r=0.0_dp
    r(1,2)=1.0_dp
    r(2,hp%n_zero+2)=1.0_dp
    target=matmul(r,hp%params)
    joint=hp%joint_restricted_wild_bootstrap(r,target, &
        n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    if (joint%status/=0) then
        print *,trim(joint%message)
        error stop 'Hurdle Poisson joint bootstrap failed'
    end if
    if (abs(joint%restricted_llf-hp%llf)>1.0e-3_dp) error stop 'Hurdle Poisson constrained LL mismatch'
    studentized_check=hp%joint_restricted_wild_bootstrap(r,target, &
        statistic='studentized',n_reps=19,seed=2473,max_iter=250,tol=1.0e-4_dp)
    if (studentized_check%status/=0) then
        print *, 'Studentized Hurdle Poisson: ',trim(studentized_check%message), &
            studentized_check%n_success,studentized_check%n_failed
        error stop 'Hurdle Poisson joint studentized bootstrap failed'
    end if
    if (.not.all(ieee_is_finite(studentized_check%bootstrap_wald)) .or. &
        any(studentized_check%bootstrap_wald<0.0_dp)) &
        error stop 'Hurdle Poisson joint studentized Wald statistic invalid'
    print *, 'Hurdle Poisson joint test PASS'
    hnb=hurdle_negative_binomial_fit(real(count_hnb,dp),xh,exog_zero=zh, &
        cov_type='cluster',groups=grph)
    if (hnb%status/=0) then
        print *,trim(hnb%message)
        error stop 'Hurdle NB2 model failed'
    end if
    deallocate(r,target,one)
    p=size(hnb%params)
    allocate(r(2,p),target(2),one(1,p))
    r=0.0_dp
    r(1,2)=1.0_dp
    r(2,hnb%n_zero+2)=1.0_dp
    target=matmul(r,hnb%params)
    w=hnb%joint_wald_test(r,target)
    if (w%status/=0 .or. w%wald>1.0e-9_dp) error stop 'NB2 joint Wald'
    one=0.0_dp
    one(1,p)=1.0_dp
    w=hnb%joint_wald_test(one,[hnb%alpha*1.1_dp])
    if (w%status/=0) error stop 'Hurdle alpha Wald'
    bad=hnb%joint_restricted_wild_bootstrap(one,[hnb%alpha],n_reps=19)
    if (bad%status==0) error stop 'Hurdle alpha nonlinear restriction accepted'
    joint=hnb%joint_restricted_wild_bootstrap(r,target, &
        n_reps=19,seed=2473,max_iter=250,tol=2.0e-4_dp)
    if (joint%status/=0) then
        print *, trim(joint%message)
        error stop 'NB2 joint bootstrap failed'
    end if
    if (abs(joint%restricted_llf-hnb%llf)>5.0e-3_dp) error stop 'NB2 constrained LL mismatch'
    studentized_check=hnb%joint_restricted_wild_bootstrap(r,target, &
        statistic='studentized',n_reps=19,seed=2473,max_iter=250,tol=2.0e-4_dp)
    if (studentized_check%status/=0) then
        print *, 'Studentized Hurdle NB2: ',trim(studentized_check%message), &
            studentized_check%n_success,studentized_check%n_failed
        error stop 'Hurdle NB2 joint studentized bootstrap failed'
    end if
    if (.not.all(ieee_is_finite(studentized_check%bootstrap_wald)) .or. &
        any(studentized_check%bootstrap_wald<0.0_dp)) &
        error stop 'Hurdle NB2 joint studentized Wald statistic invalid'
    print *, 'Hurdle NB2 joint test PASS'
    print *, 'ALL joint count regression tests PASS'
end program test_count_joint
