! SPDX-License-Identifier: MIT
program test_bayes_mi
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
    use statsmodels_bayes_mi, only : bayes_gauss_mi, bayes_gauss_initialize, &
        bayes_gauss_conditional_results, bayes_gauss_fit
    use statsmodels_mice, only : mice_pooled_results
    implicit none
    integer, parameter :: dp = real64
    type(bayes_gauss_mi) :: imp, imp2
    type(bayes_gauss_conditional_results) :: rc
    type(mice_pooled_results) :: pooled, pooled2
    integer :: un,ncase,c,n,p,df,i,q,row,all_cases,iter
    integer, allocatable :: miss_cols(:)
    real(dp) :: prior_df, maxerr, nan, sample_cov(2,2), theoretical_cov(2,2), a(2,2)
    real(dp), allocatable :: x(:,:), mp(:,:), cp(:,:), cov(:,:), initial_mean(:), mu(:), &
        zn(:,:), zm(:), zc(:,:), expected_data(:,:), post_mean(:),post_cov(:,:), &
        expected_mean(:),expected_cov(:,:), cond_mean(:),cond_cov(:,:)
    real(dp) :: sample_data(140,3)
    real(dp), allocatable :: xbad(:,:)

    maxerr=0.0_dp
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    open(newunit=un,file='test/fixtures/bayes_mi_reference.txt',status='old',action='read')
    read(un,*) ncase
    all_cases=0
    do c=1,ncase
        read(un,*) n,p,df,prior_df
        allocate(x(n,p),mp(p,p),cp(p,p),cov(p,p),initial_mean(p),mu(p), &
            zn(n,p),zm(p),zc(df,p),expected_data(n,p),post_mean(p), &
            post_cov(p,p),expected_mean(p),expected_cov(p,p))
        do i=1,n
            read(un,*) x(i,:)
        end do
        read(un,*) initial_mean
        read(un,*) mu
        do i=1,p
            read(un,*) cov(i,:)
        end do
        do i=1,p
            read(un,*) mp(i,:)
        end do
        do i=1,p
            read(un,*) cp(i,:)
        end do
        do i=1,n
            read(un,*) zn(i,:)
        end do
        read(un,*) zm
        do i=1,df
            read(un,*) zc(i,:)
        end do
        do i=1,n
            read(un,*) expected_data(i,:)
        end do
        read(un,*) post_mean
        do i=1,p
            read(un,*) post_cov(i,:)
        end do
        read(un,*) expected_mean
        do i=1,p
            read(un,*) expected_cov(i,:)
        end do
        read(un,*) row,q
        allocate(miss_cols(q),cond_mean(q),cond_cov(q,q))
        if (q > 0) then
            read(un,*) miss_cols
            read(un,*) cond_mean
            do i=1,q
                read(un,*) cond_cov(i,:)
            end do
        end if

        imp=bayes_gauss_initialize(x,seed=case_seed(c),mean_prior=mp,cov_prior=cp,cov_prior_df=prior_df)
        call check(imp%status==0,'initialize '//trim(imp%message),c)
        call comp(imp%mean,initial_mean,2.0e-13_dp,'initial mean',c,maxerr)
        call check(all(imp%mask .eqv. ieee_nan_mask(x)),'original missing mask',c)
        imp%mean=mu
        imp%cov=cov
        rc=imp%conditional(row)
        call check(rc%status==0,'conditional '//trim(rc%message),c)
        call check(size(rc%mean)==q,'conditional shape',c)
        call check(all(rc%missing_columns==miss_cols),'conditional column indices',c)
        call comp(rc%mean,cond_mean,2.0e-12_dp,'conditional mean',c,maxerr)
        call comp2(rc%cov,cond_cov,2.0e-12_dp,'conditional covariance',c,maxerr)

        call imp%update_data(zn)
        call check(imp%status==0,'update data '//trim(imp%message),c)
        call comp2(imp%data,expected_data,5.0e-12_dp,'missing data Gibbs draw',c,maxerr)
        rc=imp%mean_posterior()
        call check(rc%status==0,'posterior '//trim(rc%message),c)
        call comp(rc%mean,post_mean,3.0e-12_dp,'mean posterior mean',c,maxerr)
        call comp2(rc%cov,post_cov,3.0e-12_dp,'mean posterior covariance',c,maxerr)
        call imp%update_mean(zm)
        call check(imp%status==0,'update mean '//trim(imp%message),c)
        call comp(imp%mean,expected_mean,5.0e-12_dp,'mean Gibbs draw',c,maxerr)
        call imp%update_cov(zc)
        call check(imp%status==0,'update covariance '//trim(imp%message),c)
        call comp2(imp%cov,expected_cov,2.0e-10_dp,'covariance Gibbs draw',c,maxerr)
        call check(imp%sweeps==0,'manual partial updates do not increment full-sweep count',c)
        all_cases=all_cases+1
        deallocate(x,mp,cp,cov,initial_mean,mu,zn,zm,zc,expected_data, &
            post_mean,post_cov,expected_mean,expected_cov,miss_cols,cond_mean,cond_cov)
    end do
    close(un)
    print '(a,i0,a,es11.3)','BayesGaussMI actual statsmodels Gibbs cases: ',all_cases, &
        ' passed, maximum normalized difference ',maxerr

    ! Stochastic smoke checks: deterministic seed, immutable observed cells,
    ! proper covariance draws, and multiple-imputation OLS pooling.
    do i=1,size(sample_data,1)
        sample_data(i,1) = 2.0_dp+0.015_dp*i+0.8_dp*sin(0.74_dp*i)
        sample_data(i,2) = cos(0.21_dp*i)+0.004_dp*i
        sample_data(i,3) = 0.4_dp+0.25_dp*sample_data(i,1)+0.6_dp*sample_data(i,2)+0.12_dp*cos(i*0.4_dp)
    end do
    do i=1,size(sample_data,1)
        if (mod(i,7)==0) sample_data(i,1)=nan
        if (mod(i,9)==0) sample_data(i,2)=nan
        if (mod(i,11)==0) sample_data(i,3)=nan
    end do
    imp=bayes_gauss_initialize(sample_data,seed=431)
    imp2=bayes_gauss_initialize(sample_data,seed=431)
    call check(imp%status==0,'stochastic initialization',0)
    call imp%update_all(8)
    call imp2%update_all(8)
    call check(imp%status==0 .and. imp2%status==0,'stochastic sweeps',0)
    call comp2(imp%data,imp2%data,0.0_dp,'same-seed complete data',0,maxerr)
    call comp(imp%mean,imp2%mean,0.0_dp,'same-seed mean',0,maxerr)
    call comp2(imp%cov,imp2%cov,0.0_dp,'same-seed covariance',0,maxerr)
    call check(imp%sweeps==8,'Gibbs sweep count',0)
    call check(all(ieee_is_finite(imp%data)),'all entries completed',0)
    call check(maxval(abs(pack(imp%data,.not. imp%mask)-pack(sample_data,.not. imp%mask)))<epsilon(1.0_dp), &
        'observed cells unchanged',0)
    call check(maxval(abs(imp%cov-transpose(imp%cov)))<1.0e-13_dp,'covariance symmetry',0)
    pooled=bayes_gauss_fit(imp,response=3,predictors=[1,2],n_burnin=5,n_imputations=8,n_skip=2)
    pooled2=bayes_gauss_fit(imp2,response=3,predictors=[1,2],n_burnin=5,n_imputations=8,n_skip=2)
    call check(pooled%status==0,'Rubin multiple imputation '//trim(pooled%message),0)
    call check(pooled2%status==0,'Rubin repeated multiple imputation',0)
    call comp(pooled%params,pooled2%params,0.0_dp,'repeatable pooled coefficients',0,maxerr)
    call comp2(pooled%covariance,pooled2%covariance,0.0_dp,'repeatable pooled covariance',0,maxerr)
    call check(pooled%n_imputations==8,'pooled draw count',0)
    call check(all(ieee_is_finite(pooled%std_errors)),'finite pooled standard errors',0)
    call check(all(pooled%std_errors>0.0_dp),'positive pooled standard errors',0)
    call check(imp%sweeps==8+5+8*3,'burnin + pooled iterations',0)

    ! Negative tests: invalid priors, invalid missingness, invalid dimensions.
    allocate(xbad(20,2))
    xbad=1.0_dp
    xbad(:,1)=nan
    imp=bayes_gauss_initialize(xbad)
    call check(imp%status/=0,'reject all-missing columns',0)
    xbad(:,1)=1.0_dp
    xbad(1,2)=ieee_value(0.0_dp,ieee_positive_inf)
    imp=bayes_gauss_initialize(xbad)
    call check(imp%status/=0,'reject infinite input',0)
    xbad(1,2)=3.0_dp
    imp=bayes_gauss_initialize(xbad,mean_prior=reshape([1.0_dp,2.0_dp,2.0_dp,1.0_dp],[2,2]))
    call check(imp%status/=0,'reject non-SPD mean prior',0)
    imp=bayes_gauss_initialize(xbad,cov_prior=reshape([1.0_dp,2.0_dp,2.0_dp,1.0_dp],[2,2]))
    call check(imp%status/=0,'reject non-SPD covariance prior',0)
    imp=bayes_gauss_initialize(xbad,cov_prior_df=-0.5_dp)
    call check(imp%status/=0,'reject negative df',0)
    imp=bayes_gauss_initialize(xbad,seed=1)
    rc=imp%mean_posterior()
    call check(rc%status==0,'complete-data posterior is allowed',0)
    call imp%update_all(-1)
    call check(imp%status/=0,'reject negative sweep count',0)

    ! Inverse-Wishart Monte Carlo moment check: E[Sigma|mu,X] = A/(df-p-1).
    ! This also exercises repeated sampling without supplied normal arrays.
    imp=bayes_gauss_initialize(sample_data(1:40,1:2),seed=927)
    ! A fully observed dataset is needed for covariance-only Gibbs draws.
    if (any(imp%mask)) call imp%update_data()
    call check(imp%status==0,'inverse-Wishart moment setup',0)
    imp%mean=[0.1_dp,-0.2_dp]
    a=matmul(transpose(imp%data-spread(imp%mean,1,size(imp%data,1))), &
        imp%data-spread(imp%mean,1,size(imp%data,1)))+imp%cov_prior
    theoretical_cov=a/real(ceiling(real(size(imp%data,1),dp)+imp%cov_prior_df)-2-1,dp)
    sample_cov=0.0_dp
    do iter=1,3000
        call imp%update_cov()
        call check(imp%status==0,'inverse-Wishart Monte Carlo update',iter)
        sample_cov=sample_cov+imp%cov
    end do
    sample_cov=sample_cov/3000.0_dp
    call check(maxval(abs(sample_cov-theoretical_cov)/(1.0_dp+abs(theoretical_cov)))<0.055_dp, &
        'inverse-Wishart posterior expectation (Monte Carlo)',0)
    print *, 'BayesGaussMI inverse-Wishart sampling moments PASSED'
    print *, 'BayesGaussMI reproducibility, pooling, and validation PASSED'

contains
    integer function case_seed(k) result(s)
        integer, intent(in) :: k
        s=17+k
    end function

    function ieee_nan_mask(y) result(mask)
        use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
        real(dp),intent(in) :: y(:,:)
        logical,allocatable :: mask(:,:)
        mask=ieee_is_nan(y)
    end function

    subroutine check(ok,what,case_number)
        logical,intent(in) :: ok
        character(len=*),intent(in) :: what
        integer,intent(in) :: case_number
        if (.not. ok) then
            print *, 'FAILED ',trim(what),' case ',case_number
            error stop 1
        end if
    end subroutine

    subroutine comp(a,b,tol,label,case_number,err)
        real(dp),intent(in) :: a(:),b(:),tol
        character(len=*),intent(in) :: label
        integer,intent(in) :: case_number
        real(dp),intent(inout) :: err
        real(dp) :: d
        call check(size(a)==size(b),trim(label)//' shape',case_number)
        if (size(a)==0) return
        d=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (.not. ieee_is_finite(d)) d=huge(d)
        err=max(err,d)
        if (d>tol) then
            print *, 'expected ',b
            print *, 'actual   ',a
        end if
        call check(d<=tol,label,case_number)
    end subroutine

    subroutine comp2(a,b,tol,label,case_number,err)
        real(dp),intent(in) :: a(:,:),b(:,:),tol
        character(len=*),intent(in) :: label
        integer,intent(in) :: case_number
        real(dp),intent(inout) :: err
        real(dp) :: d
        call check(all(shape(a)==shape(b)),trim(label)//' shape',case_number)
        if (size(a)==0) return
        d=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (.not. ieee_is_finite(d)) d=huge(d)
        err=max(err,d)
        if (d>tol) then
            print *, 'expected ',b
            print *, 'actual ',a
        end if
        call check(d<=tol,label,case_number)
    end subroutine
end program test_bayes_mi
