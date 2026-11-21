! SPDX-License-Identifier: MIT
! Python statsmodels 0.14.6 / SciPy numerical reference comparisons.
program test_copula
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels_copula, only : copula_model, copula_fit_results, gaussian_copula, &
        student_t_copula, clayton_copula, frank_copula, gumbel_copula, &
        copula_fit_tau, copula_fit_mle, copula_sample_tau
    implicit none
    integer, parameter :: dp=real64
    type(copula_model) :: model, bad
    type(copula_fit_results) :: fit
    real(dp), allocatable :: data(:,:),corr(:,:),u(:),rvs(:,:),rvs2(:,:)
    real(dp) :: theta,df,tau,low,high,obs(2),expected_logpdf,expected_cdf, &
        expected_cond,expected_inv,ref_logpdf,ref_ll,tol,got, &
        max_pdf_error,max_cdf_error,max_cond_error,max_mle_error,zero_corr(2,2)
    character(len=80) :: label
    character(len=20) :: family
    integer :: file,ios,ncase,nmult,nfit,i,k,n,icase,failed
    failed=0
    max_pdf_error=0.0_dp
    max_cdf_error=0.0_dp
    max_cond_error=0.0_dp
    max_mle_error=0.0_dp
    open(newunit=file,file='test/data/copula_reference.txt',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open test/data/copula_reference.txt; run from project root'
    read(file,*) ncase
    do icase=1,ncase
        read(file,*) label,family,theta,df
        read(file,*) tau,low,high
        read(file,*) n
        model=make_model(family,theta,df)
        if (model%status/=0) then
            print *, 'Initialization failure: ',trim(label),trim(model%message)
            failed=failed+1
            error stop 'Cannot initialize fixed copula'
        end if
        call check(model%tau(),tau,4.0e-8_dp,label//' tau',failed)
        call check_vector(model%tail_dependence(),[low,high],1.0e-7_dp,label//' tails',failed)
        do i=1,n
            read(file,*) obs,expected_logpdf,expected_cdf,expected_cond,expected_inv
            got=model%logpdf(obs)
            max_pdf_error=max(max_pdf_error,abs(got-expected_logpdf))
            call check(got,expected_logpdf,5.0e-7_dp,label//' logpdf',failed)
            got=model%cdf(obs)
            max_cdf_error=max(max_cdf_error,abs(got-expected_cdf))
            tol=2.0e-7_dp
            if (family=='student_t') tol=3.0e-5_dp
            call check(got,expected_cdf,tol,label//' CDF',failed)
            got=model%conditional_cdf(obs(2),obs(1))
            max_cond_error=max(max_cond_error,abs(got-expected_cond))
            call check(got,expected_cond,2.0e-7_dp,label//' conditional CDF',failed)
            got=model%conditional_ppf(0.37_dp,obs(1))
            call check(got,expected_inv,2.0e-7_dp,label//' conditional quantile',failed)
            call check(model%conditional_cdf(got,obs(1)),0.37_dp,2.0e-7_dp, &
                label//' inverse consistency',failed)
            call check(model%pdf(obs),exp(expected_logpdf),5.0e-7_dp,label//' pdf',failed)
        end do
    end do
    read(file,*) nmult
    do icase=1,nmult
        read(file,*) label,family,df,k,n
        allocate(corr(k,k),u(k))
        do i=1,k
            read(file,*) corr(i,:)
        end do
        if (family=='gaussian') then
            model=gaussian_copula(corr)
        else
            model=student_t_copula(corr,df)
        end if
        if (model%status/=0) error stop 'Multivariate initialization failed'
        if (model%k_dim/=k) error stop 'Incorrect copula dimension'
        do i=1,n
            read(file,*) u,ref_logpdf
            got=model%logpdf(u)
            max_pdf_error=max(max_pdf_error,abs(got-ref_logpdf))
            call check(got,ref_logpdf,5.0e-7_dp,label//' multivariate logpdf',failed)
        end do
        if (.not.ieee_is_nan(model%cdf(u))) then
            print *, 'CDF for multivariate elliptical must report unsupported: ',trim(label)
            failed=failed+1
        end if
        deallocate(corr,u)
    end do
    read(file,*) nfit
    do icase=1,nfit
        read(file,*) label,family,df,n
        allocate(data(n,2))
        do i=1,n
            read(file,*) data(i,:)
        end do
        read(file,*) theta,ref_ll
        fit=copula_fit_mle(data,family,df)
        if (fit%status/=0) then
            print *, 'MLE failure: ',trim(label),trim(fit%message)
            failed=failed+1
        else
            got=fit%loglik
            max_mle_error=max(max_mle_error,abs(got-ref_ll))
            call check(got,ref_ll,2.0e-3_dp,label//' MLE likelihood',failed)
            if (family=='gaussian' .or. family=='student_t') then
                call check(fit%model%rho,theta,1.0e-3_dp,label//' MLE rho',failed)
            else
                call check(fit%model%theta,theta,2.0e-2_dp,label//' MLE theta',failed)
            end if
            fit=copula_fit_tau(data,family,df)
            if (fit%status/=0) then
                if (family/='gumbel' .or. copula_sample_tau(data)>=0.0_dp) then
                    print *, 'Tau fit failure: ',trim(label)
                    failed=failed+1
                end if
            else
                call check(fit%model%tau(),fit%sample_tau,1.0e-6_dp,label//' tau inversion',failed)
            end if
        end if
        deallocate(data)
    end do
    close(file)
    ! Correlation-matrix validation must reject non-PD and nonsymmetric matrices.
    zero_corr=reshape([1.0_dp,1.4_dp,1.4_dp,1.0_dp],[2,2])
    bad=gaussian_copula(zero_corr)
    if (bad%status==0) error stop 'Not rejecting nonpositive-definite correlation'
    zero_corr=reshape([1.0_dp,0.1_dp,0.2_dp,1.0_dp],[2,2])
    bad=student_t_copula(zero_corr,4.0_dp)
    if (bad%status==0) error stop 'Not rejecting nonsymmetric correlation'
    bad=student_t_copula(0.1_dp,-2.0_dp)
    if (bad%status==0) error stop 'Not rejecting negative df'
    bad=clayton_copula(-1.0_dp)
    if (bad%status==0) error stop 'Not rejecting invalid Clayton theta'
    bad=gumbel_copula(0.9_dp)
    if (bad%status==0) error stop 'Not rejecting invalid Gumbel theta'
    model=clayton_copula(-0.7_dp)
    call check(model%cdf([0.02_dp,0.03_dp]),0.0_dp,1.0e-12_dp,'Clayton negative support',failed)
    if (model%logpdf([0.02_dp,0.03_dp])>-1.0e20_dp) error stop 'Clayton density outside support'
    ! The rank-based estimator should match SciPy kendalltau's tau-b on ties.
    call check(copula_sample_tau(reshape([0.1_dp,0.1_dp,0.4_dp,0.8_dp, &
        0.3_dp,0.5_dp,0.5_dp,0.8_dp],[4,2])), &
        0.8_dp,1.0e-13_dp,'Kendall tau-b with ties',failed)
    model=gaussian_copula(0.6_dp)
    rvs=model%rvs(1300,seed=55491)
    rvs2=model%rvs(1300,seed=55491)
    if (maxval(abs(rvs-rvs2))>0.0_dp) error stop 'Simulation seed not reproducible'
    if (any(rvs<=0.0_dp) .or. any(rvs>=1.0_dp)) error stop 'Simulated uniforms outside open cube'
    if (abs(sum(rvs(:,1))/1300.0_dp-0.5_dp)>0.035_dp) error stop 'Simulated uniform margin fails'
    if (abs(sum(rvs(:,2))/1300.0_dp-0.5_dp)>0.035_dp) error stop 'Second uniform margin fails'
    model=student_t_copula(0.65_dp,5.5_dp)
    rvs=model%rvs(260,seed=1234)
    if (.not.all(ieee_is_finite(rvs))) error stop 'Student-t simulation is nonfinite'
    if (any(rvs<=0.0_dp) .or. any(rvs>=1.0_dp)) error stop 'Student-t simulation outside open cube'
    model=frank_copula(-3.5_dp)
    rvs=model%rvs(300,seed=339)
    if (.not.all(ieee_is_finite(rvs))) error stop 'Frank simulation is nonfinite'
    if (any(rvs<=0.0_dp) .or. any(rvs>=1.0_dp)) error stop 'Frank simulation outside open cube'
    call check(copula_sample_tau(rvs),model%tau(),0.12_dp,'Frank sampled Kendall tau',failed)
    model=clayton_copula(-0.6_dp)
    rvs=model%rvs(500,seed=834)
    if (any(rvs<=0.0_dp) .or. any(rvs>=1.0_dp)) error stop 'Clayton simulation outside open cube'
    call check(copula_sample_tau(rvs),model%tau(),0.12_dp,'negative Clayton sampled tau',failed)
    model=gumbel_copula(1.8_dp)
    rvs=model%rvs(500,seed=867)
    if (any(rvs<=0.0_dp) .or. any(rvs>=1.0_dp)) error stop 'Gumbel simulation outside open cube'
    call check(copula_sample_tau(rvs),model%tau(),0.12_dp,'Gumbel sampled Kendall tau',failed)
    print '(a,i0,a,i0,a,i0)', 'Copula: fixed bivariate=',ncase,', multivariate=',nmult,', MLE=',nfit
    print '(a,4es13.4)', 'max errors logpdf, CDF, conditional, MLE: ', &
        max_pdf_error,max_cdf_error,max_cond_error,max_mle_error
    print '(a,i0)', 'Failing checks: ',failed
    if (failed/=0) error stop 'Copula reference suite failed'
contains
    function make_model(name,param,nu) result(m)
        character(len=*), intent(in) :: name      !! copula family
        real(dp), intent(in) :: param             !! correlation or theta
        real(dp), intent(in) :: nu                !! Student-t degrees of freedom
        type(copula_model) :: m
        select case(name)
        case('gaussian')
            m=gaussian_copula(param)
        case('student_t')
            m=student_t_copula(param,nu)
        case('clayton')
            m=clayton_copula(param)
        case('frank')
            m=frank_copula(param)
        case('gumbel')
            m=gumbel_copula(param)
        case default
            error stop 'Unknown fixture family'
        end select
    end function make_model
    subroutine check(actual,expected,tolerance,name,nfailed)
        real(dp), intent(in) :: actual           !! Fortran computed value
        real(dp), intent(in) :: expected         !! independent reference value
        real(dp), intent(in) :: tolerance        !! absolute/relative limit
        character(len=*), intent(in) :: name     !! label on failure
        integer, intent(inout) :: nfailed        !! number of failures
        if (.not.ieee_is_finite(actual)) then
            print *, 'Nonfinite: ',trim(name)
            nfailed=nfailed+1
        else if (abs(actual-expected)>tolerance*(1.0_dp+abs(expected))) then
            print '(a,2es22.12)',trim(name)//' mismatch: ',actual,expected
            nfailed=nfailed+1
        end if
    end subroutine check
    subroutine check_vector(actual,expected,tolerance,name,nfailed)
        real(dp), intent(in) :: actual(:)        !! Fortran vector
        real(dp), intent(in) :: expected(:)      !! reference vector
        real(dp), intent(in) :: tolerance        !! allowed tolerance
        character(len=*), intent(in) :: name     !! label
        integer, intent(inout) :: nfailed        !! failing checks
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Test vector wrong shape'
        do j=1,size(actual)
            call check(actual(j),expected(j),tolerance,name,nfailed)
        end do
    end subroutine check_vector
end program test_copula
