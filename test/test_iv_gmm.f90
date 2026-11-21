! SPDX-License-Identifier: MIT
program test_iv_gmm
    !! Compare Fortran IV2SLS/LinearIVGMM/IVGMM against Python statsmodels 0.14.6.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_iv_gmm, only : iv2sls_fit, linear_ivgmm_fit, ivgmm_fit, iv_gmm_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,i
    character(len=128) :: name

    open(newunit=u,file='test/data/iv_gmm_cases.txt',status='old',action='read')
    read(u,*) ncases
    do i=1,ncases
        read(u,'(a)') name
        call check_case(trim(name))
    end do
    close(u)
    call check_invalid()
    print '(a,i0,a)', 'IV/GMM: ',ncases,' independent statsmodels reference cases passed'
contains
    subroutine check_close(label,actual,expected,threshold)
        character(len=*), intent(in) :: label       !! Statistic name
        real(dp), intent(in) :: actual(:)            !! Fortran computed values
        real(dp), intent(in) :: expected(:)          !! Python reference values
        real(dp), intent(in) :: threshold            !! Relative tolerance
        real(dp) :: error,scale
        if (size(actual)/=size(expected)) error stop 'IV/GMM unexpected vector size'
        if (.not.all(ieee_is_finite(actual))) error stop 'IV/GMM nonfinite result'
        error=maxval(abs(actual-expected))
        scale=max(1.0_dp,maxval(abs(expected)))
        if (error>threshold*scale) then
            print '(a,a,2(1x,es18.9))', 'IV/GMM mismatch: ',trim(label),error,threshold*scale
            print '(a, *(es18.9,1x))', 'actual: ',actual
            print '(a, *(es18.9,1x))', 'expect: ',expected
            error stop 'IV/GMM failed Python reference'
        end if
    end subroutine check_close

    subroutine check_case(case_name)
        character(len=*), intent(in) :: case_name !! Fixture identifier
        type(iv_gmm_results) :: r
        integer :: unit,n,k,p,l,steps,typ,lag,ic,i
        character(len=20) :: cov
        character(len=320) :: filename
        real(dp), allocatable :: y(:),x(:,:),z(:,:),start(:),beta(:),covp(:,:),g(:),w(:,:),s(:,:)
        real(dp) :: obj,jprob,tolerance
        logical :: center
        filename='test/data/iv_gmm_'//trim(case_name)//'.txt'
        open(newunit=unit,file=filename,status='old',action='read')
        read(unit,*) typ,n,k,p,l,steps,cov,lag,ic
        center=ic==1
        allocate(y(n),x(n,p),z(n,l),start(k),beta(k),covp(k,k),g(l),w(l,l),s(l,l))
        do i=1,n
            read(unit,*) y(i), x(i,:), z(i,:)
        end do
        read(unit,*) start
        read(unit,*) beta
        do i=1,k
            read(unit,*) covp(i,:)
        end do
        read(unit,*) g
        do i=1,l
            read(unit,*) w(i,:)
        end do
        do i=1,l
            read(unit,*) s(i,:)
        end do
        read(unit,*) obj,jprob
        close(unit)
        select case(typ)
        case(1)
            r=iv2sls_fit(y,x,z,cov_type=trim(cov),hac_lags=lag)
        case(2)
            r=linear_ivgmm_fit(y,x,z,nstep=steps,weight_method=trim(cov), &
                                 hac_lags=lag,centered=center)
        case(3)
            r=ivgmm_fit(y,x,z,start,linear_prediction,nstep=steps,weight_method=trim(cov), &
                         hac_lags=lag,centered=center,tol=1.0e-10_dp,max_iter=200)
        case(4)
            r=ivgmm_fit(y,x,z,start,exponential_prediction,nstep=steps,weight_method=trim(cov), &
                         hac_lags=lag,centered=center,tol=1.0e-10_dp,max_iter=200)
        case default
            error stop 'Unknown reference case type'
        end select
        if (r%status/=0) then
            print '(a,a,a,a)', 'IV/GMM case ',trim(case_name),' failed: ',trim(r%message)
            error stop 'IV/GMM status failure'
        end if
        tolerance=2.0e-8_dp
        if (typ>=3) tolerance=8.0e-5_dp
        call check_close(case_name//' beta',r%params,beta,tolerance)
        call check_close(case_name//' moments',r%moments,g,tolerance)
        call check_close(case_name//' covariance',reshape(r%cov_params,[k*k]),reshape(covp,[k*k]), &
                         tolerance)
        call check_close(case_name//' W',reshape(r%weight_matrix,[l*l]),reshape(w,[l*l]),tolerance)
        call check_close(case_name//' S',reshape(r%moment_cov,[l*l]),reshape(s,[l*l]),tolerance)
        call check_close(case_name//' objective',[r%objective],[obj],tolerance)
        call check_close(case_name//' J pvalue',[r%j_pvalue],[jprob],tolerance)
        if (r%df_j/=l-k.or.r%df_resid/=n-k) error stop 'IV/GMM degrees of freedom'
        if (r%j_test_valid.neqv.(steps>=2.and.l>k)) error stop 'IV/GMM J test validity'
        if (.not.all(ieee_is_finite(r%bse))) error stop 'IV/GMM nonfinite bse'
        if (.not.all(ieee_is_finite(r%pvalues))) error stop 'IV/GMM nonfinite pvalues'
        if (typ<=2) then
            call check_close(case_name//' predict',r%predict(x),r%fittedvalues,tolerance)
        else if (typ==3) then
            call check_close(case_name//' nonlinear predict', &
                r%predict_nonlinear(x,linear_prediction),r%fittedvalues,tolerance)
        else
            call check_close(case_name//' nonlinear predict', &
                r%predict_nonlinear(x,exponential_prediction),r%fittedvalues,tolerance)
        end if
        if (typ>=3.and..not.r%converged) then
            print '(a,a,a)', 'Nonlinear case ',trim(case_name),' did not converge'
            error stop 'Nonlinear IVGMM convergence'
        end if
    end subroutine check_case

    subroutine linear_prediction(beta, x, predicted)
        real(dp), intent(in) :: beta(:)       !! Coefficients (3)
        real(dp), intent(in) :: x(:,:)        !! Model regressors (n,3)
        real(dp), intent(out) :: predicted(:) !! Predicted dependent variable (n)
        predicted=matmul(x,beta)
    end subroutine linear_prediction

    subroutine exponential_prediction(beta, x, predicted)
        real(dp), intent(in) :: beta(:)       !! Coefficients for const + exp + linear
        real(dp), intent(in) :: x(:,:)        !! Model regressors (n,3)
        real(dp), intent(out) :: predicted(:) !! Predicted dependent variable
        predicted=beta(1)+exp(beta(2)*x(:,2))+beta(3)*x(:,3)
    end subroutine exponential_prediction

    subroutine check_invalid()
        type(iv_gmm_results) :: r
        real(dp) :: y(6),x(6,2),z(6,2),nan
        integer :: i
        y=[(real(i,dp),i=1,6)]
        x(:,1)=1.0_dp
        x(:,2)=y
        z=x
        r=iv2sls_fit(y,x,z)
        if (r%status/=0) error stop 'Valid exactly-identified IV2SLS unexpectedly failed'
        r=linear_ivgmm_fit(y,x,z,nstep=1)
        if (r%status/=0) error stop 'Valid exactly-identified IVGMM unexpectedly failed'
        r=iv2sls_fit(y,x,z(:,:1))
        if (r%status==0) error stop 'Underdetermined instruments accepted'
        z(:,2)=1.0_dp
        r=iv2sls_fit(y,x,z)
        if (r%status==0) error stop 'Collinear instruments accepted'
        z=x
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        y(2)=nan
        r=iv2sls_fit(y,x,z)
        if (r%status==0) error stop 'Nonfinite IV2SLS y accepted'
        y(2)=2.0_dp
        r=linear_ivgmm_fit(y,x,z,nstep=0)
        if (r%status==0) error stop 'Invalid nstep accepted'
        r=linear_ivgmm_fit(y,x,z,weight_method='HAC',hac_lags=10)
        if (r%status==0) error stop 'Invalid HAC bandwidth accepted'
        r=ivgmm_fit(y,x,z,[0.0_dp,0.0_dp],linear_prediction,max_iter=0)
        if (r%status==0) error stop 'Invalid nonlinear optimizer max_iter accepted'
    end subroutine check_invalid
end program test_iv_gmm
