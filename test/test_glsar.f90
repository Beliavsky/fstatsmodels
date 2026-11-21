! SPDX-License-Identifier: MIT
program test_glsar
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_glsar, only : glsar_fit, glsar_fit_given_rho, glsar_results, &
        glsar_whiten_vector, glsar_whiten_matrix, glsar_yule_walker
    use statsmodels_regression, only : ols, regression_results
    implicit none
    type(glsar_results) :: fit, fixed
    type(regression_results) :: baseline
    real(dp), allocatable :: y(:),x(:,:),initial(:),target_params(:),target_rho(:)
    real(dp), allocatable :: target_bse(:), target_t(:), target_p(:), target_cov(:,:)
    real(dp), allocatable :: target_resid(:), target_wresid(:),yw(:),xw(:,:),rho(:)
    real(dp) :: ssr,scale,llf,aic,bic,df,nn,rtol,sigma,maxerr, err
    integer :: n,k,p,maxiter,has_init,case_no,tot,i,j,unit,cnt,flag,nit,info
    character(len=512) :: filename

    call get_command_argument(1,filename)
    if (len_trim(filename)==0) filename='test/fixtures/glsar_statsmodels_reference.dat'
    open(newunit=unit,file=trim(filename),status='old',action='read')
    read(unit,*) tot
    cnt=0
    maxerr=0.0_dp
    do case_no=1,tot
        read(unit,*) n,k,p,maxiter,has_init,rtol
        allocate(y(n),x(n,k),initial(p),target_params(k),target_rho(p), &
            target_bse(k),target_t(k),target_p(k),target_cov(k,k), &
            target_resid(n),target_wresid(n-p))
        do i=1,n
            read(unit,*) y(i),x(i,:)
        end do
        initial=0.0_dp
        if (p>0) read(unit,*) initial
        read(unit,*) target_params
        if (p>0) read(unit,*) target_rho
        read(unit,*) target_bse
        read(unit,*) target_t
        read(unit,*) target_p
        do i=1,k
            read(unit,*) target_cov(i,:)
        end do
        read(unit,*) ssr,scale,llf,aic,bic,df,nn
        read(unit,*) target_resid
        read(unit,*) target_wresid
        read(unit,*) flag,nit
        if (has_init==1) then
            fit=glsar_fit(y,x,order=p,maxiter=maxiter,rtol=rtol,rho_init=initial)
        else
            fit=glsar_fit(y,x,order=p,maxiter=maxiter,rtol=rtol)
        end if
        if (fit%status/=0) then
            print *, 'GLSAR failure, case ',case_no,trim(fit%message)
            error stop 1
        end if
        call verify(fit%params,target_params,'params')
        call verify(fit%rho,target_rho,'rho')
        call verify(fit%bse,target_bse,'bse')
        call verify(fit%regression%tvalues,target_t,'tvalues')
        call verify(fit%pvalues,target_p,'pvalues')
        do i=1,k
            call verify(fit%cov_params(i,:),target_cov(i,:),'covariance')
        end do
        call verify([fit%ssr,fit%scale,fit%llf,fit%aic,fit%bic, &
                     real(fit%df_resid,dp),real(fit%nobs_effective,dp)], &
                    [ssr,scale,llf,aic,bic,df,nn],'fit statistics')
        call verify(fit%resid,target_resid,'residuals')
        call verify(fit%wresid,target_wresid,'whitened residuals')
        if (fit%converged .neqv. (flag==1)) then
            print *, 'Convergence mismatch, case ',case_no, fit%converged,flag
            error stop 2
        end if
        if (fit%iterations/=nit) then
            print *, 'Iteration count mismatch, case ',case_no,fit%iterations,nit
            error stop 3
        end if
        call verify(fit%predict(x),y-fit%resid,'predict')
        if (p==0) then
            baseline=ols(y,x)
            call verify(fit%params,baseline%params,'order-zero GLSAR equals OLS')
        end if
        if (mod(case_no,8)==0) then
            fixed=glsar_fit_given_rho(y,x,target_rho)
            if (fixed%status/=0) error stop 'Known-rho GLSAR failed'
            yw=glsar_whiten_vector(y,target_rho)
            xw=glsar_whiten_matrix(x,target_rho)
            baseline=ols(yw,xw)
            call verify(fixed%params,baseline%params,'fixed-rho whitened OLS')
            call verify(fixed%wresid,baseline%resid,'fixed-rho residuals')
        end if
        deallocate(y,x,initial,target_params,target_rho,target_bse,target_t, &
            target_p,target_cov,target_resid,target_wresid)
    end do
    close(unit)

    allocate(y(30),x(30,2))
    do i=1,30
        x(i,:)=[1.0_dp,real(i,dp)/30.0_dp]
        y(i)=1.0_dp+0.5_dp*x(i,2)+0.2_dp*sin(real(i,dp)*0.75_dp)
    end do
    fit=glsar_fit(y,x,order=-1)
    if (fit%status==0) error stop 'Negative AR order accepted'
    fit=glsar_fit(y,x,order=30)
    if (fit%status==0) error stop 'Excessive AR order accepted'
    fit=glsar_fit(y,x,order=1,maxiter=0)
    if (fit%status==0) error stop 'Invalid iteration count accepted'
    fit=glsar_fit(y,x,order=1,rtol=0.0_dp)
    if (fit%status==0) error stop 'Invalid tolerance accepted'
    fit=glsar_fit(y,x,order=2,rho_init=[0.2_dp])
    if (fit%status==0) error stop 'Invalid initial AR vector accepted'
    x(:,2)=2.0_dp*x(:,1)
    fit=glsar_fit(y,x,order=1)
    if (fit%status==0) error stop 'Rank-deficient X accepted'
    x(:,2)=[(real(i,dp)/30.0_dp,i=1,30)]
    y(15)=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=glsar_fit(y,x,order=1)
    if (fit%status==0) error stop 'NaN accepted'
    y(15)=1.5_dp
    call glsar_yule_walker(y,2,rho,sigma,info,method='mle')
    if (info/=0 .or. size(rho)/=2) error stop 'Yule-Walker MLE call failed'
    call glsar_yule_walker(y,2,rho,sigma,info,method='unknown')
    if (info==0) error stop 'Invalid Yule-Walker mode accepted'
    print '(a,i0,a,i0,a,es13.5)', 'GLSAR: passed ',tot,' reference cases, ', &
        cnt,' numerical assertions, max scaled error ',maxerr
contains
    subroutine verify(actual,expected,what)
        real(dp), intent(in) :: actual(:)   !! computed numbers
        real(dp), intent(in) :: expected(:) !! independent reference
        character(len=*), intent(in) :: what !! diagnostic label
        integer :: j
        if (size(actual)/=size(expected)) then
            print *, 'Shape mismatch, case ',case_no,what,size(actual),size(expected)
            error stop 10
        end if
        do j=1,size(actual)
            if (.not.ieee_is_finite(actual(j)) .or. .not.ieee_is_finite(expected(j))) then
                print *, 'Nonfinite result, case ',case_no,what,j,actual(j),expected(j)
                error stop 11
            end if
            err=abs(actual(j)-expected(j))/(1.0_dp+abs(expected(j)))
            maxerr=max(maxerr,err)
            if (err>2.0e-7_dp) then
                print *, 'Difference too large case ',case_no,what,j,actual(j),expected(j),err
                error stop 12
            end if
            cnt=cnt+1
        end do
    end subroutine verify
end program test_glsar
