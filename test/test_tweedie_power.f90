! SPDX-License-Identifier: MIT
program test_tweedie_power
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: estimate_tweedie_power, tweedie_power_result, &
        glm_tweedie_fit_power, tweedie_power_fit_result
    implicit none
    integer, parameter :: dp=real64
    type(tweedie_power_result) :: est, rev
    type(tweedie_power_fit_result) :: fit
    real(dp), allocatable :: y(:), mu(:), x(:,:), offset(:), exposure(:), beta(:), cov(:,:)
    real(dp) :: a,b,start,relax,ref(6),fref(3),max_fixed,max_fit
    real(dp) :: y2(2),mu2(2),x2(4,1),y4(4),nan
    integer :: n,df,k,i,u,nfixed,nfits,checks,id
    character(len=500) :: path
    path='test/fixtures/tweedie_power_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nfixed,nfits
    checks=0
    max_fixed=0.0_dp
    max_fit=0.0_dp
    do id=1,nfixed
        read(u,*) n,df,a,b
        allocate(y(n),mu(n))
        read(u,*) y
        read(u,*) mu
        read(u,*) ref
        est=estimate_tweedie_power(y,mu,df,low=a,high=b)
        if (est%status/=0) then
            print *, 'Fixed case',id,trim(est%message)
            error stop 'Fixed power failed'
        end if
        call check([est%power,est%scale,est%score_derivative,est%log_scale,est%score_low,est%score_high], &
            ref,5.0e-9_dp,max_fixed,'fixed power')
        call check([est%score],[0.0_dp],2.0e-9_dp,max_fixed,'fixed score')
        rev=estimate_tweedie_power(y(n:1:-1),mu(n:1:-1),df,low=a,high=b)
        if (rev%status/=0) error stop 'Reordered fixed power failed'
        call check([rev%power,rev%scale],[est%power,est%scale],2.0e-9_dp,max_fixed,'reorder')
        deallocate(y,mu)
    end do
    do id=1,nfits
        read(u,*) n,k,start,relax
        allocate(y(n),mu(n),x(n,k),offset(n),exposure(n),beta(k+1),cov(k+1,k+1))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) offset
        read(u,*) exposure
        read(u,*) fref
        read(u,*) beta
        do i=1,k+1
            read(u,*) cov(i,:)
        end do
        read(u,*) mu
        fit=glm_tweedie_fit_power(y,x,start_power=start,relaxation=relax, &
            add_intercept=.true.,offset=offset,exposure=exposure)
        if (fit%status/=0) then
            print *, 'Iterative case',id,trim(fit%message)
            print *, 'Conditional fit:',trim(fit%fit%message),fit%power,fit%iterations
            error stop 'Alternating power fit failed'
        end if
        if (.not.fit%converged .or. fit%fit%status/=0 .or. fit%power_estimate%status/=0) &
            error stop 'Inconsistent convergence status'
        if (abs(fit%power_change)>1.0e-7_dp*max(1.0_dp,abs(fit%power))) error stop 'Outer tolerance'
        call check([fit%power,fit%power_estimate%power,fit%fit%scale],fref,3.0e-6_dp,max_fit,'outer power')
        call check(fit%fit%params,beta,3.0e-6_dp,max_fit,'outer coefficients')
        call check(fit%fit%fittedvalues,mu,3.0e-6_dp,max_fit,'outer means')
        call check(reshape(fit%fit%cov_params,[(k+1)**2]),reshape(cov,[(k+1)**2]), &
            3.0e-6_dp,max_fit,'outer covariance')
        call check([fit%fit%var_power],[fit%power],epsilon(1.0_dp),max_fit,'power consistency')
        if (id==1) then
            fit=glm_tweedie_fit_power(y,x,start_power=start,add_intercept=.true.,offset=offset, &
                exposure=exposure,max_iter=1,tol=1.0e-12_dp)
            if (fit%status/=4 .or. fit%converged .or. fit%fit%status/=0) error stop 'Outer iteration limit'
            checks=checks+1
        end if
        deallocate(y,mu,x,offset,exposure,beta,cov)
    end do
    close(u)

    ! Symmetric log means give exact p=2 for proportional residuals.
    n=60000
    allocate(y(n),mu(n))
    do i=1,n/2
        mu(i)=exp(350.0_dp*real(i,dp)/real(n/2,dp))
        mu(n+1-i)=1.0_dp/mu(i)
    end do
    y=2.0_dp*mu
    est=estimate_tweedie_power(y,mu,n-3,low=1.01_dp,high=5.0_dp)
    if (est%status/=0) error stop 'Extreme log-mean stress case'
    call check([est%power,est%scale],[2.0_dp,real(n,dp)/real(n-3,dp)], &
        2.0e-8_dp,max_fixed,'extreme stress')
    deallocate(y,mu)

    mu2=[0.5_dp,2.0_dp]
    y2=2.0_dp*mu2
    est=estimate_tweedie_power(y2,mu2,2,low=2.0_dp,high=3.0_dp)
    if (est%status/=0) error stop 'Endpoint root'
    call check([est%power,est%scale],[2.0_dp,1.0_dp],1.0e-12_dp,max_fixed,'endpoint')
    est=estimate_tweedie_power(y2,mu2,2,low=2.2_dp,high=3.0_dp)
    call status_is(3,'no root')
    est=estimate_tweedie_power(mu2,mu2,2)
    call status_is(2,'zero residuals')
    est=estimate_tweedie_power([2.0_dp,3.0_dp],[1.0_dp,1.0_dp],2)
    call status_is(2,'constant means')
    est=estimate_tweedie_power([1.0_dp,2.0_dp],[1.0_dp,1.5_dp],2)
    call status_is(2,'one residual')
    est=estimate_tweedie_power(y2,mu2,0)
    call status_is(1,'invalid df')
    est=estimate_tweedie_power(y2,[0.0_dp,1.0_dp],2)
    call status_is(1,'invalid mean')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    est=estimate_tweedie_power([nan,1.0_dp],mu2,2)
    call status_is(1,'nan input')
    est=estimate_tweedie_power(y2,mu2,2,low=3.0_dp,high=1.0_dp)
    call status_is(1,'invalid bounds')
    est=estimate_tweedie_power(y2,mu2,2,low=1.0_dp,high=4.0_dp,max_iter=1)
    call status_is(5,'iteration cap')
    ! Residual scale exceeds double precision, but power itself is identified.
    est=estimate_tweedie_power([1.0e200_dp,1.0e200_dp],mu2,2,low=-1.0_dp,high=1.0_dp)
    call status_is(4,'dispersion overflow')
    call check([est%power],[0.0_dp],1.0e-9_dp,max_fixed,'overflow power')
    if (est%log_scale<log(huge(1.0_dp))) error stop 'Log scale overflow diagnostic'
    checks=checks+1
    ! Mean-only design cannot identify the power.
    x2(:,1)=1.0_dp
    y4=[1.0_dp,2.0_dp,0.0_dp,3.0_dp]
    fit=glm_tweedie_fit_power(y4,x2)
    if (fit%status/=3 .or. fit%power_estimate%status/=2) error stop 'Unidentified outer power'
    checks=checks+1
    fit=glm_tweedie_fit_power(y4,x2,high=2.1_dp)
    if (fit%status/=1) error stop 'Invalid outer bounds'
    checks=checks+1
    print *, 'PASS: fixed-mean cases:',nfixed,' alternating GLM cases:',nfits, ' checks:',checks
    print *, 'Maximum scaled error: fixed=',max_fixed,' alternating=',max_fit
contains
    subroutine check(actual,expected,tol,maxerr,label)
        real(dp), intent(in) :: actual(:),expected(:),tol
        real(dp), intent(inout) :: maxerr
        character(len=*), intent(in) :: label
        real(dp) :: err
        integer :: l
        if (size(actual)/=size(expected)) error stop 'Check length mismatch'
        do l=1,size(actual)
            if (.not.ieee_is_finite(actual(l))) error stop 'Nonfinite result'
            err=abs(actual(l)-expected(l))/max(1.0_dp,abs(expected(l)))
            maxerr=max(maxerr,err)
            checks=checks+1
            if (err>tol) then
                print *, trim(label),id,l,actual(l),expected(l),err,tol
                error stop 'Numerical reference mismatch'
            end if
        end do
    end subroutine check
    subroutine status_is(expected,label)
        integer, intent(in) :: expected
        character(len=*), intent(in) :: label
        if (est%status/=expected .or. est%converged) then
            print *, trim(label),est%status,expected,trim(est%message)
            error stop 'Invalid failure status'
        end if
        checks=checks+1
    end subroutine status_is
end program test_tweedie_power
