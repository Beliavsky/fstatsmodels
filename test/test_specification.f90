! SPDX-License-Identifier: MIT
program test_specification
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, regression_results
    use statsmodels_specification, only : specification_test_results, &
        linear_harvey_collier, linear_rainbow, spec_white, spec_white_fit
    implicit none
    integer, parameter :: dp=real64
    integer :: ncase,initial_cases,ic,n,k,skip,df,i,u,fail,passed
    integer, allocatable :: order(:)
    real(dp), allocatable :: y(:),x(:,:), bad_x(:,:)
    real(dp) :: frac, hc,phc,rb,prb,sw,psw,err,maxerr,tol
    type(regression_results) :: fit
    type(specification_test_results) :: hct,rbt,swt,wsfit

    tol=1.0e-7_dp
    open(newunit=u,file='test/fixtures/specification_statsmodels_reference.dat',status='old',action='read')
    read(u,*) ncase
    initial_cases=ncase
    fail=0
    passed=0
    maxerr=0.0_dp
    do ic=1,ncase
        read(u,*) n,k,skip,frac,hc,phc,rb,prb,sw,psw,df
        allocate(y(n),x(n,k),order(n))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) order
        fit=ols(y,x)
        call require(fit%status==0,'OLS fit',fail)
        hct=linear_harvey_collier(fit,order_by=order,skip=skip)
        rbt=linear_rainbow(fit,frac=frac,order_by=order)
        swt=spec_white(fit%resid,fit%exog)
        wsfit=spec_white_fit(fit)
        call require(hct%status==0,'Harvey-Collier status',fail)
        call require(rbt%status==0,'Rainbow status',fail)
        call require(swt%status==0,'White status',fail)
        call require(wsfit%status==0,'White fit status',fail)
        if (hct%status==0 .and. rbt%status==0 .and. swt%status==0) then
            call check('Harvey-Collier t',ic,hct%statistic,hc)
            call check('Harvey-Collier p',ic,hct%pvalue,phc)
            call check('Rainbow F',ic,rbt%statistic,rb)
            call check('Rainbow p',ic,rbt%pvalue,prb)
            call check('White two-moment chi2',ic,swt%statistic,sw)
            call check('White two-moment p',ic,swt%pvalue,psw)
            call check('White fit wrapper',ic,wsfit%statistic,swt%statistic)
            call require(swt%df==df,'White chi2 df',fail)
            call require(hct%df==n-4,'Harvey-Collier df',fail)
            passed=passed+1
        else
            print '(a,i0,a,a,a,a,a,a)', 'Failed case ',ic,': ',trim(hct%message), &
                ' / ',trim(rbt%message),' / ',trim(swt%message)
        end if
        deallocate(y,x,order)
    end do
    close(u)
    ! statsmodels 0.14.6 linear_harvey_collier itself produces NaNs when
    ! skip>4. Fortran instead tests valid recursive out-of-sample errors.
    ! References here use statsmodels.recursive_olsresiduals followed by SciPy.
    open(newunit=u,file='test/fixtures/specification_higher_dim_reference.dat', &
        status='old',action='read')
    read(u,*) ncase
    do ic=1,ncase
        read(u,*) n,k,skip,hc,phc
        allocate(y(n),x(n,k))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        fit=ols(y,x)
        hct=linear_harvey_collier(fit,skip=skip)
        call require(hct%status==0,'High-dimensional recursive status',fail)
        if (hct%status==0) then
            call check('High-dimensional Harvey-Collier t',ic,hct%statistic,hc)
            call check('High-dimensional Harvey-Collier p',ic,hct%pvalue,phc)
        end if
        deallocate(y,x)
    end do
    close(u)
    ! The polynomial designs have duplicated interaction columns. White's
    ! unpivoted QR screening must keep only the nonredundant moment columns.
    open(newunit=u,file='test/fixtures/specification_collinear_reference.dat', &
        status='old',action='read')
    read(u,*) ncase
    do ic=1,ncase
        read(u,*) n,k,sw,psw,df
        allocate(y(n),x(n,k))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        swt=spec_white(y,x)
        call require(swt%status==0,'Rank-deficient interaction status',fail)
        if (swt%status==0) then
            call check('Reduced-rank White statistic',ic,swt%statistic,sw)
            call check('Reduced-rank White p',ic,swt%pvalue,psw)
            call require(swt%df==df,'Reduced-rank White df',fail)
        end if
        deallocate(y,x)
    end do
    close(u)
    ! Exercise invalid input handling, including no-intercept White test.
    allocate(y(11),x(11,2),bad_x(11,2))
    y=[(real(i,dp),i=1,11)]
    x(:,1)=1.0_dp
    x(:,2)=y
    bad_x(:,1)=y
    bad_x(:,2)=y*y
    swt=spec_white(y,bad_x)
    call require(swt%status/=0,'White no constant rejected',fail)
    swt=spec_white(y(1:10),x)
    call require(swt%status/=0,'White length mismatch rejected',fail)
    fit=ols(y,x)
    hct=linear_harvey_collier(fit,skip=10)
    call require(hct%status/=0,'Harvey-Collier skip too large rejected',fail)
    rbt=linear_rainbow(fit,frac=1.0_dp)
    call require(rbt%status/=0,'Rainbow invalid fraction rejected',fail)
    print '(a,i0,a,es13.5,a,i0)', 'Specification reference cases passed: ',passed, &
        '; max scaled error ',maxerr,'; failures ',fail
    if (fail/=0 .or. passed/=initial_cases) error stop 1
contains
    subroutine require(condition,label,nfailure)
        logical, intent(in) :: condition !! assertion
        character(len=*), intent(in) :: label !! failure label
        integer, intent(inout) :: nfailure !! failure counter
        if (.not. condition) then
            print '(a,a)', 'FAIL: ',label
            nfailure=nfailure+1
        end if
    end subroutine require

    subroutine check(label,num,got,expected)
        character(len=*), intent(in) :: label !! method label
        integer, intent(in) :: num !! fixture case index
        real(dp), intent(in) :: got !! Fortran result
        real(dp), intent(in) :: expected !! Python reference
        if (.not.ieee_is_finite(got)) then
            print '(a,a,a,i0)', 'FAIL nonfinite ',label,' case ',num
            fail=fail+1
            return
        end if
        err=abs(got-expected)/max(1.0_dp,abs(expected))
        maxerr=max(maxerr,err)
        if (err>tol) then
            print '(a,a,a,i0,a,es17.8,a,es17.8,a,es12.4)', &
                'FAIL ',label,' case ',num,' got ',got,' expected ',expected,' relative ',err
            fail=fail+1
        end if
    end subroutine check
end program test_specification
