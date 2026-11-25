! SPDX-License-Identifier: MIT
program test_ar_moment_estimators
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : ar_moment_results, durbin_levinson_ar_fit, yule_walker_ar_fit
    implicit none
    integer :: unit, io, cases, c, n, p, dm, adj, h, i, j, checks
    logical :: ok
    character(len=512) :: filename
    type(ar_moment_results) :: fit, yw
    real(dp), allocatable :: x(:), exp_cov(:), exp_v(:), exp_ref(:), exp_coeff(:,:), &
        exp_fitted(:), exp_residual(:), exp_forecast(:), actual(:)
    real(dp) :: exp_mean, exp_int, largest, nan

    call get_command_argument(1,filename,status=io)
    if (io/=0 .or. len_trim(filename)==0) filename='test/fixtures/ar_moment_reference.dat'
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=io)
    if (io/=0) error stop 'Unable to open AR moment fixture'
    read(unit,*) cases
    checks=0
    largest=0.0_dp
    do c=1,cases
        read(unit,*) n,p,dm,adj,h
        allocate(x(n),exp_cov(0:p),exp_v(0:p),exp_ref(0:p),exp_coeff(p,p), &
            exp_fitted(n-p),exp_residual(n-p),exp_forecast(h))
        read(unit,*) x
        read(unit,*) exp_cov
        read(unit,*) exp_v
        read(unit,*) exp_ref
        read(unit,*) exp_mean,exp_int
        exp_coeff=0.0_dp
        do j=1,p
            read(unit,*) exp_coeff(1:j,j)
        end do
        read(unit,*) exp_fitted
        read(unit,*) exp_residual
        read(unit,*) exp_forecast
        fit=durbin_levinson_ar_fit(x,ar_order=p,demean=(dm==1),adjusted=(adj==1))
        if (fit%status/=0) then
            print *, 'Case ',c,': ',trim(fit%message)
            error stop 'AR moment estimation failed'
        end if
        if (fit%nobs/=n .or. fit%order/=p .or. (fit%demean.neqv.(dm==1)) .or. &
            (fit%adjusted.neqv.(adj==1))) error stop 'Incorrect metadata'
        if (size(fit%ar)/=p .or. size(fit%coefficients,1)/=p .or. &
            lbound(fit%variance_path,1)/=0) error stop 'Result shape incorrect'
        call near(fit%mean,exp_mean,'mean')
        call near(fit%intercept,exp_int,'intercept')
        call near(fit%sigma2,exp_v(p),'sigma2')
        do i=0,p
            call near(fit%autocovariance(i),exp_cov(i),'autocovariance')
            call near(fit%variance_path(i),exp_v(i),'innovation variance')
            call near(fit%reflection(i),exp_ref(i),'reflection')
        end do
        do j=1,p
            actual=fit%coefficients_at_order(j,ok)
            if (.not.ok .or. size(actual)/=j) error stop 'Wrong order coefficient vector'
            do i=1,j
                call near(actual(i),exp_coeff(i,j),'AR coefficient path')
                call near(fit%coefficients(i,j),exp_coeff(i,j),'coefficient matrix')
            end do
        end do
        actual=fit%coefficients_at_order(0,ok)
        if (.not.ok .or. size(actual)/=0) error stop 'AR(0) coefficients must be empty'
        do i=p+1,n
            call near(fit%fittedvalues(i),exp_fitted(i-p),'in-sample fitted')
            call near(fit%resid(i),exp_residual(i-p),'in-sample residual')
        end do
        if (p>0) then
            if (any(ieee_is_finite(fit%fittedvalues(1:p))) .or. &
                any(ieee_is_finite(fit%resid(1:p)))) error stop 'Presample predictions must be NaN'
        end if
        actual=fit%forecast(h,ok)
        if (.not.ok .or. size(actual)/=h) error stop 'Forecast method failed'
        do i=1,h
            call near(actual(i),exp_forecast(i),'future forecast')
        end do
        yw=yule_walker_ar_fit(x,ar_order=p,demean=(dm==1),adjusted=(adj==1))
        if (yw%status/=0) error stop 'Yule-Walker fit failed'
        call near(yw%sigma2,exp_v(p),'Yule-Walker sigma2')
        do i=1,p
            call near(yw%ar(i),exp_coeff(i,p),'Yule-Walker AR coefficients')
        end do
        deallocate(x,exp_cov,exp_v,exp_ref,exp_coeff,exp_fitted,exp_residual,exp_forecast)
    end do
    close(unit)

    fit=durbin_levinson_ar_fit([1.0_dp,2.0_dp],ar_order=-1)
    if (fit%status==0) error stop 'Negative order accepted'
    fit=durbin_levinson_ar_fit([1.0_dp,2.0_dp],ar_order=2)
    if (fit%status==0) error stop 'Too-large order accepted'
    fit=durbin_levinson_ar_fit([real(dp)::],ar_order=0)
    if (fit%status==0) error stop 'Empty series accepted'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=durbin_levinson_ar_fit([1.0_dp,nan,3.0_dp],ar_order=1)
    if (fit%status==0) error stop 'NaN accepted'
    fit=durbin_levinson_ar_fit([2.0_dp,2.0_dp,2.0_dp],ar_order=1)
    if (fit%status==0) error stop 'Degenerate constant series accepted at p>0'
    fit=durbin_levinson_ar_fit([2.0_dp,2.0_dp,2.0_dp],ar_order=0)
    if (fit%status/=0) error stop 'AR(0) constant series should be valid'
    call near(fit%sigma2,0.0_dp,'AR(0) variance')
    fit=durbin_levinson_ar_fit([4.0_dp],ar_order=0)
    if (fit%status/=0) error stop 'AR(0) single value should be valid'
    actual=fit%forecast(0,ok)
    if (.not.ok .or. size(actual)/=0) error stop 'Zero-step forecast should be valid'
    actual=fit%forecast(-1,ok)
    if (ok .or. size(actual)/=0) error stop 'Negative-step forecast should fail'
    actual=fit%coefficients_at_order(1,ok)
    if (ok .or. size(actual)/=0) error stop 'Invalid requested order should fail'
    print '(a,i0,a,i0,a,es12.4)', 'PASS ',cases,' cases, ',checks, &
        ' numerical comparisons; maximum scaled error ',largest

contains
    subroutine near(got,want,name)
        real(dp), intent(in) :: got                 !! computed value
        real(dp), intent(in) :: want                !! reference value
        character(len=*), intent(in) :: name        !! test feature
        real(dp) :: discrepancy
        checks=checks+1
        discrepancy=abs(got-want)/(1.0_dp+abs(want))
        largest=max(largest,discrepancy)
        if (.not.ieee_is_finite(got) .or. discrepancy>2.0e-10_dp) then
            print *, 'Case ',c,': ',name,' expected ',want,' got ',got
            error stop 'Numerical discrepancy'
        end if
    end subroutine near
end program test_ar_moment_estimators
