! SPDX-License-Identifier: MIT
program test_burg_ar
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : burg_ar_fit, burg_ar, burg_ar_results
    implicit none
    integer :: u, ios, ncases, c, n, p, dm, h, i, status, checks
    logical :: ok
    character(len=512) :: filename
    type(burg_ar_results) :: fit
    real(dp), allocatable :: x(:), expected_ar(:), expected_pacf(:), expected_vpath(:)
    real(dp), allocatable :: expected_fc(:), expected_resid(:), ar(:), fc(:)
    real(dp) :: ref_sigma, ref_mu, ref_intercept, direct_sigma, maxdiff

    call get_command_argument(1,filename,status=ios)
    if (ios/=0 .or. len_trim(filename)==0) filename='test/fixtures/burg_ar_reference.dat'
    open(newunit=u,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open Burg AR reference fixture'
    read(u,*) ncases
    checks=0
    maxdiff=0.0_dp
    do c=1,ncases
        read(u,*) n,p,dm,h
        allocate(x(n),expected_ar(p),expected_pacf(0:p),expected_vpath(0:p), &
            expected_fc(h),expected_resid(n-p))
        read(u,*) x
        if (p>0) read(u,*) expected_ar
        read(u,*) ref_sigma,ref_mu,ref_intercept
        read(u,*) expected_pacf
        read(u,*) expected_vpath
        read(u,*) expected_fc
        read(u,*) expected_resid
        fit = burg_ar_fit(x,ar_order=p,demean=(dm/=0))
        if (fit%status/=0) then
            print *, 'Case',c,' status=',fit%status,' ',trim(fit%message)
            error stop 'Burg fit failed'
        end if
        if (fit%nobs/=n .or. fit%order/=p .or. (fit%demean.neqv.(dm/=0))) &
            error stop 'Incorrect Burg fit metadata'
        if (size(fit%ar)/=p .or. size(fit%pacf)/=p+1 .or. size(fit%variance_path)/=p+1) &
            error stop 'Wrong Burg result shape'
        if (lbound(fit%pacf,1)/=0 .or. lbound(fit%variance_path,1)/=0) &
            error stop 'Burg reflection path must start at lag zero'
        do i=1,p
            call close_to(fit%ar(i),expected_ar(i),'AR coefficient')
        end do
        call close_to(fit%sigma2,ref_sigma,'sigma2')
        call close_to(fit%mean,ref_mu,'mean')
        call close_to(fit%intercept,ref_intercept,'intercept')
        do i=0,p
            call close_to(fit%pacf(i),expected_pacf(i),'PACF')
            call close_to(fit%variance_path(i),expected_vpath(i),'variance path')
        end do
        do i=p+1,n
            call close_to(fit%resid(i),expected_resid(i-p),'resid')
            call close_to(fit%fittedvalues(i),x(i)-expected_resid(i-p),'fitted')
        end do
        if (p>0) then
            if (.not.all(.not.ieee_is_finite(fit%resid(1:p)))) &
                error stop 'Presample residuals must be undefined'
        end if
        fc = fit%forecast(h,ok)
        if (.not.ok .or. size(fc)/=h) error stop 'Burg forecast failed'
        do i=1,h
            call close_to(fc(i),expected_fc(i),'forecast')
        end do
        ar = burg_ar(x,order=p,demean=(dm/=0),sigma2=direct_sigma,status=status)
        if (status/=0 .or. size(ar)/=p) error stop 'Direct Burg interface failed'
        call close_to(direct_sigma,ref_sigma,'direct sigma')
        do i=1,p
            call close_to(ar(i),expected_ar(i),'direct AR')
        end do
        deallocate(x,expected_ar,expected_pacf,expected_vpath,expected_fc,expected_resid)
    end do
    close(u)
    block
        real(dp) :: sample(6), nan
        sample = [1.0_dp,1.5_dp,2.0_dp,1.1_dp,0.8_dp,2.0_dp]
        fit=burg_ar_fit(sample)
        if (fit%order/=0 .or. size(fit%ar)/=0 .or. fit%status/=0) &
            error stop 'Default zero-order AR semantics incorrect'
        fc=fit%forecast(0,ok)
        if (.not.ok .or. size(fc)/=0) error stop 'Zero-step forecast incorrect'
        fc=fit%forecast(-1,ok)
        if (ok .or. size(fc)/=0) error stop 'Negative forecast steps not rejected'
        fit=burg_ar_fit(sample,ar_order=-1)
        if (fit%status/=2) error stop 'Negative AR order not rejected'
        fit=burg_ar_fit(sample,ar_order=size(sample))
        if (fit%status/=2) error stop 'Excessive AR order not rejected'
        fit=burg_ar_fit(sample(1:0))
        if (fit%status/=1) error stop 'Empty input not rejected'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        sample(1)=nan
        fit=burg_ar_fit(sample,ar_order=2)
        if (fit%status/=1) error stop 'NaN sample not rejected'
        sample=3.0_dp
        fit=burg_ar_fit(sample,ar_order=3)
        if (fit%status/=3) error stop 'Degenerate Burg recursion not rejected'
        fit=burg_ar_fit(sample,ar_order=0)
        if (fit%status/=0 .or. fit%sigma2/=0.0_dp) &
            error stop 'Constant data AR0 variance is zero'
        fit=burg_ar_fit(sample(1:1),ar_order=0)
        if (fit%status/=0) error stop 'Single-observation AR0 should succeed'
    end block
    print '(a,i0,a,i0,a,es12.4)', 'Burg AR cases=',ncases, &
        ' comparisons=',checks,' max_scaled_difference=',maxdiff
contains
    subroutine close_to(actual,expected,description)
        real(dp), intent(in) :: actual            !! computed Fortran scalar
        real(dp), intent(in) :: expected          !! reference scalar from statsmodels
        character(len=*), intent(in) :: description !! quantity checked
        real(dp) :: delta
        if (.not.ieee_is_finite(actual) .or. .not.ieee_is_finite(expected)) then
            print *, 'Nonfinite ',description,' case=',c
            error stop 'Nonfinite Burg reference comparison'
        end if
        delta = abs(actual-expected)/(1.0_dp+abs(expected))
        maxdiff=max(delta,maxdiff)
        checks=checks+1
        if (delta > 2.0e-9_dp) then
            print *, 'Case ',c,' ',description,' Fortran=',actual,' reference=',expected, ' difference=',delta
            error stop 'Burg AR reference comparison failed'
        end if
    end subroutine close_to
end program test_burg_ar
