! SPDX-License-Identifier: MIT
! Check LM and F tests against statsmodels 0.14.6, including custom alternatives.
program test_linear_lm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : linear_lm, diagnostic_results
    implicit none
    integer, parameter :: dp = real64
    type(diagnostic_results) :: got
    real(dp), allocatable :: resid(:), exog(:,:)
    real(dp) :: expected(4), actual(4), max_scaled, scaled
    integer :: nc, icase, iunit, ios, n, k, mode, row, df_num, df_den, checks, j
    character(len=512) :: filename
    filename='test/fixtures/linear_lm_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=iunit,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open linear_lm reference fixture'
    read(iunit,*,iostat=ios) nc
    if (ios/=0 .or. nc<1) error stop 'Invalid linear_lm fixture header'
    max_scaled=0.0_dp
    checks=0
    do icase=1,nc
        read(iunit,*,iostat=ios) n,k,mode,expected,df_num,df_den
        if (ios/=0) error stop 'Invalid linear_lm case header'
        allocate(resid(n),exog(n,k))
        do row=1,n
            read(iunit,*,iostat=ios) resid(row),exog(row,:)
            if (ios/=0) error stop 'Invalid linear_lm case body'
        end do
        select case(mode)
        case(0)
            got=linear_lm(resid,exog)
        case(1)
            got=linear_lm(resid,exog,func=cube_transform)
        case(2)
            got=linear_lm(resid,exog,func=sin_transform)
        case(3)
            got=linear_lm(resid,exog,func=exp_transform)
        case(4)
            got=linear_lm(resid,exog,func=log_transform)
        case(5)
            got=linear_lm(resid,exog,transformed=exog(:,2:)**2)
        case(6)
            got=linear_lm(resid,exog,transformed=exog(:,2:)**3)
        case default
            error stop 'Unknown linear_lm fixture mode'
        end select
        if (got%status/=0) then
            print *, 'Case ',icase,' failed with status ',got%status,' ',trim(got%message)
            error stop 'linear_lm status failure'
        end if
        if (got%df/=df_num .or. got%df_resid/=df_den) then
            print *, 'DF mismatch case ',icase,' got ',got%df,got%df_resid, &
                ' expected ',df_num,df_den
            error stop 'linear_lm degrees-of-freedom mismatch'
        end if
        checks=checks+2
        actual=[got%lm,got%lm_pvalue,got%fvalue,got%f_pvalue]
        do j=1,4
            if (.not. (abs(actual(j))<=huge(1.0_dp))) error stop 'Nonfinite linear_lm output'
            scaled=abs(actual(j)-expected(j))/max(1.0e-8_dp,abs(expected(j)))
            max_scaled=max(max_scaled,scaled)
            checks=checks+1
            if (scaled>3.0e-6_dp) then
                print *, 'Mismatch case ',icase,' field ',j
                print *, ' Actual:',actual(j),' Expected:',expected(j),' scaled:',scaled
                error stop 'linear_lm Python reference mismatch'
            end if
        end do
        deallocate(resid,exog)
    end do
    close(iunit)
    call check_error_cases()
    print '(a,i0,a,i0,a,es12.4)', 'linear_lm PASS: ',nc, &
        ' reference cases, ',checks,' numeric/DF checks, maximum scaled error ',max_scaled
contains
    function cube_transform(x) result(z)
        real(dp), intent(in) :: x(:,:)  !! nonlinear feature source (n,k-1)
        real(dp), allocatable :: z(:,:) !! output (n,k-1)
        z=x**3
    end function cube_transform

    function sin_transform(x) result(z)
        real(dp), intent(in) :: x(:,:)  !! nonlinear feature source (n,k-1)
        real(dp), allocatable :: z(:,:) !! output (n,k-1)
        z=sin(1.5_dp*x)
    end function sin_transform

    function exp_transform(x) result(z)
        real(dp), intent(in) :: x(:,:)  !! nonlinear feature source (n,k-1)
        real(dp), allocatable :: z(:,:) !! output (n,k-1)
        z=exp(0.4_dp*x)
    end function exp_transform

    function log_transform(x) result(z)
        real(dp), intent(in) :: x(:,:)  !! nonlinear feature source (n,k-1)
        real(dp), allocatable :: z(:,:) !! output (n,k-1)
        z=log(1.0_dp+abs(x))
    end function log_transform

    subroutine check_error_cases()
        real(dp) :: x(35,3),y(35), nan
        integer :: i
        do i=1,35
            x(i,1)=1.0_dp
            x(i,2)=real(i,dp)/35.0_dp
            x(i,3)=sin(real(i,dp)/11.0_dp)
            y(i)=cos(real(i,dp)*0.72_dp)+0.5_dp*x(i,2)**2
        end do
        got=linear_lm(y,x)
        if (got%status/=0) error stop 'Valid default linear_lm test failed'
        got=linear_lm(y,x,func=cube_transform)
        if (got%status/=0) error stop 'Valid custom linear_lm test failed'
        got=linear_lm(y,x,func=cube_transform,transformed=x(:,2:)**3)
        if (got%status==0) error stop 'Conflicting transformation inputs should fail'
        got=linear_lm(y(1:34),x)
        if (got%status==0) error stop 'Mismatched sample sizes should fail'
        got=linear_lm(y(1:5),x(1:5,:))
        if (got%status==0) error stop 'Insufficient observations should fail'
        got=linear_lm(y,x,transformed=x(:,2:2))
        if (got%status==0) error stop 'Wrong number of transform columns should fail'
        got=linear_lm(y,x,transformed=x(1:34,2:3))
        if (got%status==0) error stop 'Wrong number of transform rows should fail'
        got=linear_lm(y,x,transformed=0.0_dp*x(:,2:3))
        if (got%status==0) error stop 'Rank-deficient transform should fail'
        got=linear_lm(y,x,transformed=x(:,2:3))
        if (got%status==0) error stop 'Duplicated original regressors should fail'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        y(4)=nan
        got=linear_lm(y,x)
        if (got%status==0) error stop 'Nonfinite residual must fail'
        y(4)=0.1_dp
        x(4,2)=nan
        got=linear_lm(y,x)
        if (got%status==0) error stop 'Nonfinite original predictor must fail'
        x(4,2)=4.0_dp/35.0_dp
        got=linear_lm(y,x,transformed=spread([nan,0.0_dp],1,35))
        if (got%status==0) error stop 'Nonfinite transformed predictor must fail'
    end subroutine check_error_cases
end program test_linear_lm
