! SPDX-License-Identifier: MIT
program test_pacf_ols
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : pacf_ols, pacf_ols_result, pacf_ols_results
    implicit none
    integer, parameter :: dp = real64
    integer :: unit, ios, cases, id, n, requested, eff, adj, p, status, i, checks
    real(dp), allocatable :: x(:), expected(:), got(:)
    real(dp) :: maxdiff, nan, factor
    character(len=1024) :: fixture
    type(pacf_ols_results) :: result

    call get_command_argument(1,fixture,status=ios)
    if (ios /= 0 .or. len_trim(fixture) == 0) fixture='test/fixtures/pacf_ols_reference.dat'
    open(newunit=unit,file=trim(fixture),status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Cannot open PACF OLS reference fixture'
    read(unit,*) cases
    checks = 0
    maxdiff = 0.0_dp
    do id=1,cases
        read(unit,*) n, requested, eff, adj, p
        allocate(x(n),expected(0:p))
        read(unit,*) x
        read(unit,*) expected
        if (requested == -999) then
            result = pacf_ols_result(x,efficient=(eff/=0),adjusted=(adj/=0))
            got = pacf_ols(x,efficient=(eff/=0),adjusted=(adj/=0),status=status)
        else
            result = pacf_ols_result(x,nlags=requested,efficient=(eff/=0),adjusted=(adj/=0))
            got = pacf_ols(x,nlags=requested,efficient=(eff/=0),adjusted=(adj/=0),status=status)
        end if
        if (result%status /= 0 .or. status /= 0) then
            print *, 'Failed at case ',id, ' status ',result%status, ' direct status ',status
            print *, trim(result%message)
            error stop 'PACF OLS reference failed'
        end if
        if (result%nlags /= p .or. result%nobs /= n) error stop 'Wrong PACF metadata'
        if (result%efficient.neqv.(eff/=0)) error stop 'Wrong efficient mode'
        if (result%adjusted.neqv.(adj/=0)) error stop 'Wrong adjusted mode'
        if (lbound(result%pacf,1) /= 0 .or. size(result%pacf) /= p+1 .or. size(got) /= p+1) &
            error stop 'Wrong PACF output shape'
        do i=0,p
            call compare(result%pacf(i),expected(i),'derived PACF')
            call compare(got(lbound(got,1)+i),expected(i),'array PACF')
        end do
        deallocate(x,expected,got)
    end do
    close(unit)
    block
        real(dp) :: y(8)
        y = [0.2_dp, -1.0_dp, 0.7_dp, 0.9_dp, -0.5_dp, 1.3_dp, 0.1_dp, 0.4_dp]
        result = pacf_ols_result(y,nlags=0)
        if (result%status/=0 .or. size(result%pacf)/=1 .or. result%pacf(0)/=1.0_dp) &
            error stop 'Explicit lag zero failed'
        result = pacf_ols_result(y,nlags=-1)
        if (result%status/=2 .or. size(result%pacf)/=0) error stop 'Negative nlags not rejected'
        result = pacf_ols_result(y,nlags=5)
        if (result%status/=2 .or. size(result%pacf)/=0) error stop 'Excessive nlags not rejected'
        result = pacf_ols_result(y(1:1))
        if (result%status/=1) error stop 'Short input not rejected'
        result = pacf_ols_result(y(1:0))
        if (result%status/=1) error stop 'Empty input not rejected'
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        y(4) = nan
        result = pacf_ols_result(y)
        if (result%status/=1) error stop 'Nonfinite data not rejected'
        y = 1.0_dp
        ! Under rank deficiency numpy.linalg.lstsq chooses the min-norm solution.
        result = pacf_ols_result(y,nlags=3,efficient=.false.)
        if (result%status /= 0) error stop 'Singular common-sample design failed'
        do i=1,3
            call compare(result%pacf(i),0.0_dp,'constant common-sample PACF')
        end do
        result = pacf_ols_result(y,nlags=3,efficient=.true.)
        if (result%status /= 0) error stop 'Singular efficient design failed'
        do i=1,3
            factor = 1.0_dp / real(i+1,dp)
            call compare(result%pacf(i),factor,'constant efficient PACF')
        end do
        y = [1.0_dp, -1.0_dp, 3.0_dp, 2.0_dp, 0.0_dp, -0.2_dp, 2.0_dp, -1.3_dp]
        result = pacf_ols_result(y,nlags=3,efficient=.false.,adjusted=.true.)
        got = pacf_ols(y,nlags=3,efficient=.false.,adjusted=.false.,status=status)
        if (result%status/=0 .or. status/=0) error stop 'Adjustment example failed'
        do i=0,3
            factor = real(size(y),dp)/real(size(y)-i,dp)
            call compare(result%pacf(i),got(lbound(got,1)+i)*factor,'adjusted multiplier')
        end do
    end block
    print '(a,i0,a,i0,a,es13.5)', 'PACF OLS datasets=',cases, &
        ' checks=',checks,' max_scaled_difference=',maxdiff
contains
    subroutine compare(actual,reference,label)
        real(dp), intent(in) :: actual           !! computed quantity
        real(dp), intent(in) :: reference        !! reference quantity
        character(len=*), intent(in) :: label   !! diagnostic label
        real(dp) :: error
        if (.not.ieee_is_finite(actual) .or. .not.ieee_is_finite(reference)) then
            print *, trim(label), ' nonfinite at case ', id
            error stop 'Nonfinite PACF OLS comparison'
        end if
        error = abs(actual-reference)/(1.0_dp+abs(reference))
        checks = checks+1
        maxdiff = max(maxdiff,error)
        if (error > 5.0e-8_dp) then
            print *, 'Mismatch ',trim(label),' case=',id,' actual=',actual,' expected=',reference,' error=',error
            error stop 'PACF OLS numerical mismatch'
        end if
    end subroutine compare
end program test_pacf_ols
