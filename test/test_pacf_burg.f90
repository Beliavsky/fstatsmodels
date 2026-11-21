! SPDX-License-Identifier: MIT
program test_pacf_burg
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : pacf_burg, pacf_burg_result, pacf_burg_results
    implicit none
    integer, parameter :: dp = real64
    integer :: unit, ios, ncases, id, n, requested, dm, p, status, j, checks
    real(dp), allocatable :: x(:), expected(:), expected_s2(:), got(:), s2(:)
    real(dp) :: diff, maxdiff
    character(len=1024) :: fixture
    type(pacf_burg_results) :: result
    call get_command_argument(1,fixture,status=ios)
    if (ios/=0 .or. len_trim(fixture)==0) fixture='test/fixtures/pacf_burg_reference.dat'
    open(newunit=unit,file=trim(fixture),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'cannot open Burg fixture file'
    read(unit,*) ncases
    checks=0
    maxdiff=0.0_dp
    do id=1,ncases
        read(unit,*) n, requested, dm, p
        allocate(x(n),expected(0:p),expected_s2(0:p))
        read(unit,*) x
        read(unit,*) expected
        read(unit,*) expected_s2
        if (requested==-999) then
            result=pacf_burg_result(x,demean=(dm/=0))
            got=pacf_burg(x,demean=(dm/=0),sigma2=s2,status=status)
        else
            result=pacf_burg_result(x,nlags=requested,demean=(dm/=0))
            got=pacf_burg(x,nlags=requested,demean=(dm/=0),sigma2=s2,status=status)
        end if
        if (result%status/=0 .or. status/=0) then
            print *, 'Failed case ',id, ' result status ',result%status, ' direct status ',status
            error stop 'unexpected Burg status'
        end if
        if (result%nlags/=p .or. result%nobs/=n .or. result%demean.neqv.(dm/=0)) &
            error stop 'incorrect result metadata'
        if (lbound(result%pacf,1)/=0 .or. lbound(result%sigma2,1)/=0) &
            error stop 'result arrays need 0-based lag index'
        if (size(result%pacf)/=p+1 .or. size(result%sigma2)/=p+1 .or. &
            size(got)/=p+1 .or. size(s2)/=p+1) error stop 'wrong output size'
        do j=0,p
            call compare(result%pacf(j),expected(j),'PACF')
            call compare(result%sigma2(j),expected_s2(j),'sigma2')
            call compare(got(lbound(got,1)+j),expected(j),'array PACF')
            call compare(s2(lbound(s2,1)+j),expected_s2(j),'array sigma2')
        end do
        if (allocated(got)) deallocate(got)
        if (allocated(s2)) deallocate(s2)
        deallocate(x,expected,expected_s2)
    end do
    close(unit)
    block
        real(dp) :: q(5), nan
        q=[1.0_dp,2.0_dp,4.0_dp,3.0_dp,5.0_dp]
        result=pacf_burg_result(q,nlags=5)
        if (result%status/=2 .or. size(result%pacf)/=0) error stop 'invalid lags not rejected'
        result=pacf_burg_result(q,nlags=0)
        if (result%status/=0 .or. result%nlags/=1) error stop 'Python zero-lag convention not supported'
        result=pacf_burg_result(q,nlags=-10)
        if (result%status/=0 .or. result%nlags/=1) error stop 'Python negative-lag convention not supported'
        result=pacf_burg_result(q(1:1))
        if (result%status/=1) error stop 'short sample not rejected'
        result=pacf_burg_result(q(1:0))
        if (result%status/=1) error stop 'empty sample not rejected'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        q(3)=nan
        result=pacf_burg_result(q)
        if (result%status/=1) error stop 'nonfinite input not rejected'
        q=3.0_dp
        result=pacf_burg_result(q)
        if (result%status/=3 .or. .not.ieee_is_finite(result%sigma2(0))) &
            error stop 'undefined centered Burg recursion not identified'
        if (.not.all(.not.ieee_is_finite(result%pacf(1:)))) error stop 'undefined PACF should be NaN'
        ! Reversed series has identical Burg partial autocorrelations and variances.
        q=[1.0_dp,3.0_dp,2.0_dp,-1.0_dp,0.0_dp]
        result=pacf_burg_result(q,nlags=3)
        got=pacf_burg(q(5:1:-1),nlags=3,sigma2=s2,status=status)
        if (status/=0) error stop 'reversal test status failure'
        do j=0,3
            call compare(got(lbound(got,1)+j),result%pacf(j),'reversal PACF')
            call compare(s2(lbound(s2,1)+j),result%sigma2(j),'reversal sigma2')
        end do
    end block
    print '(a,i0,a,i0,a,es13.5)', 'PACF Burg datasets=',ncases, &
        ' checks=',checks,' max_scaled_difference=',maxdiff
contains
    subroutine compare(actual,reference,label)
        real(dp), intent(in) :: actual         !! computed quantity
        real(dp), intent(in) :: reference      !! statsmodels reference
        character(len=*), intent(in) :: label !! diagnostic quantity
        if (.not.ieee_is_finite(actual) .or. .not.ieee_is_finite(reference)) then
            print *, 'Nonfinite ',trim(label),' case ',id
            error stop 'nonfinite comparison'
        end if
        diff=abs(actual-reference)/(1.0_dp+abs(reference))
        maxdiff=max(maxdiff,diff)
        checks=checks+1
        if (diff>5.0e-9_dp) then
            print *, 'Mismatch: case=',id,' value=',trim(label), &
                ' actual=',actual,' expected=',reference,' scaled diff=',diff
            error stop 'Burg numeric reference mismatch'
        end if
    end subroutine compare
end program test_pacf_burg
