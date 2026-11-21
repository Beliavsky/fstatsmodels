! SPDX-License-Identifier: MIT
program test_levinson_durbin
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : levinson_durbin, levinson_durbin_result, levinson_durbin_results, pacf_yw
    implicit none
    integer, parameter :: dp = real64
    integer :: unit, ios, id, cases, n, p, acov_flag, i, j, checks
    real(dp) :: expected_variance, maxdiff, qnan
    real(dp), allocatable :: s(:), expected_ar(:), expected_pacf(:), expected_sig(:), expected_phi(:,:), pacf(:)
    character(len=1024) :: fixture
    type(levinson_durbin_results) :: r, alias_result

    call get_command_argument(1, fixture, status=ios)
    if (ios /= 0 .or. len_trim(fixture) == 0) fixture = 'test/fixtures/levinson_durbin_reference.dat'
    open(newunit=unit,file=trim(fixture),status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Unable to open Levinson-Durbin fixtures'
    read(unit,*) cases
    checks = 0
    maxdiff = 0.0_dp
    do id = 1, cases
        read(unit,*) n,p,acov_flag
        allocate(s(n), expected_ar(p), expected_pacf(0:p), expected_sig(0:p), expected_phi(0:p,0:p))
        read(unit,*) s
        read(unit,*) expected_variance
        read(unit,*) expected_ar
        read(unit,*) expected_pacf
        read(unit,*) expected_sig
        read(unit,*) expected_phi
        r = levinson_durbin(s,nlags=p,isacov=(acov_flag /= 0))
        if (r%status /= 0) then
            print *, 'case=',id,' status=',r%status,trim(r%message)
            error stop 'Levinson-Durbin reference failed'
        end if
        if (r%nobs /= n .or. r%nlags /= p) error stop 'Incorrect lag/sample metadata'
        if (r%isacov .neqv. (acov_flag /= 0)) error stop 'Wrong covariance mode'
        if (size(r%arcoefs) /= p .or. size(r%pacf) /= p+1) error stop 'Wrong coefficient lengths'
        if (size(r%sigma) /= p+1 .or. any(shape(r%phi) /= [p+1,p+1])) error stop 'Wrong matrix shapes'
        if (lbound(r%pacf,1)/=0 .or. lbound(r%sigma,1)/=0 .or. any(lbound(r%phi)/=0)) &
            error stop 'Wrong lag indexing'
        call compare(r%sigma_v,expected_variance,'final innovation variance')
        do i=1,p
            call compare(r%arcoefs(i),expected_ar(i),'final AR coefficient')
        end do
        do i=0,p
            call compare(r%pacf(i),expected_pacf(i),'reflection coefficient')
            call compare(r%sigma(i),expected_sig(i),'intermediate innovation variance')
            do j=0,p
                call compare(r%phi(j,i),expected_phi(j,i),'intermediate AR coefficient')
            end do
        end do
        if (mod(id,17)==0) then
            alias_result = levinson_durbin_result(s,p,acov_flag/=0)
            if (alias_result%status/=0) error stop 'Named result interface failed'
            call compare(alias_result%sigma_v,expected_variance,'result alias')
        end if
        if (mod(id,31)==0 .and. acov_flag==0 .and. p<n) then
            pacf = pacf_yw(s,p,adjusted=.false.)
            do i=0,p
                call compare(pacf(lbound(pacf,1)+i),r%pacf(i),'existing Yule-Walker PACF')
            end do
        end if
        deallocate(s,expected_ar,expected_pacf,expected_sig,expected_phi)
    end do
    close(unit)
    block
        real(dp) :: y(12), gamma(4)
        y = [0.2_dp, 1.0_dp, -1.2_dp, 0.6_dp, -0.5_dp, 1.4_dp, -0.7_dp, &
             0.8_dp, 1.1_dp, -0.1_dp, 0.25_dp, -0.8_dp]
        r = levinson_durbin(y)
        if (r%status/=0 .or. r%nlags/=10) error stop 'Default nlags did not equal 10'
        r = levinson_durbin(y,nlags=0)
        if (r%status/=0 .or. size(r%arcoefs)/=0 .or. r%pacf(0)/=1.0_dp) error stop 'Lag zero failed'
        call compare(r%sigma_v, sum((y-sum(y)/12.0_dp)**2)/12.0_dp,'lag-zero variance')
        r = levinson_durbin(y,nlags=-1)
        if (r%status/=2) error stop 'Negative lag not rejected'
        r = levinson_durbin(y,nlags=12)
        if (r%status/=2) error stop 'Excessive lag not rejected'
        r = levinson_durbin(y(1:0),nlags=0)
        if (r%status/=1) error stop 'Empty series not rejected'
        r = levinson_durbin(y(1:1),nlags=0)
        if (r%status/=1) error stop 'Short series not rejected'
        r = levinson_durbin(y(1:1),nlags=1,isacov=.true.)
        if (r%status/=2) error stop 'Short covariance sequence not rejected'
        r = levinson_durbin([2.5_dp],nlags=0,isacov=.true.)
        if (r%status/=0) error stop 'Single covariance at lag zero failed'
        call compare(r%sigma_v,2.5_dp,'covariance at lag zero')
        qnan = ieee_value(0.0_dp,ieee_quiet_nan)
        y(3) = qnan
        r = levinson_durbin(y,nlags=3)
        if (r%status/=1) error stop 'Nonfinite input not rejected'
        y = 1.0_dp
        r = levinson_durbin(y,nlags=3)
        if (r%status/=3) error stop 'Zero-variance series not rejected'
        gamma = [1.0_dp, 1.2_dp, 0.8_dp, 0.5_dp]
        r = levinson_durbin(gamma,nlags=3,isacov=.true.)
        if (r%status/=3) error stop 'Nonpositive innovation variance not rejected'
        gamma(1) = 0.0_dp
        r = levinson_durbin(gamma,nlags=3,isacov=.true.)
        if (r%status/=3) error stop 'Zero gamma(0) not rejected'
        gamma(1) = -1.0_dp
        r = levinson_durbin(gamma,nlags=3,isacov=.true.)
        if (r%status/=3) error stop 'Negative gamma(0) not rejected'
    end block
    print '(a,i0,a,i0,a,es13.5)', 'Levinson-Durbin datasets=',cases, &
        ' checks=',checks,' max_scaled_difference=',maxdiff
contains
    subroutine compare(actual,reference,label)
        real(dp), intent(in) :: actual         !! computed value
        real(dp), intent(in) :: reference      !! Python statsmodels reference
        character(len=*), intent(in) :: label !! failure context
        real(dp) :: delta
        if (.not.ieee_is_finite(actual) .or. .not.ieee_is_finite(reference)) then
            print *, trim(label), ' at case ',id
            error stop 'Nonfinite Levinson-Durbin reference'
        end if
        delta = abs(actual-reference)/(1.0_dp+abs(reference))
        maxdiff = max(maxdiff,delta)
        checks = checks+1
        if (delta > 5.0e-9_dp) then
            print *, 'Mismatch ',trim(label),' case=',id,' actual=',actual, &
                ' expected=',reference,' diff=',delta
            error stop 'Levinson-Durbin numerical mismatch'
        end if
    end subroutine compare
end program test_levinson_durbin
