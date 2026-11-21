! SPDX-License-Identifier: MIT
program test_diebold_mariano
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_diebold_mariano, only : diebold_mariano_results, diebold_mariano_test, &
        diebold_mariano_from_diff, diebold_mariano_from_losses
    implicit none
    integer, parameter :: dp = real64
    type(diebold_mariano_results) :: fit, second
    integer :: argc, iu, ios, nc, icase, i, n, h, lags, harvey, expected_lags, checks
    character(len=256) :: fixture
    character(len=12) :: mode, alt, kernel
    real(dp) :: power, ex_stat, ex_p, ex_var, ex_avg, ex_factor, err, maxerr, nan_value
    real(dp), allocatable :: y(:), a(:), b(:), lossa(:), lossb(:), d(:)

    argc = command_argument_count()
    if (argc < 1) then
        fixture = 'test/fixtures/diebold_mariano_reference.dat'
    else
        call get_command_argument(1, fixture)
    end if
    open(newunit=iu,file=trim(fixture),status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Cannot open Diebold-Mariano fixture'
    read(iu,*,iostat=ios) nc
    if (ios /= 0 .or. nc < 1) error stop 'Invalid Diebold-Mariano fixture header'
    maxerr=0.0_dp
    checks=0
    do icase=1,nc
        read(iu,*,iostat=ios) n, mode, power, h, lags, harvey, alt, kernel, &
            ex_stat, ex_p, ex_var, ex_avg, ex_factor, expected_lags
        if (ios /= 0 .or. n<2) error stop 'Invalid Diebold-Mariano case header'
        allocate(y(n),a(n),b(n))
        do i=1,n
            read(iu,*,iostat=ios) y(i),a(i),b(i)
            if (ios/=0) error stop 'Invalid Diebold-Mariano data'
        end do
        if (lags < 0) then
            fit=diebold_mariano_test(y,a,b,criterion=mode,power=power, &
                harvey_adj=(harvey==1),horizon=h,alternative=alt,kernel=kernel)
        else
            fit=diebold_mariano_test(y,a,b,lags=lags,criterion=mode,power=power, &
                harvey_adj=(harvey==1),horizon=h,alternative=alt,kernel=kernel)
        end if
        if (fit%status /= 0) then
            write(*,*) 'Case',icase,trim(fit%message)
            error stop 'Fortran DM reference evaluation failed'
        end if
        if (fit%lags/=expected_lags) error stop 'HAC lag mismatch'
        if (fit%nobs/=n .or. fit%horizon/=h) error stop 'metadata mismatch'
        if (fit%kernel/=kernel .or. fit%alternative/=alt) error stop 'label mismatch'
        call check_number('statistic', fit%statistic,ex_stat)
        call check_number('pvalue',fit%pvalue,ex_p)
        call check_number('variance_mean',fit%variance_mean,ex_var)
        call check_number('mean_diff',fit%mean_loss_diff,ex_avg)
        call check_number('Harvey factor',fit%harvey_adj_factor,ex_factor)
        if (mod(icase,7)==1) then
            ! Independently supplied per-observation losses must reproduce direct call.
            allocate(lossa(n),lossb(n),d(n))
            select case (trim(mode))
            case ('mse')
                lossa=(y-a)**2
                lossb=(y-b)**2
            case ('mad','mae')
                lossa=abs(y-a)
                lossb=abs(y-b)
            case ('mape')
                lossa=abs((y-a)/y)
                lossb=abs((y-b)/y)
            case ('poly')
                lossa=abs(y-a)**power
                lossb=abs(y-b)**power
            end select
            if (lags<0) then
                second=diebold_mariano_from_losses(lossa,lossb,harvey_adj=(harvey==1), &
                    horizon=h,alternative=alt,kernel=kernel)
            else
                second=diebold_mariano_from_losses(lossa,lossb,lags=lags,harvey_adj=(harvey==1), &
                    horizon=h,alternative=alt,kernel=kernel)
            end if
            if (second%status /= 0) error stop 'Custom loss test failed'
            call check_number('custom_loss_stat',second%statistic,fit%statistic)
            call check_number('custom_loss_p',second%pvalue,fit%pvalue)
            d=lossa-lossb
            if (lags<0) then
                second=diebold_mariano_from_diff(d,harvey_adj=(harvey==1), &
                    horizon=h,alternative=alt,kernel=kernel)
            else
                second=diebold_mariano_from_diff(d,lags=lags,harvey_adj=(harvey==1), &
                    horizon=h,alternative=alt,kernel=kernel)
            end if
            if (second%status/=0) error stop 'Custom differential test failed'
            call check_number('custom_diff',second%statistic,fit%statistic)
            deallocate(lossa,lossb,d)
        end if
        deallocate(y,a,b)
    end do
    close(iu)
    nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
    call require_invalid(diebold_mariano_test([1.0_dp,2.0_dp],[1.0_dp],[0.0_dp,0.0_dp]))
    call require_invalid(diebold_mariano_test([1.0_dp],[0.0_dp],[0.0_dp]))
    call require_invalid(diebold_mariano_test([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],[1.0_dp,2.0_dp]))
    call require_invalid(diebold_mariano_test([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],[0.0_dp,0.0_dp], &
        criterion='mape',lags=0)) ! constant differential
    call require_invalid(diebold_mariano_test([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],[0.0_dp,0.0_dp], &
        criterion='banana'))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,2.0_dp,3.0_dp],lags=-1))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,2.0_dp,3.0_dp],lags=3))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,2.0_dp,3.0_dp],lags=2,kernel='uniform'))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,2.0_dp,3.0_dp],horizon=3))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,2.0_dp,3.0_dp],horizon=3, &
        lags=0,harvey_adj=.true.))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,2.0_dp,3.0_dp],horizon=0,lags=0))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,2.0_dp,3.0_dp],lags=0,kernel='bogus'))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,2.0_dp,3.0_dp],lags=0,alternative='bogus'))
    call require_invalid(diebold_mariano_from_diff([1.0_dp,nan_value,3.0_dp],lags=0))
    call require_invalid(diebold_mariano_test([1.0_dp,0.0_dp,3.0_dp], &
        [0.0_dp,0.0_dp,0.0_dp],[2.0_dp,2.0_dp,2.0_dp],criterion='mape',lags=0))
    call require_invalid(diebold_mariano_from_losses([1.0_dp,2.0_dp,3.0_dp],[1.0_dp,2.0_dp]))
    fit=diebold_mariano_from_diff([1.0_dp,-1.0_dp,1.0_dp,-1.0_dp, &
        1.0_dp,-1.0_dp,1.0_dp,-1.0_dp],lags=1,kernel='uniform')
    if (fit%status /= 2) error stop 'Nonpositive HAC variance not detected'
    ! With explicit lags and no correction, horizon is allowed to exceed nobs.
    fit=diebold_mariano_from_diff([0.0_dp,0.25_dp,-0.4_dp,1.0_dp],horizon=9,lags=0)
    if (fit%status/=0) error stop 'Explicit HAC lags unnecessarily restricted horizon'
    write(*,'(a,i0,a,i0,a,es12.4)') 'DM reference cases: ',nc, &
        ', comparisons: ',checks,', max scaled error: ',maxerr
contains
    subroutine check_number(label, value, expected)
        character(len=*),intent(in) :: label       !! name of comparison
        real(dp),intent(in) :: value               !! computed statistic
        real(dp),intent(in) :: expected            !! independent reference
        err=abs(value-expected)/max(1.0_dp,abs(expected))
        if (err>5.0e-11_dp) then
            print *, 'Mismatch', icase, label, value,expected,err
            error stop 'Diebold-Mariano numerical mismatch'
        end if
        maxerr=max(maxerr,err)
        checks=checks+1
    end subroutine check_number
    subroutine require_invalid(out)
        type(diebold_mariano_results),intent(in) :: out !! expected non-success result
        if (out%status == 0) then
            print *, 'Invalid input accepted: ',trim(out%message)
            error stop 'Diebold-Mariano validation failure'
        end if
    end subroutine require_invalid
end program test_diebold_mariano
