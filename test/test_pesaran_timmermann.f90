! SPDX-License-Identifier: MIT
program test_pesaran_timmermann
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_pesaran_timmermann, only : pesaran_timmermann, &
        pesaran_timmermann_test, pesaran_timmermann_results
    implicit none
    integer, parameter :: dp = real64
    type(pesaran_timmermann_results) :: fit, fit2, one_sided
    integer :: argc, unit, ios, ncases, icase, n, i, checks, npositive, nnegative
    character(len=256) :: fixture
    character(len=12) :: alternative
    real(dp) :: z, p, phat, pind, py, pz, v, w, variance
    real(dp) :: maximum_error, error, nan_value, inf_value
    real(dp), allocatable :: actual(:), predicted(:)

    argc = command_argument_count()
    if (argc > 0) then
        call get_command_argument(1, fixture)
    else
        fixture = 'test/fixtures/pesaran_timmermann_reference.dat'
    end if
    open(newunit=unit, file=trim(fixture), status='old', action='read', iostat=ios)
    if (ios /= 0) error stop 'Unable to open Pesaran-Timmermann fixture'
    read(unit,*,iostat=ios) ncases
    if (ios /= 0 .or. ncases < 1) error stop 'Invalid fixture header'
    maximum_error = 0.0_dp
    checks = 0
    npositive = 0
    nnegative = 0
    do icase=1,ncases
        read(unit,*,iostat=ios) n, alternative, z, p, phat, pind, py, pz, v, w, variance
        if (ios /= 0 .or. n < 2) error stop 'Invalid PT reference case'
        allocate(actual(n),predicted(n))
        do i=1,n
            read(unit,*,iostat=ios) actual(i),predicted(i)
            if (ios /= 0) error stop 'Invalid PT reference data'
        end do
        fit = pesaran_timmermann(actual, predicted, alternative=alternative)
        if (fit%status /= 0) then
            print *, 'Test failed at case ',icase,trim(fit%message)
            error stop 'Valid PT case rejected'
        end if
        if (fit%nobs /= n .or. fit%alternative /= alternative) error stop 'PT metadata mismatch'
        if (fit%n_correct /= count((actual>0.0_dp) .eqv. (predicted>0.0_dp))) error stop 'Correct count'
        if (fit%n_actual_positive /= count(actual>0.0_dp)) error stop 'Actual positive count'
        if (fit%n_predicted_positive /= count(predicted>0.0_dp)) error stop 'Predicted positive count'
        call check_number('statistic',fit%statistic,z)
        call check_number('pvalue',fit%pvalue,p)
        call check_number('accuracy',fit%p_hat,phat)
        call check_number('independent accuracy',fit%p_ind,pind)
        call check_number('actual positive rate',fit%p_y,py)
        call check_number('predicted positive rate',fit%p_z,pz)
        call check_number('null variance component',fit%v_hat,v)
        call check_number('variance adjustment',fit%w_hat,w)
        call check_number('null variance',fit%variance,variance)
        if (mod(icase,7)==0) then
            fit2=pesaran_timmermann_test(actual,predicted,alternative)
            if (fit2%status/=0) error stop 'PT alias failed'
            call check_number('alias statistic',fit2%statistic,fit%statistic)
            call check_number('alias pvalue',fit2%pvalue,fit%pvalue)
            ! Symmetry in the two data series.
            fit2=pesaran_timmermann(predicted,actual,alternative=alternative)
            if (fit2%status/=0) error stop 'PT symmetry failed'
            call check_number('symmetric statistic',fit2%statistic,fit%statistic)
            call check_number('symmetric pvalue',fit2%pvalue,fit%pvalue)
        end if
        if (fit%statistic>0.0_dp) npositive=npositive+1
        if (fit%statistic<0.0_dp) nnegative=nnegative+1
        deallocate(actual,predicted)
    end do
    close(unit)
    if (npositive<1 .or. nnegative<1) error stop 'Reference cases missing both directions'

    ! Known balanced 2x2 table: prediction and realization independent.
    fit=pesaran_timmermann([1.0_dp,1.0_dp,-1.0_dp,-1.0_dp], &
        [1.0_dp,-1.0_dp,1.0_dp,-1.0_dp])
    if (fit%status/=0) error stop 'Balanced independent table rejected'
    call check_number('balanced PT z',fit%statistic,0.0_dp)
    call check_number('balanced PT p',fit%pvalue,1.0_dp)
    call check_number('balanced PT var',fit%variance,0.0625_dp)

    ! Correct directions all the time -> positive statistic; all wrong -> negative.
    fit=pesaran_timmermann([1.0_dp,1.0_dp,-1.0_dp,-1.0_dp], &
        [1.0_dp,1.0_dp,-1.0_dp,-1.0_dp], alternative='larger')
    one_sided=fit
    call check_number('perfect PT z',fit%statistic,2.0_dp)
    fit2=pesaran_timmermann([1.0_dp,1.0_dp,-1.0_dp,-1.0_dp], &
        [-1.0_dp,-1.0_dp,1.0_dp,1.0_dp], alternative='smaller')
    call check_number('reversed PT z',fit2%statistic,-2.0_dp)
    call check_number('one-sided tails',fit2%pvalue,one_sided%pvalue)
    ! Zeros are nonpositive rather than a third class.
    fit=pesaran_timmermann([0.0_dp,1.0_dp,-1.0_dp,2.0_dp], &
        [0.0_dp,-1.0_dp,0.0_dp,1.0_dp])
    if (fit%status/=0 .or. fit%n_correct/=3) error stop 'Zero sign convention is wrong'

    nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
    inf_value=ieee_value(0.0_dp,ieee_positive_inf)
    call require_status(pesaran_timmermann([1.0_dp],[1.0_dp]),1)
    call require_status(pesaran_timmermann([real(dp)::],[real(dp)::]),1)
    call require_status(pesaran_timmermann([1.0_dp,2.0_dp],[1.0_dp]),1)
    call require_status(pesaran_timmermann([1.0_dp,nan_value],[1.0_dp,2.0_dp]),1)
    call require_status(pesaran_timmermann([1.0_dp,2.0_dp],[inf_value,2.0_dp]),1)
    call require_status(pesaran_timmermann([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],alternative='greater'),1)
    call require_status(pesaran_timmermann([1.0_dp,2.0_dp],[1.0_dp,2.0_dp],alternative=''),1)
    call require_status(pesaran_timmermann([1.0_dp,1.0_dp,-1.0_dp], &
        [1.0_dp,1.0_dp,1.0_dp]),2)
    call require_status(pesaran_timmermann([0.0_dp,0.0_dp,0.0_dp], &
        [0.0_dp,-1.0_dp,-2.0_dp]),2)
    write(*,'(a,i0,a,i0,a,es12.4)') &
        'Pesaran-Timmermann cases: ', ncases, ', comparisons: ',checks, &
        ', max scaled error: ', maximum_error
contains
    subroutine check_number(label,value,expected)
        character(len=*), intent(in) :: label          !! quantity being checked
        real(dp), intent(in) :: value                 !! Fortran result
        real(dp), intent(in) :: expected              !! independent SciPy reference
        error=abs(value-expected)/max(1.0_dp,abs(expected))
        if (error>1.0e-11_dp) then
            print *, 'PT failure: ',icase,trim(label),value,expected,error
            error stop 'PT numerical mismatch'
        end if
        maximum_error=max(maximum_error,error)
        checks=checks+1
    end subroutine check_number
    subroutine require_status(out,expected)
        type(pesaran_timmermann_results), intent(in) :: out !! evaluated result
        integer, intent(in) :: expected                    !! expected nonzero status
        if (out%status /= expected) then
            print *, 'unexpected status: ',out%status,trim(out%message)
            error stop 'PT input validation failure'
        end if
    end subroutine require_status
end program test_pesaran_timmermann
