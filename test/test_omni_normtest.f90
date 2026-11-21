! SPDX-License-Identifier: MIT
program test_omni_normtest
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : omni_normtest, omni_normtest_results
    implicit none
    integer, parameter :: dp=real64
    type(omni_normtest_results) :: actual, expected_test
    type(omni_normtest_results), allocatable :: reduced(:)
    real(dp), allocatable :: sample(:)
    real(dp) :: reference(4), m(22,3), x(22), nan_value, max_error
    real(dp) :: scaled_tol, regular_max_error, extreme_max_error
    integer :: i, n, unit, ios, ncases, nchecks, status
    character(len=1024) :: fixture

    ncases=0
    nchecks=0
    max_error=0.0_dp
    regular_max_error=0.0_dp
    extreme_max_error=0.0_dp
    scaled_tol=5.0e-11_dp
    fixture='test/fixtures/omni_normtest_reference.dat'
    ios=0
    if (command_argument_count()>=1) call get_command_argument(1,fixture,status=ios)
    if (ios/=0.or.len_trim(fixture)==0) error stop 'Provide omnibus reference fixture'
    open(newunit=unit,file=trim(fixture),action='read',status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open omnibus reference fixture'
    do
        read(unit,*,iostat=ios) n
        if (ios<0) exit
        if (ios/=0.or.n<8) error stop 'Corrupt omnibus reference header'
        allocate(sample(n))
        read(unit,*,iostat=ios) sample
        if (ios/=0) error stop 'Corrupt omnibus sample data'
        read(unit,*,iostat=ios) reference
        if (ios/=0) error stop 'Corrupt omnibus reference results'
        scaled_tol=5.0e-11_dp
        if (maxval(abs(sample))>1.0e5_dp*(maxval(sample)-minval(sample))) &
            scaled_tol=1.0e-6_dp
        actual=omni_normtest(sample,status)
        if (status/=0.or.actual%status/=0) then
            print *, 'Nonzero status on reference case ',ncases+1,' n ',n,' status ',status
            error stop 'omni_normtest regression failure'
        end if
        call check(actual%statistic,reference(1),'K^2')
        call check(actual%pvalue,reference(2),'p-value')
        call check(actual%skew_z,reference(3),'skewness z')
        call check(actual%kurtosis_z,reference(4),'kurtosis z')
        ncases=ncases+1
        deallocate(sample)
    end do
    close(unit)
    if (ncases<1800) error stop 'Insufficient omnibus reference coverage'
    scaled_tol=5.0e-11_dp

    ! Verify both axis conventions and every field of each result.
    x=[(real(i,dp)*0.3_dp+sin(real(i,dp))*0.2_dp,i=1,22)]
    do i=1,3
        m(:,i)=x*real(i,dp)+real(i*i,dp)
    end do
    reduced=omni_normtest(m,status=status)
    if (status/=0.or.size(reduced)/=3) error stop 'Default matrix-axis mismatch'
    do i=1,3
        expected_test=omni_normtest(m(:,i))
        call compare_result(reduced(i),expected_test)
    end do
    reduced=omni_normtest(transpose(m),axis=2,status=status)
    if (status/=0.or.size(reduced)/=3) error stop 'Matrix row-axis mismatch'
    do i=1,3
        expected_test=omni_normtest(m(:,i))
        call compare_result(reduced(i),expected_test)
    end do
    reduced=omni_normtest(m,axis=3,status=status)
    if (status/=3.or.size(reduced)/=0) error stop 'Invalid axis not rejected'
    reduced=omni_normtest(m(:,1:0),status=status)
    if (status/=1.or.size(reduced)/=0) error stop 'Empty columns not diagnosed'
    reduced=omni_normtest(m(1:7,:),status=status)
    if (status/=1.or.size(reduced)/=3) error stop 'Short matrix not diagnosed'
    if (any([(reduced(i)%status/=1,i=1,3)])) error stop 'Short slice status incorrect'

    nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
    actual=omni_normtest(x(1:7),status)
    if (status/=1.or..not.ieee_is_nan(actual%statistic).or..not.ieee_is_nan(actual%pvalue)) &
        error stop 'n<8 must be undefined'
    actual=omni_normtest(x(1:0),status)
    if (status/=1) error stop 'Empty vector not diagnosed'
    actual=omni_normtest(spread(3.0_dp,1,22),status)
    if (status/=4.or..not.ieee_is_nan(actual%pvalue)) error stop 'Constant sample must be undefined'
    x(7)=nan_value
    actual=omni_normtest(x,status)
    if (status/=2.or..not.ieee_is_nan(actual%statistic)) error stop 'NaN input not diagnosed'
    m(4,2)=nan_value
    reduced=omni_normtest(m,status=status)
    if (status/=2.or.size(reduced)/=3) error stop 'Nonfinite matrix not diagnosed'
    if (reduced(1)%status/=0.or.reduced(2)%status/=2.or.reduced(3)%status/=0) &
        error stop 'Nonfinite per-slice status incorrect'

    ! Regression for the exact zero-skewness SciPy 1.17.0 convention.
    x=[(real(i,dp),i=0,21)]
    actual=omni_normtest(x,status)
    if (status/=0.or.actual%skew_z<=0.9_dp) error stop 'SciPy zero-skewness convention changed'

    print '(a,i0,a,i0,a,es12.4)', &
        'omni_normtest PASS: datasets=',ncases, ', numerical checks=',nchecks, &
        ', maximum scaled difference=',max_error
    print '(a,es12.4,a,es12.4)', &
        '    ordinary-scale max=',regular_max_error, ', large-offset stress max=',extreme_max_error
contains
    subroutine check(computed,reference_value,label)
        real(dp), intent(in) :: computed     !! Fortran statistic under test
        real(dp), intent(in) :: reference_value !! Python reference value
        character(len=*), intent(in) :: label !! Diagnostic name
        real(dp) :: scaled_error
        if (.not.ieee_is_finite(computed).or..not.ieee_is_finite(reference_value)) then
            print *, 'Nonfinite value at case ',ncases+1,': ',label
            error stop 'Nonfinite regression value'
        end if
        scaled_error=abs(computed-reference_value)/max(1.0_dp,abs(reference_value))
        max_error=max(max_error,scaled_error)
        if (scaled_tol<=5.0e-11_dp) then
            regular_max_error=max(regular_max_error,scaled_error)
        else
            extreme_max_error=max(extreme_max_error,scaled_error)
        end if
        nchecks=nchecks+1
        if (scaled_error>scaled_tol) then
            print *, 'Mismatch at reference case ',ncases+1,', ',label
            print *, 'Fortran =',computed, 'Python =',reference_value, 'scaled error =',scaled_error
            error stop 'omni_normtest mismatch'
        end if
    end subroutine check

    subroutine compare_result(result_a,result_b)
        type(omni_normtest_results), intent(in) :: result_a !! Matrix reduction result
        type(omni_normtest_results), intent(in) :: result_b !! Independent vector result
        if (result_a%status/=0.or.result_b%status/=0) error stop 'Unexpected matrix slice status'
        call check(result_a%statistic,result_b%statistic,'matrix K^2')
        call check(result_a%pvalue,result_b%pvalue,'matrix p-value')
        call check(result_a%skew_z,result_b%skew_z,'matrix skewness z')
        call check(result_a%kurtosis_z,result_b%kurtosis_z,'matrix kurtosis z')
    end subroutine compare_result
end program test_omni_normtest
