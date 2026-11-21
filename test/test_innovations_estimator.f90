! SPDX-License-Identifier: MIT
program test_innovations_estimator
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : innovations, innovations_ma_fit, &
        innovations_estimation_results
    implicit none
    integer, parameter :: dp = real64
    integer :: u, ncases, n, q, dm, i, j, k, failures, comparisons
    real(dp) :: max_scaled_error, err, tolerance, value_nan
    real(dp), allocatable :: y(:), acov_expected(:), sigma_expected(:), ma_expected(:,:), coeff(:)
    type(innovations_estimation_results) :: fit, check

    failures = 0
    comparisons = 0
    max_scaled_error = 0.0_dp
    tolerance = 4.0e-10_dp
    open(newunit=u,file='test/fixtures/innovations_estimator_reference.dat',action='read',status='old')
    read(u,*) ncases
    do i = 1, ncases
        read(u,*) n,q,dm
        allocate(y(n),acov_expected(q+1),sigma_expected(q+1),ma_expected(q+1,q))
        read(u,*) y
        read(u,*) acov_expected
        read(u,*) sigma_expected
        do j = 1,q+1
            if (q > 0) read(u,*) ma_expected(j,:)
        end do
        fit = innovations(y,ma_order=q,demean=(dm == 1))
        if (fit%status /= 0) then
            print *, 'FAIL case:',i,trim(fit%message)
            failures = failures+1
        else
            if (fit%nobs /= n .or. fit%ma_order /= q) failures = failures+1
            if (any(shape(fit%ma) /= [q+1,q])) failures = failures+1
            if (size(fit%sigma2) /= q+1) failures = failures+1
            do j = 1,q+1
                call check_near(fit%acov(j),acov_expected(j))
                call check_near(fit%sigma2(j),sigma_expected(j))
                do k = 1,q
                    call check_near(fit%ma(j,k),ma_expected(j,k))
                end do
                coeff = fit%coefficients(j-1)
                if (size(coeff) /= j-1) then
                    failures = failures+1
                else
                    do k = 1,j-1
                        call check_near(coeff(k),ma_expected(j,k))
                    end do
                end if
            end do
            if (mod(i,17)==0) then
                check=innovations_ma_fit(y,ma_order=q,demean=(dm==1))
                if (check%status /= 0) then
                    failures=failures+1
                else
                    do j = 1,q+1
                        call check_near(check%sigma2(j),sigma_expected(j))
                    end do
                end if
            end if
        end if
        deallocate(y,acov_expected,sigma_expected,ma_expected)
    end do
    close(u)

    fit = innovations([1.0_dp,2.0_dp,3.0_dp])
    if (fit%status /= 0 .or. fit%ma_order /= 0) failures=failures+1
    if (size(fit%sigma2) /= 1 .or. size(fit%ma) /= 0) failures=failures+1
    fit = innovations([1.0_dp])
    if (fit%status == 0) failures=failures+1
    fit = innovations([2.0_dp,2.0_dp,2.0_dp],ma_order=1)
    if (fit%status == 0) failures=failures+1
    fit = innovations([1.0_dp,2.0_dp],ma_order=-1)
    if (fit%status == 0) failures=failures+1
    fit = innovations([1.0_dp,2.0_dp],ma_order=2)
    if (fit%status == 0) failures=failures+1
    value_nan = ieee_value(0.0_dp,ieee_quiet_nan)
    fit = innovations([1.0_dp,value_nan,2.0_dp],ma_order=1)
    if (fit%status == 0) failures=failures+1
    if (size(fit%coefficients(99)) /= 0) failures=failures+1
    print *, 'Innovations MA reference cases:',ncases
    print *, 'Numerical comparisons:',comparisons
    print *, 'Maximum scaled difference:',max_scaled_error
    print *, 'Validation failures:',failures
    if (failures /= 0) error stop 'Innovations estimation tests failed'
contains
    subroutine check_near(actual, expected)
        real(dp), intent(in) :: actual    !! result calculated by Fortran
        real(dp), intent(in) :: expected  !! Python statsmodels reference value
        err = abs(actual-expected)/(1.0_dp+abs(expected))
        if (err > tolerance) then
            failures = failures+1
            if (failures < 10) print *, 'Difference',actual,expected,err
        end if
        max_scaled_error = max(max_scaled_error,err)
        comparisons = comparisons+1
    end subroutine check_near
end program test_innovations_estimator
