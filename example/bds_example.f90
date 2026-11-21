! SPDX-License-Identifier: MIT
program bds_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : bds_results, bds, bds_values
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(150)
    real(dp), allocatable :: statistics(:), pvalues(:)
    integer :: i, m, status
    type(bds_results) :: fit

    x(1) = 0.27_dp
    do i = 2, size(x)
        x(i) = 3.89_dp*x(i-1)*(1.0_dp-x(i-1))
    end do
    fit = bds(x, max_dim=4, distance=1.5_dp)
    if (fit%status /= 0) then
        print '(a,a)', 'BDS error: ', trim(fit%message)
        error stop 1
    end if
    print '(a,i0,a,f9.6)', 'BDS nobs=', fit%nobs, ', epsilon=', fit%epsilon
    do m = 2, fit%max_dim
        print '(a,i0,a,f12.6,a,es12.4)', 'm=', m, ', z=', &
            fit%statistic(m-1), ', p=', fit%pvalue(m-1)
    end do
    call bds_values(x, statistics, pvalues, max_dim=4, status=status)
    if (status /= 0 .or. any(abs(statistics - fit%statistic) > 1.0e-12_dp)) error stop 2
end program bds_example
