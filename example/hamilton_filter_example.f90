! SPDX-License-Identifier: MIT
program hamilton_filter_example
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels, only : hamilton_filter, filter_results, filter_results_2d
    implicit none
    integer, parameter :: dp = real64
    integer :: i
    real(dp) :: y(144), multivar(144,2)
    type(filter_results) :: fit
    type(filter_results_2d) :: both

    do i = 1, 144
        y(i) = 100.0_dp + 0.17_dp*real(i,dp) + &
            2.0_dp*sin(2.0_dp*acos(-1.0_dp)*real(i,dp)/18.0_dp)
    end do
    multivar(:,1) = y
    multivar(:,2) = 5.0_dp + 0.1_dp*y + 0.6_dp*cos( &
        [(real(i,dp)/6.0_dp,i=1,144)])

    fit = hamilton_filter(y, h=8, p=4)
    both = hamilton_filter(multivar, h=8, p=4)
    if (fit%status /= 0 .or. both%status /= 0) error stop 'Hamilton filter failed'
    if (fit%first_index /= 12 .or. fit%last_index /= 144) error stop 'Hamilton alignment failed'
    if (.not. all(ieee_is_nan(fit%cycle(:11)))) error stop 'Hamilton NaN padding failed'
    if (abs(fit%trend(100) + fit%cycle(100) - y(100)) > 1.0e-10_dp) &
        error stop 'Hamilton reconstruction failed'
    if (maxval(abs(both%trend(12:,1)-fit%trend(12:))) > 1.0e-10_dp) &
        error stop 'Multivariate Hamilton mismatch'

    print '(a,i0,a,2f14.8)', 'First valid observation: ',fit%first_index, &
        '  trend / cycle at t=100:',fit%trend(100),fit%cycle(100)
    print '(a,2f14.8)', 'Second series trend / cycle at t=100:', &
        both%trend(100,2),both%cycle(100,2)
end program hamilton_filter_example
