! SPDX-License-Identifier: MIT
program innovations_estimator_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : innovations, innovations_estimation_results
    implicit none
    integer, parameter :: dp = real64
    integer :: order
    real(dp), parameter :: y(22) = [ &
        2.1_dp,1.3_dp,2.6_dp,1.8_dp,2.9_dp,1.4_dp,1.9_dp,2.7_dp, &
        3.1_dp,1.6_dp,2.5_dp,2.0_dp,1.7_dp,2.8_dp,2.2_dp,3.0_dp, &
        2.3_dp,2.6_dp,1.5_dp,2.4_dp,1.9_dp,2.7_dp ]
    type(innovations_estimation_results) :: fit

    fit = innovations(y,ma_order=4)
    if (fit%status /= 0) error stop 'Innovations MA estimation failed'
    do order=0,fit%ma_order
        print '(a,i0,a,f12.6)', 'MA(',order,') innovation variance:',fit%sigma2(order+1)
        print '(a,*(f12.6,1x))', '  MA coefficients:',fit%ma(order+1,1:order)
    end do
end program innovations_estimator_example
