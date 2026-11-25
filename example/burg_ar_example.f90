! SPDX-License-Identifier: MIT
program burg_ar_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : burg_ar_fit, burg_ar_results
    implicit none
    integer :: i
    real(dp) :: observations(150)
    real(dp), allocatable :: forecast(:)
    type(burg_ar_results) :: fit

    observations(1:2)=[0.1_dp,0.5_dp]
    do i=3,size(observations)
        observations(i)=1.2_dp + 0.65_dp*observations(i-1) &
            - 0.2_dp*observations(i-2) + 0.7_dp*sin(3.1_dp*real(i,dp))
    end do
    fit=burg_ar_fit(observations,ar_order=2)
    if (fit%status/=0) error stop trim(fit%message)
    forecast=fit%forecast(5)
    print '(a,2f13.7)', 'Burg AR(2) coefficients: ',fit%ar
    print '(a,f13.7)', 'Estimated mean: ',fit%mean
    print '(a,f13.7)', 'Innovation variance: ',fit%sigma2
    print '(a,5f12.6)', 'Next five conditional forecasts: ',forecast
end program burg_ar_example
