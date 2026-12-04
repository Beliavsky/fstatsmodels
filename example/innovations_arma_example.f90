! SPDX-License-Identifier: MIT
program innovations_arma_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: innovations, innovations_estimation_results
    implicit none
    real(dp) :: y(200), noise(200)
    type(innovations_estimation_results) :: fit
    integer :: t
    do t=1,size(y)
        noise(t)=sin(real(t*t,dp)*0.12345_dp)
    end do
    y(1)=noise(1)
    do t=2,size(y)
        y(t)=0.6_dp*y(t-1)+noise(t)+0.3_dp*noise(t-1)
    end do
    fit=innovations(y,ar_order=1,ma_order=1,m=17)
    if (fit%status/=0) error stop 'Innovations estimation failed'
    print *, 'AR: ',fit%ar_coefficients(1)
    print *, 'MA: ',fit%coefficients(1)
    print *, 'Innovation variance: ',fit%sigma2(2)
end program innovations_arma_example
