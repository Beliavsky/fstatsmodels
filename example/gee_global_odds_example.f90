! SPDX-License-Identifier: MIT
program gee_global_odds_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ordinal_gee_global_odds_fit, categorical_gee_results
    implicit none
    integer, parameter :: dp=real64, n=180
    type(categorical_gee_results) :: fit
    integer :: i, g(n), y(n)
    real(dp) :: x(n,1), latent
    ! Deterministic example with 45 clusters, each containing four measurements.
    do i=1,n
        g(i)=(i-1)/4+1
        x(i,1)=sin(real(17*i,dp))
        latent=0.35_dp*x(i,1)+0.8_dp*cos(real(7*g(i),dp))+sin(real(13*i,dp))
        y(i)=1
        if (latent> -0.4_dp) y(i)=2
        if (latent> 0.6_dp) y(i)=3
    end do
    fit=ordinal_gee_global_odds_fit(y,x,g)
    if (fit%status/=0) error stop fit%message
    print *, 'Coefficients: ',fit%params
    print *, 'Cluster robust SE: ',fit%bse
    print *, 'Global odds ratio: ',fit%odds_ratio
    print *, 'Crude odds ratio: ',fit%crude_odds_ratio
    print *, 'Maximum working covariance shrinkage: ',fit%max_shrinkage
end program gee_global_odds_example
