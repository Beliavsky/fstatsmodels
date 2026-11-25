! SPDX-License-Identifier: MIT
program glm_power_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : glm_gamma_log, glm_inverse_gaussian_log, glm_tweedie_log, glm_power_results
    implicit none
    integer, parameter :: dp=real64, n=80
    real(dp) :: x(n,2), y(n), z(n), off(n), exposure(n), v
    integer :: i
    type(glm_power_results) :: fit
    do i=1,n
        x(i,1)=1.0_dp
        x(i,2)=(real(i,dp)-40.5_dp)/40.0_dp
        off(i)=0.02_dp*sin(real(i,dp))
        exposure(i)=0.7_dp+0.006_dp*real(i,dp)
        v=exp(0.2_dp+0.35_dp*x(i,2)+off(i)+log(exposure(i)))
        y(i)=v*(0.85_dp+0.12_dp*sin(0.6_dp*real(i,dp)))
        z(i)=v*max(0.0_dp,0.8_dp+0.32_dp*sin(real(i,dp)*0.2_dp))
    end do
    fit=glm_gamma_log(y,x,offset=off,exposure=exposure)
    if (fit%status/=0) error stop 'Gamma log GLM failed'
    print '(a,2f11.5,a,f10.5)', 'Gamma coefficients: ',fit%params,' dispersion=',fit%scale
    fit=glm_inverse_gaussian_log(y,x,offset=off,exposure=exposure)
    if (fit%status/=0) error stop 'Inverse Gaussian log GLM failed'
    print '(a,2f11.5,a,f10.5)', 'Inverse Gaussian coefficients: ',fit%params,' dispersion=',fit%scale
    fit=glm_tweedie_log(z,x,var_power=1.5_dp,offset=off,exposure=exposure)
    if (fit%status/=0) error stop 'Tweedie log GLM failed'
    print '(a,2f11.5,a,f10.5)', 'Tweedie coefficients: ',fit%params,' dispersion=',fit%scale
end program glm_power_example
