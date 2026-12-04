! SPDX-License-Identifier: MIT
program tweedie_weighted_power_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: glm_tweedie, glm_power_results, estimate_tweedie_power, tweedie_power_result
    implicit none
    integer, parameter :: dp=real64, n=12
    real(dp) :: x(n,1),y(n),fw(n),vw(n),mu(n)
    type(glm_power_results) :: fit
    type(tweedie_power_result) :: power
    integer :: i
    ! Fit a log-link Tweedie model with a specified variance exponent and
    ! estimate dispersion from the deviance instead of Pearson chi-square.
    do i=1,n
        x(i,1)=real(2*i-n-1,dp)/real(n,dp)
    end do
    mu=exp(0.8_dp*x(:,1))
    fw=1.5_dp; fw(1)=0.0_dp
    vw=1.0_dp; vw(2::2)=1.2_dp
    y=mu*(1.0_dp+0.15_dp*(-1.0_dp)**[(i,i=1,n)])
    fit=glm_tweedie(y,x,1.5_dp,add_intercept=.true.,freq_weights=fw, &
        var_weights=vw,scale_type='dev')
    if (fit%status/=0) error stop 'Tweedie GLM fit failed'
    print *, 'Coefficients:',fit%params
    print *, 'Effective residual df:',fit%df_resid
    print *, 'Deviance dispersion:',fit%scale
    ! The power estimating equation always uses Pearson dispersion, even
    ! if the input GLM used deviance dispersion.
    power=estimate_tweedie_power(y,fit%fittedvalues,fit%df_resid, &
        low=0.0_dp,high=4.0_dp,freq_weights=fw,var_weights=vw)
    if (power%status==0) then
        print *, 'Estimated variance power:',power%power
        print *, 'Pearson dispersion at estimated power:',power%scale
    else
        print *, trim(power%message)
    end if
end program tweedie_weighted_power_example
