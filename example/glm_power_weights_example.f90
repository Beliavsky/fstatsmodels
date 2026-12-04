! SPDX-License-Identifier: MIT
program glm_power_weights_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_gamma, glm_power_results
    implicit none
    real(dp) :: x(8,1), y(8), frequency(8), precision(8)
    type(glm_power_results) :: fit
    x(:,1)=[-1.0_dp,-0.6_dp,-0.3_dp,0.0_dp,0.2_dp,0.5_dp,0.7_dp,1.0_dp]
    y=[1.0_dp,1.3_dp,1.1_dp,1.2_dp,1.7_dp,1.4_dp,1.5_dp,1.6_dp]
    frequency=[2.0_dp,1.0_dp,3.0_dp,0.0_dp,2.0_dp,1.0_dp,1.0_dp,4.0_dp]
    precision=[1.0_dp,2.0_dp,1.0_dp,1.0_dp,0.5_dp,1.0_dp,2.0_dp,1.0_dp]
    fit=glm_gamma(y,x,link='log',add_intercept=.true., &
        freq_weights=frequency,var_weights=precision)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'weighted Gamma fit'
    end if
    print *, 'Parameters:',fit%params
    print *, 'Standard errors:',fit%bse
    print *, 'Effective nobs:',fit%nobs_effective
    print *, 'Residual df:',fit%df_resid
    print *, 'Pearson dispersion:',fit%scale
end program glm_power_weights_example
