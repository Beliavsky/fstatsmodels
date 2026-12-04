program glm_tweedie_links_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_tweedie, glm_power_results, binary_marginal_effects_results, &
        tweedie_loglike_obs
    implicit none
    real(dp) :: x(8,1), y(8), freq(8)
    type(glm_power_results) :: fit
    type(binary_marginal_effects_results) :: margins
    x(:,1)=[-2.0_dp,-1.5_dp,-1.0_dp,-0.5_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp]
    y=[0.0_dp,0.8_dp,0.9_dp,0.3_dp,1.1_dp,1.7_dp,1.0_dp,1.3_dp]
    freq=[1.0_dp,2.0_dp,1.0_dp,1.0_dp,2.0_dp,1.0_dp,1.0_dp,1.0_dp]
    fit=glm_tweedie(y,x,1.5_dp,link='power',link_power=-0.5_dp,add_intercept=.true., &
        freq_weights=freq,cov_type='HC0')
    if (fit%status/=0) error stop 'Tweedie fit failed'
    print *, 'Canonical Tweedie power-link coefficients:',fit%params
    print *, 'Pearson dispersion:',fit%scale
    print *, 'Exact log likelihood, AIC, BIC:',fit%llf,fit%aic,fit%bic_llf
    print *, 'Log mass at zero for first fitted mean:', &
        tweedie_loglike_obs(0.0_dp,fit%fittedvalues(1),1.5_dp,fit%scale)
    margins=fit%get_margeff()
    if (margins%status/=0) error stop 'Tweedie margins failed'
    print *, 'Average marginal effects:',margins%margeff
end program glm_tweedie_links_example
