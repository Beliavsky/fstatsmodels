program glm_gaussian_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_gaussian, glm_power_results, binary_marginal_effects_results
    implicit none
    real(dp) :: x(10,1),y(10),freq(10),precision(10)
    type(glm_power_results) :: fit
    type(binary_marginal_effects_results) :: margins
    x(:,1)=[-1.0_dp,-0.8_dp,-0.6_dp,-0.4_dp,-0.2_dp,0.2_dp,0.4_dp,0.6_dp,0.8_dp,1.0_dp]
    y=[0.51_dp,0.70_dp,0.61_dp,0.82_dp,0.85_dp,1.08_dp,1.13_dp,1.20_dp,1.31_dp,1.49_dp]
    freq=[1.0_dp,2.0_dp,1.0_dp,0.5_dp,2.0_dp,1.0_dp,0.0_dp,1.0_dp,2.0_dp,1.0_dp]
    precision=1.0_dp+0.2_dp*x(:,1)
    fit=glm_gaussian(y,x,link='log',add_intercept=.true.,freq_weights=freq,var_weights=precision,cov_type='HC0')
    if (fit%status/=0) error stop 'Gaussian log fit failed'
    margins=fit%get_margeff()
    if (margins%status/=0) error stop 'Gaussian margins failed'
    print *, 'Log-link coefficients:',fit%params
    print *, 'Robust standard errors:',fit%bse
    print *, 'Estimated dispersion:',fit%scale
    print *, 'Average marginal effect:',margins%margeff
    fit=glm_gaussian(-y,x,link='inverse',add_intercept=.true.)
    if (fit%status/=0) error stop 'Gaussian inverse fit failed'
    print *, 'Negative-mean inverse-link coefficients:',fit%params
end program glm_gaussian_example
