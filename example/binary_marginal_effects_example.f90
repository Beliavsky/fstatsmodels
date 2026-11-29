program binary_marginal_effects_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: glm_binomial, glm_results, probit_fit, discrete_results, binary_marginal_effects_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(12,2),y(12)
    type(glm_results) :: logit
    type(discrete_results) :: probit
    type(binary_marginal_effects_results) :: me
    x(:,1)=[-2.0_dp,-1.5_dp,-1.0_dp,-0.5_dp,0.0_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp,2.5_dp,3.0_dp,3.5_dp]
    x(:,2)=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp]
    y=[0.0_dp,0.0_dp,1.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp]
    logit=glm_binomial(y,x,add_intercept=.true.)
    if (logit%status/=0) error stop logit%message
    me=logit%get_margeff(dummy=.true.)
    if (me%status/=0) error stop me%message
    print *, 'Logit average effects:',me%margeff
    print *, 'Standard errors:',me%margeff_se
    probit=probit_fit(y,x,add_intercept=.true.)
    if (probit%status/=0) error stop probit%message
    me=probit%get_margeff(at='mean',dummy=.true.)
    if (me%status/=0) error stop me%message
    print *, 'Probit effects at means:',me%margeff
    print *, '95% CI lower:',me%lower
    print *, '95% CI upper:',me%upper
end program binary_marginal_effects_example
