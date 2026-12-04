program glm_gaussian_regularized_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_gaussian_fit_regularized, glm_power_regularized_results
    implicit none
    real(dp) :: x(10,2),y(10),freq(10),precision(10)
    type(glm_power_regularized_results) :: fit
    x(:,1)=[-1.0_dp,-0.8_dp,-0.6_dp,-0.4_dp,-0.2_dp,0.2_dp,0.4_dp,0.6_dp,0.8_dp,1.0_dp]
    x(:,2)=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp]
    y=exp(0.2_dp+0.5_dp*x(:,1))+[0.1_dp,-0.03_dp,0.01_dp,0.04_dp,-0.08_dp, &
        0.03_dp,0.02_dp,-0.04_dp,0.06_dp,-0.01_dp]
    freq=[1.0_dp,2.0_dp,1.5_dp,0.0_dp,2.0_dp,1.0_dp,1.0_dp,0.5_dp,1.0_dp,2.0_dp]
    precision=1.0_dp
    fit=glm_gaussian_fit_regularized(y,x,link='log',add_intercept=.true., &
        alpha_vector=[0.0_dp,0.03_dp,0.12_dp],l1_wt=0.8_dp,freq_weights=freq,var_weights=precision,refit=.true.)
    if (fit%status/=0) error stop trim(fit%message)
    print '(a,*(f12.6))','Penalized parameters: ',fit%regularization%penalized_params
    print '(a,*(f12.6))','Refitted parameters:  ',fit%params
    print '(a,f12.6)','Refitted dispersion:  ',fit%scale
    print '(a,*(f12.6))','Refitted standard errors: ',fit%bse
end program glm_gaussian_regularized_example
