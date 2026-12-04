! SPDX-License-Identifier: MIT
program glm_power_weighted_regularized_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_power_fit_regularized, glm_power_regularized_results
    implicit none
    type(glm_power_regularized_results) :: fit
    real(dp) :: y(8), x(8,2), freq(8), prec(8)
    y=[1.0_dp,1.2_dp,1.4_dp,1.5_dp,1.7_dp,2.0_dp,2.3_dp,2.5_dp]
    x(:,1)=[-1.5_dp,-1.0_dp,-0.5_dp,0.0_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp]
    x(:,2)=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp]
    freq=[1.0_dp,2.0_dp,0.0_dp,1.5_dp,2.0_dp,1.0_dp,1.0_dp,3.0_dp]
    prec=[1.0_dp,0.8_dp,1.2_dp,1.0_dp,0.9_dp,1.5_dp,1.0_dp,1.2_dp]
    fit=glm_power_fit_regularized(y,x,'gamma',link='log',add_intercept=.true., &
        alpha_vector=[0.0_dp,0.04_dp,0.08_dp],l1_wt=0.8_dp, &
        freq_weights=freq,var_weights=prec,refit=.true.)
    if (fit%status/=0) error stop fit%message
    print '(a,*(f12.6))', 'Penalized parameters: ',fit%regularization%penalized_params
    print '(a,*(f12.6))', 'Refitted parameters:  ',fit%params
    print '(a,f12.6)', 'Effective sample size: ',fit%nobs_effective
    print '(a,f12.6)', 'Effective residual df: ',fit%df_resid
    print '(a,*(f12.6))', 'Fixed-scale standard errors: ',fit%bse
    if (fit%has_pearson_scale) print '(a,f12.6)', 'Pearson scale: ',fit%pearson_scale
end program glm_power_weighted_regularized_example
