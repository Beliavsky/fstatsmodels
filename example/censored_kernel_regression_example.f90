! SPDX-License-Identifier: MIT
program censored_kernel_regression_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : censored_kernel_fit, censored_kernel_cv, censored_kernel_results, &
        censored_kernel_cv_results
    implicit none
    type(censored_kernel_results) :: fit
    type(censored_kernel_cv_results) :: cv
    real(dp) :: x(12), latent(12), observed(12)
    integer :: i
    x=[(real(i-1,dp)/2.0_dp,i=1,12)]
    latent=0.6_dp+0.45_dp*x+0.12_dp*sin(2.0_dp*x)
    observed=min(latent,2.4_dp)
    fit=censored_kernel_fit(observed,x,0.7_dp,censor_value=2.4_dp, &
        reg_type='ll',xvals=[0.6_dp,1.8_dp,3.0_dp])
    if (fit%status/=0) error stop trim(fit%message)
    cv=censored_kernel_cv(observed,x,0.7_dp,censor_value=2.4_dp)
    if (cv%status/=0) error stop trim(cv%message)
    print '(a,3f10.5)', 'Predicted means: ',fit%mean
    print '(a,3f10.5)', 'Local slopes:    ',fit%marginal_effects(:,1)
    print '(a,f10.6)', 'Leave-one-out CV:',cv%cv_ls
    print '(a,f8.4)', 'Sum of KM masses: ',sum(fit%censor_weights)
end program censored_kernel_regression_example
