! SPDX-License-Identifier: MIT
program glm_power_regularized_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: glm_power_fit_regularized, glm_power_regularized_results
    implicit none
    integer, parameter :: dp=real64
    type(glm_power_regularized_results) :: fit
    real(dp) :: y(10), x(10,2)
    y=[1.0_dp,1.1_dp,1.7_dp,1.4_dp,1.8_dp,2.1_dp,2.7_dp,2.5_dp,3.0_dp,3.4_dp]
    x(:,1)=[-2.0_dp,-1.5_dp,-1.0_dp,-0.5_dp,0.0_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp,2.5_dp]
    x(:,2)=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp]
    fit=glm_power_fit_regularized(y,x,'gamma',alpha_vector=[0.0_dp,0.05_dp,0.05_dp], &
        l1_wt=0.8_dp,add_intercept=.true.,refit=.true.)
    if (fit%status/=0) error stop fit%message
    print '(a,*(f12.6))','Penalized parameters:',fit%regularization%penalized_params
    print '(a,*(f12.6))','Refitted parameters: ',fit%params
    print '(a,es12.4)','KKT error: ',fit%regularization%kkt_inf_norm
    print '(a,*(f12.6))','Fixed-scale standard errors:',fit%bse
end program glm_power_regularized_example
