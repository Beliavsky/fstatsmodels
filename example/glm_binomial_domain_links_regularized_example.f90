! SPDX-License-Identifier: MIT
program glm_binomial_domain_links_regularized_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_regularized_results, glm_binomial_fit_regularized
    implicit none
    type(glm_regularized_results) :: fit
    real(dp) :: x(8,2),freq(8),grouped(8,2)
    x(:,1)=[-1.0_dp,-.5_dp,0.0_dp,.5_dp,1.0_dp,1.5_dp,2.0_dp,2.5_dp]
    x(:,2)=[0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp]
    grouped(:,1)=[1.0_dp,0.0_dp,2.0_dp,1.0_dp,2.0_dp,4.0_dp,2.0_dp,4.0_dp]
    grouped(:,2)=5.0_dp-grouped(:,1)
    freq=[1.0_dp,2.0_dp,1.0_dp,1.5_dp,1.0_dp,2.0_dp,1.0_dp,1.0_dp]
    fit=glm_binomial_fit_regularized(grouped,x,add_intercept=.true.,link='identity', &
        alpha_vector=[0.0_dp,.15_dp,.2_dp],l1_wt=.8_dp,freq_weights=freq,refit=.true.)
    if (fit%status/=0) error stop trim(fit%message)
    print *, 'Penalized coefficients:',fit%regularization%penalized_params
    print *, 'Selected-model coefficients:',fit%params
    print *, 'Refit standard errors:',fit%bse
    print *, 'Penalized KKT error:',fit%regularization%kkt_inf_norm
end program glm_binomial_domain_links_regularized_example
