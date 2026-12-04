! SPDX-License-Identifier: MIT
program glm_regularized_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_regularized_results, glm_poisson_fit_regularized, glm_binomial_fit_regularized
    implicit none
    type(glm_regularized_results) :: fit
    real(dp) :: x(8,2),counts(8),freq(8),expo(8),grouped(8,2)
    x(:,1)=[-1.0_dp,-.5_dp,0.0_dp,.5_dp,1.0_dp,1.5_dp,2.0_dp,2.5_dp]
    x(:,2)=[0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp]
    counts=[1.0_dp,0.0_dp,2.0_dp,1.0_dp,2.0_dp,4.0_dp,2.0_dp,4.0_dp]
    freq=[1.0_dp,2.0_dp,1.0_dp,1.5_dp,1.0_dp,2.0_dp,1.0_dp,1.0_dp]
    expo=1.0_dp+0.1_dp*x(:,1)
    fit=glm_poisson_fit_regularized(counts,x,add_intercept=.true.,alpha_vector=[0.0_dp,.15_dp,.2_dp], &
        l1_wt=.8_dp,freq_weights=freq,exposure=expo,refit=.true.)
    if (fit%status/=0) error stop trim(fit%message)
    print *, 'Poisson penalized coefficients:',fit%regularization%penalized_params
    print *, 'Poisson selected-model coefficients:',fit%params
    print *, 'Poisson selected indices:',fit%regularization%selected
    grouped(:,1)=counts
    grouped(:,2)=5.0_dp-counts
    fit=glm_binomial_fit_regularized(grouped,x,add_intercept=.true.,alpha_vector=[0.0_dp,.15_dp,.2_dp], &
        l1_wt=.8_dp,freq_weights=freq)
    if (fit%status/=0) error stop trim(fit%message)
    print *, 'Grouped binomial penalized coefficients:',fit%params
end program glm_regularized_example
