program discretized_mle_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : discretized_count, discretized_count_model, &
        discretized_model_fit, discretized_model_fit_results, &
        count_distribution_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: observations(*) = [0,1,2,1,3,2,1,0,2,3,4,2, &
        1,5,3,2,0,1,4,3,2,1,2,4,3,3,1,0,6,2,4,3,2,1,5,2]
    type(discretized_count_model) :: model
    type(discretized_model_fit_results) :: fit
    type(count_distribution_results) :: predictions

    model=discretized_count('gamma',shape=[1.0_dp],scale=1.0_dp)
    if (model%status/=0) error stop 'Could not initialize gamma distribution'
    fit=discretized_model_fit(observations,model)
    if (fit%status/=0 .or. .not.fit%converged) error stop 'Gamma MLE failed'
    predictions=fit%predict(8)
    if (predictions%status/=0) error stop 'Fitted probabilities failed'

    print '(a,2f12.6)','Estimated gamma shape and scale: ',fit%params
    print '(a,f12.5)','Maximized log likelihood: ',fit%llf
    print '(a,2f12.5)','AIC and BIC: ',fit%aic,fit%bic
    if (fit%has_covariance) print '(a,2f12.6)','Approx. standard errors: ',fit%bse
    print '(a)','Predicted count probabilities for k=0,...,7:'
    print '(8f10.6)',predictions%pmf
end program discretized_mle_example
