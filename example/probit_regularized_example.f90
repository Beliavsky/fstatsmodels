! SPDX-License-Identifier: MIT
program probit_regularized_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: probit_fit_regularized, discrete_results
    implicit none
    integer, parameter :: dp=real64, n=12
    real(dp) :: x(n,2),y(n)
    type(discrete_results) :: fit
    x(:,1)=[-2.0_dp,-1.7_dp,-1.4_dp,-1.1_dp,-0.8_dp,-0.4_dp,0.0_dp,0.4_dp,0.8_dp,1.2_dp,1.6_dp,2.0_dp]
    x(:,2)=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp]
    y=[0.0_dp,0.0_dp,1.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp]
    ! Do not penalize the automatically inserted intercept.
    fit=probit_fit_regularized(y,x,alpha_vector=[0.0_dp,0.1_dp,0.1_dp], &
        l1_wt=0.8_dp,add_intercept=.true.,refit=.true.)
    if (fit%status/=0) error stop fit%message
    print *, 'Penalized coefficients:',fit%regularization%penalized_params
    print *, 'Refitted coefficients:',fit%params
    print *, 'Selected indices:',fit%regularization%selected
    print *, 'KKT infinity norm:',fit%regularization%kkt_inf_norm
    print *, 'Fitted probabilities:',fit%predict(x)
end program probit_regularized_example
