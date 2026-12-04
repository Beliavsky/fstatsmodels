! SPDX-License-Identifier: MIT
program glm_nb_regularized_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_nb_regularized_results, glm_negative_binomial_fit_regularized
    implicit none
    type(glm_nb_regularized_results) :: fit
    real(dp) :: x(12,2),y(12),freq(12)
    integer :: i
    do i=1,size(y)
        x(i,1)=real(i-6,dp)/6.0_dp
        x(i,2)=real(mod(i,3)-1,dp)
    end do
    y=[1.0_dp,0.0_dp,2.0_dp,1.0_dp,2.0_dp,3.0_dp,1.0_dp,3.0_dp,4.0_dp,2.0_dp,5.0_dp,4.0_dp]
    freq=1.0_dp
    freq(2)=0.0_dp
    freq(3)=1.5_dp
    fit=glm_negative_binomial_fit_regularized(y,x,alpha=0.6_dp,add_intercept=.true., &
        alpha_vector=[0.0_dp,0.04_dp,0.15_dp],l1_wt=0.8_dp,freq_weights=freq,refit=.true.)
    if (fit%status/=0) error stop 'NB2 regularized fit failed'
    print *, 'Fixed alpha:',fit%alpha
    print *, 'Penalized coefficients:',fit%regularization%penalized_params
    print *, 'Selected coefficients:',fit%regularization%selected
    print *, 'Refitted coefficients:',fit%params
    print *, 'Refitted standard errors:',fit%bse
    print *, 'Penalized KKT residual:',fit%regularization%kkt_inf_norm
end program glm_nb_regularized_example
