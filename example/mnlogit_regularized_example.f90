! SPDX-License-Identifier: MIT
program mnlogit_regularized_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: mnlogit_fit_regularized, mnlogit_results
    implicit none
    integer, parameter :: dp=real64, n=18
    type(mnlogit_results) :: fit
    integer :: y(n),i
    real(dp) :: x(n,2)
    real(dp), allocatable :: prob(:,:)
    do i=1,n
        y(i)=mod(i,3)
        x(i,1)=real(i-9,dp)/5.0_dp+0.6_dp*real(y(i),dp)
        x(i,2)=sin(real(i,dp))
    end do
    ! Unpenalized intercept for each of the two nonreference categories.
    fit=mnlogit_fit_regularized(y,x,add_intercept=.true.,l1_wt=0.7_dp, &
        alpha_vector=[0.0_dp,0.06_dp,0.06_dp,0.0_dp,0.06_dp,0.06_dp],refit=.true.)
    if (fit%status/=0) error stop fit%message
    print *, 'Coefficients (category-major):',fit%params
    print *, 'Selected coefficient indices:',fit%regularization%selected
    print *, 'Penalized coefficients:',fit%regularization%penalized_params
    print *, 'KKT infinity norm:',fit%regularization%kkt_inf_norm
    print *, 'Selected-model standard errors:',fit%bse
    prob=fit%predict(x(1:1,:))
    print *, 'Predicted probabilities:',prob
end program mnlogit_regularized_example
