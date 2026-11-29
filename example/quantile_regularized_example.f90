! SPDX-License-Identifier: MIT
program quantile_regularized_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: quantreg_fit_regularized, quantreg_regularized_results
    implicit none
    integer, parameter :: dp=real64, n=80
    real(dp) :: x(n,3), y(n)
    type(quantreg_regularized_results) :: fit
    integer :: i
    do i=1,n
        x(i,1)=sin(0.21_dp*real(i,dp))
        x(i,2)=cos(0.73_dp*real(i,dp))
        x(i,3)=sin(1.91_dp*real(i,dp))
        y(i)=1.5_dp+0.8_dp*x(i,1)-0.45_dp*x(i,2)+0.3_dp*cos(1.31_dp*real(i,dp))
    end do
    ! Penalty vector includes the automatically added, unpenalized intercept.
    fit=quantreg_fit_regularized(y,x,alpha_vector=[0.0_dp,0.08_dp,0.08_dp,0.08_dp], &
        q=0.75_dp,l1_wt=0.8_dp,add_intercept=.true.,refit=.true.)
    if (fit%status/=0) error stop fit%message
    print *, 'Penalized coefficients:',fit%penalized_params
    print *, 'Selected coefficients:',fit%selected
    print *, 'Refitted coefficients:',fit%params
    print *, 'Penalized objective:',fit%objective
    print *, 'Primal-dual gap:',fit%duality_gap
end program quantile_regularized_example
