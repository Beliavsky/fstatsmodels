! SPDX-License-Identifier: MIT
program glm_power_links_regularized_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_power_fit_regularized, glm_power_regularized_results
    implicit none
    real(dp) :: x(80,2), y(80), eta(80)
    integer :: i
    type(glm_power_regularized_results) :: fit

    do i=1,size(y)
        x(i,1)=real(i-40,dp)/40.0_dp
        x(i,2)=cos(real(i,dp))
        eta(i)=1.0_dp+0.35_dp*x(i,1)
        y(i)=(1.0_dp+0.1_dp*sin(real(i,dp)))/eta(i)
    end do
    ! Leave the inserted intercept unpenalized. Fit with the canonical link.
    fit=glm_power_fit_regularized(y,x,'gamma',link='inverse', &
        add_intercept=.true.,alpha_vector=[0.0_dp,0.01_dp,0.1_dp], &
        l1_wt=0.8_dp,refit=.true.)
    if (fit%status/=0) error stop trim(fit%message)
    print *, 'Penalized coefficients: ',fit%regularization%penalized_params
    print *, 'Retained columns: ',fit%regularization%selected
    print *, 'Refitted coefficients: ',fit%params
    print *, 'Penalized KKT residual: ',fit%regularization%kkt_inf_norm
    print *, 'Fixed-scale conditional standard errors: ',fit%bse
end program glm_power_links_regularized_example
