! SPDX-License-Identifier: MIT
program glm_cov_scaling_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_results, glm_regularized_results, glm_poisson, glm_poisson_fit_regularized
    implicit none
    real(dp) :: x(48,2), y(48), sf
    integer :: group(48), period(48), i
    type(glm_results) :: ordinary
    type(glm_regularized_results) :: selected
    do i=1,48
        group(i)=(i-1)/6+1
        period(i)=mod(i-1,6)
        x(i,1)=real(mod(i,11),dp)/10.0_dp
        x(i,2)=real(mod(5*i,13),dp)/12.0_dp
        y(i)=real(mod(3*i,7)+1,dp)
    end do
    sf=47.0_dp/45.0_dp
    ordinary=glm_poisson(y,x,add_intercept=.true.,cov_type='cluster',groups=group, &
        scaling_factor=sf,use_t=.true.)
    if (ordinary%status/=0) error stop ordinary%message
    print *, 'Ordinary coefficients:',ordinary%params
    print *, 'Scaled cluster standard errors:',ordinary%bse
    print *, 'Covariance multiplier:',ordinary%scaling_factor
    selected=glm_poisson_fit_regularized(y,x,add_intercept=.true., &
        alpha_vector=[0.0_dp,0.001_dp,10000.0_dp],l1_wt=0.8_dp,refit=.true., &
        cov_type='hac-groupsum',time=period,hac_lags=2,scaling_factor=sf,use_t=.true.)
    if (selected%status/=0) error stop selected%message
    print *, 'Selected coefficients:',selected%regularization%selected
    print *, 'Driscoll-Kraay refit standard errors:',selected%bse
    print *, 'Reference df:',selected%df_resid_inference
end program glm_cov_scaling_example
