! SPDX-License-Identifier: MIT
program glm_gaussian_ridge_scale_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_gaussian_fit_regularized,glm_power_regularized_results
    implicit none
    real(dp) :: x(8,1),y(8),freq(8)
    type(glm_power_regularized_results) :: fit
    x(:,1)=[-1.0_dp,-0.7_dp,-0.4_dp,-0.1_dp,0.1_dp,0.4_dp,0.7_dp,1.0_dp]
    y=[0.7_dp,0.55_dp,1.0_dp,0.9_dp,1.2_dp,1.25_dp,1.2_dp,1.65_dp]
    freq=[1.0_dp,1.5_dp,2.0_dp,1.0_dp,1.0_dp,2.0_dp,1.5_dp,1.0_dp]
    fit=glm_gaussian_fit_regularized(y,x,add_intercept=.true., &
        alpha_vector=[0.0_dp,0.15_dp],l1_wt=0.0_dp, &
        freq_weights=freq,estimate_scale=.true.)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'Estimated-scale Gaussian ridge failed'
    end if
    print *, 'Parameters: ',fit%params
    print *, 'Estimated Pearson dispersion: ',fit%scale
    print *, 'Effective residual df: ',fit%df_resid
    print *, 'Gaussian log likelihood at estimated scale: ',fit%llf
    print *, 'Score-equation KKT residual: ',fit%regularization%kkt_inf_norm
end program glm_gaussian_ridge_scale_example
