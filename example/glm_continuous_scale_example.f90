! SPDX-License-Identifier: MIT
program glm_continuous_scale_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_gamma, glm_inverse_gaussian, glm_power_results, &
        glm_fit_constrained_general, glm_general_constrained_results
    implicit none
    type(glm_power_results) :: fit
    type(glm_general_constrained_results) :: restricted
    real(dp) :: x(10,1),y(10),fw(10),vw(10),r(1,2),q(1)
    integer :: i
    x(:,1)=[(0.1_dp*real(i,dp),i=1,10)]
    y=[1.2_dp,1.1_dp,1.3_dp,1.45_dp,1.35_dp,1.4_dp,1.6_dp,1.55_dp,1.8_dp,1.7_dp]
    fw=1.0_dp; fw(2)=0.5_dp; fw(4)=2.0_dp
    vw=1.0_dp; vw(6)=1.5_dp
    fit=glm_gamma(y,x,link='log',add_intercept=.true.,freq_weights=fw,var_weights=vw,scale_type='dev')
    if (fit%status/=0) error stop 'Gamma deviance scale failed'
    print *, 'Gamma deviance scale:',fit%scale
    print *, 'Effective residual degrees of freedom:',fit%df_resid
    fit=glm_inverse_gaussian(y,x,link='inverse_squared',add_intercept=.true.,fixed_scale=0.12_dp)
    if (fit%status/=0) error stop 'Inverse Gaussian fixed scale failed'
    print *, 'Inverse Gaussian fixed scale:',fit%scale
    print *, 'Standard errors:',fit%bse
    r(1,:)=[0.0_dp,1.0_dp]; q=[0.3_dp]
    restricted=glm_fit_constrained_general(y,x,r,q,'gamma','log',add_intercept=.true., &
        freq_weights=fw,var_weights=vw,scale_type='dev',cov_type='HC0')
    if (restricted%status/=0) error stop 'Constrained Gamma deviance scale failed'
    print *, 'Constrained parameters:',restricted%params
    print *, 'Constrained deviance scale:',restricted%scale
end program glm_continuous_scale_example
