! SPDX-License-Identifier: MIT
program glm_fully_constrained_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_fit_constrained_general, glm_general_constrained_results
    implicit none
    type(glm_general_constrained_results) :: fit
    real(dp) :: x(12,2),y(12),r(2,2),q(2)
    integer :: i
    x(:,1)=1.0_dp
    do i=1,size(y)
        x(i,2)=real(i-6,dp)/6.0_dp
    end do
    y=exp(0.7_dp+0.15_dp*x(:,2))+0.1_dp*sin(real([(i,i=1,12)],dp))
    ! Test a completely specified coefficient vector against a free model.
    r=0.0_dp
    r(1,1)=1.0_dp; r(2,2)=1.0_dp
    q=[0.6_dp,0.1_dp]
    fit=glm_fit_constrained_general(y,x,r,q,'gamma','log',fixed_scale=0.1_dp)
    if (fit%status/=0) error stop 'fully constrained GLM failed'
    print *, 'Fixed coefficients:',fit%params
    print *, 'Free parameters:',fit%df_free,' residual df:',fit%df_resid
    print *, 'Log likelihood:',fit%llf,' AIC:',fit%aic
    if (fit%lr_available) print *, 'LR statistic:',fit%lr_statistic,' p-value:',fit%lr_pvalue
end program glm_fully_constrained_example
