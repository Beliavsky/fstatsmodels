! SPDX-License-Identifier: MIT
program glm_constrained_prediction_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_fit_constrained_general, glm_general_constrained_results, &
        glm_constrained_prediction_results,binary_marginal_effects_results
    implicit none
    type(glm_general_constrained_results) :: fit
    type(glm_constrained_prediction_results) :: pred
    type(binary_marginal_effects_results) :: margins
    real(dp) :: x(24,2),y(24),r(1,3),q(1),newx(2,2)
    integer :: i
    do i=1,size(y)
        x(i,1)=real(i-12,dp)/12.0_dp
        x(i,2)=cos(real(i,dp))
    end do
    y=exp(0.6_dp+0.15_dp*x(:,1)+0.1_dp*x(:,2))+0.05_dp*sin(real([(i,i=1,24)],dp))
    r(1,:)=[0.0_dp,1.0_dp,-1.0_dp]; q=[0.05_dp]
    fit=glm_fit_constrained_general(y,x,r,q,'gamma','log',add_intercept=.true.,lr_test=.false.)
    if (fit%status/=0) error stop 'constrained GLM failed'
    newx(1,:)=[0.3_dp,0.4_dp]; newx(2,:)=[0.5_dp,-0.2_dp]
    pred=fit%get_prediction(newx,alpha=0.10_dp)
    if (pred%status/=0) error stop 'prediction failed'
    do i=1,size(pred%mean)
        print *, 'Mean, standard error, 90% confidence limits:',pred%mean(i),pred%mean_se(i),pred%lower(i),pred%upper(i)
    end do
    margins=fit%get_margeff()
    if (margins%status/=0) error stop 'marginal effects failed'
    print *, 'Average marginal effects:',margins%margeff
    print *, 'Marginal effect SE:',margins%margeff_se
end program
