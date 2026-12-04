! SPDX-License-Identifier: MIT
program glm_constrained_aggregate_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_fit_constrained_general, glm_general_constrained_results, glm_prediction_results
    implicit none
    type(glm_general_constrained_results) :: fit
    type(glm_prediction_results) :: pred
    real(dp) :: x(8,2), y(8), r(1,2), q(1), newx(3,2)
    x(:,1)=1.0_dp; x(:,2)=[-3.0_dp,-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    y=[1.0_dp,2.0_dp,2.0_dp,3.0_dp,3.0_dp,4.0_dp,5.0_dp,7.0_dp]
    r(1,:)=[1.0_dp,0.0_dp]; q=1.0_dp
    fit=glm_fit_constrained_general(y,x,r,q,family='poisson',link='log',lr_test=.false.)
    if (fit%status/=0) error stop 'fit failed'
    newx(:,1)=1.0_dp; newx(:,2)=[0.0_dp,1.0_dp,2.0_dp]
    pred=fit%get_prediction_statistic(newx,which='mean',average=.true.)
    if (pred%status/=0) error stop 'prediction failed'
    print *, 'Average response, SE, interval:',pred%predicted,pred%se,pred%lower,pred%upper
end program glm_constrained_aggregate_example
