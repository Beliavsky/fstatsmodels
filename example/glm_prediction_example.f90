! SPDX-License-Identifier: MIT
program glm_prediction_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_results, glm_poisson, glm_prediction_results
    implicit none
    real(dp) :: x(8,1), y(8), newx(3,1)
    type(glm_results) :: fit
    type(glm_prediction_results) :: pred
    x(:,1)=[-1.0_dp,-0.5_dp,0.0_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp,2.5_dp]
    y=[1.0_dp,2.0_dp,2.0_dp,3.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp]
    newx(:,1)=[0.0_dp,0.5_dp,1.0_dp]
    fit=glm_poisson(y,x,add_intercept=.true.,cov_type='HC0')
    if(fit%status/=0) error stop 'Poisson fit'
    pred=fit%get_prediction(newx,which='mean')
    if(pred%status/=0) error stop 'Prediction'
    print *, 'Mean predictions:',pred%predicted
    print *, 'Mean confidence interval:',pred%lower,pred%upper
    pred=fit%get_prediction(newx,which='mean',average=.true.)
    if(pred%status/=0) error stop 'Average prediction'
    print *, 'Average prediction and standard error:',pred%predicted,pred%se
end program
