! SPDX-License-Identifier: MIT
program glm_t_inference_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_results, glm_poisson, glm_prediction_results
    implicit none
    real(dp) :: x(12,1), y(12), newx(3,1)
    integer :: i, groups(12)
    type(glm_results) :: fit
    type(glm_prediction_results) :: pred
    real(dp), allocatable :: ci(:,:)
    x(:,1)=[(real(i-6,dp)/4.0_dp,i=1,12)]
    y=[1.0_dp,2.0_dp,1.0_dp,3.0_dp,2.0_dp,4.0_dp,3.0_dp,5.0_dp,4.0_dp,7.0_dp,6.0_dp,8.0_dp]
    groups=[(mod(i-1,4)+1,i=1,12)]
    newx(:,1)=[0.0_dp,0.5_dp,1.0_dp]
    fit=glm_poisson(y,x,add_intercept=.true.,cov_type='cluster',groups=groups, &
        use_t=.true.,df_correction=.true.)
    if(fit%status/=0) error stop 'Poisson fit'
    ci=fit%conf_int()
    print *, 'Residual and inference degrees of freedom:',fit%df_resid,fit%df_resid_inference
    print *, 'Coefficients:',fit%params
    print *, 'Student-t p-values:',fit%pvalues
    print *, 'Coefficient confidence intervals:',ci(:,1),ci(:,2)
    ! Reproduce statsmodels prediction reference df by default, or use
    ! the cluster-adjusted Student-t reference for all predicted statistics.
    pred=fit%get_prediction(newx,average=.true.,statsmodels_compat=.false.)
    if(pred%status/=0) error stop 'Average prediction'
    print *, 'Average prediction, SE and confidence interval:',pred%predicted,pred%se,pred%lower,pred%upper
end program
