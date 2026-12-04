! SPDX-License-Identifier: MIT
program glm_refit_t_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_poisson_fit_regularized, glm_regularized_results, &
        glm_prediction_results, glm_contrast_results
    implicit none
    integer, parameter :: n=36
    real(dp) :: x(n,2),y(n),freq(n),newx(3,2)
    integer :: i,groups(n)
    type(glm_regularized_results) :: fit
    type(glm_prediction_results) :: pred
    type(glm_contrast_results) :: contrast
    real(dp), allocatable :: ci(:,:)
    do i=1,n
        x(i,1)=real(i-1,dp)/real(n-1,dp)
        x(i,2)=real(mod(i,5),dp)-2.0_dp
        y(i)=real(2+int(4*x(i,1))+mod(i,3),dp)
        freq(i)=1.0_dp+0.5_dp*real(mod(i,2),dp)
        groups(i)=(i-1)/6
    end do
    fit=glm_poisson_fit_regularized(y,x,add_intercept=.true., &
        alpha_vector=[0.0_dp,0.02_dp,10.0_dp],l1_wt=0.8_dp, &
        freq_weights=freq,refit=.true.,cov_type='cluster',groups=groups, &
        use_t=.true.,df_correction=.true.)
    if (fit%status/=0) error stop 'Selected-model fit failed'
    ci=fit%conf_int()
    contrast=fit%t_test([0.0_dp,1.0_dp,0.0_dp])
    if (contrast%status/=0) error stop 'Contrast failed'
    newx(:,1)=[0.0_dp,0.5_dp,1.0_dp]; newx(:,2)=0.0_dp
    pred=fit%get_prediction(newx,average=.true.,statsmodels_compat=.false.)
    if (pred%status/=0) error stop 'Prediction failed'
    print *, 'Selected columns: ',fit%regularization%selected
    print *, 'Residual and reference df: ',fit%df_resid,fit%df_resid_inference
    print *, 'Coefficients: ',fit%params
    print *, 'Student-t p-values: ',fit%pvalues
    print *, 'Confidence limits: ',ci(:,1),ci(:,2)
    print *, 'Slope contrast, p-value: ',contrast%statistic,contrast%pvalue
    print *, 'Average predicted mean and confidence limits: ',pred%predicted,pred%lower,pred%upper
end program glm_refit_t_example
