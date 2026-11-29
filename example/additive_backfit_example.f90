program additive_backfit_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : additive_model_fit, gam_backfit_fit, additive_backfit_results, &
        additive_backfit_prediction, backfit_success
    implicit none
    integer, parameter :: n=60
    real(dp) :: x(n,2),y(n),prob(n),eta(n),penalty(2),newx(3,2)
    type(additive_backfit_results) :: fit
    type(additive_backfit_prediction) :: prediction
    integer :: i
    do i=1,n
        x(i,1)=real(i-1,dp)/real(n-1,dp)*2.0_dp-1.0_dp
        x(i,2)=real(mod(17*i,n),dp)/real(n-1,dp)*2.0_dp-1.0_dp
    end do
    eta=0.3_dp+sin(2.0_dp*x(:,1))+0.7_dp*x(:,2)**2
    y=eta+0.12_dp*cos(7.0_dp*real([(i,i=1,n)],dp))
    penalty=[0.05_dp,0.10_dp]
    fit=additive_model_fit(x,y,penalty)
    if (fit%status/=backfit_success) error stop 'Gaussian backfitting failed'
    print '(a,f10.5)', 'Gaussian intercept: ',fit%intercept
    print '(a,f10.5)', 'Weighted residual sum of squares: ',fit%deviance
    print '(a,f10.5)', 'Approximate effective df: ',fit%approx_df
    print '(a,i0)', 'Backfitting sweeps: ',fit%sweeps
    ! Grouped-binomial proportions could instead be paired with trial weights.
    prob=1.0_dp/(1.0_dp+exp(-eta))
    fit=gam_backfit_fit(x,prob,penalty,family='binomial')
    if (fit%status/=backfit_success) error stop 'Binomial local scoring failed'
    print '(a,f10.5)', 'Binomial penalized objective: ',fit%penalized_objective
    print '(a,i0)', 'Local-scoring iterations: ',fit%iterations
    newx(:,1)=[-0.6_dp,0.0_dp,0.6_dp]; newx(:,2)=0.4_dp
    prediction=fit%predict(newx)
    if (prediction%status/=backfit_success) error stop 'Prediction failed'
    print '(a)', ' x1          probability   dP/dx1'
    do i=1,3
        print '(3f13.6)',newx(i,1),prediction%mean(i),prediction%marginal_effects(i,1)
    end do
end program
