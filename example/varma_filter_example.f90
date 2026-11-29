! SPDX-License-Identifier: MIT
program varma_filter_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : varma_recursion_results, varma_simulate, varma_filter, &
        varma_forecast, varma_irf, varma_forecast_cov
    implicit none
    integer, parameter :: dp=real64, k=2, n=12, steps=4
    real(dp) :: ar(k,k,1), ma(k,k,1), const(k), e(n,k), sigma(k,k)
    real(dp), allocatable :: irf(:,:,:), cov(:,:,:)
    type(varma_recursion_results) :: sim, fit, pred
    integer :: t, status

    ar(1,:,1)=[0.4_dp,0.2_dp]; ar(2,:,1)=[-0.1_dp,0.3_dp]
    ma(1,:,1)=[0.2_dp,-0.1_dp]; ma(2,:,1)=[0.15_dp,0.1_dp]
    const=[0.1_dp,-0.2_dp]
    sigma(1,:)=[1.0_dp,0.2_dp]; sigma(2,:)=[0.2_dp,0.7_dp]
    do t=1,n
        e(t,:)=[sin(real(t,dp)),cos(real(t,dp)*0.7_dp)]
    end do
    sim=varma_simulate(e,ar,ma,const)
    if (sim%status/=0) error stop 'Simulation failed'
    fit=varma_filter(sim%values,ar,ma,const)
    if (fit%status/=0) error stop 'Filtering failed'
    pred=varma_forecast(steps,ar,ma,const,fit%last_y,fit%last_e)
    if (pred%status/=0) error stop 'Forecast failed'
    irf=varma_irf(ar,ma,steps,status)
    if (status/=0) error stop 'IRF failed'
    cov=varma_forecast_cov(ar,ma,sigma,steps,status)
    if (status/=0) error stop 'Covariance failed'
    print '(a,es12.4)', 'Maximum reconstruction error: ',maxval(abs(fit%innovations-e))
    print '(a)', ' h    E[y1]    E[y2]    SD[y1]    SD[y2]'
    do t=1,steps
        print '(i2,4f10.4)', t,pred%values(t,:),sqrt(cov(1,1,t)),sqrt(cov(2,2,t))
    end do
    print '(a,2f10.4)', 'One-step response to shock 1: ',irf(:,1,2)
end program varma_filter_example
