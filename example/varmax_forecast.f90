! SPDX-License-Identifier: MIT
program varmax_forecast_example
    !! Demonstrate a two-series VARMA(1,1) with a common exogenous predictor.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : varmax_fit, varmax_results, varmax_forecast_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: nobs=84,steps=5
    integer :: t
    real(dp) :: y(nobs,2),x(nobs,1),xf(steps,1),ar(2,2,1),ma(2,2,1)
    real(dp) :: coef(2,1),beta(2,1),cov(2,2),shock(2),prevshock(2)
    type(varmax_results) :: fit
    type(varmax_forecast_results) :: fc
    ar(:,:,1)=reshape([0.35_dp,-0.04_dp,0.08_dp,0.29_dp],[2,2])
    ma(:,:,1)=reshape([0.23_dp,0.03_dp,-0.05_dp,0.19_dp],[2,2])
    coef(:,1)=[0.09_dp,-0.04_dp]
    beta(:,1)=[0.18_dp,-0.11_dp]
    cov=0.0_dp
    cov(1,1)=0.20_dp
    cov(2,2)=0.30_dp
    y=0.0_dp
    prevshock=0.0_dp
    do t=1,nobs
        x(t,1)=sin(0.12_dp*real(t,dp))
        shock=[0.36_dp*sin(1.7_dp*real(t,dp)),0.45_dp*cos(1.3_dp*real(t,dp))]
        y(t,:)=coef(:,1)+beta(:,1)*x(t,1)+shock+matmul(ma(:,:,1),prevshock)
        if (t>1) y(t,:)=y(t,:)+matmul(ar(:,:,1),y(t-1,:))
        prevshock=shock
    end do
    do t=1,steps
        xf(t,1)=sin(0.12_dp*real(nobs+t,dp))
    end do
    fit=varmax_fit(y,1,1,ar=ar,ma=ma,trend='c',trend_coeff=coef, &
        exog=x,beta=beta,error_cov=cov,error_cov_type='diagonal',optimized=.false.)
    if (fit%status/=0) then
        print '(a)',trim(fit%message)
        error stop 'VARMAX model evaluation failed'
    end if
    fc=fit%forecast(steps,exog_future=xf)
    if (fc%status/=0) error stop 'VARMAX forecast failed'
    print '(a,f16.7)', 'VARMAX log likelihood: ',fit%llf
    print '(a)', 'Horizon    Series 1 mean   Series 2 mean    Series 1 sd     Series 2 sd'
    do t=1,steps
        print '(i5,4f17.7)', t,fc%mean(t,:),sqrt(fc%variance(t,:))
    end do
    print '(a,f13.8)', 'Forecast covariance series 1 vs series 2, horizon 1: ',fc%covariance(1,2,1,1)
end program varmax_forecast_example
