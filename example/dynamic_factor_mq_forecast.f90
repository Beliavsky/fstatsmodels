! SPDX-License-Identifier: MIT
program dynamic_factor_mq_forecast_example
    !! Monthly / quarterly nowcasting using a common latent growth factor.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : dynamic_factor_mq_fit, dynamic_factor_mq_results, &
        dynamic_factor_mq_forecast_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: nt=72,steps=6
    real(dp) :: y(nt,3),f(nt),e(nt,3),load(3,1),ar(1,1,1),q(1,1),rho(3),variance(3)
    real(dp) :: quarterly_nowcast,lastf,laste(3)
    integer :: t,k
    type(dynamic_factor_mq_results) :: fit
    type(dynamic_factor_mq_forecast_results) :: fc
    load(:,1)=[0.85_dp,-0.45_dp,0.35_dp]
    ar(1,1,1)=0.63_dp
    q(1,1)=0.16_dp
    rho=[0.20_dp,0.12_dp,0.30_dp]
    variance=[0.08_dp,0.11_dp,0.07_dp]
    f=0.0_dp
    e=0.0_dp
    lastf=0.0_dp
    laste=0.0_dp
    y=ieee_value(0.0_dp,ieee_quiet_nan)
    do t=1,nt
        f(t)=0.63_dp*lastf+0.25_dp*sin(0.37_dp*real(t,dp))
        e(t,:)=rho*laste+[0.21_dp*sin(0.6_dp*real(t,dp)), &
            0.28_dp*cos(0.31_dp*real(t,dp)),0.18_dp*sin(0.45_dp*real(t,dp))]
        lastf=f(t)
        laste=e(t,:)
        y(t,1)=load(1,1)*f(t)+e(t,1)
        y(t,2)=load(2,1)*f(t)+e(t,2)
        if (mod(t,3)==0.and.t>=5) then
            y(t,3)=0.0_dp
            do k=1,5
                select case (k)
                case (1,5)
                    y(t,3)=y(t,3)+load(3,1)*f(t-k+1)+e(t-k+1,3)
                case (2,4)
                    y(t,3)=y(t,3)+2.0_dp*(load(3,1)*f(t-k+1)+e(t-k+1,3))
                case (3)
                    y(t,3)=y(t,3)+3.0_dp*(load(3,1)*f(t-k+1)+e(t-k+1,3))
                end select
            end do
        end if
    end do
    ! The most recent month has a missing monthly release and a delayed GDP release.
    y(nt,2)=ieee_value(0.0_dp,ieee_quiet_nan)
    y(nt,3)=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=dynamic_factor_mq_fit(y,2,k_factors=1,factor_order=1,loadings=load, &
        factor_ar=ar,factor_cov=q,idiosyncratic_ar=rho, &
        idiosyncratic_var=variance,optimized=.false.)
    if (fit%status/=0) then
        print '(a)', trim(fit%message)
        error stop 'Mixed-frequency filtering failed'
    end if
    quarterly_nowcast=dot_product(fit%design(3,:),fit%smoothed_state(:,nt))
    print '(a,f16.7)', 'Mixed-frequency log likelihood: ',fit%llf
    print '(a,f16.7)', 'Nowcast for missing last-quarter value: ',quarterly_nowcast
    fc=fit%forecast(steps)
    if (fc%status/=0) error stop 'Mixed-frequency forecasting failed'
    print '(a)', 'Horizon    Monthly 1       Monthly 2       Quarterly aggregate       Quarterly sd'
    do t=1,steps
        print '(i5,4f17.7)',t,fc%mean(t,:),sqrt(fc%variance(t,3))
    end do
    print '(a,f14.7)', 'Forecast cross-horizon covariance (quarterly t+1,t+2): ', &
        fc%covariance(3,3,1,2)
end program dynamic_factor_mq_forecast_example
