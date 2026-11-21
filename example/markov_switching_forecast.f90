! SPDX-License-Identifier: MIT
! Fixed-parameter Markov-switching regression and AR(1) via the public API.
program markov_switching_forecast
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: markov_regression_fit, markov_autoregression_fit, &
        markov_switching_results, markov_forecast_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=100
    real(dp), parameter :: p(2,2)=reshape([.92_dp,.08_dp,.14_dp,.86_dp],[2,2])
    real(dp) :: y(n),x(n,1),future(4,1)
    integer :: i
    type(markov_switching_results) :: fit,arfit
    type(markov_forecast_results) :: forecast

    do i=1,n
        x(i,1)=sin(0.12_dp*real(i,dp))
        y(i)=merge(-1.2_dp,1.5_dp,mod(i-1,38)<20)+ &
            .45_dp*x(i,1)+.40_dp*cos(0.63_dp*real(i,dp))
    end do
    fit=markov_regression_fit(y,2,transition=p,intercept=[-1.2_dp,1.5_dp], &
        sigma2=[.20_dp,.20_dp],exog=x,beta=reshape([.45_dp,.45_dp],[1,2]), &
        switching_exog=.false.,optimized=.false.)
    if (fit%status/=0) error stop 'MarkovRegression evaluation failed'

    do i=1,4
        future(i,1)=sin(0.12_dp*real(n+i,dp))
    end do
    forecast=fit%forecast(4,exog_future=future)
    if (forecast%status/=0) error stop 'Markov regression forecast failed'
    print '(a,f14.6)', 'MarkovRegression llf: ',fit%llf
    print '(a,*(f10.5,1x))', 'Forecast means: ',forecast%mean
    print '(a,*(f10.5,1x))', 'Forecast standard deviations: ',sqrt(forecast%variance)
    print '(a,*(f10.5,1x))', 'Last smoothed regime probabilities: ', &
        fit%smoothed_probabilities(:,fit%nobs)

    arfit=markov_autoregression_fit(y,2,1,transition=p, &
        intercept=[-1.2_dp,1.5_dp],ar=reshape([.20_dp,.55_dp],[1,2]), &
        sigma2=[.20_dp,.20_dp],optimized=.false.)
    if (arfit%status/=0) error stop 'MarkovAutoregression evaluation failed'
    print '(a,f14.6)', 'MarkovAutoregression(1) llf: ',arfit%llf
    print '(a,*(f10.5,1x))', 'Last AR(1) filtered regime probabilities: ', &
        arfit%filtered_probabilities(:,arfit%nobs)
end program markov_switching_forecast
