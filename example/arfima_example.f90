! SPDX-License-Identifier: MIT
program arfima_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : arfima_simulate, arfima_forecast, gph_fit, local_whittle_fit, arfima_whittle_fit, &
        arfima_filter_results, arfima_forecast_results, long_memory_results
    implicit none
    integer, parameter :: n=2048, burn=512
    real(dp) :: e(n+burn),u1,u2,ar(2),ma(1),x(n)
    type(arfima_filter_results) :: sample
    type(arfima_forecast_results) :: pred
    type(long_memory_results) :: gph,local,param
    integer :: i,k,seedsize
    integer, allocatable :: seed(:)
    call random_seed(size=seedsize)
    allocate(seed(seedsize)); seed=[(731+31*k,k=1,seedsize)]
    call random_seed(put=seed)
    do i=1,size(e),2
        call random_number(u1)
        call random_number(u2)
        u1=sqrt(-2.0_dp*log(max(tiny(1.0_dp),u1)))
        e(i)=u1*cos(2.0_dp*acos(-1.0_dp)*u2)
        if (i<size(e)) e(i+1)=u1*sin(2.0_dp*acos(-1.0_dp)*u2)
    end do
    ar=[1.0_dp,-0.25_dp]; ma=[1.0_dp]
    sample=arfima_simulate(e,0.3_dp,ar,ma)
    if (sample%status/=0) error stop 'Simulation failed'
    x=sample%values(burn+1:)
    gph=gph_fit(x,m=100)
    local=local_whittle_fit(x,m=100)
    param=arfima_whittle_fit(x,ar,ma)
    if (gph%status/=0.or.local%status/=0.or.param%status/=0) error stop 'Fit failed'
    pred=arfima_forecast(x-sum(x)/n,param%d,5,ar,ma,param%sigma2)
    if (pred%status/=0) error stop 'Forecast failed'
    print '(a,f9.5)', 'GPH d:               ',gph%d
    print '(a,f9.5)', 'Local Whittle d:     ',local%d
    print '(a,f9.5)', 'Parametric Whittle d:',param%d
    print '(a,f9.5)', 'Innovation variance: ',param%sigma2
    print '(a,5f10.5)', 'Forecasts of centered series: ',pred%forecast
    print '(a,5f10.5)', 'Conditional forecast SE:     ',sqrt(pred%variance)
end program arfima_example
