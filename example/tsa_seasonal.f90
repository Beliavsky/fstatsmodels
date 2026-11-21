! Classical and STL seasonal decomposition, through the public statsmodels API.
program example_tsa_seasonal
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : seasonal_decompose, stl_fit, seasonal_decomposition_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: y(144), t
    integer :: i
    type(seasonal_decomposition_results) :: classic, loess
    do i=1,size(y)
        t=real(i-1,dp)
        y(i)=15.0_dp+0.07_dp*t+1.6_dp*sin(2.0_dp*acos(-1.0_dp)*t/12.0_dp) &
              +0.16_dp*cos(t*0.3_dp)
    end do
    classic=seasonal_decompose(y,period=12,extrapolate_trend=12)
    loess=stl_fit(y,period=12,robust=.true.)
    if (classic%status/=0) error stop 'classical seasonal decomposition failed'
    if (loess%status/=0) error stop 'STL decomposition failed'
    print '(a,3f14.8)', 'classical at 60: ',classic%trend(60),classic%seasonal(60),classic%resid(60)
    print '(a,3f14.8)', 'STL at 60:       ',loess%trend(60),loess%seasonal(60),loess%resid(60)
    print '(a,f10.6)',  'STL robust weight at 60: ',loess%robust_weights(60)
end program example_tsa_seasonal
