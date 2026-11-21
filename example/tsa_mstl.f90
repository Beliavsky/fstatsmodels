program example_tsa_mstl
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: mstl_fit, mstl_results
    implicit none
    integer, parameter :: dp=real64, n=24*21
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp) :: y(n), t, error
    integer :: i
    type(mstl_results) :: fit

    do i=1,n
        t=real(i-1,dp)
        y(i)=20.0_dp+0.008_dp*t+3.0_dp*sin(2.0_dp*pi*t/24.0_dp) &
             +5.0_dp*cos(2.0_dp*pi*t/168.0_dp) &
             +0.06_dp*sin(2.0_dp*pi*t/11.0_dp)
    end do
    ! Compare two periodicities such as daily and weekly changes in hourly data.
    fit=mstl_fit(y,periods=[168,24],iterate=2)
    if (fit%status/=0) then
        print *, 'MSTL failed: ',trim(fit%message)
        error stop 1
    end if
    error=maxval(abs(fit%observed-fit%trend-sum(fit%seasonal,dim=2)-fit%resid))
    if (error>1.0e-10_dp) error stop 'MSTL reconstruction failed'
    print '(a,2(i0,1x))', 'MSTL sorted periods: ',fit%periods
    print '(a,3(f12.6,1x))', 'Last trend, daily, weekly: ', &
        fit%trend(n),fit%seasonal(n,1),fit%seasonal(n,2)
    print '(a,es12.4)', 'Reconstruction error: ',error
end program example_tsa_mstl
