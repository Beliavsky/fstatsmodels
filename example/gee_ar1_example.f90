program gee_ar1_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_ar1_fit, gee_results
    implicit none
    integer, parameter :: dp=real64, n=60
    type(gee_results) :: fit
    real(dp) :: x(n,2), y(n), lastnoise, noise
    integer :: i, g(n)
    do i=1,n
        g(i)=(i-1)/6+1
        x(i,1)=1.0_dp
        x(i,2)=sin(real(i,dp)*0.21_dp)
        noise=0.35_dp*sin(real(i,dp)*1.13_dp)
        if (mod(i-1,6)==0) lastnoise=0.0_dp
        lastnoise=0.55_dp*lastnoise+noise
        y(i)=1.0_dp+0.6_dp*x(i,2)+lastnoise
    end do
    fit=gee_ar1_fit(y,x,g,tol=1.0e-10_dp)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'GEE AR1 example failed'
    end if
    print '(a,*(f12.6,1x))', 'Gaussian GEE AR(1) coefficients: ',fit%params
    print '(a,f12.6)', 'Estimated within-cluster AR(1) correlation: ',fit%dep_params
    print '(a,*(f12.6,1x))', 'Robust standard errors: ',fit%bse
end program gee_ar1_example
