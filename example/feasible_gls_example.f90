! Demonstration of iterated feasible GLS with heteroskedastic errors.
program feasible_gls_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : feasible_gls_fit, feasible_gls_results
    implicit none
    integer, parameter :: n=100
    integer :: i
    real(dp) :: x(n,2), z(n,2), y(n), t, sigma
    type(feasible_gls_results) :: fit
    real(dp), allocatable :: means(:), variances(:)
    do i=1,n
        t=2.0_dp*real(i-1,dp)/real(n-1,dp)-1.0_dp
        x(i,:)=[1.0_dp,t]
        z(i,:)=[1.0_dp,t]
        sigma=0.3_dp*exp(0.65_dp*t)
        y(i)=2.0_dp+0.9_dp*t+sigma*(sin(3.0_dp*real(i,dp))+0.4_dp*cos(7.0_dp*real(i,dp)))
    end do
    fit=feasible_gls_fit(y,x,z,variance_link='log',max_iter=4)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Feasible GLS failed'
    end if
    means=fit%predict(x(1:2,:))
    variances=fit%predict_variance(z(1:2,:))
    print '(a,2f12.5)', 'Feasible GLS coefficients:',fit%mean_model%params
    print '(a,2f12.5)', 'Standard errors:',fit%mean_model%bse
    print '(a,2f12.5)', 'Predicted means:',means
    print '(a,2f12.5)', 'Predicted variances:',variances
end program feasible_gls_example
