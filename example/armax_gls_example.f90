program armax_gls_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : armax_gls_fit, armax_gls_results
    implicit none
    integer, parameter :: dp=real64, n=90
    real(dp) :: x(n,2), y(n), error(n), predicted(1)
    type(armax_gls_results) :: fit
    integer :: i

    error=0.0_dp
    do i=1,n
        x(i,1)=cos(0.17_dp*real(i,dp))
        x(i,2)=sin(0.092_dp*real(i,dp))
        if (i==1) then
            error(i)=0.24_dp*cos(0.67_dp*real(i,dp))
        else
            error(i)=0.55_dp*error(i-1)+0.24_dp*cos(0.67_dp*real(i,dp))
        end if
        y(i)=1.4_dp+0.5_dp*x(i,1)-0.3_dp*x(i,2)+error(i)
    end do
    fit=armax_gls_fit(y,x,ar_order=1,ma_order=0,arma_estimator='yule_walker', &
        n_iter=4,add_intercept=.true.)
    if (fit%status/=0) then
        print *, 'ARMAX feasible GLS failed: ',trim(fit%message)
        error stop 1
    end if
    predicted=fit%predict(x(1:1,:))
    if (size(predicted)/=1) error stop 'One-row prediction failed'
    print '(A,3F11.5)', 'Regression coefficients: ',fit%params
    print '(A,F11.5)', 'Error AR(1): ',fit%ar(1)
    print '(A,F11.5)', 'Innovation variance: ',fit%sigma2
    print '(A,F11.5)', 'First fitted mean: ',predicted(1)
    print '(A,I0)', 'GLS iterations: ',fit%iterations
end program armax_gls_example
