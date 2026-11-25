! SPDX-License-Identifier: MIT
! Left-truncated Poisson regression for counts observed only above a threshold.
program truncated_poisson_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : truncated_poisson_fit, truncated_poisson_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=30,cutoff=1
    integer :: y(n),i
    real(dp) :: x(n,2),pred(2,2),exposure(n),mu
    type(truncated_poisson_results) :: fit
    do i=1,n
        x(i,1)=1.0_dp
        x(i,2)=real(i-15,dp)/12.0_dp
        exposure(i)=0.8_dp+0.01_dp*real(i,dp)
        mu=exp(1.2_dp+0.4_dp*x(i,2))*exposure(i)
        y(i)=max(cutoff+1,nint(mu+sin(real(i,dp)*4.4_dp)*sqrt(mu)))
    end do
    fit=truncated_poisson_fit(y,x,truncation=cutoff,exposure=exposure)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Truncated Poisson example failed'
    end if
    print '(a,2f12.6)', 'Poisson log-mean regression coefficients: ',fit%params
    print '(a,2f12.6)', 'Standard errors: ',fit%bse
    print '(a,f12.6)', 'Truncated log likelihood: ',fit%llf
    pred(1,:)=[1.0_dp,-0.5_dp]
    pred(2,:)=[1.0_dp, 0.5_dp]
    print '(a,2f12.6)', 'Conditional expected counts at new rows: ',fit%predict(pred)
end program truncated_poisson_example
