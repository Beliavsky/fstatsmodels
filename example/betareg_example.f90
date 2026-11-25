! SPDX-License-Identifier: MIT
program betareg_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : beta_regression_fit, beta_regression_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=24
    real(dp) :: y(n), x(n,2), z(n,2), t, mean, precision
    integer :: i
    type(beta_regression_results) :: fit

    do i=1,n
        t=(real(i,dp)-12.0_dp)/12.0_dp
        x(i,:)=[1.0_dp,t]
        z(i,:)=[1.0_dp,t]
        mean=1.0_dp/(1.0_dp+exp(-0.3_dp+0.5_dp*t))
        precision=exp(2.0_dp+0.4_dp*t)
        ! A deterministic, nonconstant response in (0,1).
        y(i)=max(0.01_dp,min(0.99_dp,mean+0.7_dp*sqrt(mean*(1.0_dp-mean)/ &
            (1.0_dp+precision))*sin(2.1_dp*real(i,dp))))
    end do
    fit=beta_regression_fit(y,x,z,max_iter=800)
    if (fit%status/=0) then
        print *, 'Beta regression failed: ',trim(fit%message)
        error stop 1
    end if
    print '(a,*(f12.6,1x))', 'Mean coefficients:      ', fit%params(1:fit%nmean)
    print '(a,*(f12.6,1x))', 'Log precision coefficients: ', fit%params(fit%nmean+1:)
    print '(a,f12.6)', 'Log likelihood: ',fit%llf
    print '(a,*(f12.6,1x))', 'Predicted means:       ',fit%predict(x(1:3,:),z(1:3,:))
    print '(a,*(f12.6,1x))', 'Predicted variances:   ',fit%predict(x(1:3,:),z(1:3,:),'var')
end program betareg_example
