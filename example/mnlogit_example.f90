! SPDX-License-Identifier: MIT
program mnlogit_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : mnlogit_fit, mnlogit_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=90
    integer :: i
    integer :: y(n)
    real(dp) :: x(n,2), p(n,3), z1,z2
    type(mnlogit_results) :: fit
    do i=1,n
        x(i,1)=1.0_dp
        x(i,2)=(real(i,dp)-45.0_dp)/24.0_dp
        z1=0.5_dp+0.8_dp*x(i,2)
        z2=-0.2_dp-0.7_dp*x(i,2)
        p(i,1)=1.0_dp/(1.0_dp+exp(z1)+exp(z2))
        p(i,2)=exp(z1)*p(i,1)
        p(i,3)=exp(z2)*p(i,1)
        if (mod(37*i,100)<int(100.0_dp*p(i,1))) then
            y(i)=0
        else if (mod(37*i,100)<int(100.0_dp*(p(i,1)+p(i,2)))) then
            y(i)=1
        else
            y(i)=2
        end if
    end do
    fit=mnlogit_fit(y,x)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'MNLogit example failed'
    end if
    print '(a)', 'Coefficients (baseline is category 0):'
    do i=1,size(fit%params,1)
        print '(2f12.6)',fit%params(i,:)
    end do
    print '(a,f12.6)', 'Log likelihood: ',fit%llf
    print '(a,3f12.6)', 'Predicted class probabilities at row 1: ',fit%fittedvalues(1,:)
end program mnlogit_example
