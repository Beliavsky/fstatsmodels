! SPDX-License-Identifier: MIT
program dimred_regularized_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : sir_fit_regularized, regularized_sir_results
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n=180,p=6
    real(dp) :: y(n),x(n,p),pen(p-2,p),z
    type(regularized_sir_results) :: fit
    integer :: i,j
    do i=1,n
        z = real(i,dp)/real(n,dp)
        do j=1,p
            x(i,j)=sin(11.0_dp*z+0.3_dp*j)+0.35_dp*cos(29.0_dp*z*j)+ &
                0.13_dp*sin(37.0_dp*z+0.7_dp*j*j)
        end do
        y(i)=x(i,1)-0.4_dp*x(i,2)+0.2_dp*sin(18.0_dp*z)
    end do
    pen=0.0_dp
    do i=1,p-2
        pen(i,i:i+2)=[1.0_dp,-2.0_dp,1.0_dp]
    end do
    fit=sir_fit_regularized(y,x,0.05_dp*pen,ndim=2,slice_n=15, &
        maxiter=600,gtol=1e-3_dp)
    if (fit%status/=0 .and. fit%status/=4) then
        print *,trim(fit%message)
        error stop 'Regularized SIR fit failed'
    end if
    print *, 'Regularized SIR objective:',fit%objective
    print *, 'Converged:',fit%converged, 'iterations:',fit%iterations
    print *, 'First EDR direction:',fit%params(:,1)
end program dimred_regularized_example
