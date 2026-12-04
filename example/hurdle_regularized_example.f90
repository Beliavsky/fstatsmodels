! SPDX-License-Identifier: MIT
program hurdle_regularized_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: hurdle_fit_regularized, hurdle_regularized_results
    implicit none
    integer, parameter :: n=300
    real(dp) :: x(n,3),y(n),a(6)
    integer :: i
    type(hurdle_regularized_results) :: fit
    do i=1,n
        x(i,:)=[1.0_dp,sin(real(i,dp)*0.11_dp),cos(real(i,dp)*0.73_dp)]
        y(i)=real(mod(i,5),dp)
        if (x(i,2)<-0.5_dp) y(i)=0.0_dp
    end do
    ! Separate zero and count penalties; leave both intercepts unpenalized.
    a=[0.0_dp,2.0_dp,30.0_dp,0.0_dp,2.0_dp,30.0_dp]
    fit=hurdle_fit_regularized(y,x,alpha_vector=a)
    if (fit%status/=0) error stop 'Regularized hurdle estimation failed'
    print *, 'Coefficients:',fit%params
    print *, 'Selected parameter indices:',fit%regularization%selected
    print *, 'KKT error per observation:',fit%regularization%kkt_inf_norm
    print *, 'Penalized negative log likelihood:',fit%regularization%objective
end program hurdle_regularized_example
