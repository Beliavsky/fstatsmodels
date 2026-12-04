! SPDX-License-Identifier: MIT
program gee_nb_tweedie_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_fit, gee_results, gee_qic_results
    implicit none
    integer, parameter :: dp=real64,n=80
    real(dp) :: x(n,2),y(n),t
    integer :: groups(n),i
    type(gee_results) :: fit
    type(gee_qic_results) :: qic
    do i=1,n
        groups(i)=(i-1)/4+1
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(t*0.21_dp)]
        y(i)=real(nint(exp(0.4_dp+0.3_dp*x(i,2)+0.15_dp*sin(real(groups(i),dp))+0.2_dp*cos(t))),dp)
    end do
    fit=gee_fit(y,x,groups,family='negative_binomial',alpha=0.5_dp,cov_struct='exchangeable',cov_type='bias_reduced')
    if (fit%status/=0) error stop 'Negative binomial GEE failed'
    print *, 'Negative binomial log-link coefficients:',fit%params
    print *, 'Bias-reduced standard errors:',fit%bse
    print *, 'Dispersion, association:',fit%scale,fit%dep_params
    qic=fit%qic(y,x,scale=fit%scale)
    if (qic%status/=0) error stop 'QIC failed'
    print *, 'QIC:',qic%qic
    y(1:n:7)=0.0_dp
    fit=gee_fit(y,x,groups,family='tweedie',var_power=1.5_dp,cov_struct='independence')
    if (fit%status/=0) error stop 'Tweedie GEE failed'
    print *, 'Tweedie log-link coefficients:',fit%params
end program gee_nb_tweedie_example
