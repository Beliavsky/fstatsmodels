! SPDX-License-Identifier: MIT
program gee_positive_example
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
        y(i)=exp(0.4_dp+0.3_dp*x(i,2)+0.15_dp*sin(real(groups(i),dp))+0.2_dp*cos(t))
    end do
    fit=gee_fit(y,x,groups,family='gamma',cov_struct='exchangeable',cov_type='bias_reduced')
    if (fit%status/=0) error stop 'Gamma GEE failed'
    print *, 'Gamma log-link coefficients:',fit%params
    print *, 'Bias-reduced standard errors:',fit%bse
    print *, 'Pearson dispersion, association:',fit%scale,fit%dep_params
    qic=fit%qic(y,x,scale=fit%scale)
    if (qic%status/=0) error stop 'QIC failed'
    print *, 'QIC:',qic%qic
    fit=gee_fit(y,x,groups,family='inverse_gaussian',cov_struct='independence')
    if (fit%status/=0) error stop 'Inverse Gaussian GEE failed'
    print *, 'Inverse Gaussian log-link coefficients:',fit%params
end program gee_positive_example
