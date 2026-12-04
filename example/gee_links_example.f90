! SPDX-License-Identifier: MIT
program gee_links_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_fit, gee_results, gee_qic_results
    implicit none
    integer, parameter :: dp=real64, n=48
    real(dp) :: x(n,2), y(n), offset(n)
    integer :: groups(n), i
    type(gee_results) :: fit
    type(gee_qic_results) :: qic
    do i=1,n
        groups(i)=(i-1)/4+1
        x(i,:)=[1.0_dp,sin(real(i,dp)*0.71_dp)]
        offset(i)=0.03_dp*cos(real(i,dp))
        y(i)=exp(0.4_dp+0.3_dp*x(i,2)+offset(i))+0.15_dp*cos(real(i,dp)*1.53_dp)
    end do
    fit=gee_fit(y,x,groups,family='gaussian',link='log',cov_struct='exchangeable', &
        offset=offset,cov_type='bias_reduced')
    if (fit%status/=0) error stop 'Gaussian log-link GEE failed'
    print *, 'Gaussian log-link estimates:',fit%params
    print *, 'Bias-reduced SE:',fit%bse
    qic=fit%qic(y,x,scale=fit%scale)
    if (qic%status/=0) error stop 'QIC failed'
    print *, 'QIC:',qic%qic
    do i=1,n
        y(i)=merge(1.0_dp,0.0_dp,sin(real(i,dp)*1.53_dp)+0.45_dp*x(i,2)>0.0_dp)
    end do
    fit=gee_fit(y,x,groups,family='binomial',link='probit',cov_struct='exchangeable')
    if (fit%status/=0) error stop 'Binomial probit GEE failed'
    print *, 'Binomial probit estimates:',fit%params
    print *, 'Robust SE:',fit%bse
end program gee_links_example
