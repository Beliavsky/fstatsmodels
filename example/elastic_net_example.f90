! SPDX-License-Identifier: MIT
program elastic_net_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : elastic_net_fit, elastic_net_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=90,p=4
    real(dp) :: x(n,p), y(n), exposure(n), offset(n), t, alpha(p)
    type(elastic_net_results) :: result
    integer :: i

    do i=1,n
        t=real(i-1,dp)/real(n-1,dp)
        x(i,:)=[1.0_dp, 2.0_dp*t-1.0_dp, sin(6.0_dp*t), cos(4.0_dp*t)]
        offset(i)=0.1_dp*sin(8.0_dp*t)
        exposure(i)=exp(0.2_dp*cos(6.0_dp*t))
        y(i)=0.8_dp+1.4_dp*x(i,2)-0.5_dp*x(i,3)+0.05_dp*cos(18.0_dp*t)
    end do
    alpha=[0.0_dp,0.045_dp,0.045_dp,0.045_dp]
    result=elastic_net_fit(y,x,'gaussian',alpha_vector=alpha,l1_wt=0.75_dp, &
                           max_iter=100,tol=1.0e-10_dp)
    if (result%status/=0) error stop 'Gaussian elastic net failed'
    print '(a,*(f10.5,1x))', 'Gaussian elastic-net coefficients:',result%params
    print '(a,f12.7)', 'Penalized objective: ',result%objective

    do i=1,n
        y(i)=real(mod(i+1,5),dp)
    end do
    result=elastic_net_fit(y,x,'poisson',alpha_vector=alpha,l1_wt=0.5_dp, &
                           offset=offset,exposure=exposure,max_iter=150,tol=1.0e-9_dp)
    if (result%status/=0) error stop 'Poisson elastic net failed'
    print '(a,*(f10.5,1x))', 'Poisson elastic-net coefficients: ',result%params
    print '(a,f12.7)', 'Penalized objective: ',result%objective
    print '(a,f10.5)', 'First fitted count mean: ',result%fittedvalues(1)
end program elastic_net_example
