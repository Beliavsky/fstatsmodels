! SPDX-License-Identifier: MIT
program gee_stationary_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_stationary_fit, gee_stationary_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: x(n,2),y(n)
    integer :: groups(n),time(n),i,j
    type(gee_stationary_results) :: fit
    do i=1,n
        groups(i)=(i-1)/6+1
        j=mod(i-1,6)
        time(i)=j+j/3
        x(i,:)=[1.0_dp,real(j,dp)/5.0_dp]
        y(i)=1.0_dp+0.5_dp*x(i,2)+0.2_dp*sin(real(groups(i),dp))+0.4_dp*cos(real(i,dp))
    end do
    fit=gee_stationary_fit(y,x,groups,time,max_lag=2,min_eigen=0.1_dp,relaxation=0.5_dp)
    if (fit%status/=0) error stop fit%message
    print *, 'Coefficients: ',fit%params
    print *, 'Robust SE:    ',fit%bse
    print *, 'Lag correlations: ',fit%correlation
    print *, 'Lag pair counts:  ',fit%pair_counts
    print *, 'Identity shrinkage: ',fit%shrinkage
end program gee_stationary_example
