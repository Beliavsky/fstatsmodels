! SPDX-License-Identifier: MIT
program gee_qic_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_fit, gee_results, gee_qic_results
    implicit none
    integer, parameter :: dp=real64,n=24
    real(dp) :: x(n,2),y(n),common_scale
    integer :: group(n),i,g,t
    type(gee_results) :: ind,exc
    type(gee_qic_results) :: qi,qe
    do i=1,n
        g=(i-1)/4+1
        t=mod(i-1,4)
        group(i)=g
        x(i,:)=[1.0_dp,real(t,dp)]
        y(i)=1.0_dp+0.4_dp*real(t,dp)+0.25_dp*sin(real(g,dp))+0.1_dp*cos(real(i,dp))
    end do
    ind=gee_fit(y,x,group,family='gaussian',cov_struct='independence')
    exc=gee_fit(y,x,group,family='gaussian',cov_struct='exchangeable')
    if (ind%status/=0) error stop ind%message
    if (exc%status/=0) error stop exc%message
    ! Use the same estimated dispersion for both model comparisons.
    common_scale=ind%scale
    qi=ind%qic(y,x,scale=common_scale)
    qe=exc%qic(y,x,scale=common_scale)
    if (qi%status/=0) error stop qi%message
    if (qe%status/=0) error stop qe%message
    print '(a,f12.6)', 'Common scale: ',common_scale
    print '(a,2f12.6)', 'Independence QIC and QICu: ',qi%qic,qi%qicu
    print '(a,2f12.6)', 'Exchangeable QIC and QICu: ',qe%qic,qe%qicu
end program gee_qic_example
