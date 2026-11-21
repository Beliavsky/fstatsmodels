! SPDX-License-Identifier: MIT
program conditional_kde_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: kde_conditional_fit, kde_conditional_results
    implicit none
    integer, parameter :: dp=real64, n=65
    real(dp) :: x(n,2),y(n,1),xnew(4,2),ynew(4,1)
    type(kde_conditional_results) :: fit
    integer :: i
    do i=1,n
        x(i,1)=sin(0.22_dp*real(i,dp))+0.02_dp*real(i,dp)
        x(i,2)=real(mod(i/6,3),dp)
        y(i,1)=0.5_dp*x(i,1)+0.3_dp*x(i,2)+0.2_dp*cos(0.7_dp*real(i,dp))
    end do
    xnew(:,1)=[0.4_dp,0.9_dp,1.3_dp,0.1_dp]
    xnew(:,2)=[0.0_dp,1.0_dp,2.0_dp,1.0_dp]
    ynew(:,1)=[0.2_dp,0.4_dp,0.9_dp,-0.1_dp]
    fit=kde_conditional_fit(y,x,'c','cu',bw=[0.3_dp,0.4_dp,0.2_dp])
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Conditional KDE fitting failed'
    end if
    print '(a,*(f10.5,1x))','Conditional density: ',fit%pdf(ynew,xnew)
    print '(a,*(f10.5,1x))','Conditional CDF:     ',fit%cdf_at(ynew,xnew)
    print '(a,*(f10.5,1x))','Bandwidths:          ',fit%bw
end program conditional_kde_example
