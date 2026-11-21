! SPDX-License-Identifier: MIT
program panel_sandwich_covariance_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results, sandwich_covariance_result, &
        cov_nw_panel, cov_nw_groupsum
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: ng=4, nt=6, n=ng*nt, k=3
    real(dp) :: x(n,k), y(n)
    integer :: time(n), bounds(2,ng)
    integer :: g, t, i
    type(regression_results) :: fit
    type(sandwich_covariance_result) :: panel, driscoll_kraay

    do g=1,ng
        bounds(1,g)=(g-1)*nt+1
        bounds(2,g)=g*nt
        do t=1,nt
            i=(g-1)*nt+t
            time(i)=t-1
            x(i,:)=[1.0_dp,real(t-3,dp)/5.0_dp,real(g-2,dp)/2.0_dp]
            y(i)=1.5_dp+0.7_dp*x(i,2)-0.3_dp*x(i,3) &
                +0.2_dp*sin(real(i,dp))+0.1_dp*cos(real(t,dp))
        end do
    end do
    fit=ols(y,x)
    if (fit%status/=0) error stop 'OLS failed'
    panel=cov_nw_panel(fit,nlags=2,groupidx=bounds,kernel='bartlett',correction='cluster')
    driscoll_kraay=cov_nw_groupsum(fit,nlags=2,time=time,kernel='bartlett',correction='none')
    if (panel%status/=0) error stop 'Panel HAC failed'
    if (driscoll_kraay%status/=0) error stop 'Driscoll-Kraay failed'
    print '(a,3f13.8)', 'Panel HAC standard errors: ', &
        [(sqrt(max(0.0_dp,panel%cov(i,i))),i=1,k)]
    print '(a,3f13.8)', 'Driscoll-Kraay standard errors: ', &
        [(sqrt(max(0.0_dp,driscoll_kraay%cov(i,i))),i=1,k)]
end program panel_sandwich_covariance_example
