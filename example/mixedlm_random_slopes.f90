! SPDX-License-Identifier: MIT
program mixedlm_random_slopes
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: mixedlm_fit, mixedlm_results
    implicit none
    integer, parameter :: dp=real64,ng=35,nper=6,n=ng*nper
    integer :: group(n),g,i,m
    real(dp) :: x(n,3),z(n,2),y(n),u,w,b0,b1
    type(mixedlm_results) :: fit
    m=0
    do g=1,ng
        b0=0.6_dp*sin(0.73_dp*real(g,dp))
        b1=0.4_dp*cos(0.49_dp*real(g,dp))
        do i=1,nper
            m=m+1
            u=sin(0.48_dp*real(i,dp)+0.89_dp*real(g,dp))
            w=cos(1.21_dp*real(i,dp)-0.38_dp*real(g,dp))
            x(m,:)=[1.0_dp,u,w]
            z(m,:)=[1.0_dp,u]
            group(m)=3000-19*g
            y(m)=1.2_dp+0.5_dp*u-0.2_dp*w+b0+b1*u+0.25_dp*sin(1.31_dp*real(m,dp))
        end do
    end do
    fit=mixedlm_fit(y,x,group,reml=.true.,exog_re=z)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'Random-slope MixedLM failed'
    end if
    print *, 'MixedLM fixed effects',fit%fe_params
    print *, 'Random intercept/slope covariance:'
    do i=1,2
        print '(2F14.7)',fit%cov_re(i,:)
    end do
    print *, 'Residual variance, REML log likelihood',fit%scale,fit%llf
end program mixedlm_random_slopes
