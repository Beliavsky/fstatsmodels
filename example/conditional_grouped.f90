! SPDX-License-Identifier: MIT
! ConditionalLogit and ConditionalPoisson: group intercepts conditioned out.
program conditional_grouped
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : conditional_logit_fit, conditional_poisson_fit, conditional_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: x(n,2),off(n),linear,mu,threshold,t
    integer :: g(n),yl(n),yp(n),i,grp
    type(conditional_results) :: logistic,poisson
    do i=1,n
        t=real(i,dp)
        grp=(i-1)/5+1
        g(i)=1000+7*grp
        x(i,1)=sin(0.191_dp*t)+0.4_dp*cos(0.43_dp*t)
        x(i,2)=cos(0.167_dp*t)+0.2_dp*sin(0.61_dp*t)
        off(i)=0.10_dp*sin(0.07_dp*t)
        linear=0.6_dp*x(i,1)-0.4_dp*x(i,2)+off(i)+0.4_dp*sin(0.7_dp*real(grp,dp))
        threshold=1.0_dp/(1.0_dp+exp(-linear))
        yl(i)=0
        if (abs(sin(0.819_dp*t+0.23_dp*real(grp,dp)))<threshold) yl(i)=1
        mu=exp(0.3_dp+0.5_dp*x(i,1)-0.35_dp*x(i,2)+off(i))
        yp(i)=int(mu*(0.55_dp+0.9_dp*abs(cos(0.73_dp*t+0.21_dp*real(grp,dp)))))
    end do
    logistic=conditional_logit_fit(yl,x,g,offset=off)
    poisson=conditional_poisson_fit(yp,x,g,offset=off)
    if (logistic%status/=0) error stop 'Conditional logistic regression did not converge'
    if (poisson%status/=0) error stop 'Conditional Poisson regression did not converge'
    print '(a,i0,a,i0)', 'Conditional logistic informative groups: ',logistic%n_groups_used, &
        '/',logistic%n_groups
    print '(a,2f13.7)', 'Logit coefficients: ',logistic%params
    print '(a,2f13.7)', 'Logit standard errors: ',logistic%bse
    print '(a,f14.7)', 'Logit conditional log likelihood: ',logistic%llf
    print '(a,i0,a,i0)', 'Conditional Poisson informative groups: ',poisson%n_groups_used, &
        '/',poisson%n_groups
    print '(a,2f13.7)', 'Poisson coefficients: ',poisson%params
    print '(a,2f13.7)', 'Poisson standard errors: ',poisson%bse
    print '(a,f14.7)', 'Poisson conditional log likelihood: ',poisson%llf
end program conditional_grouped
