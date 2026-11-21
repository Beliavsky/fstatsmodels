! SPDX-License-Identifier: MIT
! Profile-ML and REML for a Gaussian random-intercept mixed linear model.
program mixedlm_random_intercept
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : mixedlm_fit, mixedlm_results
    implicit none
    integer, parameter :: dp=real64, n=240
    integer :: i,grp,g(n)
    real(dp) :: x(n,3),y(n),t,group_effect
    type(mixedlm_results) :: ml,reml
    do i=1,n
        grp=(i-1)/6+1
        t=real(i,dp)
        g(i)=300+11*grp
        x(i,1)=1.0_dp
        x(i,2)=sin(0.371_dp*t)+0.3_dp*cos(0.099_dp*t)
        x(i,3)=cos(0.229_dp*t)+0.2_dp*sin(0.377_dp*t)
        group_effect=0.8_dp*sin(0.63_dp*real(grp,dp))
        y(i)=1.2_dp+0.55_dp*x(i,2)-0.32_dp*x(i,3)+group_effect+0.25_dp*cos(0.731_dp*t)
    end do
    ml=mixedlm_fit(y,x,g,reml=.false.)
    reml=mixedlm_fit(y,x,g,reml=.true.)
    if (ml%status/=0 .or. reml%status/=0) error stop 'MixedLM example failed'
    print '(a,i0)', 'Random-intercept groups: ',reml%n_groups
    print '(a,3f13.7)', 'ML coefficients: ',ml%fe_params
    print '(a,3f13.7)', 'REML coefficients: ',reml%fe_params
    print '(a,f13.7)', 'ML random-intercept variance: ',ml%random_var
    print '(a,f13.7)', 'REML random-intercept variance: ',reml%random_var
    print '(a,f13.7)', 'REML residual variance: ',reml%scale
    print '(a,f13.7)', 'REML log likelihood: ',reml%llf
end program mixedlm_random_intercept
