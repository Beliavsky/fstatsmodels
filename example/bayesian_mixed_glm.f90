! SPDX-License-Identifier: MIT
program bayesian_mixed_glm
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : poisson_bayes_mixed_glm_fit, binomial_bayes_mixed_glm_fit, &
        bayes_mixed_glm_results
    implicit none
    integer, parameter :: dp=real64,n=96,ng=8
    real(dp) :: x(n,2),z(n,ng),y_count(n),y_binary(n),mu,eta,aa,u
    integer :: i,g
    integer :: ident(ng)
    type(bayes_mixed_glm_results) :: pois,bern
    ident=0
    z=0.0_dp
    do i=1,n
        g=(i-1)/12+1
        aa=real(i,dp)
        x(i,:)=[1.0_dp,sin(0.19_dp*aa)]
        z(i,g)=1.0_dp
        u=0.7_dp*sin(0.8_dp*real(g,dp))
        eta=0.3_dp+0.55_dp*x(i,2)+u
        mu=exp(eta)
        y_count(i)=real(max(0,nint(mu+0.8_dp*sin(1.19_dp*aa))),dp)
        eta=-0.2_dp+0.8_dp*x(i,2)+u
        mu=1.0_dp/(1.0_dp+exp(-eta))
        y_binary(i)=0.0_dp
        if (sin(2.37_dp*aa)+0.3_dp*cos(0.67_dp*aa)<2.0_dp*mu-1.0_dp) y_binary(i)=1.0_dp
    end do
    pois=poisson_bayes_mixed_glm_fit(y_count,x,z,ident,fe_p=2.0_dp,vcp_p=0.6_dp)
    bern=binomial_bayes_mixed_glm_fit(y_binary,x,z,ident,fe_p=2.0_dp,vcp_p=0.6_dp)
    if (pois%status/=0 .or. bern%status/=0) error stop 'Bayesian GLMM example fitting failed'
    print '(a,2f11.6)', 'Poisson fixed effects: ',pois%fe_mean
    print '(a,f11.6)', 'Poisson random intercept SD: ',pois%random_sd(1)
    print '(a,2f11.6)', 'Binomial fixed effects: ',bern%fe_mean
    print '(a,f11.6)', 'Binomial random intercept SD: ',bern%random_sd(1)
    print '(a,2f15.6)', 'Joint MAP log posterior: ',pois%logposterior,bern%logposterior
end program bayesian_mixed_glm
