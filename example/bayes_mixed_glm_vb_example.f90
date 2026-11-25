program bayes_mixed_glm_vb_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : poisson_bayes_mixed_glm_vb_fit, bayes_mixed_glm_vb_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=40, q=5
    real(dp) :: y(n),x(n,2),z(n,q),eta,tm
    integer :: ident(q),i,g
    type(bayes_mixed_glm_vb_results) :: fit
    ident=0
    z=0.0_dp
    do i=1,n
        g=mod(i-1,q)+1
        x(i,1)=1.0_dp
        x(i,2)=real(i-1,dp)/real(n-1,dp)-0.5_dp
        z(i,g)=1.0_dp
        eta=0.25_dp+0.40_dp*x(i,2)+0.20_dp*sin(real(g,dp))
        tm=exp(eta)
        y(i)=real(nint(tm+0.25_dp*sin(real(3*i,dp))),dp)
        y(i)=max(0.0_dp,y(i))
    end do
    fit=poisson_bayes_mixed_glm_vb_fit(y,x,z,ident,fe_p=2.0_dp,vcp_p=0.75_dp)
    print '(a,i0,2a)','VB status ',fit%status,': ',trim(fit%message)
    print '(a,es16.8)','ELBO ',fit%elbo
    print '(a,*(f12.6,1x))','fixed-effect means ',fit%fe_mean
    print '(a,*(f12.6,1x))','fixed-effect SDs ',fit%fe_sd
    print '(a,*(f12.6,1x))','random-effect means ',fit%vc_mean
    if (fit%status/=0) error stop 'VB example failed'
end program bayes_mixed_glm_vb_example
