! SPDX-License-Identifier: MIT
program gp_projected_example
    !! Exact and inducing-point approximate GP fitting for a 1-D dataset.
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only : gp_projected_fit, gp_projected_results, &
        gp_exact_fit, gp_exact_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=12, m=4, nq=3
    real(dp) :: x(1,n),inducing(1,m),query(1,nq),y(n),noise(n),full_noise(n,n)
    real(dp), allocatable :: mean(:),latent(:,:),observation(:,:)
    integer :: i,status
    type(gp_projected_results) :: fit
    type(gp_exact_results) :: exact
    do i=1,n
        x(1,i)=-2.0_dp+4.0_dp*real(i-1,dp)/real(n-1,dp)
        y(i)=sin(x(1,i))+0.04_dp*cos(3.0_dp*x(1,i))
    end do
    inducing(1,:)=x(1,[1,4,8,12])
    query(1,:)=[-0.9_dp,0.0_dp,1.1_dp]
    noise=0.08_dp
    fit=gp_projected_fit(x,y,noise,inducing,1.0_dp,[0.9_dp],method='fitc')
    if (fit%status/=0) error stop 'Projected GP failed'
    call fit%predict(query,mean,latent,status, &
        future_noise_var=[0.02_dp,0.02_dp,0.02_dp],observation_cov=observation)
    if (status/=0) error stop 'Projected GP prediction failed'
    print '(a,f12.7)', 'FITC log likelihood: ',fit%llf
    print '(a,3f11.6)', 'FITC predictive means: ',mean
    print '(a,3f11.6)', 'FITC latent variances: ',[(latent(i,i),i=1,nq)]
    print '(a,3f11.6)', 'FITC noisy variances: ',[(observation(i,i),i=1,nq)]
    full_noise=0.0_dp
    do i=1,n
        full_noise(i,i)=noise(i)
    end do
    exact=gp_exact_fit(x,y,full_noise,1.0_dp,[0.9_dp])
    if (exact%status/=0) error stop 'Exact GP comparison failed'
    print '(a,f12.7)', 'Exact log likelihood: ',exact%llf
end program gp_projected_example
