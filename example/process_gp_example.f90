! SPDX-License-Identifier: MIT
program process_gp_example
    !! Demonstrate ProcessMLE and a separate dense exact GP posterior.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : process_mle_loglike, gp_exact_fit, gp_exact_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: t(6),y(6),mean_design(6,1),scale_design(6,1),smooth_design(6,1), &
        theta(3),x(1,1),z(1,1),ny(1),noise(1,1),ll
    real(dp), allocatable :: pm(:),cov(:,:),obscov(:,:)
    integer :: groups(6),status
    type(gp_exact_results) :: gp
    t=[0.0_dp,0.5_dp,1.0_dp,0.0_dp,0.5_dp,1.0_dp]
    groups=[2,2,2,5,5,5]
    y=[1.1_dp,0.8_dp,1.2_dp,0.5_dp,0.7_dp,0.9_dp]
    mean_design=1.0_dp;scale_design=1.0_dp;smooth_design=1.0_dp
    theta=[0.9_dp,log(0.6_dp),log(0.7_dp)]
    ll=process_mle_loglike(y,mean_design,scale_design,smooth_design,t,groups,theta,status=status)
    if (status/=0) error stop 'ProcessMLE likelihood failed'
    print '(a,f12.7)', 'Grouped ProcessMLE loglike: ',ll
    x=0.0_dp;z=0.0_dp;ny=3.0_dp;noise=1.0_dp
    gp=gp_exact_fit(x,ny,noise,2.0_dp,[0.7_dp])
    if (gp%status/=0) error stop 'Exact GP fit failed'
    call gp%predict(z,pm,cov,status,future_noise_cov=reshape([0.5_dp],[1,1]), &
        observation_cov=obscov)
    if (status/=0) error stop 'Exact GP prediction failed'
    print '(a,f12.7)', 'Exact GP posterior mean: ',pm(1)
    print '(a,f12.7)', 'Latent posterior variance: ',cov(1,1)
    print '(a,f12.7)', 'Noisy posterior variance: ',obscov(1,1)
end program process_gp_example
