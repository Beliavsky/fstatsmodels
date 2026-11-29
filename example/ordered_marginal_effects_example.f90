! SPDX-License-Identifier: MIT
program ordered_marginal_effects_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: ordered_logit_fit, ordered_results, ordered_marginal_effects_results
    implicit none
    integer, parameter :: dp=real64, n=200
    real(dp) :: x(n,2), latent(n), t
    integer :: y(n), i
    type(ordered_results) :: fit
    type(ordered_marginal_effects_results) :: me
    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(0.17_dp*t)+t/150.0_dp
        x(i,2)=cos(0.11_dp*t)+t/180.0_dp
        latent(i)=0.55_dp*x(i,1)-0.75_dp*x(i,2)+0.95_dp*sin(1.123_dp*t)+0.75_dp*cos(0.553_dp*t)
    end do
    y=0
    where (latent>=-1.05_dp) y=1
    where (latent>=0.10_dp) y=2
    where (latent>=1.15_dp) y=3
    fit=ordered_logit_fit(y,x)
    if (fit%status/=0) error stop fit%message
    me=fit%get_margeff(at='overall')
    if (me%status/=0.or..not.me%has_inference) error stop me%message
    print '(a)', 'Category   Predictor      Avg effect       SE'
    do i=1,fit%n_categories
        print '(i8,i12,2f16.7)', i-1,1,me%margeff(1,i),me%margeff_se(1,i)
        print '(i8,i12,2f16.7)', i-1,2,me%margeff(2,i),me%margeff_se(2,i)
    end do
end program ordered_marginal_effects_example
