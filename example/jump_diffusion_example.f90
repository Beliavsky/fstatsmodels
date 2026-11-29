program jump_diffusion_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : merton_jump_model, merton_jump_fit, merton_jump_results, &
        compound_poisson_simulate, compound_poisson_cumulants
    implicit none
    integer, parameter :: dp=real64,n=1000
    type(merton_jump_model) :: model,start
    type(merton_jump_results) :: fit
    real(dp), allocatable :: paths(:,:),jump_paths(:,:)
    real(dp) :: t(n+1),mean,variance,c(2),r
    integer :: i,ns
    integer, allocatable :: seed(:),counts(:,:)

    call random_seed(size=ns)
    allocate(seed(ns)); seed=38097; call random_seed(put=seed)
    model=merton_jump_model(drift=0.06_dp,sigma=0.16_dp,rate=1.6_dp, &
        jump_mean=-0.45_dp,jump_sd=0.14_dp)
    ! Simulate log price. Use exp(paths) for level prices.
    t=[(real(i,dp)/4.0_dp,i=0,n)]
    paths=model%simulate(0.0_dp,t,1,counts=counts)
    start=merton_jump_model(0.04_dp,0.2_dp,1.4_dp,-0.4_dp,0.2_dp)
    fit=merton_jump_fit(paths(:,1),t,start,lower=[-1.0_dp,0.03_dp,0.1_dp,-2.0_dp,0.02_dp], &
        upper=[1.0_dp,0.6_dp,8.0_dp,2.0_dp,0.8_dp])
    print '(a,i0,2a)', 'MLE status ',fit%status,': ',fit%message
    print '(a,5f11.5)', 'Fitted drift, sigma, rate, jump mean, jump sd: ', &
        fit%model%drift,fit%model%sigma,fit%model%rate,fit%model%jump_mean,fit%model%jump_sd
    print '(a,f12.5)', 'Conditional log likelihood: ',fit%loglike
    call fit%model%moments(1.0_dp,mean,variance)
    print '(a,2f12.5)', 'One-year log-return mean and variance: ',mean,variance
    print '(a,f12.6)', 'One-year probability of losing 20% or more: ',fit%model%cdf(log(0.8_dp),1.0_dp)

    ! A compound Poisson process with exponential jumps of mean one.
    jump_paths=compound_poisson_simulate(2.0_dp,[0.0_dp,0.25_dp,1.0_dp],10000,exponential_jump)
    c=compound_poisson_cumulants(2.0_dp,1.0_dp,[1.0_dp,2.0_dp])
    r=sum(jump_paths(3,:))/size(jump_paths,2)
    print '(a,3f12.5)', 'Compound Poisson: simulated mean, theoretical mean, variance: ',r,c
contains
    function exponential_jump() result(v)
        real(dp) :: v,u
        call random_number(u)
        v=-log(max(u,tiny(u)))
    end function exponential_jump
end program jump_diffusion_example
