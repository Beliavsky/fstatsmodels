program diffusion_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : diffusion_model, diffusion_fit_results, diffusion_fit, diffusion_ou, &
        brownian_bridge_simulate
    implicit none
    integer, parameter :: dp = real64, n = 501
    type(diffusion_model) :: model
    type(diffusion_fit_results) :: fit
    real(dp) :: t(n), m, v
    real(dp), allocatable :: paths(:,:), bridge(:,:)
    integer :: i, ns
    integer, allocatable :: seed(:)
    call random_seed(size=ns)
    allocate(seed(ns))
    seed = 20261127
    call random_seed(put=seed)
    t = [(0.1_dp*(i-1),i=1,n)]
    model = diffusion_model(family=diffusion_ou,mu=1.5_dp,sigma=0.3_dp,kappa=0.8_dp)
    paths = model%simulate(2.0_dp,t,1)
    fit = diffusion_fit(paths(:,1),t,diffusion_ou)
    if (fit%status /= 0) error stop 'diffusion fit failed'
    print '(a,3f12.6)', 'True mu, sigma, kappa:   ',model%mu,model%sigma,model%kappa
    print '(a,3f12.6)', 'Fitted mu, sigma, kappa: ',fit%model%mu,fit%model%sigma,fit%model%kappa
    print '(a,f12.6)', 'Conditional log likelihood: ',fit%loglike
    call fit%model%moments(paths(n,1),1.0_dp,m,v)
    print '(a,2f12.6)', 'One-year forecast mean and variance: ',m,v
    bridge = brownian_bridge_simulate(0.0_dp,1.0_dp,t(:11),0.3_dp,2)
    print '(a,2f12.6)', 'Bridge endpoints: ',bridge(1,1),bridge(11,1)
end program diffusion_example
