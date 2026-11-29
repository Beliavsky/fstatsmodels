program levy_processes_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : levy_model, levy_fit, levy_fit_results, levy_nig
    implicit none
    integer, parameter :: dp=real64,n=150
    type(levy_model) :: model,start
    type(levy_fit_results) :: fit
    real(dp) :: t(n+1)
    real(dp), allocatable :: paths(:,:)
    integer :: i
    t=[(real(i,dp)/2.0_dp,i=0,n)]
    model=levy_model(levy_nig,0.3_dp,0.7_dp,0.5_dp)
    paths=model%simulate(0.0_dp,t,1)
    start=levy_model(levy_nig,0.1_dp,0.9_dp,0.8_dp)
    fit=levy_fit(paths(:,1),t,start,lower=[-2.0_dp,0.1_dp,0.05_dp],upper=[2.0_dp,3.0_dp,5.0_dp])
    print *, 'Theta, sigma, kappa: ',fit%model%theta,fit%model%sigma,fit%model%kappa
    print *, 'Log likelihood: ',fit%loglike, ' Status: ',fit%message
end program
