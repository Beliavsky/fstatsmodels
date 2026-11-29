program stochastic_volatility_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : cir_model, cir_fit, cir_fit_results, heston_model
    implicit none
    integer, parameter :: dp=real64, n=241
    type(cir_model) :: cir
    type(cir_fit_results) :: fit
    type(heston_model) :: heston
    real(dp) :: t(n)
    real(dp), allocatable :: v(:,:), x(:,:), vol(:,:)
    integer :: i
    cir=cir_model(kappa=1.5_dp,theta=0.08_dp,sigma=0.4_dp)
    do i=1,n
        t(i)=real(i-1,dp)/12.0_dp
    end do
    v=cir%simulate(0.08_dp,t,1)
    fit=cir_fit(v(:,1),t,cir,lower=[0.05_dp,0.005_dp,0.02_dp],upper=[20.0_dp,0.8_dp,3.0_dp])
    print *, 'CIR fit: ',fit%message
    print *, 'kappa, theta, sigma:',fit%model%kappa,fit%model%theta,fit%model%sigma
    print *, 'Conditional log likelihood:',fit%loglike
    heston=heston_model(cir,mu=0.05_dp,rho=-0.65_dp)
    call heston%simulate(log(100.0_dp),0.08_dp,[0.0_dp,0.25_dp,0.75_dp,1.0_dp],10,x,vol,substeps=16)
    print *, 'Mean terminal variance:',sum(vol(4,:))/size(vol,2)
    print *, 'One-year log-return characteristic function at u=2:',heston%cf(2.0_dp,0.08_dp,1.0_dp)
end program
