program zinbp_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: zero_inflated_negative_binomial_p_fit, zero_inflated_results
    use statsmodels_count_restricted, only: count_simulate_model
    implicit none
    integer, parameter :: dp=real64,n=1200
    real(dp) :: x(n,2),z(n,2),off(n)
    real(dp), allocatable :: y(:)
    type(zero_inflated_results) :: fit
    integer :: i,rng,p
    logical :: ok
    x(:,1)=1.0_dp;z(:,1)=1.0_dp;off=0.0_dp
    do i=1,n
        x(i,2)=sin(real(i,dp)/17.0_dp)
        z(i,2)=cos(real(i,dp)/23.0_dp)
    end do
    rng=12345
    call count_simulate_model([-0.4_dp,0.6_dp,1.5_dp,0.4_dp,log(0.8_dp)],x,z,off,'zinb1',.false.,rng,y,ok)
    if (.not.ok) error stop 'Simulation failed'
    do p=1,2
        fit=zero_inflated_negative_binomial_p_fit(y,x,exog_infl=z,p=p)
        if (fit%status/=0) error stop fit%message
        print *, 'Model: ',trim(fit%model),'  coefficients: ',fit%params
        print *, 'Standard errors: ',fit%bse
        print *, 'Log likelihood, AIC: ',fit%llf,fit%aic
    end do
end program zinbp_example
