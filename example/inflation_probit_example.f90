program inflation_probit_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_results, count_marginal_effects
    use statsmodels_count_restricted, only: count_simulate_model
    implicit none
    integer, parameter :: n=1200
    real(dp) :: x(n,2),z(n,2),off(n)
    real(dp), allocatable :: y(:)
    integer :: i,rng
    logical :: ok
    type(zero_inflated_results) :: fit
    type(count_marginal_effects) :: effects
    x(:,1)=1.0_dp
    z(:,1)=1.0_dp
    do i=1,n
        x(i,2)=sin(real(i,dp)*0.21_dp)
        z(i,2)=cos(real(i,dp)*0.19_dp)
    end do
    off=0.0_dp
    rng=532123
    call count_simulate_model([-0.5_dp,0.7_dp,1.2_dp,0.35_dp],x,z,off,'zip',.false.,rng,y,ok,inflation='probit')
    if (.not.ok) error stop 'simulation failed'
    fit=zero_inflated_poisson_fit(y,x,z,inflation='probit',cov_type='HC0')
    if (fit%status/=0) error stop fit%message
    effects=fit%marginal_effects(x,z)
    print *, 'Inflation link: ',fit%inflation
    print *, 'Coefficients: ',fit%params
    print *, 'Robust SE: ',fit%bse
    print *, 'Mean partial effects, count and inflation: ',effects%ame_count,effects%ame_gate
end program inflation_probit_example
