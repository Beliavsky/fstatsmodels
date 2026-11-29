program kou_jump_diffusion_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : kou_jump_model, kou_jump_fit, kou_jump_results
    implicit none
    type(kou_jump_model) :: model, start
    type(kou_jump_results) :: fit
    real(dp), allocatable :: paths(:,:)
    integer, allocatable :: seed(:)
    integer, parameter :: n = 300
    real(dp) :: t(n+1),mean,var
    integer :: i,nseed

    model = kou_jump_model(0.07_dp,0.24_dp,1.8_dp,0.62_dp,0.28_dp,0.19_dp)
    call model%moments(1.0_dp,mean,var)
    print '(a,2f12.6)', 'One-year log-return mean and variance: ',mean,var
    print '(a,f12.8)', 'P(log return < -0.30): ',model%cdf(-0.3_dp,1.0_dp)
    print '(a,f12.8)', 'P(log return >  0.30): ',model%sf(0.3_dp,1.0_dp)
    call model%price_moments(100.0_dp,1.0_dp,mean,var)
    print '(a,2f12.4)', 'One-year price mean and variance: ',mean,var

    ! Simulate one log-price path on an irregular grid and fit drift and
    ! diffusion volatility, holding jump-law parameters fixed.
    t(1) = 0.0_dp
    do i=2,n+1
        t(i) = t(i-1)+0.1_dp+0.02_dp*real(mod(i,7),dp)
    end do
    call random_seed(size=nseed)
    allocate(seed(nseed))
    seed = [(18471+31*i,i=1,nseed)]
    call random_seed(put=seed)
    paths = model%simulate(log(100.0_dp),t,1)
    start = kou_jump_model(0.0_dp,0.32_dp,model%rate,model%p,model%up_scale,model%down_scale)
    fit = kou_jump_fit(paths(:,1),t,start,free=[.true.,.true.,.false.,.false.,.false.,.false.])
    print '(a,l1,2(a,f12.6))', 'Converged: ',fit%converged,'  drift: ',fit%model%drift,'  sigma: ',fit%model%sigma
    print '(a,f12.6)', 'Conditional log likelihood: ',fit%loglike
    if (.not. fit%converged) error stop 'Kou example failed to converge'
end program kou_jump_diffusion_example
