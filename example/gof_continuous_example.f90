program gof_continuous_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : continuous_gof, continuous_gof_results, gof_bootstrap, gof_stat_names, gof_nstats
    use scifort_normal, only : normal_logcdf, normal_logsf, normal_ppf
    implicit none
    real(dp) :: x(12)=[-1.74_dp,-1.10_dp,-0.45_dp,-0.31_dp,-0.13_dp,0.09_dp, &
        0.38_dp,0.66_dp,0.92_dp,1.03_dp,1.70_dp,2.53_dp]
    type(continuous_gof_results) :: known,estimated,boot
    integer :: i,nseed
    integer, allocatable :: seed(:)

    ! Simple null: the N(0,1) distribution is fully specified before observing x.
    known=continuous_gof(x,logtails=normal_tails,nrep=4999,seed=1729)
    if (known%status/=0) error stop 'known-null GOF failed'
    print '(a)', 'Fully specified N(0,1) null'
    print '(a12,3a14)', 'Statistic','Value','Analytic p','MC p'
    do i=1,gof_nstats
        print '(a12,3f14.6)', gof_stat_names(i),known%statistic(i),known%pvalue(i),known%mc_pvalue(i)
    end do

    ! Composite null: mean and variance are fitted, so uniform-PIT p-values
    ! would be invalid. Simulate from the fitted null and refit each replicate.
    ! Normal location-scale invariance permits simulation from N(0,1) instead.
    estimated=fitted_normal(x)
    call random_seed(size=nseed)
    allocate(seed(nseed)); seed=1729
    call random_seed(put=seed)
    boot=gof_bootstrap(estimated,4999,simulate_and_refit)
    if (boot%status/=0) error stop 'parametric bootstrap failed'
    print '(a)', 'Normal null with estimated mean and variance'
    print '(a12,3a14)', 'Statistic','Value','Bootstrap p','MC SE'
    do i=1,gof_nstats
        print '(a12,3f14.6)', gof_stat_names(i),boot%statistic(i),boot%mc_pvalue(i),boot%mc_se(i)
    end do
contains
    subroutine normal_tails(z,lc,ls)
        real(dp), intent(in) :: z
        real(dp), intent(out) :: lc
        real(dp), intent(out) :: ls
        lc=normal_logcdf(z)
        ls=normal_logsf(z)
    end subroutine
    function fitted_normal(sample) result(out)
        real(dp), intent(in) :: sample(:)
        type(continuous_gof_results) :: out
        real(dp) :: mu,sigma
        mu=sum(sample)/size(sample)
        sigma=sqrt(sum((sample-mu)**2)/size(sample))
        if (sigma<=0.0_dp) return
        out=continuous_gof((sample-mu)/sigma,logtails=normal_tails,calibrate=.false.)
    end function
    subroutine simulate_and_refit(rep,out)
        integer, intent(in) :: rep
        type(continuous_gof_results), intent(out) :: out
        real(dp) :: sample(size(x))
        if (rep<1) return
        call random_number(sample)
        sample=normal_ppf(max(tiny(1.0_dp),sample))
        out=fitted_normal(sample)
    end subroutine
end program
