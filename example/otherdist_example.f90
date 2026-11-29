program otherdist_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : order_statistic_distribution, parametric_mixture_distribution, &
        clipped_continuous_distribution, mixture_success
    use scifort_normal, only : normal_logpdf, normal_logcdf, normal_logsf, normal_ppf, normal_isf
    use scifort_math, only : negative_infinity, positive_infinity
    implicit none
    type(order_statistic_distribution) :: components(2)
    type(parametric_mixture_distribution) :: mix, poisson_mix
    type(clipped_continuous_distribution) :: clipped
    integer :: status, labels(10000)
    real(dp) :: x(10000), retained, omitted
    call make_normal(components(1),-1.0_dp,0.7_dp,status)
    if (status /= mixture_success) error stop 'normal component'
    call make_normal(components(2),3.0_dp,1.5_dp,status)
    if (status /= mixture_success) error stop 'normal component'
    call mix%init(components,[0.75_dp,0.25_dp],status)
    if (status /= mixture_success) error stop 'finite mixture'
    print '(a,f12.6)', 'Mixture density at zero: ',mix%pdf(0.0_dp)
    print '(a,f12.6)', 'Mixture median: ',mix%ppf(0.5_dp)
    print '(a,f12.6)', 'Mixture 99th percentile: ',mix%isf(0.01_dp)
    call mix%rvs(x,labels)
    print '(a,f12.6)', 'Simulated mean (theoretical mean zero): ',sum(x)/size(x)
    ! Conditional distribution of the retained Poisson mixing indices.
    call poisson_mix%init_discrete(0,12,mixing_pmf,component_for_index,status,max_omitted=1.0e-4_dp)
    if (status /= mixture_success) error stop 'discrete mixture'
    call poisson_mix%mixing_mass(retained,omitted)
    print '(a,es15.6)', 'Omitted mixing probability: ',omitted
    print '(a,f12.6)', 'Poisson-normal mixture median: ',poisson_mix%ppf(0.5_dp)
    ! Density and atom probability are deliberately different quantities.
    call clipped%init(components(2),status,clip_lower=0.0_dp,clip_upper=4.0_dp)
    if (status /= mixture_success) error stop 'clipped distribution'
    print '(a,f12.6)', 'Point mass at zero: ',clipped%pmf(0.0_dp)
    print '(a,f12.6)', 'Point mass at four: ',clipped%pmf(4.0_dp)
    print '(a,f12.6)', 'Interior density at two: ',clipped%pdf(2.0_dp)
    print '(a,f12.6)', 'P(Y > 0): ',clipped%sf(0.0_dp)
    print '(a,f12.6)', 'Clipped 95th percentile: ',clipped%ppf(0.95_dp)
contains
    function logdensity(x,params) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: params(:)
        real(dp) :: v
        v = normal_logpdf(x,params(1),params(2))
    end function
    subroutine logtails(x,params,lc,ls)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: params(:)
        real(dp), intent(out) :: lc
        real(dp), intent(out) :: ls
        lc = normal_logcdf(x,params(1),params(2))
        ls = normal_logsf(x,params(1),params(2))
    end subroutine
    function quantile(p,params) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: params(:)
        real(dp) :: v
        v = normal_ppf(p,params(1),params(2))
    end function
    function inv_survival(q,params) result(v)
        real(dp), intent(in) :: q
        real(dp), intent(in) :: params(:)
        real(dp) :: v
        v = normal_isf(q,params(1),params(2))
    end function
    subroutine make_normal(d,loc,scale,status)
        type(order_statistic_distribution), intent(out) :: d
        real(dp), intent(in) :: loc
        real(dp), intent(in) :: scale
        integer, intent(out) :: status
        call d%init(1,1,[loc,scale],negative_infinity(0.0_dp),positive_infinity(0.0_dp),status, &
            base_logpdf=logdensity,base_logtails=logtails,base_ppf=quantile,base_isf=inv_survival)
    end subroutine
    function mixing_pmf(k) result(p)
        integer, intent(in) :: k
        real(dp) :: p
        p=0.0_dp
        if (k>=0) p=exp(-2.5_dp+k*log(2.5_dp)-log_gamma(real(k,dp)+1.0_dp))
    end function
    subroutine component_for_index(k,d,status)
        integer, intent(in) :: k
        type(order_statistic_distribution), intent(out) :: d
        integer, intent(out) :: status
        call make_normal(d,real(k,dp),0.4_dp+0.1_dp*k,status)
    end subroutine
end program otherdist_example
