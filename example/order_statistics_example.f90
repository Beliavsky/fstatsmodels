program order_statistics_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : order_statistic_distribution
    use scifort_normal, only : normal_logpdf, normal_logcdf, normal_logsf, normal_ppf, normal_isf
    use scifort_math, only : negative_infinity, positive_infinity
    implicit none
    type(order_statistic_distribution) :: model
    integer, parameter :: n = 100
    integer :: k, status, j
    integer, parameter :: ranks(3) = [1,50,100]
    real(dp) :: draws(10000)
    print '(a)', 'Order statistics of 100 independent standard normal observations'
    print '(a)', '  Rank       5% quantile        Median       95% quantile       Simulated mean'
    do j = 1,size(ranks)
        k = ranks(j)
        call model%init(n,k,[0.0_dp,1.0_dp],negative_infinity(0.0_dp),positive_infinity(0.0_dp),status, &
            base_logpdf=logdensity,base_logtails=logtails,base_ppf=quantile,base_isf=inv_survival)
        if (status /= 0) error stop 'order statistic initialization failed'
        call model%rvs(draws)
        print '(i6,4f18.6)', k,model%ppf(0.05_dp),model%ppf(0.5_dp),model%isf(0.05_dp),sum(draws)/size(draws)
    end do
    print '(a,f12.8)', 'P(maximum of 100 > 4) = ', model%sf(4.0_dp)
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
end program order_statistics_example
