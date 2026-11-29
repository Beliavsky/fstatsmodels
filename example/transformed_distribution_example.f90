! Construct a lognormal from normal callbacks and use it for grouped-data fitting.
program transformed_distribution_example
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_quiet_nan
    use statsmodels, only : transformed_distribution, binned_distribution_results, fitbinned
    use scifort_normal, only : normal_pdf, normal_logcdf, normal_logsf, normal_ppf, normal_isf
    implicit none
    integer, parameter :: dp=real64
    type(transformed_distribution) :: model
    type(binned_distribution_results) :: fit
    real(dp) :: inf, edges(7), beta(2), median
    integer :: status
    integer, parameter :: counts(6)=[11,39,68,53,22,7]
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    beta=[0.2_dp,log(0.7_dp)]
    call make_model(model,beta,status)
    if (status /= 0) error stop 'invalid model'
    median=model%ppf(0.5_dp,status)
    if (status /= 0) error stop 'quantile failed'
    print '(a,f12.6)', 'Median: ',median
    print '(a,f12.6)', 'CDF at 2: ',model%cdf(2.0_dp)
    print '(a,f12.6)', 'Density at 2: ',model%pdf(2.0_dp)
    print '(a,f12.6)', '99th percentile: ',model%isf(0.01_dp)
    edges=[0.0_dp,0.4_dp,0.8_dp,1.4_dp,2.4_dp,4.0_dp,inf]
    fit=fitbinned(counts,edges,beta,logtails=grouped_logtails)
    if (.not.fit%converged) error stop 'grouped lognormal fit failed'
    print '(a,f12.6)', 'Fitted log-location: ',fit%params(1)
    print '(a,f12.6)', 'Fitted sigma: ',exp(fit%params(2))
    print '(a,*(f10.3))', 'Fitted bin counts: ',fit%expected
contains
    subroutine make_model(d,a,info)
        type(transformed_distribution), intent(out) :: d
        real(dp), intent(in) :: a(:)
        integer, intent(out) :: info
        call d%init_monotone(a,-inf,inf,exp_transform,log_inverse,log_derivative,base_pdf,info, &
            base_logtails=base_tails,base_ppf=base_ppf,base_isf=base_isf)
    end subroutine
    function exp_transform(x,a) result(y)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: a(:)
        real(dp) :: y
        y=exp(x)
    end function
    function log_inverse(y,a) result(x)
        real(dp), intent(in) :: y
        real(dp), intent(in) :: a(:)
        real(dp) :: x
        x=log(y)
    end function
    function log_derivative(y,a) result(j)
        real(dp), intent(in) :: y
        real(dp), intent(in) :: a(:)
        real(dp) :: j
        j=1.0_dp/y
    end function
    function base_pdf(x,a) result(f)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: a(:)
        real(dp) :: f
        f=normal_pdf(x,a(1),exp(a(2)))
    end function
    subroutine base_tails(x,a,lc,ls)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: a(:)
        real(dp), intent(out) :: lc
        real(dp), intent(out) :: ls
        lc=normal_logcdf(x,a(1),exp(a(2)))
        ls=normal_logsf(x,a(1),exp(a(2)))
    end subroutine
    function base_ppf(p,a) result(x)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: a(:)
        real(dp) :: x
        x=normal_ppf(p,a(1),exp(a(2)))
    end function
    function base_isf(p,a) result(x)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: a(:)
        real(dp) :: x
        x=normal_isf(p,a(1),exp(a(2)))
    end function
    ! Adapter from scalar transformed log tails to the vector fitting callback.
    subroutine grouped_logtails(a,x,lc,ls)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: lc(:)
        real(dp), intent(out) :: ls(:)
        type(transformed_distribution) :: d
        integer :: i, info
        call make_model(d,a,info)
        if (info /= 0) then
            lc=ieee_value(0.0_dp,ieee_quiet_nan)
            ls=lc
            return
        end if
        do i=1,size(x)
            call d%logtails(x(i),lc(i),ls(i))
        end do
    end subroutine
end program transformed_distribution_example
