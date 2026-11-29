program test_order_statistics
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : order_statistic_distribution, order_statistic_logtails, order_statistic_logdensity
    use scifort_normal, only : normal_logpdf, normal_logcdf, normal_logsf, normal_ppf, normal_isf
    use scifort_math, only : log1p_safe, expm1_safe, log1pexp, positive_infinity, negative_infinity, quiet_nan
    implicit none
    type(order_statistic_distribution) :: d, fallback, empty
    integer :: code,n,k,status,i,unit,nprob,nquant,upper,ncheck,nseed,j
    integer, allocatable :: seed(:)
    real(dp) :: x,p,ref(3),actual(3),maxprob,maxquant,err,expected,got,lo,hi,lc,ls,lf,lg,mean,var,tol
    real(dp), allocatable :: draws(:)
    character(512) :: path
    path = 'test/fixtures/order_statistics_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) nprob
    maxprob = 0.0_dp
    maxquant = 0.0_dp
    ncheck = 0
    do i=1,nprob
        read(unit,*) code,n,k,x,ref
        call initialize(d,code,n,k,.true.)
        actual = [d%logpdf(x),d%logcdf(x),d%logsf(x)]
        err = maxval(abs(actual-ref)/max(1.0_dp,abs(ref)))
        tol = 2.0e-10_dp
        if (n >= 1000000) tol = 5.0e-7_dp
        if (.not.all(ieee_is_finite(actual)).or.err > tol) then
            print *, 'case ',i,code,n,k,x
            print *, 'actual ',actual,'ref ',ref,'err ',err
            error stop 'probability reference'
        end if
        maxprob = max(maxprob,err)
        ncheck = ncheck+3
        call check([d%pdf(x),d%cdf(x),d%sf(x)],exp(ref),tol,'probabilities')
        call check([d%cdf(x)+d%sf(x)],[1.0_dp],1.0e-12_dp,'complement')
        call tails(x,[real(code,dp)],lf,lg)
        call order_statistic_logtails(lf,lg,n,k,lc,ls)
        call check([order_statistic_logdensity(lf,lg,lp(x,[real(code,dp)]),n,k),lc,ls],actual,1.0e-13_dp,'low level')
    end do
    print '(a,i0,a,es12.4)', 'PASS ',nprob,' probability cases; max scaled error ',maxprob
    read(unit,*) nquant
    do i=1,nquant
        read(unit,*) code,n,k,p,upper,expected
        call initialize(d,code,n,k,.true.)
        if (upper == 0) then
            got = d%ppf(p)
        else
            got = d%isf(p)
        end if
        call check_quantile(got,expected)
        ! Recheck selected cases without inverse callbacks, including tiny
        ! probabilities and both unbounded and finite support.
        if (mod(i,7) == 0) then
            call initialize(fallback,code,n,k,.false.)
            if (upper == 0) then
                got = fallback%ppf(p)
            else
                got = fallback%isf(p)
            end if
            call check_quantile(got,expected)
        end if
    end do
    close(unit)
    print '(a,i0,a,es12.4)', 'PASS ',nquant,' quantiles; max scaled error ',maxquant
    ! Endpoints, ordinary-probability callbacks, validation and assignment.
    call initialize(d,4,10,1,.true.)
    call d%support(lo,hi)
    call check([lo,hi,d%pdf(0.0_dp),d%pdf(1.0_dp),d%cdf(0.0_dp),d%cdf(1.0_dp), &
        d%ppf(0.0_dp),d%isf(0.0_dp)],[0.0_dp,1.0_dp,10.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp], &
        1.0e-14_dp,'endpoint')
    call fallback%init(10,1,[4.0_dp],0.0_dp,1.0_dp,status,base_pdf=base_density,base_cdf=base_cdf,base_sf=base_sf)
    if (status /= 0) error stop 'ordinary initialization'
    call check([fallback%cdf(0.1_dp),fallback%ppf(0.4_dp)],[d%cdf(0.1_dp),d%ppf(0.4_dp)],1.0e-13_dp,'ordinary callbacks')
    fallback = d
    call check([fallback%sf(0.2_dp)],[d%sf(0.2_dp)],1.0e-14_dp,'copy')
    call d%init(5,0,[4.0_dp],0.0_dp,1.0_dp,status,base_pdf=base_density,base_cdf=base_cdf)
    if (status == 0.or..not.ieee_is_nan(d%cdf(0.5_dp))) error stop 'invalid rank'
    call d%init(5,3,[4.0_dp],0.0_dp,1.0_dp,status,base_pdf=base_density)
    if (status == 0) error stop 'missing probability callback'
    if (.not.ieee_is_nan(empty%pdf(0.5_dp))) error stop 'empty object'
    call order_statistic_logtails(log(0.2_dp),log(0.4_dp),10,5,lc,ls)
    if (.not.ieee_is_nan(lc).or..not.ieee_is_nan(ls)) error stop 'inconsistent tails'
    call initialize(d,2,100,100,.true.)
    call check([d%logsf(1000.0_dp)],[log(100.0_dp)-1000.0_dp],1.0e-14_dp,'underflow tail')
    if (.not.ieee_is_nan(d%isf(-1.0_dp))) error stop 'bad probability'
    ! Exact-law sampling checks for uniform order statistics (beta law).
    call random_seed(size=nseed)
    allocate(seed(nseed),draws(40000))
    seed = 12345 + [(37*i,i=1,nseed)]
    call random_seed(put=seed)
    do j=1,3
        k = 10*j
        if (j == 1) k = 1
        if (j == 2) k = 10
        if (j == 3) k = 20
        n = 20
        call initialize(d,4,n,k,.true.)
        call d%rvs(draws)
        if (any(draws < 0.0_dp).or.any(draws > 1.0_dp).or..not.all(ieee_is_finite(draws))) error stop 'RVS support'
        mean = real(k,dp)/real(n+1,dp)
        var = mean*(1.0_dp-mean)/real(n+2,dp)
        if (abs(sum(draws)/size(draws)-mean)>6.0_dp*sqrt(var/size(draws))) error stop 'RVS mean'
        if (abs(sum((draws-mean)**2)/size(draws)-var)>0.05_dp*var) error stop 'RVS variance'
        x = d%ppf(0.8_dp)
        if (abs(real(count(draws<=x),dp)/size(draws)-0.8_dp)>0.012_dp) error stop 'RVS quantile'
    end do
    print '(a,i0,a)', 'PASS ',ncheck,' scalar checks and 120000 random variates'
contains
    subroutine check(a,b,tol,label)
        real(dp), intent(in) :: a(:),b(:),tol
        character(*), intent(in) :: label
        if (.not.all(ieee_is_finite(a)).or.maxval(abs(a-b)/max(1.0_dp,abs(b)))>tol) then
            print *,label,a,b
            error stop 'comparison'
        end if
        ncheck = ncheck+size(a)
    end subroutine
    subroutine check_quantile(a,b)
        real(dp), intent(in) :: a,b
        real(dp) :: scale,tol,e
        scale = max(1.0_dp,abs(b))
        if ((code == 3.or.code == 4).and.b < 0.01_dp) scale = max(tiny(1.0_dp),abs(b))
        e = abs(a-b)/scale
        tol = 2.0e-9_dp
        if (.not.ieee_is_finite(a).or.e>tol) then
            print *, 'quantile ',i,code,n,k,p,upper,' actual ',a,'reference ',b,' error ',e
            error stop 'quantile'
        end if
        maxquant = max(maxquant,e)
        ncheck = ncheck+1
    end subroutine
    subroutine initialize(model,code,n,k,with_inverse)
        type(order_statistic_distribution), intent(out) :: model
        integer, intent(in) :: code,n,k
        logical, intent(in) :: with_inverse
        real(dp) :: a,b
        integer :: stat
        a = negative_infinity(0.0_dp)
        b = positive_infinity(0.0_dp)
        if (code >= 3) a = 0.0_dp
        if (code == 4) b = 1.0_dp
        if (with_inverse) then
            call model%init(n,k,[real(code,dp)],a,b,stat,base_logpdf=lp,base_logtails=tails,base_ppf=bp,base_isf=bs)
        else
            call model%init(n,k,[real(code,dp)],a,b,stat,base_logpdf=lp,base_logtails=tails)
        end if
        if (stat /= 0) error stop 'initialization'
    end subroutine
    subroutine tails(x,params,lc,ls)
        real(dp), intent(in) :: x,params(:)
        real(dp), intent(out) :: lc,ls
        select case(nint(params(1)))
        case(1)
            lc = normal_logcdf(x)
            ls = normal_logsf(x)
        case(2)
            lc = -log1pexp(-x)
            ls = -log1pexp(x)
        case(3)
            lc = log(-expm1_safe(-x))
            ls = -x
        case default
            lc = log(x)
            ls = log1p_safe(-x)
        end select
    end subroutine
    function lp(x,params) result(v)
        real(dp), intent(in) :: x,params(:)
        real(dp) :: v
        select case(nint(params(1)))
        case(1)
            v = normal_logpdf(x)
        case(2)
            v = -log1pexp(-x)-log1pexp(x)
        case(3)
            v = -x
        case default
            v = 0.0_dp
        end select
    end function
    function bp(p,params) result(v)
        real(dp), intent(in) :: p,params(:)
        real(dp) :: v
        select case(nint(params(1)))
        case(1)
            v = normal_ppf(p)
        case(2)
            v = log(p)-log1p_safe(-p)
        case(3)
            v = -log1p_safe(-p)
        case default
            v = p
        end select
    end function
    function bs(p,params) result(v)
        real(dp), intent(in) :: p,params(:)
        real(dp) :: v
        select case(nint(params(1)))
        case(1)
            v = normal_isf(p)
        case(2)
            v = log1p_safe(-p)-log(p)
        case(3)
            v = -log(p)
        case default
            v = 1.0_dp-p
        end select
    end function
    function base_density(x,params) result(v)
        real(dp), intent(in) :: x,params(:)
        real(dp) :: v
        v = exp(lp(x,params))
    end function
    function base_cdf(x,params) result(v)
        real(dp), intent(in) :: x,params(:)
        real(dp) :: v,c,s
        call tails(x,params,c,s)
        v = exp(c)
    end function
    function base_sf(x,params) result(v)
        real(dp), intent(in) :: x,params(:)
        real(dp) :: v,c,s
        call tails(x,params,c,s)
        v = exp(s)
    end function
end program
