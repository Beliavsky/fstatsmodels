program test_transformed_distribution
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_negative_inf, &
        ieee_is_nan, ieee_is_finite, ieee_quiet_nan
    use statsmodels, only : transformed_distribution
    use scifort_normal, only : normal_pdf, normal_cdf, normal_sf, normal_logcdf, normal_logsf, normal_ppf, normal_isf
    use scifort_math, only : log1p_safe, expm1_safe, log1pexp
    implicit none
    integer, parameter :: dp = real64
    type(transformed_distribution) :: model, invalid
    real(dp) :: par(3), y, f, c, s, p, qp, q, qs, l, r, lc, ls, inf, got, maxerr
    integer :: i, j, n, k, mode, info, unit, checks, quantiles
    character(len=512) :: path
    inf = ieee_value(0.0_dp,ieee_positive_inf)
    checks = 0
    quantiles = 0
    maxerr = 0.0_dp
    path = 'test/fixtures/transformed_distribution_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) n
    do i=1,n
        read(unit,*) k,par(2:3),y,f,c,s,p,qp,q,qs
        par(1) = real(k,dp)
        do mode=1,4
            call setup(model,par,mode,info)
            if (info /= 0) error stop 'init failed'
            call compare(model%pdf(y),f,'density')
            call compare(model%cdf(y),c,'cdf')
            call compare(model%sf(y),s,'sf')
            call model%logtails(y,lc,ls)
            call compare(lc,log(c),'logcdf')
            call compare(ls,log(s),'logsf')
            got = model%ppf(p,info)
            if (info /= 0) error stop 'ppf failed'
            call compare(got,qp,'ppf')
            got = model%isf(q,info)
            if (info /= 0) error stop 'isf failed'
            call compare(got,qs,'isf')
            quantiles = quantiles+2
            call model%support(l,r)
            if (model%cdf(l) /= 0.0_dp.or.model%sf(l) /= 1.0_dp) error stop 'lower boundary'
            if (model%cdf(r) /= 1.0_dp.or.model%sf(r) /= 0.0_dp) error stop 'upper boundary'
            if (model%ppf(0.0_dp) /= l.or.model%isf(1.0_dp) /= l) error stop 'quantile lower endpoint'
            if (model%ppf(1.0_dp) /= r.or.model%isf(0.0_dp) /= r) error stop 'quantile upper endpoint'
            if (k == 8) then
                call compare(model%transform(1.0_dp),1.0_dp,'forward')
            else
                call compare(model%transform(par(2)),forward(par(2),par),'forward')
            end if
        end do
    end do
    close(unit)
    ! Extreme tails: Y=exp(X) with standard logistic X gives F(y)=y/(1+y).
    k=9; i=0; mode=3
    call setup(model,[9.0_dp,0.0_dp,1.0_dp],3,info)
    if (info /= 0) error stop 'extreme setup'
    do j=10,300,10
        q=10.0_dp**(-j)
        got=model%isf(q,info)
        if (info /= 0) error stop 'extreme isf'
        call compare(got*q,1.0_dp-q,'extreme isf relative')
        got=model%ppf(q,info)
        if (info /= 0) error stop 'extreme ppf'
        call compare(got/q,1.0_dp/(1.0_dp-q),'extreme ppf relative')
        call compare(model%logsf(1.0_dp/q),-log1p_safe(1.0_dp/q),'extreme logsf')
        call compare(model%logcdf(q),log(q)-log1p_safe(q),'extreme logcdf')
    end do
    ! U-shaped transform must compute the two tails directly rather than
    ! as 1-CDF. Squared standard normal: P(Y>1600) = 2 P(Z>40).
    k=4
    call setup(model,[4.0_dp,0.0_dp,1.0_dp],3,info)
    call compare(model%logsf(1600.0_dp),log(2.0_dp)+normal_logsf(40.0_dp),'square far tail')
    if (model%logsf(1600.0_dp) >= -750.0_dp) error stop 'expected sub-underflow log tail'
    if (ieee_is_finite(model%pdf(0.0_dp)).or.ieee_is_nan(model%pdf(0.0_dp))) error stop 'turn singularity'
    ! Hump-shaped transformation reverses the two tails.
    k=5
    call setup(model,[5.0_dp,0.0_dp,1.0_dp],3,info)
    call compare(model%logcdf(-1600.0_dp),log(2.0_dp)+normal_logsf(40.0_dp),'hump far tail')
    ! Absolute value has a finite turning-point density.
    k=3
    call setup(model,[3.0_dp,0.0_dp,1.0_dp],3,info)
    call compare(model%pdf(0.0_dp),2.0_dp*normal_pdf(0.0_dp),'fold boundary density')
    ! Branch clipping, support, and normalization on unequal support.
    k=6
    call setup(model,[6.0_dp,2.0_dp,1.0_dp],3,info)
    call model%support(l,r)
    if (l /= 0.0_dp.or.r /= 4.0_dp) error stop 'asymmetric support'
    call compare(model%cdf(2.25_dp),2.5_dp/3.0_dp,'clipped branch cdf')
    call compare(model%pdf(2.25_dp),1.0_dp/9.0_dp,'clipped branch pdf')
    if (model%pdf(-1.0_dp) /= 0.0_dp.or.model%pdf(5.0_dp) /= 0.0_dp) error stop 'outside density'
    ! A simple numerical integral after removing the sqrt singularity.
    got=0.0_dp
    do j=1,2000
        y=(real(j,dp)-0.5_dp)/1000.0_dp
        got=got+model%pdf(y*y)*2.0_dp*y/1000.0_dp
    end do
    call compare(got,1.0_dp,'normalized density')
    ! Invalid state/input and reinitialization clear all optional callbacks.
    if (.not.ieee_is_nan(invalid%cdf(0.0_dp))) error stop 'uninitialized object'
    got=model%ppf(-0.1_dp,info)
    if (info == 0.or..not.ieee_is_nan(got)) error stop 'invalid probability'
    if (.not.ieee_is_nan(model%pdf(ieee_value(0.0_dp,ieee_quiet_nan)))) error stop 'nan input'
    call model%init_monotone([1.0_dp,0.0_dp,1.0_dp],1.0_dp,0.0_dp,forward,inverse_left, &
        deriv_left,base_pdf,info,base_cdf=base_cdf)
    if (info == 0.or..not.ieee_is_nan(model%cdf(0.0_dp))) error stop 'invalid reinitialization'
    call model%init_two_branch([4.0_dp,0.0_dp,1.0_dp],-inf,inf,0.0_dp,forward,inverse_left,inverse_right, &
        deriv_left,deriv_right,base_pdf,info,hump=.true.,base_cdf=base_cdf)
    if (info == 0) error stop 'invalid branch shape accepted'
    print '(a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',n,' reference rows, ',quantiles, &
        ' quantile inversions, ',checks,' scalar comparisons, max scaled error ',maxerr
contains
    subroutine compare(actual,ref,label)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: ref
        character(len=*), intent(in) :: label
        real(dp) :: err
        err=abs(actual-ref)/(1.0_dp+abs(ref))
        if (.not.ieee_is_finite(actual).or.err>2.0e-8_dp) then
            print *, 'FAIL: ',label,' row ',i,' case ',k,' mode ',mode
            print *, actual,ref,err
            error stop 'comparison failed'
        end if
        checks=checks+1
        maxerr=max(maxerr,err)
    end subroutine

    subroutine setup(d,a,m,status)
        type(transformed_distribution), intent(out) :: d
        real(dp), intent(in) :: a(:)
        integer, intent(in) :: m
        integer, intent(out) :: status
        integer :: kk
        real(dp) :: lo,hi,t
        kk=nint(a(1)); lo=-inf; hi=inf; t=0.0_dp
        if (kk==6.or.kk==7) then
            t=a(2); lo=t-a(3); hi=t+2.0_dp*a(3)
        else if (kk==8) then
            lo=0.0_dp
        end if
        if (kk==1.or.kk==2.or.kk==8.or.kk==9.or.kk==10.or.kk==11) then
            select case(m)
            case(1)
                call d%init_monotone(a,lo,hi,forward,inverse_left,deriv_left,base_pdf,status, &
                    decreasing=kk==2.or.kk==8.or.kk==11,base_cdf=base_cdf)
            case(2)
                call d%init_monotone(a,lo,hi,forward,inverse_left,deriv_left,base_pdf,status, &
                    decreasing=kk==2.or.kk==8.or.kk==11,base_cdf=base_cdf,base_sf=base_sf)
            case(3)
                call d%init_monotone(a,lo,hi,forward,inverse_left,deriv_left,base_pdf,status, &
                    decreasing=kk==2.or.kk==8.or.kk==11,base_logtails=base_logtails)
            case(4)
                call d%init_monotone(a,lo,hi,forward,inverse_left,deriv_left,base_pdf,status, &
                    decreasing=kk==2.or.kk==8.or.kk==11,base_logtails=base_logtails, &
                    base_ppf=base_ppf,base_isf=base_isf)
            end select
        else
            select case(m)
            case(1)
                call d%init_two_branch(a,lo,hi,t,forward,inverse_left,inverse_right,deriv_left,deriv_right, &
                    base_pdf,status,hump=kk==5.or.kk==7,base_cdf=base_cdf)
            case(2)
                call d%init_two_branch(a,lo,hi,t,forward,inverse_left,inverse_right,deriv_left,deriv_right, &
                    base_pdf,status,hump=kk==5.or.kk==7,base_cdf=base_cdf,base_sf=base_sf)
            case(3,4)
                call d%init_two_branch(a,lo,hi,t,forward,inverse_left,inverse_right,deriv_left,deriv_right, &
                    base_pdf,status,hump=kk==5.or.kk==7,base_logtails=base_logtails)
            end select
        end if
    end subroutine

    function forward(x,a) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: a(:)
        real(dp) :: v
        select case(nint(a(1)))
        case(1,9); v=exp(x)
        case(2); v=-exp(x)
        case(10); v=5.0_dp+exp(x)
        case(11); v=-5.0_dp-exp(x)
        case(3); v=abs(x)
        case(4); v=x*x
        case(5); v=-x*x
        case(6); v=(x-a(2))**2
        case(7); v=-(x-a(2))**2
        case(8)
            if (x==0.0_dp) then
                v=inf
            else
                v=1.0_dp/x
            end if
        end select
    end function

    function inverse_left(y,a) result(v)
        real(dp), intent(in) :: y
        real(dp), intent(in) :: a(:)
        real(dp) :: v
        select case(nint(a(1)))
        case(1,9); v=log(y)
        case(2); v=log(-y)
        case(10); v=log(y-5.0_dp)
        case(11); v=log(-y-5.0_dp)
        case(3); v=-y
        case(4); v=-sqrt(y)
        case(5); v=-sqrt(-y)
        case(6); v=a(2)-sqrt(y)
        case(7); v=a(2)-sqrt(-y)
        case(8); v=1.0_dp/y
        end select
    end function

    function inverse_right(y,a) result(v)
        real(dp), intent(in) :: y
        real(dp), intent(in) :: a(:)
        real(dp) :: v
        select case(nint(a(1)))
        case(3); v=y
        case(4); v=sqrt(y)
        case(5); v=sqrt(-y)
        case(6); v=a(2)+sqrt(y)
        case(7); v=a(2)+sqrt(-y)
        end select
    end function

    function deriv_left(y,a) result(v)
        real(dp), intent(in) :: y
        real(dp), intent(in) :: a(:)
        real(dp) :: v
        select case(nint(a(1)))
        case(1,2,9); v=1.0_dp/y
        case(10); v=1.0_dp/(y-5.0_dp)
        case(11); v=1.0_dp/(y+5.0_dp)
        case(3); v=-1.0_dp
        case(4,6)
            if (y==0.0_dp) then
                v=-inf
            else
                v=-0.5_dp/sqrt(y)
            end if
        case(5,7)
            if (y==0.0_dp) then
                v=inf
            else
                v=0.5_dp/sqrt(-y)
            end if
        case(8); v=-1.0_dp/y/y
        end select
    end function

    function deriv_right(y,a) result(v)
        real(dp), intent(in) :: y
        real(dp), intent(in) :: a(:)
        real(dp) :: v
        v=-deriv_left(y,a)
    end function

    function base_pdf(x,a) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: a(:)
        real(dp) :: v,cl,sl
        select case(nint(a(1)))
        case(6,7); v=1.0_dp/(3.0_dp*a(3))
        case(8); v=a(3)*exp(-a(3)*x)
        case(9)
            call base_logtails(x,a,cl,sl)
            v=exp(cl+sl)/a(3)
        case default; v=normal_pdf(x,a(2),a(3))
        end select
    end function

    subroutine base_logtails(x,a,cl,sl)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: a(:)
        real(dp), intent(out) :: cl
        real(dp), intent(out) :: sl
        real(dp) :: z,lo,hi
        select case(nint(a(1)))
        case(6,7)
            lo=a(2)-a(3); hi=a(2)+2.0_dp*a(3)
            cl=log((x-lo)/(hi-lo)); sl=log((hi-x)/(hi-lo))
        case(8)
            sl=-a(3)*x; cl=log(-expm1_safe(sl))
        case(9)
            z=(x-a(2))/a(3); cl=-log1pexp(-z); sl=-log1pexp(z)
        case default
            cl=normal_logcdf(x,a(2),a(3)); sl=normal_logsf(x,a(2),a(3))
        end select
    end subroutine

    function base_cdf(x,a) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: a(:)
        real(dp) :: v,cl,sl
        call base_logtails(x,a,cl,sl)
        v=exp(cl)
    end function

    function base_sf(x,a) result(v)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: a(:)
        real(dp) :: v,cl,sl
        call base_logtails(x,a,cl,sl)
        v=exp(sl)
    end function

    function base_ppf(p,a) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: a(:)
        real(dp) :: v
        select case(nint(a(1)))
        case(8); v=-log1p_safe(-p)/a(3)
        case(9); v=a(2)+a(3)*(log(p)-log1p_safe(-p))
        case default; v=normal_ppf(p,a(2),a(3))
        end select
    end function

    function base_isf(p,a) result(v)
        real(dp), intent(in) :: p
        real(dp), intent(in) :: a(:)
        real(dp) :: v
        select case(nint(a(1)))
        case(8); v=-log(p)/a(3)
        case(9); v=a(2)+a(3)*(log1p_safe(-p)-log(p))
        case default; v=normal_isf(p,a(2),a(3))
        end select
    end function
end program test_transformed_distribution
