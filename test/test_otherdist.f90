program test_otherdist
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels, only : order_statistic_distribution, parametric_mixture_distribution, &
        clipped_continuous_distribution, mixture_success, mixture_invalid, mixture_cutoff, mixture_budget
    use scifort_normal, only : normal_logpdf, normal_logcdf, normal_logsf, normal_ppf, normal_isf
    use scifort_math, only : positive_infinity, negative_infinity, quiet_nan, log1p_safe, expm1_safe, log1pexp
    implicit none
    type(parametric_mixture_distribution) :: m,copy,empty
    type(clipped_continuous_distribution) :: c,ce
    type(order_statistic_distribution) :: base,parts(3),bad
    integer :: i,j,n,k,unit,status,upper,ncheck,nseed,prev
    integer, allocatable :: seed(:),labels(:),which(:)
    real(dp), allocatable :: w(:),draws(:)
    real(dp) :: x,p,ref(4),got,mp,mq,cp,cq,lo,hi,a,b,mu,var,expected
    character(512) :: path
    path = 'test/fixtures/otherdist_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    ncheck = 0
    mp=0.0_dp; mq=0.0_dp; cp=0.0_dp; cq=0.0_dp
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) n
    prev=0
    do i=1,n
        read(unit,*) k,x,ref(:3)
        if (prev/=k) call initialize_mixture(m,k)
        prev=k
        call check([m%logpdf(x),m%logcdf(x),m%logsf(x)],ref(:3),3.0e-12_dp,mp,'mixture logs',k,x)
        call check([m%pdf(x),m%cdf(x),m%sf(x)],exp(ref(:3)),3.0e-12_dp,mp,'mixture probabilities',k,x)
        call check([m%cdf(x)+m%sf(x)],[1.0_dp],3.0e-15_dp,mp,'mixture complement',k,x)
    end do
    print '(a,i0,a,es12.4)', 'PASS ',n,' mixture probability cases; maximum scaled error ',mp
    read(unit,*) n
    prev=0
    do i=1,n
        read(unit,*) k,p,upper,expected
        if (prev/=k) call initialize_mixture(m,k)
        prev=k
        if (upper==0) then
            got=m%ppf(p)
        else
            got=m%isf(p)
        end if
        call check([got],[expected],8.0e-12_dp,mq,'mixture quantile',k,p)
    end do
    print '(a,i0,a,es12.4)', 'PASS ',n,' mixture quantiles; maximum scaled error ',mq
    read(unit,*) n
    prev=0
    do i=1,n
        read(unit,*) k,x,ref
        if (prev/=k) call initialize_clipped(c,k)
        prev=k
        call check([c%logpdf(x),c%logpmf(x),c%logcdf(x),c%logsf(x)],ref,3.0e-12_dp,cp,'clipped logs',k,x)
        call check([c%pdf(x),c%pmf(x),c%cdf(x),c%sf(x)],exp(ref),3.0e-12_dp,cp,'clipped probabilities',k,x)
        call check([c%cdf(x)+c%sf(x)],[1.0_dp],3.0e-15_dp,cp,'clipped complement',k,x)
    end do
    print '(a,i0,a,es12.4)', 'PASS ',n,' clipped probability cases; maximum scaled error ',cp
    read(unit,*) n
    prev=0
    do i=1,n
        read(unit,*) k,p,upper,expected
        if (prev/=k) call initialize_clipped(c,k)
        prev=k
        if (upper==0) then
            got=c%ppf(p)
        else
            got=c%isf(p)
        end if
        call check([got],[expected],8.0e-12_dp,cq,'clipped quantile',k,p)
    end do
    close(unit)
    print '(a,i0,a,es12.4)', 'PASS ',n,' clipped quantiles; maximum scaled error ',cq

    ! Disjoint supports, retained mass, and rare normalized weights.
    call initialize_mixture(m,5)
    call m%support(lo,hi)
    call check([lo,hi,m%ppf(0.0_dp),m%ppf(1.0_dp),m%isf(0.0_dp),m%isf(1.0_dp),m%ppf(0.5_dp)], &
        [-2.0_dp,4.0_dp,-2.0_dp,4.0_dp,4.0_dp,-2.0_dp,-1.0_dp],1.0e-14_dp,mq,'support and plateau',5,0.0_dp)
    call initialize_mixture(m,6)
    call check([m%logpdf(-1.5_dp),m%logcdf(0.0_dp)],[-600.0_dp*log(10.0_dp),-600.0_dp*log(10.0_dp)], &
        2.0e-14_dp,mp,'underflow weights',6,0.0_dp)
    call initialize_mixture(m,4)
    call m%mixing_mass(a,b)
    ! Check against explicit PMF sum and normalized weights.
    expected=0.0_dp
    do i=0,12
        expected=expected+poisson_pmf(i)
    end do
    call check([a,b],[expected,1.0_dp-expected],1.0e-14_dp,mp,'explicit retained mass',4,0.0_dp)
    call m%weights(w,labels)
    if (size(w)/=13.or.any(labels/=[(i,i=0,12)])) error stop 'mixing labels'
    call check([sum(w)],[1.0_dp],1.0e-14_dp,mp,'normalized weights',4,0.0_dp)
    copy=m
    call check([copy%logpdf(2.0_dp)],[m%logpdf(2.0_dp)],1.0e-14_dp,mp,'copy',4,2.0_dp)
    call m%init_discrete(0,2,poisson_pmf,poisson_component,status,max_omitted=0.01_dp)
    if (status/=mixture_cutoff.or..not.ieee_is_nan(m%cdf(0.0_dp))) error stop 'cutoff not enforced'
    call m%mixing_mass(a,b)
    if (b<0.01_dp) error stop 'omitted mass on cutoff failure'
    call m%init_discrete(-huge(1),huge(1),poisson_pmf,poisson_component,status,max_components=100)
    if (status/=mixture_budget) error stop 'range budget'
    call m%init_discrete(4,3,poisson_pmf,poisson_component,status)
    if (status/=mixture_invalid) error stop 'invalid range'
    call initialize_base(parts(1),1,0.0_dp,1.0_dp)
    call initialize_base(parts(3),1,1.0_dp,2.0_dp)
    call m%init(parts,[1.0_dp,0.0_dp,2.0_dp],status,labels=[-2,100,5])
    if (status/=0) error stop 'zero weight component'
    call m%weights(w,labels)
    if (size(w)/=2.or.any(labels/=[-2,5])) error stop 'zero weight filtering'
    call m%init(parts,[1.0_dp,-1.0_dp,2.0_dp],status)
    if (status/=mixture_invalid) error stop 'negative weight'
    call m%init(parts,[1.0_dp,1.0_dp,2.0_dp],status)
    if (status/=mixture_invalid) error stop 'uninitialized component'
    call m%init(parts,[0.0_dp,0.0_dp,0.0_dp],status)
    if (status/=mixture_invalid) error stop 'zero total weight'
    call m%init(parts,[1.0_dp,0.0_dp,2.0_dp],status,truncated=.true.)
    if (status/=mixture_invalid) error stop 'invalid probability weights'
    if (.not.ieee_is_nan(empty%ppf(0.5_dp)).or..not.ieee_is_nan(ce%pmf(0.0_dp))) error stop 'empty objects'
    call m%init(parts,[huge(1.0_dp),0.0_dp,huge(1.0_dp)],status)
    if (status/=0) error stop 'large finite relative weights'
    call m%weights(w)
    call check(w,[0.5_dp,0.5_dp],1.0e-14_dp,mp,'overflow-safe normalization',0,0.0_dp)
    if (.not.ieee_is_nan(m%ppf(-1.0_dp)).or..not.ieee_is_nan(m%isf(quiet_nan(0.0_dp)))) error stop 'invalid quantiles'
    call c%init(bad,status,clip_lower=0.0_dp)
    if (status/=mixture_invalid) error stop 'invalid clipping base'
    call c%init(parts(1),status,clip_lower=2.0_dp,clip_upper=1.0_dp)
    if (status/=mixture_invalid) error stop 'reversed clips'
    call c%init(parts(1),status,clip_lower=positive_infinity(0.0_dp))
    if (status/=mixture_invalid) error stop 'infinite atom'
    call initialize_clipped(c,3)
    call c%support(lo,hi)
    call check([lo,hi,c%ppf(0.0_dp),c%ppf(1.0_dp),c%isf(0.0_dp),c%isf(1.0_dp)], &
        [-1.5_dp,2.0_dp,-1.5_dp,2.0_dp,2.0_dp,-1.5_dp],1.0e-14_dp,cq,'clipped endpoints',3,0.0_dp)
    call check([c%pmf(lo),c%cdf(lo),c%sf(lo),c%pmf(hi),c%pdf(hi),c%sf(hi)], &
        [exp(normal_logcdf(lo)),exp(normal_logcdf(lo)),exp(normal_logsf(lo)),exp(normal_logsf(hi)),0.0_dp,0.0_dp], &
        1.0e-14_dp,cp,'atom convention',3,0.0_dp)
    call check([c%ppf(c%cdf(lo)),c%isf(c%sf(lo))],[lo,lo],1.0e-14_dp,cq,'at lower atom quantile',3,0.0_dp)
    call initialize_clipped(c,7)
    call check([c%logpmf(-40.0_dp),c%logpmf(40.0_dp)],[normal_logcdf(-40.0_dp),normal_logsf(40.0_dp)], &
        1.0e-14_dp,cp,'underflow atoms',7,0.0_dp)
    ! Scale extreme tests using analytic uniform quantiles.
    call initialize_base(base,4,0.0_dp,1.0e-150_dp)
    call m%init([base],[1.0_dp],status)
    if (status/=0) error stop 'small scale init'
    if (abs(m%ppf(0.25_dp)/2.5e-151_dp-1.0_dp)>1.0e-13_dp) error stop 'small scale quantile'
    call initialize_base(base,4,0.0_dp,1.0e150_dp)
    call m%init([base],[1.0_dp],status)
    if (status/=0) error stop 'large scale init'
    if (abs(m%isf(0.25_dp)/7.5e149_dp-1.0_dp)>1.0e-13_dp) error stop 'large scale quantile'

    ! Fixed random seed; check mixing-label frequencies and conditional moments.
    call random_seed(size=nseed)
    allocate(seed(nseed)); seed=[(12345+97*i,i=1,nseed)]
    call random_seed(put=seed)
    n=80000
    allocate(draws(n),which(n))
    call initialize_mixture(m,4)
    call m%weights(w,labels)
    call m%rvs(draws,which)
    if (.not.all(ieee_is_finite(draws))) error stop 'invalid draws'
    do i=1,size(w)
        k=labels(i)
        j=count(which==k)
        if (abs(real(j,dp)-n*w(i))>7.0_dp*sqrt(n*w(i)*(1.0_dp-w(i)))+3.0_dp) error stop 'component frequency'
        if (j<100) cycle
        mu=sum(draws,mask=which==k)/j
        var=sum((draws-mu)**2,mask=which==k)/j
        expected=0.4_dp+0.1_dp*k
        if (abs(mu-real(k,dp))>7.0_dp*expected/sqrt(real(j,dp))) error stop 'conditional mean'
        if (abs(var-expected**2)>8.0_dp*expected**2*sqrt(2.0_dp/j)) error stop 'conditional variance'
    end do
    call initialize_clipped(c,3)
    call c%rvs(draws)
    call c%support(lo,hi)
    if (any(draws<lo).or.any(draws>hi)) error stop 'clipped draws out of support'
    do i=1,2
        x=lo
        if (i==2) x=hi
        p=c%pmf(x)
        if (abs(count(draws==x)-n*p)>7.0_dp*sqrt(n*p*(1.0_dp-p))+3.0_dp) error stop 'clipped atom frequency'
    end do
    ! Analytic first moment of the clipped standard normal.
    expected=lo*c%pmf(lo)+hi*c%pmf(hi)+exp(normal_logpdf(lo))-exp(normal_logpdf(hi))
    if (abs(sum(draws)/n-expected)>0.025_dp) error stop 'clipped mean'
    call initialize_clipped(c,6)
    call c%rvs(draws(:10))
    if (any(draws(:10)/=0.7_dp)) error stop 'degenerate draws'
    print '(a,i0,a)', 'PASS ',ncheck,' scalar comparisons and 160000 simulated variates'
contains
    subroutine check(actual,expected,tol,maxerr,what,case,x)
        real(dp), intent(in) :: actual(:),expected(:),tol,x
        real(dp), intent(inout) :: maxerr
        character(*), intent(in) :: what
        integer, intent(in) :: case
        real(dp) :: err
        integer :: j
        do j=1,size(actual)
            ncheck=ncheck+1
            if (ieee_is_finite(expected(j)).and.ieee_is_finite(actual(j))) then
                err=abs(actual(j)-expected(j))/max(1.0_dp,abs(expected(j)))
                if (err<=tol) then
                    maxerr=max(maxerr,err)
                    cycle
                end if
            else if (.not.ieee_is_nan(actual(j)).and.actual(j)==expected(j)) then
                cycle
            end if
            print *, what,' case ',case,' x/p ',x,' coordinate ',j
            print *, 'actual ',actual,' expected ',expected
            error stop 'otherdist numerical comparison'
        end do
    end subroutine

    subroutine initialize_base(d,kind,loc,scale)
        type(order_statistic_distribution), intent(out) :: d
        integer, intent(in) :: kind
        real(dp), intent(in) :: loc,scale
        real(dp) :: lo,hi
        integer :: s
        lo=negative_infinity(0.0_dp)
        hi=positive_infinity(0.0_dp)
        if (kind==3.or.kind==4) lo=loc
        if (kind==4) hi=loc+scale
        call d%init(1,1,[real(kind,dp),loc,scale],lo,hi,s,base_logpdf=base_lp,base_logtails=base_tails, &
            base_ppf=base_ppf,base_isf=base_isf)
        if (s/=0) error stop 'base init'
    end subroutine

    subroutine initialize_mixture(d,code)
        type(parametric_mixture_distribution), intent(out) :: d
        integer, intent(in) :: code
        type(order_statistic_distribution) :: comps(3),two(2),six(6)
        real(dp) :: w(6)
        integer :: s,j
        select case(code)
        case(1)
            call initialize_base(comps(1),1,-2.0_dp,0.7_dp)
            call initialize_base(comps(2),1,0.5_dp,1.3_dp)
            call initialize_base(comps(3),1,3.0_dp,2.0_dp)
            call d%init(comps,[0.2_dp,0.3_dp,0.5_dp],s)
        case(2)
            call initialize_base(comps(1),1,-40.0_dp,1.0_dp)
            call initialize_base(comps(2),1,0.0_dp,0.7_dp)
            call initialize_base(comps(3),1,3.0_dp,2.0_dp)
            call d%init(comps,[1.0e-250_dp,1.0_dp,0.1_dp],s)
        case(3)
            call initialize_base(comps(1),2,-1.0_dp,2.0_dp)
            call initialize_base(comps(2),3,0.0_dp,1.5_dp)
            call initialize_base(comps(3),4,-2.0_dp,5.0_dp)
            call d%init(comps,[2.0_dp,3.0_dp,4.0_dp],s)
        case(4)
            call d%init_discrete(0,12,poisson_pmf,poisson_component,s)
        case(5,6)
            call initialize_base(two(1),4,-2.0_dp,1.0_dp)
            call initialize_base(two(2),4,3.0_dp,1.0_dp)
            if (code==5) then
                call d%init(two,[0.5_dp,0.5_dp],s)
            else
                call d%init(two,[1.0e-300_dp,1.0e300_dp],s)
            end if
        case(7)
            do j=0,5
                call initialize_base(six(j+1),1,real(j,dp),0.8_dp+0.1_dp*j)
                w(j+1)=exp(log_gamma(6.0_dp)-log_gamma(real(j+1,dp))-log_gamma(real(6-j,dp)) &
                    +j*log(0.35_dp)+(5-j)*log(0.65_dp))
            end do
            call d%init(six,w,s)
        case default
            error stop 'unknown mixture code'
        end select
        if (s/=0) error stop 'mixture init'
    end subroutine

    subroutine initialize_clipped(d,code)
        type(clipped_continuous_distribution), intent(out) :: d
        integer, intent(in) :: code
        type(order_statistic_distribution) :: b
        real(dp) :: lo,hi
        integer :: s
        lo=negative_infinity(0.0_dp); hi=positive_infinity(0.0_dp)
        select case(code)
        case(1)
            call initialize_base(b,1,0.5_dp,1.3_dp); lo=0.0_dp
        case(2)
            call initialize_base(b,1,-1.0_dp,2.0_dp); hi=1.25_dp
        case(3)
            call initialize_base(b,1,0.0_dp,1.0_dp); lo=-1.5_dp; hi=2.0_dp
        case(4)
            call initialize_base(b,4,-2.0_dp,5.0_dp); lo=-1.0_dp; hi=1.0_dp
        case(5)
            call initialize_base(b,4,-2.0_dp,5.0_dp); lo=4.0_dp
        case(6)
            call initialize_base(b,1,0.0_dp,1.0_dp); lo=0.7_dp; hi=0.7_dp
        case(7)
            call initialize_base(b,1,0.0_dp,1.0_dp); lo=-40.0_dp; hi=40.0_dp
        case(8)
            call initialize_base(b,4,-2.0_dp,5.0_dp); hi=-3.0_dp
        case(9)
            call initialize_base(b,2,-1.0_dp,2.0_dp); lo=-1000.0_dp; hi=1000.0_dp
        case(10)
            call initialize_base(b,1,0.0_dp,1.0_dp)
        case default
            error stop 'unknown clipping code'
        end select
        call d%init(b,s,clip_lower=lo,clip_upper=hi)
        if (s/=0) error stop 'clipped init'
    end subroutine

    function poisson_pmf(k) result(p)
        integer, intent(in) :: k
        real(dp) :: p
        p=0.0_dp
        if (k>=0) p=exp(-2.5_dp+k*log(2.5_dp)-log_gamma(real(k,dp)+1.0_dp))
    end function

    subroutine poisson_component(k,component,status)
        integer, intent(in) :: k
        type(order_statistic_distribution), intent(out) :: component
        integer, intent(out) :: status
        call initialize_base(component,1,real(k,dp),0.4_dp+0.1_dp*k)
        status=0
    end subroutine

    function base_lp(x,params) result(v)
        real(dp), intent(in) :: x,params(:)
        real(dp) :: v,z
        z=(x-params(2))/params(3)
        select case(nint(params(1)))
        case(1)
            v=normal_logpdf(x,params(2),params(3))
        case(2)
            v=-abs(z)-2.0_dp*log1pexp(-abs(z))-log(params(3))
        case(3)
            v=-z-log(params(3))
        case(4)
            v=-log(params(3))
        end select
    end function

    subroutine base_tails(x,params,lc,ls)
        real(dp), intent(in) :: x,params(:)
        real(dp), intent(out) :: lc,ls
        real(dp) :: z
        z=(x-params(2))/params(3)
        select case(nint(params(1)))
        case(1)
            lc=normal_logcdf(x,params(2),params(3)); ls=normal_logsf(x,params(2),params(3))
        case(2)
            lc=-log1pexp(-z); ls=-log1pexp(z)
        case(3)
            lc=log(-expm1_safe(-z)); ls=-z
        case(4)
            lc=log(z); ls=log1p_safe(-z)
        end select
    end subroutine

    function base_ppf(p,params) result(v)
        real(dp), intent(in) :: p,params(:)
        real(dp) :: v
        select case(nint(params(1)))
        case(1)
            v=normal_ppf(p,params(2),params(3))
        case(2)
            v=params(2)+params(3)*(log(p)-log1p_safe(-p))
        case(3)
            v=params(2)-params(3)*log1p_safe(-p)
        case(4)
            v=params(2)+params(3)*p
        end select
    end function

    function base_isf(p,params) result(v)
        real(dp), intent(in) :: p,params(:)
        real(dp) :: v
        select case(nint(params(1)))
        case(1)
            v=normal_isf(p,params(2),params(3))
        case(2)
            v=params(2)+params(3)*(log1p_safe(-p)-log(p))
        case(3)
            v=params(2)-params(3)*log(p)
        case(4)
            v=params(2)+params(3)*(1.0_dp-p)
        end select
    end function
end program test_otherdist
