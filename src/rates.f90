! SPDX-License-Identifier: MIT
! Poisson-rate inference: an independent Fortran 2008 implementation of
! selected methods in statsmodels.stats.rates (reference: statsmodels 0.14.6).
! No NumPy, SciPy, BLAS, or LAPACK dependency is required by this module.
module statsmodels_rates
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.414213562373095048801688724209698_dp
    real(dp), parameter :: tiny_divisor = 1.0e-300_dp
    ! Validated range for new discrete quantile/interval algorithms.
    integer, parameter :: interval_max_count = 100000000
    real(dp), parameter :: interval_max_mean = real(interval_max_count,dp)

    type, public :: poisson_rate_test_result
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: statistic = 0.0_dp
        real(dp) :: pvalue = 1.0_dp
        real(dp) :: pvalue_lower = 1.0_dp
        real(dp) :: pvalue_upper = 1.0_dp
        real(dp) :: statistic_lower = 0.0_dp
        real(dp) :: statistic_upper = 0.0_dp
        real(dp) :: rate1 = 0.0_dp
        real(dp) :: rate2 = 0.0_dp
        real(dp) :: null_value = 0.0_dp
    end type

    type, public :: poisson_rate_interval_result
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: lower = 0.0_dp
        real(dp) :: upper = 0.0_dp
    end type

    public :: test_poisson, confint_poisson
    public :: confint_quantile_poisson, tolerance_int_poisson
    public :: test_poisson_2indep, confint_poisson_2indep, tost_poisson_2indep
    public :: etest_poisson_2indep, nonequivalence_poisson_2indep

contains

    pure real(dp) function normal_sf(z)
        real(dp), intent(in) :: z           !! Standard normal z-score
        normal_sf = 0.5_dp*erfc(z/sqrt_two)
    end function

    pure real(dp) function normal_cdf(z)
        real(dp), intent(in) :: z           !! Standard normal z-score
        normal_cdf = 0.5_dp*erfc(-z/sqrt_two)
    end function

    pure real(dp) function normal_isf(p) result(z)
        !! Inverse normal survival function; monotone bisection is reliable
        !! for the central confidence levels used by the API.
        real(dp), intent(in) :: p           !! Probability strictly between 0 and 1
        real(dp) :: a,b
        integer :: k
        a = -40.0_dp
        b = 40.0_dp
        do k=1,96
            z=0.5_dp*(a+b)
            if (normal_sf(z)>p) then
                a=z
            else
                b=z
            end if
        end do
        z=0.5_dp*(a+b)
    end function

    pure real(dp) function gamma_log_factor(a,x) result(lp)
        !! log(x**a * exp(-x) / gamma(a)), without large cancellation near x=a.
        real(dp), intent(in) :: a
        real(dp), intent(in) :: x
        real(dp) :: d,term,dev,r,r2
        integer :: k
        if (a<16.0_dp) then
            lp=a*log(x)-x-log_gamma(a)
            return
        end if
        d=(x-a)/a
        if (abs(d)<=0.125_dp) then
            ! log(1+d)-d = -d**2/2 + d**3/3 - ...
            term=-d*d/2.0_dp
            dev=term
            do k=3,32
                term=-term*d*real(k-1,dp)/real(k,dp)
                dev=dev+term
                if (abs(term)<=epsilon(1.0_dp)*abs(dev)) exit
            end do
            dev=a*dev
        else
            dev=a*(log(x)-log(a))+(a-x)
        end if
        r=1.0_dp/a
        r2=r*r
        lp=dev+0.5_dp*log(a)-0.91893853320467274178_dp &
            -r*(1.0_dp/12.0_dp+r2*(-1.0_dp/360.0_dp+r2*(1.0_dp/1260.0_dp &
            +r2*(-1.0_dp/1680.0_dp+r2*(1.0_dp/1188.0_dp-r2*691.0_dp/360360.0_dp)))))
    end function

    pure subroutine gamma_tails(a,x,p,q)
        !! Regularized incomplete gamma tails, evaluated directly on the small side.
        real(dp), intent(in) :: a
        real(dp), intent(in) :: x
        real(dp), intent(out) :: p
        real(dp), intent(out) :: q
        real(dp) :: s,term,ap,bb,c,d,h,an,delta,lp
        integer :: k
        if (x<=0.0_dp) then
            p=0.0_dp; q=1.0_dp
            return
        end if
        lp=gamma_log_factor(a,x)
        if (x<a+1.0_dp) then
            ap=a
            term=1.0_dp/a
            s=term
            do k=1,250000
                ap=ap+1.0_dp
                term=term*x/ap
                s=s+term
                if (abs(term)<abs(s)*3.0e-15_dp) exit
            end do
            p=max(0.0_dp,min(1.0_dp,exp(lp+log(s))))
            q=1.0_dp-p
        else
            bb=x+1.0_dp-a
            c=1.0_dp/tiny_divisor
            d=1.0_dp/bb
            h=d
            do k=1,250000
                an=-real(k,dp)*(real(k,dp)-a)
                bb=bb+2.0_dp
                d=an*d+bb
                if (abs(d)<tiny_divisor) d=tiny_divisor
                c=bb+an/c
                if (abs(c)<tiny_divisor) c=tiny_divisor
                d=1.0_dp/d
                delta=d*c
                h=h*delta
                if (abs(delta-1.0_dp)<3.0e-15_dp) exit
            end do
            q=max(0.0_dp,min(1.0_dp,exp(lp+log(h))))
            p=1.0_dp-q
        end if
    end subroutine

    pure real(dp) function gamma_p(a,x) result(p)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: x
        real(dp) :: q
        call gamma_tails(a,x,p,q)
    end function

    pure real(dp) function gamma_q(a,x) result(q)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: x
        real(dp) :: p
        call gamma_tails(a,x,p,q)
    end function

    pure real(dp) function gamma_quantile(prob,a,upper_tail) result(x)
        !! Gamma(shape=a, scale=1) inverse CDF or inverse survival probability.
        real(dp), intent(in) :: prob
        real(dp), intent(in) :: a
        logical, intent(in), optional :: upper_tail
        real(dp) :: lo,hi,p,q
        integer :: k
        logical :: upper
        upper=.false.; if (present(upper_tail)) upper=upper_tail
        if (prob<=0.0_dp) then
            x=0.0_dp
            if (upper) x=ieee_value(0.0_dp,ieee_positive_inf)
            return
        end if
        if (prob>=1.0_dp) then
            x=0.0_dp
            if (.not.upper) x=ieee_value(0.0_dp,ieee_positive_inf)
            return
        end if
        lo=0.0_dp
        hi=max(1.0_dp,a)
        do k=1,100
            call gamma_tails(a,hi,p,q)
            if (upper) then
                if (q<=prob) exit
            else
                if (p>=prob) exit
            end if
            hi=hi*2.0_dp
        end do
        do k=1,1100
            x=lo+0.5_dp*(hi-lo)
            if (x<=lo .or. x>=hi) exit
            call gamma_tails(a,x,p,q)
            if ((upper .and. q>prob) .or. (.not.upper .and. p<prob)) then
                lo=x
            else
                hi=x
            end if
        end do
        x=lo+0.5_dp*(hi-lo)
    end function

    pure real(dp) function poisson_pmf(count,lambda) result(p)
        integer, intent(in) :: count       !! Observed Poisson events, nonnegative
        real(dp), intent(in) :: lambda     !! Expected Poisson count, nonnegative
        if (lambda<=0.0_dp) then
            p=0.0_dp
            if (count==0) p=1.0_dp
        else if (count==0) then
            p=exp(-lambda)
        else if (count>0) then
            p=exp(gamma_log_factor(real(count,dp),lambda)-log(real(count,dp)))
        else
            p=0.0_dp
        end if
    end function

    pure real(dp) function poisson_cdf(count,lambda) result(p)
        integer, intent(in) :: count       !! Largest included event count
        real(dp), intent(in) :: lambda     !! Expected count, nonnegative
        if (count<0) then
            p=0.0_dp
        else if (lambda<=0.0_dp) then
            p=1.0_dp
        else
            p=gamma_q(real(count,dp)+1.0_dp,lambda)
        end if
    end function

    pure real(dp) function poisson_sf_ge(count,lambda) result(p)
        integer, intent(in) :: count       !! Minimum included event count
        real(dp), intent(in) :: lambda     !! Expected count, nonnegative
        if (count<=0) then
            p=1.0_dp
        else if (lambda<=0.0_dp) then
            p=0.0_dp
        else
            p=gamma_p(real(count,dp),lambda)
        end if
    end function

    pure real(dp) function binomial_logpmf(k,n,p) result(lp)
        integer, intent(in) :: k           !! Successes
        integer, intent(in) :: n           !! Trials
        real(dp), intent(in) :: p           !! Probability
        if (p<=0.0_dp) then
            lp=-huge(1.0_dp)
            if (k==0) lp=0.0_dp
        else if (p>=1.0_dp) then
            lp=-huge(1.0_dp)
            if (k==n) lp=0.0_dp
        else
            lp=log_gamma(real(n+1,dp))-log_gamma(real(k+1,dp))-log_gamma(real(n-k+1,dp)) &
                +real(k,dp)*log(p)+real(n-k,dp)*log(1.0_dp-p)
        end if
    end function

    pure real(dp) function binomial_pvalue(k,n,p,alternative) result(pvalue)
        !! Two-sided exact: probability of all binomial outcomes no likelier
        !! than the observed, matching statsmodels.stats.proportion.binom_test.
        integer, intent(in) :: k           !! Observed successes
        integer, intent(in) :: n           !! Total observations
        real(dp), intent(in) :: p           !! Null success probability
        character(len=*), intent(in) :: alternative !! Tail or two-sided
        integer :: j
        real(dp) :: lp,reference
        pvalue=0.0_dp
        reference=binomial_logpmf(k,n,p)
        select case(trim(alternative))
        case('smaller')
            do j=0,k
                pvalue=pvalue+exp(binomial_logpmf(j,n,p))
            end do
        case('larger')
            do j=k,n
                pvalue=pvalue+exp(binomial_logpmf(j,n,p))
            end do
        case('two-sided')
            do j=0,n
                lp=binomial_logpmf(j,n,p)
                if (lp<=reference+1.0e-7_dp) pvalue=pvalue+exp(lp)
            end do
        end select
        pvalue=min(1.0_dp,max(0.0_dp,pvalue))
    end function

    pure logical function valid_count_exposure(count,exposure)
        integer, intent(in) :: count       !! Number of events, >=0
        real(dp), intent(in) :: exposure   !! Aggregate exposure, >0
        valid_count_exposure=.false.
        if (.not.ieee_is_finite(exposure)) return
        valid_count_exposure=count>=0 .and. exposure>0.0_dp
    end function

    pure logical function valid_alternative(alt)
        character(len=*), intent(in) :: alt !! Statistical alternative
        valid_alternative=alt=='two-sided' .or. alt=='larger' .or. alt=='smaller'
    end function

    pure real(dp) function normal_pvalue(statistic,alt) result(p)
        real(dp), intent(in) :: statistic  !! Normal z-score
        character(len=*), intent(in) :: alt !! Alternative
        select case(trim(alt))
        case('larger')
            p=normal_sf(statistic)
        case('smaller')
            p=normal_cdf(statistic)
        case default
            p=erfc(abs(statistic)/sqrt_two)
        end select
        p=max(0.0_dp,min(1.0_dp,p))
    end function

    function test_poisson(count,exposure,value,method,alternative,dispersion) result(res)
        integer, intent(in) :: count           !! Event count, nonnegative
        real(dp), intent(in) :: exposure       !! Exposure time / person-time, >0
        real(dp), intent(in) :: value          !! Hypothesized event rate, >=0
        character(len=*), intent(in), optional :: method !! score/wald/waldccv/exact-c/midp-c/sqrt/sqrt-a/sqrt-v
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        real(dp), intent(in), optional :: dispersion !! Positive quasi-Poisson variance scale
        type(poisson_rate_test_result) :: res
        character(len=32) :: m,alt
        real(dp) :: d,denom,lambda,z,p1,p2,p0,rate,crit
        if (.not.valid_count_exposure(count,exposure) .or. .not.ieee_is_finite(value) .or. value<0.0_dp) then
            res%message='Count, exposure or hypothesized rate is invalid'; return
        end if
        m='score'; if (present(method)) m=method
        alt='two-sided'; if (present(alternative)) alt=alternative
        if (.not.valid_alternative(trim(alt))) then
            res%message='Unknown alternative'; return
        end if
        d=1.0_dp; if (present(dispersion)) d=dispersion
        if (.not.ieee_is_finite(d) .or. d<=0.0_dp) then
            res%message='Dispersion must be positive'; return
        end if
        if (abs(d-1.0_dp)>epsilon(d) .and. m/='score' .and. m/='wald' .and. m/='waldccv') then
            res%message='Dispersion only available for score and Wald tests'; return
        end if
        rate=real(count,dp)/exposure
        lambda=exposure*value
        res%rate1=rate; res%null_value=value
        select case(trim(m))
        case('score')
            denom=sqrt(d*value/exposure)
            if (denom<=0.0_dp) then
                res%message='Null variance is zero'; return
            end if
            z=(rate-value)/denom
        case('wald')
            denom=sqrt(d*rate/exposure)
            if (denom<=0.0_dp) then
                res%message='Observed variance is zero'; return
            end if
            z=(rate-value)/denom
        case('waldccv')
            denom=sqrt(d*(real(count,dp)+0.5_dp))/exposure
            z=(rate-value)/denom
        case('sqrt')
            z=2.0_dp*(sqrt(real(count,dp))-sqrt(lambda))
        case('sqrt-a')
            z=2.0_dp*(sqrt(real(count,dp)+0.375_dp)-sqrt(lambda+0.375_dp))
        case('sqrt-v')
            crit=normal_isf(0.025_dp)
            z=2.0_dp*(sqrt(real(count,dp)+(crit**2+2.0_dp)/12.0_dp)-sqrt(lambda))
        case('exact-c','midp-c')
            p1=poisson_cdf(count,lambda)
            p2=poisson_sf_ge(count,lambda)
            if (m=='midp-c') then
                p0=0.5_dp*poisson_pmf(count,lambda)
                p1=p1-p0; p2=p2-p0
            end if
            select case(trim(alt))
            case('smaller')
                res%pvalue=p1
            case('larger')
                res%pvalue=p2
            case default
                res%pvalue=2.0_dp*min(p1,p2)
            end select
            res%pvalue=min(1.0_dp,max(0.0_dp,res%pvalue))
            res%statistic=ieee_value(0.0_dp,ieee_quiet_nan)
            res%message='OK'; res%status=0
            return
        case default
            res%message='Unknown one-sample Poisson test method'; return
        end select
        if (.not.ieee_is_finite(z)) then
            res%message='Nonfinite test statistic'; return
        end if
        res%statistic=z
        res%pvalue=normal_pvalue(z,trim(alt))
        res%status=0; res%message='OK'
    end function

    function confint_poisson(count,exposure,method,alpha,alternative) result(res)
        integer, intent(in) :: count           !! Observed event count, >=0
        real(dp), intent(in) :: exposure       !! Total exposure, >0
        character(len=*), intent(in), optional :: method !! exact-c/score/wald/jeffreys/midp-c/etc.
        real(dp), intent(in), optional :: alpha !! Noncoverage probability in (0,1)
        character(len=*), intent(in), optional :: alternative !! larger: upper bound; smaller: lower bound
        type(poisson_rate_interval_result) :: res
        character(len=32) :: m,alt
        real(dp) :: aa,z,center,half,c,rate,lo,hi,mid,p
        integer :: k
        if (.not.valid_count_exposure(count,exposure)) then
            res%message='Invalid Poisson count or exposure'; return
        end if
        m='score'; if (present(method)) m=method
        aa=0.05_dp; if (present(alpha)) aa=alpha
        if (.not.ieee_is_finite(aa) .or. aa<=0.0_dp .or. aa>=1.0_dp) then
            res%message='Alpha must lie between zero and one'; return
        end if
        alt='two-sided'; if (present(alternative)) alt=alternative
        if (.not.valid_alternative(alt)) then
            res%message='Unknown alternative'; return
        end if
        if (alt=='two-sided') aa=0.5_dp*aa
        if (aa<=0.0_dp) then
            res%message='Alpha is below representable tail probability'; return
        end if
        z=normal_isf(aa)
        c=real(count,dp)
        rate=c/exposure
        select case(trim(m))
        case('score')
            center=c+0.5_dp*z*z
            half=z*sqrt(c+0.25_dp*z*z)
            res%lower=(center-half)/exposure
            res%upper=(center+half)/exposure
        case('wald')
            half=z*sqrt(c)/exposure
            res%lower=rate-half; res%upper=rate+half
        case('waldccv')
            half=z*sqrt(c+0.5_dp)/exposure
            res%lower=rate-half; res%upper=rate+half
        case('exact-c','gamma')
            res%lower=0.0_dp
            if (count>0) res%lower=gamma_quantile(aa,c)/exposure
            res%upper=gamma_quantile(aa,c+1.0_dp,upper_tail=.true.)/exposure
        case('jeffreys','jeff')
            res%lower=gamma_quantile(aa,c+0.5_dp)/exposure
            res%upper=gamma_quantile(aa,c+0.5_dp,upper_tail=.true.)/exposure
        case('sqrt')
            center=rate+z*z/(4.0_dp*exposure)
            half=z*sqrt(rate/exposure)
            res%lower=center-half; res%upper=center+half
        case('sqrt-cent')
            center=c+z*z/4.0_dp
            half=z*sqrt(c+0.375_dp)
            res%lower=(center-half)/exposure
            res%upper=(center+half)/exposure
        case('sqrt-a')
            center=sqrt(c+0.375_dp)
            half=z/2.0_dp
            res%lower=(max(center-half,0.0_dp)**2-0.375_dp)/exposure
            res%upper=((center+half)**2-0.375_dp)/exposure
        case('sqrt-v')
            center=sqrt(c+(z*z+2.0_dp)/12.0_dp)
            half=z/2.0_dp
            res%lower=max(center-half,0.0_dp)**2/exposure
            res%upper=(center+half)**2/exposure
        case('sqrt-centcc')
            lo=sqrt(max(c+0.375_dp-0.5_dp,0.0_dp))
            hi=sqrt(c+0.375_dp+0.5_dp)
            res%lower=((max(lo-z/2.0_dp,0.0_dp))**2-0.375_dp)/exposure
            res%upper=((hi+z/2.0_dp)**2-0.375_dp)/exposure
        case('midp-c')
            ! Central mid-p interval: invert equal-tail half-PMF-adjusted tails.
            res%lower=0.0_dp
            if (count>0) then
                lo=0.0_dp
                hi=max(1.0_dp,c)
                do k=1,75
                    if (poisson_sf_ge(count,hi)-0.5_dp*poisson_pmf(count,hi)>=aa) exit
                    hi=hi*2.0_dp
                end do
                do k=1,100
                    mid=0.5_dp*(lo+hi)
                    p=poisson_sf_ge(count,mid)-0.5_dp*poisson_pmf(count,mid)
                    if (p<aa) then
                        lo=mid
                    else
                        hi=mid
                    end if
                end do
                res%lower=0.5_dp*(lo+hi)/exposure
            end if
            if (count==0) then
                res%upper=max(0.0_dp,-log(aa)-log(2.0_dp))/exposure
            else
                lo=0.0_dp
                hi=max(1.0_dp,c+1.0_dp)
                do k=1,75
                    if (poisson_cdf(count,hi)-0.5_dp*poisson_pmf(count,hi)<=aa) exit
                    hi=hi*2.0_dp
                end do
                do k=1,100
                    mid=0.5_dp*(lo+hi)
                    p=poisson_cdf(count,mid)-0.5_dp*poisson_pmf(count,mid)
                    if (p>aa) then
                        lo=mid
                    else
                        hi=mid
                    end if
                end do
                res%upper=0.5_dp*(lo+hi)/exposure
            end if
        case default
            res%message='Unknown one-sample confidence interval method'; return
        end select
        res%lower=max(0.0_dp,res%lower)
        if (alt=='larger') then
            res%lower=0.0_dp
            res%upper=max(0.0_dp,res%upper)
        end if
        if (alt=='smaller') res%upper=ieee_value(0.0_dp,ieee_positive_inf)
        if (.not.ieee_is_finite(res%lower) .or. &
            (alt/='smaller' .and. .not.ieee_is_finite(res%upper))) then
            res%message='Nonfinite confidence interval'; return
        end if
        res%status=0; res%message='OK'
    end function

    pure integer function poisson_inverse_tail(prob,lambda,upper_tail) result(k)
        !! Smallest k with P(X<=k)>=prob, or P(X>k)<=prob for upper-tail input.
        !! Use integer bisection and the smaller probability, without rounding 1-prob to 1.
        real(dp), intent(in) :: prob
        real(dp), intent(in) :: lambda
        logical, intent(in) :: upper_tail
        real(dp) :: target
        integer :: lo,hi,mid
        logical :: use_upper
        k=0
        if (lambda<=0.0_dp) return
        target=prob; use_upper=upper_tail
        if (prob>0.5_dp) then
            target=1.0_dp-prob; use_upper=.not.upper_tail
        end if
        lo=-1
        hi=max(1,ceiling(lambda))
        do
            if (reached(hi)) exit
            if (hi>=ishft(huge(hi),-1)) then
                k=-1; return
            end if
            hi=2*hi
        end do
        do while (hi-lo>1)
            mid=lo+(hi-lo)/2
            if (reached(mid)) then
                hi=mid
            else
                lo=mid
            end if
        end do
        k=hi
    contains
        pure logical function reached(j)
            integer, intent(in) :: j
            real(dp) :: p,q
            call gamma_tails(real(j,dp)+1.0_dp,lambda,p,q)
            if (use_upper) then
                reached=p<=target
            else
                reached=q>=target
            end if
        end function
    end function

    function confint_quantile_poisson(count,exposure,prob,exposure_new,method,alpha,alternative) result(res)
        !! Confidence interval for the prob-quantile of a future Poisson count.
        integer, intent(in) :: count
        real(dp), intent(in) :: exposure
        real(dp), intent(in) :: prob
        real(dp), intent(in), optional :: exposure_new
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: alternative
        type(poisson_rate_interval_result) :: res
        res=poisson_count_interval(count,exposure,prob,.false.,exposure_new,method,alpha,alternative)
    end function

    function tolerance_int_poisson(count,exposure,prob,exposure_new,method,alpha,alternative) result(res)
        !! Closed, equal-tail (or one-sided) tolerance interval with content prob.
        integer, intent(in) :: count
        real(dp), intent(in) :: exposure
        real(dp), intent(in), optional :: prob
        real(dp), intent(in), optional :: exposure_new
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: alternative
        type(poisson_rate_interval_result) :: res
        real(dp) :: content
        content=0.95_dp; if (present(prob)) content=prob
        res=poisson_count_interval(count,exposure,content,.true.,exposure_new,method,alpha,alternative)
    end function

    function poisson_count_interval(count,exposure,prob,tolerance,exposure_new,method,alpha,alternative) result(res)
        integer, intent(in) :: count
        real(dp), intent(in) :: exposure
        real(dp), intent(in) :: prob
        logical, intent(in) :: tolerance
        real(dp), intent(in), optional :: exposure_new
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: alternative
        type(poisson_rate_interval_result) :: res, rate_ci
        real(dp) :: aa,newexp,lower_mean,upper_mean,tail
        character(len=32) :: m,alt
        integer :: k
        if (.not.valid_count_exposure(count,exposure)) then
            res%message='Invalid Poisson count or exposure'; return
        end if
        if (.not.ieee_is_finite(prob)) then
            res%message='Nonfinite quantile probability or content'; return
        end if
        if (prob<=0.0_dp .or. prob>=1.0_dp) then
            res%message='Probability must lie strictly between zero and one'; return
        end if
        aa=0.05_dp; if (present(alpha)) aa=alpha
        if (.not.ieee_is_finite(aa)) then
            res%message='Nonfinite alpha'; return
        end if
        if (aa<1.0e-12_dp .or. aa>=1.0_dp) then
            res%message='Alpha must be in [1e-12,1)'; return
        end if
        alt='two-sided'; if (present(alternative)) alt=alternative
        if (.not.valid_alternative(trim(alt))) then
            res%message='Unknown alternative'; return
        end if
        if (alt/='two-sided') then
            if (aa>=0.5_dp) then
                res%message='One-sided alpha must be less than 0.5'; return
            end if
        end if
        newexp=1.0_dp; if (present(exposure_new)) newexp=exposure_new
        if (.not.ieee_is_finite(newexp)) then
            res%message='Nonfinite new exposure'; return
        end if
        if (newexp<0.0_dp) then
            res%message='New exposure must be nonnegative'; return
        end if
        if (count>interval_max_count) then
            res%message='Count exceeds validated quantile range (100000000)'; return
        end if
        m='exact-c'; if (present(method)) m=method
        ! Work in units of the original total count to avoid rate overflow/underflow.
        rate_ci=confint_poisson(count,1.0_dp,m,aa,alternative=alt)
        if (rate_ci%status/=0) then
            res%message=rate_ci%message; return
        end if
        lower_mean=0.0_dp; upper_mean=0.0_dp
        if (alt/='larger') lower_mean=scale_mean(rate_ci%lower,exposure,newexp)
        if (alt/='smaller') upper_mean=scale_mean(rate_ci%upper,exposure,newexp)
        if (lower_mean<0.0_dp .or. upper_mean<0.0_dp) then
            res%message='Predicted mean exceeds validated quantile range (100000000)'; return
        end if
        tail=1.0_dp-prob
        if (alt=='two-sided' .and. tolerance) tail=0.5_dp*tail
        res%lower=0.0_dp
        if (alt/='larger') then
            if (tolerance .and. alt=='smaller') then
                k=poisson_inverse_tail(prob,lower_mean,.true.)
            else if (tolerance) then
                k=poisson_inverse_tail(tail,lower_mean,.false.)
            else
                k=poisson_inverse_tail(prob,lower_mean,.false.)
            end if
            if (k<0) then
                res%message='Lower quantile exceeds integer range'; return
            end if
            res%lower=real(k,dp)
        end if
        if (alt=='smaller') then
            res%upper=ieee_value(0.0_dp,ieee_positive_inf)
        else
            if (tolerance .and. alt=='two-sided') then
                k=poisson_inverse_tail(tail,upper_mean,.true.)
            else
                k=poisson_inverse_tail(prob,upper_mean,.false.)
            end if
            if (k<0) then
                res%message='Upper quantile exceeds integer range'; return
            end if
            res%upper=real(k,dp)
        end if
        res%status=0; res%message='OK'
    end function

    pure real(dp) function scale_mean(bound,exposure,newexp) result(mu)
        !! Compute bound*newexp/exposure, returning -1 outside the supported range.
        real(dp), intent(in) :: bound
        real(dp), intent(in) :: exposure
        real(dp), intent(in) :: newexp
        real(dp) :: logratio,logmean
        mu=0.0_dp
        if (bound<=0.0_dp .or. newexp<=0.0_dp) return
        logratio=log(newexp)-log(exposure)
        logmean=log(bound)+logratio
        if (logmean>log(interval_max_mean)+1.0e-13_dp) then
            mu=-1.0_dp; return
        end if
        if (logratio>log(tiny(1.0_dp))+1.0_dp .and. logratio<log(huge(1.0_dp))-1.0_dp) then
            mu=bound*(newexp/exposure)
        else
            mu=exp(logmean)
        end if
        if (mu>interval_max_mean) mu=-1.0_dp
    end function

    function test_poisson_2indep(count1,exposure1,count2,exposure2,value,method,compare,alternative) result(res)
        integer, intent(in) :: count1           !! Events in first sample, >=0
        real(dp), intent(in) :: exposure1       !! First total exposure, >0
        integer, intent(in) :: count2           !! Events in second sample, >=0
        real(dp), intent(in) :: exposure2       !! Second total exposure, >0
        real(dp), intent(in), optional :: value !! Null rate ratio (default 1) / difference (default 0)
        character(len=*), intent(in), optional :: method !! Score/Wald/etc.
        character(len=*), intent(in), optional :: compare !! ratio or diff
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        type(poisson_rate_test_result) :: res
        character(len=32) :: m,cmp,alt
        real(dp) :: val,y1,y2,e1,e2,r1,r2,rd,denom,dt,r2cm,r1cm,z,p0
        integer :: total
        if (.not.valid_count_exposure(count1,exposure1) .or. .not.valid_count_exposure(count2,exposure2)) then
            res%message='Invalid counts or exposures'; return
        end if
        cmp='ratio'; if (present(compare)) cmp=compare
        m='score'; if (present(method)) m=method
        alt='two-sided'; if (present(alternative)) alt=alternative
        if (.not.valid_alternative(trim(alt))) then
            res%message='Unknown alternative'; return
        end if
        if (cmp/='ratio' .and. cmp/='diff') then
            res%message='Compare must be ratio or diff'; return
        end if
        val=1.0_dp
        if (cmp=='diff') val=0.0_dp
        if (present(value)) val=value
        if (.not.ieee_is_finite(val)) then
            res%message='Null value must be finite'; return
        end if
        if (cmp=='ratio' .and. val<=0.0_dp) then
            res%message='Null rate ratio must be positive'; return
        end if
        y1=real(count1,dp); y2=real(count2,dp)
        e1=exposure1; e2=exposure2
        r1=y1/e1; r2=y2/e2
        res%rate1=r1; res%rate2=r2; res%null_value=val
        denom=1.0_dp
        if (cmp=='ratio') then
            rd=val*e1/e2
            total=count1+count2
            select case(trim(m))
            case('score')
                denom=sqrt((y1+y2)*rd)
                z=(y1-y2*rd)/max(denom,tiny_divisor)
            case('wald')
                denom=sqrt(y1+y2*rd**2)
                z=(y1-y2*rd)/max(denom,tiny_divisor)
            case('score-log')
                if (count1==0 .or. count2==0) then
                    res%message='Log ratio requires positive event counts'; return
                end if
                z=(log(y1/y2)-log(rd))/sqrt((2.0_dp+1.0_dp/rd+rd)/(y1+y2))
            case('wald-log')
                if (count1==0 .or. count2==0) then
                    res%message='Log ratio requires positive event counts'; return
                end if
                z=(log(y1/y2)-log(rd))/sqrt(1.0_dp/y1+1.0_dp/y2)
            case('sqrt')
                z=2.0_dp*(sqrt(y1+0.375_dp)-sqrt((y2+0.375_dp)*rd))/sqrt(1.0_dp+rd)
            case('exact-cond','cond-midp')
                p0=rd/(1.0_dp+rd)
                res%pvalue=binomial_pvalue(count1,total,p0,trim(alt))
                if (m=='cond-midp') then
                    res%pvalue=res%pvalue-0.5_dp*exp(binomial_logpmf(count1,total,p0))
                end if
                res%pvalue=min(1.0_dp,max(0.0_dp,res%pvalue))
                res%statistic=ieee_value(0.0_dp,ieee_quiet_nan)
                res%status=0; res%message='OK'
                return
            case('etest','etest-score','etest-wald')
                if (m=='etest-wald') then
                    res=etest_poisson_2indep(count1,e1,count2,e2,val,'wald','ratio',trim(alt))
                else
                    res=etest_poisson_2indep(count1,e1,count2,e2,val,'score','ratio',trim(alt))
                end if
                return
            case default
                res%message='Unknown two-sample ratio test method'; return
            end select
        else
            select case(trim(m))
            case('wald')
                denom=sqrt(y1/e1**2+y2/e2**2)
                z=(r1-r2-val)/max(denom,tiny_divisor)
            case('waldccv')
                denom=sqrt((y1+0.5_dp)/e1**2+(y2+0.5_dp)/e2**2)
                z=(r1-r2-val)/denom
            case('score')
                dt=(y1+y2)/(e1+e2)-val
                r2cm=0.5_dp*(dt+sqrt(dt**2+4.0_dp*val*y2/(e1+e2)))
                r1cm=r2cm+val
                denom=sqrt(max(r1cm/e1+r2cm/e2,0.0_dp))
                z=(r1-r2-val)/max(denom,tiny_divisor)
            case('etest','etest-score','etest-wald')
                if (m=='etest-wald') then
                    res=etest_poisson_2indep(count1,e1,count2,e2,val,'wald','diff',trim(alt))
                else
                    res=etest_poisson_2indep(count1,e1,count2,e2,val,'score','diff',trim(alt))
                end if
                return
            case default
                res%message='Unknown two-sample difference test method'; return
            end select
        end if
        if (denom<=0.0_dp .or. .not.ieee_is_finite(z)) then
            res%message='Zero variance or nonfinite statistic'; return
        end if
        res%statistic=z; res%pvalue=normal_pvalue(z,trim(alt))
        res%status=0; res%message='OK'
    end function

    function confint_poisson_2indep(count1,exposure1,count2,exposure2,method,compare,alpha,method_mover) result(res)
        integer, intent(in) :: count1           !! First sample events
        real(dp), intent(in) :: exposure1       !! First exposure
        integer, intent(in) :: count2           !! Second sample events
        real(dp), intent(in) :: exposure2       !! Second exposure
        character(len=*), intent(in), optional :: method !! CI method
        character(len=*), intent(in), optional :: compare !! ratio or diff
        real(dp), intent(in), optional :: alpha !! Total tail probability
        character(len=*), intent(in), optional :: method_mover !! One-sample CI method for MOVER
        type(poisson_rate_interval_result) :: res
        type(poisson_rate_interval_result) :: ci1,ci2
        character(len=32) :: m,cmp,mm
        real(dp) :: aa,z,y1,y2,r1,r2,rdhat,lowrd,highrd,s,denom,center,half,lo,hi,mid, &
            product,term1,term2,radicand,estimate,step
        integer :: k,side
        type(poisson_rate_test_result) :: check
        if (.not.valid_count_exposure(count1,exposure1) .or. .not.valid_count_exposure(count2,exposure2)) then
            res%message='Invalid counts or exposures'; return
        end if
        m='score'; if (present(method)) m=method
        cmp='ratio'; if (present(compare)) cmp=compare
        mm='score'; if (present(method_mover)) mm=method_mover
        aa=0.05_dp; if (present(alpha)) aa=alpha
        if (.not.ieee_is_finite(aa) .or. aa<=0.0_dp .or. aa>=1.0_dp) then
            res%message='Alpha must lie between zero and one'; return
        end if
        if (cmp/='ratio' .and. cmp/='diff') then
            res%message='Compare must be ratio or diff'; return
        end if
        z=normal_isf(aa/2.0_dp)
        y1=real(count1,dp); y2=real(count2,dp)
        r1=y1/exposure1; r2=y2/exposure2
        if (cmp=='ratio') then
            select case(trim(m))
            case('waldcc','wald-log')
                center=0.5_dp
                if (m=='wald-log') center=0.0_dp
                if (y1+center<=0.0_dp .or. y2+center<=0.0_dp) then
                    res%message='Wald-log needs positive counts'; return
                end if
                estimate=(y1+center)/(y2+center)*exposure2/exposure1
                half=z*sqrt(1.0_dp/(y1+center)+1.0_dp/(y2+center))
                res%lower=estimate*exp(-half)
                res%upper=estimate*exp(half)
            case('score')
                if (y1+y2<=0.0_dp .or. count2==0) then
                    res%message='Score ratio CI requires a positive denominator count'; return
                end if
                s=sqrt(z*z*(y1+y2)+4.0_dp*y1*y2)
                lowrd=(2.0_dp*y1/max(s+z*sqrt(y1+y2),tiny_divisor))**2
                highrd=((s+z*sqrt(y1+y2))/(2.0_dp*y2))**2
                res%lower=lowrd*exposure2/exposure1
                res%upper=highrd*exposure2/exposure1
            case('score-log')
                if (count1==0 .or. count2==0) then
                    res%message='Score-log requires positive counts'; return
                end if
                rdhat=y1/y2
                do side=1,2
                    center=log(rdhat)
                    step=0.05_dp
                    do k=1,140
                        if (side==1) then
                            lo=center-step
                        else
                            lo=center+step
                        end if
                        check=test_poisson_2indep(count1,exposure1,count2,exposure2, &
                            value=exp(lo)*exposure2/exposure1,method='score-log')
                        if (check%status/=0) exit
                        if (side==1 .and. check%statistic>=z) exit
                        if (side==2 .and. check%statistic<=-z) exit
                        step=step*1.3_dp
                        if (abs(lo)>100.0_dp) exit
                    end do
                    if (check%status/=0 .or. abs(lo)>100.0_dp) then
                        res%message='Score-log root not bracketed'; return
                    end if
                    if (side==1 .and. check%statistic<z) then
                        res%message='Lower score-log root not bracketed'; return
                    end if
                    if (side==2 .and. check%statistic>-z) then
                        res%message='Upper score-log root not bracketed'; return
                    end if
                    hi=center
                    if (side==2) then
                        hi=lo
                        lo=center
                    end if
                    do k=1,100
                        mid=0.5_dp*(lo+hi)
                        check=test_poisson_2indep(count1,exposure1,count2,exposure2, &
                            value=exp(mid)*exposure2/exposure1,method='score-log')
                        if (side==1) then
                            if (check%statistic>z) then
                                lo=mid
                            else
                                hi=mid
                            end if
                        else
                            if (check%statistic>-z) then
                                lo=mid
                            else
                                hi=mid
                            end if
                        end if
                    end do
                    if (side==1) res%lower=exp(0.5_dp*(lo+hi))*exposure2/exposure1
                    if (side==2) res%upper=exp(0.5_dp*(lo+hi))*exposure2/exposure1
                end do
            case('sqrtcc')
                center=sqrt((y1+0.5_dp)*(y2+0.5_dp))
                s=0.5_dp*sqrt(y1+y2+1.0_dp-0.25_dp*z)
                denom=y2+0.5_dp-0.25_dp*z*z
                if (abs(denom)<tiny_divisor) then
                    res%message='Singular sqrtcc denominator'; return
                end if
                res%lower=((center-z*s)/denom)**2
                res%upper=((center+z*s)/denom)**2
            case('mover')
                ci1=confint_poisson(count1,exposure1,mm,aa)
                ci2=confint_poisson(count2,exposure2,mm,aa)
                if (ci1%status/=0 .or. ci2%status/=0 .or. r2<=0.0_dp) then
                    res%message='MOVER ratio requires valid component intervals and positive second rate'; return
                end if
                product=r1*r2
                term1=ci2%upper*(2.0_dp*r2-ci2%upper)
                term2=ci2%lower*(2.0_dp*r2-ci2%lower)
                if (abs(term1)<=tiny_divisor .or. abs(term2)<=tiny_divisor) then
                    res%message='Singular MOVER ratio'; return
                end if
                radicand=product**2-term1*ci1%lower*(2.0_dp*r1-ci1%lower)
                res%lower=(product-sqrt(max(0.0_dp,radicand)))/term1
                radicand=product**2-term2*ci1%upper*(2.0_dp*r1-ci1%upper)
                res%upper=(product+sqrt(max(0.0_dp,radicand)))/term2
            case default
                res%message='Unknown ratio confidence interval method'; return
            end select
            res%lower=max(0.0_dp,res%lower)
        else
            estimate=r1-r2
            select case(trim(m))
            case('wald','waldccv')
                center=0.0_dp
                if (m=='waldccv') center=0.5_dp
                half=z*sqrt((y1+center)/exposure1**2+(y2+center)/exposure2**2)
                res%lower=estimate-half; res%upper=estimate+half
            case('score')
                if (count1+count2==0) then
                    res%message='Cannot invert score with both counts zero'; return
                end if
                step=max(1.0_dp,abs(estimate),sqrt(y1/exposure1**2+y2/exposure2**2))*2.0_dp
                do side=1,2
                    do k=1,100
                        lo=estimate-step
                        if (side==2) lo=estimate+step
                        check=test_poisson_2indep(count1,exposure1,count2,exposure2, &
                            value=lo,method='score',compare='diff')
                        if (check%status/=0) exit
                        if (side==1 .and. check%statistic>=z) exit
                        if (side==2 .and. check%statistic<=-z) exit
                        step=step*1.8_dp
                    end do
                    if (check%status/=0 .or. k>100) then
                        res%message='Score difference CI root not bracketed'; return
                    end if
                    hi=estimate
                    if (side==2) then
                        hi=lo
                        lo=estimate
                    end if
                    do k=1,105
                        mid=0.5_dp*(lo+hi)
                        check=test_poisson_2indep(count1,exposure1,count2,exposure2, &
                            value=mid,method='score',compare='diff')
                        if (side==1) then
                            if (check%statistic>z) then
                                lo=mid
                            else
                                hi=mid
                            end if
                        else
                            if (check%statistic>-z) then
                                lo=mid
                            else
                                hi=mid
                            end if
                        end if
                    end do
                    if (side==1) res%lower=0.5_dp*(lo+hi)
                    if (side==2) res%upper=0.5_dp*(lo+hi)
                end do
            case('mover')
                ci1=confint_poisson(count1,exposure1,mm,aa)
                ci2=confint_poisson(count2,exposure2,mm,aa)
                if (ci1%status/=0 .or. ci2%status/=0) then
                    res%message='Invalid component MOVER intervals'; return
                end if
                res%lower=estimate-sqrt((r1-ci1%lower)**2+(r2-ci2%upper)**2)
                res%upper=estimate+sqrt((r1-ci1%upper)**2+(r2-ci2%lower)**2)
            case default
                res%message='Unknown difference confidence interval method'; return
            end select
        end if
        if (.not.ieee_is_finite(res%lower) .or. .not.ieee_is_finite(res%upper)) then
            res%message='Nonfinite two-sample interval'; return
        end if
        if (res%lower>res%upper) then
            res%message='Confidence interval endpoints are reversed'; return
        end if
        res%status=0; res%message='OK'
    end function

    pure real(dp) function unconditional_z(x1,x2,e1,e2,value,method,compare) result(z)
        !! Score or Wald z statistic evaluated on the unconditional count grid.
        integer, intent(in) :: x1            !! First Poisson count
        integer, intent(in) :: x2            !! Second Poisson count
        real(dp), intent(in) :: e1            !! First exposure
        real(dp), intent(in) :: e2            !! Second exposure
        real(dp), intent(in) :: value         !! Hypothesized rate ratio or difference
        character(len=*), intent(in) :: method  !! score or wald
        character(len=*), intent(in) :: compare !! ratio or diff
        real(dp) :: y1,y2,rd,dt,r1cm,r2cm,variance
        y1=real(x1,dp); y2=real(x2,dp)
        if (compare=='ratio') then
            rd=value*e1/e2
            if (method=='score') then
                variance=(y1+y2)*rd
            else
                variance=y1+y2*rd**2
            end if
            z=(y1-y2*rd)/sqrt(variance+1.0e-20_dp)
        else
            if (method=='score') then
                dt=(y1+y2)/(e1+e2)-value
                ! Use a sum of nonnegative terms for either sign of the null
                ! difference. The original expression may cancel at a zero
                ! grid count and yield a negative discriminant under FMA.
                if (value<0.0_dp) then
                    r2cm=0.5_dp*(dt+sqrt(((y1+y2)/(e1+e2)+value)**2 &
                        -4.0_dp*value*y1/(e1+e2)))
                else
                    r2cm=0.5_dp*(dt+sqrt(dt**2+4.0_dp*value*y2/(e1+e2)))
                end if
                r1cm=r2cm+value
                variance=max(0.0_dp,r1cm/e1+r2cm/e2)
            else
                variance=y1/e1**2+y2/e2**2
            end if
            z=(y1/e1-y2/e2-value)/sqrt(variance+1.0e-20_dp)
        end if
    end function

    function etest_poisson_2indep(count1,exposure1,count2,exposure2,value,method,compare,alternative) result(res)
        !! Enumerate the joint null Poisson distribution to obtain the
        !! unconditional E-test p-value (Gu et al., Ng et al.).
        integer, intent(in) :: count1          !! First observed event count
        real(dp), intent(in) :: exposure1      !! First total exposure
        integer, intent(in) :: count2          !! Second observed event count
        real(dp), intent(in) :: exposure2      !! Second total exposure
        real(dp), intent(in), optional :: value !! Null rate ratio/difference
        character(len=*), intent(in), optional :: method !! score or wald grid statistic
        character(len=*), intent(in), optional :: compare !! ratio or diff
        character(len=*), intent(in), optional :: alternative !! two-sided, larger, smaller
        type(poisson_rate_test_result) :: res
        character(len=32) :: m,cmp,alt
        integer :: i,j,top
        real(dp) :: val,e1,e2,cm1,cm2,dt,rd,mu1,mu2,max_mu,z,z0,eps
        real(dp), allocatable :: probabilities1(:),probabilities2(:)
        if (.not.valid_count_exposure(count1,exposure1) .or. .not.valid_count_exposure(count2,exposure2)) then
            res%message='Invalid Poisson counts or exposure'; return
        end if
        m='score'; if (present(method)) m=method
        cmp='ratio'; if (present(compare)) cmp=compare
        alt='two-sided'; if (present(alternative)) alt=alternative
        if (.not.valid_alternative(trim(alt)) .or. (m/='score' .and. m/='wald') .or. &
            (cmp/='ratio' .and. cmp/='diff')) then
            res%message='Invalid E-test method, comparison or alternative'; return
        end if
        val=1.0_dp
        if (cmp=='diff') val=0.0_dp
        if (present(value)) val=value
        if (.not.ieee_is_finite(val) .or. (cmp=='ratio' .and. val<=0.0_dp)) then
            res%message='Invalid null rate ratio or difference'; return
        end if
        e1=exposure1; e2=exposure2
        if (cmp=='ratio') then
            rd=val*e1/e2
            cm2=real(count1+count2,dp)/(e2*(1.0_dp+rd))
            cm1=cm2*val
        else
            dt=real(count1+count2,dp)/(e1+e2)-val
            cm2=0.5_dp*(dt+sqrt(dt**2+4.0_dp*val*real(count2,dp)/(e1+e2)))
            cm1=cm2+val
        end if
        if (cm1<0.0_dp .or. cm2<0.0_dp) then
            res%message='Negative constrained null rates'; return
        end if
        mu1=e1*cm1; mu2=e2*cm2
        max_mu=max(mu1,mu2)
        if (max_mu>3000.0_dp) then
            res%message='Unconditional E-test grid exceeds supported size'; return
        end if
        top=100
        do while (top<4000)
            if (poisson_sf_ge(top+1,max_mu)<=1.0e-13_dp) exit
            top=top+1
        end do
        if (top>=4000) then
            res%message='Unconditional E-test grid could not be truncated'; return
        end if
        allocate(probabilities1(0:top),probabilities2(0:top))
        do i=0,top
            probabilities1(i)=poisson_pmf(i,mu1)
            probabilities2(i)=poisson_pmf(i,mu2)
        end do
        z0=unconditional_z(count1,count2,e1,e2,val,trim(m),trim(cmp))
        res%pvalue=0.0_dp
        eps=1.0e-15_dp
        do j=0,top
            if (probabilities2(j)<=0.0_dp) cycle
            do i=0,top
                if (probabilities1(i)<=0.0_dp) cycle
                z=unconditional_z(i,j,e1,e2,val,trim(m),trim(cmp))
                select case(trim(alt))
                case('two-sided')
                    if (abs(z)<abs(z0)-eps) cycle
                case('larger')
                    if (z<z0-eps) cycle
                case('smaller')
                    if (z>z0+eps) cycle
                end select
                res%pvalue=res%pvalue+probabilities1(i)*probabilities2(j)
            end do
        end do
        res%pvalue=min(1.0_dp,max(0.0_dp,res%pvalue))
        res%statistic=z0
        res%rate1=real(count1,dp)/e1; res%rate2=real(count2,dp)/e2
        res%null_value=val
        res%status=0; res%message='OK'
    end function

    function tost_poisson_2indep(count1,exposure1,count2,exposure2,low,upp,method,compare) result(res)
        integer, intent(in) :: count1            !! First count
        real(dp), intent(in) :: exposure1        !! First exposure
        integer, intent(in) :: count2            !! Second count
        real(dp), intent(in) :: exposure2        !! Second exposure
        real(dp), intent(in) :: low              !! Lower equivalence margin
        real(dp), intent(in) :: upp              !! Upper equivalence margin
        character(len=*), intent(in), optional :: method !! Score/Wald etc.
        character(len=*), intent(in), optional :: compare !! ratio or diff
        type(poisson_rate_test_result) :: res,tl,tu
        character(len=32) :: m,cmp
        m='score'; if (present(method)) m=method
        cmp='ratio'; if (present(compare)) cmp=compare
        if (.not.ieee_is_finite(low) .or. .not.ieee_is_finite(upp) .or. low>=upp) then
            res%message='Equivalence margins must be ordered'; return
        end if
        tl=test_poisson_2indep(count1,exposure1,count2,exposure2,low,m,cmp,'larger')
        tu=test_poisson_2indep(count1,exposure1,count2,exposure2,upp,m,cmp,'smaller')
        if (tl%status/=0) then
            res%message=tl%message; return
        end if
        if (tu%status/=0) then
            res%message=tu%message; return
        end if
        res%pvalue_lower=tl%pvalue; res%pvalue_upper=tu%pvalue
        res%statistic_lower=tl%statistic; res%statistic_upper=tu%statistic
        res%pvalue=max(tl%pvalue,tu%pvalue)
        res%statistic=tl%statistic
        if (tu%pvalue>=tl%pvalue) res%statistic=tu%statistic
        res%rate1=tl%rate1; res%rate2=tl%rate2
        res%status=0; res%message='OK'
    end function
    function nonequivalence_poisson_2indep(count1,exposure1,count2,exposure2,low,upp,method,compare) result(res)
        !! Minimum-effect test, statsmodels.stats.rates (0.14.6).
        integer, intent(in) :: count1
        real(dp), intent(in) :: exposure1
        integer, intent(in) :: count2
        real(dp), intent(in) :: exposure2
        real(dp), intent(in) :: low
        real(dp), intent(in) :: upp
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: compare
        type(poisson_rate_test_result) :: res, tl, tu
        if (.not.ieee_is_finite(low) .or. .not.ieee_is_finite(upp) .or. low>upp) then
            res%message='Minimum-effect margins must be finite and ordered'; return
        end if
        tl=test_poisson_2indep(count1,exposure1,count2,exposure2,low,method,compare,'smaller')
        tu=test_poisson_2indep(count1,exposure1,count2,exposure2,upp,method,compare,'larger')
        if (tl%status/=0) then
            res%message=tl%message; return
        end if
        if (tu%status/=0) then
            res%message=tu%message; return
        end if
        res%pvalue_lower=tl%pvalue; res%pvalue_upper=tu%pvalue
        res%statistic_lower=tl%statistic; res%statistic_upper=tu%statistic
        ! Match upstream's raw equal-tail p-value and statistic selection.
        ! Discrete tests can return a raw p-value greater than one.
        res%pvalue=2.0_dp*min(tl%pvalue,tu%pvalue)
        res%statistic=tl%statistic
        if (tl%pvalue<tu%pvalue) res%statistic=tu%statistic
        res%rate1=tl%rate1; res%rate2=tl%rate2
        res%status=0; res%message='OK'
    end function nonequivalence_poisson_2indep
end module statsmodels_rates
