! SPDX-License-Identifier: MIT
! Fortran 2008 subset of statsmodels.stats.proportion (statsmodels 0.14.6).
! Each returned result has a status; nonzero means the reported statistics
! are invalid. Counts and denominators are explicitly validated.
module statsmodels_proportion
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt2 = 1.414213562373095048801688724209698_dp
    real(dp), parameter :: tiny_prob = 1.0e-14_dp

    type, public :: proportion_interval_result
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: lower = 0.0_dp
        real(dp) :: upper = 0.0_dp
    end type

    type, public :: proportion_test_result
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: statistic = 0.0_dp
        real(dp) :: pvalue = 1.0_dp
        real(dp) :: pvalue_lower = 1.0_dp
        real(dp) :: pvalue_upper = 1.0_dp
        real(dp) :: statistic_lower = 0.0_dp
        real(dp) :: statistic_upper = 0.0_dp
        real(dp) :: variance = 0.0_dp
    end type

    public :: proportion_confint, proportion_ztest, proportions_ztest, proportions_ztost
    public :: proportion_ztost, binom_test, binom_tost, proportion_effectsize
    public :: test_proportions_2indep, confint_proportions_2indep, tost_proportions_2indep
    public :: multinomial_proportions_confint, multinomial_interval_result

    type, public :: multinomial_interval_result
        !! Simultaneous confidence intervals for every multinomial proportion.
        integer :: status = 1                       !! 0 success; positive for invalid or numerical error
        character(len=160) :: message = 'Not evaluated'  !! Short explanation of status
        real(dp), allocatable :: confint(:,:)        !! (number of categories,2); lower and upper endpoints
        character(len=16) :: method = 'goodman'      !! Selected Goodman or Sison-Glaz method
        integer :: c = 0                            !! Sison-Glaz integer half-width in counts
        real(dp) :: gamma = 0.0_dp                   !! Sison-Glaz interpolating fraction
    end type multinomial_interval_result
contains
    pure logical function valid_count(c,n)
        integer, intent(in) :: c          !! Observed successes, >=0
        integer, intent(in) :: n          !! Total trials, >0
        valid_count = n>0 .and. c>=0 .and. c<=n
    end function

    pure real(dp) function nan_value()
        nan_value = ieee_value(0.0_dp, ieee_quiet_nan)
    end function

    pure real(dp) function normal_cdf(z)
        real(dp), intent(in) :: z         !! Standard normal quantile
        normal_cdf = 0.5_dp*erfc(-z/sqrt2)
    end function

    pure real(dp) function normal_sf(z)
        real(dp), intent(in) :: z         !! Standard normal quantile
        normal_sf = 0.5_dp*erfc(z/sqrt2)
    end function

    pure real(dp) function normal_isf(p) result(z)
        !! Acklam rational approximation with one Newton correction.
        real(dp), intent(in) :: p         !! One-sided upper-tail probability (0,1)
        real(dp), parameter :: a(6) = [ -39.69683028665376_dp,220.9460984245205_dp, &
            -275.9285104469687_dp,138.3577518672690_dp,-30.66479806614716_dp,2.506628277459239_dp ]
        real(dp), parameter :: b(5) = [ -54.47609879822406_dp,161.5858368580409_dp, &
            -155.6989798598866_dp,66.80131188771972_dp,-13.28068155288572_dp ]
        real(dp), parameter :: c(6) = [ -0.007784894002430293_dp,-0.3223964580411365_dp, &
            -2.400758277161838_dp,-2.549732539343734_dp,4.374664141464968_dp,2.938163982698783_dp ]
        real(dp), parameter :: d(4) = [0.007784695709041462_dp,0.3224671290700398_dp, &
            2.445134137142996_dp,3.754408661907416_dp]
        real(dp) :: q,r,u
        if (p<=0.0_dp .or. p>=1.0_dp) then
            z=nan_value()
        else if (p<0.02425_dp) then
            q=sqrt(-2.0_dp*log(p))
            z=(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/ &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else if (p>1.0_dp-0.02425_dp) then
            q=sqrt(-2.0_dp*log(1.0_dp-p))
            z=-(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/ &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else
            q=p-0.5_dp
            r=q*q
            z=(((((a(1)*r+a(2))*r+a(3))*r+a(4))*r+a(5))*r+a(6))*q/ &
                (((((b(1)*r+b(2))*r+b(3))*r+b(4))*r+b(5))*r+1.0_dp)
        end if
        ! Acklam returns the inverse normal CDF: for p small, flip sign to ISF.
        z=-z
        u=normal_sf(z)-p
        if (abs(z)<35.0_dp) z=z+u/max(exp(-z*z/2.0_dp)/sqrt(2.0_dp*acos(-1.0_dp)),tiny(1.0_dp))
    end function

    pure real(dp) function beta_contfrac(a,b,x) result(cf)
        real(dp), intent(in) :: a      !! Beta shape one
        real(dp), intent(in) :: b      !! Beta shape two
        real(dp), intent(in) :: x      !! Probability in (0,1)
        real(dp) :: qab,qap,qam,c,d,h,aa,delta
        integer :: m,m2
        qab=a+b; qap=a+1.0_dp; qam=a-1.0_dp
        c=1.0_dp; d=1.0_dp-qab*x/qap
        if (abs(d)<1.0e-300_dp) d=1.0e-300_dp
        d=1.0_dp/d; h=d
        do m=1,500
            m2=2*m
            aa=real(m,dp)*(b-real(m,dp))*x/((qam+real(m2,dp))*(a+real(m2,dp)))
            d=1.0_dp+aa*d; if (abs(d)<1.0e-300_dp) d=1.0e-300_dp
            c=1.0_dp+aa/c; if (abs(c)<1.0e-300_dp) c=1.0e-300_dp
            d=1.0_dp/d; h=h*d*c
            aa=-(a+real(m,dp))*(qab+real(m,dp))*x/ &
                ((a+real(m2,dp))*(qap+real(m2,dp)))
            d=1.0_dp+aa*d; if (abs(d)<1.0e-300_dp) d=1.0e-300_dp
            c=1.0_dp+aa/c; if (abs(c)<1.0e-300_dp) c=1.0e-300_dp
            d=1.0_dp/d; delta=d*c; h=h*delta
            if (abs(delta-1.0_dp)<2.0e-14_dp) exit
        end do
        cf=h
    end function

    pure real(dp) function beta_cdf(x,a,b) result(v)
        real(dp), intent(in) :: x      !! Evaluation point [0,1]
        real(dp), intent(in) :: a      !! Positive beta shape
        real(dp), intent(in) :: b      !! Positive beta shape
        real(dp) :: bt
        if (x<=0.0_dp) then
            v=0.0_dp
        else if (x>=1.0_dp) then
            v=1.0_dp
        else
            bt=exp(log_gamma(a+b)-log_gamma(a)-log_gamma(b)+a*log(x)+b*log(1.0_dp-x))
            if (x<(a+1.0_dp)/(a+b+2.0_dp)) then
                v=bt*beta_contfrac(a,b,x)/a
            else
                v=1.0_dp-bt*beta_contfrac(b,a,1.0_dp-x)/b
            end if
            v=max(0.0_dp,min(1.0_dp,v))
        end if
    end function

    pure real(dp) function beta_ppf(p,a,b) result(v)
        real(dp), intent(in) :: p      !! Lower-tail probability
        real(dp), intent(in) :: a      !! Positive beta shape
        real(dp), intent(in) :: b      !! Positive beta shape
        real(dp) :: lo,hi,mid
        integer :: k
        if (p<=0.0_dp) then
            v=0.0_dp
            return
        else if (p>=1.0_dp) then
            v=1.0_dp
            return
        end if
        lo=0.0_dp; hi=1.0_dp
        do k=1,85
            mid=0.5_dp*(lo+hi)
            if (beta_cdf(mid,a,b)<p) then
                lo=mid
            else
                hi=mid
            end if
        end do
        v=0.5_dp*(lo+hi)
    end function

    pure real(dp) function binom_cdf(c,n,p) result(v)
        integer, intent(in) :: c       !! Maximum count included
        integer, intent(in) :: n       !! Number of trials
        real(dp), intent(in) :: p      !! Probability of success
        if (c<0) then
            v=0.0_dp
        else if (c>=n) then
            v=1.0_dp
        else if (p==0.0_dp) then
            v=1.0_dp
        else if (p==1.0_dp) then
            v=0.0_dp
        else
            v=beta_cdf(1.0_dp-p,real(n-c,dp),real(c+1,dp))
        end if
    end function

    pure real(dp) function binom_pmf_log(c,n,p) result(v)
        integer, intent(in) :: c       !! Count of successes
        integer, intent(in) :: n       !! Trials
        real(dp), intent(in) :: p      !! Probability of success
        if ((p==0.0_dp .and. c>0) .or. (p==1.0_dp .and. c<n)) then
            v=-huge(1.0_dp)
        else if (p==0.0_dp .or. p==1.0_dp) then
            v=0.0_dp
        else
            v=log_gamma(real(n+1,dp))-log_gamma(real(c+1,dp))- &
                log_gamma(real(n-c+1,dp))+real(c,dp)*log(p)+real(n-c,dp)*log(1.0_dp-p)
        end if
    end function

    function binom_test(count,nobs,prop,alternative) result(res)
        integer, intent(in) :: count             !! Number of successes
        integer, intent(in) :: nobs              !! Number of trials
        real(dp), intent(in), optional :: prop    !! Null probability, default 0.5
        character(len=*), intent(in), optional :: alternative !! two-sided, larger, smaller
        type(proportion_test_result) :: res
        character(len=16) :: alt
        real(dp) :: p,ref,term,sum_prob
        integer :: j
        if (.not.valid_count(count,nobs)) then
            res%message='Invalid binomial count or sample size'; return
        end if
        p=0.5_dp; if (present(prop)) p=prop
        if (.not.ieee_is_finite(p) .or. p<0.0_dp .or. p>1.0_dp) then
            res%message='Binomial probability must be in [0,1]'; return
        end if
        alt='two-sided'; if (present(alternative)) alt=alternative
        select case(trim(alt))
        case('larger','l')
            res%pvalue=1.0_dp-binom_cdf(count-1,nobs,p)
        case('smaller','s')
            res%pvalue=binom_cdf(count,nobs,p)
        case('two-sided','2s')
            ref=binom_pmf_log(count,nobs,p)
            sum_prob=0.0_dp
            do j=0,nobs
                term=binom_pmf_log(j,nobs,p)
                if (term<=ref+1.0e-7_dp) sum_prob=sum_prob+exp(term)
            end do
            res%pvalue=min(1.0_dp,sum_prob)
        case default
            res%message='Unknown alternative'; return
        end select
        res%status=0; res%message='OK'
    end function

    function proportion_confint(count,nobs,alpha,method) result(ci)
        integer, intent(in) :: count              !! Successes [0,nobs]
        integer, intent(in) :: nobs               !! Trials, positive
        real(dp), intent(in), optional :: alpha   !! Tail mass (0,1), default 0.05
        character(len=*), intent(in), optional :: method !! normal/wilson/agresti_coull/beta/jeffreys
        type(proportion_interval_result) :: ci
        real(dp) :: aa,p,z,z2,denom,center,dist,nc,pc
        character(len=32) :: m
        if (.not.valid_count(count,nobs)) then
            ci%message='Invalid successes or sample size'; return
        end if
        aa=0.05_dp; if (present(alpha)) aa=alpha
        if (.not.ieee_is_finite(aa) .or. aa<=0.0_dp .or. aa>=1.0_dp) then
            ci%message='Alpha must be in (0,1)'; return
        end if
        m='normal'; if (present(method)) m=method
        p=real(count,dp)/real(nobs,dp)
        z=normal_isf(0.5_dp*aa); z2=z*z
        select case(trim(m))
        case('normal')
            dist=z*sqrt(p*(1.0_dp-p)/real(nobs,dp))
            ci%lower=max(0.0_dp,p-dist)
            ci%upper=min(1.0_dp,p+dist)
        case('wilson')
            denom=1.0_dp+z2/real(nobs,dp)
            center=(p+z2/(2.0_dp*nobs))/denom
            dist=z*sqrt(p*(1.0_dp-p)/real(nobs,dp)+z2/(4.0_dp*nobs*nobs))/denom
            ci%lower=center-dist; ci%upper=center+dist
        case('agresti_coull','agresti-coull')
            nc=real(nobs,dp)+z2; pc=(real(count,dp)+z2/2.0_dp)/nc
            dist=z*sqrt(pc*(1.0_dp-pc)/nc)
            ci%lower=max(0.0_dp,pc-dist)
            ci%upper=min(1.0_dp,pc+dist)
        case('beta','clopper-pearson')
            ci%lower=0.0_dp
            ci%upper=1.0_dp
            if (count>0) ci%lower=beta_ppf(0.5_dp*aa,real(count,dp),real(nobs-count+1,dp))
            if (count<nobs) ci%upper=beta_ppf(1.0_dp-0.5_dp*aa,real(count+1,dp),real(nobs-count,dp))
        case('jeffreys','jeff')
            ci%lower=beta_ppf(0.5_dp*aa,real(count,dp)+0.5_dp,real(nobs-count,dp)+0.5_dp)
            ci%upper=beta_ppf(1.0_dp-0.5_dp*aa,real(count,dp)+0.5_dp,real(nobs-count,dp)+0.5_dp)
        case default
            ci%message='Unknown confidence-interval method'; return
        end select
        ci%status=0; ci%message='OK'
    end function

    function proportion_ztest(count,nobs,value,alternative,prop_var) result(t)
        integer, intent(in) :: count              !! Successes
        integer, intent(in) :: nobs               !! Trials
        real(dp), intent(in) :: value             !! Null proportion
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        real(dp), intent(in), optional :: prop_var !! Variance proportion; default sample proportion
        type(proportion_test_result) :: t
        real(dp) :: p,variance
        if (.not.valid_count(count,nobs) .or. .not.ieee_is_finite(value)) then
            t%message='Invalid successes, trials, or null'; return
        end if
        p=real(count,dp)/real(nobs,dp)
        variance=p*(1.0_dp-p)/real(nobs,dp)
        if (present(prop_var)) variance=prop_var*(1.0_dp-prop_var)/real(nobs,dp)
        call finalize_z(t,p-value,variance,alternative)
    end function

    function proportions_ztest(count,nobs,value,alternative,prop_var) result(t)
        integer, intent(in) :: count(:)            !! Success counts, length 1 or 2
        integer, intent(in) :: nobs(:)             !! Trials; length 1 or length(count)
        real(dp), intent(in), optional :: value    !! Null difference, default zero for two samples
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        real(dp), intent(in), optional :: prop_var !! Variance proportion; default pooled
        type(proportion_test_result) :: t
        integer :: nn(2),kk,i
        real(dp) :: pp(2),p,variance,df
        kk=size(count)
        if (kk<1 .or. kk>2 .or. (size(nobs)/=1 .and. size(nobs)/=kk)) then
            t%message='Only 1 or 2 samples are supported'; return
        end if
        do i=1,kk
            nn(i)=nobs(min(i,size(nobs)))
            if (.not.valid_count(count(i),nn(i))) then
                t%message='Invalid successes or trials'; return
            end if
            pp(i)=real(count(i),dp)/real(nn(i),dp)
        end do
        if (kk==1) then
            if (.not.present(value)) then
                t%message='One-sample z-test needs a null proportion'; return
            end if
            df=pp(1)-value; p=pp(1)
            variance=p*(1.0_dp-p)/real(nn(1),dp)
        else
            df=pp(1)-pp(2)
            if (present(value)) df=df-value
            p=real(sum(count),dp)/real(sum(nn(1:kk)),dp)
            variance=p*(1.0_dp-p)*(1.0_dp/real(nn(1),dp)+1.0_dp/real(nn(2),dp))
        end if
        if (present(prop_var)) then
            variance=prop_var*(1.0_dp-prop_var)*sum(1.0_dp/real(nn(1:kk),dp))
        end if
        call finalize_z(t,df,variance,alternative)
    end function

    subroutine finalize_z(t,diff,variance,alternative)
        type(proportion_test_result), intent(inout) :: t !! Updated statistical result
        real(dp), intent(in) :: diff                     !! Estimated difference minus null
        real(dp), intent(in) :: variance                 !! Variance of estimated difference
        character(len=*), intent(in), optional :: alternative !! Tail convention
        character(len=20) :: alt
        alt='two-sided'; if (present(alternative)) alt=alternative
        if (.not.ieee_is_finite(variance) .or. variance<=0.0_dp) then
            t%message='Variance must be positive'; return
        end if
        t%statistic=diff/sqrt(variance)
        select case(trim(alt))
        case('two-sided')
            t%pvalue=2.0_dp*normal_sf(abs(t%statistic))
        case('larger')
            t%pvalue=normal_sf(t%statistic)
        case('smaller')
            t%pvalue=normal_cdf(t%statistic)
        case default
            t%message='Unknown alternative'; return
        end select
        t%variance=variance; t%status=0; t%message='OK'
    end subroutine

    function proportions_ztost(count,nobs,low,upp,prop_var) result(t)
        integer, intent(in) :: count(:)             !! Successes, 1 or 2 samples
        integer, intent(in) :: nobs(:)              !! Trials, 1 or 2 samples
        real(dp), intent(in) :: low                 !! Lower equivalence bound
        real(dp), intent(in) :: upp                 !! Upper equivalence bound
        character(len=*), intent(in), optional :: prop_var !! sample/null/limits
        type(proportion_test_result) :: t,tl,tu
        real(dp) :: pl
        character(len=20) :: mode
        if (.not.ieee_is_finite(low) .or. .not.ieee_is_finite(upp) .or. low>=upp) then
            t%message='Equivalence interval must have low < upp'; return
        end if
        mode='sample'; if (present(prop_var)) mode=prop_var
        select case(trim(mode))
        case('sample')
            tl=proportions_ztest(count,nobs,value=low,alternative='larger')
            tu=proportions_ztest(count,nobs,value=upp,alternative='smaller')
        case('null')
            pl=0.5_dp*(low+upp)
            tl=proportions_ztest(count,nobs,value=low,alternative='larger',prop_var=pl)
            tu=proportions_ztest(count,nobs,value=upp,alternative='smaller',prop_var=pl)
        case('limits')
            tl=proportions_ztest(count,nobs,value=low,alternative='larger',prop_var=low)
            tu=proportions_ztest(count,nobs,value=upp,alternative='smaller',prop_var=upp)
        case default
            t%message='Unknown equivalence-variance convention'; return
        end select
        call combine_tost(t,tl,tu)
    end function

    function proportion_ztost(count,nobs,low,upp,prop_var) result(t)
        integer, intent(in) :: count              !! Successes
        integer, intent(in) :: nobs               !! Trials
        real(dp), intent(in) :: low               !! Lower equivalence bound
        real(dp), intent(in) :: upp               !! Upper equivalence bound
        character(len=*), intent(in), optional :: prop_var !! sample/null/limits
        type(proportion_test_result) :: t
        t=proportions_ztost([count],[nobs],low,upp,prop_var)
    end function

    function binom_tost(count,nobs,low,upp) result(t)
        integer, intent(in) :: count             !! Successes
        integer, intent(in) :: nobs              !! Trials
        real(dp), intent(in) :: low              !! Lower equivalence bound
        real(dp), intent(in) :: upp              !! Upper equivalence bound
        type(proportion_test_result) :: t,tl,tu
        if (.not.ieee_is_finite(low) .or. .not.ieee_is_finite(upp) .or. low>=upp) then
            t%message='Equivalence interval must have low < upp'; return
        end if
        tl=binom_test(count,nobs,low,'larger')
        tu=binom_test(count,nobs,upp,'smaller')
        call combine_tost(t,tl,tu)
    end function

    subroutine combine_tost(t,tl,tu)
        type(proportion_test_result), intent(out) :: t !! Combined result
        type(proportion_test_result), intent(in) :: tl !! Larger-than-low test
        type(proportion_test_result), intent(in) :: tu !! Smaller-than-upper test
        if (tl%status/=0) then
            t%message=tl%message
        else if (tu%status/=0) then
            t%message=tu%message
        else
            t%status=0; t%message='OK'
            t%pvalue_lower=tl%pvalue; t%pvalue_upper=tu%pvalue
            t%statistic_lower=tl%statistic; t%statistic_upper=tu%statistic
            t%pvalue=max(tl%pvalue,tu%pvalue)
            if (tl%pvalue>=tu%pvalue) then
                t%statistic=tl%statistic
            else
                t%statistic=tu%statistic
            end if
        end if
    end subroutine

    pure real(dp) function proportion_effectsize(prop1,prop2) result(e)
        real(dp), intent(in) :: prop1 !! First population proportion [0,1]
        real(dp), intent(in) :: prop2 !! Second population proportion [0,1]
        if (.not.ieee_is_finite(prop1) .or. .not.ieee_is_finite(prop2) .or. &
            min(prop1,prop2)<0.0_dp .or. max(prop1,prop2)>1.0_dp) then
            e=nan_value()
        else
            e=2.0_dp*(asin(sqrt(prop1))-asin(sqrt(prop2)))
        end if
    end function

    pure real(dp) function null_log_likelihood(q,count1,nobs1,count2,nobs2,value,compare) result(v)
        !! Profile binomial likelihood under a fixed risk contrast.
        real(dp), intent(in) :: q          !! Second-binomial constrained probability
        integer, intent(in) :: count1     !! Group one successes
        integer, intent(in) :: nobs1      !! Group one trials
        integer, intent(in) :: count2     !! Group two successes
        integer, intent(in) :: nobs2      !! Group two trials
        real(dp), intent(in) :: value      !! Null contrast
        character(len=*), intent(in) :: compare !! diff, ratio, odds-ratio
        real(dp) :: p1,p2
        p2=q
        select case(trim(compare))
        case('diff')
            p1=q+value
        case('ratio')
            p1=q*value
        case default
            p1=value*q/(1.0_dp+(value-1.0_dp)*q)
        end select
        p1=min(1.0_dp-tiny_prob,max(tiny_prob,p1))
        p2=min(1.0_dp-tiny_prob,max(tiny_prob,p2))
        v=real(count1,dp)*log(p1)+real(nobs1-count1,dp)*log(1.0_dp-p1)+ &
            real(count2,dp)*log(p2)+real(nobs2-count2,dp)*log(1.0_dp-p2)
    end function

    subroutine constrained_proportions(c1,n1,c2,n2,val,compare,q1,q2,ok)
        integer, intent(in) :: c1               !! Group one successes
        integer, intent(in) :: n1               !! Group one trials
        integer, intent(in) :: c2               !! Group two successes
        integer, intent(in) :: n2               !! Group two trials
        real(dp), intent(in) :: val             !! Hypothesized difference/ratio/odds ratio
        character(len=*), intent(in) :: compare !! Hypothesis contrast
        real(dp), intent(out) :: q1             !! Constrained group one probability
        real(dp), intent(out) :: q2             !! Constrained group two probability
        logical, intent(out) :: ok              !! Whether feasible constraints exist
        real(dp) :: a,b,m1,m2,f1,f2,gr,lo,hi
        integer :: iter
        ok=.false.; q1=nan_value(); q2=nan_value()
        select case(trim(compare))
        case('diff')
            lo=max(0.0_dp,-val); hi=min(1.0_dp,1.0_dp-val)
        case('ratio')
            if (val<=0.0_dp) return
            lo=0.0_dp; hi=min(1.0_dp,1.0_dp/val)
        case('odds-ratio')
            if (val<=0.0_dp) return
            lo=0.0_dp; hi=1.0_dp
        case default
            return
        end select
        if (hi<lo) return
        if ((trim(compare)=='diff' .and. val==0.0_dp) .or. &
            (trim(compare)/='diff' .and. val==1.0_dp)) then
            q2=real(c1+c2,dp)/real(n1+n2,dp)
        else
            ! Likelihood is unimodal under the constraint; maximize by golden section.
            a=lo; b=hi; gr=(sqrt(5.0_dp)-1.0_dp)/2.0_dp
            m1=b-gr*(b-a); m2=a+gr*(b-a)
            f1=null_log_likelihood(m1,c1,n1,c2,n2,val,compare)
            f2=null_log_likelihood(m2,c1,n1,c2,n2,val,compare)
            do iter=1,160
                if (f1<f2) then
                    a=m1; m1=m2; f1=f2
                    m2=a+gr*(b-a)
                    f2=null_log_likelihood(m2,c1,n1,c2,n2,val,compare)
                else
                    b=m2; m2=m1; f2=f1
                    m1=b-gr*(b-a)
                    f1=null_log_likelihood(m1,c1,n1,c2,n2,val,compare)
                end if
                if (b-a<2.0e-13_dp*max(1.0_dp,hi-lo)) exit
            end do
            q2=0.5_dp*(a+b)
        end if
        select case(trim(compare))
        case('diff')
            q1=q2+val
        case('ratio')
            q1=q2*val
        case default
            q1=val*q2/(1.0_dp+(val-1.0_dp)*q2)
        end select
        ok=.true.
    end subroutine

    function test_proportions_2indep(count1,nobs1,count2,nobs2,value,method,compare,alternative,correction) result(t)
        integer, intent(in) :: count1                  !! Group one successes
        integer, intent(in) :: nobs1                   !! Group one trials
        integer, intent(in) :: count2                  !! Group two successes
        integer, intent(in) :: nobs2                   !! Group two trials
        real(dp), intent(in), optional :: value       !! Null contrast, default 0 (diff) or 1 (ratios)
        character(len=*), intent(in), optional :: method  !! See module documentation
        character(len=*), intent(in), optional :: compare !! diff/ratio/odds-ratio
        character(len=*), intent(in), optional :: alternative !! two-sided/larger/smaller
        logical, intent(in), optional :: correction   !! Miettinen-Nurminen score correction
        type(proportion_test_result) :: t
        character(len=24) :: comp,m
        real(dp) :: val,p1,p2,x1,x2,n1,n2,variance,dstat
        real(dp) :: q1,q2,rr,share,tmp0,tmp1,tmp2,tmp3,qq,pp,aa_cubic
        logical :: corrected,ok
        if (.not.valid_count(count1,nobs1) .or. .not.valid_count(count2,nobs2)) then
            t%message='Invalid successes or sample sizes'; return
        end if
        comp='diff'; if (present(compare)) comp=compare
        if (trim(comp)=='or') comp='odds-ratio'
        select case(trim(comp))
        case('diff')
            m='agresti-caffo'
            val=0.0_dp
        case('ratio')
            m='log-adjusted'
            val=1.0_dp
        case('odds-ratio')
            m='logit-adjusted'
            val=1.0_dp
        case default
            t%message='Unknown comparison'; return
        end select
        if (present(method)) m=method
        if (present(value)) val=value
        if (.not.ieee_is_finite(val)) then
            t%message='Null contrast must be finite'; return
        end if
        if (trim(comp)/='diff' .and. val<=0.0_dp) then
            t%message='Null ratio must be positive'; return
        end if
        if (trim(comp)=='diff' .and. (val<=-1.0_dp .or. val>=1.0_dp)) then
            t%message='Null difference must be in (-1,1)'; return
        end if
        if (index(trim(m),'agr')==1) m='agresti-caffo'
        p1=real(count1,dp)/real(nobs1,dp)
        p2=real(count2,dp)/real(nobs2,dp)
        x1=real(count1,dp); x2=real(count2,dp)
        n1=real(nobs1,dp); n2=real(nobs2,dp)
        variance=nan_value(); dstat=nan_value()
        select case(trim(comp))
        case('diff')
            select case(trim(m))
            case('wald','agresti-caffo')
                if (m=='agresti-caffo') then
                    x1=x1+1.0_dp; x2=x2+1.0_dp
                    n1=n1+2.0_dp; n2=n2+2.0_dp
                end if
                q1=x1/n1; q2=x2/n2
                variance=q1*(1.0_dp-q1)/n1+q2*(1.0_dp-q2)/n2
                dstat=q1-q2-val
            case('score')
                if (val==0.0_dp) then
                    q2=real(count1+count2,dp)/real(nobs1+nobs2,dp)
                    q1=q2
                else
                    ! Match the Miettinen--Nurminen cubic branch used by
                    ! statsmodels 0.14.6, including its choice of root.
                    tmp3=n1+n2
                    tmp2=(n1+2.0_dp*n2)*val-tmp3-real(count1+count2,dp)
                    tmp1=(real(count2,dp)*val-tmp3-2.0_dp*real(count2,dp))*val+real(count1+count2,dp)
                    tmp0=real(count2,dp)*val*(1.0_dp-val)
                    qq=(tmp2/(3.0_dp*tmp3))**3-tmp1*tmp2/(6.0_dp*tmp3**2)+tmp0/(2.0_dp*tmp3)
                    pp=sign(1.0_dp,qq)*sqrt(max(0.0_dp,(tmp2/(3.0_dp*tmp3))**2-tmp1/(3.0_dp*tmp3)))
                    if (abs(pp)<tiny_prob) then
                        t%message='Degenerate score-test cubic'; return
                    end if
                    aa_cubic=(acos(-1.0_dp)+acos(max(-1.0_dp,min(1.0_dp,qq/pp**3))))/3.0_dp
                    q2=2.0_dp*pp*cos(aa_cubic)-tmp2/(3.0_dp*tmp3)
                    q1=q2+val
                end if
                variance=q1*(1.0_dp-q1)/n1+q2*(1.0_dp-q2)/n2
                dstat=p1-p2-val
            case default
                t%message='Unsupported difference test method'; return
            end select
        case('ratio')
            select case(trim(m))
            case('log','log-adjusted')
                if (m=='log-adjusted') then
                    x1=x1+0.5_dp; x2=x2+0.5_dp
                    n1=n1+0.5_dp; n2=n2+0.5_dp
                end if
                if (x1<=0.0_dp .or. x2<=0.0_dp) then
                    t%message='Unadjusted log risk ratio is undefined'; return
                end if
                variance=1.0_dp/x1-1.0_dp/n1+1.0_dp/x2-1.0_dp/n2
                dstat=log((x1/n1)/(x2/n2))-log(val)
            case('score')
                call constrained_proportions(count1,nobs1,count2,nobs2,val,trim(comp),q1,q2,ok)
                if (.not.ok) then
                    t%message='Infeasible score constraints'; return
                end if
                variance=q1*(1.0_dp-q1)/n1+val*val*q2*(1.0_dp-q2)/n2
                dstat=p1-val*p2
            case default
                t%message='Unsupported risk-ratio test method'; return
            end select
        case('odds-ratio')
            select case(trim(m))
            case('logit','logit-adjusted')
                if (m=='logit-adjusted') then
                    x1=x1+0.5_dp; x2=x2+0.5_dp
                    n1=n1+1.0_dp; n2=n2+1.0_dp
                end if
                if (min(x1,x2)<=0.0_dp .or. min(n1-x1,n2-x2)<=0.0_dp) then
                    t%message='Unadjusted log odds ratio is undefined'; return
                end if
                variance=1.0_dp/x1+1.0_dp/(n1-x1)+1.0_dp/x2+1.0_dp/(n2-x2)
                rr=(x1/(n1-x1))/(x2/(n2-x2))
                dstat=log(rr)-log(val)
            case('score')
                call constrained_proportions(count1,nobs1,count2,nobs2,val,trim(comp),q1,q2,ok)
                if (.not.ok) then
                    t%message='Infeasible score constraints'; return
                end if
                q1=min(1.0_dp-1.0e-10_dp,max(1.0e-10_dp,q1))
                q2=min(1.0_dp-1.0e-10_dp,max(1.0e-10_dp,q2))
                variance=1.0_dp/(q1*(1.0_dp-q1)*n1)+1.0_dp/(q2*(1.0_dp-q2)*n2)
                dstat=(p1-q1)/(q1*(1.0_dp-q1))-(p2-q2)/(q2*(1.0_dp-q2))
            case default
                t%message='Unsupported odds-ratio test method'; return
            end select
        end select
        if (m=='score') then
            corrected=.true.; if (present(correction)) corrected=correction
            if (corrected) then
                share=real(nobs1+nobs2,dp)
                variance=variance*share/(share-1.0_dp)
            end if
        end if
        call finalize_z(t,dstat,variance,alternative)
    end function

    function confint_proportions_2indep(count1,nobs1,count2,nobs2,method,compare,alpha,correction) result(ci)
        integer, intent(in) :: count1                  !! Group one successes
        integer, intent(in) :: nobs1                   !! Group one trials
        integer, intent(in) :: count2                  !! Group two successes
        integer, intent(in) :: nobs2                   !! Group two trials
        character(len=*), intent(in), optional :: method !! Confidence interval family
        character(len=*), intent(in), optional :: compare !! diff/ratio/odds-ratio
        real(dp), intent(in), optional :: alpha        !! Nominal noncoverage probability
        logical, intent(in), optional :: correction   !! Finite-sample score adjustment
        type(proportion_interval_result) :: ci
        character(len=24) :: comp,m
        real(dp) :: aa,z,p1,p2,diff,x1,x2,n1,n2,rat,variance,lo1,lo2,dist
        type(proportion_interval_result) :: w1,w2
        if (.not.valid_count(count1,nobs1) .or. .not.valid_count(count2,nobs2)) then
            ci%message='Invalid successes or sample sizes'; return
        end if
        aa=0.05_dp; if (present(alpha)) aa=alpha
        if (.not.ieee_is_finite(aa) .or. aa<=0.0_dp .or. aa>=1.0_dp) then
            ci%message='Alpha must be in (0,1)'; return
        end if
        comp='diff'; if (present(compare)) comp=compare
        if (trim(comp)=='or') comp='odds-ratio'
        select case(trim(comp))
        case('diff')
            m='newcomb'
        case('ratio')
            m='log-adjusted'
        case('odds-ratio')
            m='logit-adjusted'
        case default
            ci%message='Unknown comparison'; return
        end select
        if (present(method)) m=method
        if (index(trim(m),'agr')==1) m='agresti-caffo'
        p1=real(count1,dp)/real(nobs1,dp)
        p2=real(count2,dp)/real(nobs2,dp)
        x1=real(count1,dp); x2=real(count2,dp)
        n1=real(nobs1,dp); n2=real(nobs2,dp)
        z=normal_isf(aa*0.5_dp)
        select case(trim(comp))
        case('diff')
            select case(trim(m))
            case('wald','agresti-caffo')
                if (m=='agresti-caffo') then
                    x1=x1+1.0_dp; x2=x2+1.0_dp
                    n1=n1+2.0_dp; n2=n2+2.0_dp
                end if
                lo1=x1/n1; lo2=x2/n2
                diff=lo1-lo2
                variance=lo1*(1.0_dp-lo1)/n1+lo2*(1.0_dp-lo2)/n2
                ci%lower=diff-z*sqrt(variance)
                ci%upper=diff+z*sqrt(variance)
            case('newcomb')
                w1=proportion_confint(count1,nobs1,aa,'wilson')
                w2=proportion_confint(count2,nobs2,aa,'wilson')
                diff=p1-p2
                ci%lower=diff-sqrt((p1-w1%lower)**2+(w2%upper-p2)**2)
                ci%upper=diff+sqrt((p2-w2%lower)**2+(w1%upper-p1)**2)
            case('score')
                call score_ci(count1,nobs1,count2,nobs2,'diff',aa,correction,ci)
                return
            case default
                ci%message='Unsupported difference interval'; return
            end select
        case('ratio')
            select case(trim(m))
            case('log','log-adjusted')
                if (m=='log-adjusted') then
                    x1=x1+0.5_dp; x2=x2+0.5_dp
                    n1=n1+0.5_dp; n2=n2+0.5_dp
                end if
                if (x1<=0.0_dp .or. x2<=0.0_dp) then
                    ci%message='Unadjusted log risk ratio is undefined'; return
                end if
                rat=(x1/n1)/(x2/n2)
                variance=1.0_dp/x1-1.0_dp/n1+1.0_dp/x2-1.0_dp/n2
                dist=z*sqrt(max(variance,0.0_dp))
                ci%lower=exp(log(rat)-dist); ci%upper=exp(log(rat)+dist)
            case('score')
                call score_ci(count1,nobs1,count2,nobs2,'ratio',aa,correction,ci)
                return
            case default
                ci%message='Unsupported risk-ratio interval'; return
            end select
        case('odds-ratio')
            select case(trim(m))
            case('logit','logit-adjusted')
                if (m=='logit-adjusted') then
                    x1=x1+0.5_dp; x2=x2+0.5_dp
                    n1=n1+1.0_dp; n2=n2+1.0_dp
                end if
                if (min(x1,x2)<=0.0_dp .or. min(n1-x1,n2-x2)<=0.0_dp) then
                    ci%message='Unadjusted odds ratio is undefined'; return
                end if
                rat=(x1/(n1-x1))/(x2/(n2-x2))
                variance=1.0_dp/x1+1.0_dp/(n1-x1)+1.0_dp/x2+1.0_dp/(n2-x2)
                dist=z*sqrt(variance)
                ci%lower=exp(log(rat)-dist); ci%upper=exp(log(rat)+dist)
            case('score')
                call score_ci(count1,nobs1,count2,nobs2,'odds-ratio',aa,correction,ci)
                return
            case default
                ci%message='Unsupported odds-ratio interval'; return
            end select
        end select
        ci%status=0; ci%message='OK'
    end function

    subroutine score_ci(c1,n1,c2,n2,compare,alpha,correction,ci)
        integer, intent(in) :: c1                   !! Group one successes
        integer, intent(in) :: n1                   !! Group one trials
        integer, intent(in) :: c2                   !! Group two successes
        integer, intent(in) :: n2                   !! Group two trials
        character(len=*), intent(in) :: compare     !! diff/ratio/odds-ratio
        real(dp), intent(in) :: alpha               !! Nominal noncoverage probability
        logical, intent(in), optional :: correction !! Miettinen-Nurminen finite n correction
        type(proportion_interval_result), intent(out) :: ci !! Calculated confidence interval
        type(proportion_test_result) :: tmp
        real(dp) :: est,p1,p2,targ,lo,hi,mid,crit,slo,shi,step
        integer :: side,j,attempt
        p1=real(c1,dp)/real(n1,dp); p2=real(c2,dp)/real(n2,dp)
        est=0.0_dp
        select case(trim(compare))
        case('diff')
            est=p1-p2
        case('ratio')
            if (p2<=0.0_dp) then
                ci%message='Score CI requires nonzero reference proportion'; return
            end if
            est=p1/p2
        case('odds-ratio')
            if (p2<=0.0_dp .or. p2>=1.0_dp .or. p1<=0.0_dp .or. p1>=1.0_dp) then
                ci%message='Score CI needs nonboundary proportions'; return
            end if
            est=(p1/(1.0_dp-p1))/(p2/(1.0_dp-p2))
        end select
        crit=normal_isf(alpha*0.5_dp)
        ! Confidence limits solve z(value)=+/-crit, with z decreasing in value.
        do side=1,2
            if (trim(compare)=='diff') then
                ! A cubic branch in statsmodels' score calculation can become
                ! invalid close to +/-1. Bracket locally, not at those limits.
                step=0.02_dp
                if (side==1) then
                    targ=crit; hi=est; lo=est
                else
                    targ=-crit; lo=est; hi=est
                end if
                do attempt=1,18
                    if (side==1) then
                        lo=max(-1.0_dp+1.0e-8_dp,est-step)
                        tmp=test_proportions_2indep(c1,n1,c2,n2,value=lo,method='score', &
                            compare=compare,correction=correction)
                        if (tmp%status==0) then
                            if (tmp%statistic>=targ) exit
                        end if
                    else
                        hi=min(1.0_dp-1.0e-8_dp,est+step)
                        tmp=test_proportions_2indep(c1,n1,c2,n2,value=hi,method='score', &
                            compare=compare,correction=correction)
                        if (tmp%status==0) then
                            if (tmp%statistic<=targ) exit
                        end if
                    end if
                    step=step*1.5_dp
                end do
                if (attempt>18) then
                    ci%message='Could not bracket difference score interval'; return
                end if
            else
                lo=1.0e-9_dp; hi=1.0e9_dp
                if (side==1) then
                    targ=crit; hi=est
                else
                    targ=-crit; lo=est
                end if
            end if
            tmp=test_proportions_2indep(c1,n1,c2,n2,value=lo,method='score', &
                compare=compare,correction=correction)
            slo=tmp%statistic
            tmp=test_proportions_2indep(c1,n1,c2,n2,value=hi,method='score', &
                compare=compare,correction=correction)
            shi=tmp%statistic
            if (.not.ieee_is_finite(slo) .or. .not.ieee_is_finite(shi) .or. &
                slo<targ .or. shi>targ) then
                ci%message='Could not bracket score CI endpoint'; return
            end if
            do j=1,70
                if (trim(compare)=='diff') then
                    mid=(lo+hi)*0.5_dp
                else
                    mid=sqrt(lo*hi)
                end if
                tmp=test_proportions_2indep(c1,n1,c2,n2,value=mid,method='score', &
                    compare=compare,correction=correction)
                if (tmp%status/=0) exit
                if (tmp%statistic>targ) then
                    lo=mid
                else
                    hi=mid
                end if
            end do
            if (side==1) ci%lower=0.5_dp*(lo+hi)
            if (side==2) ci%upper=0.5_dp*(lo+hi)
        end do
        ci%status=0; ci%message='OK'
    end subroutine

    function tost_proportions_2indep(count1,nobs1,count2,nobs2,low,upp,method,compare,correction) result(t)
        integer, intent(in) :: count1              !! Group one successes
        integer, intent(in) :: nobs1               !! Group one trials
        integer, intent(in) :: count2              !! Group two successes
        integer, intent(in) :: nobs2               !! Group two trials
        real(dp), intent(in) :: low                !! Lower equivalence bound
        real(dp), intent(in) :: upp                !! Upper equivalence bound
        character(len=*), intent(in), optional :: method  !! Test method
        character(len=*), intent(in), optional :: compare !! diff/ratio/odds-ratio
        logical, intent(in), optional :: correction   !! Score degrees-of-freedom adjustment
        type(proportion_test_result) :: t,tl,tu
        if (.not.ieee_is_finite(low) .or. .not.ieee_is_finite(upp) .or. low>=upp) then
            t%message='Equivalence bounds require low < upp'; return
        end if
        tl=test_proportions_2indep(count1,nobs1,count2,nobs2,value=low,method=method, &
            compare=compare,alternative='larger',correction=correction)
        tu=test_proportions_2indep(count1,nobs1,count2,nobs2,value=upp,method=method, &
            compare=compare,alternative='smaller',correction=correction)
        call combine_tost(t,tl,tu)
    end function

    pure real(dp) function poisson_box_probability(lower,upper,lambda) result(prob)
        !! P(lower<=Z<=upper) for Poisson(lambda), using a stable modal sum.
        !! Starting at the term closest to the mode avoids subtracting CDFs.
        integer, intent(in) :: lower                   !! Inclusive lower count
        integer, intent(in) :: upper                   !! Inclusive upper count
        real(dp), intent(in) :: lambda                 !! Nonnegative Poisson mean
        integer :: first,mode,j
        real(dp) :: term
        prob=0.0_dp
        first=max(lower,0)
        if (upper<first) return
        if (lambda==0.0_dp) then
            if (first==0) prob=1.0_dp
            return
        end if
        ! If lambda exceeds the supported integer range, the interval carries
        ! effectively no mass for the integer counts accepted by the public API.
        if (lambda>real(huge(0)-1,dp)) return
        mode=max(first,min(upper,int(lambda)))
        term=exp(-lambda+real(mode,dp)*log(lambda)-log_gamma(real(mode+1,dp)))
        prob=term
        do j=mode-1,first,-1
            term=term*real(j+1,dp)/lambda
            prob=prob+term
            if (term<epsilon(1.0_dp)*prob) exit
        end do
        term=exp(-lambda+real(mode,dp)*log(lambda)-log_gamma(real(mode+1,dp)))
        do j=mode+1,upper
            term=term*lambda/real(j,dp)
            prob=prob+term
            if (term<epsilon(1.0_dp)*prob) exit
        end do
        prob=max(0.0_dp,min(1.0_dp,prob))
    end function poisson_box_probability

    pure real(dp) function sison_glaz_coverage(counts,n,c) result(value)
        !! Edgeworth approximation to multinomial box coverage (Sison & Glaz).
        !! Returns -1 on a degenerate or numerically invalid expansion.
        integer, intent(in) :: counts(:)              !! Nonnegative observed cell counts
        integer, intent(in) :: n                      !! Total observed count
        integer, intent(in) :: c                      !! Box half-width in observed counts
        real(dp) :: mu, m2, m3, m4, f1, f2, f3, f4
        real(dp) :: q, r1, r2, r3, r4, variance
        real(dp) :: smu, sm2, sm3, sm4, g1, g2, x, h3, h4, h6
        real(dp) :: logprod, density, correction, logp_n
        integer :: j,lb,ub
        value=-1.0_dp
        smu=0.0_dp; sm2=0.0_dp; sm3=0.0_dp; sm4=0.0_dp; logprod=0.0_dp
        do j=1,size(counts)
            lb=max(0,counts(j)-c)
            ub=int(min(int(n,int64),int(counts(j),int64)+int(c,int64)))
            q=real(counts(j),dp)
            variance=poisson_box_probability(lb,ub,q)
            if (variance<=0.0_dp) return
            logprod=logprod+log(variance)
            if (counts(j)==0) cycle
            ! Truncated factorial moments: E[(Z)_r | lb<=Z<=ub] = q**r P(lb-r<=Z<=ub-r)/P(box).
            r1=poisson_box_probability(lb-1,ub-1,q)/variance
            r2=poisson_box_probability(lb-2,ub-2,q)/variance
            r3=poisson_box_probability(lb-3,ub-3,q)/variance
            r4=poisson_box_probability(lb-4,ub-4,q)/variance
            f1=q*r1
            f2=q*q*r2
            f3=q*q*q*r3
            f4=(q*q)*(q*q)*r4
            mu=f1
            m2=f2+mu-mu*mu
            m3=f3+f2*(3.0_dp-3.0_dp*mu)+mu-3.0_dp*mu**2+2.0_dp*mu**3
            m4=f4+f3*(6.0_dp-4.0_dp*mu)+ &
                f2*(7.0_dp-12.0_dp*mu+6.0_dp*mu**2)+mu-4.0_dp*mu**2+6.0_dp*mu**3-3.0_dp*mu**4
            smu=smu+mu
            sm2=sm2+m2
            sm3=sm3+m3
            sm4=sm4+(m4-3.0_dp*m2**2)
        end do
        if (sm2<=0.0_dp) return
        g1=sm3/(sm2*sqrt(sm2))
        g2=sm4/(sm2*sm2)
        x=(real(n,dp)-smu)/sqrt(sm2)
        h3=x**3-3.0_dp*x
        h4=x**4-6.0_dp*x*x+3.0_dp
        h6=x**6-15.0_dp*x**4+45.0_dp*x*x-15.0_dp
        correction=1.0_dp+g1*h3/6.0_dp+g2*h4/24.0_dp+g1**2*h6/72.0_dp
        if (.not.ieee_is_finite(correction)) return
        if (correction<=0.0_dp) return
        density=exp(-x*x/2.0_dp)/sqrt(2.0_dp*acos(-1.0_dp)*sm2)*correction
        if (density<=0.0_dp) return
        logp_n=-real(n,dp)+real(n,dp)*log(real(n,dp))-log_gamma(real(n+1,dp))
        value=exp(logprod+log(density)-logp_n)
        if (.not.ieee_is_finite(value)) value=-1.0_dp
    end function sison_glaz_coverage

    function multinomial_proportions_confint(counts,alpha,method) result(out)
        !! Simultaneous (1-alpha) confidence intervals for multinomial cell probabilities.
        !! Implements statsmodels.stats.proportion.multinomial_proportions_confint.
        !! Goodman: chi-square intervals; Sison-Glaz: truncated-Poisson Edgeworth box approximation.
        !! Goodman is usually recommended for counts>=5; Sison-Glaz for >=7 categories
        !! with counts>=5. The latter is an approximation, not an exact confidence region.
        integer, intent(in) :: counts(:)                !! Nonnegative category counts, at least 2 categories
        real(dp), intent(in), optional :: alpha          !! Significance level in (0,1); default 0.05
        character(len=*), intent(in), optional :: method !! 'goodman' (default), 'sison-glaz' or 'sison'
        type(multinomial_interval_result) :: out         !! Matrix (k,2), 0 status on success
        integer(int64) :: n64
        integer :: n,k,j,c
        real(dp) :: a,nd,p,chi2,delta,nuc,nucp1,target,interp
        character(len=32) :: m
        a=0.05_dp
        if (present(alpha)) a=alpha
        m='goodman'
        if (present(method)) m=method
        out%method=trim(m)
        k=size(counts)
        out%message='At least two categories are required'
        if (k<2) return
        out%message='Counts must be nonnegative'
        if (any(counts<0)) return
        out%message='alpha must be finite and strictly between zero and one'
        if (.not.ieee_is_finite(a)) return
        if (a<=0.0_dp .or. a>=1.0_dp) return
        n64=sum(int(counts,int64))
        out%message='At least one observation is required'
        if (n64==0_int64) return
        out%message='Total counts exceed the supported integer range'
        if (n64>int(huge(0)-1,int64)) return
        n=int(n64)
        nd=real(n,dp)
        allocate(out%confint(k,2))
        select case(trim(m))
        case('goodman')
            chi2=normal_isf(a/(2.0_dp*real(k,dp)))**2
            do j=1,k
                p=real(counts(j),dp)/nd
                delta=chi2**2+4.0_dp*nd*p*chi2*(1.0_dp-p)
                out%confint(j,1)=max(0.0_dp,(2.0_dp*real(counts(j),dp)+chi2-sqrt(delta))/ &
                    (2.0_dp*(chi2+nd)))
                out%confint(j,2)=min(1.0_dp,(2.0_dp*real(counts(j),dp)+chi2+sqrt(delta))/ &
                    (2.0_dp*(chi2+nd)))
            end do
        case('sison','sison-glaz')
            out%message='Sison-Glaz requires at least seven categories'
            if (k<7) return
            target=1.0_dp-a
            nuc=sison_glaz_coverage(counts,n,1)
            if (nuc<0.0_dp) then
                out%status=2
                out%message='Sison-Glaz initial Edgeworth approximation failed'
                return
            end if
            do c=1,n
                nucp1=sison_glaz_coverage(counts,n,c+1)
                if (nucp1<0.0_dp) exit
                if (nuc<=target .and. target<nucp1) then
                    interp=(target-nuc)/(nucp1-nuc)
                    out%c=c
                    out%gamma=interp
                    do j=1,k
                        p=real(counts(j),dp)/nd
                        out%confint(j,1)=max(0.0_dp,p-real(c,dp)/nd)
                        out%confint(j,2)=min(1.0_dp,p+(real(c,dp)+2.0_dp*interp)/nd)
                    end do
                    out%status=0
                    out%message='OK'
                    return
                end if
                nuc=nucp1
            end do
            out%status=2
            out%message='Sison-Glaz could not bracket the requested coverage'
            return
        case default
            out%message='Unknown multinomial confidence-interval method'
            return
        end select
        out%status=0
        out%message='OK'
    end function multinomial_proportions_confint
end module statsmodels_proportion
