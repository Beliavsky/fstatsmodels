! SPDX-License-Identifier: MIT
! Frequency/case-weighted descriptive statistics and inference.
! Independently implemented against statsmodels.stats.weightstats (0.14.6).
module statsmodels_weightstats
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_positive_inf
    use statsmodels_power, only : f_distribution_sf, normal_ppf
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt_two=1.4142135623730950488016887242097_dp

    type, public :: weighted_stats_result
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: nobs=0.0_dp           !! Sum of case weights (frequency-weight convention)
        real(dp) :: mean=0.0_dp
        real(dp) :: variance=0.0_dp       !! With specified ddof (default zero)
        real(dp) :: std=0.0_dp
        real(dp) :: std_mean=0.0_dp       !! Uses sum_weights - 1 regardless of ddof
        real(dp) :: sumsquares=0.0_dp
    end type

    type, public :: weighted_test_result
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: statistic=0.0_dp
        real(dp) :: pvalue=1.0_dp
        real(dp) :: df=0.0_dp            !! Degrees of freedom for t test, zero for z test
        real(dp) :: difference=0.0_dp   !! Mean, or first minus second mean
        real(dp) :: stderr=0.0_dp
    end type

    type, public :: weighted_interval_result
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: lower=0.0_dp
        real(dp) :: upper=0.0_dp
    end type

    type, public :: weighted_tost_result
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: pvalue=1.0_dp        !! Maximum of the two one-sided p-values
        real(dp) :: statistic_low=0.0_dp
        real(dp) :: statistic_upp=0.0_dp
        real(dp) :: pvalue_low=1.0_dp
        real(dp) :: pvalue_upp=1.0_dp
        real(dp) :: df=0.0_dp
    end type

    type, public :: weighted_cov_result
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: nobs=0.0_dp
        real(dp), allocatable :: means(:)
        real(dp), allocatable :: variances(:)
        real(dp), allocatable :: covariance(:,:)
        real(dp), allocatable :: correlation(:,:)
    end type

    type, public :: weighted_quantile_result
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp), allocatable :: quantiles(:)
    end type

    public :: descrstatsw, descrstatsw_matrix, weighted_quantile
    public :: weighted_mean_test, weighted_mean_interval, weighted_mean_tost
    public :: weighted_compare, weighted_compare_interval, weighted_compare_tost
    public :: weighted_paired_tost
    public :: ztest, zconfint, ztost
    interface ztest
        module procedure ztest_vector, ztest_matrix
    end interface
    interface zconfint
        module procedure zconfint_vector, zconfint_matrix
    end interface
    interface ztost
        module procedure ztost_vector, ztost_matrix
    end interface
contains

    pure integer function alt_code(alternative) result(k)
        character(len=*), intent(in), optional :: alternative !! two-sided, larger, smaller
        k=0
        if (.not.present(alternative)) return
        select case(trim(adjustl(alternative)))
        case('two-sided','2-sided','2s')
            k=0
        case('larger','l')
            k=1
        case('smaller','s')
            k=-1
        case default
            k=99
        end select
    end function

    pure logical function valid_weights(x,weights) result(ok)
        real(dp), intent(in) :: x(:)     !! Observations, finite
        real(dp), intent(in) :: weights(:) !! Frequency weights, nonnegative and positive total
        ok=.false.
        if (size(x)==0 .or. size(x)/=size(weights)) return
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(weights))) return
        if (any(weights<0.0_dp)) return
        if (sum(weights)<=0.0_dp) return
        ok=.true.
    end function

    pure function descrstatsw(data,weights,ddof) result(res)
        !! Weighted mean and moments, matching DescrStatsW frequency-weight convention.
        real(dp), intent(in) :: data(:)          !! Observations
        real(dp), intent(in), optional :: weights(:) !! Nonnegative case weights, default 1
        real(dp), intent(in), optional :: ddof    !! Degrees of freedom removed, default 0
        type(weighted_stats_result) :: res
        real(dp), allocatable :: w(:)
        real(dp) :: correction
        w=1.0_dp+0.0_dp*data
        if (present(weights)) then
            if (size(weights)/=size(data)) then
                res%message='Data and weights lengths differ'
                return
            end if
            w=weights
        end if
        if (.not.valid_weights(data,w)) then
            res%message='Invalid observations or case weights'
            return
        end if
        correction=0.0_dp
        if (present(ddof)) correction=ddof
        res%nobs=sum(w)
        if (.not.ieee_is_finite(correction) .or. correction<0.0_dp .or. &
            res%nobs<=max(1.0_dp,correction)) then
            res%message='Sum of weights must exceed max(1,ddof)'
            return
        end if
        res%mean=sum(w*data)/res%nobs
        res%sumsquares=sum(w*(data-res%mean)**2)
        res%variance=res%sumsquares/(res%nobs-correction)
        res%std=sqrt(res%variance)
        res%std_mean=sqrt(res%sumsquares/(res%nobs*(res%nobs-1.0_dp)))
        if (.not.ieee_is_finite(res%std)) then
            res%message='Nonfinite weighted variance'
            return
        end if
        res%status=0
        res%message='OK'
    end function

    pure function descrstatsw_matrix(data,weights,ddof) result(res)
        !! Covariance and correlation for observations in rows, variables in columns.
        real(dp), intent(in) :: data(:,:)          !! n observations by p variables
        real(dp), intent(in), optional :: weights(:) !! n common case weights
        real(dp), intent(in), optional :: ddof    !! Denominator correction, default zero
        type(weighted_cov_result) :: res
        real(dp), allocatable :: w(:)
        real(dp) :: correction,den
        integer :: n,p,i,j
        n=size(data,1); p=size(data,2)
        if (n<1 .or. p<1) then
            res%message='Expected nonempty data matrix'
            return
        end if
        allocate(w(n))
        w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=n) then
                res%message='Weights length differs from number of rows'
                return
            end if
            w=weights
        end if
        if (.not.valid_weights(data(:,1),w) .or. .not.all(ieee_is_finite(data))) then
            res%message='Invalid matrix or case weights'
            return
        end if
        correction=0.0_dp
        if (present(ddof)) correction=ddof
        res%nobs=sum(w)
        if (.not.ieee_is_finite(correction) .or. correction<0.0_dp .or. &
            res%nobs<=max(correction,1.0_dp)) then
            res%message='Invalid degrees-of-freedom correction'
            return
        end if
        den=res%nobs-correction
        allocate(res%means(p),res%variances(p),res%covariance(p,p),res%correlation(p,p))
        do j=1,p
            res%means(j)=sum(w*data(:,j))/res%nobs
        end do
        do i=1,p
            do j=1,i
                res%covariance(i,j)=sum(w*(data(:,i)-res%means(i))*(data(:,j)-res%means(j)))/den
                res%covariance(j,i)=res%covariance(i,j)
            end do
        end do
        do i=1,p
            res%variances(i)=res%covariance(i,i)
        end do
        if (any(res%variances<=0.0_dp)) then
            res%message='At least one variable has zero weighted variance'
            return
        end if
        do i=1,p
            do j=1,p
                res%correlation(i,j)=res%covariance(i,j)/sqrt(res%variances(i)*res%variances(j))
            end do
        end do
        res%status=0
        res%message='OK'
    end function

    pure function weighted_quantile(data,weights,probs) result(res)
        !! SAS/statsmodels weighted quantiles: midpoint at exact cumulative boundaries.
        real(dp), intent(in) :: data(:)           !! Observations
        real(dp), intent(in) :: weights(:)        !! Nonnegative case weights
        real(dp), intent(in) :: probs(:)          !! Quantile probabilities in [0,1]
        type(weighted_quantile_result) :: res
        real(dp), allocatable :: x(:),w(:),v(:),mass(:),cum(:)
        real(dp) :: tx,tw,target,tot
        integer :: i,j,k,n,m,q
        if (.not.valid_weights(data,weights) .or. .not.all(ieee_is_finite(probs))) then
            res%message='Invalid data, weights, or quantile probabilities'
            return
        end if
        if (any(probs<0.0_dp) .or. any(probs>1.0_dp)) then
            res%message='Quantile probabilities must be between 0 and 1'
            return
        end if
        n=size(data); allocate(x(n),w(n),v(n),mass(n),cum(n))
        x=data; w=weights
        ! Stable insertion sorting, followed by coalescing identical observations.
        do i=2,n
            tx=x(i); tw=w(i); j=i-1
            do while(j>=1)
                if (x(j)<=tx) exit
                x(j+1)=x(j); w(j+1)=w(j)
                j=j-1
            end do
            x(j+1)=tx; w(j+1)=tw
        end do
        m=0
        do i=1,n
            if (m>0) then
                if (x(i)==v(m)) then
                    mass(m)=mass(m)+w(i)
                    cycle
                end if
            end if
            m=m+1; v(m)=x(i); mass(m)=w(i)
        end do
        cum(1)=mass(1)
        do i=2,m
            cum(i)=cum(i-1)+mass(i)
        end do
        tot=cum(m)
        allocate(res%quantiles(size(probs)))
        do q=1,size(probs)
            target=probs(q)*tot
            k=m
            do i=1,m
                if (cum(i)>=target) then
                    k=i
                    exit
                end if
            end do
            res%quantiles(q)=v(k)
            if (k<m .and. abs(target-cum(k))<1.0e-10_dp) then
                res%quantiles(q)=0.5_dp*(v(k)+v(k+1))
            end if
        end do
        res%status=0
        res%message='OK'
    end function

    pure real(dp) function student_sf(x,df) result(p)
        real(dp), intent(in) :: x  !! Student t variate
        real(dp), intent(in) :: df !! Degrees of freedom > 0
        real(dp) :: tail
        tail=0.5_dp*f_distribution_sf(x*x,1.0_dp,df)
        if (x>=0.0_dp) then
            p=tail
        else
            p=1.0_dp-tail
        end if
    end function

    pure real(dp) function student_critical(p,df) result(x)
        !! Upper normal/t critical ppf implemented via monotone bracketing.
        real(dp), intent(in) :: p  !! CDF probability in (0,1)
        real(dp), intent(in) :: df !! Degrees of freedom >0
        real(dp) :: lo,hi,q,mid
        integer :: k
        if (p==0.5_dp) then
            x=0.0_dp
            return
        end if
        q=min(p,1.0_dp-p)
        lo=0.0_dp; hi=1.0_dp
        do k=1,300
            if (student_sf(hi,df)<=q) exit
            hi=hi*2.0_dp
        end do
        do k=1,80
            mid=0.5_dp*(lo+hi)
            if (student_sf(mid,df)>q) then
                lo=mid
            else
                hi=mid
            end if
        end do
        x=0.5_dp*(lo+hi)
        if (p<0.5_dp) x=-x
    end function

    pure real(dp) function significance(stat,df,alt,is_t) result(p)
        real(dp), intent(in) :: stat,df !! Test statistic and degrees of freedom
        integer, intent(in) :: alt     !! -1: smaller, 0: two-sided, 1: larger
        logical, intent(in) :: is_t    !! Student t or standard normal
        p=0.0_dp
        if (is_t) then
            select case(alt)
            case(0)
                p=f_distribution_sf(stat*stat,1.0_dp,df)
            case(1)
                p=student_sf(stat,df)
            case(-1)
                p=student_sf(-stat,df)
            end select
        else
            select case(alt)
            case(0)
                p=erfc(abs(stat)/sqrt_two)
            case(1)
                p=0.5_dp*erfc(stat/sqrt_two)
            case(-1)
                p=0.5_dp*erfc(-stat/sqrt_two)
            end select
        end if
    end function

    pure function weighted_mean_test(data,weights,value,alternative,use_t) result(res)
        !! DescrStatsW.ttest_mean / ztest_mean.
        real(dp), intent(in) :: data(:)           !! Case observations
        real(dp), intent(in), optional :: weights(:) !! Case weights, default one
        real(dp), intent(in), optional :: value   !! Null mean, default zero
        character(len=*), intent(in), optional :: alternative !! two-sided, larger, smaller
        logical, intent(in), optional :: use_t    !! T distribution (default true), else z
        type(weighted_test_result) :: res
        type(weighted_stats_result) :: d
        integer :: alt
        real(dp) :: val
        logical :: is_t
        alt=alt_code(alternative)
        if (alt==99) then
            res%message='Unknown alternative'
            return
        end if
        val=0.0_dp
        if (present(value)) val=value
        is_t=.true.
        if (present(use_t)) is_t=use_t
        d=descrstatsw(data,weights)
        if (d%status/=0) then
            res%message=d%message
            return
        end if
        if (.not.ieee_is_finite(val) .or. d%std_mean<=0.0_dp) then
            res%message='Null value must be finite and standard error positive'
            return
        end if
        res%difference=d%mean
        res%stderr=d%std_mean
        res%statistic=(d%mean-val)/d%std_mean
        res%df=d%nobs-1.0_dp
        if (.not.is_t) res%df=0.0_dp
        res%pvalue=significance(res%statistic,d%nobs-1.0_dp,alt,is_t)
        res%status=0; res%message='OK'
    end function

    pure function make_interval(mu,se,df,alpha,alternative,use_t) result(res)
        real(dp), intent(in) :: mu,se,df,alpha !! Mean, SE, df, significance level
        character(len=*), intent(in), optional :: alternative !! Alternative
        logical, intent(in) :: use_t             !! t or z inference
        type(weighted_interval_result) :: res
        integer :: alt
        real(dp) :: q
        alt=alt_code(alternative)
        if (alt==99 .or. .not.ieee_is_finite(alpha) .or. alpha<=0.0_dp .or. alpha>=1.0_dp) then
            res%message='Invalid alternative or alpha'
            return
        end if
        if (.not.ieee_is_finite(mu) .or. .not.ieee_is_finite(se) .or. se<=0.0_dp) then
            res%message='Invalid mean or standard error'
            return
        end if
        q=1.0_dp-alpha
        if (alt==0) q=1.0_dp-alpha/2.0_dp
        if (q<=0.0_dp .or. q>=1.0_dp) then
            res%message='Alpha too small for double-precision quantiles'
            return
        end if
        if (use_t) then
            if (df<=0.0_dp) then
                res%message='Nonpositive degrees of freedom'
                return
            end if
            q=student_critical(q,df)
        else
            q=normal_ppf(q)
        end if
        select case(alt)
        case(0)
            res%lower=mu-q*se; res%upper=mu+q*se
        case(1)
            res%lower=mu-q*se
            res%upper=ieee_value(0.0_dp,ieee_positive_inf)
        case(-1)
            res%lower=-ieee_value(0.0_dp,ieee_positive_inf)
            res%upper=mu+q*se
        end select
        res%status=0; res%message='OK'
    end function

    pure function weighted_mean_interval(data,weights,alpha,alternative,use_t) result(res)
        !! DescrStatsW.tconfint_mean / zconfint_mean.
        real(dp), intent(in) :: data(:) !! Observations
        real(dp), intent(in), optional :: weights(:) !! Optional nonnegative case weights
        real(dp), intent(in), optional :: alpha !! Significance level, default 0.05
        character(len=*), intent(in), optional :: alternative !! Alternative hypothesis
        logical, intent(in), optional :: use_t !! True for t (default), false for z
        type(weighted_interval_result) :: res
        type(weighted_stats_result) :: d
        real(dp) :: sig
        logical :: is_t
        sig=0.05_dp
        if (present(alpha)) sig=alpha
        is_t=.true.
        if (present(use_t)) is_t=use_t
        d=descrstatsw(data,weights)
        if (d%status/=0) then
            res%message=d%message
            return
        end if
        res=make_interval(d%mean,d%std_mean,d%nobs-1.0_dp,sig,alternative,is_t)
    end function

    pure function weighted_compare(data1,data2,weights1,weights2,alternative,usevar,value,use_t) result(res)
        !! CompareMeans.ttest_ind / ztest_ind (pooled and unequal variance).
        real(dp), intent(in) :: data1(:)          !! First sample
        real(dp), intent(in) :: data2(:)          !! Second independent sample
        real(dp), intent(in), optional :: weights1(:) !! First frequency weights
        real(dp), intent(in), optional :: weights2(:) !! Second frequency weights
        character(len=*), intent(in), optional :: alternative !! two-sided, larger, smaller
        character(len=*), intent(in), optional :: usevar !! 'pooled' default, or 'unequal'
        real(dp), intent(in), optional :: value   !! Hypothesized difference, default zero
        logical, intent(in), optional :: use_t    !! t (default) versus z
        type(weighted_test_result) :: res
        type(weighted_stats_result) :: d1,d2
        real(dp) :: sem1,sem2,summ,df,val,pooled
        character(len=12) :: variance_method
        integer :: alt
        logical :: is_t
        alt=alt_code(alternative)
        if (alt==99) then
            res%message='Unknown alternative'
            return
        end if
        variance_method='pooled'
        if (present(usevar)) variance_method=usevar
        if (variance_method/='pooled' .and. variance_method/='unequal') then
            res%message='usevar must be pooled or unequal'
            return
        end if
        val=0.0_dp
        if (present(value)) val=value
        is_t=.true.
        if (present(use_t)) is_t=use_t
        d1=descrstatsw(data1,weights1); d2=descrstatsw(data2,weights2)
        if (d1%status/=0 .or. d2%status/=0) then
            res%message='Invalid first or second weighted sample'
            return
        end if
        if (.not.ieee_is_finite(val)) then
            res%message='Hypothesized difference must be finite'
            return
        end if
        if (variance_method=='pooled') then
            pooled=(d1%sumsquares+d2%sumsquares)/(d1%nobs+d2%nobs-2.0_dp)
            res%stderr=sqrt(pooled*(1.0_dp/d1%nobs+1.0_dp/d2%nobs))
            df=d1%nobs+d2%nobs-2.0_dp
        else
            ! statsmodels 0.14.6 computes separate variance SE using _var and (nobs-1)
            sem1=d1%sumsquares/(d1%nobs*(d1%nobs-1.0_dp))
            sem2=d2%sumsquares/(d2%nobs*(d2%nobs-1.0_dp))
            summ=sem1+sem2
            if (summ<=0.0_dp) then
                res%message='Zero variance in both samples'
                return
            end if
            res%stderr=sqrt(summ)
            df=summ*summ/(sem1*sem1/(d1%nobs-1.0_dp)+sem2*sem2/(d2%nobs-1.0_dp))
        end if
        if (.not.ieee_is_finite(res%stderr) .or. res%stderr<=0.0_dp) then
            res%message='Zero or nonfinite standard error'
            return
        end if
        res%difference=d1%mean-d2%mean
        res%statistic=(res%difference-val)/res%stderr
        res%df=df
        if (.not.is_t) res%df=0.0_dp
        res%pvalue=significance(res%statistic,df,alt,is_t)
        res%status=0; res%message='OK'
    end function

    pure function weighted_compare_interval(data1,data2,weights1,weights2,alpha,alternative,usevar,use_t) result(res)
        !! CompareMeans.tconfint_diff / zconfint_diff.
        real(dp), intent(in) :: data1(:)     !! First sample
        real(dp), intent(in) :: data2(:)     !! Second sample
        real(dp), intent(in), optional :: weights1(:) !! First weights
        real(dp), intent(in), optional :: weights2(:) !! Second weights
        real(dp), intent(in), optional :: alpha !! Significance level
        character(len=*), intent(in), optional :: alternative !! Hypothesis alternative
        character(len=*), intent(in), optional :: usevar !! pooled, unequal
        logical, intent(in), optional :: use_t !! t or z
        type(weighted_interval_result) :: res
        type(weighted_test_result) :: t
        real(dp) :: sig
        logical :: is_t
        sig=0.05_dp
        if (present(alpha)) sig=alpha
        is_t=.true.
        if (present(use_t)) is_t=use_t
        t=weighted_compare(data1,data2,weights1,weights2,usevar=usevar,use_t=is_t)
        if (t%status/=0) then
            res%message=t%message
            return
        end if
        res=make_interval(t%difference,t%stderr,t%df,sig,alternative,is_t)
    end function

    pure function weighted_mean_tost(data,low,upp,weights,use_t) result(res)
        !! DescrStatsW.ttost_mean / ztost_mean.
        real(dp), intent(in) :: data(:)     !! Observations
        real(dp), intent(in) :: low         !! Lower equivalence bound
        real(dp), intent(in) :: upp         !! Upper equivalence bound
        real(dp), intent(in), optional :: weights(:) !! Case weights
        logical, intent(in), optional :: use_t !! t (default) or z
        type(weighted_tost_result) :: res
        type(weighted_test_result) :: a,b
        if (.not.ieee_is_finite(low) .or. .not.ieee_is_finite(upp) .or. low>=upp) then
            res%message='Expected finite equivalence bounds low < upp'
            return
        end if
        a=weighted_mean_test(data,weights,low,'larger',use_t)
        b=weighted_mean_test(data,weights,upp,'smaller',use_t)
        if (a%status/=0 .or. b%status/=0) then
            res%message='Invalid weighted sample or TOST calculation'
            return
        end if
        res%statistic_low=a%statistic; res%statistic_upp=b%statistic
        res%pvalue_low=a%pvalue; res%pvalue_upp=b%pvalue
        res%pvalue=max(a%pvalue,b%pvalue)
        res%df=a%df
        res%status=0; res%message='OK'
    end function

    pure function weighted_compare_tost(data1,data2,low,upp,weights1,weights2,usevar,use_t) result(res)
        !! CompareMeans.ttost_ind / ztost_ind.
        real(dp), intent(in) :: data1(:)   !! First independent sample
        real(dp), intent(in) :: data2(:)   !! Second independent sample
        real(dp), intent(in) :: low        !! Lower equivalence margin
        real(dp), intent(in) :: upp        !! Upper equivalence margin
        real(dp), intent(in), optional :: weights1(:) !! First sample weights
        real(dp), intent(in), optional :: weights2(:) !! Second sample weights
        character(len=*), intent(in), optional :: usevar !! pooled or unequal
        logical, intent(in), optional :: use_t !! t default; else z
        type(weighted_tost_result) :: res
        type(weighted_test_result) :: a,b
        if (.not.ieee_is_finite(low) .or. .not.ieee_is_finite(upp) .or. low>=upp) then
            res%message='Expected finite equivalence bounds low < upp'
            return
        end if
        a=weighted_compare(data1,data2,weights1,weights2,'larger',usevar,low,use_t)
        b=weighted_compare(data1,data2,weights1,weights2,'smaller',usevar,upp,use_t)
        if (a%status/=0 .or. b%status/=0) then
            res%message='Invalid independent samples or TOST calculation'
            return
        end if
        res%statistic_low=a%statistic; res%statistic_upp=b%statistic
        res%pvalue_low=a%pvalue; res%pvalue_upp=b%pvalue
        res%pvalue=max(a%pvalue,b%pvalue)
        res%df=a%df
        res%status=0; res%message='OK'
    end function

    pure function weighted_paired_tost(data1,data2,low,upp,weights) result(res)
        !! statsmodels.ttost_paired: test paired differences with common case weights.
        real(dp), intent(in) :: data1(:) !! First paired observations
        real(dp), intent(in) :: data2(:) !! Second paired observations
        real(dp), intent(in) :: low      !! Lower equivalence margin
        real(dp), intent(in) :: upp      !! Upper equivalence margin
        real(dp), intent(in), optional :: weights(:) !! Weights shared by matched pairs
        type(weighted_tost_result) :: res
        if (size(data1)/=size(data2)) then
            res%message='Paired samples have different lengths'
            return
        end if
        res=weighted_mean_tost(data1-data2,low,upp,weights)
    end function
    pure function ztest_vector(x1,x2,value,alternative,usevar,ddof) result(res)
        !! Standalone statsmodels ztest with arbitrary variance correction ddof.
        real(dp), intent(in) :: x1(:)
        real(dp), intent(in), optional :: x2(:)
        real(dp), intent(in), optional :: value
        character(len=*), intent(in), optional :: alternative
        character(len=*), intent(in), optional :: usevar
        real(dp), intent(in), optional :: ddof
        type(weighted_test_result) :: res
        real(dp) :: a, b, n1, n2, d, scale, m1, m2, v1, v2, se, val
        real(dp), allocatable :: y(:)
        integer :: alt
        character(len=16) :: mode
        alt=alt_code(alternative)
        if (alt==99) then
            res%message='Unknown alternative'; return
        end if
        d=1.0_dp; val=0.0_dp; mode='pooled'
        if (present(ddof)) d=ddof
        if (present(value)) val=value
        if (present(usevar)) mode=usevar
        if (mode/='pooled' .and. mode/='unequal') then
            res%message='Unknown variance method'; return
        end if
        if (.not.all(ieee_is_finite([d,val]))) return
        if (size(x1)==0 .or. .not.all(ieee_is_finite(x1))) return
        scale=maxval(abs(x1)); n1=real(size(x1),dp)
        n2=0.0_dp
        if (present(x2)) then
            if (size(x2)==0 .or. .not.all(ieee_is_finite(x2))) return
            scale=max(scale,maxval(abs(x2))); n2=real(size(x2),dp)
        end if
        if (scale<=0.0_dp) then
            res%message='Zero variance'; return
        end if
        y=x1/scale; m1=sum(y)/n1; v1=sum((y-m1)**2)
        m2=0.0_dp; v2=0.0_dp
        if (present(x2)) then
            y=x2/scale; m2=sum(y)/n2; v2=sum((y-m2)**2)
            if (mode=='pooled') then
                a=n1+n2-2.0_dp*d
                if (a<=0.0_dp) return
                se=sqrt((v1+v2)/a)*sqrt(1.0_dp/n1+1.0_dp/n2)
            else
                a=n1-d; b=n2-d
                if (min(a,b)<=0.0_dp) return
                se=sqrt(v1/n1/a+v2/n2/b)
            end if
        else
            a=n1-d
            if (a<=0.0_dp) return
            se=sqrt(v1/n1/a)
        end if
        res%stderr=se*scale
        res%difference=(m1-m2)*scale
        if (.not.all(ieee_is_finite([res%stderr,res%difference])) .or. res%stderr<=0.0_dp) then
            res%message='Zero or nonfinite standard error or difference'; return
        end if
        res%statistic=(res%difference-val)/res%stderr
        if (.not.ieee_is_finite(res%statistic)) then
            ! Avoid overflow in the unscaled numerator if the statistic is representable.
            res%statistic=((m1-m2)-val/scale)/se
        end if
        if (.not.ieee_is_finite(res%statistic)) return
        res%pvalue=significance(res%statistic,0.0_dp,alt,.false.)
        res%status=0; res%message='OK'
    end function ztest_vector

    pure function zconfint_vector(x1,x2,value,alpha,alternative,usevar,ddof) result(res)
        !! Upstream standalone zconfint supports pooled variance only.
        real(dp), intent(in) :: x1(:)
        real(dp), intent(in), optional :: x2(:)
        real(dp), intent(in), optional :: value
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: alternative
        character(len=*), intent(in), optional :: usevar
        real(dp), intent(in), optional :: ddof
        type(weighted_interval_result) :: res
        type(weighted_test_result) :: t
        real(dp) :: a, val, q, mu
        integer :: alt
        if (present(usevar)) then
            if (usevar/='pooled') then
                res%message='Standalone zconfint supports pooled variance only'; return
            end if
        end if
        a=0.05_dp; val=0.0_dp
        if (present(alpha)) a=alpha
        if (present(value)) val=value
        t=ztest_vector(x1,x2,usevar='pooled',ddof=ddof)
        if (t%status/=0) then
            res%message=t%message; return
        end if
        alt=alt_code(alternative)
        mu=t%difference-val
        if (alt==99 .or. .not.all(ieee_is_finite([a,mu]))) return
        if (a<=0.0_dp .or. a>=1.0_dp) return
        ! Lower-tail inversion avoids cancellation for small alpha.
        q=a
        if (alt==0) q=a*0.5_dp
        if (q==0.0_dp) return
        q=-normal_ppf(q)
        if (.not.ieee_is_finite(q)) return
        select case(alt)
        case(0)
            res%lower=mu-q*t%stderr; res%upper=mu+q*t%stderr
        case(1)
            res%lower=mu-q*t%stderr; res%upper=ieee_value(0.0_dp,ieee_positive_inf)
        case(-1)
            res%lower=-ieee_value(0.0_dp,ieee_positive_inf); res%upper=mu+q*t%stderr
        end select
        res%status=0; res%message='OK'
    end function zconfint_vector

    pure function ztost_vector(x1,low,upp,x2,usevar,ddof) result(res)
        real(dp), intent(in) :: x1(:)
        real(dp), intent(in) :: low
        real(dp), intent(in) :: upp
        real(dp), intent(in), optional :: x2(:)
        character(len=*), intent(in), optional :: usevar
        real(dp), intent(in), optional :: ddof
        type(weighted_tost_result) :: res
        type(weighted_test_result) :: a,b
        if (.not.all(ieee_is_finite([low,upp])) .or. low>=upp) then
            res%message='Expected finite equivalence bounds low < upp'; return
        end if
        a=ztest_vector(x1,x2,low,'larger',usevar,ddof)
        b=ztest_vector(x1,x2,upp,'smaller',usevar,ddof)
        if (a%status/=0 .or. b%status/=0) then
            res%message='Invalid sample or TOST calculation'; return
        end if
        res%statistic_low=a%statistic; res%statistic_upp=b%statistic
        res%pvalue_low=a%pvalue; res%pvalue_upp=b%pvalue
        res%pvalue=max(a%pvalue,b%pvalue)
        res%status=0; res%message='OK'
    end function ztost_vector

    pure function ztest_matrix(x1,x2,value,alternative,usevar,ddof) result(res)
        real(dp), intent(in) :: x1(:,:)
        real(dp), intent(in), optional :: x2(:,:)
        real(dp), intent(in), optional :: value
        character(len=*), intent(in), optional :: alternative
        character(len=*), intent(in), optional :: usevar
        real(dp), intent(in), optional :: ddof
        type(weighted_test_result), allocatable :: res(:)
        integer :: n, i, i1, i2
        n=size(x1,2)
        allocate(res(0))
        if (n==0) return
        if (present(x2)) then
            if (size(x2,2)==0) return
            n=max(n,size(x2,2))
            if (size(x1,2)/=1 .and. size(x1,2)/=n) return
            if (size(x2,2)/=1 .and. size(x2,2)/=n) return
        end if
        deallocate(res); allocate(res(n))
        do i=1,n
            i1=min(i,size(x1,2))
            if (present(x2)) then
                i2=min(i,size(x2,2))
                res(i)=ztest_vector(x1(:,i1),x2=x2(:,i2),value=value,alternative=alternative,&
                    usevar=usevar,ddof=ddof)
            else
                res(i)=ztest_vector(x1(:,i1),value=value,alternative=alternative,usevar=usevar,ddof=ddof)
            end if
        end do
    end function ztest_matrix

    pure function zconfint_matrix(x1,x2,value,alpha,alternative,usevar,ddof) result(res)
        real(dp), intent(in) :: x1(:,:)
        real(dp), intent(in), optional :: x2(:,:)
        real(dp), intent(in), optional :: value
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: alternative
        character(len=*), intent(in), optional :: usevar
        real(dp), intent(in), optional :: ddof
        type(weighted_interval_result), allocatable :: res(:)
        integer :: n, i, i1, i2
        n=size(x1,2)
        allocate(res(0))
        if (n==0) return
        if (present(x2)) then
            if (size(x2,2)==0) return
            n=max(n,size(x2,2))
            if (size(x1,2)/=1 .and. size(x1,2)/=n) return
            if (size(x2,2)/=1 .and. size(x2,2)/=n) return
        end if
        deallocate(res); allocate(res(n))
        do i=1,n
            i1=min(i,size(x1,2))
            if (present(x2)) then
                i2=min(i,size(x2,2))
                res(i)=zconfint_vector(x1(:,i1),x2=x2(:,i2),value=value,alpha=alpha,alternative=alternative,&
                    usevar=usevar,ddof=ddof)
            else
                res(i)=zconfint_vector(x1(:,i1),value=value,alpha=alpha,alternative=alternative,usevar=usevar,ddof=ddof)
            end if
        end do
    end function zconfint_matrix

    pure function ztost_matrix(x1,low,upp,x2,usevar,ddof) result(res)
        real(dp), intent(in) :: x1(:,:)
        real(dp), intent(in), optional :: x2(:,:)
        real(dp), intent(in) :: low
        real(dp), intent(in) :: upp
        character(len=*), intent(in), optional :: usevar
        real(dp), intent(in), optional :: ddof
        type(weighted_tost_result), allocatable :: res(:)
        integer :: n, i, i1, i2
        n=size(x1,2)
        allocate(res(0))
        if (n==0) return
        if (present(x2)) then
            if (size(x2,2)==0) return
            n=max(n,size(x2,2))
            if (size(x1,2)/=1 .and. size(x1,2)/=n) return
            if (size(x2,2)/=1 .and. size(x2,2)/=n) return
        end if
        deallocate(res); allocate(res(n))
        do i=1,n
            i1=min(i,size(x1,2))
            if (present(x2)) then
                i2=min(i,size(x2,2))
                res(i)=ztost_vector(x1(:,i1),x2=x2(:,i2),low=low,upp=upp,&
                    usevar=usevar,ddof=ddof)
            else
                res(i)=ztost_vector(x1(:,i1),low=low,upp=upp,usevar=usevar,ddof=ddof)
            end if
        end do
    end function ztost_matrix

end module statsmodels_weightstats
