! SPDX-License-Identifier: MIT
! Fortran 2008 subset of statsmodels.stats.proportion (statsmodels 0.14.6).
! Each returned result has a status; nonzero means the reported statistics
! are invalid. Counts and denominators are explicitly validated.
module statsmodels_proportion
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use scifort_incomplete_beta, only : incomplete_beta_xy, log_beta_kernel
    use scifort_math, only : log1p_safe, expm1_safe, negative_infinity, positive_infinity
    use scifort_incomplete_gamma, only : gammaincc
    use statsmodels_multitest, only : multitest_results, multipletests
    use scifort_normal, only : accurate_normal_isf => normal_isf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt2 = 1.414213562373095048801688724209698_dp
    real(dp), parameter :: tiny_prob = 1.0e-14_dp
    integer, parameter :: max_binomial_power_n = 100000000
    ! SciPy binomtest includes probabilities within a relative 1e-7 of the observed mass.
    real(dp), parameter :: binom_log_tie = 9.99999950000003333333e-8_dp

    type, public :: proportion_chisquare_result
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: statistic = 0.0_dp
        real(dp) :: pvalue = 1.0_dp
        integer :: df = 0
        logical :: pooled = .true.
        logical :: small_expected = .false.
        real(dp), allocatable :: table(:,:)    !! Observed success/failure columns.
        real(dp), allocatable :: expected(:,:) !! Expected success/failure columns.
    end type proportion_chisquare_result

    type, public :: proportion_pairwise_result
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        integer :: ngroups = 0
        integer :: control = 0                !! 0 for all pairs, otherwise 1-based control index.
        integer :: maxiter = 1                !! Two-stage FDR iteration limit.
        character(len=32) :: method = 'hs'
        character(len=16) :: alternative = 'two-sided'
        real(dp) :: alpha = 0.05_dp
        integer, allocatable :: pairs(:,:)    !! (ncomparisons,2), 1-based group indices.
        real(dp), allocatable :: difference(:) !! Proportion of second group minus first.
        real(dp), allocatable :: statistic(:)  !! Pearson chi-square, one degree of freedom.
        real(dp), allocatable :: pvalues_raw(:), pvalues_corrected(:)
        logical, allocatable :: reject(:), informative(:), small_expected(:)
    contains
        procedure :: adjust => proportion_pairwise_adjust
    end type proportion_pairwise_result

    interface proportions_chisquare
        module procedure proportions_chisquare_scalar
        module procedure proportions_chisquare_common
        module procedure proportions_chisquare_vector
    end interface proportions_chisquare
    public :: proportions_chisquare, proportions_chisquare_allpairs, proportions_chisquare_pairscontrol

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

    type, public :: binomial_rejection_result
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        integer :: lower = -1
        integer :: upper = 0
        logical :: outside = .false. !! True: reject count <= lower or >= upper; otherwise inside inclusive interval.
        logical :: empty = .true.
    end type binomial_rejection_result

    type, public :: binomial_power_result
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: power = 0.0_dp
        integer :: lower = -1 !! Count limits, only defined when discrete is true.
        integer :: upper = -1
        real(dp) :: k_low = 0.0_dp !! Critical limit, counts for binom and proportions for norm.
        real(dp) :: k_upp = 0.0_dp
        real(dp) :: z_low = 0.0_dp
        real(dp) :: z_upp = 0.0_dp
        logical :: empty = .true.
        logical :: discrete = .true.
        character(len=8) :: dist = 'binom'
    end type binomial_power_result

    public :: binom_test_reject_interval, binom_tost_reject_interval, power_binom_tost, power_ztost_prop

    public :: proportion_confint, proportion_ztest, proportions_ztest, proportions_ztost
    public :: proportion_ztost, binom_test, binom_tost, proportion_effectsize
    public :: samplesize_confint_proportion
    public :: test_proportions_2indep, confint_proportions_2indep, tost_proportions_2indep
    public :: confint_proportions_paired

    interface confint_proportions_paired
        module procedure confint_proportions_paired_int
        module procedure confint_proportions_paired_int64
        module procedure confint_proportions_paired_real
    end interface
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
    function proportions_chisquare_scalar(count,nobs,value) result(res)
        integer, intent(in) :: count
        integer, intent(in) :: nobs
        real(dp), intent(in), optional :: value
        type(proportion_chisquare_result) :: res
        res=proportions_chisquare_common([count],[nobs],value)
    end function proportions_chisquare_scalar

    function proportions_chisquare_common(count,nobs,value) result(res)
        integer, intent(in) :: count(:)
        integer, intent(in) :: nobs(:)
        real(dp), intent(in), optional :: value
        type(proportion_chisquare_result) :: res
        if (present(value)) then
            res=proportion_chisquare_core(count,nobs,spread(value,1,size(count)))
        else
            res=proportion_chisquare_core(count,nobs)
        end if
    end function proportions_chisquare_common

    function proportions_chisquare_vector(count,nobs,value) result(res)
        integer, intent(in) :: count(:)
        integer, intent(in) :: nobs(:)
        real(dp), intent(in) :: value(:)
        type(proportion_chisquare_result) :: res
        res=proportion_chisquare_core(count,nobs,value)
    end function proportions_chisquare_vector

    function proportion_chisquare_core(count,nobs,value) result(res)
        integer, intent(in) :: count(:)
        integer, intent(in) :: nobs(:)
        real(dp), intent(in), optional :: value(:)
        type(proportion_chisquare_result) :: res
        integer :: k,i,astat
        integer(int64) :: total,success,failure
        real(dp) :: p,q,ni,d,z,term
        k=size(count)
        res%pooled=.not.present(value)
        if (k<1 .or. size(nobs)/=k) then
            res%message='count and nobs must have the same nonzero size'
            return
        end if
        if (any(nobs<=0) .or. any(count<0) .or. any(count>nobs)) then
            res%message='Require 0 <= count <= nobs and nobs > 0'
            return
        end if
        if (present(value)) then
            if (size(value)/=k) then
                res%message='value must contain one probability per group'
                return
            end if
            if (.not.all(ieee_is_finite(value))) then
                res%message='value must be finite'
                return
            end if
            if (any(value<0.0_dp) .or. any(value>1.0_dp)) then
                res%message='value must be in [0,1]'
                return
            end if
        else if (k<2) then
            res%message='A single sample requires a specified null proportion'
            return
        end if
        allocate(res%table(k,2),res%expected(k,2),stat=astat)
        if (astat/=0) then
            res%message='Unable to allocate contingency tables'
            return
        end if
        res%table(:,1)=real(count,dp)
        res%table(:,2)=real(nobs-count,dp)
        total=sum(int(nobs,int64))
        success=sum(int(count,int64))
        failure=total-success
        p=real(success,dp)/real(total,dp)
        q=real(failure,dp)/real(total,dp)
        if (.not.present(value)) then
            if (success>0 .and. failure>0) res%df=k-1
        end if
        do i=1,k
            ni=real(nobs(i),dp)
            if (present(value)) then
                p=value(i)
                q=1.0_dp-p
            end if
            res%expected(i,:)=[ni*p,ni*q]
            if (p==0.0_dp .or. q==0.0_dp) then
                ! A structural zero contributes no degrees of freedom. If a
                ! forbidden outcome is observed, the specified null is impossible.
                if ((p==0.0_dp .and. count(i)>0) .or. (q==0.0_dp .and. count(i)<nobs(i))) &
                    res%statistic=positive_infinity(0.0_dp)
                cycle
            end if
            if (present(value)) then
                res%df=res%df+1
                ! Use the rarer outcome to avoid subtracting almost equal counts.
                if (p<=q) then
                    d=real(count(i),dp)-ni*p
                else
                    d=ni*q-real(nobs(i)-count(i),dp)
                end if
            else
                d=pooled_count_residual(count(i),nobs(i),success,total)
            end if
            z=d/sqrt(ni*p*q)
            if (abs(z)>=sqrt(huge(1.0_dp))) then
                res%statistic=positive_infinity(0.0_dp)
            else if (ieee_is_finite(res%statistic)) then
                term=z*z
                if (term>huge(1.0_dp)-res%statistic) then
                    res%statistic=positive_infinity(0.0_dp)
                else
                    res%statistic=res%statistic+term
                end if
            end if
        end do
        res%small_expected=any(res%expected<5.0_dp)
        if (.not.ieee_is_finite(res%statistic)) then
            res%pvalue=0.0_dp
        else if (res%df==1) then
            res%pvalue=erfc(sqrt(res%statistic/2.0_dp))
        else if (res%df>1) then
            res%pvalue=gammaincc(real(res%df,dp)/2.0_dp,res%statistic/2.0_dp)
        end if
        if (.not.ieee_is_finite(res%pvalue)) then
            res%message='Chi-square tail evaluation failed'
            return
        end if
        res%status=0
        res%message='OK'
        if (res%df==0) res%message='Degenerate null: no random variation'
    end function proportion_chisquare_core

    pure real(dp) function pooled_count_residual(count,nobs,success,total) result(d)
        integer, intent(in) :: count
        integer, intent(in) :: nobs
        integer(int64), intent(in) :: success
        integer(int64), intent(in) :: total
        ! Exact integer cross-products when representable, before floating
        ! conversion. In particular, all pairs of default 32-bit counts fit.
        if (total<=huge(total)/int(nobs,int64)) then
            d=real(int(count,int64)*total-int(nobs,int64)*success,dp)/real(total,dp)
        else if (success<=total-success) then
            d=real(count,dp)-real(nobs,dp)*(real(success,dp)/real(total,dp))
        else
            d=real(nobs,dp)*(real(total-success,dp)/real(total,dp))-real(nobs-count,dp)
        end if
    end function pooled_count_residual

    function proportions_chisquare_allpairs(count,nobs,multitest_method,alpha,maxiter) result(res)
        integer, intent(in) :: count(:)
        integer, intent(in) :: nobs(:)
        character(len=*), intent(in), optional :: multitest_method
        real(dp), intent(in), optional :: alpha
        integer, intent(in), optional :: maxiter
        type(proportion_pairwise_result) :: res
        res=proportion_pairwise_core(count,nobs,0,'two-sided',multitest_method,alpha,maxiter)
    end function proportions_chisquare_allpairs

    function proportions_chisquare_pairscontrol(count,nobs,multitest_method,alternative,alpha,control,maxiter) result(res)
        integer, intent(in) :: count(:)
        integer, intent(in) :: nobs(:)
        character(len=*), intent(in), optional :: multitest_method
        character(len=*), intent(in), optional :: alternative
        real(dp), intent(in), optional :: alpha
        integer, intent(in), optional :: control
        integer, intent(in), optional :: maxiter
        type(proportion_pairwise_result) :: res
        integer :: ic
        character(len=:), allocatable :: alt
        ic=1
        if (present(control)) ic=control
        if (ic<1 .or. ic>size(count)) then
            res%message='control must be a valid 1-based group index'
            return
        end if
        alt='two-sided'
        if (present(alternative)) alt=trim(adjustl(alternative))
        res=proportion_pairwise_core(count,nobs,ic,alt,multitest_method,alpha,maxiter)
    end function proportions_chisquare_pairscontrol

    function proportion_pairwise_core(count,nobs,control,alternative,method,alpha,maxiter) result(res)
        integer, intent(in) :: count(:)
        integer, intent(in) :: nobs(:)
        integer, intent(in) :: control
        character(len=*), intent(in) :: alternative
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: alpha
        integer, intent(in), optional :: maxiter
        type(proportion_pairwise_result) :: res
        type(multitest_results) :: corrected
        integer :: k,m,i,j,t,astat
        integer(int64) :: m64
        real(dp) :: a
        k=size(count)
        res%ngroups=k
        res%control=control
        if (k<2 .or. size(nobs)/=k) then
            res%message='At least two groups with matching count and nobs arrays are required'
            return
        end if
        if (any(nobs<=0) .or. any(count<0) .or. any(count>nobs)) then
            res%message='Require 0 <= count <= nobs and nobs > 0'
            return
        end if
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (.not.ieee_is_finite(a)) then
            res%message='alpha must be finite and in (0,1)'
            return
        end if
        if (a<=0.0_dp .or. a>=1.0_dp) then
            res%message='alpha must be in (0,1)'
            return
        end if
        res%alpha=a
        if (present(maxiter)) res%maxiter=maxiter
        select case(alternative)
        case('two-sided','2s')
            res%alternative='two-sided'
        case('larger','l')
            res%alternative='larger'
        case('smaller','s')
            res%alternative='smaller'
        case default
            res%message='Unknown alternative'
            return
        end select
        if (control==0) then
            m64=int(k,int64)*int(k-1,int64)/2_int64
        else
            m64=int(k-1,int64)
        end if
        if (m64>1000000_int64) then
            res%message='At most 1000000 pairwise comparisons are supported'
            return
        end if
        m=int(m64)
        allocate(res%pairs(m,2),res%difference(m),res%statistic(m),res%pvalues_raw(m), &
            res%informative(m),res%small_expected(m),stat=astat)
        if (astat/=0) then
            res%message='Unable to allocate pairwise results'
            return
        end if
        t=0
        if (control==0) then
            do i=1,k-1
                do j=i+1,k
                    t=t+1
                    call evaluate_pair(i,j,t)
                end do
            end do
        else
            do j=1,k
                if (j==control) cycle
                t=t+1
                call evaluate_pair(control,j,t)
            end do
        end if
        corrected=multipletests(res%pvalues_raw,alpha=a,method=method,maxiter=maxiter)
        if (corrected%status/=0) then
            res%message=corrected%message
            return
        end if
        res%method=corrected%method
        res%pvalues_corrected=corrected%pvalues_corrected
        res%reject=corrected%reject
        res%status=0
        res%message='OK'
    contains
        subroutine evaluate_pair(i,j,t)
            integer, intent(in) :: i
            integer, intent(in) :: j
            integer, intent(in) :: t
            integer(int64) :: total,success,delta
            real(dp) :: n1,n2,p,q,z
            n1=real(nobs(i),dp)
            n2=real(nobs(j),dp)
            total=int(nobs(i),int64)+int(nobs(j),int64)
            success=int(count(i),int64)+int(count(j),int64)
            delta=int(count(j),int64)*int(nobs(i),int64)-int(count(i),int64)*int(nobs(j),int64)
            res%pairs(t,:)=[i,j]
            res%difference(t)=real(delta,dp)/(n1*n2)
            res%informative(t)=success>0 .and. success<total
            p=real(success,dp)/real(total,dp)
            q=real(total-success,dp)/real(total,dp)
            res%small_expected(t)=min(n1,n2)*min(p,q)<5.0_dp
            res%statistic(t)=0.0_dp
            res%pvalues_raw(t)=1.0_dp
            if (.not.res%informative(t)) return
            z=res%difference(t)/sqrt(p*q*(1.0_dp/n1+1.0_dp/n2))
            res%statistic(t)=z*z
            select case(res%alternative)
            case('larger')
                res%pvalues_raw(t)=normal_sf(z)
            case('smaller')
                res%pvalues_raw(t)=normal_cdf(z)
            case default
                res%pvalues_raw(t)=erfc(abs(z)/sqrt2)
            end select
        end subroutine evaluate_pair
    end function proportion_pairwise_core

    function proportion_pairwise_adjust(self,method,alpha,maxiter) result(res)
        class(proportion_pairwise_result), intent(in) :: self
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: alpha
        integer, intent(in), optional :: maxiter
        type(multitest_results) :: res
        character(len=:), allocatable :: meth
        real(dp) :: a
        integer :: it
        if (self%status/=0 .or. .not.allocated(self%pvalues_raw)) then
            res%message='A successful pairwise result is required'
            return
        end if
        meth=trim(self%method)
        if (present(method)) meth=method
        a=self%alpha
        if (present(alpha)) a=alpha
        it=self%maxiter
        if (present(maxiter)) it=maxiter
        res=multipletests(self%pvalues_raw,alpha=a,method=meth,maxiter=it)
    end function proportion_pairwise_adjust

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

    pure real(dp) function beta_ppf(p,a,b,upper_tail) result(v)
        !! Invert the requested beta tail directly, avoiding loss of tiny alpha.
        real(dp), intent(in) :: p
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        logical, intent(in), optional :: upper_tail
        real(dp) :: lo,hi,mid,pl,pu,lp,lu,target
        logical :: upper
        integer :: k
        upper=.false.; if (present(upper_tail)) upper=upper_tail
        target=p
        if (target>0.5_dp) then
            target=1.0_dp-target; upper=.not.upper
        end if
        if (target<=0.0_dp) then
            v=0.0_dp
            if (upper) v=1.0_dp
            return
        end if
        lo=0.0_dp; hi=1.0_dp
        do k=1,1100
            mid=lo+0.5_dp*(hi-lo)
            if (mid<=lo .or. mid>=hi) exit
            call incomplete_beta_xy(a,b,mid,1.0_dp-mid,pl,pu,lp,lu)
            if ((upper .and. pu>target) .or. (.not.upper .and. pl<target)) then
                lo=mid
            else
                hi=mid
            end if
        end do
        v=lo+0.5_dp*(hi-lo)
    end function

    pure real(dp) function binom_cdf(c,n,p) result(v)
        integer, intent(in) :: c
        integer, intent(in) :: n
        real(dp), intent(in) :: p
        real(dp) :: sf,lcdf,lsf
        call binomial_tails(c,n,p,v,sf,lcdf,lsf)
    end function binom_cdf

    pure real(dp) function binom_sf(c,n,p) result(v)
        integer, intent(in) :: c
        integer, intent(in) :: n
        real(dp), intent(in) :: p
        real(dp) :: cdf,lcdf,lsf
        call binomial_tails(c,n,p,cdf,v,lcdf,lsf)
    end function binom_sf

    pure real(dp) function binom_pmf_log(c,n,p,q) result(v)
        integer, intent(in) :: c,n
        real(dp), intent(in) :: p,q
        real(dp) :: lp,lq
        if (p==0.0_dp) then
            v=negative_infinity(0.0_dp)
            if (c==0) v=0.0_dp
        else if (q==0.0_dp) then
            v=negative_infinity(0.0_dp)
            if (c==n) v=0.0_dp
        else
            ! Use both complementary coordinates, including when one rounds to 1.
            lp=log(p); lq=log(q)
            if (q<0.5_dp) lp=log1p_safe(-q)
            if (p<0.5_dp) lq=log1p_safe(-p)
            if (c==0) then
                v=real(n,dp)*lq
            else if (c==n) then
                v=real(n,dp)*lp
            else
                ! C(n,c) = n / (c (n-c) B(c,n-c)). The kernel avoids large
                ! cancellation in log-gamma differences for large samples.
                v=log_beta_kernel(real(c,dp),real(n-c,dp),p,q) + &
                    log(real(n,dp))-log(real(c,dp))-log(real(n-c,dp))
            end if
        end if
    end function binom_pmf_log

    pure subroutine binom_logit_pair(z,p,q)
        real(dp), intent(in) :: z
        real(dp), intent(out) :: p,q
        real(dp) :: r
        if (z<=0.0_dp) then
            r=exp(z); p=r/(1.0_dp+r); q=1.0_dp/(1.0_dp+r)
        else
            r=exp(-z); q=r/(1.0_dp+r); p=1.0_dp/(1.0_dp+r)
        end if
    end subroutine binom_logit_pair

    pure real(dp) function binom_log_add(a,b) result(v)
        real(dp), intent(in) :: a,b
        real(dp) :: m
        m=max(a,b)
        v=m
        if (ieee_is_finite(m)) v=m+log1p_safe(exp(min(a,b)-m))
    end function binom_log_add

    pure integer function binom_opposite_cutoff(c,n,p,q) result(j)
        !! For a count at or above a mode, find the lower probability-ordered tail.
        !! If the modal probability qualifies, all outcomes qualify (j=c-1).
        integer, intent(in) :: c,n
        real(dp), intent(in) :: p,q
        integer :: lo,hi,mid,mode
        real(dp) :: ref
        j=-1
        if (c==0) return
        if (q<0.5_dp) then
            ! Avoid converting n+1 to a default integer, or losing the small q.
            mode=n-int(max(0_int64,ceiling((real(n,dp)+1.0_dp)*q,kind=int64)-1_int64))
        else
            mode=int((real(n,dp)+1.0_dp)*p)
        end if
        mode=max(0,min(n,mode))
        ref=binom_pmf_log(c,n,p,q)+binom_log_tie
        if (binom_pmf_log(mode,n,p,q)<=ref) then
            j=c-1; return
        end if
        lo=-1; hi=min(c,mode)
        do while (int(hi,int64)-int(lo,int64)>1_int64)
            mid=int((int(lo,int64)+int(hi,int64))/2_int64)
            if (binom_pmf_log(mid,n,p,q)<=ref) then
                lo=mid
            else
                hi=mid
            end if
        end do
        j=lo
    end function binom_opposite_cutoff

    pure real(dp) function binom_ordered_logtail(c,n,j,p,q) result(v)
        !! Fixed probability-ordering segment: P(X>=c) + P(X<=j).
        integer, intent(in) :: c,n,j
        real(dp), intent(in) :: p,q
        real(dp) :: f,s,lf,ls,upper
        if (j>=c-1 .or. c==0) then
            v=0.0_dp; return
        end if
        call binomial_tails(c-1,n,p,f,s,lf,ls,q)
        upper=ls
        call binomial_tails(j,n,p,f,s,lf,ls,q)
        v=min(0.0_dp,binom_log_add(upper,lf))
    end function binom_ordered_logtail

    pure real(dp) function binom_two_sided(c,n,p) result(v)
        integer, intent(in) :: c,n
        real(dp), intent(in) :: p
        integer :: j,k
        real(dp) :: a,b
        if (p==0.0_dp .or. p==1.0_dp) then
            v=0.0_dp
            if ((p==0.0_dp.and.c==0) .or. (p==1.0_dp.and.c==n)) v=1.0_dp
            return
        end if
        if (real(c,dp)>=real(n,dp)*p) then
            k=c; a=p; b=1.0_dp-p
        else
            k=n-c; a=1.0_dp-p; b=p
        end if
        j=binom_opposite_cutoff(k,n,a,b)
        v=exp(binom_ordered_logtail(k,n,j,a,b))
    end function binom_two_sided

    pure real(dp) function binom_ordered_bound(c,n,alpha,complement) result(bound)
        !! Find the *first* accepted parameter below the sample proportion.
        !! This gives the outer bound of the inverted confidence set, including
        !! disconnected acceptance islands. Work in log odds to resolve tiny tails.
        integer, intent(in) :: c,n
        real(dp), intent(in) :: alpha
        logical, intent(in) :: complement
        real(dp) :: z,lo,hi,mid,peak,stopz,p,q,lp,la,ref,cut,pr
        integer :: i,j
        if (c==0) then
            bound=0.0_dp
            if (complement) bound=1.0_dp
            return
        end if
        la=log(alpha)
        if (c==n) then
            peak=log(real(n,dp))+40.0_dp
        else
            peak=log(real(c,dp))-log(real(n-c,dp))
        end if
        ! Outside this bracket, (n+1)*P(X=c) bounds the entire ordered tail
        ! (up to the tie tolerance), and the observed mass increases up to c/n.
        lo=-max(750.0_dp,abs(la)+log(real(n,dp))+10.0_dp); hi=peak
        do i=1,90
            mid=lo+0.5_dp*(hi-lo)
            if (mid<=lo .or. mid>=hi) exit
            call binom_logit_pair(mid,p,q)
            lp=binom_pmf_log(c,n,p,q)+log(real(n,dp)+1.0_dp)+binom_log_tie
            if (lp<la-log(2.0_dp)) then
                lo=mid
            else
                hi=mid
            end if
        end do
        z=lo
        call binom_logit_pair(z,p,q)
        j=binom_opposite_cutoff(c,n,p,q)
        ! The lower cutoff increases one count at a time. Between ties the
        ! derivative of the fixed-tail sum changes sign at most once, from
        ! negative to positive: there can be no interior maximum. Checking
        ! both endpoint limits therefore cannot skip an accepted island.
        do
            if (j>=c-1) exit
            ref=binom_pmf_log(c,n,p,q)
            cut=binom_pmf_log(j+1,n,p,q)-ref-binom_log_tie
            stopz=min(peak,z+max(0.0_dp,cut/real(c-j-1,dp)))
            if (.not.ieee_is_finite(stopz)) stopz=peak
            call binom_logit_pair(stopz,p,q)
            pr=binom_ordered_logtail(c,n,j,p,q)
            if (pr>=la) then
                lo=z; hi=stopz
                do i=1,90
                    mid=lo+0.5_dp*(hi-lo)
                    if (mid<=lo .or. mid>=hi) exit
                    call binom_logit_pair(mid,p,q)
                    if (binom_ordered_logtail(c,n,j,p,q)>=la) then
                        hi=mid
                    else
                        lo=mid
                    end if
                end do
                z=lo
                exit
            end if
            z=stopz
            j=j+1
            if (binom_ordered_logtail(c,n,j,p,q)>=la .or. z>=peak) exit
        end do
        ! Round towards the rejected side, also at discontinuous tie boundaries.
        z=z-16.0_dp*epsilon(z)*max(1.0_dp,abs(z))
        call binom_logit_pair(z,p,q)
        bound=p
        if (complement) bound=q
    end function binom_ordered_bound

    ! Exact equal-tail regions and equivalence-test power.  Use the existing
    ! SciFort incomplete-beta kernel with both complementary coordinates,
    ! so that p much smaller than machine epsilon is not rounded away.
    pure subroutine binomial_tails(k,n,p,cdf,sf,lcdf,lsf,q_in)
        integer, intent(in) :: k
        integer, intent(in) :: n
        real(dp), intent(in) :: p
        real(dp), intent(out) :: cdf
        real(dp), intent(out) :: sf
        real(dp), intent(out) :: lcdf
        real(dp), intent(out) :: lsf
        real(dp), intent(in), optional :: q_in
        real(dp) :: q,lp,lq
        q=1.0_dp-p
        if (present(q_in)) q=q_in
        if (k<0 .or. (q==0.0_dp .and. k<n)) then
            cdf=0.0_dp; sf=1.0_dp; lcdf=negative_infinity(0.0_dp); lsf=0.0_dp
        else if (k>=n .or. p==0.0_dp) then
            cdf=1.0_dp; sf=0.0_dp; lcdf=0.0_dp; lsf=negative_infinity(0.0_dp)
        else if (k==0) then
            lq=log(q)
            if (p<0.5_dp) lq=log1p_safe(-p)
            lcdf=real(n,dp)*lq
            cdf=exp(lcdf); sf=-expm1_safe(lcdf)
            lsf=log1p_safe(-cdf)
            if (sf<0.5_dp .and. sf>0.0_dp) lsf=log(sf)
        else if (k==n-1) then
            lp=log(p)
            if (q<0.5_dp) lp=log1p_safe(-q)
            lsf=real(n,dp)*lp
            sf=exp(lsf); cdf=-expm1_safe(lsf)
            lcdf=log1p_safe(-sf)
            if (cdf<0.5_dp .and. cdf>0.0_dp) lcdf=log(cdf)
        else
            call incomplete_beta_xy(real(k,dp)+1.0_dp,real(n-k,dp),p,q,sf,cdf,lsf,lcdf)
            cdf=max(0.0_dp,min(1.0_dp,cdf)); sf=max(0.0_dp,min(1.0_dp,sf))
        end if
    end subroutine binomial_tails

    pure logical function valid_probability(p) result(ok)
        real(dp), intent(in) :: p
        ok=.false.
        if (ieee_is_finite(p)) ok=p>=0.0_dp .and. p<=1.0_dp
    end function valid_probability

    pure logical function valid_power_inputs(n,alpha) result(ok)
        integer, intent(in) :: n
        real(dp), intent(in) :: alpha
        ok=.false.
        if (.not.ieee_is_finite(alpha)) return
        ok=n>0 .and. n<=max_binomial_power_n .and. alpha>=1.0e-300_dp .and. alpha<1.0_dp
    end function valid_power_inputs

    pure logical function tail_at_most(logtail,logalpha) result(ok)
        real(dp), intent(in) :: logtail
        real(dp), intent(in) :: logalpha
        ! A few ulps of tolerance at mathematically exact discrete ties.
        ok=logtail<=logalpha+32.0_dp*epsilon(1.0_dp)*abs(logalpha)
    end function tail_at_most

    pure integer function lower_reject(n,p,alpha,strict) result(k)
        integer, intent(in) :: n
        real(dp), intent(in) :: p
        real(dp), intent(in) :: alpha
        logical, intent(in) :: strict
        integer :: lo,hi,mid
        real(dp) :: cdf,sf,lcdf,lsf,la
        logical :: reject
        la=log(alpha); lo=-1; hi=n
        do while (hi-lo>1)
            mid=lo+(hi-lo)/2
            call binomial_tails(mid,n,p,cdf,sf,lcdf,lsf)
            if (strict) then
                reject=lcdf<la-32.0_dp*epsilon(1.0_dp)*abs(la)
            else
                reject=tail_at_most(lcdf,la)
            end if
            if (reject) then
                lo=mid
            else
                hi=mid
            end if
        end do
        k=lo
    end function lower_reject

    pure integer function upper_reject(n,p,alpha) result(k)
        integer, intent(in) :: n
        real(dp), intent(in) :: p
        real(dp), intent(in) :: alpha
        integer :: lo,hi,mid
        real(dp) :: cdf,sf,lcdf,lsf,la
        la=log(alpha); lo=0; hi=n+1
        do while (hi-lo>1)
            mid=lo+(hi-lo)/2
            call binomial_tails(mid-1,n,p,cdf,sf,lcdf,lsf)
            if (tail_at_most(lsf,la)) then
                hi=mid
            else
                lo=mid
            end if
        end do
        k=hi
    end function upper_reject

    pure function binom_test_reject_interval(value,nobs,alpha,alternative,statsmodels_compat) result(res)
        !! Equal-tail binomial rejection region, not the probability-ordered two-sided test.
        real(dp), intent(in) :: value
        integer, intent(in) :: nobs
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: alternative
        logical, intent(in), optional :: statsmodels_compat !! Strict lower-tail convention of statsmodels
        type(binomial_rejection_result) :: res
        real(dp) :: a
        logical :: strict
        character(len=16) :: alt
        a=0.05_dp; if (present(alpha)) a=alpha
        if (.not.valid_power_inputs(nobs,a) .or. .not.valid_probability(value)) then
            res%message='Invalid nobs, alpha or null probability'; return
        end if
        strict=.false.; if (present(statsmodels_compat)) strict=statsmodels_compat
        alt='two-sided'; if (present(alternative)) alt=alternative
        res%lower=-1; res%upper=nobs+1; res%outside=.true.
        select case(trim(alt))
        case('two-sided','2s')
            res%lower=lower_reject(nobs,value,0.5_dp*a,strict)
            res%upper=upper_reject(nobs,value,0.5_dp*a)
        case('smaller','s')
            res%lower=lower_reject(nobs,value,a,strict)
        case('larger','l')
            res%upper=upper_reject(nobs,value,a)
        case default
            res%message='Unknown alternative'; return
        end select
        res%empty=res%lower<0 .and. res%upper>nobs
        res%status=0; res%message='OK'
    end function binom_test_reject_interval

    pure function binom_tost_reject_interval(low,upp,nobs,alpha,statsmodels_compat) result(res)
        real(dp), intent(in) :: low
        real(dp), intent(in) :: upp
        integer, intent(in) :: nobs
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: statsmodels_compat
        type(binomial_rejection_result) :: res
        real(dp) :: a
        logical :: strict
        a=0.05_dp; if (present(alpha)) a=alpha
        if (.not.valid_power_inputs(nobs,a)) then
            res%message='Invalid nobs or alpha'; return
        end if
        if (.not.valid_probability(low) .or. .not.valid_probability(upp)) then
            res%message='Equivalence limits must be probabilities'; return
        end if
        if (low>=upp) then
            res%message='Equivalence limits must satisfy low < upp'; return
        end if
        strict=.false.; if (present(statsmodels_compat)) strict=statsmodels_compat
        res%outside=.false.
        res%lower=upper_reject(nobs,low,a)
        res%upper=lower_reject(nobs,upp,a,strict)
        res%empty=res%lower>res%upper
        res%status=0; res%message='OK'
    end function binom_tost_reject_interval

    pure real(dp) function binomial_interval_probability(lo,hi,n,p) result(power)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer, intent(in) :: n
        real(dp), intent(in) :: p
        integer :: l,u
        real(dp) :: fl,sl,fu,su,lfl,lsl,lfu,lsu,large,small,llarge,lsmall
        l=max(0,lo); u=min(n,hi)
        power=0.0_dp
        if (l>u) return
        if (p==0.0_dp) then
            if (l==0) power=1.0_dp
            return
        else if (p==1.0_dp) then
            if (u==n) power=1.0_dp
            return
        end if
        if (l==u) then
            ! PMF via the beta density kernel, avoiding cancellation of CDFs.
            power=exp(log_beta_kernel(real(l,dp)+1.0_dp,real(n-l,dp)+1.0_dp,p,1.0_dp-p) &
                -log(p)-log1p_safe(-p)-log(real(n,dp)+1.0_dp))
            power=min(1.0_dp,power)
            return
        end if
        call binomial_tails(l-1,n,p,fl,sl,lfl,lsl)
        call binomial_tails(u,n,p,fu,su,lfu,lsu)
        if (fu<=sl) then
            large=fu; small=fl; llarge=lfu; lsmall=lfl
        else
            large=sl; small=su; llarge=lsl; lsmall=lsu
        end if
        if (large<=0.0_dp) return
        if (small<=0.0_dp) then
            power=large
        else
            power=large*(-expm1_safe(min(0.0_dp,lsmall-llarge)))
        end if
        power=max(0.0_dp,min(1.0_dp,power))
    end function binomial_interval_probability

    pure function power_binom_tost(low,upp,nobs,p_alt,alpha,statsmodels_compat) result(res)
        real(dp), intent(in) :: low
        real(dp), intent(in) :: upp
        integer, intent(in) :: nobs
        real(dp), intent(in), optional :: p_alt
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: statsmodels_compat
        type(binomial_power_result) :: res
        type(binomial_rejection_result) :: region
        real(dp) :: p
        region=binom_tost_reject_interval(low,upp,nobs,alpha,statsmodels_compat)
        if (region%status/=0) then
            res%message=region%message; return
        end if
        p=0.5_dp*(low+upp); if (present(p_alt)) p=p_alt
        if (.not.valid_probability(p)) then
            res%message='Alternative probability must be in [0,1]'; return
        end if
        res%lower=region%lower; res%upper=region%upper
        res%k_low=real(region%lower,dp); res%k_upp=real(region%upper,dp)
        res%empty=region%empty; res%discrete=.true.; res%dist='binom'
        res%power=binomial_interval_probability(region%lower,region%upper,nobs,p)
        res%z_low=nan_value(); res%z_upp=nan_value()
        if (p>0.0_dp .and. p<1.0_dp) then
            res%z_low=(res%k_low-real(nobs,dp)*p)/(sqrt(real(nobs,dp))*sqrt(p)*sqrt(1.0_dp-p))
            res%z_upp=(res%k_upp-real(nobs,dp)*p)/(sqrt(real(nobs,dp))*sqrt(p)*sqrt(1.0_dp-p))
        end if
        res%status=0; res%message='OK'
    end function power_binom_tost

    pure function power_ztost_prop(low,upp,nobs,p_alt,alpha,dist,variance_prop,discrete, &
        continuity,critval_continuity,continuity_upper,statsmodels_compat) result(res)
        real(dp), intent(in) :: low
        real(dp), intent(in) :: upp
        integer, intent(in) :: nobs
        real(dp), intent(in) :: p_alt
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: dist
        real(dp), intent(in), optional :: variance_prop
        logical, intent(in), optional :: discrete
        real(dp), intent(in), optional :: continuity
        real(dp), intent(in), optional :: critval_continuity
        real(dp), intent(in), optional :: continuity_upper
        logical, intent(in), optional :: statsmodels_compat !! Upstream truncation of upper count bound
        type(binomial_power_result) :: res
        real(dp) :: a,n,crit,vl,vu,sd,cl,cu,cc,kl,ku,zl,zu
        integer(int64) :: il,iu
        logical :: disc,compat
        character(len=8) :: distribution
        a=0.05_dp; if (present(alpha)) a=alpha
        if (.not.valid_power_inputs(nobs,a)) then
            res%message='Invalid nobs or alpha'; return
        end if
        if (.not.valid_probability(low) .or. .not.valid_probability(upp) .or. .not.valid_probability(p_alt)) then
            res%message='Invalid probability'; return
        end if
        if (low>=upp) then
            res%message='Equivalence limits must satisfy low < upp'; return
        end if
        distribution='norm'; if (present(dist)) distribution=dist
        if (distribution/='norm' .and. distribution/='binom') then
            res%message='Distribution must be norm or binom'; return
        end if
        if (distribution=='norm' .and. (p_alt==0.0_dp .or. p_alt==1.0_dp)) then
            res%message='Normal power requires an interior alternative probability'; return
        end if
        disc=.true.; if (present(discrete)) disc=discrete
        disc=disc .or. distribution=='binom'
        compat=.false.; if (present(statsmodels_compat)) compat=statsmodels_compat
        cl=0.0_dp; if (present(continuity)) cl=continuity
        cu=cl; if (present(continuity_upper)) cu=continuity_upper
        cc=0.0_dp; if (present(critval_continuity)) cc=critval_continuity
        if (.not.all(ieee_is_finite([cl,cu,cc]))) then
            res%message='Nonfinite continuity correction'; return
        end if
        if (max(abs(cl),abs(cu),abs(cc))>1.0e9_dp) then
            res%message='Continuity correction exceeds 1e9'; return
        end if
        vl=sqrt(low)*sqrt(1.0_dp-low); vu=sqrt(upp)*sqrt(1.0_dp-upp)
        if (present(variance_prop)) then
            if (.not.valid_probability(variance_prop)) then
                res%message='Invalid variance proportion'; return
            end if
            vl=sqrt(variance_prop)*sqrt(1.0_dp-variance_prop); vu=vl
        end if
        n=real(nobs,dp); crit=accurate_normal_isf(a)
        kl=low+crit*vl/sqrt(n); ku=upp-crit*vu/sqrt(n)
        res%dist=distribution; res%discrete=disc
        if (disc) then
            il=ceiling(kl*n+0.5_dp*cc,kind=int64)
            if (compat) then
                iu=int(ku*n-0.5_dp*cc,kind=int64)
            else
                iu=floor(ku*n-0.5_dp*cc,kind=int64)
            end if
            res%k_low=real(il,dp); res%k_upp=real(iu,dp)
            res%lower=int(max(-1_int64,min(int(nobs,int64)+1_int64,il)))
            res%upper=int(max(-1_int64,min(int(nobs,int64)+1_int64,iu)))
            res%empty=max(0_int64,il)>min(int(nobs,int64),iu)
            kl=real(il,dp)/n; ku=real(iu,dp)/n
        else
            res%empty=kl>ku
        end if
        if (distribution=='norm') then
            res%k_low=kl; res%k_upp=ku
        else
            cl=0.0_dp; cu=0.0_dp ! Normal probability correction is irrelevant for binomial power.
        end if
        res%z_low=nan_value(); res%z_upp=nan_value()
        zl=0.0_dp; zu=0.0_dp
        if (p_alt>0.0_dp .and. p_alt<1.0_dp) then
            sd=sqrt(p_alt)*sqrt(1.0_dp-p_alt)/sqrt(n)
            zl=(kl-p_alt-0.5_dp*cl/n)/sd
            zu=(ku-p_alt+0.5_dp*cu/n)/sd
            res%z_low=zl; res%z_upp=zu
        end if
        if (.not.res%empty) then
            if (distribution=='binom') then
                res%power=binomial_interval_probability(res%lower,res%upper,nobs,p_alt)
            else if (zu>zl) then
                if (zl>=0.0_dp) then
                    res%power=normal_sf(zl)-normal_sf(zu)
                else
                    res%power=normal_cdf(zu)-normal_cdf(zl)
                end if
                res%power=max(0.0_dp,min(1.0_dp,res%power))
            end if
        end if
        res%status=0; res%message='OK'
    end function power_ztost_prop

    function binom_test(count,nobs,prop,alternative) result(res)
        integer, intent(in) :: count             !! Number of successes
        integer, intent(in) :: nobs              !! Number of trials
        real(dp), intent(in), optional :: prop    !! Null probability, default 0.5
        character(len=*), intent(in), optional :: alternative !! two-sided, larger, smaller
        type(proportion_test_result) :: res
        character(len=16) :: alt
        real(dp) :: p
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
            res%pvalue=binom_sf(count-1,nobs,p)
        case('smaller','s')
            res%pvalue=binom_cdf(count,nobs,p)
        case('two-sided','2s')
            res%pvalue=binom_two_sided(count,nobs,p)
        case default
            res%message='Unknown alternative'; return
        end select
        res%status=0; res%message='OK'
    end function

    function proportion_confint(count,nobs,alpha,method,alternative) result(ci)
        integer, intent(in) :: count              !! Successes [0,nobs]
        integer, intent(in) :: nobs               !! Trials, positive
        real(dp), intent(in), optional :: alpha   !! Tail mass (0,1), default 0.05
        character(len=*), intent(in), optional :: method !! normal/wilson/agresti_coull/beta/jeffreys/binom_test
        character(len=*), intent(in), optional :: alternative !! larger: upper bound; smaller: lower bound
        type(proportion_interval_result) :: ci
        real(dp) :: aa,p,z,z2,denom,center,dist,nc,pc
        character(len=32) :: m,alt
        if (.not.valid_count(count,nobs)) then
            ci%message='Invalid successes or sample size'; return
        end if
        aa=0.05_dp; if (present(alpha)) aa=alpha
        if (.not.ieee_is_finite(aa) .or. aa<=0.0_dp .or. aa>=1.0_dp) then
            ci%message='Alpha must be in (0,1)'; return
        end if
        m='normal'; if (present(method)) m=method
        alt='two-sided'; if (present(alternative)) alt=alternative
        select case(alt)
        case('two-sided')
            aa=0.5_dp*aa
        case('larger','smaller')
            ! One-sided alpha is already the tail probability.
        case default
            ci%message='Unknown alternative'; return
        end select
        if (m=='binom_test') then
            if (alt=='two-sided') then
                ! Restore the full test size, not the central interval tail size.
                aa=0.05_dp; if (present(alpha)) aa=alpha
                ci%lower=binom_ordered_bound(count,nobs,aa,.false.)
                ci%upper=binom_ordered_bound(nobs-count,nobs,aa,.true.)
                ci%status=0; ci%message='OK'; return
            end if
            m='beta'
        end if
        if (aa<=0.0_dp) then
            ci%message='Alpha is below representable tail probability'; return
        end if
        p=real(count,dp)/real(nobs,dp)
        z=accurate_normal_isf(aa); z2=z*z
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
            if (count>0) ci%lower=beta_ppf(aa,real(count,dp),real(nobs-count,dp)+1.0_dp)
            if (count<nobs) ci%upper=beta_ppf(aa,real(count,dp)+1.0_dp,real(nobs-count,dp),upper_tail=.true.)
        case('jeffreys','jeff')
            ci%lower=beta_ppf(aa,real(count,dp)+0.5_dp,real(nobs-count,dp)+0.5_dp)
            ci%upper=beta_ppf(aa,real(count,dp)+0.5_dp,real(nobs-count,dp)+0.5_dp,upper_tail=.true.)
        case default
            ci%message='Unknown confidence-interval method'; return
        end select
        ! Upstream names refer to the excluded tail.
        ci%lower=max(0.0_dp,min(1.0_dp,ci%lower))
        ci%upper=max(0.0_dp,min(1.0_dp,ci%upper))
        if (alt=='larger') ci%lower=0.0_dp
        if (alt=='smaller') ci%upper=1.0_dp
        ci%status=0; ci%message='OK'
    end function

    function confint_proportions_paired_int(table, method, alpha) result(ci)
        integer, intent(in) :: table(:,:)
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: alpha
        type(proportion_interval_result) :: ci
        ci = confint_proportions_paired_real(real(table,dp), method, alpha)
    end function confint_proportions_paired_int

    function confint_proportions_paired_int64(table, method, alpha) result(ci)
        integer(int64), intent(in) :: table(:,:)
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: alpha
        type(proportion_interval_result) :: ci
        ci = confint_proportions_paired_real(real(table,dp), method, alpha)
    end function confint_proportions_paired_int64

    function confint_proportions_paired_real(table, method, alpha) result(ci)
        !! Newcombe (1998) method 10 or method 1 (Wald), paired risk difference.
        !! Rows = first classification, columns = second, success comes first.
        !! Upstream statsmodels.stats.proportion.confint_proportions_paired.
        real(dp), intent(in) :: table(:,:)
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: alpha
        type(proportion_interval_result) :: ci
        character(len=:), allocatable :: m
        real(dp) :: aa, scale, total, n, a,b,c,d, p1,q1,p2,q2, diff,z,h,w
        real(dp) :: cov, denom, correction, omphi, dl1,du1,dl2,du2, f(4), gap(4)
        real(dp) :: r1,r2,shift1,shift2,st,su,rdiff,delta_low,delta_upp
        if (any(shape(table)/=[2,2])) then
            ci%message='Paired confidence interval requires a 2 by 2 table'; return
        end if
        if (.not.all(ieee_is_finite(table))) then
            ci%message='Paired counts must be finite'; return
        end if
        if (any(table<0.0_dp)) then
            ci%message='Paired counts must be nonnegative'; return
        end if
        scale=maxval(table)
        if (scale<=0.0_dp) then
            ci%message='Paired counts must have a positive total'; return
        end if
        aa=0.05_dp
        if (present(alpha)) aa=alpha
        if (.not.ieee_is_finite(aa)) then
            ci%message='Alpha must be finite'; return
        end if
        if (aa<=0.0_dp .or. aa>=1.0_dp .or. 0.5_dp*aa<=0.0_dp) then
            ci%message='Alpha must be in (0,1) with representable half-tail'; return
        end if
        m='newcomb'
        if (present(method)) m=trim(method)
        ! Normalize before forming products; never sum counts in integer arithmetic.
        total=sum(table/scale)
        if (scale>huge(n)/total) then
            ci%message='Paired count total exceeds representable range'; return
        end if
        n=scale*total
        a=(table(1,1)/scale)/total; b=(table(1,2)/scale)/total
        c=(table(2,1)/scale)/total; d=(table(2,2)/scale)/total
        p1=a+b; q1=c+d; p2=a+c; q2=b+d
        diff=(table(1,2)-table(2,1))/n
        z=accurate_normal_isf(0.5_dp*aa)
        h=z/sqrt(n)
        select case(m)
        case('wald')
            ! Var of the paired difference is Pr(discordant)*Pr(concordant)
            ! plus 4*Pr(+1)*Pr(-1). This avoids subtracting near-equal terms.
            w=h*hypot(sqrt(b+c)*sqrt(a+d),2.0_dp*sqrt(b)*sqrt(c))
            ci%lower=diff-w; ci%upper=diff+w
        case('newcomb','newcombe')
            call paired_wilson_widths(p1,q1,h,dl1,du1,r1,shift1,st,su)
            call paired_wilson_widths(p2,q2,h,dl2,du2,r2,shift2,st,su)
            denom=sqrt(p1)*sqrt(q1)*sqrt(p2)*sqrt(q2)
            omphi=1.0_dp
            if (denom>0.0_dp) then
                cov=a*d-b*c
                if (cov<=0.0_dp) then
                    omphi=1.0_dp-min(0.0_dp,max(-1.0_dp,cov/denom))
                else if (n>2.0_dp) then
                    correction=0.5_dp/n
                    if (cov>correction) then
                        ! Evaluate 1-phi directly, even for almost all concordant
                        ! pairs.  a*d/denom is the product of these four roots.
                        f=[sqrt(a/p1),sqrt(d/q1),sqrt(a/p2),sqrt(d/q2)]
                        gap=[(b/p1)/(1.0_dp+f(1)),(c/q1)/(1.0_dp+f(2)), &
                             (c/p2)/(1.0_dp+f(3)),(b/q2)/(1.0_dp+f(4))]
                        omphi=gap(1)+f(1)*(gap(2)+f(2)*(gap(3)+f(3)*gap(4))) &
                            +(b*c+correction)/denom
                        omphi=min(1.0_dp,max(0.0_dp,omphi))
                    end if
                end if
            end if
            delta_low=dl1-du2; delta_upp=du1-dl2
            if (omphi<0.01_dp .and. r1+r2>=tiny(1.0_dp)) then
                ! For nearly concordant pairs, evaluate the difference of
                ! Wilson half-widths by rationalization before adding shifts.
                rdiff=(st*su/(r1+r2))*(st*su*diff)*(q1-p2)
                delta_low=rdiff-shift1-shift2
                delta_upp=rdiff+shift1+shift2
            end if
            w=hypot(delta_low,sqrt(2.0_dp*omphi)*sqrt(dl1)*sqrt(du2))
            ci%lower=max(-1.0_dp,diff-w)
            w=hypot(delta_upp,sqrt(2.0_dp*omphi)*sqrt(du1)*sqrt(dl2))
            ci%upper=min(1.0_dp,diff+w)
        case default
            ci%message='Unknown paired confidence-interval method'; return
        end select
        ci%status=0; ci%message='OK'
    end function confint_proportions_paired_real

    pure subroutine paired_wilson_widths(p,q,h,dl,du,r,shift,st,su)
        !! Wilson distances from the sample proportion, computed without
        !! subtracting nearly equal endpoints or squaring a large h=z/sqrt(n).
        real(dp), intent(in) :: p
        real(dp), intent(in) :: q
        real(dp), intent(in) :: h
        real(dp), intent(out) :: dl
        real(dp), intent(out) :: du
        real(dp), intent(out) :: r
        real(dp), intent(out) :: shift
        real(dp), intent(out) :: st
        real(dp), intent(out) :: su
        real(dp) :: t,g,invh
        if (h<=1.0_dp) then
            su=1.0_dp/sqrt(1.0_dp+h*h)
            st=h*su
        else
            invh=1.0_dp/h
            st=1.0_dp/sqrt(1.0_dp+invh*invh)
            su=invh*st
        end if
        t=st*st
        g=st*sqrt(p)*sqrt(q)
        r=hypot(g*su,0.5_dp*t)
        shift=0.5_dp*t*(q-p)
        dl=max(0.0_dp,r-shift); du=max(0.0_dp,r+shift)
        if (shift>0.5_dp*r .and. du>0.0_dp) dl=g*(g/du)
        if (-shift>0.5_dp*r .and. dl>0.0_dp) du=g*(g/dl)
    end subroutine paired_wilson_widths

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

    pure elemental real(dp) function samplesize_confint_proportion(proportion,half_length,alpha,method) result(n)
        !! Continuous sample size for a normal-approximation confidence interval.
        real(dp), intent(in) :: proportion
        real(dp), intent(in) :: half_length
        real(dp), intent(in), optional :: alpha
        character(len=*), intent(in), optional :: method
        real(dp) :: a, z, v
        n=ieee_value(0.0_dp,ieee_quiet_nan)
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (present(method)) then
            if (method/='normal') return
        end if
        if (.not.all(ieee_is_finite([proportion,half_length,a]))) return
        if (proportion<0.0_dp .or. proportion>1.0_dp .or. half_length<=0.0_dp) return
        if (a<=0.0_dp .or. a>=1.0_dp .or. a*0.5_dp==0.0_dp) return
        z=accurate_normal_isf(a*0.5_dp)
        if (.not.ieee_is_finite(z)) return
        v=sqrt(proportion)*sqrt(1.0_dp-proportion)*z
        n=(v/half_length)**2
    end function samplesize_confint_proportion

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
