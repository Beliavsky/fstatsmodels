! SPDX-License-Identifier: MIT
! Independent Fortran 2008 implementations of statsmodels.stats.power.
! Normal and noncentral t/F/chi-square probabilities, and sample-size planning.
module statsmodels_power
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt2 = 1.4142135623730950488_dp
    real(dp), parameter :: sqrt2pi = 2.5066282746310005024_dp
    public :: ttest_power, ttest_ind_power, normal_power, normal_ind_power
    public :: ftest_power, ftest_anova_power, gof_chisquare_power
    public :: tt_solve_power, tt_ind_solve_power, zt_ind_solve_power
    public :: ftest_anova_solve_power, ftest_solve_df2, gof_chisquare_solve_power
    public :: power_result
    public :: f_distribution_sf, noncentral_f_cdf, noncentral_f_ppf, normal_ppf

    type :: power_result
        !! Result from a sample-size inversion. Values are continuous, not rounded.
        integer :: status = 1
        integer :: iterations = 0
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: value = 0.0_dp               !! Sample size nobs or df2, as documented
        real(dp) :: achieved_power = 0.0_dp      !! Numerically recomputed at value
        real(dp) :: target_power = 0.0_dp
    end type power_result

contains

    pure real(dp) function bad() result(x)
        x = ieee_value(0.0_dp, ieee_quiet_nan)
    end function bad

    pure logical function alpha_ok(alpha)
        real(dp), intent(in) :: alpha           !! Significance level strictly between 0 and 1
        alpha_ok = ieee_is_finite(alpha) .and. alpha > 0.0_dp .and. alpha < 1.0_dp
    end function alpha_ok

    pure integer function alternative_code(alternative) result(code)
        character(len=*), intent(in), optional :: alternative !! 'two-sided', 'larger', or 'smaller'
        code = 0
        if (.not.present(alternative)) return
        select case (trim(adjustl(alternative)))
        case ('two-sided','2s')
            code = 0
        case ('larger')
            code = 1
        case ('smaller')
            code = -1
        case default
            code = 99
        end select
    end function alternative_code

    pure real(dp) function normal_cdf(x) result(v)
        real(dp), intent(in) :: x              !! Normal variate
        v = 0.5_dp*erfc(-x/sqrt2)
    end function normal_cdf

    pure real(dp) function normal_sf(x) result(v)
        real(dp), intent(in) :: x              !! Normal variate
        v = 0.5_dp*erfc(x/sqrt2)
    end function normal_sf

    pure real(dp) function normal_ppf(p) result(x)
        !! Acklam rational approximation with a single Newton correction.
        real(dp), intent(in) :: p              !! Probability in (0,1)
        real(dp), parameter :: a(6)=[-39.69683028665376_dp,220.9460984245205_dp, &
            -275.9285104469687_dp,138.3577518672690_dp,-30.66479806614716_dp,2.506628277459239_dp]
        real(dp), parameter :: b(5)=[-54.47609879822406_dp,161.5858368580409_dp, &
            -155.6989798598866_dp,66.80131188771972_dp,-13.28068155288572_dp]
        real(dp), parameter :: c(6)=[-0.007784894002430293_dp,-0.3223964580411365_dp, &
            -2.400758277161838_dp,-2.549732539343734_dp,4.374664141464968_dp,2.938163982698783_dp]
        real(dp), parameter :: d(4)=[0.007784695709041462_dp,0.3224671290700398_dp, &
            2.445134137142996_dp,3.754408661907416_dp]
        real(dp) :: q,r
        if (p <= 0.0_dp .or. p >= 1.0_dp) then
            x = bad()
            return
        end if
        if (p<0.02425_dp) then
            q=sqrt(-2.0_dp*log(p))
            x=(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/ &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else if (p>0.97575_dp) then
            q=sqrt(-2.0_dp*log(1.0_dp-p))
            x=-(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/ &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else
            q=p-0.5_dp
            r=q*q
            x=(((((a(1)*r+a(2))*r+a(3))*r+a(4))*r+a(5))*r+a(6))*q/ &
                (((((b(1)*r+b(2))*r+b(3))*r+b(4))*r+b(5))*r+1.0_dp)
        end if
        if (abs(x)<30.0_dp) x=x-(normal_cdf(x)-p)*sqrt2pi*exp(0.5_dp*x*x)
    end function normal_ppf

    pure real(dp) function beta_cf(a,b,x) result(h)
        !! Lentz continued fraction for the regularized incomplete beta.
        real(dp), intent(in) :: a,b,x         !! Shape parameters and x in (0,1)
        real(dp), parameter :: tiny = 1.0e-300_dp
        real(dp) :: qab,qap,qam,c,d,aa,delta
        integer :: m,m2
        qab=a+b; qap=a+1.0_dp; qam=a-1.0_dp
        c=1.0_dp; d=1.0_dp-qab*x/qap
        if (abs(d)<tiny) d=tiny
        d=1.0_dp/d; h=d
        do m=1,600
            m2=2*m
            aa=real(m,dp)*(b-real(m,dp))*x/((qam+real(m2,dp))*(a+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<tiny) d=tiny
            c=1.0_dp+aa/c
            if (abs(c)<tiny) c=tiny
            d=1.0_dp/d
            h=h*d*c
            aa=-(a+real(m,dp))*(qab+real(m,dp))*x/((a+real(m2,dp))*(qap+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<tiny) d=tiny
            c=1.0_dp+aa/c
            if (abs(c)<tiny) c=tiny
            d=1.0_dp/d
            delta=d*c
            h=h*delta
            if (abs(delta-1.0_dp)<2.0e-14_dp) exit
        end do
    end function beta_cf

    pure real(dp) function beta_inc(a,b,x) result(p)
        !! I_x(a,b), with symmetry to keep the small tail stable.
        real(dp), intent(in) :: a,b,x         !! Shapes > 0, x in [0,1]
        real(dp) :: bt
        if (x<=0.0_dp) then
            p=0.0_dp
        else if (x>=1.0_dp) then
            p=1.0_dp
        else
            bt=exp(log_gamma(a+b)-log_gamma(a)-log_gamma(b) + a*log(x) + b*log(1.0_dp-x))
            if (x<(a+1.0_dp)/(a+b+2.0_dp)) then
                p=bt*beta_cf(a,b,x)/a
            else
                p=1.0_dp-bt*beta_cf(b,a,1.0_dp-x)/b
            end if
        end if
        p=max(0.0_dp,min(1.0_dp,p))
    end function beta_inc

    pure real(dp) function beta_cc(a,b,x) result(q)
        !! Complementary regularized beta, evaluated without cancellation.
        real(dp), intent(in) :: a,b,x         !! Shapes >0, x in [0,1]
        q=beta_inc(b,a,1.0_dp-x)
    end function beta_cc

    pure real(dp) function gamma_q(a,x) result(q)
        !! Regularized upper incomplete gamma Q(a,x).
        real(dp), intent(in) :: a,x           !! Positive a, x >= 0
        real(dp), parameter :: tiny = 1.0e-300_dp
        real(dp) :: v,c,d,h,an,delta,term,p
        integer :: i
        if (x<=0.0_dp) then
            q=1.0_dp
        else if (x<a+1.0_dp) then
            term=1.0_dp/a
            p=term
            do i=1,1000
                term=term*x/(a+real(i,dp))
                p=p+term
                if (abs(term)<2.0e-15_dp*abs(p)) exit
            end do
            q=1.0_dp-p*exp(-x+a*log(x)-log_gamma(a))
        else
            v=x+1.0_dp-a
            if (abs(v)<tiny) v=tiny
            c=1.0_dp/tiny
            d=1.0_dp/v
            h=d
            do i=1,1000
                an=-real(i,dp)*(real(i,dp)-a)
                v=v+2.0_dp
                d=an*d+v
                if (abs(d)<tiny) d=tiny
                c=v+an/c
                if (abs(c)<tiny) c=tiny
                d=1.0_dp/d
                delta=d*c
                h=h*delta
                if (abs(delta-1.0_dp)<2.0e-14_dp) exit
            end do
            q=exp(-x+a*log(x)-log_gamma(a))*h
        end if
        q=max(0.0_dp,min(1.0_dp,q))
    end function gamma_q

    pure real(dp) function student_isf(alpha,df) result(x)
        !! Student-t upper critical value via monotonically bracketed inversion.
        real(dp), intent(in) :: alpha,df     !! Upper tail alpha, df > 0
        if (alpha>0.5_dp) then
            x=-student_isf_positive(1.0_dp-alpha,df)
        else
            x=student_isf_positive(alpha,df)
        end if
    end function student_isf

    pure real(dp) function student_isf_positive(alpha,df) result(x)
        real(dp), intent(in) :: alpha,df     !! Upper-tail probability <= 0.5, df > 0
        real(dp) :: lo,hi,mid,surv
        integer :: i
        if (alpha>=0.5_dp) then
            x=0.0_dp
            return
        end if
        hi=1.0_dp
        do i=1,300
            surv=0.5_dp*beta_inc(0.5_dp*df,0.5_dp,df/(df+hi*hi))
            if (surv<=alpha) exit
            hi=2.0_dp*hi
        end do
        lo=0.0_dp
        do i=1,68
            mid=(lo+hi)/2.0_dp
            surv=0.5_dp*beta_inc(0.5_dp*df,0.5_dp,df/(df+mid*mid))
            if (surv>alpha) then
                lo=mid
            else
                hi=mid
            end if
            if (hi-lo<2.0e-13_dp*max(1.0_dp,hi)) exit
        end do
        x=(lo+hi)/2.0_dp
    end function student_isf_positive

    pure real(dp) function f_critical(alpha,df1,df2) result(x)
        !! Critical F value: upper tail alpha, numerator df1 and denominator df2.
        real(dp), intent(in) :: alpha,df1,df2
        real(dp) :: lo,hi,mid,tail,y
        integer :: i
        lo=0.0_dp; hi=1.0_dp
        do i=1,300
            y= df1*hi/(df1*hi+df2)
            tail=beta_cc(0.5_dp*df1,0.5_dp*df2,y)
            if (tail<=alpha) exit
            hi=2.0_dp*hi
        end do
        do i=1,85
            mid=(lo+hi)/2.0_dp
            y=df1*mid/(df1*mid+df2)
            tail=beta_cc(0.5_dp*df1,0.5_dp*df2,y)
            if (tail>alpha) then
                lo=mid
            else
                hi=mid
            end if
            if (hi-lo<1.0e-13_dp*max(1.0_dp,hi)) exit
        end do
        x=(lo+hi)/2.0_dp
    end function f_critical

    pure real(dp) function chisq_critical(alpha,df) result(x)
        !! Upper-tail inverse central chi-square via incomplete gamma.
        real(dp), intent(in) :: alpha,df
        real(dp) :: lo,hi,mid
        integer :: i
        hi=max(1.0_dp,df)
        do i=1,300
            if (gamma_q(df/2.0_dp,hi/2.0_dp)<=alpha) exit
            hi=hi*2.0_dp
        end do
        lo=0.0_dp
        do i=1,90
            mid=(lo+hi)/2.0_dp
            if (gamma_q(df/2.0_dp,mid/2.0_dp)>alpha) then
                lo=mid
            else
                hi=mid
            end if
            if (hi-lo<2.0e-13_dp*max(1.0_dp,hi)) exit
        end do
        x=(lo+hi)/2.0_dp
    end function chisq_critical

    pure subroutine poisson_range(lambda,j_start,j_end,p0)
        !! Initialize a central Poisson window, including high noncentralities.
        real(dp), intent(in) :: lambda     !! Poisson mean >= 0
        integer, intent(out) :: j_start,j_end !! Indices retaining negligible discarded mass
        real(dp), intent(out) :: p0         !! Probability at j_start
        real(dp) :: width
        if (lambda<=0.0_dp) then
            j_start=0; j_end=0; p0=1.0_dp
        else
            width=16.0_dp*sqrt(lambda+1.0_dp)+20.0_dp
            j_start=max(0,int(max(0.0_dp,lambda-width)))
            j_end=int(min(0.5_dp*real(huge(1),dp),lambda+width))
            p0=exp(-lambda+real(j_start,dp)*log(lambda)-log_gamma(real(j_start+1,dp)))
        end if
    end subroutine poisson_range

    pure real(dp) function nct_positive(x,df,d,complement) result(p)
        !! F(x;df,d) or SF(x;df,d), x>=0 via two noncentral-beta series.
        !! q_j carries sign(d) and is the odd Gaussian contribution.
        real(dp), intent(in) :: x,df,d     !! x>=0, degrees of freedom, noncentrality
        logical, intent(in) :: complement !! True for survival function
        real(dp) :: lambda,weight,qweight,y,beta1,beta2,part,acc
        integer :: j,j0,jend
        if (x<=0.0_dp) then
            if (complement) then
                p=normal_cdf(d)
            else
                p=normal_cdf(-d)
            end if
            return
        end if
        lambda=0.5_dp*d*d
        call poisson_range(lambda,j0,jend,weight)
        if (abs(d)<tiny(1.0_dp)) then
            qweight=0.0_dp
        else
            qweight=sign(1.0_dp,d)*exp(-lambda+real(j0,dp)*log(lambda) + &
                log(abs(d))-log(sqrt2)-log_gamma(real(j0,dp)+1.5_dp))
        end if
        y=x*x/(df+x*x)
        acc=0.0_dp
        do j=j0,jend
            if (complement) then
                beta1=beta_cc(real(j,dp)+0.5_dp,0.5_dp*df,y)
                beta2=beta_cc(real(j,dp)+1.0_dp,0.5_dp*df,y)
            else
                beta1=beta_inc(real(j,dp)+0.5_dp,0.5_dp*df,y)
                beta2=beta_inc(real(j,dp)+1.0_dp,0.5_dp*df,y)
            end if
            part=weight*beta1+qweight*beta2
            acc=acc+part
            if (lambda>0.0_dp) then
                weight=weight*lambda/real(j+1,dp)
                qweight=qweight*lambda/(real(j,dp)+1.5_dp)
            end if
        end do
        if (complement) then
            p=0.5_dp*acc
        else
            p=normal_cdf(-d)+0.5_dp*acc
        end if
        p=max(0.0_dp,min(1.0_dp,p))
    end function nct_positive

    pure real(dp) function nct_cdf(x,df,d) result(p)
        real(dp), intent(in) :: x,df,d     !! Statistic, degrees of freedom, noncentrality
        if (x>=0.0_dp) then
            p=nct_positive(x,df,d,.false.)
        else
            p=nct_positive(-x,df,-d,.true.)
        end if
    end function nct_cdf

    pure real(dp) function nct_sf(x,df,d) result(p)
        real(dp), intent(in) :: x,df,d     !! Statistic, degrees of freedom, noncentrality
        if (x>=0.0_dp) then
            p=nct_positive(x,df,d,.true.)
        else
            p=nct_positive(-x,df,-d,.false.)
        end if
    end function nct_sf

    pure real(dp) function ncf_sf(x,df1,df2,nc) result(p)
        real(dp), intent(in) :: x,df1,df2,nc !! F value, dfs, noncentrality
        real(dp) :: y,weight,lambda,acc
        integer :: j,j0,jend
        lambda=nc/2.0_dp
        call poisson_range(lambda,j0,jend,weight)
        y=df1*x/(df1*x+df2)
        acc=0.0_dp
        do j=j0,jend
            acc=acc+weight*beta_cc(0.5_dp*df1+real(j,dp),0.5_dp*df2,y)
            if (lambda>0.0_dp) weight=weight*lambda/real(j+1,dp)
        end do
        p=min(1.0_dp,max(0.0_dp,acc))
    end function ncf_sf

    pure real(dp) function f_distribution_sf(x,df1,df2) result(p)
        !! Central F survival function, numerator/denominator degrees of freedom.
        real(dp), intent(in) :: x             !! Nonnegative F statistic
        real(dp), intent(in) :: df1           !! Numerator degrees of freedom >0
        real(dp), intent(in) :: df2           !! Denominator degrees of freedom >0
        if (x<=0.0_dp) then
            p=1.0_dp
        else
            p=beta_cc(df1/2.0_dp,df2/2.0_dp,df1*x/(df1*x+df2))
        end if
    end function f_distribution_sf

    pure real(dp) function noncentral_f_cdf(x,df1,df2,nc) result(p)
        !! Stable Poisson-mixture CDF of noncentral F, including nc=0.
        real(dp), intent(in) :: x             !! F statistic
        real(dp), intent(in) :: df1           !! Numerator degrees of freedom >0
        real(dp), intent(in) :: df2           !! Denominator degrees of freedom >0
        real(dp), intent(in) :: nc            !! Noncentrality parameter >=0
        real(dp) :: y,weight,lambda,acc
        integer :: j,j0,jend
        if (x<=0.0_dp) then
            p=0.0_dp
            return
        end if
        if (nc<0.0_dp .or. df1<=0.0_dp .or. df2<=0.0_dp) then
            p=bad()
            return
        end if
        lambda=nc/2.0_dp
        call poisson_range(lambda,j0,jend,weight)
        y=df1*x/(df1*x+df2)
        acc=0.0_dp
        do j=j0,jend
            acc=acc+weight*beta_inc(df1/2.0_dp+real(j,dp),df2/2.0_dp,y)
            if (lambda>0.0_dp) weight=weight*lambda/real(j+1,dp)
        end do
        p=min(1.0_dp,max(0.0_dp,acc))
    end function noncentral_f_cdf

    pure real(dp) function noncentral_f_ppf(q,df1,df2,nc) result(x)
        !! Lower-tail inverse noncentral F, used for one-way equivalence tests.
        real(dp), intent(in) :: q             !! Probability in (0,1)
        real(dp), intent(in) :: df1           !! Numerator degrees of freedom >0
        real(dp), intent(in) :: df2           !! Denominator degrees of freedom >0
        real(dp), intent(in) :: nc            !! Noncentrality parameter >=0
        real(dp) :: lo,hi,mid
        integer :: j
        if (q<=0.0_dp) then
            x=0.0_dp
            return
        end if
        if (q>=1.0_dp .or. df1<=0.0_dp .or. df2<=0.0_dp .or. nc<0.0_dp) then
            x=bad()
            return
        end if
        lo=0.0_dp
        hi=1.0_dp
        do j=1,180
            if (noncentral_f_cdf(hi,df1,df2,nc)>=q) exit
            hi=hi*2.0_dp
        end do
        do j=1,95
            mid=0.5_dp*(lo+hi)
            if (noncentral_f_cdf(mid,df1,df2,nc)<q) then
                lo=mid
            else
                hi=mid
            end if
            if (hi-lo<4.0e-14_dp*max(1.0_dp,hi)) exit
        end do
        x=0.5_dp*(lo+hi)
    end function noncentral_f_ppf

    pure real(dp) function ncx2_sf(x,df,nc) result(p)
        real(dp), intent(in) :: x,df,nc     !! Chi-square variate, df, noncentrality
        real(dp) :: weight,lambda,acc
        integer :: j,j0,jend
        lambda=nc/2.0_dp
        call poisson_range(lambda,j0,jend,weight)
        acc=0.0_dp
        do j=j0,jend
            acc=acc+weight*gamma_q(0.5_dp*df+real(j,dp),0.5_dp*x)
            if (lambda>0.0_dp) weight=weight*lambda/real(j+1,dp)
        end do
        p=min(1.0_dp,max(0.0_dp,acc))
    end function ncx2_sf

    pure real(dp) function normal_power(effect_size,nobs,alpha,alternative,sigma) result(p)
        !! One-sample normal-test power; sigma is alternative/null standard-deviation ratio.
        real(dp), intent(in) :: effect_size  !! Standardized mean difference
        real(dp), intent(in) :: nobs         !! Effective sample size >0
        real(dp), intent(in) :: alpha        !! Type-I error probability in (0,1)
        character(len=*), intent(in), optional :: alternative !! 'two-sided', 'larger', 'smaller'
        real(dp), intent(in), optional :: sigma !! Alternative/null sd ratio, default 1
        real(dp) :: d,sig,critical,tail
        integer :: alternative_type
        p=bad()
        alternative_type=alternative_code(alternative)
        if (alternative_type==99 .or. .not.alpha_ok(alpha)) return
        if (.not.ieee_is_finite(effect_size) .or. .not.ieee_is_finite(nobs)) return
        if (nobs<=0.0_dp) return
        sig=1.0_dp
        if (present(sigma)) sig=sigma
        if (.not.ieee_is_finite(sig)) return
        if (sig<=0.0_dp) return
        d=effect_size*sqrt(nobs)/sig
        tail=alpha
        if (alternative_type==0) tail=alpha/2.0_dp
        critical=normal_ppf(1.0_dp-tail)
        p=0.0_dp
        if (alternative_type>=0) p=p+normal_sf(critical-d)
        if (alternative_type<=0) p=p+normal_cdf(-critical-d)
        p=max(0.0_dp,min(1.0_dp,p))
    end function normal_power

    pure real(dp) function normal_ind_power(effect_size,nobs1,alpha,ratio,alternative,ddof) result(p)
        !! Normal two-sample test with ratio=nobs2/nobs1; ratio=0 is one sample.
        real(dp), intent(in) :: effect_size   !! Standardized difference
        real(dp), intent(in) :: nobs1         !! First sample size
        real(dp), intent(in) :: alpha         !! Significance level
        real(dp), intent(in), optional :: ratio !! Second/first allocation, default 1
        character(len=*), intent(in), optional :: alternative !! Tail
        real(dp), intent(in), optional :: ddof !! Effective df correction, default 0
        real(dp) :: r,n2,n_eff,nd
        p=bad()
        r=1.0_dp
        if (present(ratio)) r=ratio
        nd=0.0_dp
        if (present(ddof)) nd=ddof
        if (.not.ieee_is_finite(r) .or. .not.ieee_is_finite(nd) .or. .not.ieee_is_finite(nobs1)) return
        if (nobs1<=nd .or. nd<0.0_dp .or. r<0.0_dp) return
        if (r<=0.0_dp) then
            n_eff=nobs1-nd
        else
            n2=r*nobs1
            if (n2<=nd) return
            n_eff=1.0_dp/(1.0_dp/(nobs1-nd)+1.0_dp/(n2-nd))
        end if
        p=normal_power(effect_size,n_eff,alpha,alternative)
    end function normal_ind_power

    pure real(dp) function ttest_power(effect_size,nobs,alpha,df,alternative) result(p)
        !! One-sample/paired t test using a noncentral t distribution.
        real(dp), intent(in) :: effect_size  !! Cohen's d
        real(dp), intent(in) :: nobs         !! Effective number of observations
        real(dp), intent(in) :: alpha        !! Type-I error probability
        real(dp), intent(in), optional :: df !! Degrees of freedom, default nobs-1
        character(len=*), intent(in), optional :: alternative !! Tail
        real(dp) :: degrees,delta,crit,tail
        integer :: alternative_type
        p=bad()
        alternative_type=alternative_code(alternative)
        if (alternative_type==99 .or. .not.alpha_ok(alpha)) return
        if (.not.ieee_is_finite(effect_size) .or. .not.ieee_is_finite(nobs)) return
        degrees=nobs-1.0_dp
        if (present(df)) degrees=df
        if (nobs<=0.0_dp .or. .not.ieee_is_finite(degrees)) return
        if (degrees<=0.0_dp) return
        delta=effect_size*sqrt(nobs)
        tail=alpha
        if (alternative_type==0) tail=alpha/2.0_dp
        crit=student_isf(tail,degrees)
        p=0.0_dp
        if (alternative_type>=0) p=p+nct_sf(crit,degrees,delta)
        if (alternative_type<=0) p=p+nct_cdf(-crit,degrees,delta)
        p=max(0.0_dp,min(1.0_dp,p))
    end function ttest_power

    pure real(dp) function ttest_ind_power(effect_size,nobs1,alpha,ratio,df,alternative) result(p)
        !! Pooled-variance two-sample t test.
        real(dp), intent(in) :: effect_size   !! Standardized mean difference
        real(dp), intent(in) :: nobs1         !! First sample size
        real(dp), intent(in) :: alpha         !! Significance level
        real(dp), intent(in), optional :: ratio !! nobs2/nobs1, default 1
        real(dp), intent(in), optional :: df !! Optional pooled df override
        character(len=*), intent(in), optional :: alternative !! Tail
        real(dp) :: r,nobs2,n_eff,degrees
        p=bad()
        r=1.0_dp
        if (present(ratio)) r=ratio
        if (.not.ieee_is_finite(r) .or. .not.ieee_is_finite(nobs1)) return
        if (r<=0.0_dp .or. nobs1<=0.0_dp) return
        nobs2=r*nobs1
        n_eff=nobs1*nobs2/(nobs1+nobs2)
        degrees=nobs1+nobs2-2.0_dp
        if (present(df)) degrees=df
        p=ttest_power(effect_size,n_eff,alpha,degrees,alternative)
    end function ttest_ind_power

    pure real(dp) function ftest_power(effect_size,df2,df1,alpha,ncc) result(p)
        !! Generic F power. Statsmodels API order: denominator df2 before numerator df1.
        real(dp), intent(in) :: effect_size !! Cohen's f
        real(dp), intent(in) :: df2         !! Denominator degrees of freedom
        real(dp), intent(in) :: df1         !! Numerator degrees of freedom
        real(dp), intent(in) :: alpha       !! Significance level
        integer, intent(in), optional :: ncc !! Noncentrality df adjustment, default 1
        integer :: offset
        real(dp) :: critical,noncentrality
        p=bad()
        offset=1
        if (present(ncc)) offset=ncc
        if (.not.alpha_ok(alpha)) return
        if (.not.ieee_is_finite(effect_size) .or. .not.ieee_is_finite(df1) .or. .not.ieee_is_finite(df2)) return
        if (df1<=0.0_dp .or. df2<=0.0_dp) return
        if (df2+df1+real(offset,dp)<=0.0_dp) return
        critical=f_critical(alpha,df1,df2)
        noncentrality=effect_size**2*(df2+df1+real(offset,dp))
        p=ncf_sf(critical,df1,df2,noncentrality)
    end function ftest_power

    pure real(dp) function ftest_anova_power(effect_size,nobs,alpha,k_groups) result(p)
        !! Balanced one-way ANOVA with k_groups groups and nobs total observations.
        real(dp), intent(in) :: effect_size  !! Cohen's f
        real(dp), intent(in) :: nobs         !! Total sample size
        real(dp), intent(in) :: alpha        !! Significance level
        integer, intent(in), optional :: k_groups !! Groups, default 2
        integer :: k
        real(dp) :: df1,df2,critical
        p=bad()
        k=2
        if (present(k_groups)) k=k_groups
        if (k<2 .or. .not.alpha_ok(alpha)) return
        if (.not.ieee_is_finite(effect_size) .or. .not.ieee_is_finite(nobs)) return
        if (nobs<=real(k,dp)) return
        df1=real(k-1,dp)
        df2=nobs-real(k,dp)
        critical=f_critical(alpha,df1,df2)
        p=ncf_sf(critical,df1,df2,effect_size**2*nobs)
    end function ftest_anova_power

    pure real(dp) function gof_chisquare_power(effect_size,nobs,alpha,n_bins,ddof) result(p)
        !! Chi-square GOF power from a noncentral chi-square distribution.
        real(dp), intent(in) :: effect_size   !! Cohen's w
        real(dp), intent(in) :: nobs          !! Sample size
        real(dp), intent(in) :: alpha         !! Significance level
        integer, intent(in) :: n_bins        !! Number of categories >1
        integer, intent(in), optional :: ddof !! Consumed degrees of freedom, default 0
        integer :: correction
        real(dp) :: df,critical
        p=bad()
        correction=0
        if (present(ddof)) correction=ddof
        df=real(n_bins-1-correction,dp)
        if (df<=0.0_dp .or. .not.alpha_ok(alpha)) return
        if (.not.ieee_is_finite(effect_size) .or. .not.ieee_is_finite(nobs)) return
        if (nobs<=0.0_dp) return
        critical=chisq_critical(alpha,df)
        p=ncx2_sf(critical,df,effect_size**2*nobs)
    end function gof_chisquare_power

    function solve_nobs(method,effect_size,target_power,alpha,ratio,alternative,k_groups,df1,ncc,n_bins,ddof) result(out)
        !! Monotone bracketed root find for sample size / F denominator df.
        integer, intent(in) :: method       !! 1 one-sample t, 2 independent t, 3 z, 4 ANOVA, 5 F, 6 GOF
        real(dp), intent(in) :: effect_size !! Standardized effect size
        real(dp), intent(in) :: target_power !! Desired statistical power in (0,1)
        real(dp), intent(in) :: alpha       !! Significance level
        real(dp), intent(in) :: ratio       !! Allocation for independent tests
        character(len=*), intent(in) :: alternative !! Tail choice
        integer, intent(in) :: k_groups,ncc,n_bins !! Model-specific dimensions
        real(dp), intent(in) :: df1,ddof    !! F numerator df and normal test correction
        type(power_result) :: out
        real(dp) :: lo,hi,mid,p_lo,p_hi,p_mid
        integer :: i
        out%target_power=target_power
        if (.not.alpha_ok(alpha) .or. .not.ieee_is_finite(target_power) .or. &
            .not.ieee_is_finite(effect_size)) then
            out%message='Power, alpha, and effect size must be finite and in range'
            return
        end if
        if (target_power<=0.0_dp .or. target_power>=1.0_dp .or. abs(effect_size)<tiny(1.0_dp)) then
            out%message='target_power must be in (0,1), effect_size nonzero'
            return
        end if
        if (alternative_code(alternative)==99) then
            out%message='Unknown test alternative'
            return
        end if
        if (method==2 .or. method==3) then
            if (.not.ieee_is_finite(ratio) .or. ratio<0.0_dp .or. &
                (method==2 .and. ratio<=0.0_dp)) then
                out%message='Invalid allocation ratio'
                return
            end if
        end if
        if (method==3 .and. ddof<0.0_dp) then
            out%message='ddof must be nonnegative'
            return
        end if
        if (method==4 .and. k_groups<2) then
            out%message='ANOVA requires at least two groups'
            return
        end if
        if (method==5 .and. df1<=0.0_dp) then
            out%message='Numerator degrees of freedom must be positive'
            return
        end if
        if (method==6 .and. n_bins-1-ncc<=0) then
            out%message='At least two GOF cells required'
            return
        end if
        if (method<=3 .and. alternative/='two-sided' .and. alternative/='2s') then
            if ((alternative=='larger' .and. effect_size<0.0_dp) .or. &
                (alternative=='smaller' .and. effect_size>0.0_dp)) then
                out%message='Effect direction opposes the specified one-sided rejection region'
                return
            end if
        end if
        select case (method)
        case (1)
            lo=2.0_dp
        case (2)
            lo=max(2.0_dp,2.0_dp/ratio)
        case (3)
            lo=1.0_dp+ddof
            if (ratio>0.0_dp) lo=max(lo,(1.0_dp+ddof)/ratio)
        case (4)
            lo=real(k_groups,dp)+1.0_dp
        case (5)
            lo=1.0_dp
        case (6)
            lo=1.0_dp
        case default
            out%message='Unknown model'
            return
        end select
        p_lo=evaluate_nobs(method,lo,effect_size,alpha,ratio,alternative,k_groups,df1,ncc,n_bins,ddof)
        if (.not.ieee_is_finite(p_lo)) then
            out%message='Invalid model parameters for power computation'
            return
        end if
        if (target_power<p_lo) then
            out%message='Target power falls below power at minimum sample size'
            return
        end if
        if (abs(target_power-p_lo)<2.0e-13_dp) then
            out%value=lo
            out%achieved_power=p_lo
            out%message='OK'
            out%status=0
            return
        end if
        hi=2.0_dp*lo
        do i=1,90
            p_hi=evaluate_nobs(method,hi,effect_size,alpha,ratio,alternative,k_groups,df1,ncc,n_bins,ddof)
            if (.not.ieee_is_finite(p_hi)) exit
            if (p_hi>=target_power) exit
            hi=hi*2.0_dp
            if (hi>1.0e7_dp) exit
        end do
        if (.not.ieee_is_finite(p_hi)) then
            out%message='Could not evaluate power at sample-size bracket'
            return
        end if
        if (p_hi<target_power) then
            out%message='Target power not reached below maximum supported sample size'
            return
        end if
        do i=1,65
            mid=0.5_dp*(lo+hi)
            p_mid=evaluate_nobs(method,mid,effect_size,alpha,ratio,alternative,k_groups,df1,ncc,n_bins,ddof)
            if (.not.ieee_is_finite(p_mid)) exit
            if (p_mid<target_power) then
                lo=mid
            else
                hi=mid
            end if
            if (abs(hi-lo)<2.0e-10_dp*max(1.0_dp,hi)) exit
        end do
        out%iterations=i
        if (.not.ieee_is_finite(p_mid)) then
            out%message='Numerical error during root finding'
            return
        end if
        out%value=0.5_dp*(lo+hi)
        out%achieved_power=evaluate_nobs(method,out%value,effect_size,alpha,ratio, &
            alternative,k_groups,df1,ncc,n_bins,ddof)
        out%status=0
        out%message='OK'
    end function solve_nobs

    pure real(dp) function evaluate_nobs(method,nobs,effect,alpha,ratio,alternative,k,df1,ncc,n_bins,ddof) result(p)
        integer, intent(in) :: method        !! Model code 1--6
        real(dp), intent(in) :: nobs,effect,alpha,ratio,df1,ddof
        character(len=*), intent(in) :: alternative
        integer, intent(in) :: k,ncc,n_bins
        select case (method)
        case (1)
            p=ttest_power(effect,nobs,alpha,alternative=alternative)
        case (2)
            p=ttest_ind_power(effect,nobs,alpha,ratio=ratio,alternative=alternative)
        case (3)
            p=normal_ind_power(effect,nobs,alpha,ratio=ratio,alternative=alternative,ddof=ddof)
        case (4)
            p=ftest_anova_power(effect,nobs,alpha,k_groups=k)
        case (5)
            p=ftest_power(effect,nobs,df1,alpha,ncc=ncc)
        case (6)
            p=gof_chisquare_power(effect,nobs,alpha,n_bins=n_bins,ddof=ncc)
        case default
            p=bad()
        end select
    end function evaluate_nobs

    function tt_solve_power(effect_size,target_power,alpha,alternative) result(res)
        !! Continuous nobs solving TTestPower.power(effect_size,nobs,alpha)=target_power.
        real(dp), intent(in) :: effect_size,target_power,alpha
        character(len=*), intent(in), optional :: alternative
        type(power_result) :: res
        character(len=:), allocatable :: alt
        alt='two-sided'
        if (present(alternative)) alt=alternative
        res=solve_nobs(1,effect_size,target_power,alpha,1.0_dp,alt,2,1.0_dp,0,2,0.0_dp)
    end function tt_solve_power

    function tt_ind_solve_power(effect_size,target_power,alpha,ratio,alternative) result(res)
        !! Continuous first-group nobs for a pooled two-sample t test.
        real(dp), intent(in) :: effect_size,target_power,alpha
        real(dp), intent(in), optional :: ratio
        character(len=*), intent(in), optional :: alternative
        type(power_result) :: res
        real(dp) :: r
        character(len=:), allocatable :: alt
        r=1.0_dp
        if (present(ratio)) r=ratio
        alt='two-sided'
        if (present(alternative)) alt=alternative
        res=solve_nobs(2,effect_size,target_power,alpha,r,alt,2,1.0_dp,0,2,0.0_dp)
    end function tt_ind_solve_power

    function zt_ind_solve_power(effect_size,target_power,alpha,ratio,alternative,ddof) result(res)
        !! Continuous first-group nobs for normal test (ratio=0: one sample).
        real(dp), intent(in) :: effect_size,target_power,alpha
        real(dp), intent(in), optional :: ratio,ddof
        character(len=*), intent(in), optional :: alternative
        type(power_result) :: res
        real(dp) :: r,nd
        character(len=:), allocatable :: alt
        r=1.0_dp
        if (present(ratio)) r=ratio
        nd=0.0_dp
        if (present(ddof)) nd=ddof
        alt='two-sided'
        if (present(alternative)) alt=alternative
        res=solve_nobs(3,effect_size,target_power,alpha,r,alt,2,1.0_dp,0,2,nd)
    end function zt_ind_solve_power

    function ftest_anova_solve_power(effect_size,target_power,alpha,k_groups) result(res)
        !! Continuous total nobs for balanced one-way ANOVA.
        real(dp), intent(in) :: effect_size,target_power,alpha
        integer, intent(in), optional :: k_groups
        type(power_result) :: res
        integer :: k
        k=2
        if (present(k_groups)) k=k_groups
        res=solve_nobs(4,effect_size,target_power,alpha,1.0_dp,'two-sided',k,1.0_dp,0,2,0.0_dp)
    end function ftest_anova_solve_power

    function ftest_solve_df2(effect_size,target_power,alpha,df1,ncc) result(res)
        !! Continuous denominator df2 for FTestPower; nobs=df2+df1+ncc.
        real(dp), intent(in) :: effect_size,target_power,alpha,df1
        integer, intent(in), optional :: ncc
        type(power_result) :: res
        integer :: offset
        offset=1
        if (present(ncc)) offset=ncc
        res=solve_nobs(5,effect_size,target_power,alpha,1.0_dp,'two-sided',2,df1,offset,2,0.0_dp)
    end function ftest_solve_df2

    function gof_chisquare_solve_power(effect_size,target_power,alpha,n_bins,ddof) result(res)
        !! Continuous total nobs for chi-square goodness-of-fit power.
        real(dp), intent(in) :: effect_size,target_power,alpha
        integer, intent(in) :: n_bins
        integer, intent(in), optional :: ddof
        type(power_result) :: res
        integer :: offset
        offset=0
        if (present(ddof)) offset=ddof
        res=solve_nobs(6,effect_size,target_power,alpha,1.0_dp,'two-sided',2,1.0_dp,offset,n_bins,0.0_dp)
    end function gof_chisquare_solve_power

end module statsmodels_power
