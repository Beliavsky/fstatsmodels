! SPDX-License-Identifier: MIT
! Independent Hotelling T-squared tests and multivariate mean confidence intervals.
! Matches the statistical conventions of statsmodels.stats.multivariate 0.14.6.
module statsmodels_multivariate_mean
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_beta, only : betainc, betaincinv
    use scifort_student_t, only : t_isf
    implicit none
    private
    integer, parameter :: dp=real64
    public :: hotelling_t2_results, mvmean_confint_results
    public :: test_mvmean, test_mvmean_2indep
    public :: test_mvmean_fromstats, test_mvmean_2indep_fromstats
    public :: confint_mvmean, confint_mvmean_fromstats
    public :: hotelling_region_contains

    type :: hotelling_t2_results
        !! F transformation of Hotelling's T^2, and a confidence ellipsoid.
        real(dp) :: t2 = 0.0_dp            !! untransformed T^2 statistic
        real(dp) :: statistic = 0.0_dp     !! F statistic
        real(dp) :: pvalue = 1.0_dp       !! F survival probability
        real(dp) :: df(2) = 0.0_dp        !! numerator and denominator degrees of freedom
        real(dp) :: alpha = 0.05_dp       !! ellipsoid significance level
        real(dp) :: critical_t2 = 0.0_dp  !! ellipsoid boundary, squared Mahalanobis units
        real(dp), allocatable :: mean(:)        !! estimated mean or mean difference
        real(dp), allocatable :: cov_mean(:,:)  !! covariance of estimated mean or difference
        integer :: status = 1            !! 0 success; 1 shape/alpha; 2 non-PD; 3 numerical
        character(len=180) :: message = 'Not calculated'
    end type hotelling_t2_results

    type :: mvmean_confint_results
        !! Confidence intervals for rows of a linear contrast of a mean vector.
        real(dp), allocatable :: lower(:)   !! lower bounds
        real(dp), allocatable :: upper(:)   !! upper bounds
        real(dp), allocatable :: values(:)  !! contrast estimates
        real(dp) :: critical_value = 0.0_dp !! t or F upper-tail critical value
        real(dp) :: alpha = 0.05_dp         !! significance level
        logical :: simultaneous = .false.  !! Scheffe/Hotelling simultaneous intervals
        integer :: status = 1
        character(len=180) :: message = 'Not calculated'
    end type mvmean_confint_results

contains

    function test_mvmean(data,mean_null,alpha) result(res)
        !! One-sample Hotelling T^2 for H0: E(data) = mean_null, default zero.
        real(dp), intent(in) :: data(:,:)           !! observations by variables (n,p)
        real(dp), optional, intent(in) :: mean_null(:) !! null mean vector (p)
        real(dp), optional, intent(in) :: alpha      !! region significance, default 0.05
        type(hotelling_t2_results) :: res
        real(dp), allocatable :: mu(:),s(:,:)
        integer :: n,p
        n=size(data,1)
        p=size(data,2)
        if (n <= p .or. p < 1) then
            res%message='Require n>p and at least one variable'
            return
        end if
        if (.not. all(ieee_is_finite(data))) then
            res%message='Data must be finite'
            return
        end if
        if (present(mean_null)) then
            if (size(mean_null) /= p) then
                res%message='Null mean size must match number of variables'
                return
            end if
        end if
        call sample_mean_cov(data,mu,s,.true.)
        res=test_mvmean_fromstats(mu,s,n,mean_null,alpha)
    end function test_mvmean

    function test_mvmean_fromstats(mean,cov,nobs,mean_null,alpha) result(res)
        !! One-sample test with unbiased sample covariance (ddof=1).
        real(dp), intent(in) :: mean(:)            !! sample mean (p)
        real(dp), intent(in) :: cov(:,:)           !! unbiased sample covariance (p,p)
        integer, intent(in) :: nobs                !! number of observations, n>p
        real(dp), optional, intent(in) :: mean_null(:) !! null mean (p), default zeros
        real(dp), optional, intent(in) :: alpha    !! significance level for confidence ellipsoid
        type(hotelling_t2_results) :: res
        real(dp), allocatable :: difference(:), l(:,:)
        real(dp) :: q, factor, level
        integer :: p
        logical :: ok
        p=size(mean)
        if (p < 1 .or. nobs <= p .or. any(shape(cov) /= [p,p])) then
            res%message='Require mean (p), covariance (p,p), and nobs>p'
            return
        end if
        if (present(mean_null)) then
            if (size(mean_null)/=p) then
                res%message='Null mean size does not match p'
                return
            end if
            if (.not. all(ieee_is_finite(mean_null))) then
                res%message='Null mean must be finite'
                return
            end if
        end if
        level=0.05_dp
        if (present(alpha)) level=alpha
        if (.not. ieee_is_finite(level)) then
            res%message='Significance level must be finite'
            return
        end if
        if (level <= 0.0_dp .or. level >= 1.0_dp .or. .not. all(ieee_is_finite(mean))) then
            res%message='Require finite mean and alpha in (0,1)'
            return
        end if
        call lower_cholesky(cov,l,ok)
        if (.not. ok) then
            res%status=2
            res%message='Sample covariance must be symmetric and positive definite'
            return
        end if
        difference=mean
        if (present(mean_null)) difference=difference-mean_null
        call quadratic_form_solve(l,difference,q)
        res%t2=real(nobs,dp)*max(0.0_dp,q)
        res%df=[real(p,dp),real(nobs-p,dp)]
        factor=real(nobs-p,dp)/real((nobs-1)*p,dp)
        res%statistic=res%t2*factor
        res%pvalue=f_tail(res%statistic,res%df(1),res%df(2))
        res%alpha=level
        res%critical_t2=f_critical(level,res%df(1),res%df(2))/factor
        res%mean=mean
        res%cov_mean=cov/real(nobs,dp)
        if (.not. ieee_is_finite(res%statistic) .or. .not. ieee_is_finite(res%pvalue) .or. &
            .not. ieee_is_finite(res%critical_t2)) then
            res%status=3
            res%message='Hotelling test produced a nonfinite result'
            return
        end if
        res%status=0
        res%message='OK'
    end function test_mvmean_fromstats

    function test_mvmean_2indep(data1,data2,alpha) result(res)
        !! Equal-covariance Hotelling test of H0: E(data1) = E(data2).
        real(dp), intent(in) :: data1(:,:)        !! sample 1, rows by variables
        real(dp), intent(in) :: data2(:,:)        !! sample 2, rows by variables
        real(dp), optional, intent(in) :: alpha    !! confidence ellipsoid significance
        type(hotelling_t2_results) :: res
        real(dp), allocatable :: m1(:),m2(:),s1(:,:),s2(:,:)
        integer :: n1,n2,p
        n1=size(data1,1)
        n2=size(data2,1)
        p=size(data1,2)
        if (p < 1 .or. size(data2,2) /= p .or. n1 < 2 .or. n2 < 2 .or. n1+n2 <= p+1) then
            res%message='Require equal positive variable counts, n1,n2>=2, n1+n2>p+1'
            return
        end if
        if (.not. all(ieee_is_finite(data1)) .or. .not. all(ieee_is_finite(data2))) then
            res%message='Both samples must be finite'
            return
        end if
        call sample_mean_cov(data1,m1,s1,.true.)
        call sample_mean_cov(data2,m2,s2,.true.)
        res=test_mvmean_2indep_fromstats(m1,s1,n1,m2,s2,n2,alpha)
    end function test_mvmean_2indep

    function test_mvmean_2indep_fromstats(mean1,cov1,nobs1,mean2,cov2,nobs2,alpha) result(res)
        !! Two-independent-sample test using unbiased group covariances (ddof=1).
        real(dp), intent(in) :: mean1(:)          !! sample 1 mean (p)
        real(dp), intent(in) :: cov1(:,:)         !! sample 1 unbiased covariance (p,p)
        integer, intent(in) :: nobs1              !! sample 1 size >=2
        real(dp), intent(in) :: mean2(:)          !! sample 2 mean (p)
        real(dp), intent(in) :: cov2(:,:)         !! sample 2 unbiased covariance (p,p)
        integer, intent(in) :: nobs2              !! sample 2 size >=2
        real(dp), optional, intent(in) :: alpha    !! ellipsoid significance
        type(hotelling_t2_results) :: res
        real(dp), allocatable :: cov(:,:),l(:,:),m(:)
        real(dp) :: q, factor, level
        integer :: p,nt
        logical :: ok
        p=size(mean1)
        nt=nobs1+nobs2
        if (p < 1 .or. size(mean2)/=p .or. any(shape(cov1)/=[p,p]) .or. &
            any(shape(cov2)/=[p,p]) .or. nobs1<2 .or. nobs2<2 .or. nt<=p+1) then
            res%message='Require matching means/covariances, n1,n2>=2 and n1+n2>p+1'
            return
        end if
        level=0.05_dp
        if (present(alpha)) level=alpha
        if (.not. ieee_is_finite(level) .or. level<=0.0_dp .or. level>=1.0_dp .or. &
            .not. all(ieee_is_finite(mean1)) .or. .not. all(ieee_is_finite(mean2))) then
            res%message='Require finite means and alpha in (0,1)'
            return
        end if
        ! Each group may be rank deficient, but the pooled covariance must be SPD.
        if (.not. symmetric_finite(cov1) .or. .not. symmetric_finite(cov2)) then
            res%status=2
            res%message='Both covariance matrices must be finite and symmetric'
            return
        end if
        cov=(real(nobs1-1,dp)*cov1+real(nobs2-1,dp)*cov2)/real(nt-2,dp)
        call lower_cholesky(cov,l,ok)
        if (.not. ok) then
            res%status=2
            res%message='Pooled covariance must be positive definite'
            return
        end if
        m=mean1-mean2
        call quadratic_form_solve(l,m,q)
        res%t2=(real(nobs1,dp)/real(nt,dp))*real(nobs2,dp)*max(0.0_dp,q)
        res%df=[real(p,dp),real(nt-1-p,dp)]
        factor=real(nt-p-1,dp)/real((nt-2)*p,dp)
        res%statistic=res%t2*factor
        res%pvalue=f_tail(res%statistic,res%df(1),res%df(2))
        res%alpha=level
        res%critical_t2=f_critical(level,res%df(1),res%df(2))/factor
        res%mean=m
        res%cov_mean=cov*(real(nt,dp)/(real(nobs1,dp)*real(nobs2,dp)))
        if (.not. ieee_is_finite(res%statistic) .or. .not. ieee_is_finite(res%pvalue) .or. &
            .not. ieee_is_finite(res%critical_t2)) then
            res%status=3
            res%message='Hotelling test produced a nonfinite result'
            return
        end if
        res%status=0
        res%message='OK'
    end function test_mvmean_2indep_fromstats

    function hotelling_region_contains(fit,candidate) result(inside)
        !! Whether a proposed true mean/difference lies inside fit's confidence ellipsoid.
        type(hotelling_t2_results), intent(in) :: fit !! fitted test with saved ellipsoid
        real(dp), intent(in) :: candidate(:)          !! proposed mean/difference (p)
        logical :: inside
        real(dp), allocatable :: l(:,:)
        real(dp) :: q
        logical :: ok
        inside=.false.
        if (fit%status /= 0 .or. .not. allocated(fit%mean) .or. &
            .not. allocated(fit%cov_mean)) return
        if (size(candidate)/=size(fit%mean)) return
        if (.not. all(ieee_is_finite(candidate))) return
        call lower_cholesky(fit%cov_mean,l,ok)
        if (.not. ok) return
        call quadratic_form_solve(l,candidate-fit%mean,q)
        inside=q<=fit%critical_t2
    end function hotelling_region_contains

    function confint_mvmean(data,lin_transf,alpha,simult) result(res)
        !! Pointwise or simultaneous CIs for multivariate mean contrasts.
        real(dp), intent(in) :: data(:,:)           !! sample observations (n,p)
        real(dp), optional, intent(in) :: lin_transf(:,:) !! contrast matrix (m,p)
        real(dp), optional, intent(in) :: alpha      !! significance, default 0.05
        logical, optional, intent(in) :: simult      !! simultaneous Hotelling/Scheffe region
        type(mvmean_confint_results) :: res
        real(dp), allocatable :: m(:),s(:,:)
        integer :: n,p
        n=size(data,1)
        p=size(data,2)
        if (p<1 .or. n<2) then
            res%message='Require n>=2 and at least one variable'
            return
        end if
        if (.not. all(ieee_is_finite(data))) then
            res%message='Data must be finite'
            return
        end if
        ! statsmodels uses ddof=0 for raw-data mean confidence intervals.
        call sample_mean_cov(data,m,s,.false.)
        res=confint_mvmean_fromstats(m,s,n,lin_transf,alpha,simult)
    end function confint_mvmean

    function confint_mvmean_fromstats(mean,cov,nobs,lin_transf,alpha,simult) result(res)
        !! statsmodels-compatible mean contrasts, with population covariance (ddof=0).
        real(dp), intent(in) :: mean(:)            !! mean vector (p)
        real(dp), intent(in) :: cov(:,:)           !! covariance with denominator nobs (p,p)
        integer, intent(in) :: nobs                !! sample size >=2
        real(dp), optional, intent(in) :: lin_transf(:,:) !! linear contrast (m,p)
        real(dp), optional, intent(in) :: alpha    !! significance level
        logical, optional, intent(in) :: simult    !! if true, simultaneous multivariate CIs
        type(mvmean_confint_results) :: res
        real(dp), allocatable :: contrasts(:,:),work(:,:)
        real(dp) :: level,margin,variance,scale,crit
        integer :: p,m,i
        logical :: combined
        p=size(mean)
        if (p < 1 .or. nobs < 2 .or. any(shape(cov)/=[p,p])) then
            res%message='Require mean (p), covariance (p,p), nobs>=2'
            return
        end if
        if (.not. symmetric_finite(cov) .or. .not. all(ieee_is_finite(mean))) then
            res%message='Mean and covariance must be finite; covariance symmetric'
            return
        end if
        level=0.05_dp
        if (present(alpha)) level=alpha
        if (.not. ieee_is_finite(level)) then
            res%message='Alpha must be finite'
            return
        end if
        if (level<=0.0_dp .or. level>=1.0_dp) then
            res%message='Require alpha in (0,1)'
            return
        end if
        combined=.false.
        if (present(simult)) combined=simult
        if (combined .and. nobs<=p) then
            res%message='Simultaneous intervals require nobs>p'
            return
        end if
        if (present(lin_transf)) then
            if (size(lin_transf,1)<1 .or. size(lin_transf,2)/=p) then
                res%message='Linear transformation must be a nonempty (m,p) matrix'
                return
            end if
            if (.not. all(ieee_is_finite(lin_transf))) then
                res%message='Linear transformation must be finite'
                return
            end if
            contrasts=lin_transf
        else
            allocate(contrasts(p,p))
            contrasts=0.0_dp
            do i=1,p
                contrasts(i,i)=1.0_dp
            end do
        end if
        m=size(contrasts,1)
        allocate(res%values(m),res%lower(m),res%upper(m))
        res%values=matmul(contrasts,mean)
        work=matmul(contrasts,cov)
        if (combined) then
            crit=f_critical(level,real(p,dp),real(nobs-p,dp))
            scale=real(nobs-1,dp)*real(p,dp)/real((nobs-p)*nobs,dp)
        else
            crit=t_isf(level/2.0_dp,real(nobs-1,dp))
            scale=1.0_dp/real(nobs-1,dp)
        end if
        do i=1,m
            variance=dot_product(work(i,:),contrasts(i,:))
            if (variance < -1.0e-10_dp*max(1.0_dp,maxval(abs(cov)))) then
                res%status=2
                res%message='Covariance cannot have negative contrast variances'
                return
            end if
            if (combined) then
                margin=sqrt(max(0.0_dp,variance)*scale*crit)
            else
                margin=sqrt(max(0.0_dp,variance)*scale)*crit
            end if
            res%lower(i)=res%values(i)-margin
            res%upper(i)=res%values(i)+margin
        end do
        res%alpha=level
        res%simultaneous=combined
        res%critical_value=crit
        if (.not. all(ieee_is_finite(res%lower)) .or. .not. all(ieee_is_finite(res%upper))) then
            res%status=3
            res%message='Mean confidence interval is nonfinite'
            return
        end if
        res%status=0
        res%message='OK'
    end function confint_mvmean_fromstats

    subroutine sample_mean_cov(data,mean,cov,unbiased)
        !! Center observations first, for improved covariance accuracy.
        real(dp), intent(in) :: data(:,:)           !! raw sample (n,p)
        real(dp), allocatable, intent(out) :: mean(:) !! empirical means (p)
        real(dp), allocatable, intent(out) :: cov(:,:) !! empirical covariance (p,p)
        logical, intent(in) :: unbiased             !! denominator n-1 if true, n if false
        real(dp), allocatable :: centered(:,:)
        integer :: n
        n=size(data,1)
        mean=sum(data,dim=1)/real(n,dp)
        centered=data-spread(mean,1,n)
        if (unbiased) then
            cov=matmul(transpose(centered),centered)/real(n-1,dp)
        else
            cov=matmul(transpose(centered),centered)/real(n,dp)
        end if
    end subroutine sample_mean_cov

    logical function symmetric_finite(a) result(ok)
        real(dp), intent(in) :: a(:,:) !! candidate symmetric matrix
        real(dp) :: bound
        ok=.false.
        if (size(a,1)<1 .or. size(a,2)/=size(a,1)) return
        if (.not. all(ieee_is_finite(a))) return
        bound=maxval(abs(a))
        if (maxval(abs(a-transpose(a))) > 2.0e-10_dp*bound) return
        ok=.true.
    end function symmetric_finite

    subroutine lower_cholesky(a,l,ok)
        !! Diagonal scaling limits overflow for differently scaled variables.
        real(dp), intent(in) :: a(:,:)                !! positive definite covariance (p,p)
        real(dp), allocatable, intent(out) :: l(:,:)  !! lower Cholesky factor
        logical, intent(out) :: ok                   !! true if SPD
        real(dp), allocatable :: sd(:)
        real(dp) :: v
        integer :: p,i,j
        ok=.false.
        if (.not. symmetric_finite(a)) return
        p=size(a,1)
        if (any([(a(i,i)<=0.0_dp,i=1,p)])) return
        sd=sqrt([(a(i,i),i=1,p)])
        allocate(l(p,p))
        l=0.0_dp
        do i=1,p
            do j=1,i
                if (j==i) then
                    v=1.0_dp
                else
                    v=(a(i,j)/sd(i))/sd(j)
                end if
                if (j>1) v=v-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i==j) then
                    if (.not. ieee_is_finite(v) .or. v<=0.0_dp) return
                    l(i,i)=sqrt(v)
                else
                    l(i,j)=v/l(j,j)
                end if
            end do
        end do
        do i=1,p
            l(i,1:i)=l(i,1:i)*sd(i)
        end do
        ok=.true.
    end subroutine lower_cholesky

    subroutine quadratic_form_solve(l,b,q)
        !! Return b^T (L L^T)^-1 b using one forward triangular solve.
        real(dp), intent(in) :: l(:,:)   !! lower Cholesky factor (p,p)
        real(dp), intent(in) :: b(:)     !! vector (p)
        real(dp), intent(out) :: q       !! nonnegative squared distance
        real(dp) :: y(size(b))
        integer :: i
        do i=1,size(b)
            y(i)=(b(i)-dot_product(l(i,1:i-1),y(1:i-1)))/l(i,i)
        end do
        q=dot_product(y,y)
    end subroutine quadratic_form_solve

    pure function f_tail(f,df1,df2) result(p)
        real(dp), intent(in) :: f    !! positive F statistic
        real(dp), intent(in) :: df1  !! F numerator degrees of freedom
        real(dp), intent(in) :: df2  !! F denominator degrees of freedom
        real(dp) :: p,z
        z=df2/(df2+df1*max(0.0_dp,f))
        p=betainc(df2/2.0_dp,df1/2.0_dp,z)
    end function f_tail

    pure function f_critical(alpha,df1,df2) result(crit)
        !! Upper-tail F critical point via inverse regularized incomplete beta.
        real(dp), intent(in) :: alpha !! significance probability in (0,1)
        real(dp), intent(in) :: df1   !! numerator degrees of freedom
        real(dp), intent(in) :: df2   !! denominator degrees of freedom
        real(dp) :: crit,z
        z=betaincinv(df2/2.0_dp,df1/2.0_dp,alpha)
        crit=(df2/df1)*(1.0_dp-z)/z
    end function f_critical

end module statsmodels_multivariate_mean
