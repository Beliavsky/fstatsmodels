! SPDX-License-Identifier: MIT
! One-way ANOVA, heteroscedastic means/scale and equivalence tests.
! Independent implementation of statistical algorithms in
! statsmodels.stats.oneway (reference: Python statsmodels 0.14.6).
module statsmodels_oneway
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_power, only : f_distribution_sf, noncentral_f_cdf, noncentral_f_ppf
    implicit none
    private
    integer, parameter :: dp=real64

    type, public :: oneway_anova_results
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: statistic=0.0_dp
        real(dp) :: pvalue=1.0_dp
        real(dp) :: pvalue2=1.0_dp               !! Original Brown-Forsythe p-value when use_var='bf'
        real(dp) :: df_num=0.0_dp
        real(dp) :: df_denom=0.0_dp
        real(dp) :: df_num2=0.0_dp
        real(dp) :: nobs_total=0.0_dp
        integer :: n_groups=0
        real(dp), allocatable :: means(:)       !! Group means (trimmed means if requested)
        real(dp), allocatable :: variances(:)   !! Within-group unbiased or adjusted Winsorized variances
        real(dp), allocatable :: nobs(:)        !! Effective group sizes
    end type oneway_anova_results

    type, public :: oneway_equivalence_results
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: statistic=0.0_dp
        real(dp) :: pvalue=1.0_dp
        real(dp) :: effectsize=0.0_dp
        real(dp) :: critical_f=0.0_dp
        real(dp) :: critical_effectsize=0.0_dp
        real(dp) :: power_zero=0.0_dp
        real(dp) :: df_num=0.0_dp
        real(dp) :: df_denom=0.0_dp
        logical :: reject=.false.
    end type oneway_equivalence_results

    type, public :: oneway_effectsize_ci_results
        integer :: status=1
        real(dp) :: ci_nc(2), f2(2), eta2(2), ci_omega2(2), ci_f(2), ci_eta(2), ci_f_corrected(2)
    end type oneway_effectsize_ci_results

    type, public :: oneway_effectsize_results
        integer :: status=1
        real(dp) :: f2, eta2
    end type oneway_effectsize_results

    type, public :: oneway_power_simulation_results
        integer :: status=1, failed_draw=0
        character(len=20), allocatable :: methods(:)
        real(dp), allocatable :: pvalue(:,:), f_stat(:,:), other(:,:), power(:), mcse(:)
        logical, allocatable :: reject(:,:)
    end type oneway_power_simulation_results

    public :: confint_noncentrality, confint_effectsize_oneway, convert_effectsize_fsqu
    public :: f2_to_wellek, fstat_to_wellek, wellek_to_f2, simulate_power_equivalence_oneway

    public :: anova_generic, anova_oneway, anova_oneway_matrix
    public :: effectsize_oneway, equivalence_oneway, equivalence_oneway_generic
    public :: power_equivalence_oneway, test_scale_oneway, equivalence_scale_oneway

contains

    function confint_noncentrality(f_stat, df, alpha, status) result(ci)
        !! Invert noncentral-F CDF in the nonnegative noncentrality parameter.
        real(dp), intent(in) :: f_stat
        real(dp), intent(in) :: df(2)
        real(dp), intent(in), optional :: alpha
        integer, intent(out), optional :: status
        real(dp) :: ci(2), level, p0, target, lo, hi, mid, prob
        real(dp), parameter :: max_nc=1.0e6_dp
        integer :: k, j
        ci=ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status=1
        level=0.05_dp
        if (present(alpha)) level=alpha
        if (.not.ieee_is_finite(f_stat) .or. .not.all(ieee_is_finite(df)) .or. &
            .not.ieee_is_finite(level)) return
        if (f_stat<0.0_dp .or. any(df<=0.0_dp) .or. level<1.0e-8_dp .or. level>=1.0_dp) return
        if (f_stat>1.0e100_dp .or. any(df>1.0e7_dp)) return
        p0=noncentral_f_cdf(f_stat,df(1),df(2),0.0_dp)
        if (.not.ieee_is_finite(p0)) return
        do k=1,2
            target=level/2.0_dp
            if (k==1) target=1.0_dp-target
            if (p0<=target) then
                ci(k)=0.0_dp
                cycle
            end if
            lo=0.0_dp
            hi=1.0_dp
            do
                prob=noncentral_f_cdf(f_stat,df(1),df(2),hi)
                if (.not.ieee_is_finite(prob)) exit
                if (prob<=target) exit
                if (hi>=max_nc) exit
                hi=min(max_nc,2.0_dp*hi)
            end do
            if (.not.ieee_is_finite(prob) .or. prob>target) then
                ci=ieee_value(0.0_dp,ieee_quiet_nan)
                if (present(status)) status=2
                return
            end if
            do j=1,100
                mid=lo+0.5_dp*(hi-lo)
                prob=noncentral_f_cdf(f_stat,df(1),df(2),mid)
                if (.not.ieee_is_finite(prob)) then
                    ci=ieee_value(0.0_dp,ieee_quiet_nan)
                    if (present(status)) status=2
                    return
                end if
                if (prob>target) then
                    lo=mid
                else
                    hi=mid
                end if
                if (hi-lo<=8.0_dp*epsilon(1.0_dp)*max(1.0_dp,hi)) exit
            end do
            ci(k)=lo+0.5_dp*(hi-lo)
        end do
        if (present(status)) status=0
    end function confint_noncentrality

    function confint_effectsize_oneway(f_stat, df, alpha, nobs) result(res)
        real(dp), intent(in) :: f_stat
        real(dp), intent(in) :: df(2)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: nobs
        type(oneway_effectsize_ci_results) :: res
        real(dp) :: nt, nan
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%ci_nc=nan; res%f2=nan; res%eta2=nan; res%ci_omega2=nan
        res%ci_f=nan; res%ci_eta=nan; res%ci_f_corrected=nan
        nt=sum(df)+1.0_dp
        if (present(nobs)) nt=nobs
        if (.not.ieee_is_finite(nt) .or. nt<=0.0_dp) return
        res%ci_nc=confint_noncentrality(f_stat,df,alpha,res%status)
        if (res%status/=0) return
        res%f2=res%ci_nc/nt
        res%eta2=res%f2/(1.0_dp+res%f2)
        res%ci_omega2=(res%f2-df(1)/df(2))/(res%f2+1.0_dp+1.0_dp/df(2))
        res%ci_f=sqrt(res%f2)
        res%ci_eta=sqrt(res%eta2)
        res%ci_f_corrected=sqrt(res%f2*(df(1)+1.0_dp)/df(1))
        if (.not.all(ieee_is_finite(res%ci_f_corrected))) res%status=2
    end function confint_effectsize_oneway

    pure elemental function convert_effectsize_fsqu(f2, eta2) result(res)
        real(dp), intent(in), optional :: f2
        real(dp), intent(in), optional :: eta2
        type(oneway_effectsize_results) :: res
        res%f2=ieee_value(0.0_dp,ieee_quiet_nan)
        res%eta2=res%f2
        if (present(f2) .eqv. present(eta2)) return
        if (present(f2)) then
            if (.not.ieee_is_finite(f2) .or. f2<0.0_dp) return
            res%f2=f2
            res%eta2=f2/(1.0_dp+f2)
        else
            if (.not.ieee_is_finite(eta2) .or. eta2<0.0_dp .or. eta2>=1.0_dp) return
            res%eta2=eta2
            res%f2=eta2/(1.0_dp-eta2)
        end if
        res%status=0
    end function convert_effectsize_fsqu

    pure elemental real(dp) function f2_to_wellek(f2, n_groups) result(eps)
        real(dp), intent(in) :: f2
        integer, intent(in) :: n_groups
        eps=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.ieee_is_finite(f2) .or. f2<0.0_dp .or. n_groups<2) return
        eps=sqrt(f2)*sqrt(real(n_groups,dp))
    end function f2_to_wellek

    pure elemental real(dp) function fstat_to_wellek(f_stat, n_groups, nobs_mean) result(eps2)
        real(dp), intent(in) :: f_stat
        integer, intent(in) :: n_groups
        real(dp), intent(in) :: nobs_mean
        eps2=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.ieee_is_finite(f_stat) .or. .not.ieee_is_finite(nobs_mean)) return
        if (f_stat<0.0_dp .or. nobs_mean<=0.0_dp .or. n_groups<2) return
        eps2=(f_stat/nobs_mean)*real(n_groups-1,dp)
    end function fstat_to_wellek

    pure elemental real(dp) function wellek_to_f2(eps, n_groups) result(f2)
        real(dp), intent(in) :: eps
        integer, intent(in) :: n_groups
        f2=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.ieee_is_finite(eps) .or. eps<0.0_dp .or. n_groups<2) return
        f2=(eps/sqrt(real(n_groups,dp)))**2
    end function wellek_to_f2

    function simulate_power_equivalence_oneway(means,nobs,equiv_margin,vars,k_mc,trim_frac, &
                                               options_var,margin_type,seed,alpha) result(res)
        !! Normal Monte Carlo samples, shared across requested ANOVA variants.
        real(dp), intent(in) :: means(:)
        integer, intent(in) :: nobs(:)
        real(dp), intent(in) :: equiv_margin
        real(dp), intent(in), optional :: vars(:)
        integer, intent(in), optional :: k_mc
        real(dp), intent(in), optional :: trim_frac
        character(len=*), intent(in), optional :: options_var(:)
        character(len=*), intent(in), optional :: margin_type
        integer, intent(in), optional :: seed
        real(dp), intent(in), optional :: alpha
        type(oneway_power_simulation_results) :: res
        type(oneway_anova_results) :: a, summary
        type(oneway_equivalence_results) :: e
        integer :: k, b, m, n, i, j, h, pos, initial_seed, nmethods
        integer(int64) :: state, total
        integer, allocatable :: groups(:)
        real(dp), allocatable :: sig(:), y(:), group_n(:)
        real(dp) :: tr, lev, u, v, radius, z1, z2, nc
        logical :: spare
        character(len=20) :: margin
        k=size(means)
        if (k<2 .or. k>256 .or. size(nobs)/=k .or. any(nobs<2)) return
        if (.not.all(ieee_is_finite(means)) .or. .not.ieee_is_finite(equiv_margin)) return
        if (equiv_margin<0.0_dp .or. maxval(abs(means))>1.0e100_dp) return
        b=1000; tr=0.0_dp; lev=0.05_dp; initial_seed=12345; margin='f2'
        if (present(k_mc)) b=k_mc
        if (present(trim_frac)) tr=trim_frac
        if (present(alpha)) lev=alpha
        if (present(seed)) initial_seed=seed
        if (present(margin_type)) margin=margin_type
        if (.not.ieee_is_finite(tr) .or. .not.ieee_is_finite(lev)) return
        if (b<1 .or. b>100000 .or. tr<0.0_dp .or. tr>=0.5_dp .or. lev<1.0e-8_dp .or. lev>=1.0_dp) return
        if (initial_seed<1 .or. int(initial_seed,int64)>=2147483647_int64) return
        if (any(nobs-2*int(tr*real(nobs,dp))<2)) return
        total=sum(int(nobs,int64))
        if (total>1000000_int64 .or. total*int(b,int64)>100000000_int64) return
        n=int(total)
        select case(margin)
        case('f2','fsqu','fsquared')
            nc=real(n,dp)*equiv_margin
        case('wellek')
            if (equiv_margin>1.0e6_dp) return
            nc=real(n,dp)/real(k,dp)*equiv_margin**2
        case default
            return
        end select
        if (nc>1.0e6_dp .or. .not.ieee_is_finite(nc)) return
        allocate(sig(k),group_n(k),y(n),groups(n))
        sig=1.0_dp; group_n=real(nobs,dp)
        if (present(vars)) then
            if (size(vars)/=k) return
            if (.not.all(ieee_is_finite(vars)) .or. any(vars<=0.0_dp) .or. any(vars>1.0e200_dp)) return
            sig=sqrt(vars)
        end if
        if (present(options_var)) then
            if (size(options_var)<1 .or. size(options_var)>3) return
            res%methods=options_var
        else
            res%methods=[character(len=20)::'unequal','equal','bf']
        end if
        nmethods=size(res%methods)
        do m=1,nmethods
            if (res%methods(m)/='unequal' .and. res%methods(m)/='equal' .and. res%methods(m)/='bf') return
        end do
        allocate(res%pvalue(b,nmethods),res%f_stat(b,nmethods),res%reject(b,nmethods), &
                 res%other(b,3*nmethods),res%power(nmethods),res%mcse(nmethods))
        pos=0
        do i=1,k
            groups(pos+1:pos+nobs(i))=i
            pos=pos+nobs(i)
        end do
        state=int(initial_seed,int64); spare=.false.; z2=0.0_dp
        do j=1,b
            pos=0
            do i=1,k
                do h=1,nobs(i)
                    if (spare) then
                        z1=z2
                    else
                        state=mod(16807_int64*state,2147483647_int64)
                        u=real(state,dp)/2147483647.0_dp
                        state=mod(16807_int64*state,2147483647_int64)
                        v=real(state,dp)/2147483647.0_dp
                        radius=sqrt(-2.0_dp*log(u))
                        z1=radius*cos(2.0_dp*acos(-1.0_dp)*v)
                        z2=radius*sin(2.0_dp*acos(-1.0_dp)*v)
                    end if
                    spare=.not.spare
                    pos=pos+1
                    y(pos)=means(i)+sig(i)*z1
                end do
            end do
            summary=anova_oneway(y,groups,'equal',trim_frac=tr)
            if (summary%status/=0) then
                res%status=2; res%failed_draw=j
                return
            end if
            do m=1,nmethods
                a=anova_generic(summary%means,summary%variances,summary%nobs,res%methods(m))
                if (a%status/=0) then
                    res%status=2; res%failed_draw=j
                    return
                end if
                ! Match upstream simulation: original nobs for the margin, even when trimmed.
                e=equivalence_oneway_generic(a%statistic,k,group_n,equiv_margin,a%df_num,a%df_denom,lev,margin)
                if (e%status/=0) then
                    res%status=2; res%failed_draw=j
                    return
                end if
                res%pvalue(j,m)=e%pvalue
                res%f_stat(j,m)=fstat_to_wellek(a%statistic,k,real(n,dp)/real(k,dp))
                res%reject(j,m)=e%reject
                res%other(j,3*m-2:3*m)=[e%critical_f,e%critical_effectsize,e%power_zero]
            end do
        end do
        do m=1,nmethods
            res%power(m)=real(count(res%reject(:,m)),dp)/real(b,dp)
            res%mcse(m)=sqrt(res%power(m)*(1.0_dp-res%power(m))/real(b,dp))
        end do
        res%status=0
    end function simulate_power_equivalence_oneway


    pure function anova_generic(means,variances,nobs,use_var,welch_correction) result(res)
        !! Analyze k independent means using their summary statistics.
        real(dp), intent(in) :: means(:)       !! k sample means
        real(dp), intent(in) :: variances(:)   !! k unbiased sample variances
        real(dp), intent(in) :: nobs(:)        !! k group sample sizes, each >1
        character(len=*), intent(in), optional :: use_var !! 'unequal' (Welch), 'equal', 'bf'
        logical, intent(in), optional :: welch_correction !! Welch small-sample factor (default true)
        type(oneway_anova_results) :: res
        character(len=20) :: mode
        integer :: k
        real(dp) :: nt,wt,mu,tmp,stat,dfn,dfd,v,ss,eps
        real(dp), allocatable :: weights(:),rel(:)
        logical :: correct
        k=size(means)
        if (size(variances)/=k .or. size(nobs)/=k .or. k<2) then
            res%message='Expected equally sized summary arrays with at least two groups'
            return
        end if
        if (.not.all(ieee_is_finite(means)) .or. .not.all(ieee_is_finite(variances)) .or. &
            .not.all(ieee_is_finite(nobs))) then
            res%message='Non-finite summary statistics'
            return
        end if
        if (any(nobs<=1.0_dp) .or. any(variances<=0.0_dp)) then
            res%message='Group sample sizes must exceed one and variances must be positive'
            return
        end if
        mode='unequal'
        if (present(use_var)) mode=trim(use_var)
        if (mode/='unequal' .and. mode/='equal' .and. mode/='bf') then
            res%message='use_var must be unequal, equal or bf'
            return
        end if
        correct=.true.
        if (present(welch_correction)) correct=welch_correction
        nt=sum(nobs)
        allocate(weights(k),rel(k))
        if (mode=='unequal') then
            weights=nobs/variances
        else
            weights=nobs
        end if
        wt=sum(weights)
        rel=weights/wt
        mu=sum(rel*means)
        stat=sum(weights*(means-mu)**2)/real(k-1,dp)
        dfn=real(k-1,dp)
        if (mode=='unequal') then
            tmp=sum((1.0_dp-rel)**2/(nobs-1.0_dp))/real(k*k-1,dp)
            if (correct) stat=stat/(1.0_dp+2.0_dp*real(k-2,dp)*tmp)
            dfd=1.0_dp/(3.0_dp*tmp)
        else if (mode=='equal') then
            v=sum((nobs-1.0_dp)*variances)/(nt-real(k,dp))
            stat=stat/v
            dfd=nt-real(k,dp)
        else
            tmp=sum((1.0_dp-nobs/nt)*variances)
            stat=sum(nobs*(means-mu)**2)/tmp
            dfd=tmp*tmp/sum((1.0_dp-nobs/nt)**2*variances**2/(nobs-1.0_dp))
            ss=sum(variances**2)+(sum(nobs/nt*variances))**2 - &
                2.0_dp*sum(nobs/nt*variances**2)
            dfn=tmp*tmp/ss
            res%df_num2=real(k-1,dp)
            res%pvalue2=f_distribution_sf(stat,res%df_num2,dfd)
        end if
        eps=epsilon(1.0_dp)
        if (.not.ieee_is_finite(stat) .or. .not.ieee_is_finite(dfn) .or. &
            .not.ieee_is_finite(dfd) .or. stat<0.0_dp .or. dfn<=eps .or. dfd<=eps) then
            res%message='Degenerate statistic or degrees of freedom'
            return
        end if
        res%statistic=stat
        res%pvalue=f_distribution_sf(stat,dfn,dfd)
        res%df_num=dfn
        res%df_denom=dfd
        res%n_groups=k
        res%nobs_total=nt
        res%means=means
        res%variances=variances
        res%nobs=nobs
        res%status=0
        res%message='OK'
    end function anova_generic

    function anova_oneway(data,groups,use_var,welch_correction,trim_frac) result(res)
        !! Grouped vector interface: groups are integer labels, in any order.
        real(dp), intent(in) :: data(:)         !! Concatenated observations of all groups
        integer, intent(in) :: groups(:)        !! Integer group label for each observation
        character(len=*), intent(in), optional :: use_var    !! unequal, equal, bf
        logical, intent(in), optional :: welch_correction  !! Welch adjustment
        real(dp), intent(in), optional :: trim_frac        !! Fraction trimmed on EACH side
        type(oneway_anova_results) :: res
        integer :: i,j,k,n,kmax,jj
        integer, allocatable :: labels(:)
        real(dp) :: frac,mean_w
        real(dp), allocatable :: means(:),variances(:),sizes(:),values(:),wins(:)
        if (size(data)/=size(groups) .or. size(data)<4) then
            res%message='Observations and groups must have equal length >=4'
            return
        end if
        if (.not.all(ieee_is_finite(data))) then
            res%message='All observations must be finite'
            return
        end if
        frac=0.0_dp
        if (present(trim_frac)) frac=trim_frac
        if (.not.ieee_is_finite(frac) .or. frac<0.0_dp .or. frac>=0.5_dp) then
            res%message='trim_frac must be in [0,0.5)'
            return
        end if
        n=size(data)
        allocate(labels(n))
        k=0
        do i=1,n
            if (any(labels(1:k)==groups(i))) cycle
            k=k+1
            labels(k)=groups(i)
        end do
        if (k<2) then
            res%message='ANOVA requires at least two distinct groups'
            return
        end if
        call sort_integer(labels(1:k))
        allocate(means(k),variances(k),sizes(k))
        do i=1,k
            kmax=count(groups==labels(i))
            if (kmax<2) then
                res%message='Every group must contain at least two observations'
                return
            end if
            allocate(values(kmax),wins(kmax))
            jj=0
            do j=1,n
                if (groups(j)/=labels(i)) cycle
                jj=jj+1
                values(jj)=data(j)
            end do
            call sort_real(values)
            j=int(frac*real(kmax,dp))
            if (kmax-2*j<2) then
                res%message='Trimming leaves fewer than two observations per group'
                return
            end if
            sizes(i)=real(kmax-2*j,dp)
            means(i)=sum(values(j+1:kmax-j))/sizes(i)
            if (j==0) then
                variances(i)=sum((values-means(i))**2)/real(kmax-1,dp)
            else
                wins=values
                wins(1:j)=values(j+1)
                wins(kmax-j+1:kmax)=values(kmax-j)
                mean_w=sum(wins)/real(kmax,dp)
                ! var_winsorized(ddof=1) * (n-1)/(n_reduced-1).
                variances(i)=sum((wins-mean_w)**2)/real(kmax-2*j-1,dp)
            end if
            deallocate(values,wins)
        end do
        res=anova_generic(means,variances,sizes,use_var,welch_correction)
    end function anova_oneway

    function anova_oneway_matrix(data,nobs,use_var,welch_correction,trim_frac) result(res)
        !! Matrix groups stored in columns, each column may have different length.
        real(dp), intent(in) :: data(:,:)         !! max(nobs) by k sample array
        integer, intent(in) :: nobs(:)            !! Actual sizes of each column
        character(len=*), intent(in), optional :: use_var !! unequal, equal, bf
        logical, intent(in), optional :: welch_correction !! Welch adjustment
        real(dp), intent(in), optional :: trim_frac       !! Fraction trimmed on each side
        type(oneway_anova_results) :: res
        real(dp), allocatable :: values(:)
        integer, allocatable :: grp(:)
        integer :: j,i,loc
        if (size(data,2)/=size(nobs) .or. size(nobs)<2 .or. &
            any(nobs<2) .or. any(nobs>size(data,1))) then
            res%message='Column sizes are invalid'
            return
        end if
        allocate(values(sum(nobs)),grp(sum(nobs)))
        loc=0
        do j=1,size(nobs)
            do i=1,nobs(j)
                loc=loc+1
                values(loc)=data(i,j)
                grp(loc)=j
            end do
        end do
        res=anova_oneway(values,grp,use_var,welch_correction,trim_frac)
    end function anova_oneway_matrix

    pure real(dp) function effectsize_oneway(means,variances,nobs,use_var,ddof_between) result(f2)
        !! Cohen's f-squared analog for standard, Welch and BF one-way tests.
        real(dp), intent(in) :: means(:)       !! Group means, length k
        real(dp), intent(in) :: variances(:)   !! Group unbiased within variances, length k
        real(dp), intent(in) :: nobs(:)        !! Group sizes, length k
        character(len=*), intent(in), optional :: use_var   !! unequal, equal, bf
        real(dp), intent(in), optional :: ddof_between     !! Usually 0
        character(len=20) :: mode
        real(dp) :: nt,db,pooled,mu,tmp,dfn
        real(dp) :: weights(size(means)), vv(size(means))
        integer :: k
        k=size(means)
        f2=ieee_value(0.0_dp,ieee_quiet_nan)
        if (k<2 .or. size(nobs)/=k .or. size(variances)/=k) return
        if (.not.all(ieee_is_finite(means)) .or. .not.all(ieee_is_finite(variances)) .or. &
            .not.all(ieee_is_finite(nobs))) return
        if (any(nobs<=1.0_dp) .or. any(variances<=0.0_dp)) return
        mode='unequal'
        if (present(use_var)) mode=trim(use_var)
        if (mode/='unequal' .and. mode/='equal' .and. mode/='bf') return
        nt=sum(nobs)
        db=0.0_dp
        if (present(ddof_between)) db=ddof_between
        if (db>=nt) return
        vv=variances
        if (mode=='equal') then
            pooled=sum((nobs-1.0_dp)*variances)/(nt-real(k,dp))
            vv=pooled
        end if
        weights=nobs/vv
        mu=sum(weights*means)/sum(weights)
        f2=sum(weights*(means-mu)**2)/(nt-db)
        if (mode=='bf') then
            mu=sum(nobs*means)/nt
            tmp=sum((1.0_dp-nobs/nt)*variances)
            f2=sum(nobs*(means-mu)**2)/tmp
            f2=f2*sum(1.0_dp-nobs/nt)/nt
            dfn=tmp**2/(sum(variances**2)+sum(nobs/nt*variances)**2 - &
                2.0_dp*sum(nobs/nt*variances**2))
            f2=f2*dfn/real(k-1,dp)
        end if
    end function effectsize_oneway

    pure function equivalence_oneway_generic(f_stat,n_groups,nobs,equiv_margin,df_num,df_denom, &
                                              alpha,margin_type) result(res)
        !! Lower-tail noncentral F test of group-mean equivalence.
        real(dp), intent(in) :: f_stat           !! Observed ANOVA F statistic
        integer, intent(in) :: n_groups          !! Number of groups >=2
        real(dp), intent(in) :: nobs(:)          !! Group sample sizes, length n_groups
        real(dp), intent(in) :: equiv_margin     !! Nonnegative f2 or Wellek psi margin
        real(dp), intent(in) :: df_num           !! Numerator F degrees of freedom
        real(dp), intent(in) :: df_denom         !! Denominator F degrees of freedom
        real(dp), intent(in), optional :: alpha  !! Test level (default 0.05)
        character(len=*), intent(in), optional :: margin_type  !! 'f2' or 'wellek'
        type(oneway_equivalence_results) :: res
        real(dp) :: level,nt,mean_n,nc
        character(len=20) :: mode
        if (n_groups<2 .or. size(nobs)/=n_groups .or. any(nobs<=0.0_dp) .or. &
            .not.all(ieee_is_finite(nobs)) .or. .not.ieee_is_finite(f_stat) .or. &
            .not.ieee_is_finite(equiv_margin) .or. f_stat<0.0_dp .or. equiv_margin<0.0_dp .or. &
            df_num<=0.0_dp .or. df_denom<=0.0_dp) then
            res%message='Invalid F statistic, group sizes, margin or degrees of freedom'
            return
        end if
        level=0.05_dp
        if (present(alpha)) level=alpha
        if (.not.ieee_is_finite(level) .or. level<=0.0_dp .or. level>=1.0_dp) then
            res%message='alpha must be between zero and one'
            return
        end if
        mode='f2'
        if (present(margin_type)) mode=trim(margin_type)
        nt=sum(nobs)
        mean_n=nt/real(n_groups,dp)
        select case(mode)
        case('f2','fsqu','fsquared')
            nc=nt*equiv_margin
            res%effectsize=f_stat/nt
        case('wellek')
            nc=mean_n*equiv_margin**2
            res%effectsize=f_stat*real(n_groups-1,dp)/mean_n
        case default
            res%message='margin_type must be f2 or wellek'
            return
        end select
        res%critical_f=noncentral_f_ppf(level,df_num,df_denom,nc)
        res%pvalue=noncentral_f_cdf(f_stat,df_num,df_denom,nc)
        res%power_zero=noncentral_f_cdf(res%critical_f,df_num,df_denom,1.0e-13_dp)
        if (mode=='wellek') then
            res%critical_effectsize=res%critical_f*real(n_groups-1,dp)/mean_n
        else
            res%critical_effectsize=res%critical_f/nt
        end if
        res%reject=res%effectsize<res%critical_effectsize
        res%statistic=f_stat
        res%df_num=df_num
        res%df_denom=df_denom
        if (.not.ieee_is_finite(res%pvalue) .or. .not.ieee_is_finite(res%critical_f)) then
            res%message='Noncentral F computation did not converge'
            return
        end if
        res%status=0
        res%message='OK'
    end function equivalence_oneway_generic

    function equivalence_oneway(data,groups,equiv_margin,use_var,welch_correction,trim_frac, &
                                alpha,margin_type) result(res)
        !! Wellek-style equivalence of k independent group means.
        real(dp), intent(in) :: data(:)         !! Concatenated observations
        integer, intent(in) :: groups(:)        !! Group identifiers
        real(dp), intent(in) :: equiv_margin    !! Squared Cohen f margin (or Wellek psi)
        character(len=*), intent(in), optional :: use_var   !! unequal, equal, bf
        logical, intent(in), optional :: welch_correction  !! Welch adjustment
        real(dp), intent(in), optional :: trim_frac        !! Trimming proportion
        real(dp), intent(in), optional :: alpha            !! Significance level
        character(len=*), intent(in), optional :: margin_type  !! f2 or wellek
        type(oneway_equivalence_results) :: res
        type(oneway_anova_results) :: a
        a=anova_oneway(data,groups,use_var,welch_correction,trim_frac)
        if (a%status/=0) then
            res%message=a%message
            return
        end if
        res=equivalence_oneway_generic(a%statistic,a%n_groups,a%nobs,equiv_margin, &
                                      a%df_num,a%df_denom,alpha,margin_type)
    end function equivalence_oneway

    pure real(dp) function power_equivalence_oneway(f2_alt,equiv_margin,nobs_total,n_groups, &
                                                    alpha,margin_type,df_num,df_denom) result(p)
        !! Power of Wellek-style one-way equivalence F test.
        real(dp), intent(in) :: f2_alt          !! Alternate squared Cohen's f or Wellek psi
        real(dp), intent(in) :: equiv_margin     !! Nonnegative null equivalence margin
        real(dp), intent(in) :: nobs_total       !! Total sample size
        integer, intent(in) :: n_groups          !! Number of groups
        real(dp), intent(in), optional :: alpha  !! Type I error probability (default .05)
        character(len=*), intent(in), optional :: margin_type !! f2 (default) or wellek
        real(dp), intent(in), optional :: df_num   !! Numerator degrees of freedom
        real(dp), intent(in), optional :: df_denom !! Denominator degrees of freedom
        real(dp) :: lev,d1,d2,nc_null,nc_alt,crit,mean_n
        character(len=20) :: mode
        p=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.ieee_is_finite(f2_alt) .or. .not.ieee_is_finite(equiv_margin) .or. &
            .not.ieee_is_finite(nobs_total) .or. f2_alt<0.0_dp .or. equiv_margin<0.0_dp .or. &
            n_groups<2 .or. nobs_total<=real(n_groups,dp)) return
        lev=0.05_dp
        if (present(alpha)) lev=alpha
        if (lev<=0.0_dp .or. lev>=1.0_dp) return
        d1=real(n_groups-1,dp)
        d2=nobs_total-real(n_groups,dp)
        if (present(df_num)) d1=df_num
        if (present(df_denom)) d2=df_denom
        if (d1<=0.0_dp .or. d2<=0.0_dp) return
        mode='f2'
        if (present(margin_type)) mode=trim(margin_type)
        select case(mode)
        case('f2','fsqu','fsquared')
            nc_null=nobs_total*equiv_margin
            nc_alt=nobs_total*max(1.0e-13_dp,f2_alt)
        case('wellek')
            mean_n=nobs_total/real(n_groups,dp)
            nc_null=mean_n*equiv_margin**2
            nc_alt=mean_n*max(1.0e-13_dp,f2_alt)**2
        case default
            return
        end select
        crit=noncentral_f_ppf(lev,d1,d2,nc_null)
        p=noncentral_f_cdf(crit,d1,d2,nc_alt)
    end function power_equivalence_oneway

    function test_scale_oneway(data,groups,method,center,transform,trim_frac_mean,trim_frac_anova) result(res)
        !! Levene-type one-way tests of heteroscedastic scale across groups.
        real(dp), intent(in) :: data(:)         !! Concatenated observations
        integer, intent(in) :: groups(:)        !! Group labels
        character(len=*), intent(in), optional :: method    !! ANOVA type: unequal, equal, bf
        character(len=*), intent(in), optional :: center    !! median, mean, trimmed
        character(len=*), intent(in), optional :: transform !! abs, square, identity
        real(dp), intent(in), optional :: trim_frac_mean    !! Center trimming proportion (default 0.1)
        real(dp), intent(in), optional :: trim_frac_anova   !! ANOVA trimming proportion (default 0)
        type(oneway_anova_results) :: res
        real(dp), allocatable :: transformed(:)
        character(len=160) :: errmsg
        real(dp) :: ta
        transformed=scale_transform_data(data,groups,center,transform,trim_frac_mean,errmsg)
        if (len_trim(errmsg)>0) then
            res%message=errmsg
            return
        end if
        ta=0.0_dp
        if (present(trim_frac_anova)) ta=trim_frac_anova
        res=anova_oneway(transformed,groups,method,trim_frac=ta)
    end function test_scale_oneway

    function equivalence_scale_oneway(data,groups,equiv_margin,method,center,transform, &
                                      trim_frac_mean,trim_frac_anova,alpha) result(res)
        !! Equivalence test of spread across groups via transformed observations.
        real(dp), intent(in) :: data(:)         !! Concatenated observations
        integer, intent(in) :: groups(:)        !! Group labels
        real(dp), intent(in) :: equiv_margin    !! Squared Cohen f equivalence margin
        character(len=*), intent(in), optional :: method    !! ANOVA type: unequal, equal, bf
        character(len=*), intent(in), optional :: center    !! median, mean, trimmed
        character(len=*), intent(in), optional :: transform !! abs, square, identity
        real(dp), intent(in), optional :: trim_frac_mean    !! Trimming for center (default 0)
        real(dp), intent(in), optional :: trim_frac_anova   !! Trimming for ANOVA (default 0)
        real(dp), intent(in), optional :: alpha             !! Test size
        type(oneway_equivalence_results) :: res
        real(dp), allocatable :: transformed(:)
        character(len=160) :: errmsg
        real(dp) :: tf,ta
        tf=0.0_dp
        if (present(trim_frac_mean)) tf=trim_frac_mean
        transformed=scale_transform_data(data,groups,center,transform,tf,errmsg)
        if (len_trim(errmsg)>0) then
            res%message=errmsg
            return
        end if
        ta=0.0_dp
        if (present(trim_frac_anova)) ta=trim_frac_anova
        res=equivalence_oneway(transformed,groups,equiv_margin,method,trim_frac=ta,alpha=alpha)
    end function equivalence_scale_oneway

    function scale_transform_data(data,groups,center,transform,trim_frac,errmsg) result(out)
        real(dp), intent(in) :: data(:)         !! Input measurements
        integer, intent(in) :: groups(:)        !! Integer group labels
        character(len=*), intent(in), optional :: center    !! mean, median, trimmed
        character(len=*), intent(in), optional :: transform !! abs, square, identity
        real(dp), intent(in), optional :: trim_frac        !! Center trim fraction
        character(len=160), intent(out) :: errmsg         !! Empty on success
        real(dp), allocatable :: out(:),val(:)
        integer :: i,j,k,n,cut
        real(dp) :: cent,frac
        character(len=20) :: centermode,transmode
        errmsg=''
        allocate(out(size(data)))
        out=0.0_dp
        cent=0.0_dp
        if (size(data)/=size(groups) .or. size(data)<4) then
            errmsg='Mismatched observations/groups or too few observations'
            return
        end if
        if (.not.all(ieee_is_finite(data))) then
            errmsg='Non-finite input data'
            return
        end if
        frac=0.1_dp
        if (present(trim_frac)) frac=trim_frac
        if (.not.ieee_is_finite(frac) .or. frac<0.0_dp .or. frac>=0.5_dp) then
            errmsg='Invalid trim_frac_mean'
            return
        end if
        centermode='median'
        if (present(center)) centermode=trim(center)
        transmode='abs'
        if (present(transform)) transmode=trim(transform)
        if (centermode/='median' .and. centermode/='mean' .and. centermode/='trimmed') then
            errmsg='center must be median, mean or trimmed'
            return
        end if
        if (transmode/='abs' .and. transmode/='square' .and. transmode/='identity') then
            errmsg='transform must be abs, square or identity'
            return
        end if
        do i=1,size(data)
            ! Process a group once, at the first appearance of its label.
            if (any(groups(1:i-1)==groups(i))) cycle
            n=count(groups==groups(i))
            allocate(val(n))
            k=0
            do j=1,size(data)
                if (groups(j)/=groups(i)) cycle
                k=k+1
                val(k)=data(j)
            end do
            call sort_real(val)
            select case(centermode)
            case('mean')
                cent=sum(val)/real(n,dp)
            case('median')
                if (mod(n,2)==0) then
                    cent=0.5_dp*(val(n/2)+val(n/2+1))
                else
                    cent=val((n+1)/2)
                end if
            case('trimmed')
                cut=int(real(n,dp)*frac)
                if (n-2*cut<1) then
                    errmsg='Trimmed center contains no observations'
                    return
                end if
                cent=sum(val(cut+1:n-cut))/real(n-2*cut,dp)
            end select
            deallocate(val)
            do j=1,size(data)
                if (groups(j)/=groups(i)) cycle
                select case(transmode)
                case('abs')
                    out(j)=abs(data(j)-cent)
                case('square')
                    out(j)=(data(j)-cent)**2
                case('identity')
                    out(j)=data(j)-cent
                end select
            end do
        end do
    end function scale_transform_data

    recursive subroutine sort_real(x)
        real(dp), intent(inout) :: x(:)       !! Vector sorted in ascending order
        real(dp) :: pivot,temp
        integer :: i,j,n
        n=size(x)
        if (n<2) return
        pivot=x((n+1)/2)
        i=1
        j=n
        do
            do while (x(i)<pivot)
                i=i+1
            end do
            do while (x(j)>pivot)
                j=j-1
            end do
            if (i>j) exit
            temp=x(i)
            x(i)=x(j)
            x(j)=temp
            i=i+1
            j=j-1
            if (i>j) exit
        end do
        if (j>1) call sort_real(x(1:j))
        if (i<n) call sort_real(x(i:n))
    end subroutine sort_real

    subroutine sort_integer(x)
        integer, intent(inout) :: x(:)         !! Integer group labels, sorted in place
        integer :: i,j,tmp
        do i=2,size(x)
            tmp=x(i)
            j=i-1
            do while (j>=1)
                if (x(j)<=tmp) exit
                x(j+1)=x(j)
                j=j-1
            end do
            x(j+1)=tmp
        end do
    end subroutine sort_integer

end module statsmodels_oneway
