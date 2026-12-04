! SPDX-License-Identifier: MIT
! Independent long-memory and random-walk diagnostics; see continuation notes.
module statsmodels_long_memory_diagnostics
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_normal, only : normal_ppf
    use statsmodels_fft_filtertools, only : fft1d, nextpow2
    implicit none
    private
    integer, parameter :: dp=real64, max_n=1000000
    integer(int64), parameter :: max_work=100000000_int64
    real(dp), parameter :: pi=acos(-1.0_dp)
    integer, parameter, public :: lmd_success=0, lmd_invalid=1, lmd_degenerate=2, lmd_numerical=3, lmd_budget=4
    type, public :: rescaled_range_results
        integer :: status=lmd_invalid, nobs=0, bandwidth=0
        real(dp) :: range_ratio=0.0_dp, statistic=0.0_dp, long_run_variance_ratio=0.0_dp
        real(dp) :: p_lower=0.0_dp, p_upper=0.0_dp, pvalue=0.0_dp
    end type rescaled_range_results
    type, public :: variance_ratio_results
        integer :: status=lmd_invalid, nobs=0, lag=0
        logical :: robust=.true.
        real(dp) :: ratio=0.0_dp, variance=0.0_dp, statistic=0.0_dp, pvalue=0.0_dp
    end type variance_ratio_results
    type, public :: chow_denning_results
        integer :: status=lmd_invalid, nobs=0, worst_lag=0, nboot=0, nvalid=0, nfailed=0, seed=12345
        logical :: robust=.true.
        character(len=10) :: wild='rademacher'
        real(dp) :: statistic=0.0_dp, pvalue=0.0_dp, bootstrap_pvalue=0.0_dp, bootstrap_mcse=0.0_dp
        integer, allocatable :: lags(:)
        real(dp), allocatable :: ratio(:), variance(:), zstat(:), individual_pvalue(:), adjusted_pvalue(:)
        real(dp), allocatable :: bootstrap_max(:), bootstrap_individual_pvalue(:), bootstrap_adjusted_pvalue(:)
    end type chow_denning_results
    type, public :: wright_vr_results
        integer :: status=lmd_invalid, nobs=0, nsim=999, seed=12345, worst_lag=0, nties=0
        character(len=2) :: method='r1'
        logical :: exact=.false.
        real(dp) :: location=0.0_dp, statistic=0.0_dp, pvalue=0.0_dp, mcse=0.0_dp
        integer, allocatable :: lags(:)
        real(dp), allocatable :: ratio(:), zstat(:), pvalues(:), adjusted_pvalues(:), null_max(:)
    end type wright_vr_results
    type, public :: automatic_vr_results
        integer :: status=lmd_invalid, nobs=0, nboot=0, seed=12345, nvalid=0, nfailed=0
        logical :: automatic=.true., fft=.false.
        character(len=10) :: wild='rademacher'
        real(dp) :: bandwidth=0.0_dp, pilot_ar1=0.0_dp, ratio=0.0_dp, ratio_minus_one=0.0_dp
        real(dp) :: statistic=0.0_dp, pvalue=0.0_dp, bootstrap_pvalue=0.0_dp, bootstrap_mcse=0.0_dp
        real(dp), allocatable :: bootstrap_statistics(:), bootstrap_bandwidths(:)
    end type automatic_vr_results
    type, public :: automatic_portmanteau_results
        integer :: status=lmd_invalid, nobs=0, max_lag=0, lag=0
        logical :: robust=.true., adjusted=.true., aic=.false.
        real(dp) :: q=2.4_dp, penalty=0.0_dp, max_z=0.0_dp, statistic=0.0_dp, pvalue=0.0_dp
        real(dp), allocatable :: zstat(:), q_path(:), criterion(:)
    end type automatic_portmanteau_results
    type, public :: generalized_spectral_results
        integer :: status=lmd_invalid, nobs=0, max_lag=0, nboot=199, seed=12345
        character(len=10) :: wild='mammen'
        real(dp) :: bandwidth=1.0_dp, statistic=0.0_dp, pvalue=0.0_dp, mcse=0.0_dp
        real(dp), allocatable :: lag_contributions(:), bootstrap_statistics(:)
    end type generalized_spectral_results
    type, public :: multivariate_spectral_results
        integer :: status=lmd_invalid, nobs=0, nvar=0, nactive=0, max_lag=0, nboot=199, seed=12345
        integer :: nfreq=0, projection_seed=54321
        character(len=10) :: wild='mammen', method='exact'
        real(dp) :: bandwidth=1.0_dp, statistic=0.0_dp, pvalue=0.0_dp, mcse=0.0_dp
        real(dp), allocatable :: lag_contributions(:), bootstrap_statistics(:), frequencies(:,:)
    end type multivariate_spectral_results
    type, public :: spectral_independence_results
        integer :: status=lmd_invalid, nobs=0, nvar=0, nactive=0, max_lag=0, nperm=199, seed=12345
        integer :: nfreq=0, projection_seed=54321
        character(len=10) :: method='exact'
        real(dp) :: bandwidth=1.0_dp, statistic=0.0_dp, pvalue=0.0_dp, mcse=0.0_dp
        real(dp), allocatable :: lag_contributions(:), lag_pvalue(:), permutation_statistics(:), frequencies(:,:,:)
    end type spectral_independence_results
    type, public :: dominguez_lobato_results
        integer :: status=lmd_invalid, nobs=0, nused=0, lags=1, nboot=199, seed=12345
        character(len=10) :: wild='mammen', algorithm=''
        real(dp) :: cvm=0.0_dp, ks=0.0_dp, cvm_pvalue=0.0_dp, ks_pvalue=0.0_dp
        real(dp) :: cvm_mcse=0.0_dp, ks_mcse=0.0_dp
        real(dp), allocatable :: bootstrap_cvm(:), bootstrap_ks(:)
    end type dominguez_lobato_results
    type, public :: dfa_results
        integer :: status=lmd_invalid, nobs=0, order=1
        logical :: two_sided=.true.
        integer, allocatable :: scales(:), segments(:)
        real(dp), allocatable :: fluctuation(:), log_fluctuation(:)
        real(dp) :: exponent=0.0_dp, intercept=0.0_dp, r_squared=0.0_dp
    end type dfa_results
    public :: lo_rs_test, rescaled_range, rs_limit_cdf, rs_limit_sf
    public :: variance_ratio_test, detrended_fluctuation_analysis
    public :: chow_denning_test, maximum_modulus_sf
    public :: wright_variance_ratio_test, automatic_variance_ratio_test, quadratic_spectral_kernel
    public :: automatic_portmanteau_test, generalized_spectral_test
    public :: multivariate_spectral_test, spectral_independence_test
    public :: dominguez_lobato_test
contains
    ! Subtract a common location before scaling whenever subtraction is safe.
    ! This preserves variations in observations with a large common offset.
    subroutine centered(x,u,scale,status)
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: u(:)
        real(dp), intent(out) :: scale
        integer, intent(out) :: status
        integer :: n
        status=lmd_invalid; scale=0.0_dp
        n=size(x)
        if (n<3.or.n>max_n) return
        if (.not.all(ieee_is_finite(x))) return
        allocate(u(n))
        scale=maxval(abs(x))
        if (scale<=huge(1.0_dp)/2.0_dp.or.minval(x)>=0.0_dp.or.maxval(x)<=0.0_dp) then
            u=x-x(1)
            scale=maxval(abs(u))
            if (scale>0.0_dp) u=u/scale
        else
            u=x/scale-x(1)/scale
        end if
        u=u-sum(u)/real(n,dp)
        if (dot_product(u,u)<=0.0_dp) then
            status=lmd_degenerate
        else
            status=lmd_success
        end if
    end subroutine centered

    subroutine cumulative(u,p)
        real(dp), intent(in) :: u(:)
        real(dp), allocatable, intent(out) :: p(:)
        real(dp) :: c,y,t
        integer :: i
        allocate(p(0:size(u)))
        p(0)=0.0_dp; c=0.0_dp
        do i=1,size(u)
            y=u(i)-c; t=p(i-1)+y
            c=(t-p(i-1))-y; p(i)=t
        end do
    end subroutine cumulative

    ! The limiting range of a standard Brownian bridge (Kuiper distribution).
    ! The Jacobi-transformed series avoids cancellation for small arguments.
    function rs_limit_cdf(x) result(p)
        real(dp), intent(in) :: x
        real(dp) :: p,s,a,k2,term
        integer :: k
        if (ieee_is_nan(x)) then
            p=x
        else if (x<=0.07_dp) then
            p=0.0_dp
        else if (x>=1.2_dp) then
            p=1.0_dp-rs_upper_series(x)
        else
            a=pi*pi/(2.0_dp*x*x)
            ! Factor in the first exponential in log space to preserve tails.
            s=0.0_dp
            do k=1,100
                k2=real(k,dp)**2
                term=k2*exp(-a*(k2-1.0_dp)); s=s+term
                if (term<=epsilon(1.0_dp)*s) exit
            end do
            p=exp(0.5_dp*log(2.0_dp*pi)+2.0_dp*log(pi)-3.0_dp*log(x)-a+log(s))
        end if
        if (.not.ieee_is_nan(p)) p=max(0.0_dp,min(1.0_dp,p))
    end function rs_limit_cdf

    function rs_upper_series(x) result(p)
        real(dp), intent(in) :: x
        real(dp) :: p,a,t,s,term
        integer :: k
        p=0.0_dp
        if (x>=20.0_dp) return
        a=2.0_dp*x*x; s=0.0_dp
        do k=1,100
            t=a*real(k,dp)**2
            term=(2.0_dp*t-1.0_dp)*exp(-(t-a)); s=s+term
            if (term<=epsilon(1.0_dp)*s) exit
        end do
        p=exp(log(2.0_dp*s)-a)
    end function rs_upper_series

    function rs_limit_sf(x) result(p)
        real(dp), intent(in) :: x
        real(dp) :: p
        if (ieee_is_nan(x)) then
            p=x
        else if (x<1.2_dp) then
            p=1.0_dp-rs_limit_cdf(x)
        else
            p=rs_upper_series(x)
        end if
        if (.not.ieee_is_nan(p)) p=max(0.0_dp,min(1.0_dp,p))
    end function rs_limit_sf

    function rescaled_range(x) result(res)
        real(dp), intent(in) :: x(:)
        type(rescaled_range_results) :: res
        res=lo_rs_test(x,bandwidth=0)
    end function rescaled_range

    function lo_rs_test(x,bandwidth) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: bandwidth
        type(rescaled_range_results) :: res
        real(dp), allocatable :: u(:),p(:)
        real(dp) :: scale,s2,lrv,rho,r,logq,w,comp,term,t
        integer :: n,q,j
        n=size(x); res%nobs=n
        call centered(x,u,scale,res%status)
        if (res%status/=lmd_success) return
        res%status=lmd_invalid
        s2=dot_product(u,u)
        if (present(bandwidth)) then
            q=bandwidth
            if (q<0.or.q>=n) return
        else
            ! Lo's AR(1) plug-in using the lag-one sample autocorrelation.
            rho=dot_product(u(2:),u(:n-1))/s2
            q=0
            if (abs(rho)>0.0_dp) then
                if (abs(rho)>=1.0_dp) then
                    q=n-1
                else
                    logq=(log(1.5_dp*real(n,dp))+2.0_dp* &
                        log(2.0_dp*abs(rho)/(1.0_dp-rho*rho)))/3.0_dp
                    q=int(min(real(n-1,dp),exp(logq)))
                end if
            end if
        end if
        res%bandwidth=q
        call cumulative(u,p)
        r=maxval(p)-minval(p)
        lrv=s2
        if (q>0) then
            ! The Bartlett quadratic form equals the sum of squares of
            ! zero-padded rolling sums of width q+1, divided by q+1.
            ! This is nonnegative and O(n+q), even for large bandwidths.
            lrv=0.0_dp; comp=0.0_dp
            do j=1,n+q
                w=p(min(j,n))-p(max(0,j-q-1))
                term=w*w-comp; t=lrv+term
                comp=(t-lrv)-term; lrv=t
            end do
            lrv=lrv/real(q+1,dp)
        end if
        if (lrv<=0.0_dp.or..not.ieee_is_finite(lrv)) then
            res%status=lmd_numerical; return
        end if
        res%range_ratio=r/sqrt(s2/real(n,dp))
        res%long_run_variance_ratio=lrv/s2
        res%statistic=r/sqrt(lrv)
        res%p_lower=rs_limit_cdf(res%statistic); res%p_upper=rs_limit_sf(res%statistic)
        res%pvalue=min(1.0_dp,2.0_dp*min(res%p_lower,res%p_upper))
        res%status=lmd_success
    end function lo_rs_test

    ! Lo-MacKinlay overlapping, finite-sample corrected variance ratio.
    ! x contains increments, not price levels. Drift is estimated.
    function variance_ratio_test(x,lag,robust) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: lag
        logical, intent(in), optional :: robust
        type(variance_ratio_results) :: res
        real(dp), allocatable :: u(:),p(:),squares(:),v(:)
        real(dp) :: scale,s2,q,nr,den,w
        integer :: n,j
        n=size(x); res%nobs=n; res%lag=lag
        if (present(robust)) res%robust=robust
        if (lag<2.or.lag>=n) return
        call centered(x,u,scale,res%status)
        if (res%status/=lmd_success) return
        if (res%robust.and.int(n,int64)*(lag-1)>max_work) then
            res%status=lmd_budget; return
        end if
        s2=dot_product(u,u); q=real(lag,dp); nr=real(n,dp)
        call cumulative(u,p)
        v=p(lag:n)-p(0:n-lag)
        den=q*real(n-lag+1,dp)*(1.0_dp-q/nr)
        res%ratio=(dot_product(v,v)/s2)*((nr-1.0_dp)/den)
        if (res%robust) then
            squares=(u/sqrt(s2))**2
            do j=1,lag-1
                w=2.0_dp*(1.0_dp-real(j,dp)/q)
                res%variance=res%variance+w*w*dot_product(squares(1+j:),squares(:n-j))
            end do
        else
            res%variance=2.0_dp*(2.0_dp*q-1.0_dp)*(q-1.0_dp)/(3.0_dp*q*nr)
        end if
        if (res%variance<=0.0_dp.or..not.ieee_is_finite(res%variance)) then
            res%status=lmd_degenerate; return
        end if
        res%statistic=(res%ratio-1.0_dp)/sqrt(res%variance)
        res%pvalue=erfc(abs(res%statistic)/sqrt(2.0_dp))
        res%status=lmd_success
    end function variance_ratio_test

    ! Tail of the infinite-degrees-of-freedom studentized maximum modulus.
    ! Repeated union probabilities avoid cancellation when a normal tail is tiny.
    real(dp) function maximum_modulus_sf(z,k) result(p)
        real(dp), intent(in) :: z
        integer, intent(in) :: k
        real(dp) :: tail
        integer :: m
        p=ieee_value(0.0_dp,ieee_quiet_nan)
        if (k<1.or.ieee_is_nan(z)) return
        if (z<0.0_dp) then
            p=1.0_dp; return
        end if
        p=0.0_dp; tail=erfc(z/sqrt(2.0_dp)); m=k
        do while (m>0)
            if (mod(m,2)==1) p=p+(1.0_dp-p)*tail
            m=m/2
            if (m>0) tail=tail+(1.0_dp-tail)*tail
        end do
        p=min(1.0_dp,p)
    end function maximum_modulus_sf

    ! Compute all VR statistics on the same normalized and centered returns.
    ! Share the prefix sums and squared-return cross-products over horizons.
    subroutine vr_joint_components(u,lags,robust,ratio,variance,z,status)
        real(dp), intent(in) :: u(:)
        integer, intent(in) :: lags(:)
        logical, intent(in) :: robust
        real(dp), intent(out) :: ratio(:)
        real(dp), intent(out) :: variance(:)
        real(dp), intent(out) :: z(:)
        integer, intent(out) :: status
        real(dp), allocatable :: p(:),squares(:),cross(:),v(:)
        real(dp) :: s2,nr,q,den,w
        integer :: n,i,j,h
        n=size(u); nr=real(n,dp); s2=dot_product(u,u)
        status=lmd_degenerate
        if (s2<=0.0_dp) return
        call cumulative(u,p)
        if (robust) then
            squares=(u/sqrt(s2))**2
            allocate(cross(maxval(lags)-1))
            do j=1,size(cross)
                cross(j)=dot_product(squares(j+1:),squares(:n-j))
            end do
        end if
        do i=1,size(lags)
            h=lags(i); q=real(h,dp)
            v=p(h:n)-p(0:n-h)
            den=q*real(n-h+1,dp)*(1.0_dp-q/nr)
            ratio(i)=(dot_product(v,v)/s2)*((nr-1.0_dp)/den)
            if (robust) then
                variance(i)=0.0_dp
                do j=1,h-1
                    w=2.0_dp*(1.0_dp-real(j,dp)/q)
                    variance(i)=variance(i)+w*w*cross(j)
                end do
            else
                variance(i)=2.0_dp*(2.0_dp*q-1.0_dp)*(q-1.0_dp)/(3.0_dp*q*nr)
            end if
            if (variance(i)<=0.0_dp.or..not.ieee_is_finite(variance(i))) return
            z(i)=(ratio(i)-1.0_dp)/sqrt(variance(i))
        end do
        status=lmd_numerical
        if (.not.all(ieee_is_finite(z))) return
        status=lmd_success
    end subroutine vr_joint_components

    ! Park-Miller generator, using exact int64 arithmetic and a local state.
    real(dp) function vr_uniform(state) result(u)
        integer(int64), intent(inout) :: state
        state=modulo(48271_int64*state,2147483647_int64)
        u=real(state,dp)/2147483647.0_dp
    end function vr_uniform

    subroutine vr_wild_sample(u,method,state,sample)
        real(dp), intent(in) :: u(:)
        character(len=*), intent(in) :: method
        integer(int64), intent(inout) :: state
        real(dp), intent(out) :: sample(:)
        real(dp), parameter :: root5=sqrt(5.0_dp), mlo=(1.0_dp-root5)/2.0_dp, mhi=(1.0_dp+root5)/2.0_dp
        real(dp) :: a,b,r,theta
        integer :: i
        select case(method)
        case('rademacher')
            do i=1,size(u)
                a=vr_uniform(state)
                sample(i)=u(i)*merge(-1.0_dp,1.0_dp,a<0.5_dp)
            end do
        case('mammen')
            do i=1,size(u)
                a=vr_uniform(state)
                sample(i)=u(i)*merge(mlo,mhi,a<mhi/root5)
            end do
        case('normal')
            do i=1,size(u),2
                a=vr_uniform(state); b=vr_uniform(state)
                r=sqrt(-2.0_dp*log(a)); theta=2.0_dp*pi*b
                sample(i)=u(i)*r*cos(theta)
                if (i<size(u)) sample(i+1)=u(i+1)*r*sin(theta)
            end do
        end select
    end subroutine vr_wild_sample

    function chow_denning_test(x,lags,robust,nboot,seed,wild) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: lags(:)
        logical, intent(in), optional :: robust
        integer, intent(in), optional :: nboot
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        type(chow_denning_results) :: res
        real(dp), allocatable :: u(:),sample(:),ub(:),rat(:),var(:),z(:),threshold(:)
        integer, allocatable :: individual(:),adjusted(:)
        real(dp) :: scale,peak,tol,nan,denom
        integer :: n,k,i,b,s,joint_count,istat
        integer(int64) :: state,cost
        n=size(x); k=size(lags); res%nobs=n
        if (present(robust)) res%robust=robust
        if (present(nboot)) res%nboot=nboot
        if (present(seed)) res%seed=seed
        if (present(wild)) then
            select case(trim(wild))
            case('rademacher','mammen','normal')
                res%wild=trim(wild)
            case default
                return
            end select
        end if
        if (n<3.or.n>max_n.or.k<1.or.k>256) return
        if (any(lags<2).or.any(lags>=n)) return
        do i=2,k
            if (any(lags(:i-1)==lags(i))) return
        end do
        if (res%nboot<0.or.res%nboot>100000.or.res%seed<1.or.res%seed>=2147483647) return
        cost=int(n,int64)*(int(k,int64)+4_int64)
        if (res%robust) cost=cost+int(n,int64)*(maxval(lags)-1)+sum(int(lags-1,int64))
        if (cost*(int(res%nboot,int64)+1_int64)>200000000_int64) then
            res%status=lmd_budget; return
        end if
        call centered(x,u,scale,res%status)
        if (res%status/=lmd_success) return
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%bootstrap_pvalue=nan; res%bootstrap_mcse=nan
        res%lags=lags
        allocate(res%ratio(k),res%variance(k),res%zstat(k),res%individual_pvalue(k),res%adjusted_pvalue(k))
        call vr_joint_components(u,lags,res%robust,res%ratio,res%variance,res%zstat,res%status)
        if (res%status/=lmd_success) return
        res%statistic=maxval(abs(res%zstat)); i=maxloc(abs(res%zstat),dim=1); res%worst_lag=lags(i)
        res%pvalue=maximum_modulus_sf(res%statistic,k)
        do i=1,k
            res%individual_pvalue(i)=erfc(abs(res%zstat(i))/sqrt(2.0_dp))
            res%adjusted_pvalue(i)=maximum_modulus_sf(abs(res%zstat(i)),k)
        end do
        if (res%nboot==0) return
        allocate(sample(n),rat(k),var(k),z(k),individual(k),adjusted(k),threshold(k))
        allocate(res%bootstrap_max(res%nboot),res%bootstrap_individual_pvalue(k),res%bootstrap_adjusted_pvalue(k))
        res%bootstrap_max=nan; res%bootstrap_individual_pvalue=nan; res%bootstrap_adjusted_pvalue=nan
        individual=0; adjusted=0; joint_count=0; state=int(res%seed,int64)
        ! Count ties as exceedances, with a small tolerance for roundoff in discrete draws.
        threshold=abs(res%zstat)-64.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(res%zstat))
        tol=64.0_dp*epsilon(1.0_dp)*max(1.0_dp,res%statistic)
        do b=1,res%nboot
            call vr_wild_sample(u,res%wild,state,sample)
            call centered(sample,ub,scale,istat)
            if (istat==lmd_success) call vr_joint_components(ub,lags,res%robust,rat,var,z,istat)
            if (istat/=lmd_success) cycle
            peak=maxval(abs(z)); res%bootstrap_max(b)=peak
            res%nvalid=res%nvalid+1
            if (peak>=res%statistic-tol) joint_count=joint_count+1
            do s=1,k
                if (abs(z(s))>=threshold(s)) individual(s)=individual(s)+1
                if (peak>=threshold(s)) adjusted(s)=adjusted(s)+1
            end do
        end do
        res%nfailed=res%nboot-res%nvalid
        if (res%nvalid==0) then
            res%status=lmd_degenerate; return
        end if
        denom=real(res%nvalid+1,dp)
        res%bootstrap_pvalue=real(joint_count+1,dp)/denom
        res%bootstrap_individual_pvalue=real(individual+1,dp)/denom
        res%bootstrap_adjusted_pvalue=real(adjusted+1,dp)/denom
        res%bootstrap_mcse=sqrt(res%bootstrap_pvalue*(1.0_dp-res%bootstrap_pvalue)/denom)
    end function chow_denning_test

    ! Stable merge sort of indices, with ties retained for midrank scoring.
    recursive subroutine vr_rank_order(x,idx,tmp,lo,hi)
        real(dp), intent(in) :: x(:)
        integer, intent(inout) :: idx(:)
        integer, intent(inout) :: tmp(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: m,i,j,k
        if (lo>=hi) return
        m=lo+(hi-lo)/2
        call vr_rank_order(x,idx,tmp,lo,m)
        call vr_rank_order(x,idx,tmp,m+1,hi)
        i=lo; j=m+1
        do k=lo,hi
            if (i>m) then
                tmp(k)=idx(j); j=j+1
            else if (j>hi) then
                tmp(k)=idx(i); i=i+1
            else if (x(idx(i))<=x(idx(j))) then
                tmp(k)=idx(i); i=i+1
            else
                tmp(k)=idx(j); j=j+1
            end if
        end do
        idx(lo:hi)=tmp(lo:hi)
    end subroutine vr_rank_order

    subroutine vr_rank_scores(x,method,score,nties)
        real(dp), intent(in) :: x(:)
        character(len=*), intent(in) :: method
        real(dp), intent(out) :: score(:)
        integer, intent(out) :: nties
        integer, allocatable :: idx(:),tmp(:)
        integer :: n,i,j
        real(dp) :: r,v
        n=size(x); nties=0
        allocate(idx(n),tmp(n)); idx=[(i,i=1,n)]
        call vr_rank_order(x,idx,tmp,1,n)
        i=1
        do while(i<=n)
            j=i
            do while(j<n)
                if (x(idx(j+1))/=x(idx(i))) exit
                j=j+1
            end do
            r=0.5_dp*(real(i,dp)+real(j,dp))
            if (method=='r1') then
                ! Common scale cancels from VR; retain exact half-integer scores.
                v=r-0.5_dp*real(n+1,dp)
            else
                ! Symmetric evaluation avoids cancellation in the upper tail.
                v=normal_ppf(min(r,real(n+1,dp)-r)/real(n+1,dp))
                if (r>0.5_dp*real(n+1,dp)) v=-v
            end if
            score(idx(i:j))=v
            nties=nties+j-i
            i=j+1
        end do
    end subroutine vr_rank_scores

    subroutine wright_components(score,lags,ratio,z)
        real(dp), intent(in) :: score(:)
        integer, intent(in) :: lags(:)
        real(dp), intent(out) :: ratio(:)
        real(dp), intent(out) :: z(:)
        real(dp), allocatable :: p(:)
        real(dp) :: s,phi,q
        integer :: n,i,h
        n=size(score); s=dot_product(score,score)
        call cumulative(score,p)
        do i=1,size(lags)
            h=lags(i); q=real(h,dp)
            ratio(i)=sum((p(h:n)-p(0:n-h))**2)/(q*s)
            phi=2.0_dp*(2.0_dp*q-1.0_dp)*(q-1.0_dp)/(3.0_dp*q*real(n,dp))
            z(i)=(ratio(i)-1.0_dp)/sqrt(phi)
        end do
    end subroutine wright_components

    ! Uniform discrete index using rejection rather than a biased modulo mapping.
    integer function vr_random_index(state,n) result(j)
        integer(int64), intent(inout) :: state
        integer, intent(in) :: n
        integer(int64) :: bound,v
        bound=2147483646_int64-modulo(2147483646_int64,int(n,int64))
        do
            state=modulo(48271_int64*state,2147483647_int64)
            v=state-1_int64
            if (v<bound) exit
        end do
        j=int(modulo(v,int(n,int64)))+1
    end function vr_random_index

    subroutine vr_next_permutation(idx)
        integer, intent(inout) :: idx(:)
        integer :: i,j,k,n,v
        n=size(idx); i=n-1
        do while(i>=1)
            if (idx(i)<idx(i+1)) exit
            i=i-1
        end do
        if (i==0) return
        j=n
        do while(idx(j)<=idx(i))
            j=j-1
        end do
        v=idx(i); idx(i)=idx(j); idx(j)=v
        j=n; k=i+1
        do while(k<j)
            v=idx(k); idx(k)=idx(j); idx(j)=v
            k=k+1; j=j-1
        end do
    end subroutine vr_next_permutation

    function wright_variance_ratio_test(x,lags,method,nsim,seed,exact,location) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: lags(:)
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: nsim
        integer, intent(in), optional :: seed
        logical, intent(in), optional :: exact
        real(dp), intent(in), optional :: location
        type(wright_vr_results) :: res
        real(dp), allocatable :: score(:),sample(:),u(:),ratio(:),z(:),threshold(:)
        integer, allocatable :: idx(:),ind(:),adj(:)
        integer :: n,k,i,j,b,count_joint,s,offset
        integer(int64) :: state,cost
        real(dp) :: scale,nan,peak,den,v,tol,a
        n=size(x); k=size(lags); res%nobs=n
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%pvalue=nan; res%mcse=nan
        if (present(method)) then
            select case(trim(method))
            case('r1','r2','s1','s2')
                res%method=method
            case default
                return
            end select
        end if
        if (present(nsim)) res%nsim=nsim
        if (present(seed)) res%seed=seed
        if (present(exact)) res%exact=exact
        if (present(location)) then
            if (res%method/='s1'.or..not.ieee_is_finite(location)) return
            res%location=location
        end if
        if (n<3.or.n>max_n.or.k<1.or.k>256) return
        if (res%nsim<0.or.res%nsim>100000.or.res%seed<1.or.res%seed>=2147483647) return
        if (any(lags<2).or.any(lags>=n).or..not.all(ieee_is_finite(x))) return
        do i=2,k
            if (any(lags(:i-1)==lags(i))) return
        end do
        if (res%exact) then
            if (res%method=='s1') then
                if (n>20) then
                    res%status=lmd_budget; return
                end if
                res%nsim=2**n
            else
                if (n>9) then
                    res%status=lmd_budget; return
                end if
                res%nsim=1
                do i=2,n
                    res%nsim=res%nsim*i
                end do
            end if
        end if
        cost=int(n,int64)*(int(k,int64)+5_int64)*(int(res%nsim,int64)+1_int64)
        if (res%method=='r2') cost=cost+64_int64*n
        if (cost>200000000_int64) then
            res%status=lmd_budget; return
        end if
        allocate(score(n))
        select case(res%method)
        case('r1','r2')
            call vr_rank_scores(x,res%method,score,res%nties)
        case('s1')
            ! Atoms at the null location invalidate the fair-sign reference law.
            res%nties=count(x==res%location)
            if (res%nties>0) return
            score=merge(1.0_dp,-1.0_dp,x>res%location)
        case('s2')
            call centered(x,u,scale,res%status)
            if (res%status/=lmd_success) return
            res%nties=count(u==0.0_dp)
            score=merge(1.0_dp,-1.0_dp,u>0.0_dp)
            ! Mean-based signs, conditional permutation null under exchangeability.
            ! Use a scaled mean here to avoid overflow in reporting the location.
            a=maxval(abs(x))
            res%location=a*(sum(x/a)/real(n,dp))
        end select
        if (all(score==score(1)).and.res%method/='s1') then
            res%status=lmd_degenerate; return
        end if
        res%lags=lags
        allocate(res%ratio(k),res%zstat(k),res%pvalues(k),res%adjusted_pvalues(k))
        res%pvalues=nan; res%adjusted_pvalues=nan
        call wright_components(score,lags,res%ratio,res%zstat)
        res%statistic=maxval(abs(res%zstat)); res%worst_lag=lags(maxloc(abs(res%zstat),dim=1))
        res%status=lmd_success
        if (res%nsim==0) return
        allocate(sample(n),idx(n),ratio(k),z(k),threshold(k),ind(k),adj(k),res%null_max(res%nsim))
        idx=[(i,i=1,n)]; state=int(res%seed,int64)
        ind=0; adj=0; count_joint=0
        threshold=abs(res%zstat)-128.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(res%zstat))
        tol=128.0_dp*epsilon(1.0_dp)*max(1.0_dp,res%statistic)
        do b=1,res%nsim
            if (res%method=='s1') then
                do i=1,n
                    if (res%exact) then
                        sample(i)=merge(1.0_dp,-1.0_dp,btest(b-1,i-1))
                    else
                        v=vr_uniform(state)
                        sample(i)=merge(1.0_dp,-1.0_dp,v>=0.5_dp)
                    end if
                end do
            else if (res%exact) then
                sample=score(idx)
                call vr_next_permutation(idx)
            else
                sample=score
                do i=n,2,-1
                    j=vr_random_index(state,i)
                    v=sample(i); sample(i)=sample(j); sample(j)=v
                end do
            end if
            call wright_components(sample,lags,ratio,z)
            peak=maxval(abs(z)); res%null_max(b)=peak
            if (peak>=res%statistic-tol) count_joint=count_joint+1
            do s=1,k
                if (abs(z(s))>=threshold(s)) ind(s)=ind(s)+1
                if (peak>=threshold(s)) adj(s)=adj(s)+1
            end do
        end do
        offset=merge(0,1,res%exact)
        den=real(res%nsim+offset,dp)
        res%pvalue=real(count_joint+offset,dp)/den
        res%pvalues=real(ind+offset,dp)/den
        res%adjusted_pvalues=real(adj+offset,dp)/den
        if (res%exact) then
            res%mcse=0.0_dp
        else
            res%mcse=sqrt(res%pvalue*(1.0_dp-res%pvalue)/den)
        end if
    end function wright_variance_ratio_test

    ! Quadratic spectral kernel in terms of t=6*pi*x/5.  The Taylor branch
    ! removes cancellation at zero (also useful for other HAC applications).
    pure elemental real(dp) function quadratic_spectral_kernel(x) result(w)
        real(dp), intent(in) :: x
        real(dp) :: t,t2
        if (ieee_is_nan(x)) then
            w=x
        else if (abs(x)>sqrt(huge(1.0_dp))/4.0_dp) then
            w=0.0_dp
        else
            t=(6.0_dp*pi/5.0_dp)*abs(x)
            t2=t*t
            if (t<0.1_dp) then
                w=1.0_dp+t2*(-1.0_dp/10.0_dp+t2*(1.0_dp/280.0_dp+t2*(-1.0_dp/15120.0_dp+ &
                    t2*(1.0_dp/1330560.0_dp-t2/172972800.0_dp))))
            else
                w=3.0_dp*(sin(t)/t-cos(t))/t2
            end if
        end if
    end function quadratic_spectral_kernel

    subroutine avr_components(u,fixed,bandwidth,ratio,z,rho,delta,spectral)
        real(dp), intent(in) :: u(:)
        real(dp), intent(in) :: fixed
        real(dp), intent(out) :: bandwidth
        real(dp), intent(out) :: ratio
        real(dp), intent(out) :: z
        real(dp), intent(out) :: rho
        real(dp), intent(out) :: delta
        logical, intent(in) :: spectral
        real(dp) :: s,den,w,v,c,t,y,rpilot
        complex(dp), allocatable :: f(:)
        integer :: n,i,nfft
        n=size(u); s=dot_product(u,u)
        den=dot_product(u(:n-1),u(:n-1))
        rho=0.0_dp
        if (den>0.0_dp) rho=dot_product(u(:n-1),u(2:))/den
        bandwidth=fixed
        if (fixed==0.0_dp) then
            rpilot=max(-0.999_dp,min(0.999_dp,rho))
            bandwidth=1.3221_dp*(4.0_dp*rpilot**2*real(n,dp)/(1.0_dp-rpilot)**4)**0.2_dp
            bandwidth=max(1.0_dp,min(real(n,dp),bandwidth))
        end if
        if (spectral) then
            nfft=nextpow2(2*n-1)
            allocate(f(nfft)); f=cmplx(0.0_dp,0.0_dp,dp); f(:n)=cmplx(u,0.0_dp,dp)
            call fft1d(f,.false.)
            f=f*conjg(f)
            call fft1d(f,.true.)
        end if
        delta=0.0_dp; c=0.0_dp
        do i=1,n-1
            w=quadratic_spectral_kernel(real(i,dp)/bandwidth)
            if (spectral) then
                v=real(f(i+1),dp)
            else
                v=dot_product(u(:n-i),u(i+1:))
            end if
            y=2.0_dp*w*(v/s)-c; t=delta+y
            c=(t-delta)-y; delta=t
        end do
        ratio=1.0_dp+delta
        z=sqrt(real(n,dp)/bandwidth)*delta/sqrt(2.0_dp)
    end subroutine avr_components

    function automatic_variance_ratio_test(x,bandwidth,nboot,seed,wild,fft) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: bandwidth
        integer, intent(in), optional :: nboot
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        logical, intent(in), optional :: fft
        type(automatic_vr_results) :: res
        real(dp), allocatable :: u(:),sample(:),ub(:)
        real(dp) :: scale,fixed,nan,bw,vr,z,rho,d,tol,den
        integer :: n,b,s,nfft,exceed
        integer(int64) :: cost,state
        n=size(x); res%nobs=n
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%bootstrap_pvalue=nan; res%bootstrap_mcse=nan
        if (n<3.or.n>max_n) return
        fixed=0.0_dp
        if (present(bandwidth)) then
            if (.not.ieee_is_finite(bandwidth)) return
            if (bandwidth<1.0_dp.or.bandwidth>real(n,dp)) return
            fixed=bandwidth; res%automatic=.false.
        end if
        if (present(nboot)) res%nboot=nboot
        if (present(seed)) res%seed=seed
        if (present(wild)) then
            select case(trim(wild))
            case('rademacher','mammen','normal')
                res%wild=wild
            case default
                return
            end select
        end if
        res%fft=n>128
        if (present(fft)) res%fft=fft
        if (res%nboot<0.or.res%nboot>100000.or.res%seed<1.or.res%seed>=2147483647) return
        if (res%fft) then
            nfft=nextpow2(2*n-1)
            cost=2_int64*nfft*(bit_size(nfft)-leadz(nfft)-1)+5_int64*n
        else
            cost=int(n,int64)*(n-1)/2+5_int64*n
        end if
        if (cost>200000000_int64/(int(res%nboot,int64)+1_int64)) then
            res%status=lmd_budget; return
        end if
        call centered(x,u,scale,res%status)
        if (res%status/=lmd_success) return
        call avr_components(u,fixed,res%bandwidth,res%ratio,res%statistic,res%pilot_ar1,res%ratio_minus_one,res%fft)
        if (.not.ieee_is_finite(res%statistic)) then
            res%status=lmd_numerical; return
        end if
        res%pvalue=erfc(abs(res%statistic)/sqrt(2.0_dp))
        if (res%nboot==0) return
        allocate(sample(n),res%bootstrap_statistics(res%nboot),res%bootstrap_bandwidths(res%nboot))
        res%bootstrap_statistics=nan; res%bootstrap_bandwidths=nan
        state=int(res%seed,int64); exceed=0
        tol=128.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(res%statistic))
        do b=1,res%nboot
            call vr_wild_sample(u,res%wild,state,sample)
            call centered(sample,ub,scale,s)
            if (s/=lmd_success) cycle
            call avr_components(ub,fixed,bw,vr,z,rho,d,res%fft)
            if (.not.ieee_is_finite(z)) cycle
            res%nvalid=res%nvalid+1
            res%bootstrap_statistics(b)=z; res%bootstrap_bandwidths(b)=bw
            if (abs(z)>=abs(res%statistic)-tol) exceed=exceed+1
        end do
        res%nfailed=res%nboot-res%nvalid
        if (res%nvalid==0) then
            res%status=lmd_degenerate; return
        end if
        den=real(res%nvalid+1,dp)
        res%bootstrap_pvalue=real(exceed+1,dp)/den
        res%bootstrap_mcse=sqrt(res%bootstrap_pvalue*(1.0_dp-res%bootstrap_pvalue)/den)
    end function automatic_variance_ratio_test





    function detrended_fluctuation_analysis(x,scales,order,two_sided) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: scales(:)
        integer, intent(in), optional :: order
        logical, intent(in), optional :: two_sided
        type(dfa_results) :: res
        real(dp), allocatable :: u(:),p(:),t(:),b(:),y(:),ls(:),lf(:)
        real(dp) :: scale,sse,ref_ss,ss,ss_ref,fl,xx,yy
        integer :: n,k,i,j,h,s,start,nseg,pass,npass
        n=size(x); k=size(scales); res%nobs=n
        if (present(order)) res%order=order
        if (present(two_sided)) res%two_sided=two_sided
        if (res%order<1.or.res%order>2.or.k<2) return
        if (any(scales<res%order+2).or.any(scales>n/2)) return
        if (any(scales(2:)<=scales(:k-1))) return
        npass=1
        if (res%two_sided) npass=2
        if (int(n,int64)*k*npass>max_work) then
            res%status=lmd_budget; return
        end if
        call centered(x,u,scale,res%status)
        if (res%status/=lmd_success) return
        call cumulative(u,p)
        res%scales=scales
        allocate(res%segments(k),res%fluctuation(k),res%log_fluctuation(k),ls(k),lf(k))
        do i=1,k
            s=scales(i); nseg=n/s
            allocate(t(s),b(s),y(s))
            ! Symmetric orthogonal discrete polynomial basis on the segment.
            t=[(2.0_dp*real(j-1,dp)/real(s-1,dp)-1.0_dp,j=1,s)]
            t=t-sum(t)/real(s,dp); t=t/sqrt(dot_product(t,t))
            b=t*t; b=b-sum(b)/real(s,dp); b=b-dot_product(b,t)*t
            b=b/sqrt(dot_product(b,b))
            sse=0.0_dp; ref_ss=0.0_dp
            do pass=1,npass
                do h=1,nseg
                    start=(h-1)*s
                    if (pass==2) start=n-h*s
                    y=p(start+1:start+s)-p(start)
                    y=y-sum(y)/real(s,dp)
                    ss_ref=dot_product(y,y); ref_ss=ref_ss+ss_ref
                    y=y-dot_product(y,t)*t
                    if (res%order==2) y=y-dot_product(y,b)*b
                    ss=dot_product(y,y); sse=sse+ss
                end do
            end do
            deallocate(t,b,y)
            if (sse<= (64.0_dp*epsilon(1.0_dp))**2*ref_ss) then
                res%status=lmd_degenerate; return
            end if
            res%segments(i)=nseg*npass
            fl=sqrt(sse/(real(s,dp)*real(res%segments(i),dp)))
            res%log_fluctuation(i)=log(fl)+log(scale)
            res%fluctuation(i)=fl*scale
            if (.not.ieee_is_finite(res%fluctuation(i)).or.res%fluctuation(i)<=0.0_dp) then
                res%status=lmd_numerical; return
            end if
        end do
        ls=log(real(scales,dp)); lf=res%log_fluctuation
        xx=sum(ls)/real(k,dp); yy=sum(lf)/real(k,dp)
        ls=ls-xx; lf=lf-yy
        res%exponent=dot_product(ls,lf)/dot_product(ls,ls)
        res%intercept=yy-res%exponent*xx
        ss=dot_product(lf,lf)
        if (ss>0.0_dp) then
            y=lf-res%exponent*ls
            res%r_squared=max(0.0_dp,1.0_dp-dot_product(y,y)/ss)
        end if
        res%status=lmd_success
    end function detrended_fluctuation_analysis
    ! Escanciano-Lobato (2009): choose the smallest maximizer of the
    ! penalized cumulative sum of squared robust autocorrelation t-statistics.
    function automatic_portmanteau_test(x, max_lag, robust, q, adjusted) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: max_lag
        logical, intent(in), optional :: robust
        real(dp), intent(in), optional :: q
        logical, intent(in), optional :: adjusted
        type(automatic_portmanteau_results) :: res
        real(dp), allocatable :: u(:), products(:)
        real(dp) :: scale, s, denom, rho, correction, best, penalty, threshold
        integer :: n, d, j, m

        n = size(x)
        res%nobs = n
        if (n < 3 .or. n > max_n) return
        d = min(10, n - 1)
        if (present(max_lag)) d = max_lag
        if (present(robust)) res%robust = robust
        if (present(q)) res%q = q
        if (present(adjusted)) res%adjusted = adjusted
        res%max_lag = d
        if (d < 1 .or. d >= n) return
        if (.not. ieee_is_finite(res%q)) return
        if (res%q <= 0.0_dp) return
        if (int(n, int64)*int(d, int64) > 200000000_int64) then
            res%status = lmd_budget
            return
        end if
        call centered(x, u, scale, res%status)
        if (res%status /= lmd_success) return
        allocate(products(n), res%zstat(d), res%q_path(d), res%criterion(d))
        s = dot_product(u, u)
        do j = 1, d
            m = n - j
            products(:m) = u(j+1:n)*u(:m)
            correction = 1.0_dp
            if (res%adjusted) correction = real(n, dp)/real(m, dp)
            if (res%robust) then
                ! Scale the lag products before squaring to avoid underflow.
                scale = maxval(abs(products(:m)))
                if (scale <= 0.0_dp) then
                    res%status = lmd_degenerate
                    return
                end if
                products(:m) = products(:m)/scale
                denom = sqrt(dot_product(products(:m), products(:m)))
                rho = sum(products(:m))/denom
                res%zstat(j) = sqrt(correction)*rho
            else
                rho = sum(products(:m))/s
                res%zstat(j) = sqrt(real(n, dp))*correction*rho
            end if
            res%q_path(j) = res%zstat(j)**2
            if (j > 1) res%q_path(j) = res%q_path(j) + res%q_path(j-1)
        end do
        ! Compare on the square-root scale, even when q is very large.
        threshold = sqrt(res%q)*sqrt(log(real(n, dp)))
        res%max_z = maxval(abs(res%zstat))
        res%aic = res%max_z > threshold
        penalty = log(real(n, dp))
        if (res%aic) penalty = 2.0_dp
        res%penalty = penalty
        best = -huge(1.0_dp)
        do j = 1, d
            res%criterion(j) = res%q_path(j) - penalty*real(j, dp)
            if (res%criterion(j) > best) then
                best = res%criterion(j)
                res%lag = j
            end if
        end do
        res%statistic = res%q_path(res%lag)
        res%pvalue = erfc(sqrt(res%statistic/2.0_dp))
        res%status = lmd_success
    end function automatic_portmanteau_test

    ! exp(-0.5*(distance/bandwidth)**2)-1, evaluated without subtractive
    ! cancellation for nearly constant Gaussian kernels. Distances are in SD units.
    pure real(dp) function gaussian_kernel_offset(distance, bandwidth) result(k)
        real(dp), intent(in) :: distance
        real(dp), intent(in) :: bandwidth
        real(dp) :: a, z
        if (abs(distance)/40.0_dp >= bandwidth) then
            k = -1.0_dp
        else
            a = distance/bandwidth
            z = -0.5_dp*a*a
            if (abs(z) < 1.0e-3_dp) then
                k = z*(1.0_dp+z*(0.5_dp+z*(1.0_dp/6.0_dp+z*(1.0_dp/24.0_dp+ &
                    z*(1.0_dp/120.0_dp+z/720.0_dp)))))
            else
                k = exp(z)-1.0_dp
            end if
        end if
    end function gaussian_kernel_offset

    ! Sum a symmetric quadratic form stored as a lower triangle with its
    ! off-diagonal entries already doubled. Also return an absolute error scale.
    subroutine gs_quadratic(a, w, value, bound)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(out) :: value
        real(dp), intent(out) :: bound
        real(dp) :: v, compensation, y, t
        integer :: i, n
        n = size(w)
        value = 0.0_dp
        bound = 0.0_dp
        compensation = 0.0_dp
        do i = 1, n
            v = w(i)*dot_product(a(i:n,i), w(i:n))
            y = v - compensation
            t = value + y
            compensation = (t-value)-y
            value = t
            bound = bound + abs(w(i))*dot_product(abs(a(i:n,i)), abs(w(i:n)))
        end do
    end subroutine gs_quadratic

    ! Escanciano-Velasco (2006), equations (14)-(15) and section 4.
    ! Standardize the data and use a Gaussian characteristic-function weight.
    ! The fixed-design wild bootstrap uses one common weight per observation.
    ! Build the summed quadratic form once, then evaluate each bootstrap draw
    ! in O(n**2), rather than O(max_lag*n**2) per draw.
    function generalized_spectral_test(x, max_lag, bandwidth, nboot, seed, wild) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: max_lag
        real(dp), intent(in), optional :: bandwidth
        integer, intent(in), optional :: nboot
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        type(generalized_spectral_results) :: res
        real(dp), allocatable :: u(:), kernel(:,:), a(:,:), rows(:), r(:), ones(:), w(:)
        real(dp) :: scale, sd, grand, factor, v, bnd, lag_stat, lag_bound, tol, kij, total
        integer :: n, d, m, j, i, k, b, exceed
        integer(int64) :: state, work

        n = size(x)
        res%nobs = n
        if (n < 3 .or. n > max_n) return
        d = n-1
        if (present(max_lag)) d = max_lag
        if (present(bandwidth)) res%bandwidth = bandwidth
        if (present(nboot)) res%nboot = nboot
        if (present(seed)) res%seed = seed
        if (present(wild)) then
            if (wild /= 'rademacher' .and. wild /= 'mammen' .and. wild /= 'normal') return
            res%wild = wild
        end if
        res%max_lag = d
        if (d < 1 .or. d >= n) return
        if (res%nboot < 0 .or. res%nboot > 100000) return
        if (res%seed < 1 .or. res%seed >= 2147483647) return
        if (.not. ieee_is_finite(res%bandwidth)) return
        if (res%bandwidth <= 0.0_dp) return
        ! Two n-by-n matrices, and an approximate operation count. The last
        ! lag has just one pair, hence its contribution is identically zero.
        if (n > 2500) then
            res%status = lmd_budget
            return
        end if
        work = int(n, int64)*int(n, int64)*(2_int64+int(res%nboot, int64))
        do j = 1, d
            m = n-j
            work = work + int(m, int64)*int(m, int64)
        end do
        if (work > 200000000_int64) then
            res%status = lmd_budget
            return
        end if
        call centered(x, u, scale, res%status)
        if (res%status /= lmd_success) return
        sd = sqrt(dot_product(u,u)/real(n,dp))
        u = u/sd
        allocate(kernel(n-1,n-1), a(n,n), rows(n-1), r(n-1), ones(n), w(n))
        allocate(res%lag_contributions(d))
        a = 0.0_dp
        ones = 1.0_dp
        res%lag_contributions = 0.0_dp
        res%pvalue = ieee_value(0.0_dp, ieee_quiet_nan)
        res%mcse = res%pvalue
        ! Store K-1 rather than K: double centering annihilates the constant
        ! matrix. Reuse the leading principal submatrices for every lag.
        do k = 1, n-1
            kernel(k,k) = 0.0_dp
            do i = k+1, n-1
                kij = gaussian_kernel_offset(u(i)-u(k), res%bandwidth)
                kernel(i,k) = kij
                kernel(k,i) = kij
            end do
        end do
        do i = 1, n-1
            rows(i) = sum(kernel(:,i))
        end do
        do j = 1, min(d,n-2)
            m = n-j
            ! Recompute row sums for unusually short prefixes, to avoid
            ! cancellation from repeatedly subtracting nearly equal totals.
            if (j > 1) then
                if (mod(j-1,32) == 0 .or. m <= 16) then
                    do i = 1, m
                        rows(i) = sum(kernel(:m,i))
                    end do
                else
                    rows(:m) = rows(:m)-kernel(:m,m+1)
                end if
            end if
            grand = sum(rows(:m))/(real(m,dp)**2)
            r(:m) = u(j+1:n)-sum(u(j+1:n))/real(m,dp)
            factor = 1.0_dp/(real(m,dp)*(pi*real(j,dp))**2)
            lag_stat = 0.0_dp
            lag_bound = 0.0_dp
            do k = 1, m
                do i = k, m
                    kij = kernel(i,k)-(rows(i)+rows(k))/real(m,dp)+grand
                    v = factor*r(i)*r(k)*kij
                    if (i /= k) v = 2.0_dp*v
                    a(i+j,k+j) = a(i+j,k+j)+v
                    lag_stat = lag_stat+v
                    lag_bound = lag_bound+abs(v)
                end do
            end do
            if (lag_stat < -512.0_dp*epsilon(1.0_dp)*real(m,dp)*lag_bound) then
                res%status = lmd_numerical
                return
            end if
            res%lag_contributions(j) = max(0.0_dp,lag_stat)
        end do
        res%statistic = sum(res%lag_contributions)
        if (.not. ieee_is_finite(res%statistic)) then
            res%status = lmd_numerical
            return
        end if
        if (res%nboot == 0) return
        allocate(res%bootstrap_statistics(res%nboot))
        state = int(res%seed,int64)
        exceed = 0
        do b = 1, res%nboot
            call vr_wild_sample(ones,res%wild,state,w)
            call gs_quadratic(a,w,total,bnd)
            if (.not. ieee_is_finite(total) .or. &
                total < -512.0_dp*epsilon(1.0_dp)*real(n,dp)*bnd) then
                res%status = lmd_numerical
                return
            end if
            total = max(0.0_dp,total)
            res%bootstrap_statistics(b) = total
            tol = 256.0_dp*epsilon(1.0_dp)*max(abs(total),abs(res%statistic),tiny(1.0_dp))
            if (total >= res%statistic-tol) exceed = exceed+1
        end do
        res%pvalue = real(exceed+1,dp)/real(res%nboot+1,dp)
        res%mcse = sqrt(res%pvalue*(1.0_dp-res%pvalue)/real(res%nboot+1,dp))
        res%status = lmd_success
    end function generalized_spectral_test
    ! Multivariate extension of the Gaussian-weighted spectral statistic.
    ! All columns are standardized separately; constant columns are zero.
    function multivariate_spectral_test(x, max_lag, bandwidth, nboot, seed, wild, method, &
                                       nfreq, projection_seed, frequencies) result(res)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in), optional :: max_lag
        real(dp), intent(in), optional :: bandwidth
        integer, intent(in), optional :: nboot
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: nfreq
        integer, intent(in), optional :: projection_seed
        real(dp), intent(in), optional :: frequencies(:,:)
        type(multivariate_spectral_results) :: res
        real(dp), allocatable :: u(:,:), col(:), r(:,:), weights(:,:), ones(:), rows(:), &
            draws(:), bound(:), term(:), phase(:), features(:,:), acc(:,:), omega(:,:), pone(:)
        real(dp) :: work, scale, sd, kij, grand, factor, v, tol
        integer :: n,p,d,b,j,m,i,k,h,q,f,st,exceed
        integer(int64) :: state

        n=size(x,1); p=size(x,2)
        res%nobs=n; res%nvar=p
        if (n<3.or.n>max_n.or.p<1) return
        if (p>512.or.int(n,int64)*p>8000000_int64) then
            res%status=lmd_budget
            return
        end if
        d=min(10,n-1)
        if (present(max_lag)) d=max_lag
        res%max_lag=d
        if (d<1.or.d>=n) return
        if (present(bandwidth)) res%bandwidth=bandwidth
        if (present(nboot)) res%nboot=nboot
        if (present(seed)) res%seed=seed
        if (present(projection_seed)) res%projection_seed=projection_seed
        if (present(wild)) then
            if (wild/='rademacher'.and.wild/='mammen'.and.wild/='normal') return
            res%wild=wild
        end if
        if (present(method)) then
            if (method/='exact'.and.method/='projection') return
            res%method=method
        end if
        if (.not.ieee_is_finite(res%bandwidth)) return
        if (res%bandwidth<=0.0_dp.or.res%nboot<0.or.res%nboot>100000) return
        if (res%seed<1.or.res%seed>=2147483647) return
        if (res%projection_seed<1.or.res%projection_seed>=2147483647) return
        f=64
        if (present(nfreq)) f=nfreq
        if (res%method=='exact') then
            if (present(frequencies).or.present(nfreq)) return
            f=0
        else
            if (present(frequencies)) then
                if (size(frequencies,1)/=p) return
                if (present(nfreq)) then
                    if (size(frequencies,2)/=f) return
                end if
                f=size(frequencies,2)
                if (.not.all(ieee_is_finite(frequencies))) return
            end if
            if (f<1.or.f>100000.or.int(f,int64)*p>8000000_int64) return
        end if
        res%nfreq=f
        b=res%nboot+1
        if (int(b,int64)*n>8000000_int64) then
            res%status=lmd_budget
            return
        end if
        work=0.0_dp
        do j=1,min(d,n-2)
            m=n-j
            if (res%method=='exact') then
                work=work+real(m,dp)**2*(2.0_dp*p+b)
            else
                work=work+real(m,dp)*p*b*f*2.0_dp
            end if
        end do
        work=work+real(n,dp)*p*f
        if (work>300000000.0_dp) then
            res%status=lmd_budget
            return
        end if
        allocate(u(p,n),r(p,n-1),weights(b,n),ones(n),rows(n-1),draws(b),bound(b),term(b))
        do k=1,p
            call centered(x(:,k),col,scale,st)
            select case(st)
            case(lmd_success)
                sd=sqrt(dot_product(col,col)/real(n,dp))
                u(k,:)=col/sd
                res%nactive=res%nactive+1
            case(lmd_degenerate)
                u(k,:)=0.0_dp
            case default
                return
            end select
        end do
        if (res%nactive==0) then
            res%status=lmd_degenerate
            return
        end if
        weights(1,:)=1.0_dp
        ones=1.0_dp
        state=int(res%seed,int64)
        do k=2,b
            call vr_wild_sample(ones,res%wild,state,weights(k,:))
        end do
        allocate(res%lag_contributions(d),res%bootstrap_statistics(b-1))
        res%lag_contributions=0.0_dp
        res%bootstrap_statistics=0.0_dp
        res%pvalue=ieee_value(0.0_dp,ieee_quiet_nan)
        res%mcse=res%pvalue
        if (res%method=='exact') then
            ! Two passes over the kernel; no quadratic-size matrix stored.
            do j=1,min(d,n-2)
                m=n-j
                r(:,:m)=u(:,j+1:n)
                do h=1,p
                    r(h,:m)=r(h,:m)-sum(r(h,:m))/real(m,dp)
                end do
                rows(:m)=0.0_dp
                do k=1,m
                    do i=k+1,m
                        kij=gaussian_kernel_offset(norm2(u(:,i)-u(:,k)),res%bandwidth)
                        rows(i)=rows(i)+kij
                        rows(k)=rows(k)+kij
                    end do
                end do
                rows(:m)=rows(:m)/real(m,dp)
                grand=sum(rows(:m))/real(m,dp)
                factor=1.0_dp/(real(m,dp)*(pi*real(j,dp))**2)
                draws=0.0_dp; bound=0.0_dp
                do k=1,m
                    do i=k,m
                        kij=0.0_dp
                        if (i/=k) kij=gaussian_kernel_offset(norm2(u(:,i)-u(:,k)),res%bandwidth)
                        kij=kij-rows(i)-rows(k)+grand
                        v=factor*kij*dot_product(r(:,i),r(:,k))
                        if (i/=k) v=2.0_dp*v
                        term=v*weights(:,i+j)*weights(:,k+j)
                        draws=draws+term
                        bound=bound+abs(term)
                    end do
                end do
                if (any(draws < -512.0_dp*epsilon(1.0_dp)*real(m,dp)*bound)) then
                    res%status=lmd_numerical
                    return
                end if
                draws=max(draws,0.0_dp)
                res%lag_contributions(j)=draws(1)
                res%bootstrap_statistics=res%bootstrap_statistics+draws(2:)
            end do
        else
            ! Random Fourier features: use the same frequencies for all lags
            ! and draws. Stream one frequency rather than storing all features.
            allocate(omega(p,f),phase(n),features(2,n),acc(b,2),pone(p))
            pone=1.0_dp
            if (present(frequencies)) then
                omega=frequencies
            else
                state=int(res%projection_seed,int64)
                do q=1,f
                    call vr_wild_sample(pone, 'normal', state, omega(:,q))
                end do
            end if
            do q=1,f
                ! Guard both dot products and phase resolution. Extremely
                ! small bandwidths are available through the exact method.
                if (maxval(abs(omega(:,q)))>1.0e100_dp) then
                    res%status=lmd_numerical
                    return
                end if
                phase=matmul(omega(:,q),u)
                if (maxval(abs(phase))/1.0e12_dp>res%bandwidth) then
                    res%status=lmd_numerical
                    return
                end if
                phase=phase/res%bandwidth
                features(1,:)=-2.0_dp*sin(0.5_dp*phase)**2
                features(2,:)=sin(phase)
                do j=1,min(d,n-2)
                    m=n-j
                    r(:,:m)=u(:,j+1:n)
                    do h=1,p
                        r(h,:m)=r(h,:m)-sum(r(h,:m))/real(m,dp)
                    end do
                    rows(:m)=features(1,:m)-sum(features(1,:m))/real(m,dp)
                    phase(:m)=features(2,:m)-sum(features(2,:m))/real(m,dp)
                    draws=0.0_dp
                    do h=1,p
                        acc=0.0_dp
                        do i=1,m
                            acc(:,1)=acc(:,1)+r(h,i)*rows(i)*weights(:,i+j)
                            acc(:,2)=acc(:,2)+r(h,i)*phase(i)*weights(:,i+j)
                        end do
                        draws=draws+acc(:,1)**2+acc(:,2)**2
                    end do
                    factor=1.0_dp/(real(f,dp)*real(m,dp)*(pi*real(j,dp))**2)
                    res%lag_contributions(j)=res%lag_contributions(j)+factor*draws(1)
                    res%bootstrap_statistics=res%bootstrap_statistics+factor*draws(2:)
                end do
            end do
            res%frequencies=omega
        end if
        res%statistic=sum(res%lag_contributions)
        if (.not.ieee_is_finite(res%statistic).or..not.all(ieee_is_finite(res%bootstrap_statistics))) then
            res%status=lmd_numerical
            return
        end if
        if (res%nboot>0) then
            exceed=0
            do k=1,res%nboot
                v=res%bootstrap_statistics(k)
                tol=256.0_dp*epsilon(1.0_dp)*max(abs(v),abs(res%statistic),tiny(1.0_dp))
                if (v>=res%statistic-tol) exceed=exceed+1
            end do
            res%pvalue=real(exceed+1,dp)/real(b,dp)
            res%mcse=sqrt(res%pvalue*(1.0_dp-res%pvalue)/real(b,dp))
        end if
        res%status=lmd_success
    end function multivariate_spectral_test
    ! Hong-inspired integrated characteristic-function covariance test.
    ! Permute entire time rows, not individual overlapping lagged pairs.
    function spectral_independence_test(x, max_lag, bandwidth, nperm, seed, method, &
                                        nfreq, projection_seed, frequencies) result(res)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in), optional :: max_lag
        real(dp), intent(in), optional :: bandwidth
        integer, intent(in), optional :: nperm
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: nfreq
        integer, intent(in), optional :: projection_seed
        real(dp), intent(in), optional :: frequencies(:,:,:)
        type(spectral_independence_results) :: res
        real(dp), allocatable :: u(:,:), col(:), gram(:,:), lagdraw(:,:), rows(:,:), &
            omega(:,:,:), ones(:), phi(:,:,:), features(:,:,:)
        integer, allocatable :: perm(:,:)
        real(dp) :: scale, sd, work, v, a, z, ga, gb, ka, kb, val, bound, factor, &
            mu(2,2), cross(2,2), fa(2), fb(2), tol, compensation, term, next
        integer :: n,p,d,b,f,st,i,j,k,h,q,r,m,t,s,ik,jk,exceed
        integer(int64) :: state, limit, raw, span

        n=size(x,1); p=size(x,2)
        res%nobs=n; res%nvar=p
        if (n<3.or.n>max_n.or.p<1) return
        if (p>512.or.int(n,int64)*p>8000000_int64) then
            res%status=lmd_budget
            return
        end if
        d=min(10,n-1)
        if (present(max_lag)) d=max_lag
        res%max_lag=d
        if (d<1.or.d>=n) return
        if (present(bandwidth)) res%bandwidth=bandwidth
        if (present(nperm)) res%nperm=nperm
        if (present(seed)) res%seed=seed
        if (present(projection_seed)) res%projection_seed=projection_seed
        if (present(method)) then
            if (method/='exact'.and.method/='projection') return
            res%method=method
        end if
        if (.not.ieee_is_finite(res%bandwidth)) return
        if (res%bandwidth<=0.0_dp.or.res%nperm<0.or.res%nperm>100000) return
        if (res%seed<1.or.res%seed>=2147483647) return
        if (res%projection_seed<1.or.res%projection_seed>=2147483647) return
        f=64
        if (present(nfreq)) f=nfreq
        if (res%method=='exact') then
            if (present(frequencies).or.present(nfreq)) return
            f=0
        else
            if (present(frequencies)) then
                if (size(frequencies,1)/=p.or.size(frequencies,2)/=2) return
                if (present(nfreq)) then
                    if (size(frequencies,3)/=f) return
                end if
                f=size(frequencies,3)
                if (.not.all(ieee_is_finite(frequencies))) return
            end if
            if (f<1.or.f>100000) return
            if (2_int64*f*p>8000000_int64) then
                res%status=lmd_budget
                return
            end if
        end if
        res%nfreq=f
        b=res%nperm+1
        if (int(b,int64)*n>8000000_int64) then
            res%status=lmd_budget
            return
        end if
        work=real(n,dp)*b
        if (res%method=='exact') then
            if (int(n,int64)*n>8000000_int64) then
                res%status=lmd_budget
                return
            end if
            work=work+real(n,dp)**2*p
        else
            work=work+2.0_dp*real(n,dp)*p*f
        end if
        do j=1,min(d,n-2)
            m=n-j
            if (res%method=='exact') then
                work=work+real(m,dp)**2*b*2.0_dp
            else
                work=work+real(m,dp)*b*f*8.0_dp
            end if
        end do
        if (work>300000000.0_dp) then
            res%status=lmd_budget
            return
        end if
        allocate(u(p,n),perm(n,b),lagdraw(d,b))
        do k=1,p
            call centered(x(:,k),col,scale,st)
            select case(st)
            case(lmd_success)
                sd=sqrt(dot_product(col,col)/real(n,dp))
                u(k,:)=col/sd
                res%nactive=res%nactive+1
            case(lmd_degenerate)
                u(k,:)=0.0_dp
            case default
                return
            end select
        end do
        if (res%nactive==0) then
            res%status=lmd_degenerate
            return
        end if
        perm(:,1)=[(i,i=1,n)]
        state=int(res%seed,int64)
        do q=2,b
            perm(:,q)=perm(:,1)
            do i=n,2,-1
                ! Rejection avoids modulo bias in the bounded integer draw.
                span=int(i,int64)
                limit=2147483646_int64-modulo(2147483646_int64,span)
                do
                    state=modulo(48271_int64*state,2147483647_int64)
                    raw=state-1_int64
                    if (raw<limit) exit
                end do
                k=int(modulo(raw,span))+1
                t=perm(i,q); perm(i,q)=perm(k,q); perm(k,q)=t
            end do
        end do
        lagdraw=0.0_dp
        if (res%method=='exact') then
            ! Cache one Gram matrix for the entire sequence. K-1 avoids
            ! cancellation when the bandwidth is large. Recenter at each lag.
            allocate(gram(n,n),rows(n,2))
            do k=1,n
                gram(k,k)=0.0_dp
                do i=k+1,n
                    v=gaussian_kernel_offset(norm2(u(:,i)-u(:,k)),res%bandwidth)
                    gram(i,k)=v; gram(k,i)=v
                end do
            end do
            do q=1,b
                do j=1,min(d,n-2)
                    m=n-j
                    rows(:m,:)=0.0_dp
                    do k=1,m
                        ik=perm(k,q); jk=perm(k+j,q)
                        do i=k+1,m
                            a=gram(perm(i,q),ik); z=gram(perm(i+j,q),jk)
                            rows(i,1)=rows(i,1)+a; rows(k,1)=rows(k,1)+a
                            rows(i,2)=rows(i,2)+z; rows(k,2)=rows(k,2)+z
                        end do
                    end do
                    rows(:m,:)=rows(:m,:)/real(m,dp)
                    ga=sum(rows(:m,1))/real(m,dp); gb=sum(rows(:m,2))/real(m,dp)
                    val=0.0_dp; bound=0.0_dp; compensation=0.0_dp
                    do k=1,m
                        ik=perm(k,q); jk=perm(k+j,q)
                        do i=k,m
                            ka=gram(perm(i,q),ik)-rows(i,1)-rows(k,1)+ga
                            kb=gram(perm(i+j,q),jk)-rows(i,2)-rows(k,2)+gb
                            v=ka*kb
                            if (i/=k) v=2.0_dp*v
                            term=v-compensation; next=val+term
                            compensation=(next-val)-term; val=next
                            bound=bound+abs(v)
                        end do
                    end do
                    if (val < -512.0_dp*epsilon(1.0_dp)*bound) then
                        res%status=lmd_numerical
                        return
                    end if
                    factor=1.0_dp/(real(m,dp)*(pi*real(j,dp))**2)
                    lagdraw(j,q)=max(0.0_dp,val)*factor
                end do
            end do
        else
            allocate(omega(p,2,f),ones(p),phi(2,n,2),features(2,n,2))
            ones=1.0_dp
            if (present(frequencies)) then
                omega=frequencies
            else
                state=int(res%projection_seed,int64)
                do h=1,f
                    do r=1,2
                        call vr_wild_sample(ones,'normal',state,omega(:,r,h))
                    end do
                end do
            end if
            if (maxval(abs(omega))>1.0e100_dp) then
                res%status=lmd_numerical
                return
            end if
            do h=1,f
                do r=1,2
                    do i=1,n
                        a=dot_product(u(:,i),omega(:,r,h))
                        if (abs(a)/1.0e12_dp>res%bandwidth) then
                            res%status=lmd_numerical
                            return
                        end if
                        ! When both are tiny, division remains bounded by the check.
                        z=a/res%bandwidth
                        if (.not.ieee_is_finite(z)) then
                            res%status=lmd_numerical
                            return
                        end if
                        phi(1,i,r)=-2.0_dp*sin(0.5_dp*z)**2
                        phi(2,i,r)=sin(z)
                    end do
                end do
                do q=1,b
                    do r=1,2
                        do i=1,n
                            features(:,i,r)=phi(:,perm(i,q),r)
                        end do
                    end do
                    do j=1,min(d,n-2)
                        m=n-j
                        mu(:,1)=sum(features(:,:m,1),dim=2)/real(m,dp)
                        mu(:,2)=sum(features(:,j+1:,2),dim=2)/real(m,dp)
                        cross=0.0_dp
                        do i=1,m
                            fa=features(:,i,1)-mu(:,1)
                            fb=features(:,i+j,2)-mu(:,2)
                            do s=1,2
                                cross(:,s)=cross(:,s)+fa*fb(s)
                            end do
                        end do
                        factor=1.0_dp/(real(f,dp)*real(m,dp)*(pi*real(j,dp))**2)
                        lagdraw(j,q)=lagdraw(j,q)+sum(cross*cross)*factor
                    end do
                end do
            end do
            res%frequencies=omega
        end if
        res%lag_contributions=lagdraw(:,1)
        res%statistic=sum(res%lag_contributions)
        res%permutation_statistics=sum(lagdraw(:,2:),dim=1)
        if (.not.all(ieee_is_finite(lagdraw)).or..not.ieee_is_finite(res%statistic)) then
            res%status=lmd_numerical
            return
        end if
        res%pvalue=ieee_value(0.0_dp,ieee_quiet_nan); res%mcse=res%pvalue
        allocate(res%lag_pvalue(d)); res%lag_pvalue=res%pvalue
        if (b>1) then
            exceed=0
            do q=1,b-1
                v=res%permutation_statistics(q)
                tol=256.0_dp*epsilon(1.0_dp)*max(abs(v),abs(res%statistic),tiny(1.0_dp))
                if (v>=res%statistic-tol) exceed=exceed+1
            end do
            res%pvalue=real(exceed+1,dp)/real(b,dp)
            res%mcse=sqrt(res%pvalue*(1.0_dp-res%pvalue)/real(b,dp))
            do j=1,d
                exceed=0
                do q=2,b
                    v=lagdraw(j,q)
                    tol=256.0_dp*epsilon(1.0_dp)*max(abs(v),abs(lagdraw(j,1)),tiny(1.0_dp))
                    if (v>=lagdraw(j,1)-tol) exceed=exceed+1
                end do
                res%lag_pvalue(j)=real(exceed+1,dp)/real(b,dp)
            end do
        end if
        res%status=lmd_success
    end function spectral_independence_test
    ! Dominguez-Lobato integrated conditional-mean tests. Thresholds are the
    ! observed p-dimensional lag vectors, with inclusive lower orthants.
    ! Fixed-design bootstrap: center multiplier residuals, retaining the
    ! original response scale. Sort raw predictors to preserve exact ties.
    function dominguez_lobato_test(x, lags, nboot, seed, wild) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: lags
        integer, intent(in), optional :: nboot
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        type(dominguez_lobato_results) :: res
        real(dp), allocatable :: u(:), r(:), sums(:), tree(:)
        integer, allocatable :: order(:), tmp(:), rank2(:), ends(:), ptr(:), members(:)
        integer :: n, p, m, i, j, k, a, b, h, q, nmember, e1, e2, levels
        integer(int64) :: state, work, mm
        real(dp) :: scale, sd, tol, cv, ks, fm
        logical :: dominates

        n = size(x)
        res%nobs = n
        if (present(lags)) res%lags = lags
        if (present(nboot)) res%nboot = nboot
        if (present(seed)) res%seed = seed
        if (present(wild)) then
            if (wild /= 'rademacher' .and. wild /= 'mammen' .and. wild /= 'normal') return
            res%wild = wild
        end if
        p = res%lags
        if (n < 4 .or. n > max_n) return
        if (p < 1 .or. p > n-3) return
        if (res%nboot < 0 .or. res%nboot > 100000) return
        if (res%seed < 1 .or. res%seed >= 2147483647) return
        if (.not. all(ieee_is_finite(x))) return
        m = n-p
        res%nused = m
        fm = real(m,dp)
        mm = int(m,int64)*int(m,int64)
        if (p == 1) then
            res%algorithm = 'sorted'
            levels = bit_size(m)-leadz(m)
            work = int(m,int64)*(int(levels,int64)+int(res%nboot,int64)+1_int64)
        else if (p == 2) then
            res%algorithm = 'fenwick'
            levels = bit_size(m)-leadz(m)
            work = int(m,int64)*int(levels,int64)*(2_int64+2_int64*(int(res%nboot,int64)+1_int64))
        else
            res%algorithm = 'dominance'
            ! At most 64 MB of member indices, and a conservative work budget.
            if (mm > 16000000_int64) then
                res%status = lmd_budget
                return
            end if
            work = mm*(int(p,int64)+int(res%nboot,int64)+1_int64)
        end if
        if (work > 200000000_int64) then
            res%status = lmd_budget
            return
        end if
        call centered(x(p+1:n),u,scale,res%status)
        if (res%status /= lmd_success) return
        sd = sqrt(dot_product(u,u)/fm)
        u = u/sd
        allocate(r(m),sums(m),order(m),tmp(m),ends(m))
        ! Observation i has response x(p+i) and predictor x(p+i-1).
        order = [(i,i=1,m)]
        call vr_rank_order(x(p:n-1),order,tmp,1,m)
        i = 1
        do while (i <= m)
            j = i
            do while (j < m)
                if (x(p+order(j+1)-1) /= x(p+order(i)-1)) exit
                j = j+1
            end do
            ends(i:j) = j
            i = j+1
        end do
        if (p == 2) then
            allocate(rank2(m),tree(m))
            ! Compress ranks of the second coordinate. Equal predictors receive
            ! the same rank, so the prefix query includes all tied coordinates.
            tmp = [(i,i=1,m)]
            call vr_rank_order(x(1:m),tmp,rank2,1,m)
            k = 1
            rank2(tmp(1)) = k
            do i = 2,m
                if (x(tmp(i)) /= x(tmp(i-1))) k = k+1
                rank2(tmp(i)) = k
            end do
        else if (p > 2) then
            ! Precompute lower-orthant membership once. Sorting the first lag
            ! skips impossible candidates before testing the remaining lags.
            allocate(ptr(m+1),members(int(mm)))
            nmember = 0
            ptr(1) = 1
            do i = 1,m
                a = order(i)
                do j = 1,ends(i)
                    b = order(j)
                    dominates = .true.
                    do h = 2,p
                        if (x(p+b-h) > x(p+a-h)) then
                            dominates = .false.
                            exit
                        end if
                    end do
                    if (dominates) then
                        nmember = nmember+1
                        members(nmember) = b
                    end if
                end do
                ptr(i+1) = nmember+1
            end do
        end if
        call evaluate(u,res%cvm,res%ks)
        res%cvm_pvalue = ieee_value(0.0_dp,ieee_quiet_nan)
        res%ks_pvalue = res%cvm_pvalue
        res%cvm_mcse = res%cvm_pvalue
        res%ks_mcse = res%cvm_pvalue
        if (res%nboot == 0) return
        allocate(res%bootstrap_cvm(res%nboot),res%bootstrap_ks(res%nboot))
        state = int(res%seed,int64)
        e1 = 0; e2 = 0
        do q = 1,res%nboot
            call vr_wild_sample(u,res%wild,state,r)
            r = r-sum(r)/fm
            call evaluate(r,cv,ks)
            res%bootstrap_cvm(q) = cv
            res%bootstrap_ks(q) = ks
            tol = 256.0_dp*epsilon(1.0_dp)*max(1.0_dp,cv,res%cvm)
            if (cv >= res%cvm-tol) e1 = e1+1
            tol = 256.0_dp*epsilon(1.0_dp)*max(1.0_dp,ks,res%ks)
            if (ks >= res%ks-tol) e2 = e2+1
        end do
        res%cvm_pvalue = real(e1+1,dp)/real(res%nboot+1,dp)
        res%ks_pvalue = real(e2+1,dp)/real(res%nboot+1,dp)
        res%cvm_mcse = sqrt(res%cvm_pvalue*(1.0_dp-res%cvm_pvalue)/real(res%nboot+1,dp))
        res%ks_mcse = sqrt(res%ks_pvalue*(1.0_dp-res%ks_pvalue)/real(res%nboot+1,dp))
    contains
        subroutine evaluate(v,cvm,ksstat)
            real(dp), intent(in) :: v(:)
            real(dp), intent(out) :: cvm
            real(dp), intent(out) :: ksstat
            integer :: ii,jj,kk,idx,hi
            real(dp) :: accum,comp,term,next
            if (p == 1) then
                ! Kahan cumulative sum; evaluate only after each tied group.
                ii = 1; accum = 0.0_dp; comp = 0.0_dp
                do while (ii <= m)
                    hi = ends(ii)
                    do jj = ii,hi
                        term = v(order(jj))-comp
                        next = accum+term
                        comp = (next-accum)-term
                        accum = next
                    end do
                    sums(ii:hi) = accum
                    ii = hi+1
                end do
            else if (p == 2) then
                ! Sweep the first coordinate. Insert a whole tie group before
                ! evaluating prefix sums of the second coordinate (Fenwick).
                tree = 0.0_dp
                ii = 1
                do while (ii <= m)
                    hi = ends(ii)
                    do jj = ii,hi
                        idx = order(jj)
                        kk = rank2(idx)
                        do while (kk <= m)
                            tree(kk) = tree(kk)+v(idx)
                            kk = kk+iand(kk,-kk)
                        end do
                    end do
                    do jj = ii,hi
                        kk = rank2(order(jj)); accum = 0.0_dp
                        do while (kk > 0)
                            accum = accum+tree(kk)
                            kk = kk-iand(kk,-kk)
                        end do
                        sums(jj) = accum
                    end do
                    ii = hi+1
                end do
            else
                do ii = 1,m
                    accum = 0.0_dp
                    do jj = ptr(ii),ptr(ii+1)-1
                        accum = accum+v(members(jj))
                    end do
                    sums(ii) = accum
                end do
            end if
            cvm = dot_product(sums,sums)/(fm*fm)
            ksstat = maxval(abs(sums))/sqrt(fm)
        end subroutine evaluate
    end function dominguez_lobato_test
end module statsmodels_long_memory_diagnostics
