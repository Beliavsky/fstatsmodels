! SPDX-License-Identifier: MIT
! Independent implementation motivated by statsmodels.sandbox.distributions.gof_new.GOF.
! Simple continuous null: probability integral transform, EDF statistics and null calibration.
module statsmodels_gof_continuous
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : quiet_nan, positive_infinity, negative_infinity, log1p_safe, expm1_safe
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    integer, parameter, public :: gof_dplus=1, gof_dminus=2, gof_d=3, gof_kuiper=4, &
        gof_cvm=5, gof_watson=6, gof_circular=7, gof_ad=8, gof_nstats=8
    character(len=12), parameter, public :: gof_stat_names(gof_nstats)=[character(len=12) :: &
        'd_plus','d_minus','d','v','wsqu','usqu','a','asqu']
    integer, parameter, public :: gof_cont_success=0, gof_cont_invalid=1, gof_cont_bootstrap_failed=2
    public :: continuous_gof, continuous_gof_uniform, continuous_gof_results, gof_bootstrap, &
        gof_cdf_callback, gof_logtails_callback, gof_bootstrap_callback, gof_ks_one_sf, gof_asymptotic_sf, asquare

    type :: continuous_gof_results
        integer :: nobs=0, status=gof_cont_invalid, nrep=0
        integer :: exceedances(gof_nstats)=0
        logical :: has_ties=.false.
        real(dp) :: statistic(gof_nstats)=0.0_dp
        real(dp) :: pvalue(gof_nstats)=0.0_dp, mc_pvalue(gof_nstats)=0.0_dp, mc_se(gof_nstats)=0.0_dp
        character(len=24) :: pvalue_method(gof_nstats)='unavailable', mc_method='unavailable'
    end type

    interface asquare
        module procedure asquare_vector, asquare_matrix
    end interface

    abstract interface
        function gof_cdf_callback(x) result(p)
            import dp
            real(dp), intent(in) :: x
            real(dp) :: p
        end function
        subroutine gof_logtails_callback(x,lcdf,lsf)
            import dp
            real(dp), intent(in) :: x
            real(dp), intent(out) :: lcdf
            real(dp), intent(out) :: lsf
        end subroutine
        subroutine gof_bootstrap_callback(rep,fit)
            import continuous_gof_results
            integer, intent(in) :: rep
            type(continuous_gof_results), intent(out) :: fit
        end subroutine
    end interface
contains
    function empty_result(n) result(out)
        integer, intent(in) :: n
        type(continuous_gof_results) :: out
        out%nobs=n
        out%statistic=quiet_nan(0.0_dp)
        out%pvalue=quiet_nan(0.0_dp)
        out%mc_pvalue=quiet_nan(0.0_dp)
        out%mc_se=quiet_nan(0.0_dp)
    end function

    function continuous_gof(x,cdf,logtails,nrep,seed,calibrate) result(out)
        real(dp), intent(in) :: x(:)
        procedure(gof_cdf_callback), optional :: cdf
        procedure(gof_logtails_callback), optional :: logtails
        integer, intent(in), optional :: nrep
        integer, intent(in), optional :: seed
        logical, intent(in), optional :: calibrate
        type(continuous_gof_results) :: out
        real(dp), allocatable :: u(:), lc(:), ls(:)
        integer :: i,n
        n=size(x)
        out=empty_result(n)
        if (n<1.or..not.all(ieee_is_finite(x))) return
        if (.not.present(cdf).and..not.present(logtails)) return
        allocate(u(n))
        if (present(logtails)) then
            allocate(lc(n),ls(n))
            do i=1,n
                call logtails(x(i),lc(i),ls(i))
                if (present(cdf)) then
                    u(i)=cdf(x(i))
                else if (lc(i)<-log(2.0_dp)) then
                    u(i)=exp(lc(i))
                else
                    u(i)=-expm1_safe(ls(i))
                end if
            end do
            out=continuous_gof_uniform(u,lc,ls,nrep,seed,calibrate)
        else
            do i=1,n
                u(i)=cdf(x(i))
            end do
            out=continuous_gof_uniform(u,nrep=nrep,seed=seed,calibrate=calibrate)
        end if
    end function

    function continuous_gof_uniform(u,logcdf,logsf,nrep,seed,calibrate) result(out)
        real(dp), intent(in) :: u(:)
        real(dp), intent(in), optional :: logcdf(:)
        real(dp), intent(in), optional :: logsf(:)
        integer, intent(in), optional :: nrep
        integer, intent(in), optional :: seed
        logical, intent(in), optional :: calibrate
        type(continuous_gof_results) :: out
        real(dp), allocatable :: lc(:), ls(:), key(:), work(:,:), data(:,:)
        integer :: n,i,b,j
        integer(int64) :: s1,s2
        real(dp) :: v(gof_nstats),p
        logical :: do_cal
        n=size(u)
        out=empty_result(n)
        if (n<1.or..not.all(ieee_is_finite(u))) return
        if (any(u<0.0_dp).or.any(u>1.0_dp)) return
        b=0
        if (present(nrep)) b=nrep
        if (b<0.or.b==huge(b)) return
        do_cal=.true.
        if (present(calibrate)) do_cal=calibrate
        if (present(logcdf).neqv.present(logsf)) return
        allocate(lc(n),ls(n),key(n),data(3,n),work(3,n))
        if (present(logcdf)) then
            if (size(logcdf)/=n.or.size(logsf)/=n) return
            if (any(ieee_is_nan(logcdf)).or.any(ieee_is_nan(logsf))) return
            if (any(logcdf>0.0_dp).or.any(logsf>0.0_dp)) return
            lc=logcdf
            ls=logsf
            if (any(abs(exp(lc)+exp(ls)-1.0_dp)>1.0e-10_dp)) return
            if (any(abs(exp(lc)-u)>1.0e-10_dp)) return
        else
            do i=1,n
                call probability_logs(u(i),lc(i),ls(i))
            end do
        end if
        ! The log-odds ordering remains valid even when u has rounded to 0 or 1.
        key=lc-ls
        data(1,:)=key
        data(2,:)=lc
        data(3,:)=ls
        call merge_sort(data,work,1,n)
        out%has_ties=any(data(1,2:n)==data(1,1:n-1))
        call statistics_sorted(data,out%statistic)
        out%status=gof_cont_success
        if (do_cal) then
            do i=1,gof_nstats
                if (i==gof_dplus.or.i==gof_dminus) then
                    out%pvalue(i)=gof_ks_one_sf(out%statistic(i),n)
                    out%pvalue_method(i)='exact one-sided KS'
                else
                    out%pvalue(i)=gof_asymptotic_sf(out%statistic(i),i,n)
                    if (.not.ieee_is_nan(out%pvalue(i))) out%pvalue_method(i)='asymptotic'
                end if
            end do
        end if
        if (b==0) return
        ! Independent local combined multiplicative generator (no global RNG changes).
        s1=1234567_int64; s2=9876543_int64
        if (present(seed)) then
            s1=modulo(int(seed,int64),2147483562_int64)+1_int64
            s2=modulo(104729_int64*int(seed,int64)+12345_int64,2147483398_int64)+1_int64
        end if
        do j=1,b
            do i=1,n
                p=uniform_random(s1,s2)
                call probability_logs(p,data(2,i),data(3,i))
                data(1,i)=data(2,i)-data(3,i)
            end do
            call merge_sort(data,work,1,n)
            call statistics_sorted(data,v)
            where (v>=out%statistic) out%exceedances=out%exceedances+1
        end do
        call finish_mc(out,b,'uniform Monte Carlo')
    end function

    subroutine probability_logs(p,lc,ls)
        real(dp), intent(in) :: p
        real(dp), intent(out) :: lc
        real(dp), intent(out) :: ls
        if (p==0.0_dp) then
            lc=negative_infinity(0.0_dp); ls=0.0_dp
        else if (p==1.0_dp) then
            lc=0.0_dp; ls=negative_infinity(0.0_dp)
        else
            lc=log(p); ls=log1p_safe(-p)
        end if
    end subroutine

    recursive subroutine merge_sort(data,work,l,r)
        real(dp), intent(inout) :: data(:,:)
        real(dp), intent(inout) :: work(:,:)
        integer, intent(in) :: l
        integer, intent(in) :: r
        integer :: m,i,j,k
        if (l>=r) return
        m=l+(r-l)/2
        call merge_sort(data,work,l,m)
        call merge_sort(data,work,m+1,r)
        if (data(1,m)<=data(1,m+1)) return
        i=l; j=m+1
        do k=l,r
            if (i>m) then
                work(:,k)=data(:,j); j=j+1
            else if (j>r) then
                work(:,k)=data(:,i); i=i+1
            else if (data(1,i)<=data(1,j)) then
                work(:,k)=data(:,i); i=i+1
            else
                work(:,k)=data(:,j); j=j+1
            end if
        end do
        data(:,l:r)=work(:,l:r)
    end subroutine

    subroutine statistics_sorted(data,v)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(out) :: v(gof_nstats)
        real(dp) :: nreal,base,t,mean,ss,delta,ad,c,y,z
        real(dp) :: u(size(data,2))
        integer :: i,n
        n=size(u); nreal=real(n,dp)
        v=0.0_dp; mean=0.0_dp; ss=0.0_dp; ad=0.0_dp; c=0.0_dp
        do i=1,n
            ! Compute signed discrepancies using the smaller tail to avoid cancellation.
            if (data(1,i)<=0.0_dp) then
                u(i)=exp(data(2,i))
                v(gof_dplus)=max(v(gof_dplus),real(i,dp)/nreal-u(i))
                v(gof_dminus)=max(v(gof_dminus),u(i)-real(i-1,dp)/nreal)
                t=u(i)-(real(i,dp)-0.5_dp)/nreal
            else
                base=exp(data(3,i))
                u(i)=-expm1_safe(data(3,i))
                v(gof_dplus)=max(v(gof_dplus),base-real(n-i,dp)/nreal)
                v(gof_dminus)=max(v(gof_dminus),real(n-i+1,dp)/nreal-base)
                t=(real(n-i,dp)+0.5_dp)/nreal-base
            end if
            ! Welford centered sum of squares for Watson U^2.
            delta=t-mean
            mean=mean+delta/real(i,dp)
            ss=ss+delta*(t-mean)
            ! Compensated sum for Anderson-Darling; support violation gives infinity.
            if (ieee_is_finite(ad)) then
                if (.not.ieee_is_finite(data(2,i)).or..not.ieee_is_finite(data(3,n+1-i))) then
                    ad=positive_infinity(0.0_dp)
                else
                    y=-(2.0_dp*real(i,dp)-1.0_dp)/nreal*(data(2,i)+data(3,n+1-i))-c
                    z=ad+y
                    if (ieee_is_finite(z)) c=(z-ad)-y
                    ad=z
                end if
            end if
        end do
        v(gof_d)=max(v(gof_dplus),v(gof_dminus))
        v(gof_kuiper)=v(gof_dplus)+v(gof_dminus)
        v(gof_watson)=max(0.0_dp,ss)+1.0_dp/(12.0_dp*nreal)
        v(gof_cvm)=v(gof_watson)+nreal*mean**2
        v(gof_circular)=circular_a(u)
        v(gof_ad)=max(0.0_dp,ad-nreal)
    end subroutine

    function circular_a(u) result(a)
        ! A = integral_0^1 (number of points in preceding semicircle - n/2)^2 dt / n.
        ! The squared integrand has period 1/2. Merge the two sorted half-circle
        ! event lists in O(n); positive terms avoid subtracting two O(n) quantities.
        real(dp), intent(in) :: u(:)
        real(dp) :: a,old,t,t1,t2,count_center,nreal
        integer :: n,k,i,j
        n=size(u); nreal=real(n,dp)
        if (n==1) then
            a=0.25_dp; return
        end if
        k=0
        do i=1,n
            if (u(i)>=0.5_dp) exit
            k=i
        end do
        i=1; j=k+1; old=0.0_dp; a=0.0_dp
        count_center=real(n-k,dp)-0.5_dp*nreal
        do while (i<=k.or.j<=n)
            t1=1.0_dp; t2=1.0_dp
            if (i<=k) t1=u(i)
            if (j<=n) t2=u(j)-0.5_dp
            t=min(t1,t2)
            a=a+(t-old)*count_center**2
            if (t1<=t2) then
                count_center=count_center+1.0_dp; i=i+1
            else
                count_center=count_center-1.0_dp; j=j+1
            end if
            old=t
        end do
        a=(a+(0.5_dp-old)*count_center**2)*2.0_dp/nreal
    end function

    function asquare_vector(cdfvals,logcdf,logsf) result(a)
        ! Probability-integral-transform Anderson-Darling statistic (unsorted input allowed).
        real(dp), intent(in) :: cdfvals(:)
        real(dp), intent(in), optional :: logcdf(:)
        real(dp), intent(in), optional :: logsf(:)
        real(dp) :: a
        type(continuous_gof_results) :: out
        out=continuous_gof_uniform(cdfvals,logcdf,logsf,calibrate=.false.)
        a=out%statistic(gof_ad)
    end function

    function asquare_matrix(cdfvals,axis,logcdf,logsf) result(a)
        ! Fortran axis numbering: 1 => one statistic per column; 2 => per row.
        real(dp), intent(in) :: cdfvals(:,:)
        integer, intent(in), optional :: axis
        real(dp), intent(in), optional :: logcdf(:,:)
        real(dp), intent(in), optional :: logsf(:,:)
        real(dp), allocatable :: a(:)
        integer :: dim,i
        logical :: valid
        dim=1
        if (present(axis)) dim=axis
        if (dim/=1.and.dim/=2) then
            allocate(a(0)); return
        end if
        allocate(a(size(cdfvals,3-dim)))
        a=quiet_nan(0.0_dp)
        if (present(logcdf).neqv.present(logsf)) return
        valid=present(logcdf)
        if (valid) then
            if (any(shape(logcdf)/=shape(cdfvals)).or.any(shape(logsf)/=shape(cdfvals))) return
        end if
        do i=1,size(a)
            if (dim==1) then
                if (valid) then
                    a(i)=asquare_vector(cdfvals(:,i),logcdf(:,i),logsf(:,i))
                else
                    a(i)=asquare_vector(cdfvals(:,i))
                end if
            else
                if (valid) then
                    a(i)=asquare_vector(cdfvals(i,:),logcdf(i,:),logsf(i,:))
                else
                    a(i)=asquare_vector(cdfvals(i,:))
                end if
            end if
        end do
    end function

    pure function gof_ks_one_sf(d,n) result(p)
        ! Smirnov's exact one-sided finite-sample tail. Positive log terms,
        ! compensated binomial-coefficient recurrence and log-sum-exp.
        real(dp), intent(in) :: d
        integer, intent(in) :: n
        real(dp) :: p,t,lcomb,correction,y,z,nn,frac,q,term,m,s
        integer :: j,jmax
        p=quiet_nan(0.0_dp)
        if (n<1.or.ieee_is_nan(d).or.d<0.0_dp) return
        if (d==0.0_dp) then
            p=1.0_dp; return
        else if (d>=1.0_dp) then
            p=0.0_dp; return
        end if
        nn=real(n,dp)
        jmax=int(nn*(1.0_dp-d))
        m=nn*log1p_safe(-d); s=1.0_dp; lcomb=0.0_dp; correction=0.0_dp
        do j=1,jmax
            frac=real(j,dp)/nn
            q=(real(n-j,dp)/nn)-d
            if (q<=0.0_dp) exit
            y=log(real(n-j+1,dp))-log(real(j,dp))-correction
            z=lcomb+y; correction=(z-lcomb)-y; lcomb=z
            t=frac+d
            term=log(d)+lcomb+real(j-1,dp)*log(t)+real(n-j,dp)*log(q)
            if (term>m) then
                s=s*exp(m-term)+1.0_dp; m=term
            else
                s=s+exp(term-m)
            end if
        end do
        p=min(1.0_dp,exp(m+log(s)))
    end function

    pure function kolmogorov_sf(x) result(p)
        real(dp), intent(in) :: x
        real(dp) :: p,t,s,z
        integer :: j
        if (x<0.05_dp) then
            p=1.0_dp
        else if (x>30.0_dp) then
            p=0.0_dp
        else if (x<0.82_dp) then
            s=0.0_dp
            do j=1,100
                z=real(2*j-1,dp)*pi/x
                t=exp(-z*z/8.0_dp); s=s+t
                if (t<=epsilon(1.0_dp)*s) exit
            end do
            p=1.0_dp-sqrt(2.0_dp*pi)*s/x
        else
            s=0.0_dp
            do j=1,100
                t=2.0_dp*exp(-2.0_dp*(real(j,dp)*x)**2)
                if (mod(j,2)==0) t=-t
                s=s+t
                if (abs(t)<=epsilon(1.0_dp)*abs(s)) exit
            end do
            p=s
        end if
        p=max(0.0_dp,min(1.0_dp,p))
    end function

    pure function kuiper_sf(x) result(p)
        real(dp), intent(in) :: x
        real(dp) :: p,s,t,z
        integer :: j
        if (x<0.08_dp) then
            p=1.0_dp
        else if (x>30.0_dp) then
            p=0.0_dp
        else if (x<1.2_dp) then
            s=0.0_dp
            do j=1,100
                z=pi*real(j,dp)/x
                t=real(j,dp)**2*exp(-0.5_dp*z*z); s=s+t
                if (t<=epsilon(1.0_dp)*s) exit
            end do
            p=1.0_dp-sqrt(2.0_dp*pi)*pi*pi*s/x**3
        else
            s=0.0_dp
            do j=1,100
                z=(real(j,dp)*x)**2
                t=2.0_dp*(4.0_dp*z-1.0_dp)*exp(-2.0_dp*z); s=s+t
                if (t<=epsilon(1.0_dp)*s) exit
            end do
            p=s
        end if
        p=max(0.0_dp,min(1.0_dp,p))
    end function

    pure function circular_sf(x) result(p)
        ! Limit of A: (2/pi^2)*sum_{j odd} Exp(1)/j^2; equivalently the
        ! first exit time of standard Brownian motion from (-1/2,1/2).
        real(dp), intent(in) :: x
        real(dp) :: p,s,t,jreal
        integer :: j
        if (x<1.0e-4_dp) then
            p=1.0_dp
        else if (x<0.08_dp) then
            s=0.0_dp
            do j=1,100
                t=2.0_dp*erfc(real(2*j-1,dp)/sqrt(8.0_dp*x))
                if (mod(j,2)==0) t=-t
                s=s+t
                if (abs(t)<=epsilon(1.0_dp)*abs(s)) exit
            end do
            p=1.0_dp-s
        else if (x>200.0_dp) then
            p=0.0_dp
        else
            s=0.0_dp
            do j=1,100
                jreal=real(2*j-1,dp)
                t=4.0_dp/pi/jreal*exp(-0.5_dp*pi*pi*jreal*jreal*x)
                if (mod(j,2)==0) t=-t
                s=s+t
                if (abs(t)<=epsilon(1.0_dp)*abs(s)) exit
            end do
            p=s
        end if
        p=max(0.0_dp,min(1.0_dp,p))
    end function

    pure function gof_asymptotic_sf(statistic,testid,nobs) result(p)
        real(dp), intent(in) :: statistic
        integer, intent(in) :: testid
        integer, intent(in) :: nobs
        real(dp) :: p,x
        p=quiet_nan(0.0_dp)
        if (nobs<1.or.ieee_is_nan(statistic).or.statistic<0.0_dp) return
        select case(testid)
        case(gof_dplus,gof_dminus)
            x=sqrt(real(nobs,dp))*statistic
            p=0.0_dp
            if (x<30.0_dp) p=exp(-2.0_dp*x*x)
        case(gof_d)
            p=kolmogorov_sf(sqrt(real(nobs,dp))*statistic)
        case(gof_kuiper)
            p=kuiper_sf(sqrt(real(nobs,dp))*statistic)
        case(gof_watson)
            p=kolmogorov_sf(pi*sqrt(statistic))
        case(gof_circular)
            p=circular_sf(statistic)
        ! CvM and AD: finite-sample uniform Monte Carlo calibration instead.
        end select
    end function

    function uniform_random(s1,s2) result(p)
        integer(int64), intent(inout) :: s1
        integer(int64), intent(inout) :: s2
        real(dp) :: p,a,b
        integer(int64) :: z
        s1=modulo(40014_int64*s1,2147483563_int64)
        s2=modulo(40692_int64*s2,2147483399_int64)
        z=s1-s2
        if (z<1) z=z+2147483562_int64
        a=real(z-1,dp)/2147483562.0_dp
        s1=modulo(40014_int64*s1,2147483563_int64)
        s2=modulo(40692_int64*s2,2147483399_int64)
        z=s1-s2
        if (z<1) z=z+2147483562_int64
        b=(real(z,dp)-0.5_dp)/2147483562.0_dp
        p=min(nearest(1.0_dp,-1.0_dp),a+b/2147483562.0_dp)
    end function

    subroutine finish_mc(out,b,method)
        type(continuous_gof_results), intent(inout) :: out
        integer, intent(in) :: b
        character(len=*), intent(in) :: method
        out%nrep=b
        out%mc_method=method
        out%mc_pvalue=(real(out%exceedances,dp)+1.0_dp)/(real(b,dp)+1.0_dp)
        out%mc_se=sqrt(out%mc_pvalue*(1.0_dp-out%mc_pvalue)/(real(b,dp)+1.0_dp))
    end subroutine

    function gof_bootstrap(observed,nrep,simulate) result(out)
        type(continuous_gof_results), intent(in) :: observed
        integer, intent(in) :: nrep
        procedure(gof_bootstrap_callback) :: simulate
        type(continuous_gof_results) :: out,rep
        integer :: j
        out=empty_result(observed%nobs)
        if (observed%status/=gof_cont_success.or.observed%nobs<1.or.nrep<1.or.nrep==huge(nrep)) return
        if (any(ieee_is_nan(observed%statistic)).or.any(observed%statistic<0.0_dp)) return
        out%statistic=observed%statistic
        out%has_ties=observed%has_ties
        do j=1,nrep
            call simulate(j,rep)
            if (rep%status/=gof_cont_success.or.rep%nobs/=out%nobs.or.any(ieee_is_nan(rep%statistic)) &
                .or.any(rep%statistic<0.0_dp)) then
                out%status=gof_cont_bootstrap_failed
                out%exceedances=0
                return
            end if
            where (rep%statistic>=out%statistic) out%exceedances=out%exceedances+1
        end do
        out%status=gof_cont_success
        call finish_mc(out,nrep,'parametric bootstrap')
    end function
end module statsmodels_gof_continuous
