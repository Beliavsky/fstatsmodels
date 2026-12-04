! SPDX-License-Identifier: MIT
! Deterministic minimum covariance determinant (Hubert, Rousseeuw, Verdonck 2012).
! Numerical translation of statsmodels.robust.covariance.CovDetMCD, using the
! corrected Mahalanobis ranking in the 0.15.1/0.16 development source.
module statsmodels_robust_covariance
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_robust_scale, only: robust_mad
    use statsmodels_correlation_tools, only: symmetric_eigen
    use statsmodels_empirical_histogram, only: plotting_positions
    use scifort_normal, only: normal_ppf
    use scifort_incomplete_gamma, only: gammainc, gammaincc, gammaincinv
    implicit none
    private
    integer, parameter, public :: detcov_success=0, detcov_invalid=1, detcov_singular=2, detcov_numerical=3
    integer, parameter :: nstarts=22
    public :: cov_det_mcd, cov_det_mcd_results, coef_normalize_cov_truncated

    ! Shared implementation helpers for deterministic resistant regression.
    public :: detreg_start_indices, dets_scale, quantile
    public :: cov_det_s, cov_det_s_results, dets_tuning
    type :: cov_det_s_results
        integer :: status=detcov_invalid, h_start=0, idx_best=0, iterations=0
        logical :: converged=.false.
        character(len=160) :: message='Not estimated'
        character(len=24) :: method=''
        real(dp) :: scale=0.0_dp, tuning=0.0_dp, breakdown_point=0.5_dp, rho_mean=0.0_dp
        real(dp), allocatable :: mean(:), shape(:,:), cov(:,:), mahalanobis(:), weights(:)
        real(dp), allocatable :: tmean(:), tscale(:), scale_all(:)
        integer, allocatable :: start_indices(:,:), start_iterations(:)
        logical, allocatable :: start_valid(:)
        character(len=24), allocatable :: start_methods(:)
    end type
    interface cov_det_s
        module procedure dets_matrix, dets_vector
    end interface

    public :: cov_det_mm, cov_det_mm_results, detmm_tuning, detmm_location_efficiency
    type :: cov_det_mm_results
        integer :: status=detcov_invalid, iterations=0
        logical :: converged=.false.
        character(len=160) :: message='Not estimated'
        real(dp) :: scale=0.0_dp, tuning=0.0_dp, efficiency=0.0_dp
        real(dp) :: initial_rho_mean=0.0_dp, rho_mean=0.0_dp
        real(dp), allocatable :: mean(:), shape(:,:), cov(:,:), mahalanobis(:), weights(:)
        type(cov_det_s_results) :: initial
    end type
    interface cov_det_mm
        module procedure detmm_matrix, detmm_vector
    end interface

    type :: cov_det_mcd_results
        integer :: status=detcov_invalid, h=0, h_start=0, idx_best=0, iterations=0
        logical :: converged=.false., reweighted=.false.
        character(len=160) :: message='Not estimated'
        character(len=24) :: method=''
        real(dp) :: logdet_subset=0.0_dp, raw_factor=1.0_dp, reweight_factor=1.0_dp
        real(dp), allocatable :: mean(:), cov(:,:), raw_mean(:), raw_cov(:,:), subset_cov(:,:)
        real(dp), allocatable :: tmean(:), tscale(:), logdet_all(:), mahalanobis_raw(:), mahalanobis(:)
        integer, allocatable :: subset(:), start_indices(:,:), start_iterations(:)
        logical, allocatable :: start_valid(:), inlier(:)
        character(len=24), allocatable :: start_methods(:)
    end type
    interface cov_det_mcd
        module procedure fit_matrix, fit_vector
    end interface
contains
    pure real(dp) function coef_normalize_cov_truncated(frac, k_vars) result(fac)
        real(dp), intent(in) :: frac
        integer, intent(in) :: k_vars
        real(dp) :: a, q, den
        fac=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.ieee_is_finite(frac)) return
        if (frac<=0.0_dp.or.frac>1.0_dp.or.k_vars<1) return
        if (frac==1.0_dp) then
            fac=1.0_dp
            return
        end if
        a=0.5_dp*real(k_vars,dp)
        q=gammaincinv(a,frac)
        den=gammainc(a+1.0_dp,q)
        if (den>0.0_dp) fac=frac/den
    end function

    recursive subroutine merge_order(x,idx,work,lo,hi)
        real(dp), intent(in) :: x(:)
        integer, intent(inout) :: idx(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call merge_order(x,idx,work,lo,mid)
        call merge_order(x,idx,work,mid+1,hi)
        i=lo; j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=idx(j); j=j+1
            else if (j>hi) then
                work(k)=idx(i); i=i+1
            else if (x(idx(i))<=x(idx(j))) then
                work(k)=idx(i); i=i+1
            else
                work(k)=idx(j); j=j+1
            end if
        end do
        idx(lo:hi)=work(lo:hi)
    end subroutine

    function order(x) result(idx)
        real(dp), intent(in) :: x(:)
        integer :: idx(size(x)), work(size(x)), i
        idx=[(i,i=1,size(x))]
        call merge_order(x,idx,work,1,size(x))
    end function

    real(dp) function quantile(x,q) result(v)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: q
        integer :: idx(size(x)), i
        real(dp) :: r, f
        idx=order(x)
        r=1.0_dp+q*real(size(x)-1,dp)
        i=int(r); f=r-real(i,dp)
        v=(1.0_dp-f)*x(idx(i))+f*x(idx(min(i+1,size(x))))
    end function

    function median_cols(x) result(m)
        real(dp), intent(in) :: x(:,:)
        real(dp) :: m(size(x,2))
        integer :: j
        do j=1,size(x,2)
            m(j)=quantile(x(:,j),0.5_dp)
        end do
    end function

    function mad_cols(x) result(s)
        real(dp), intent(in) :: x(:,:)
        real(dp) :: s(size(x,2))
        integer :: j
        do j=1,size(x,2)
            s(j)=robust_mad(x(:,j))
        end do
    end function

    subroutine moments(x,m,c)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: m(:)
        real(dp), intent(out) :: c(:,:)
        real(dp), allocatable :: a(:,:)
        m=sum(x,dim=1)/real(size(x,1),dp)
        a=x-spread(m,1,size(x,1))
        c=matmul(transpose(a),a)/real(size(x,1)-1,dp)
    end subroutine

    subroutine subset_moments(x,idx,m,c)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: idx(:)
        real(dp), intent(out) :: m(:)
        real(dp), intent(out) :: c(:,:)
        call moments(x(idx,:),m,c)
    end subroutine

    subroutine distances(x,m,c,d,ld,ok)
        ! Scaled Cholesky and triangular solve; no explicit covariance inverse.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: m(:)
        real(dp), intent(in) :: c(:,:)
        real(dp), intent(out) :: d(:)
        real(dp), intent(out) :: ld
        logical, intent(out) :: ok
        real(dp) :: l(size(m),size(m)), t(size(m)), sd(size(m)), v
        integer :: i,j,k,p
        p=size(m); ok=.false.; ld=huge(1.0_dp); d=0.0_dp
        if (.not.all(ieee_is_finite(c))) return
        do j=1,p
            if (c(j,j)<=0.0_dp) return
            sd(j)=sqrt(c(j,j))
        end do
        l=0.0_dp; ld=2.0_dp*sum(log(sd))
        do j=1,p
            v=1.0_dp-dot_product(l(j,:j-1),l(j,:j-1))
            if (v<=32.0_dp*epsilon(1.0_dp)*real(p,dp)) return
            l(j,j)=sqrt(v); ld=ld+log(v)
            do i=j+1,p
                l(i,j)=((c(i,j)/sd(i))/sd(j)-dot_product(l(i,:j-1),l(j,:j-1)))/l(j,j)
            end do
        end do
        do k=1,size(x,1)
            t=(x(k,:)-m)/sd
            do j=1,p
                t(j)=(t(j)-dot_product(l(j,:j-1),t(:j-1)))/l(j,j)
            end do
            d(k)=dot_product(t,t)
        end do
        ok=all(ieee_is_finite(d)).and.ieee_is_finite(ld)
    end subroutine

    subroutine shrink_cov(x,c)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: c(:,:)
        real(dp) :: mu,delta,beta,shrink, r(size(x,1)), dev(size(x,2),size(x,2))
        integer :: j,n,p
        n=size(x,1); p=size(x,2)
        c=matmul(transpose(x),x)/real(n,dp)
        mu=0.0_dp
        do j=1,p
            mu=mu+c(j,j)/real(p,dp)
        end do
        dev=c
        do j=1,p
            dev(j,j)=dev(j,j)-mu
        end do
        delta=sum(dev**2)
        r=sum(x*x,dim=2)
        beta=max(0.0_dp,(sum(r*r)/real(n,dp)-sum(c*c))/real(n,dp))
        shrink=0.0_dp
        if (delta>0.0_dp) shrink=min(1.0_dp,beta/delta)
        c=(1.0_dp-shrink)*c
        do j=1,p
            c(j,j)=c(j,j)+shrink*mu
        end do
    end subroutine

    subroutine iterate_trim(x,c,ok)
        ! Upstream _cov_iter ranks distances about zero, not the updated mean.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(inout) :: c(:,:)
        logical, intent(out) :: ok
        real(dp) :: d(size(x,1)), m(size(x,2)), c0(size(x,2),size(x,2)), ld, cut
        logical :: mask(size(x,1)), prev(size(x,1))
        integer :: k,i,p
        p=size(x,2); prev=.false.; c0=c
        do k=1,100
            m=0.0_dp
            call distances(x,m,c,d,ld,ok)
            if (.not.ok) return
            cut=quantile(d,0.5_dp); mask=d<cut
            if (count(mask)<=p) then
                ok=.false.; return
            end if
            if (all(mask.eqv.prev)) exit
            call subset_moments(x,pack([(i,i=1,size(d))],mask),m,c)
            if (all(abs(c-c0)<=1.0e-14_dp+1.0e-6_dp*abs(c0))) exit
            prev=mask
        end do
        ! Median rescaling is a scalar and cannot change the eigenvectors.
        m=0.0_dp
        call distances(x,m,c,d,ld,ok)
    end subroutine

    subroutine corr_of(x,c,ok)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: c(:,:)
        logical, intent(out) :: ok
        real(dp) :: m(size(x,2)), s(size(x,2))
        integer :: j
        call moments(x,m,c)
        do j=1,size(m)
            s(j)=sqrt(max(c(j,j),0.0_dp))
        end do
        ok=all(s>0.0_dp)
        if (.not.ok) return
        do j=1,size(m)
            c(:,j)=(c(:,j)/s)/s(j)
        end do
    end subroutine

    subroutine orthogonal_start(x,c,h,idx,ok)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: c(:,:)
        integer, intent(in) :: h
        integer, intent(out) :: idx(:)
        logical, intent(out) :: ok
        real(dp), allocatable :: b(:,:), w(:,:)
        real(dp) :: e(size(c,1)), v(size(c,1),size(c,1)), s(size(c,1)), m(size(c,1))
        real(dp) :: d(size(x,1)), sc
        integer :: j, k, ix(size(x,1))
        sc=maxval(abs(c)); ok=.false.
        if (.not.ieee_is_finite(sc).or.sc<=0.0_dp) return
        call symmetric_eigen(c/sc,e,v,ok)
        if (.not.ok) return
        b=matmul(x,v); s=mad_cols(b)
        ok=all(s>0.0_dp).and.all(ieee_is_finite(s))
        if (.not.ok) return
        do j=1,size(s)
            b(:,j)=b(:,j)/s(j)
        end do
        w=matmul(b,transpose(v)); m=median_cols(w)
        ! In the whitened coordinates, squared Euclidean distances are Mahalanobis distances.
        do k=1,size(x,1)
            d(k)=sum((w(k,:)-m)**2)
        end do
        ok=all(ieee_is_finite(d))
        if (.not.ok) return
        ix=order(d); idx=ix(:h)
    end subroutine

    subroutine ogk_starts(x,raw,rw,ok_raw,ok_rw)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(out) :: raw(:,:)
        real(dp), intent(out) :: rw(:,:)
        logical, intent(out) :: ok_raw
        logical, intent(out) :: ok_rw
        real(dp), allocatable :: z(:,:), zs(:,:)
        real(dp) :: tr(size(x,2),size(x,2)), v(size(x,2),size(x,2)), c(size(x,2),size(x,2))
        real(dp) :: s(size(x,2)), m(size(x,2)), ev(size(x,2)), d(size(x,1)), cut, r1,r2
        integer :: i,j,k,p,n
        logical :: ok
        p=size(x,2); n=size(x,1); ok_raw=.false.; ok_rw=.false.; raw=0.0_dp; rw=0.0_dp
        tr=0.0_dp
        do j=1,p
            tr(j,j)=1.0_dp
        end do
        z=x
        do k=1,2
            s=mad_cols(z)
            if (any(s<=0.0_dp)) return
            zs=z/spread(s,1,n)
            c=0.0_dp
            do j=1,p
                c(j,j)=1.0_dp
                do i=1,j-1
                    r1=robust_mad(zs(:,i)+zs(:,j)); r2=robust_mad(zs(:,i)-zs(:,j))
                    c(i,j)=(r1*r1-r2*r2)/4.0_dp; c(j,i)=c(i,j)
                end do
            end do
            call symmetric_eigen(c,ev,v,ok)
            if (.not.ok) return
            z=matmul(zs,v)
            tr=matmul(tr,v*spread(s,2,p))
        end do
        s=mad_cols(z); m=median_cols(z)
        if (any(s<=0.0_dp)) return
        raw=matmul(tr*spread(s*s,1,p),transpose(tr))
        ok_raw=all(ieee_is_finite(raw))
        do j=1,p
            z(:,j)=(z(:,j)-m(j))/s(j)
        end do
        d=sum(z*z,dim=2)
        cut=quantile(d,0.5_dp)*gammaincinv(0.5_dp*p,0.9_dp)/gammaincinv(0.5_dp*p,0.5_dp)
        if (count(d<=cut)<=p) return
        call subset_moments(x,pack([(i,i=1,n)],d<=cut),m,rw)
        ok_rw=all(ieee_is_finite(rw))
    end subroutine

    subroutine make_starts(x,h,idx,valid,methods)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: h
        integer, intent(out) :: idx(:,:)
        logical, intent(out) :: valid(:)
        character(len=*), intent(out) :: methods(:)
        real(dp), allocatable :: z(:,:), a(:,:), sel(:,:)
        real(dp) :: c(size(x,2),size(x,2)), c1(size(x,2),size(x,2)), raw(size(x,2),size(x,2))
        real(dp) :: d(size(x,1)), m(size(x,2)), frac(4), cut, norm
        integer :: i,j,k,n,p, ix(size(x,1)), t
        logical :: ok,ok1,mask(size(x,1))
        p=size(x,2); n=size(x,1); valid=.false.; idx=0; methods=''
        if (p==1) then
            ix=order(abs(x(:,1))); idx(:,1)=ix(:h)
            ix=order(x(:,1)); i=(n-h)/2+1; idx(:,2)=ix(i:i+h-1)
            valid=.true.; methods(1)='abs-resid'; methods(2)='trimmed-tail'
            return
        end if
        z=x-spread(median_cols(x),1,n)
        d=sum(z*z,dim=2)
        frac=[min(1.0_dp,2.0_dp*(p+2)/n),0.25_dp,0.5_dp,0.85_dp]
        do k=1,4
            t=4*(k-1)+1
            methods(t:t+3)=[character(len=24)::'pearson truncated','m-estimator','ledoit_wolf','m-estimator']
            cut=quantile(d,frac(k)); mask=d<cut
            if (k==1.and.2*(p+2)>n) mask=d<=cut
            if (count(mask)<2) cycle
            sel=z(pack([(i,i=1,n)],mask),:)
            call moments(sel,m,c)
            call orthogonal_start(x,c,h,idx(:,t),valid(t))
            c1=c*coef_normalize_cov_truncated(frac(k),p)
            call iterate_trim(z,c1,ok)
            if (ok) call orthogonal_start(x,c1,h,idx(:,t+1),valid(t+1))
            call shrink_cov(sel,c)
            call orthogonal_start(x,c,h,idx(:,t+2),valid(t+2))
            c1=c*coef_normalize_cov_truncated(frac(k),p)
            call iterate_trim(z,c1,ok)
            if (ok) call orthogonal_start(x,c1,h,idx(:,t+3),valid(t+3))
        end do
        methods(17:22)=[character(len=24)::'ogk','ogk_raw','tanh','spatial','spearman','normal-scores']
        call ogk_starts(z,raw,c,ok,ok1)
        if (ok1) call orthogonal_start(x,c,h,idx(:,17),valid(17))
        if (ok) call orthogonal_start(x,raw,h,idx(:,18),valid(18))
        a=tanh(z); call corr_of(a,c,ok)
        if (ok) call orthogonal_start(x,c,h,idx(:,19),valid(19))
        a=z
        do i=1,n
            norm=sqrt(sum(a(i,:)**2))
            if (norm>0.0_dp) a(i,:)=a(i,:)/norm
        end do
        call moments(a,m,c)
        call orthogonal_start(x,c,h,idx(:,20),valid(20))
        do j=1,p
            a(:,j)=plotting_positions(z(:,j),alpha=0.0_dp,beta=0.0_dp)
        end do
        call corr_of(a,c,ok)
        if (ok) call orthogonal_start(x,c,h,idx(:,21),valid(21))
        a=normal_ppf(a)
        call corr_of(a,c,ok)
        if (ok) call orthogonal_start(x,c,h,idx(:,22),valid(22))
    end subroutine

    subroutine detreg_start_indices(x,h,idx,valid,methods)
        ! The regression caller supplies nonconstant conditioning columns.
        ! Scale each column to make starting sets independent of units.
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: h
        integer, allocatable, intent(out) :: idx(:,:)
        logical, allocatable, intent(out) :: valid(:)
        character(len=24), allocatable, intent(out) :: methods(:)
        real(dp), allocatable :: z(:,:)
        real(dp) :: base,s
        integer :: j,n,p,ns
        n=size(x,1); p=size(x,2); ns=nstarts
        if (p==1) ns=2
        allocate(idx(h,ns),valid(ns),methods(ns))
        idx=0; valid=.false.; methods=''
        if (p<1.or.p>128.or.n<=p.or.h<1.or.h>n) return
        if (.not.all(ieee_is_finite(x))) return
        allocate(z(n,p))
        do j=1,p
            base=maxval(abs(x(:,j)))
            if (base<=0.0_dp) return
            z(:,j)=x(:,j)/base
            z(:,j)=z(:,j)-quantile(z(:,j),0.5_dp)
            s=robust_mad(z(:,j),center=0.0_dp)
            ! Discrete nonconstant regressors can have zero MAD.
            if (s<=0.0_dp) s=sqrt(sum(z(:,j)**2)/n)
            if (s<=0.0_dp) return
            z(:,j)=z(:,j)/s
        end do
        if (.not.all(ieee_is_finite(z)).or.maxval(abs(z))>1.0e50_dp) return
        call make_starts(z,h,idx,valid,methods)
    end subroutine detreg_start_indices

    subroutine csteps(x,h,limit,m,c,idx,ld,niter,converged,ok,exact)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: h
        integer, intent(in) :: limit
        real(dp), intent(inout) :: m(:)
        real(dp), intent(inout) :: c(:,:)
        integer, intent(out) :: idx(:)
        real(dp), intent(out) :: ld
        integer, intent(out) :: niter
        logical, intent(out) :: converged
        logical, intent(out) :: ok
        logical, intent(out) :: exact
        real(dp) :: d(size(x,1)), oldld
        integer :: ix(size(x,1)), i
        logical :: prev(size(x,1)), mask(size(x,1))
        converged=.false.; exact=.false.; niter=0; prev=.false.; idx=0
        call distances(x,m,c,d,ld,ok)
        if (.not.ok) return
        do i=1,limit
            ix=order(d); idx=ix(:h)
            mask=.false.; mask(idx)=.true.
            if (all(mask.eqv.prev)) then
                converged=.true.; exit
            end if
            oldld=ld; prev=mask
            call subset_moments(x,idx,m,c); niter=i
            call distances(x,m,c,d,ld,ok)
            if (.not.ok) then
                exact=.true.; return
            end if
            ! A C-step should not increase the determinant, except for roundoff.
            if (i>1.and.ld>oldld+1.0e-9_dp*max(1.0_dp,abs(oldld))) then
                ok=.false.; return
            end if
        end do
    end subroutine

    function fit_vector(x,h,h_start,reweight,trim_frac,maxiter,maxiter_step) result(out)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: h
        integer, intent(in), optional :: h_start
        logical, intent(in), optional :: reweight
        real(dp), intent(in), optional :: trim_frac
        integer, intent(in), optional :: maxiter
        integer, intent(in), optional :: maxiter_step
        type(cov_det_mcd_results) :: out
        out=fit_matrix(reshape(x,[size(x),1]),h,h_start,reweight,trim_frac,maxiter,maxiter_step)
    end function

    function fit_matrix(x,h,h_start,reweight,trim_frac,maxiter,maxiter_step) result(out)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in), optional :: h
        integer, intent(in), optional :: h_start
        logical, intent(in), optional :: reweight
        real(dp), intent(in), optional :: trim_frac
        integer, intent(in), optional :: maxiter
        integer, intent(in), optional :: maxiter_step
        type(cov_det_mcd_results) :: out
        real(dp), allocatable :: z(:,:), d(:), m(:), c(:,:), bestm(:), bestc(:,:), scl(:), base(:), shift(:), s(:)
        real(dp) :: beta, ld, bestld, cut, logscale, rawfac, fac
        integer :: n,p,hh,hs,mi,ms,ns,i,j,it,bestit
        integer, allocatable :: ids(:), bestids(:)
        logical :: rw,ok,conv,bestconv,exact
        n=size(x,1); p=size(x,2)
        if (p<1.or.n<=p.or.p>128) then
            out%message='Require n>p, 1<=p<=128'; return
        end if
        if (.not.all(ieee_is_finite(x))) then
            out%message='Data must be finite'; return
        end if
        hh=(n+p+1)/2; hs=max(n/2+1,p+1); rw=.true.; beta=0.975_dp; mi=100; ms=100
        if (present(h)) hh=h
        if (present(h_start)) hs=h_start
        if (present(reweight)) rw=reweight
        if (present(trim_frac)) beta=trim_frac
        if (present(maxiter)) mi=maxiter
        if (present(maxiter_step)) ms=maxiter_step
        if (min(hh,hs)<=p.or.max(hh,hs)>n.or.min(mi,ms)<1.or..not.ieee_is_finite(beta)) then
            out%message='Require p < h,h_start <= n, positive iteration limits and finite trim_frac'; return
        end if
        if (beta<=0.0_dp.or.beta>=1.0_dp) then
            out%message='trim_frac must lie strictly between zero and one'; return
        end if
        out%h=hh; out%h_start=hs
        allocate(z(n,p),d(n),m(p),c(p,p),bestm(p),bestc(p,p),scl(p),base(p),shift(p),s(p),ids(hh),bestids(hh))
        ! Per-column prescaling avoids overflow in subtraction and in MAD.
        do j=1,p
            base(j)=maxval(abs(x(:,j)))
            if (base(j)<=0.0_dp) then
                out%status=detcov_singular; out%message='Constant column'; return
            end if
            shift(j)=quantile(x(:,j),0.5_dp)
            ! Direct subtraction preserves small differences around a large offset.
            ! Opposite signs can overflow, so subtract after dividing in that case.
            do i=1,n
                if (sign(1.0_dp,x(i,j))==sign(1.0_dp,shift(j))) then
                    z(i,j)=(x(i,j)-shift(j))/base(j)
                else
                    z(i,j)=x(i,j)/base(j)-shift(j)/base(j)
                end if
            end do
            s(j)=robust_mad(z(:,j),center=0.0_dp)
            if (s(j)<=0.0_dp) then
                out%status=detcov_singular; out%message='Zero marginal MAD'; return
            end if
            z(:,j)=z(:,j)/s(j)
            scl(j)=base(j)*s(j)
        end do
        if (.not.all(ieee_is_finite(z)).or..not.all(ieee_is_finite(scl)).or. &
            any(scl<=0.0_dp).or.maxval(abs(z))>1.0e50_dp) then
            out%status=detcov_numerical; out%message='Unrepresentable standardization'; return
        end if
        out%tmean=shift; out%tscale=scl
        logscale=2.0_dp*sum(log(scl)); rawfac=coef_normalize_cov_truncated(real(hh,dp)/n,p)
        ns=nstarts; if (p==1) ns=2
        allocate(out%start_indices(hs,ns),out%start_valid(ns),out%start_methods(ns), &
                 out%logdet_all(ns),out%start_iterations(ns))
        out%logdet_all=huge(1.0_dp); out%start_iterations=0
        call make_starts(z,hs,out%start_indices,out%start_valid,out%start_methods)
        bestld=huge(1.0_dp); bestconv=.false.; bestit=0
        do i=1,ns
            if (.not.out%start_valid(i)) cycle
            call subset_moments(z,out%start_indices(:,i),m,c)
            call csteps(z,hh,ms,m,c,ids,ld,it,conv,ok,exact)
            out%start_iterations(i)=it
            if (.not.ok) then
                out%start_valid(i)=.false.
                if (exact.or.(hs>=hh.and.it==0)) then
                    out%status=detcov_singular; out%message='Numerically singular evaluation subset'; return
                end if
                cycle
            end if
            out%logdet_all(i)=ld+logscale
            if (ld<bestld-1.0e-12_dp.or.out%idx_best==0) then
                bestld=ld; out%idx_best=i; bestm=m; bestc=c; bestids=ids; bestconv=conv; bestit=it
            end if
        end do
        if (out%idx_best==0) then
            out%status=detcov_singular; out%message='No nonsingular deterministic starting solution'; return
        end if
        if (ms<mi) then
            m=bestm; c=bestc
            call csteps(z,hh,mi,m,c,ids,ld,it,conv,ok,exact)
            if (.not.ok) then
                out%status=detcov_singular; out%message='Refined subset is singular or unstable'; return
            end if
            bestm=m; bestc=c; bestids=ids; bestld=ld; bestconv=conv; bestit=bestit+it
        end if
        out%subset=bestids; out%logdet_subset=bestld+logscale; out%raw_factor=rawfac
        out%method=out%start_methods(out%idx_best); out%converged=bestconv; out%iterations=bestit
        out%raw_mean=out%tmean+bestm*scl
        out%subset_cov=bestc*spread(scl,2,p)*spread(scl,1,p)
        out%raw_cov=out%subset_cov*rawfac
        call distances(z,bestm,bestc*rawfac,d,ld,ok)
        if (.not.ok) then
            out%status=detcov_numerical; out%message='Invalid raw covariance'; return
        end if
        out%mahalanobis_raw=d
        allocate(out%inlier(n)); out%inlier=.false.; out%inlier(bestids)=.true.
        m=bestm; c=bestc*rawfac
        if (rw) then
            cut=quantile(d,0.5_dp)*gammaincinv(0.5_dp*p,beta)/gammaincinv(0.5_dp*p,0.5_dp)
            out%inlier=d<=cut
            if (count(out%inlier)<=p) then
                out%status=detcov_singular; out%message='Too few reweighted observations'; return
            end if
            call subset_moments(z,pack([(i,i=1,n)],out%inlier),m,c)
            fac=coef_normalize_cov_truncated(beta,p); c=c*fac
            out%reweight_factor=fac; out%reweighted=.true.
        end if
        call distances(z,m,c,d,ld,ok)
        if (.not.ok) then
            out%status=detcov_singular; out%message='Final covariance is singular'; return
        end if
        out%mean=out%tmean+m*scl; out%cov=c*spread(scl,2,p)*spread(scl,1,p); out%mahalanobis=d
        if (.not.all(ieee_is_finite(out%cov)).or..not.all(ieee_is_finite(out%raw_cov)).or. &
            .not.all(ieee_is_finite(out%mean)).or..not.all(ieee_is_finite(out%raw_mean))) then
            out%status=detcov_numerical; out%message='Covariance or mean exceeds representable range'; return
        end if
        do j=1,p
            if (out%cov(j,j)<=0.0_dp.or.out%raw_cov(j,j)<=0.0_dp) then
                out%status=detcov_numerical; out%message='Covariance underflow'; return
            end if
        end do
        out%status=detcov_success; out%message='OK'
        if (.not.out%converged) out%message='Iteration limit reached; estimate returned'
    end function
    pure real(dp) function biweight_rho_expectation(c2,p) result(b)
        real(dp), intent(in) :: c2
        integer, intent(in) :: p
        real(dp) :: a, r, x
        a=0.5_dp*p; x=0.5_dp*c2; r=real(p,dp)/c2
        ! Normalized Tukey rho: 1-(1-u^2/c^2)^3 below the cutoff, 1 above.
        ! Truncated chi-square moments, with the upper tail evaluated directly.
        b=gammaincc(a,x)+r*(3.0_dp*gammainc(a+1.0_dp,x) &
            -(p+2.0_dp)/c2*(3.0_dp*gammainc(a+2.0_dp,x) &
            -(p+4.0_dp)/c2*gammainc(a+3.0_dp,x)))
    end function

    real(dp) function dets_tuning(p,breakdown_point) result(c)
        integer, intent(in) :: p
        real(dp), intent(in) :: breakdown_point
        real(dp) :: lo,hi,mid
        integer :: i
        c=ieee_value(0.0_dp,ieee_quiet_nan)
        if (p<1.or.p>128.or..not.ieee_is_finite(breakdown_point)) return
        if (breakdown_point<=0.0_dp.or.breakdown_point>0.5_dp) return
        lo=0.0_dp; hi=6.0_dp*p/breakdown_point
        if (.not.ieee_is_finite(hi)) return
        do i=1,100
            mid=lo+0.5_dp*(hi-lo)
            if (biweight_rho_expectation(mid,p)>breakdown_point) then
                lo=mid
            else
                hi=mid
            end if
            if (hi-lo<=8.0_dp*epsilon(1.0_dp)*hi) exit
        end do
        c=sqrt(lo+0.5_dp*(hi-lo))
    end function

    subroutine dets_scale(d,c2,b,s,ok)
        real(dp), intent(in) :: d(:) ! squared distances in determinant-one shape
        real(dp), intent(in) :: c2
        real(dp), intent(in) :: b
        real(dp), intent(inout) :: s
        logical, intent(out) :: ok
        real(dp) :: lo,hi,t,newt,err,slope,v(size(d)),r,den
        integer :: i
        ok=.false.
        if (count(d>0.0_dp)<=b*size(d)) return ! no strictly positive root
        ! Solve in log(c^2*s^2) with safeguarded Newton; the upper bound
        ! follows rho(u)<=3*u^2 and the lower from the smallest positive d.
        lo=log(minval(d,mask=d>0.0_dp))-1.0_dp
        hi=log(maxval(d))+log(4.0_dp)-log(b)
        t=max(lo,min(hi,2.0_dp*log(s)+log(c2)))
        do i=1,100
            den=exp(t)
            if (den<=0.0_dp.or..not.ieee_is_finite(den)) return
            v=min(d,den)/den
            r=sum(v*(3.0_dp-v*(3.0_dp-v)))/size(d)
            err=r-b
            if (abs(err)<=max(1.0e-13_dp*b,8.0_dp*tiny(1.0_dp))) exit
            if (err>0.0_dp) then
                lo=t
            else
                hi=t
            end if
            slope=3.0_dp*sum(v*(1.0_dp-v)**2)/size(d)
            newt=lo+0.5_dp*(hi-lo)
            if (slope>0.0_dp) then
                if (abs(err)<slope*(hi-lo)) then
                    if (t+err/slope>lo.and.t+err/slope<hi) newt=t+err/slope
                end if
            end if
            if (abs(newt-t)<=4.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(t))) exit
            t=newt
        end do
        if (abs(err)>1.0e-10_dp*b) return
        s=exp(0.5_dp*(t-log(c2)))
        ok=ieee_is_finite(s).and.s>0.0_dp
    end subroutine

    subroutine dets_steps(x,m,shape,s,c2,b,limit,tol,it,conv,ok,fixed_scale)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(inout) :: m(:)
        real(dp), intent(inout) :: shape(:,:)
        real(dp), intent(inout) :: s
        real(dp), intent(in) :: c2,b,tol
        integer, intent(in) :: limit
        integer, intent(out) :: it
        logical, intent(out) :: conv,ok
        real(dp) :: d(size(x,1)), w(size(x,1)), ld, oldm(size(m)), oldc(size(m),size(m)), olds, sw, den
        logical, intent(in), optional :: fixed_scale
        logical :: fix
        real(dp), allocatable :: a(:,:)
        integer :: k,p
        p=size(m); conv=.false.; it=0
        fix=.false.; if (present(fixed_scale)) fix=fixed_scale
        call distances(x,m,shape,d,ld,ok)
        if (.not.ok) return
        if (.not.fix) then
            call dets_scale(d,c2,b,s,ok)
            if (.not.ok) return
        end if
        allocate(a(size(x,1),p))
        do k=1,limit
            it=k; oldm=m; oldc=shape; olds=s
            den=c2*s*s
            if (den<=0.0_dp.or..not.ieee_is_finite(den)) then
                ok=.false.; return
            end if
            w=(1.0_dp-min(d,den)/den)**2
            sw=sum(w)
            if (count(w>0.0_dp)<=p.or.sw<=0.0_dp) then
                ok=.false.; return
            end if
            m=matmul(w,x)/sw
            a=(x-spread(m,1,size(x,1)))*spread(sqrt(w/sw),2,p)
            shape=matmul(transpose(a),a)
            call distances(x,m,shape,d,ld,ok)
            if (.not.ok) return
            den=exp(ld/p)
            if (den<=0.0_dp.or..not.ieee_is_finite(den)) then
                ok=.false.; return
            end if
            shape=shape/den; d=d*den
            if (.not.fix) then
                call dets_scale(d,c2,b,s,ok)
                if (.not.ok) return
            end if
            if (abs(s-olds)<=tol*olds.and.maxval(abs(m-oldm))<=tol*max(1.0_dp,maxval(abs(oldm))).and. &
                maxval(abs(shape-oldc))<=tol*max(1.0_dp,maxval(abs(oldc)))) then
                conv=.true.; exit
            end if
        end do
    end subroutine

    function dets_vector(x,breakdown_point,h_start,maxiter,maxiter_step,tol) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: breakdown_point,tol
        integer, intent(in), optional :: h_start,maxiter,maxiter_step
        type(cov_det_s_results) :: out
        out=dets_matrix(reshape(x,[size(x),1]),breakdown_point,h_start,maxiter,maxiter_step,tol)
    end function

    function dets_matrix(x,breakdown_point,h_start,maxiter,maxiter_step,tol) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: breakdown_point,tol
        integer, intent(in), optional :: h_start,maxiter,maxiter_step
        type(cov_det_s_results) :: out
        out=dets_core(x,breakdown_point,h_start,maxiter,maxiter_step,tol)
    end function

    function dets_core(x,breakdown_point,h_start,maxiter,maxiter_step,tol,z_out,m_out,shape_out,s_out) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: breakdown_point,tol
        integer, intent(in), optional :: h_start,maxiter,maxiter_step
        type(cov_det_s_results) :: out
        real(dp), allocatable, intent(out), optional :: z_out(:,:),m_out(:),shape_out(:,:)
        real(dp), intent(out), optional :: s_out
        real(dp), allocatable :: z(:,:),d(:),m(:),c(:,:),bestm(:),bestc(:,:),scl(:),shift(:),ratio(:)
        real(dp) :: b,eps,base,ss,ld,s,bests,gscale,c2
        integer :: n,p,hs,mi,ms,ns,i,j,it,bestit
        logical :: ok,conv,bestconv
        n=size(x,1); p=size(x,2)
        if (p<1.or.n<=p.or.p>128.or..not.all(ieee_is_finite(x))) then
            out%message='Require finite data, n>p, 1<=p<=128'; return
        end if
        b=0.5_dp; eps=1.0e-7_dp; hs=max(n/2+1,p+1); mi=100; ms=5
        if (present(breakdown_point)) b=breakdown_point
        if (present(tol)) eps=tol
        if (present(h_start)) hs=h_start
        if (present(maxiter)) mi=maxiter
        if (present(maxiter_step)) ms=maxiter_step
        if (.not.ieee_is_finite(b).or..not.ieee_is_finite(eps)) return
        if (b<=0.0_dp.or.b>0.5_dp.or.eps<=0.0_dp.or.hs<=p.or.hs>n.or.min(mi,ms)<1) then
            out%message='Invalid breakdown point, tolerance, subset size or iteration limits'; return
        end if
        out%tuning=dets_tuning(p,b); out%breakdown_point=b; out%h_start=hs
        c2=out%tuning**2
        if (.not.ieee_is_finite(c2)) then
            out%status=detcov_numerical; out%message='Tuning constant out of range'; return
        end if
        allocate(z(n,p),d(n),m(p),c(p,p),bestm(p),bestc(p,p),scl(p),shift(p),ratio(p))
        do j=1,p
            base=maxval(abs(x(:,j)))
            if (base<=0.0_dp) then
                out%status=detcov_singular; out%message='Constant column'; return
            end if
            shift(j)=quantile(x(:,j),0.5_dp)
            do i=1,n
                if (sign(1.0_dp,x(i,j))==sign(1.0_dp,shift(j))) then
                    z(i,j)=(x(i,j)-shift(j))/base
                else
                    z(i,j)=x(i,j)/base-shift(j)/base
                end if
            end do
            ss=robust_mad(z(:,j),center=0.0_dp)
            if (ss<=0.0_dp) then
                out%status=detcov_singular; out%message='Zero marginal MAD'; return
            end if
            z(:,j)=z(:,j)/ss; scl(j)=base*ss
        end do
        if (.not.all(ieee_is_finite(z)).or..not.all(ieee_is_finite(scl)).or. &
            any(scl<=0.0_dp).or.maxval(abs(z))>1.0e50_dp) then
            out%status=detcov_numerical; out%message='Unrepresentable standardization'; return
        end if
        out%tmean=shift; out%tscale=scl
        gscale=exp(sum(log(scl))/p)
        ns=nstarts; if (p==1) ns=2
        allocate(out%start_indices(hs,ns),out%start_valid(ns),out%start_methods(ns), &
            out%scale_all(ns),out%start_iterations(ns))
        out%scale_all=huge(1.0_dp); out%start_iterations=0
        call make_starts(z,hs,out%start_indices,out%start_valid,out%start_methods)
        bests=huge(1.0_dp); bestit=0; bestconv=.false.
        do i=1,ns
            if (.not.out%start_valid(i)) cycle
            call subset_moments(z,out%start_indices(:,i),m,c)
            call distances(z,m,c,d,ld,ok)
            if (ok) then
                s=exp(0.5_dp*ld/p); c=c/(s*s)
                call dets_steps(z,m,c,s,c2,b,min(mi,ms),eps,it,conv,ok)
                out%start_iterations(i)=it
            end if
            out%start_valid(i)=ok
            if (.not.ok) cycle
            out%scale_all(i)=s*gscale
            if (out%idx_best==0.or.s<bests*(1.0_dp-1.0e-12_dp)) then
                out%idx_best=i; bests=s; bestm=m; bestc=c; bestit=out%start_iterations(i); bestconv=conv
            end if
        end do
        if (out%idx_best==0) then
            out%status=detcov_singular; out%message='No nonsingular S-estimator starting solution'; return
        end if
        if (ms<mi.and..not.bestconv) then
            call dets_steps(z,bestm,bestc,bests,c2,b,mi,eps,it,bestconv,ok)
            if (.not.ok) then
                out%status=detcov_singular; out%message='S-estimator refinement failed'; return
            end if
            bestit=bestit+it
        end if
        out%iterations=bestit; out%converged=bestconv; out%method=out%start_methods(out%idx_best)
        out%scale=bests*gscale
        ratio=scl/gscale
        out%shape=bestc*spread(ratio,2,p)*spread(ratio,1,p)
        out%cov=(bestc*bests*bests)*spread(scl,2,p)*spread(scl,1,p)
        out%mean=shift+bestm*scl
        call distances(z,bestm,bestc*bests*bests,d,ld,ok)
        if (.not.ok.or..not.all(ieee_is_finite(out%cov)).or..not.all(ieee_is_finite(out%shape)).or. &
            .not.all(ieee_is_finite(out%mean)).or..not.ieee_is_finite(out%scale).or.out%scale<=0.0_dp) then
            out%status=detcov_numerical; out%message='Final estimate out of range'; return
        end if
        do j=1,p
            if (out%cov(j,j)<=0.0_dp.or.out%shape(j,j)<=0.0_dp) then
                out%status=detcov_numerical; out%message='Final covariance or shape underflow'; return
            end if
        end do
        out%mahalanobis=sqrt(d); out%weights=(1.0_dp-min(d,c2)/c2)**2
        out%rho_mean=sum((min(d,c2)/c2)*(3.0_dp-(min(d,c2)/c2)*(3.0_dp-min(d,c2)/c2)))/n
        out%status=detcov_success; out%message='OK'
        if (.not.bestconv) out%message='Iteration limit reached; estimate returned'
        if (present(z_out)) call move_alloc(z,z_out)
        if (present(m_out)) call move_alloc(bestm,m_out)
        if (present(shape_out)) call move_alloc(bestc,shape_out)
        if (present(s_out)) s_out=bests
    end function
    ! Normal-model asymptotic location efficiency for radial Tukey weights.
    ! For T~chi-square(p+2), efficiency = E[w(T)]**2/E[w(T)**2],
    ! w(T)=(1-T/c**2)**2 on T<c**2, zero otherwise.
    real(dp) function detmm_location_efficiency(p,tuning) result(eff)
        integer, intent(in) :: p
        real(dp), intent(in) :: tuning
        real(dp) :: a,c2,r,v(0:4),ew,ew2
        integer :: i
        eff=ieee_value(0.0_dp,ieee_quiet_nan)
        if (p<1.or.p>128.or..not.ieee_is_finite(tuning)) return
        if (tuning<1.0e-8_dp.or.tuning>sqrt(huge(1.0_dp))) return
        c2=tuning*tuning; a=0.5_dp*p+1.0_dp
        ! For enormous cutoffs the efficiency differs from one by less than roundoff.
        if (c2>1.0e12_dp*p) then
            eff=1.0_dp; return
        end if
        r=1.0_dp; v(0)=gammainc(a,0.5_dp*c2)
        do i=1,4
            r=r*(2.0_dp*(a+i-1)/c2)
            v(i)=r*gammainc(a+i,0.5_dp*c2)
        end do
        ew=v(0)-2.0_dp*v(1)+v(2)
        ew2=v(0)-4.0_dp*v(1)+6.0_dp*v(2)-4.0_dp*v(3)+v(4)
        if (ew<=0.0_dp.or.ew2<=0.0_dp) return
        eff=min(1.0_dp,ew*(ew/ew2))
    end function

    real(dp) function detmm_tuning(p,efficiency) result(c)
        integer, intent(in) :: p
        real(dp), intent(in) :: efficiency
        real(dp) :: lo,hi,mid,e
        integer :: i
        c=ieee_value(0.0_dp,ieee_quiet_nan)
        if (p<1.or.p>128.or..not.ieee_is_finite(efficiency)) return
        if (efficiency<0.75_dp.or.efficiency>0.999999_dp) return
        lo=sqrt(real(p,dp)); hi=2.0_dp*lo
        do i=1,30
            e=detmm_location_efficiency(p,hi)
            if (.not.ieee_is_finite(e)) return
            if (e>=efficiency) exit
            hi=2.0_dp*hi
        end do
        if (e<efficiency) return
        do i=1,100
            mid=lo+0.5_dp*(hi-lo)
            e=detmm_location_efficiency(p,mid)
            if (.not.ieee_is_finite(e)) return
            if (e<efficiency) then
                lo=mid
            else
                hi=mid
            end if
            if (hi-lo<=8.0_dp*epsilon(1.0_dp)*hi) exit
        end do
        c=lo+0.5_dp*(hi-lo)
    end function

    function detmm_vector(x,breakdown_point,efficiency,tuning,maxiter,tol,h_start,s_maxiter,s_maxiter_step) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: breakdown_point,efficiency,tuning,tol
        integer, intent(in), optional :: maxiter,h_start,s_maxiter,s_maxiter_step
        type(cov_det_mm_results) :: out
        out=detmm_matrix(reshape(x,[size(x),1]),breakdown_point,efficiency,tuning, &
            maxiter,tol,h_start,s_maxiter,s_maxiter_step)
    end function

    function detmm_matrix(x,breakdown_point,efficiency,tuning,maxiter,tol,h_start,s_maxiter,s_maxiter_step) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: breakdown_point,efficiency,tuning,tol
        integer, intent(in), optional :: maxiter,h_start,s_maxiter,s_maxiter_step
        type(cov_det_mm_results) :: out
        real(dp), allocatable :: z(:,:),m(:),shape(:,:),d(:),ratio(:),v(:)
        real(dp) :: eff,eps,c,c2,s,gs,ld
        integer :: n,p,mi,j
        logical :: ok
        n=size(x,1); p=size(x,2)
        if (p<1.or.p>128.or.n<=p.or..not.all(ieee_is_finite(x))) then
            out%message='Require finite data, n>p, 1<=p<=128'; return
        end if
        eff=0.95_dp; eps=1.0e-7_dp; mi=100
        if (present(efficiency)) eff=efficiency
        if (present(tol)) eps=tol
        if (present(maxiter)) mi=maxiter
        if (.not.ieee_is_finite(eps).or.eps<=0.0_dp.or.mi<1) then
            out%message='Invalid tolerance or iteration limit'; return
        end if
        if (present(tuning)) then
            c=tuning
        else
            c=detmm_tuning(p,eff)
        end if
        if (.not.ieee_is_finite(c).or.c<=0.0_dp.or.c>sqrt(huge(1.0_dp))) then
            out%message='Invalid tuning constant or target efficiency'; return
        end if
        c2=c*c
        if (c2<=0.0_dp) then
            out%message='Tuning constant underflow'; return
        end if
        out%tuning=c; out%efficiency=detmm_location_efficiency(p,c)
        ! Keep the standardized first-stage parameters, avoiding a lossy
        ! conversion back and forth through large offsets or unequal units.
        out%initial=dets_core(x,breakdown_point,h_start,s_maxiter,s_maxiter_step,eps,z,m,shape,s)
        if (out%initial%status/=detcov_success) then
            out%status=out%initial%status; out%message='S stage: '//trim(out%initial%message); return
        end if
        out%scale=out%initial%scale
        v=min(out%initial%mahalanobis,c)/c
        v=v*v
        out%initial_rho_mean=sum(v*(3.0_dp-v*(3.0_dp-v)))/n
        call dets_steps(z,m,shape,s,c2,out%initial%breakdown_point,mi,eps,out%iterations,out%converged,ok, &
            fixed_scale=.true.)
        if (.not.ok) then
            out%status=detcov_singular; out%message='Fixed-scale M refinement failed'; return
        end if
        gs=exp(sum(log(out%initial%tscale))/p)
        ratio=out%initial%tscale/gs
        out%mean=out%initial%tmean+m*out%initial%tscale
        out%shape=shape*spread(ratio,2,p)*spread(ratio,1,p)
        out%cov=(shape*s*s)*spread(out%initial%tscale,2,p)*spread(out%initial%tscale,1,p)
        allocate(d(n))
        call distances(z,m,shape*s*s,d,ld,ok)
        if (.not.ok.or..not.all(ieee_is_finite(out%mean)).or..not.all(ieee_is_finite(out%shape)).or. &
            .not.all(ieee_is_finite(out%cov))) then
            out%status=detcov_numerical; out%message='Final estimate out of range'; return
        end if
        do j=1,p
            if (out%shape(j,j)<=0.0_dp.or.out%cov(j,j)<=0.0_dp) then
                out%status=detcov_numerical; out%message='Final covariance or shape underflow'; return
            end if
        end do
        out%mahalanobis=sqrt(d); v=min(d,c2)/c2
        out%weights=(1.0_dp-v)**2
        out%rho_mean=sum(v*(3.0_dp-v*(3.0_dp-v)))/n
        out%status=detcov_success; out%message='OK'
        if (.not.out%converged.or..not.out%initial%converged) out%message='Iteration limit reached in S or MM stage'
    end function
end module statsmodels_robust_covariance
