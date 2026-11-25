! SPDX-License-Identifier: MIT
! Independent Fortran implementation of algorithms in statsmodels.robust.scale.
! References: Huber (1981); Croux and Rousseeuw (1992).
! Robust location/scale estimation without external numerical dependencies.
module statsmodels_robust_scale
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    real(dp), parameter :: normal_q75 = 0.6744897501960817432_dp
    real(dp), parameter :: qn_normalization = 2.219144465985075893_dp
    real(dp), parameter :: sqrt_two_pi = 2.5066282746310005024_dp
    public :: robust_mad, robust_iqr, qn_scale, huber_proposal2, huber_scale_fit
    public :: robust_scale_results

    type :: robust_scale_results
        !! Location/scale results for Huber's Proposal 2 or residual scale.
        real(dp) :: location = 0.0_dp  !! estimated location or zero for residual scale
        real(dp) :: scale = 0.0_dp     !! robust scale estimate
        integer :: iterations = 0     !! fixed-point iterations
        integer :: status = 1         !! zero on convergence; 1 invalid; 2 no convergence
        logical :: converged = .false. !! convergence indicator
        character(len=160) :: message = 'Not estimated' !! diagnostic text
    end type robust_scale_results

contains

    function robust_mad(a, c, center) result(scale)
        !! statsmodels.robust.scale.mad: median(|a-center|)/c.
        real(dp), intent(in) :: a(:)            !! data, size n>=1
        real(dp), intent(in), optional :: c      !! normalization, default normal 75% quantile
        real(dp), intent(in), optional :: center !! fixed center, default sample median
        real(dp) :: scale                       !! normalized median absolute deviation
        real(dp) :: cc, loc
        scale = ieee_value(0.0_dp,ieee_quiet_nan)
        if (size(a)==0) return
        if (.not.all(ieee_is_finite(a))) return
        cc = normal_q75
        if (present(c)) cc=c
        if (.not.ieee_is_finite(cc)) return
        if (cc<=0.0_dp) return
        if (present(center)) then
            loc=center
        else
            loc=median_value(a)
        end if
        if (.not.ieee_is_finite(loc)) return
        scale=median_value(abs(a-loc))/cc
    end function robust_mad

    function robust_iqr(a, c) result(scale)
        !! Normalized IQR with numpy's linear percentile convention.
        real(dp), intent(in) :: a(:)        !! data vector, n>=1
        real(dp), intent(in), optional :: c  !! normalization, default 2*normal_q75
        real(dp) :: scale                   !! (Q75-Q25)/c
        real(dp), allocatable :: sorted(:)
        real(dp) :: cc
        scale=ieee_value(0.0_dp,ieee_quiet_nan)
        if (size(a)==0) return
        if (.not.all(ieee_is_finite(a))) return
        cc=2.0_dp*normal_q75
        if (present(c)) cc=c
        if (.not.ieee_is_finite(cc)) return
        if (cc<=0.0_dp) return
        sorted=a
        call sort_real(sorted,1,size(sorted))
        scale=(linear_quantile(sorted,0.75_dp)-linear_quantile(sorted,0.25_dp))/cc
    end function robust_iqr

    function qn_scale(a, c) result(scale)
        !! Qn: c times kth smallest pairwise |a(i)-a(j)|, k=choose(floor(n/2)+1,2).
        !! O(n^2) memory/CPU pair enumeration, unlike upstream's fast selection.
        real(dp), intent(in) :: a(:)       !! sample of at least two finite observations
        real(dp), intent(in), optional :: c !! normalization, default normal consistency factor
        real(dp) :: scale                  !! robust Qn estimator
        real(dp) :: cc
        real(dp), allocatable :: distances(:)
        integer :: n, i, j, k, h, idx
        scale=ieee_value(0.0_dp,ieee_quiet_nan)
        n=size(a)
        if (n<2 .or. n>4000) return
        if (.not.all(ieee_is_finite(a))) return
        cc=qn_normalization
        if (present(c)) cc=c
        if (.not.ieee_is_finite(cc)) return
        if (cc<=0.0_dp) return
        allocate(distances(n*(n-1)/2))
        idx=0
        do j=2,n
            do i=1,j-1
                idx=idx+1
                distances(idx)=abs(a(i)-a(j))
            end do
        end do
        call sort_real(distances,1,size(distances))
        h=n/2+1
        k=h*(h-1)/2
        scale=cc*distances(k)
    end function qn_scale

    function huber_proposal2(a, c, tol, max_iterations, location, initial_scale) result(fit)
        !! Huber Proposal 2 joint location and scale; matches default statsmodels Huber.
        !! If location is supplied, only the scale is updated.
        real(dp), intent(in) :: a(:)                        !! finite sample, size n>=3
        real(dp), intent(in), optional :: c                  !! Huber clipping constant, default 1.5
        real(dp), intent(in), optional :: tol                !! relative convergence tolerance, 1e-8
        integer, intent(in), optional :: max_iterations      !! iteration bound, default 30
        real(dp), intent(in), optional :: location           !! fixed location if supplied
        real(dp), intent(in), optional :: initial_scale      !! initial scale, default MAD
        type(robust_scale_results) :: fit
        real(dp) :: threshold,tolerance,gamma,tmp,loc,locnew,s,snew,denom,num
        integer :: n, it, nbase, count_inside, maxit, i
        logical :: estimate_location
        n=size(a)
        fit%message='Huber Proposal 2 requires >=3 finite observations'
        if (n<3) return
        if (.not.all(ieee_is_finite(a))) return
        threshold=1.5_dp
        if (present(c)) threshold=c
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        maxit=30
        if (present(max_iterations)) maxit=max_iterations
        fit%message='Huber tuning/iteration values must be positive and finite'
        if (.not.ieee_is_finite(threshold) .or. .not.ieee_is_finite(tolerance)) return
        if (threshold<=0.0_dp .or. tolerance<=0.0_dp .or. maxit<=0) return
        estimate_location=.not.present(location)
        if (estimate_location) then
            loc=median_value(a)
            nbase=n-1
        else
            loc=location
            nbase=n
        end if
        s=robust_mad(a)
        if (present(initial_scale)) s=initial_scale
        fit%message='Huber location and initial scale must be finite; scale positive'
        if (.not.ieee_is_finite(loc) .or. .not.ieee_is_finite(s)) return
        if (s<=0.0_dp) return
        tmp=erf(threshold/sqrt(2.0_dp))
        gamma=tmp+threshold**2*(1.0_dp-tmp)-2.0_dp*threshold* &
            exp(-0.5_dp*threshold**2)/sqrt_two_pi
        fit%message='Huber variance update is not positive'
        do it=1,maxit
            locnew=loc
            if (estimate_location) then
                locnew=sum(max(loc-threshold*s,min(a,loc+threshold*s)))/real(n,dp)
            end if
            count_inside=0
            num=0.0_dp
            do i=1,n
                if (abs(a(i)-loc)<=threshold*s) then
                    count_inside=count_inside+1
                    num=num+(a(i)-locnew)**2
                end if
            end do
            denom=real(nbase,dp)*gamma-real(n-count_inside,dp)*threshold**2
            if (denom<=0.0_dp) then
                fit%iterations=it
                return
            end if
            snew=sqrt(num/denom)
            if (.not.ieee_is_finite(snew) .or. snew<=0.0_dp) then
                fit%iterations=it
                return
            end if
            fit%iterations=it
            fit%location=locnew
            fit%scale=snew
            if (abs(s-snew)<=snew*tolerance .and. abs(loc-locnew)<=snew*tolerance) then
                fit%status=0
                fit%message='OK'
                fit%converged=.true.
                return
            end if
            s=snew
            loc=locnew
        end do
        fit%status=2
        fit%message='Huber Proposal 2 iteration limit reached'
    end function huber_proposal2

    function huber_scale_fit(residuals, df_resid, d, tol, max_iterations) result(fit)
        !! HuberScale for IRLS residuals, not the Proposal 2 joint estimate.
        real(dp), intent(in) :: residuals(:)             !! finite residual sample, length n
        integer, intent(in) :: df_resid                   !! residual degrees of freedom, 1..n
        real(dp), intent(in), optional :: d               !! clipping constant, default 2.5
        real(dp), intent(in), optional :: tol             !! absolute tolerance, default 1e-8
        integer, intent(in), optional :: max_iterations   !! maximum iterations, default 30
        type(robust_scale_results) :: fit
        real(dp) :: threshold,tolerance,s,snew,h,phi,cdf,chi
        integer :: n, maxit, it, i
        n=size(residuals)
        fit%message='Residuals must be finite and df_resid within 1..n'
        if (n<2 .or. df_resid<1 .or. df_resid>n) return
        if (.not.all(ieee_is_finite(residuals))) return
        threshold=2.5_dp
        if (present(d)) threshold=d
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        maxit=30
        if (present(max_iterations)) maxit=max_iterations
        fit%message='Invalid HuberScale tuning or iteration argument'
        if (.not.ieee_is_finite(threshold) .or. .not.ieee_is_finite(tolerance)) return
        if (threshold<=0.0_dp .or. tolerance<=0.0_dp .or. maxit<=0) return
        cdf=0.5_dp*erfc(-threshold/sqrt(2.0_dp))
        phi=exp(-0.5_dp*threshold**2)/sqrt_two_pi
        h=real(df_resid,dp)/real(n,dp)*(threshold**2+ &
            (1.0_dp-threshold**2)*cdf-0.5_dp-threshold*phi)
        fit%message='Nonpositive HuberScale normalizer or starting scale'
        if (h<=0.0_dp) return
        s=robust_mad(residuals)
        if (.not.ieee_is_finite(s)) return
        if (s<=0.0_dp) return
        fit%scale=s
        fit%location=0.0_dp
        do it=1,maxit-1
            chi=0.0_dp
            do i=1,n
                chi=chi+0.5_dp*min((residuals(i)/s)**2,threshold**2)
            end do
            snew=s*sqrt(chi/(real(n,dp)*h))
            fit%iterations=it
            if (.not.ieee_is_finite(snew) .or. snew<=0.0_dp) return
            fit%scale=snew
            if (abs(snew-s)<=tolerance) then
                fit%status=0
                fit%converged=.true.
                fit%message='OK'
                return
            end if
            s=snew
        end do
        fit%status=2
        fit%message='HuberScale iteration limit reached'
    end function huber_scale_fit

    function median_value(a) result(median)
        real(dp), intent(in) :: a(:)     !! sample, n>0
        real(dp) :: median             !! conventional median
        real(dp), allocatable :: v(:)
        integer :: n
        n=size(a)
        v=a
        call sort_real(v,1,n)
        if (mod(n,2)==0) then
            median=(v(n/2)+v(n/2+1))*0.5_dp
        else
            median=v((n+1)/2)
        end if
    end function median_value

    pure function linear_quantile(sorted,p) result(q)
        real(dp), intent(in) :: sorted(:)  !! ascending sample
        real(dp), intent(in) :: p          !! fractional quantile in [0,1]
        real(dp) :: q                     !! linear interpolation
        real(dp) :: t, frac
        integer :: index, n
        n=size(sorted)
        t=real(n-1,dp)*p
        index=int(t)+1
        frac=t-real(index-1,dp)
        if (index==n) then
            q=sorted(n)
        else
            q=(1.0_dp-frac)*sorted(index)+frac*sorted(index+1)
        end if
    end function linear_quantile

    recursive subroutine sort_real(a,left,right)
        real(dp), intent(inout) :: a(:) !! values to sort in place
        integer, intent(in) :: left    !! inclusive left boundary
        integer, intent(in) :: right   !! inclusive right boundary
        real(dp) :: pivot, tmp
        integer :: i,j
        if (left>=right) return
        pivot=a(left+(right-left)/2)
        i=left
        j=right
        do
            do while (a(i)<pivot)
                i=i+1
            end do
            do while (a(j)>pivot)
                j=j-1
            end do
            if (i>j) exit
            tmp=a(i)
            a(i)=a(j)
            a(j)=tmp
            i=i+1
            j=j-1
            if (i>j) exit
        end do
        if (left<j) call sort_real(a,left,j)
        if (i<right) call sort_real(a,i,right)
    end subroutine sort_real
end module statsmodels_robust_scale
