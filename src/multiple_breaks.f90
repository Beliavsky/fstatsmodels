! SPDX-License-Identifier: MIT
! Pure structural-change least squares, following Bai and Perron (2003).
module statsmodels_multiple_breaks
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_negative_inf, ieee_positive_inf
    implicit none
    private
    integer, parameter :: dp=real64
    integer(int64), parameter :: max_work=200000000_int64, max_states=4000000_int64
    integer, parameter, public :: bp_success=0, bp_invalid=1, bp_infeasible=2, bp_numerical=3, bp_budget=4
    real(dp), parameter :: rank_tol=64.0_dp*epsilon(1.0_dp)
    type, public :: multiple_break_results
        integer :: status=bp_invalid, nobs=0, nvars=0, min_size=0, max_breaks=0, nbreaks=-1
        character(len=3) :: criterion='bic'
        real(dp) :: ssr=0.0_dp
        ! Path arrays use break count 0:max_breaks; unused break slots are zero.
        logical, allocatable :: feasible(:)
        integer, allocatable :: break_path(:,:), breaks(:), regime(:)
        real(dp), allocatable :: ssr_path(:), log_ssr_path(:), aic(:), bic(:)
        real(dp), allocatable :: params(:,:), segment_ssr(:), fittedvalues(:), resid(:)
    end type multiple_break_results
    public :: bai_perron_fit
contains
    ! Add one row to an upper-triangular QR factor of the augmented [X,y].
    ! Updating the residual norm this way avoids subtracting nearly equal sums
    ! of squares and does not require normal equations or external LAPACK.
    subroutine add_row(r,z,w,v,sse)
        real(dp), intent(inout) :: r(:,:)
        real(dp), intent(inout) :: z(:)
        real(dp), intent(inout) :: w(:)
        real(dp), intent(inout) :: v
        real(dp), intent(inout) :: sse
        real(dp) :: h,c,s,t
        integer :: j,k,p
        p=size(z)
        do j=1,p
            if (w(j)==0.0_dp) cycle
            h=hypot(r(j,j),w(j))
            c=r(j,j)/h
            s=w(j)/h
            r(j,j)=h
            do k=j+1,p
                t=c*r(j,k)+s*w(k)
                w(k)=-s*r(j,k)+c*w(k)
                r(j,k)=t
            end do
            t=c*z(j)+s*v
            v=-s*z(j)+c*v
            z(j)=t
        end do
        sse=sse+v*v
    end subroutine add_row

    logical function full_rank(r) result(ok)
        real(dp), intent(in) :: r(:,:)
        integer :: j
        ok=.false.
        do j=1,size(r,2)
            if (abs(r(j,j))<=rank_tol*maxval(abs(r(1:j,j)))) return
        end do
        ok=.true.
    end function full_rank

    ! Undo the normalization of a nonnegative residual sum of squares. The
    ! logarithmic path remains meaningful even when the raw SSR underflows.
    real(dp) function unscale_ssr(sse,ys) result(raw)
        real(dp), intent(in) :: sse
        real(dp), intent(in) :: ys
        real(dp) :: t,limit
        t=sqrt(sse)
        limit=sqrt(huge(1.0_dp))
        if (ys>1.0_dp) then
            if (t>limit/ys) then
                raw=ieee_value(0.0_dp,ieee_positive_inf)
                return
            end if
        end if
        t=t*ys
        raw=t*t
    end function unscale_ssr

    ! Multiply b by ys/xs without an intermediate overflow if the final
    ! coefficient is representable. All scale factors are strictly positive.
    real(dp) function unscale_coef(b,ys,xs) result(raw)
        real(dp), intent(in) :: b
        real(dp), intent(in) :: ys
        real(dp), intent(in) :: xs
        real(dp) :: t
        integer :: e
        if (b==0.0_dp) then
            raw=0.0_dp
        else
            t=fraction(b)*fraction(ys)/fraction(xs)
            e=exponent(b)+exponent(ys)-exponent(xs)+exponent(t)
            if (e>maxexponent(1.0_dp)) then
                raw=sign(ieee_value(0.0_dp,ieee_positive_inf),b)
            else
                raw=scale(fraction(t),e)
            end if
        end if
    end function unscale_coef

    function bai_perron_fit(y,x,max_breaks,min_size,nbreaks,criterion) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in), optional :: x(:,:) ! explicit design, including any intercept
        integer, intent(in), optional :: max_breaks
        integer, intent(in), optional :: min_size
        integer, intent(in), optional :: nbreaks ! fixed break count instead of IC selection
        character(len=*), intent(in), optional :: criterion
        type(multiple_break_results) :: out
        real(dp), allocatable :: xn(:,:), yn(:), xs(:), r(:,:), z(:), w(:), b(:), cost(:,:)
        integer, allocatable :: pred(:,:)
        real(dp) :: ys, sse, v, cand, nan, ll, score, best, np
        integer :: n,p,h,m,kmax,i,j,k,klo,khi,a,e,chosen,nb,idx
        integer(int64) :: work
        n=size(y)
        p=1
        if (present(x)) then
            if (size(x,1)/=n) return
            p=size(x,2)
        end if
        out%nobs=n
        out%nvars=p
        if (n<2.or.p<1.or.p>64.or.n<=p) return
        if (.not.all(ieee_is_finite(y))) return
        if (present(x)) then
            if (.not.all(ieee_is_finite(x))) return
        end if
        h=max(p+1,ceiling(0.15_dp*real(n,dp)))
        if (present(min_size)) h=min_size
        if (h<p+1.or.h>n) return
        m=min(5,n/h-1)
        if (present(max_breaks)) m=max_breaks
        if (.not.present(max_breaks).and.present(nbreaks)) m=nbreaks
        if (m<0.or.m>n/h-1) return
        nb=-1
        if (present(nbreaks)) then
            nb=nbreaks
            if (nb<0.or.nb>m) return
        end if
        if (present(criterion)) then
            select case(trim(adjustl(criterion)))
            case('bic','BIC')
                out%criterion='bic'
            case('aic','AIC')
                out%criterion='aic'
            case default
                return
            end select
        end if
        out%min_size=h
        out%max_breaks=m
        kmax=m+1
        out%status=bp_budget
        if (n>200000.or.int(n+1,int64)*int(kmax+1,int64)>max_states) return
        if (int(n,int64)*int(p,int64)>max_states) return
        if (m==0) then
            work=int(n,int64)*int(p*p+p+1,int64)
        else
            ! Conservative bound on row updates and DP transitions.
            work=int(n,int64)*int(n+1,int64)/2_int64*int(p*p+p+kmax,int64)
        end if
        if (work>max_work) return
        allocate(xn(p,n),yn(n),xs(p),r(p,p),z(p),w(p),b(p))
        allocate(cost(0:n,0:kmax),pred(0:n,0:kmax))
        ys=maxval(abs(y))
        if (ys==0.0_dp) ys=1.0_dp
        yn=y/ys
        xs=1.0_dp
        xn=1.0_dp
        if (present(x)) then
            do j=1,p
                xs(j)=maxval(abs(x(:,j)))
                if (xs(j)==0.0_dp) xs(j)=1.0_dp
                xn(j,:)=x(:,j)/xs(j)
            end do
        end if
        cost=huge(1.0_dp)
        pred=-1
        cost(0,0)=0.0_dp
        ! Start dates in increasing order are a topological ordering of the
        ! segment graph. Each candidate segment's QR cost is computed once,
        ! then reused for all reachable numbers of preceding regimes.
        do a=1,n-h+1
            if (a==1) then
                klo=1
                khi=1
            else
                if (m==0) exit
                if (a<=h) cycle
                klo=2
                khi=min(kmax,(a-1)/h+1)
                if (all(pred(a-1,klo-1:khi-1)<0)) cycle
            end if
            r=0.0_dp
            z=0.0_dp
            sse=0.0_dp
            do e=a,n
                w=xn(:,e)
                v=yn(e)
                call add_row(r,z,w,v,sse)
                if (e-a+1<h) cycle
                if (.not.full_rank(r)) cycle
                do k=klo,khi
                    if (cost(a-1,k-1)==huge(1.0_dp)) cycle
                    cand=cost(a-1,k-1)+sse
                    if (cand<cost(e,k)) then
                        cost(e,k)=cand
                        pred(e,k)=a-1
                    end if
                end do
            end do
        end do
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(out%feasible(0:m),out%break_path(m,0:m),out%ssr_path(0:m),out%log_ssr_path(0:m), &
                 out%aic(0:m),out%bic(0:m))
        out%feasible=.false.
        out%break_path=0
        out%ssr_path=nan
        out%log_ssr_path=nan
        out%aic=nan
        out%bic=nan
        chosen=-1
        best=huge(1.0_dp)
        do i=0,m
            k=i+1
            if (pred(n,k)<0) cycle
            out%feasible(i)=.true.
            sse=cost(n,k)
            out%ssr_path(i)=unscale_ssr(sse,ys)
            ! Exact fit gets a finite variance floor for model selection.
            ! This floor is only for IC, not the objective or reported SSR.
            if (sse>0.0_dp) then
                out%log_ssr_path(i)=log(sse)+2.0_dp*log(ys)
            else
                out%log_ssr_path(i)=ieee_value(0.0_dp,ieee_negative_inf)
            end if
            ll=real(n,dp)*log(max(sse/real(n,dp),epsilon(1.0_dp)**2))
            np=real(k,dp)*real(p,dp)+real(i,dp)+1.0_dp
            out%aic(i)=ll+2.0_dp*np+2.0_dp*real(n,dp)*log(ys)
            out%bic(i)=ll+log(real(n,dp))*np+2.0_dp*real(n,dp)*log(ys)
            score=ll+log(real(n,dp))*np
            if (out%criterion=='aic') score=ll+2.0_dp*np
            if (score<best) then
                best=score
                chosen=i
            end if
            e=n
            do j=i,1,-1
                e=pred(e,j+1)
                out%break_path(j,i)=e
            end do
        end do
        if (nb>=0) chosen=nb
        out%status=bp_infeasible
        if (chosen<0) return
        if (.not.out%feasible(chosen)) return
        out%nbreaks=chosen
        out%ssr=out%ssr_path(chosen)
        allocate(out%breaks(chosen),out%params(p,chosen+1),out%segment_ssr(chosen+1), &
                 out%regime(n),out%fittedvalues(n),out%resid(n))
        out%breaks=out%break_path(1:chosen,chosen)
        a=1
        do k=1,chosen+1
            e=n
            if (k<=chosen) e=out%breaks(k)
            r=0.0_dp
            z=0.0_dp
            sse=0.0_dp
            do i=a,e
                w=xn(:,i)
                v=yn(i)
                call add_row(r,z,w,v,sse)
            end do
            ! Solve R beta = z by back substitution.
            do j=p,1,-1
                b(j)=(z(j)-dot_product(r(j,j+1:p),b(j+1:p)))/r(j,j)
            end do
            do j=1,p
                out%params(j,k)=unscale_coef(b(j),ys,xs(j))
            end do
            out%segment_ssr(k)=unscale_ssr(sse,ys)
            do idx=a,e
                v=dot_product(xn(:,idx),b)
                out%fittedvalues(idx)=v*ys
                out%resid(idx)=(yn(idx)-v)*ys
                out%regime(idx)=k
            end do
            a=e+1
        end do
        out%status=bp_numerical
        if (.not.all(ieee_is_finite(out%ssr_path).or..not.out%feasible)) return
        if (.not.all(ieee_is_finite(out%params))) return
        if (.not.all(ieee_is_finite(out%fittedvalues))) return
        if (.not.all(ieee_is_finite(out%resid))) return
        out%status=bp_success
    end function bai_perron_fit
end module statsmodels_multiple_breaks
