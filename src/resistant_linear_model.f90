! SPDX-License-Identifier: MIT
! Numerical translations of statsmodels.robust.resistant_linear_model.RLMDetS and RLMDetSMM.
! See Salibian-Barrera and Yohai (2006) and Hubert et al. (2012).
module statsmodels_resistant_linear_model
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_robust_covariance, only: dets_tuning, dets_scale, quantile, detreg_start_indices, &
        detcov_success, detcov_invalid, detcov_singular, detcov_numerical, &
        detmm_tuning, detmm_location_efficiency
    use scifort_linalg, only: linalg_status_success
    use scifort_linalg_svd, only: svd, svd_lstsq
    use scifort_normal, only: normal_sf
    implicit none
    private
    public :: rlm_det_s, rlm_det_s_results, rlm_det_smm, rlm_det_smm_results

    type :: rlm_det_s_results
        integer :: status=detcov_invalid, nobs=0, nparams=0, df_resid=0, h=0
        integer :: idx_best=0, iterations=0
        logical :: converged=.false., inference_valid=.false.
        character(len=160) :: message='Not fitted'
        real(dp) :: scale=0.0_dp, tuning=0.0_dp, breakdown_point=0.5_dp, rho_mean=0.0_dp
        real(dp), allocatable :: params(:), resid(:), fittedvalues(:), weights(:)
        real(dp), allocatable :: cov_params(:,:), bse(:), zvalues(:), pvalues(:)
        real(dp), allocatable :: start_params(:,:), start_scale(:), candidate_params(:,:), scale_all(:)
        integer, allocatable :: start_indices(:,:), start_iterations(:), col_indices(:)
        logical, allocatable :: start_valid(:)
        character(len=24), allocatable :: start_methods(:)
    contains
        procedure :: predict => detreg_predict
    end type

    type :: rlm_det_smm_results
        integer :: status=detcov_invalid, nobs=0, nparams=0, df_resid=0, iterations=0
        integer :: fixed_iterations=0, adaptive_iterations=0
        logical :: converged=.false., inference_valid=.false., scale_binding=.false.
        logical :: fixed_converged=.false., adaptive_converged=.false., adaptive_attempted=.false.
        logical :: adaptive_valid=.false., used_adaptive=.false.
        character(len=160) :: message='Not fitted'
        real(dp) :: scale=0.0_dp, tuning=0.0_dp, scale_tuning=0.0_dp, breakdown_point=0.5_dp
        real(dp) :: efficiency=0.95_dp, start_scale=0.0_dp, adaptive_scale=0.0_dp
        real(dp) :: rho_mean=0.0_dp, initial_rho_mean=0.0_dp
        real(dp), allocatable :: params(:), resid(:), fittedvalues(:), weights(:)
        real(dp), allocatable :: cov_params(:,:), bse(:), zvalues(:), pvalues(:)
        real(dp), allocatable :: start_params(:), fixed_params(:), adaptive_params(:)
        type(rlm_det_s_results), allocatable :: initial
    contains
        procedure :: predict => detmmreg_predict
    end type
contains
    subroutine solve_ls(a,y,beta,ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(out) :: beta(:)
        logical, intent(out) :: ok
        real(dp) :: b(size(a,2),1)
        integer :: rank,st
        call svd_lstsq(a,reshape(y,[size(y),1]),b,st,rank=rank)
        ok=st==linalg_status_success.and.rank==size(a,2)
        beta=b(:,1)
    end subroutine

    subroutine residual_scale(r,c2,b,s,ok)
        real(dp), intent(in) :: r(:)
        real(dp), intent(in) :: c2
        real(dp), intent(in) :: b
        real(dp), intent(out) :: s
        logical, intent(out) :: ok
        real(dp) :: a,d(size(r)),ss
        ok=.false.; s=0.0_dp
        a=maxval(abs(r))
        if (a<=0.0_dp.or..not.ieee_is_finite(a)) return
        ! Scale before squaring. This also avoids overflow in the scale solver.
        d=(r/a)**2
        ss=sqrt(sum(d)/size(r))
        call dets_scale(d,c2,b,ss,ok)
        if (.not.ok) return
        s=a*ss
        ok=s>0.0_dp.and.ieee_is_finite(s)
    end subroutine

    subroutine biweight(r,s,c,v,w)
        real(dp), intent(in) :: r(:)
        real(dp), intent(in) :: s
        real(dp), intent(in) :: c
        real(dp), intent(out) :: v(:)
        real(dp), intent(out) :: w(:)
        real(dp) :: cutoff
        cutoff=s*c
        ! Only divide inside the support, where the ratio is bounded by one.
        v=1.0_dp
        where (abs(r)<cutoff) v=(r/cutoff)**2
        w=(1.0_dp-v)**2
    end subroutine

    logical function exact_subset(a,y,beta,r,b) result(exact)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: r(:)
        real(dp), intent(in) :: b
        ! Relative dot-product error bound in the normalized coordinates.
        real(dp) :: bound(size(y))
        bound=32.0_dp*epsilon(1.0_dp)*(abs(y)+matmul(abs(a),abs(beta)))
        exact=real(count(abs(r)>bound),dp)<=b*size(y)
    end function

    subroutine s_steps(a,y,beta,s,c,b,limit,tol,it,conv,ok,exact)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(inout) :: beta(:)
        real(dp), intent(out) :: s
        real(dp), intent(in) :: c
        real(dp), intent(in) :: b
        integer, intent(in) :: limit
        real(dp), intent(in) :: tol
        integer, intent(out) :: it
        logical, intent(out) :: conv
        logical, intent(out) :: ok
        logical, intent(out) :: exact
        real(dp) :: r(size(y)),newr(size(y)),v(size(y)),w(size(y)),next(size(beta)),ss,ds,db
        integer :: j
        conv=.false.; it=0; ok=.false.
        r=y-matmul(a,beta)
        exact=exact_subset(a,y,beta,r,b)
        if (exact) return
        call residual_scale(r,c*c,b,s,ok)
        if (.not.ok) return
        do j=1,limit
            call biweight(r,s,c,v,w)
            w=sqrt(w)
            call solve_ls(a*spread(w,2,size(beta)),y*w,next,ok)
            if (.not.ok) return
            newr=y-matmul(a,next)
            exact=exact_subset(a,y,next,newr,b)
            if (exact) then
                ok=.false.; return
            end if
            call residual_scale(newr,c*c,b,ss,ok)
            if (.not.ok) return
            ds=abs(ss-s)/max(s,ss)
            db=maxval(abs(newr-r))/max(s,ss)
            r=newr; beta=next; s=ss; it=j
            if (max(db,ds)<=tol) then
                conv=.true.; exit
            end if
        end do
    end subroutine

    function rlm_det_s(y,x,breakdown_point,h,maxiter,maxiter_step,tol,col_indices,include_endog, &
                       start_params_extra) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), optional, intent(in) :: breakdown_point
        integer, optional, intent(in) :: h
        integer, optional, intent(in) :: maxiter
        integer, optional, intent(in) :: maxiter_step
        real(dp), optional, intent(in) :: tol
        integer, optional, intent(in) :: col_indices(:) ! 1-based columns of x
        logical, optional, intent(in) :: include_endog
        real(dp), optional, intent(in) :: start_params_extra(:,:) ! p-by-number of extra starts
        type(rlm_det_s_results) :: out
        real(dp), allocatable :: a(:,:),yy(:),xs(:),beta(:),best(:),z(:,:),u(:,:),vt(:,:),sv(:), &
            r(:),v(:),w(:),starts(:,:),coefscale(:),invg(:,:),deriv(:),psi(:),invfac(:,:)
        integer, allocatable :: ix(:,:),cols(:)
        logical, allocatable :: valid(:)
        character(len=24), allocatable :: methods(:)
        real(dp) :: b,c,eps,ys,s,bests,nan,m,correction,factor,ysc
        integer :: n,p,hs,mi,ms,i,j,k,ns,ne,nt,it,st,bestit
        logical :: incl,ok,conv,exact
        n=size(y); p=size(x,2); out%nobs=n; out%nparams=p; out%df_resid=n-p
        if (p<1.or.p>128.or.n<=p.or.size(x,1)/=n) then
            out%message='Require n>p, 1<=p<=128, and matching design'; return
        end if
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        b=0.5_dp; eps=1.0e-7_dp; hs=max(n/2+1,p+1); mi=100; ms=5; incl=.false.
        if (present(breakdown_point)) b=breakdown_point
        if (present(h)) hs=h
        if (present(maxiter)) mi=maxiter
        if (present(maxiter_step)) ms=maxiter_step
        if (present(tol)) eps=tol
        if (present(include_endog)) incl=include_endog
        if (.not.ieee_is_finite(b).or..not.ieee_is_finite(eps)) return
        if (b<=0.0_dp.or.b>0.5_dp.or.eps<=0.0_dp.or.hs<=p.or.hs>n.or.min(mi,ms)<1) then
            out%message='Invalid breakdown point, subset size, tolerance or iteration limits'; return
        end if
        c=dets_tuning(1,b)
        if (.not.ieee_is_finite(c*c)) return
        out%tuning=c; out%breakdown_point=b; out%h=hs
        ne=0
        if (present(start_params_extra)) then
            if (size(start_params_extra,1)/=p.or..not.all(ieee_is_finite(start_params_extra))) return
            ne=size(start_params_extra,2)
        end if
        allocate(a(n,p),yy(n),xs(p),beta(p),best(p),u(n,p),vt(p,p),sv(p),r(n),v(n),w(n),coefscale(p))
        ys=maxval(abs(y)); xs=maxval(abs(x),dim=1)
        if (ys<=0.0_dp.or.any(xs<=0.0_dp)) then
            out%status=detcov_singular; out%message='Zero response or design column'; return
        end if
        yy=y/ys
        do j=1,p
            a(:,j)=x(:,j)/xs(j)
        end do
        coefscale=ys/xs
        if (.not.all(ieee_is_finite(coefscale)).or.any(coefscale<=0.0_dp)) then
            out%status=detcov_numerical; out%message='Unrepresentable coefficient units'; return
        end if
        call svd(a,u,sv,vt,st)
        if (st/=linalg_status_success.or.minval(sv)<=max(n,p)*epsilon(1.0_dp)*maxval(sv)) then
            out%status=detcov_singular; out%message='Rank deficient design'; return
        end if
        beta=matmul(transpose(vt),matmul(transpose(u),yy)/sv)
        if (exact_subset(a,yy,beta,yy-matmul(a,beta),b)) then
            out%status=detcov_singular; out%message='Numerically exact fit; no positive S-scale'; return
        end if
        if (present(col_indices)) then
            cols=col_indices
            if (any(cols<1).or.any(cols>p)) return
            do j=1,size(cols)
                if (count(cols==cols(j))>1) return
                if (maxval(a(:,cols(j)))==minval(a(:,cols(j)))) return
            end do
        else
            cols=pack([(j,j=1,p)],maxval(a,dim=1)>minval(a,dim=1))
        end if
        out%col_indices=cols
        k=size(cols)+merge(1,0,incl)
        if (k==0) then
            ! Upstream intercept-only special case: three response quantiles.
            ns=3
            allocate(ix(hs,ns),valid(ns),methods(ns),starts(p,ns+ne))
            ix=0; valid=.false.; methods='quantile'; starts=0.0_dp
            if (p==1.and.maxval(a(:,1))==minval(a(:,1))) then
                do i=1,ns
                    starts(1,i)=quantile(yy,0.25_dp*i)/a(1,1)
                end do
                valid=.true.
            end if
        else
            allocate(z(n,k))
            if (incl) z(:,1)=yy
            if (size(cols)>0) z(:,k-size(cols)+1:k)=a(:,cols)
            call detreg_start_indices(z,hs,ix,valid,methods)
            ns=size(valid); allocate(starts(p,ns+ne)); starts=0.0_dp
            do i=1,ns
                if (.not.valid(i)) cycle
                call solve_ls(a(ix(:,i),:),yy(ix(:,i)),starts(:,i),ok)
                valid(i)=ok
            end do
        end if
        nt=ns+ne
        if (ne>0) then
            do i=1,ne
                starts(:,ns+i)=start_params_extra(:,i)/coefscale
            end do
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(out%start_indices(hs,nt),out%start_valid(nt),out%start_methods(nt), &
            out%start_params(p,nt),out%candidate_params(p,nt),out%scale_all(nt), &
            out%start_scale(nt),out%start_iterations(nt))
        out%start_indices=0; out%start_indices(:,:ns)=ix
        out%start_valid=.true.; out%start_valid(:ns)=valid
        out%start_methods='extra'; out%start_methods(:ns)=methods
        out%start_params=nan; out%candidate_params=nan; out%scale_all=nan
        out%start_scale=nan; out%start_iterations=0
        bests=huge(1.0_dp); bestit=0
        do i=1,nt
            if (.not.out%start_valid(i)) cycle
            beta=starts(:,i)
            if (.not.all(ieee_is_finite(beta)).or.maxval(abs(beta))>1.0e100_dp) then
                out%start_valid(i)=.false.; cycle
            end if
            out%start_params(:,i)=beta*coefscale
            call residual_scale(yy-matmul(a,beta),c*c,b,s,ok)
            if (ok) out%start_scale(i)=s*ys
            call s_steps(a,yy,beta,s,c,b,ms,eps,it,conv,ok,exact)
            if (exact) then
                out%status=detcov_singular; out%message='Exact-fit subset; no positive minimum S-scale'; return
            end if
            out%start_valid(i)=ok; out%start_iterations(i)=it
            if (.not.ok) cycle
            out%scale_all(i)=s*ys; out%candidate_params(:,i)=beta*coefscale
            if (out%idx_best==0.or.s<bests*(1.0_dp-1.0e-12_dp)) then
                out%idx_best=i; bests=s; best=beta; bestit=it
            end if
        end do
        if (out%idx_best==0) then
            out%status=detcov_singular; out%message='No nonsingular start with positive robust residual scale'; return
        end if
        call s_steps(a,yy,best,s,c,b,mi,eps,it,conv,ok,exact)
        if (exact) then
            out%status=detcov_singular; out%message='Exact-fit subset during final refinement'; return
        end if
        if (.not.ok) then
            out%status=detcov_singular; out%message='Final S refinement failed'; return
        end if
        out%iterations=it+bestit; out%converged=conv
        r=yy-matmul(a,best); call biweight(r,s,c,v,w)
        out%params=best*coefscale; out%resid=r*ys; out%fittedvalues=matmul(a,best)*ys
        out%scale=s*ys; out%weights=w; out%rho_mean=sum(v*(3.0_dp-v*(3.0_dp-v)))/n
        if (.not.all(ieee_is_finite(out%params)).or..not.all(ieee_is_finite(out%resid)).or. &
            .not.all(ieee_is_finite(out%fittedvalues)).or..not.ieee_is_finite(out%scale).or.out%scale<=0.0_dp) then
            out%status=detcov_numerical; out%message='Unrepresentable estimate'; return
        end if
        ! H1 covariance from upstream RLMResults. Compute in normalized units.
        allocate(deriv(n),psi(n),invfac(p,p),invg(p,p),out%cov_params(p,p), &
            out%bse(p),out%zvalues(p),out%pvalues(p))
        out%cov_params=nan; out%bse=nan; out%zvalues=nan; out%pvalues=nan
        deriv=(1.0_dp-v)*(1.0_dp-5.0_dp*v)
        psi=sign(c*sqrt(v)*w,r)
        m=sum(deriv)/n
        if (abs(m)>sqrt(epsilon(1.0_dp))) then
            correction=1.0_dp+real(p,dp)/n*(sum((deriv-m)**2)/n)/(m*m)
            factor=correction*sqrt(sum(psi*psi)/(n-p))/abs(m)
            do j=1,p
                ! Factor of covariance: rows of V scaled by parameter units.
                ysc=s*coefscale(j)
                invfac(j,:)=ysc*factor*vt(:,j)/sv
            end do
            invg=matmul(invfac,transpose(invfac))
            if (all(ieee_is_finite(invg))) then
                do j=1,p
                    out%bse(j)=sqrt(invg(j,j))
                end do
                if (all(out%bse>0.0_dp)) then
                    out%cov_params=invg; out%zvalues=out%params/out%bse
                    out%pvalues=2.0_dp*normal_sf(abs(out%zvalues))
                    out%inference_valid=all(ieee_is_finite(out%pvalues))
                end if
            end if
        end if
        out%status=detcov_success; out%message='Success'
        if (.not.conv) out%message='Iteration limit reached'
    end function rlm_det_s

    function detreg_predict(self,x) result(y)
        class(rlm_det_s_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable :: y(:)
        if (.not.allocated(self%params)) then
            allocate(y(0)); return
        end if
        if (size(x,2)/=size(self%params).or.self%status/=detcov_success) then
            allocate(y(0)); return
        end if
        y=matmul(x,self%params)
    end function
    ! IRLS at the efficient M cutoff; optional updates use the *S* cutoff.
    subroutine mm_steps(a,y,beta,s,c,cs,b,adaptive,limit,tol,it,conv,ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(inout) :: beta(:)
        real(dp), intent(inout) :: s
        real(dp), intent(in) :: c
        real(dp), intent(in) :: cs
        real(dp), intent(in) :: b
        logical, intent(in) :: adaptive
        integer, intent(in) :: limit
        real(dp), intent(in) :: tol
        integer, intent(out) :: it
        logical, intent(out) :: conv
        logical, intent(out) :: ok
        real(dp) :: r(size(y)),newr(size(y)),v(size(y)),w(size(y)),next(size(beta)),ss,ds,db
        integer :: j
        conv=.false.; ok=.false.; it=0
        r=y-matmul(a,beta)
        if (adaptive) then
            if (exact_subset(a,y,beta,r,b)) return
            call residual_scale(r,cs*cs,b,s,ok)
            if (.not.ok) return
        end if
        do j=1,limit
            ok=.false.
            if (s<=tiny(1.0_dp)/c.or.s>huge(1.0_dp)/c) return
            call biweight(r,s,c,v,w)
            w=sqrt(w)
            call solve_ls(a*spread(w,2,size(beta)),y*w,next,ok)
            if (.not.ok) return
            if (.not.all(ieee_is_finite(next)).or.maxval(abs(next))>1.0e100_dp) then
                ok=.false.; return
            end if
            newr=y-matmul(a,next)
            ss=s
            if (adaptive) then
                if (exact_subset(a,y,next,newr,b)) then
                    ok=.false.; return
                end if
                call residual_scale(newr,cs*cs,b,ss,ok)
                if (.not.ok) return
                if (ss<=tiny(1.0_dp)/c.or.ss>huge(1.0_dp)/c) then
                    ok=.false.; return
                end if
            end if
            ds=abs(ss-s)/max(s,ss)
            db=maxval(abs(newr-r))/max(s,ss)
            r=newr; beta=next; s=ss; it=j
            if (max(db,ds)<=tol) then
                conv=.true.; exit
            end if
        end do
    end subroutine mm_steps

    function rlm_det_smm(y,x,efficiency,breakdown_point,scale_binding,h,maxiter,tol, &
                         s_maxiter,s_maxiter_step,col_indices,include_endog,start_params_extra, &
                         start_params,start_scale) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), optional, intent(in) :: efficiency
        real(dp), optional, intent(in) :: breakdown_point
        logical, optional, intent(in) :: scale_binding
        integer, optional, intent(in) :: h
        integer, optional, intent(in) :: maxiter
        real(dp), optional, intent(in) :: tol
        integer, optional, intent(in) :: s_maxiter
        integer, optional, intent(in) :: s_maxiter_step
        integer, optional, intent(in) :: col_indices(:)
        logical, optional, intent(in) :: include_endog
        real(dp), optional, intent(in) :: start_params_extra(:,:)
        real(dp), optional, intent(in) :: start_params(:)
        real(dp), optional, intent(in) :: start_scale
        type(rlm_det_smm_results) :: out
        real(dp), allocatable :: a(:,:),yy(:),xs(:),coefscale(:),u(:,:),vt(:,:),sv(:), &
            ini(:),beta(:),adapt(:),r(:),v(:),w(:),deriv(:),psi(:),invfac(:,:),invg(:,:)
        real(dp) :: eff,b,c,cs,eps,ys,s,sa,ss,nan,m,correction,factor,ysc
        integer :: n,p,j,mi,st
        logical :: ok,binding
        n=size(y); p=size(x,2); out%nobs=n; out%nparams=p; out%df_resid=n-p
        if (p<1.or.p>128.or.n<=p.or.size(x,1)/=n) then
            out%message='Require n>p, 1<=p<=128, and matching design'; return
        end if
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        eff=0.95_dp; b=0.5_dp; eps=1.0e-7_dp; mi=100; binding=.false.
        if (present(efficiency)) eff=efficiency
        if (present(breakdown_point)) b=breakdown_point
        if (present(tol)) eps=tol
        if (present(maxiter)) mi=maxiter
        if (present(scale_binding)) binding=scale_binding
        if (.not.ieee_is_finite(b).or..not.ieee_is_finite(eps).or..not.ieee_is_finite(eff)) return
        if (b<=0.0_dp.or.b>0.5_dp.or.eps<=0.0_dp.or.mi<1) return
        c=detmm_tuning(1,eff); cs=dets_tuning(1,b)
        if (.not.ieee_is_finite(c).or..not.ieee_is_finite(cs*cs)) then
            out%message='Invalid efficiency or breakdown point'; return
        end if
        out%efficiency=detmm_location_efficiency(1,c); out%tuning=c; out%scale_tuning=cs
        out%breakdown_point=b; out%scale_binding=binding
        if (present(start_params).neqv.present(start_scale)) then
            out%message='Provide both start_params and start_scale, or neither'; return
        end if
        allocate(a(n,p),yy(n),xs(p),coefscale(p),u(n,p),vt(p,p),sv(p),ini(p),beta(p),adapt(p),r(n),v(n),w(n))
        ys=maxval(abs(y)); xs=maxval(abs(x),dim=1)
        if (ys<=0.0_dp.or.any(xs<=0.0_dp)) then
            out%status=detcov_singular; out%message='Zero response or design column'; return
        end if
        yy=y/ys
        do j=1,p
            a(:,j)=x(:,j)/xs(j)
        end do
        coefscale=ys/xs
        if (.not.all(ieee_is_finite(coefscale)).or.any(coefscale<=0.0_dp)) then
            out%status=detcov_numerical; out%message='Unrepresentable coefficient units'; return
        end if
        call svd(a,u,sv,vt,st)
        if (st/=linalg_status_success.or.minval(sv)<=max(n,p)*epsilon(1.0_dp)*maxval(sv)) then
            out%status=detcov_singular; out%message='Rank deficient design'; return
        end if
        if (present(start_params)) then
            if (size(start_params)/=p.or..not.all(ieee_is_finite(start_params))) return
            if (.not.ieee_is_finite(start_scale).or.start_scale<=0.0_dp) return
            out%start_params=start_params; out%start_scale=start_scale
        else
            allocate(out%initial)
            out%initial=rlm_det_s(y,x,breakdown_point=b,h=h,maxiter=s_maxiter,maxiter_step=s_maxiter_step, &
                tol=eps,col_indices=col_indices,include_endog=include_endog,start_params_extra=start_params_extra)
            if (out%initial%status/=detcov_success) then
                out%status=out%initial%status; out%message='S stage: '//trim(out%initial%message); return
            end if
            out%start_params=out%initial%params; out%start_scale=out%initial%scale
        end if
        ini=out%start_params/coefscale; ss=out%start_scale/ys
        if (.not.all(ieee_is_finite(ini)).or.maxval(abs(ini))>1.0e100_dp.or. &
            .not.ieee_is_finite(ss).or.ss<=0.0_dp) then
            out%status=detcov_numerical; out%message='Unrepresentable starting values'; return
        end if
        r=yy-matmul(a,ini)
        if (ss>huge(1.0_dp)/c.or.ss<=tiny(1.0_dp)/c) then
            out%status=detcov_numerical; out%message='Unrepresentable starting cutoff'; return
        end if
        call biweight(r,ss,c,v,w)
        out%initial_rho_mean=sum(v*(3.0_dp-v*(3.0_dp-v)))/n
        beta=ini; s=ss
        call mm_steps(a,yy,beta,s,c,cs,b,.false.,mi,eps,out%fixed_iterations,out%fixed_converged,ok)
        if (.not.ok) then
            out%status=detcov_singular; out%message='Fixed-scale M refinement failed'; return
        end if
        out%fixed_params=beta*coefscale
        if (.not.all(ieee_is_finite(out%fixed_params))) then
            out%status=detcov_numerical; out%message='Fixed-scale coefficients out of range'; return
        end if
        out%scale=out%start_scale; out%converged=out%fixed_converged; out%iterations=out%fixed_iterations
        if (.not.binding) then
            out%adaptive_attempted=.true.; adapt=ini; sa=ss
            call mm_steps(a,yy,adapt,sa,c,cs,b,.true.,mi,eps,out%adaptive_iterations,out%adaptive_converged,ok)
            if (ok) then
                out%adaptive_scale=sa*ys; out%adaptive_params=adapt*coefscale
                ok=ieee_is_finite(out%adaptive_scale).and.out%adaptive_scale>0.0_dp.and. &
                    all(ieee_is_finite(out%adaptive_params))
            end if
            out%adaptive_valid=ok
            if (ok.and.out%adaptive_scale<out%start_scale) then
                out%used_adaptive=.true.; beta=adapt; s=sa
                out%scale=out%adaptive_scale; out%converged=out%adaptive_converged
                out%iterations=out%adaptive_iterations
            end if
        end if
        r=yy-matmul(a,beta); call biweight(r,s,c,v,w)
        out%params=beta*coefscale; out%resid=r*ys; out%fittedvalues=matmul(a,beta)*ys
        out%weights=w; out%rho_mean=sum(v*(3.0_dp-v*(3.0_dp-v)))/n
        if (.not.all(ieee_is_finite(out%params)).or..not.all(ieee_is_finite(out%resid)).or. &
            .not.all(ieee_is_finite(out%fittedvalues)).or..not.ieee_is_finite(out%scale).or.out%scale<=0.0_dp) then
            out%status=detcov_numerical; out%message='Unrepresentable estimate'; return
        end if
        ! RLM H1 inference with the efficient M norm and the selected scale.
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(deriv(n),psi(n),invfac(p,p),invg(p,p),out%cov_params(p,p), &
            out%bse(p),out%zvalues(p),out%pvalues(p))
        out%cov_params=nan; out%bse=nan; out%zvalues=nan; out%pvalues=nan
        deriv=(1.0_dp-v)*(1.0_dp-5.0_dp*v)
        psi=sign(c*sqrt(v)*w,r)
        m=sum(deriv)/n
        if (abs(m)>sqrt(epsilon(1.0_dp))) then
            correction=1.0_dp+real(p,dp)/n*(sum((deriv-m)**2)/n)/(m*m)
            factor=correction*sqrt(sum(psi*psi)/(n-p))/abs(m)
            do j=1,p
                ysc=s*coefscale(j)
                invfac(j,:)=ysc*factor*vt(:,j)/sv
            end do
            invg=matmul(invfac,transpose(invfac))
            if (all(ieee_is_finite(invg))) then
                do j=1,p
                    out%bse(j)=sqrt(invg(j,j))
                end do
                if (all(out%bse>0.0_dp)) then
                    out%cov_params=invg; out%zvalues=out%params/out%bse
                    out%pvalues=2.0_dp*normal_sf(abs(out%zvalues))
                    out%inference_valid=all(ieee_is_finite(out%pvalues))
                end if
            end if
        end if
        out%status=detcov_success; out%message='Success'
        if (.not.out%converged) out%message='Iteration limit reached'
    end function rlm_det_smm

    function detmmreg_predict(self,x) result(y)
        class(rlm_det_smm_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable :: y(:)
        if (.not.allocated(self%params)) then
            allocate(y(0)); return
        end if
        if (size(x,2)/=size(self%params).or.self%status/=detcov_success) then
            allocate(y(0)); return
        end if
        y=matmul(x,self%params)
    end function detmmreg_predict
end module statsmodels_resistant_linear_model
