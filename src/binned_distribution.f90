! SPDX-License-Identifier: MIT
! Continuous distribution estimation from grouped counts, following
! statsmodels.sandbox.distributions.estimators.fitbinned and fitbinnedgmm.
module statsmodels_binned_distribution
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_negative_inf, &
        ieee_positive_inf, ieee_quiet_nan
    use statsmodels_iv_gmm, only : dist_cdf_callback, dist_cdf_jacobian_callback
    use statsmodels_maximum_spacing, only : mps_logtails_callback, mps_logtails_jacobian_callback
    use scifort_math, only : expm1_safe
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_linalg, only : cholesky_lower
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: weight_floor=1.0e-10_dp
    public :: binned_distribution_fit, fitbinned, fitbinnedgmm, binned_distribution_results, binned_probabilities

    type :: binned_distribution_results
        integer :: status=1, iterations=0, first_step_iterations=0, nbins=0, k_params=0, df_gof=0
        integer(int64) :: nobs=0_int64
        logical :: converged=.false., covariance_valid=.false., gof_valid=.false., j_valid=.false.
        logical :: conditional=.false., weights_floored=.false., sparse_expected=.false.
        character(len=16) :: method='mle'
        character(len=160) :: message='Not fitted'
        real(dp), allocatable :: params(:), gradient(:), probability(:), log_probability(:), expected(:)
        real(dp), allocatable :: weights(:), preliminary_params(:), cov_params(:,:), bse(:)
        real(dp) :: objective=huge(1.0_dp), llf=0.0_dp, aic=0.0_dp, bic=0.0_dp
        real(dp) :: pearson=0.0_dp, deviance=0.0_dp, pearson_pvalue=0.0_dp, deviance_pvalue=0.0_dp
        real(dp) :: j_stat=0.0_dp, j_pvalue=0.0_dp
    end type
    interface fitbinned
        module procedure binned_distribution_fit
    end interface
contains
    logical function edges_ok(edges) result(ok)
        real(dp), intent(in) :: edges(:)
        integer :: m
        m=size(edges)
        ok=.false.
        if (m<2.or.any(ieee_is_nan(edges))) return
        if (any(edges(2:)<=edges(:m-1))) return
        if (.not.all(ieee_is_finite(edges(2:m-1)))) return
        ok=.true.
    end function

    logical function callbacks_ok(cdf,logtails,jacobian,logtails_jacobian) result(ok)
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        ok=present(cdf).neqv.present(logtails)
        if (present(jacobian).and..not.present(cdf)) ok=.false.
        if (present(logtails_jacobian).and..not.present(logtails)) ok=.false.
    end function

    subroutine raw_bins(b,edges,conditional,lp,d,ok,cdf,logtails,jacobian,logtails_jacobian,deriv)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: edges(:)
        logical, intent(in) :: conditional
        real(dp), intent(out) :: lp(:)       ! Log probabilities, including structural zeros
        real(dp), intent(out) :: d(:,:)      ! Derivatives of log probabilities
        logical, intent(out) :: ok
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        logical, intent(in) :: deriv
        real(dp) :: lc(size(edges)),ls(size(edges)),p(size(edges)),jc(size(edges),size(b)),js(size(edges),size(b))
        real(dp) :: hi,lo,z,v,lmax,lnorm,delta(size(b)),mean_d(size(b)),ni
        integer :: m,i,first,last
        logical :: lower,analytic
        ok=.false.; d=0.0_dp; ni=ieee_value(0.0_dp,ieee_negative_inf); lp=ni
        if (.not.all(ieee_is_finite(b))) return
        m=size(edges); first=1; last=m
        if (.not.ieee_is_finite(edges(1))) first=2
        if (.not.ieee_is_finite(edges(m))) last=m-1
        jc=0.0_dp; js=0.0_dp
        analytic=deriv.and.(present(jacobian).or.present(logtails_jacobian))
        if (present(cdf)) then
            p(1)=0.0_dp; p(m)=1.0_dp
            if (first<=last) then
                call cdf(b,edges(first:last),p(first:last))
                if (analytic) call jacobian(b,edges(first:last),jc(first:last,:))
            end if
            if (.not.all(ieee_is_finite(p))) return
            if (any(p<0.0_dp).or.any(p>1.0_dp).or.any(p(2:)<p(:m-1))) return
            if (analytic.and..not.all(ieee_is_finite(jc))) return
            do i=1,m-1
                v=p(i+1)-p(i)
                if (v>0.0_dp) then
                    lp(i)=log(v)
                    if (analytic) d(i,:)=(jc(i+1,:)-jc(i,:))/v
                else if (analytic) then
                    if (any(jc(i+1,:)/=jc(i,:))) return
                end if
            end do
        else
            lc(1)=ni; ls(1)=0.0_dp; lc(m)=0.0_dp; ls(m)=ni
            if (first<=last) then
                call logtails(b,edges(first:last),lc(first:last),ls(first:last))
                if (analytic) call logtails_jacobian(b,edges(first:last),jc(first:last,:),js(first:last,:))
            end if
            if (any(ieee_is_nan(lc)).or.any(ieee_is_nan(ls))) return
            if (any(lc>0.0_dp).or.any(ls>0.0_dp)) return
            if (any(abs(exp(lc)+exp(ls)-1.0_dp)>1.0e-9_dp)) return
            if (any(lc(2:)<lc(:m-1)).or.any(ls(2:)>ls(:m-1))) return
            do i=1,m-1
                lower=lc(i+1)<=ls(i)
                if (lower) then
                    hi=lc(i+1); lo=lc(i)
                else
                    hi=ls(i); lo=ls(i+1)
                end if
                if (hi==lo) cycle
                if (.not.ieee_is_finite(hi).or.lo>hi) return
                z=lo-hi; v=-expm1_safe(z)
                if (v<=0.0_dp) return
                lp(i)=hi+log(v)
                if (analytic) then
                    if (lower) then
                        delta=jc(i+1,:)
                        if (ieee_is_finite(lo).and.exp(z)>0.0_dp) &
                            delta=delta+exp(z)*(jc(i+1,:)-jc(i,:))/v
                    else
                        delta=js(i,:)
                        if (ieee_is_finite(lo).and.exp(z)>0.0_dp) &
                            delta=delta+exp(z)*(js(i,:)-js(i+1,:))/v
                    end if
                    d(i,:)=delta
                end if
            end do
        end if
        lmax=maxval(lp)
        if (.not.ieee_is_finite(lmax)) return
        lnorm=lmax+log(sum(exp(lp-lmax)))
        if (.not.conditional.and.abs(lnorm)>1.0e-10_dp) return
        ! Normalize to sum one. Conditional models use P(bin | recorded range).
        lp=lp-lnorm
        if (analytic) then
            if (.not.all(ieee_is_finite(d))) return
            mean_d=matmul(exp(lp),d)
            do i=1,m-1
                if (ieee_is_finite(lp(i))) d(i,:)=d(i,:)-mean_d
            end do
        end if
        ok=.true.
    end subroutine

    subroutine bin_derivatives(b,edges,conditional,lp,d,ok,cdf,logtails,jacobian,logtails_jacobian)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: edges(:)
        logical, intent(in) :: conditional
        real(dp), intent(out) :: lp(:)
        real(dp), intent(out) :: d(:,:)
        logical, intent(out) :: ok
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        real(dp) :: bt(size(b)),tmp(size(lp),size(b)),la(size(lp)),lb(size(lp)),lc(size(lp)),ld(size(lp)),h
        real(dp) :: mean_d(size(b))
        integer :: i,j,t
        logical :: oa,ob,oc,od,stable(size(lp))
        call raw_bins(b,edges,conditional,lp,d,ok,cdf,logtails,jacobian,logtails_jacobian,.true.)
        if (.not.ok.or.present(jacobian).or.present(logtails_jacobian)) return
        do j=1,size(b)
            h=epsilon(1.0_dp)**0.2_dp*max(1.0_dp,abs(b(j)))
            do t=1,20
                bt=b; bt(j)=b(j)+h
                call raw_bins(bt,edges,conditional,la,tmp,oa,cdf,logtails,deriv=.false.)
                bt(j)=b(j)-h
                call raw_bins(bt,edges,conditional,lb,tmp,ob,cdf,logtails,deriv=.false.)
                bt(j)=b(j)+2*h
                call raw_bins(bt,edges,conditional,lc,tmp,oc,cdf,logtails,deriv=.false.)
                bt(j)=b(j)-2*h
                call raw_bins(bt,edges,conditional,ld,tmp,od,cdf,logtails,deriv=.false.)
                if (oa.and.ob.and.oc.and.od) then
                    stable=(ieee_is_finite(lp).eqv.ieee_is_finite(la)).and. &
                        (ieee_is_finite(lp).eqv.ieee_is_finite(lb)).and. &
                        (ieee_is_finite(lp).eqv.ieee_is_finite(lc)).and. &
                        (ieee_is_finite(lp).eqv.ieee_is_finite(ld))
                    if (all(stable)) exit
                end if
                h=h*0.5_dp
            end do
            if (t>20) then
                ok=.false.; return
            end if
            do i=1,size(lp)
                if (ieee_is_finite(lp(i))) d(i,j)=(8*(la(i)-lb(i))-(lc(i)-ld(i)))/(12*h)
            end do
        end do
        ! Project numerical scores onto the sum-zero probability tangent.
        mean_d=matmul(exp(lp),d)
        do i=1,size(lp)
            if (ieee_is_finite(lp(i))) d(i,:)=d(i,:)-mean_d
        end do
        ok=all(ieee_is_finite(d))
    end subroutine

    subroutine binned_probabilities(beta,edges,prob,status,cdf,logtails,conditional,log_prob)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: edges(:)
        real(dp), intent(out) :: prob(:)
        integer, intent(out) :: status
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        logical, intent(in), optional :: conditional
        real(dp), intent(out), optional :: log_prob(:)
        real(dp) :: lp(size(prob)),d(size(prob),size(beta))
        logical :: ok,cond
        status=1; prob=ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(log_prob)) then
            log_prob=ieee_value(0.0_dp,ieee_quiet_nan)
            if (size(log_prob)/=size(prob)) return
        end if
        if (size(prob)/=size(edges)-1.or..not.edges_ok(edges)) return
        if (.not.callbacks_ok(cdf,logtails)) return
        cond=.false.
        if (present(conditional)) cond=conditional
        call raw_bins(beta,edges,cond,lp,d,ok,cdf,logtails,deriv=.false.)
        status=2
        if (.not.ok) return
        prob=exp(lp)
        if (present(log_prob)) log_prob=lp
        status=0
    end subroutine

    subroutine objective(b,edges,cond,freq,w,mle,f,g,lp,d,ok,cdf,logtails,jacobian,logtails_jacobian)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: edges(:)
        logical, intent(in) :: cond
        real(dp), intent(in) :: freq(:)    ! Empirical proportions
        real(dp), intent(in) :: w(:)
        logical, intent(in) :: mle
        real(dp), intent(out) :: f
        real(dp), intent(out) :: g(:)
        real(dp), intent(out) :: lp(:)
        real(dp), intent(out) :: d(:,:)
        logical, intent(out) :: ok
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        real(dp) :: p(size(lp)),r(size(lp))
        integer :: i
        f=huge(1.0_dp); g=0.0_dp
        call bin_derivatives(b,edges,cond,lp,d,ok,cdf,logtails,jacobian,logtails_jacobian)
        if (.not.ok) return
        if (any((freq>0.0_dp).and..not.ieee_is_finite(lp))) then
            ok=.false.; return
        end if
        if (mle) then
            f=0.0_dp
            do i=1,size(lp)
                if (freq(i)==0.0_dp) cycle
                f=f-freq(i)*lp(i)
                g=g-freq(i)*d(i,:)
            end do
        else
            p=exp(lp); r=p-freq
            f=sum(w*r*r); g=2.0_dp*matmul(w*r*p,d)
        end if
        ok=ieee_is_finite(f).and.all(ieee_is_finite(g))
    end subroutine

    subroutine optimize(b,edges,cond,freq,w,mle,sc,limit,tol,f,g,lp,d,iters,status,cdf,logtails,jacobian,logtails_jacobian)
        real(dp), intent(inout) :: b(:)
        real(dp), intent(in) :: edges(:)
        logical, intent(in) :: cond
        real(dp), intent(in) :: freq(:)
        real(dp), intent(in) :: w(:)
        logical, intent(in) :: mle
        real(dp), intent(in) :: sc(:)
        integer, intent(in) :: limit
        real(dp), intent(in) :: tol
        real(dp), intent(out) :: f
        real(dp), intent(out) :: g(:)
        real(dp), intent(out) :: lp(:)
        real(dp), intent(out) :: d(:,:)
        integer, intent(out) :: iters
        integer, intent(out) :: status
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        real(dp) :: bt(size(b)),gt(size(b)),ldt(size(lp)),dt(size(lp),size(b)),h(size(b),size(b)),eye(size(b),size(b))
        real(dp) :: p(size(b)),s(size(b)),y(size(b)),hy(size(b)),ft,descent,alpha,sy,yhy
        integer :: i,j,it,k
        logical :: ok,accepted
        k=size(b); iters=0; status=2
        eye=0.0_dp
        do i=1,k
            eye(i,i)=1.0_dp
        end do
        h=eye
        call objective(b,edges,cond,freq,w,mle,f,g,lp,d,ok,cdf,logtails,jacobian,logtails_jacobian)
        if (.not.ok) return
        status=3
        do it=1,limit
            if (maxval(abs(g*sc))<=tol) exit
            p=-matmul(h,g*sc); descent=dot_product(p,g*sc)
            if (.not.ieee_is_finite(descent).or.descent>=-1.0e-10_dp*sum((g*sc)**2)) then
                h=eye; p=-g*sc; descent=-sum((g*sc)**2)
            end if
            alpha=1.0_dp; accepted=.false.
            do j=1,60
                bt=b+alpha*p*sc
                call objective(bt,edges,cond,freq,w,mle,ft,gt,ldt,dt,ok,cdf,logtails,jacobian,logtails_jacobian)
                if (ok) then
                    if (ft<f+1.0e-4_dp*alpha*descent.or. &
                        (abs(ft-f)<=1.0e-13_dp*max(1.0_dp,abs(f)).and.maxval(abs(g*sc))<1.0e-5_dp.and. &
                        maxval(abs(gt*sc))<0.99_dp*maxval(abs(g*sc)))) then
                        accepted=.true.; exit
                    end if
                end if
                alpha=alpha*0.5_dp
            end do
            if (.not.accepted) exit
            s=(bt-b)/sc; y=(gt-g)*sc; sy=dot_product(s,y)
            if (sy>1.0e-12_dp*norm2(s)*norm2(y).and.sy>tiny(sy)) then
                hy=matmul(h,y); yhy=dot_product(y,hy)
                do j=1,k
                    h(:,j)=h(:,j)+((1+yhy/sy)*s*s(j)-hy*s(j)-s*hy(j))/sy
                end do
            else
                h=eye
            end if
            b=bt; f=ft; g=gt; lp=ldt; d=dt; iters=it
        end do
        if (maxval(abs(g*sc))<=tol) status=0
    end subroutine

    subroutine invert_info(a,inv,ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: inv(:,:)
        logical, intent(out) :: ok
        real(dp) :: l(size(a,1),size(a,1)),scaled(size(a,1),size(a,1)),sc(size(a,1)),x(size(a,1))
        integer :: n,i,j,status
        n=size(a,1); ok=.false.
        if (.not.all(ieee_is_finite(a))) return
        do i=1,n
            if (a(i,i)<=0.0_dp) return
            sc(i)=sqrt(a(i,i))
        end do
        do j=1,n
            scaled(:,j)=a(:,j)/sc/sc(j)
        end do
        call cholesky_lower(scaled,l,status)
        if (status/=0) return
        do i=1,n
            if (l(i,i)<sqrt(1.0e-13_dp)) return
        end do
        do j=1,n
            x=0.0_dp; x(j)=1.0_dp
            do i=1,n
                x(i)=(x(i)-dot_product(l(i,:i-1),x(:i-1)))/l(i,i)
            end do
            do i=n,1,-1
                x(i)=(x(i)-dot_product(l(i+1:,i),x(i+1:)))/l(i,i)
            end do
            inv(:,j)=x/sc/sc(j)
        end do
        inv=0.5_dp*(inv+transpose(inv)); ok=all(ieee_is_finite(inv))
    end subroutine

    function binned_distribution_fit(freq,edges,start,cdf,logtails,jacobian,logtails_jacobian,method,conditional, &
                                     maxiter,tol,parameter_scale) result(res)
        integer, intent(in) :: freq(:)
        real(dp), intent(in) :: edges(:)
        real(dp), intent(in) :: start(:)
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        character(len=*), intent(in), optional :: method
        logical, intent(in), optional :: conditional
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: parameter_scale(:)
        type(binned_distribution_results) :: res
        real(dp), allocatable :: b(:),sc(:),obs(:),w(:),p(:),lp(:),g(:),d(:,:),a(:,:),ai(:,:),meat(:,:),v(:,:),q(:)
        real(dp) :: f,tolerance,n,z,pearson_term,ni,delta
        integer :: m,k,i,j,limit,status,active
        logical :: mle,ok,complete
        m=size(freq); k=size(start); res%nbins=m; res%k_params=k
        res%message='Invalid counts, edges, parameter vector, or callback interface'
        if (m/=size(edges)-1.or.k<1.or.m<=k.or.any(freq<0).or..not.edges_ok(edges)) return
        if (.not.all(ieee_is_finite(start)).or..not.callbacks_ok(cdf,logtails,jacobian,logtails_jacobian)) return
        res%nobs=sum(int(freq,int64)); n=real(res%nobs,dp)
        if (res%nobs<=int(k,int64)) return
        if (present(conditional)) res%conditional=conditional
        if (present(method)) then
            if (len_trim(method)>len(res%method)) return
            res%method=method
        end if
        select case(res%method)
        case('mle','identity','optimal','legacy')
        case default
            res%message='Method must be mle, identity, optimal or legacy'; return
        end select
        mle=res%method=='mle'
        limit=500; tolerance=1.0e-9_dp; sc=max(1.0_dp,abs(start))
        if (present(maxiter)) limit=maxiter
        if (present(tol)) tolerance=tol
        if (present(parameter_scale)) then
            if (size(parameter_scale)/=k) return
            sc=parameter_scale
        end if
        res%message='Invalid optimizer controls'
        if (limit<1.or..not.ieee_is_finite(tolerance).or.tolerance<=0.0_dp) return
        if (.not.all(ieee_is_finite(sc)).or.any(sc<=0.0_dp)) return
        b=start; obs=real(freq,dp)/n
        allocate(w(m),p(m),lp(m),g(k),d(m,k),a(k,k),ai(k,k),meat(k,k),v(m,k),q(k))
        w=1.0_dp
        if (res%method=='legacy') w=obs
        call optimize(b,edges,res%conditional,obs,w,mle,sc,limit,tolerance,f,g,lp,d,res%iterations,status, &
            cdf,logtails,jacobian,logtails_jacobian)
        if (res%method=='optimal'.and.status==0) then
            res%preliminary_params=b; res%first_step_iterations=res%iterations
            p=exp(lp); res%weights_floored=any((p<weight_floor).and.ieee_is_finite(lp))
            w=1.0_dp/max(p,weight_floor)
            where (.not.ieee_is_finite(lp)) w=0.0_dp
            call optimize(b,edges,res%conditional,obs,w,.false.,sc,limit,tolerance,f,g,lp,d,res%iterations,status, &
                cdf,logtails,jacobian,logtails_jacobian)
        end if
        res%status=status; res%message='Invalid starting bin probabilities or derivatives'
        if (status==2) return
        res%params=b; res%gradient=g; res%objective=f; res%log_probability=lp; p=exp(lp)
        res%probability=p; res%expected=n*p
        if (.not.mle) res%weights=w
        res%converged=status==0; res%message='Iteration limit or line search failure'
        if (.not.res%converged) return
        res%message='Converged'; res%status=0
        ni=ieee_value(0.0_dp,ieee_negative_inf)
        res%llf=log_gamma(n+1.0_dp)-sum(log_gamma(real(freq,dp)+1.0_dp))
        complete=.true.
        res%pearson=0.0_dp; res%deviance=0.0_dp
        active=count(ieee_is_finite(lp)); res%df_gof=active-1-k
        res%sparse_expected=any(ieee_is_finite(lp).and.res%expected<5.0_dp)
        do i=1,m
            if (freq(i)>0) then
                if (.not.ieee_is_finite(lp(i))) then
                    complete=.false.; exit
                end if
                res%llf=res%llf+real(freq(i),dp)*lp(i)
                res%deviance=res%deviance+2.0_dp*real(freq(i),dp)*(log(obs(i))-lp(i))
                delta=abs(obs(i)-p(i))
                pearson_term=0.0_dp
                if (delta>0.0_dp) then
                    z=2.0_dp*log(delta)-lp(i)+log(n)
                    if (z>=log(huge(1.0_dp))) then
                        pearson_term=ieee_value(0.0_dp,ieee_positive_inf)
                    else
                        pearson_term=exp(z)
                    end if
                end if
            else
                pearson_term=res%expected(i)
            end if
            res%pearson=res%pearson+pearson_term
        end do
        if (.not.complete) then
            ! Avoid presenting a partial likelihood or goodness-of-fit statistic.
            res%llf=ni; res%pearson=ieee_value(0.0_dp,ieee_quiet_nan); res%deviance=res%pearson
        else
            res%pearson=max(0.0_dp,res%pearson); res%deviance=max(0.0_dp,res%deviance)
        end if
        if (mle) then
            res%aic=-2.0_dp*res%llf+2*k; res%bic=-2.0_dp*res%llf+k*log(n)
            ! Expected Fisher information, using the derivative of log p.
            do j=1,k
                v(:,j)=sqrt(p)*d(:,j)
            end do
            a=matmul(transpose(v),v)
            call invert_info(a,ai,ok)
            if (ok) ai=ai/n
        else
            ! Multinomial sandwich: D^T W D and D^T W (diag(p)-p*p^T) W D.
            do j=1,k
                v(:,j)=p*d(:,j)*sqrt(w)
            end do
            a=matmul(transpose(v),v)
            call invert_info(a,ai,ok)
            if (ok) then
                do j=1,k
                    v(:,j)=p*d(:,j)*w
                end do
                q=matmul(p,v)
                do i=1,m
                    v(i,:)=sqrt(p(i))*(v(i,:)-q)
                end do
                meat=matmul(transpose(v),v)
                ai=matmul(ai,matmul(meat,ai))/n
            end if
        end if
        if (ok.and.active>k) then
            if (all(ieee_is_finite(ai))) then
                if (all([(ai(i,i)>0.0_dp,i=1,k)])) then
                    res%cov_params=0.5_dp*(ai+transpose(ai)); res%bse=[(sqrt(ai(i,i)),i=1,k)]
                    res%covariance_valid=.true.
                end if
            end if
        end if
        ! Standard chi-square calibration requires an asymptotically efficient fit.
        if (res%method=='optimal') res%j_stat=n*f
        if (complete.and.res%covariance_valid.and.res%df_gof>0.and. &
            (mle.or.(res%method=='optimal'.and..not.res%weights_floored))) then
            res%pearson_pvalue=gammaincc(0.5_dp*res%df_gof,0.5_dp*res%pearson)
            res%deviance_pvalue=gammaincc(0.5_dp*res%df_gof,0.5_dp*res%deviance)
            res%gof_valid=ieee_is_finite(res%pearson_pvalue).and.ieee_is_finite(res%deviance_pvalue)
            if (res%method=='optimal') then
                res%j_pvalue=gammaincc(0.5_dp*res%df_gof,0.5_dp*res%j_stat)
                res%j_valid=ieee_is_finite(res%j_pvalue)
            end if
        end if
    end function

    function fitbinnedgmm(freq,edges,start,cdf,logtails,jacobian,logtails_jacobian,weight_method,conditional, &
                          maxiter,tol,parameter_scale) result(res)
        integer, intent(in) :: freq(:)
        real(dp), intent(in) :: edges(:)
        real(dp), intent(in) :: start(:)
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        character(len=*), intent(in), optional :: weight_method
        logical, intent(in), optional :: conditional
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: parameter_scale(:)
        type(binned_distribution_results) :: res
        character(len=:), allocatable :: method
        method='optimal'
        if (present(weight_method)) method=weight_method
        if (method=='mle') then
            res%message='GMM weight method must be optimal, identity or legacy'; return
        end if
        res=binned_distribution_fit(freq,edges,start,cdf,logtails,jacobian,logtails_jacobian,method,conditional, &
            maxiter,tol,parameter_scale)
    end function
end module statsmodels_binned_distribution
