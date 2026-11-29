! SPDX-License-Identifier: MIT
! Natural cubic smoothing splines, inspired by the commented-out spline
! classes in statsmodels.sandbox.nonparametric.smoothers. Independent
! implementation of the Reinsch Q/R formulation and banded selected inverse.
module statsmodels_smoothing_spline
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, &
        ieee_quiet_nan, ieee_positive_inf
    use scifort_normal, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter, public :: spline_success=0, spline_invalid=1, spline_numerical=2, spline_budget=3
    public :: smoothing_spline_fit, smoothing_spline_results, smoothing_spline_prediction

    type :: smoothing_spline_prediction
        real(dp), allocatable :: mean(:), derivative(:), second_derivative(:), variance(:), stderr(:), lower(:), upper(:)
        integer, allocatable :: point_status(:)
        integer :: status=spline_invalid
    end type

    type :: smoothing_spline_results
        integer :: status=spline_invalid, nobs=0, nknots=0, evaluations=0
        logical :: converged=.false.
        character(len=12) :: selection='fixed'
        real(dp) :: penalty=0.0_dp, normalized_penalty=0.0_dp, effective_df=0.0_dp, trace_s2=0.0_dp, &
            df_resid=0.0_dp, weighted_rss=0.0_dp, gcv=0.0_dp, sigma2=0.0_dp
        real(dp), allocatable :: knots(:), knot_values(:), fittedvalues(:), resid(:), leverage(:)
        real(dp), private :: origin=0.0_dp, scale=1.0_dp, weight_scale=1.0_dp, noise=0.0_dp, &
            rscale=0.0_dp, bscale=0.0_dp, zmean=0.0_dp, zss=0.0_dp
        logical, private :: linear=.false.
        real(dp), allocatable, private :: z(:), w(:), q(:,:), chol(:,:), second(:), xtrain(:)
    contains
        procedure :: predict => spline_predict
    end type

    type :: spline_workspace
        integer :: n=0, m=0, nobs=0
        real(dp) :: within=0.0_dp, zmean=0.0_dp, zss=0.0_dp, ymean=0.0_dp, slope=0.0_dp
        real(dp), allocatable :: z(:), w(:), y(:), q(:,:), r(:,:), b(:,:), rhs(:), line(:)
    end type
contains
    pure real(dp) function nanval() result(v)
        v=ieee_value(0.0_dp,ieee_quiet_nan)
    end function

    pure real(dp) function infval() result(v)
        v=ieee_value(0.0_dp,ieee_positive_inf)
    end function

    ! Stable bottom-up merge sort of the indices, retaining order at ties.
    subroutine sort_indices(x,idx)
        real(dp), intent(in) :: x(:)
        integer, intent(inout) :: idx(:)
        integer :: temp(size(idx)), n, width, left, mid, right, i,j,k
        n=size(idx)
        width=1
        do while (width<n)
            left=1
            do while (left<=n)
                mid=min(left+width,n+1)
                right=min(mid+width,n+1)
                i=left
                j=mid
                do k=left,right-1
                    if (i>=mid) then
                        temp(k)=idx(j); j=j+1
                    else if (j>=right) then
                        temp(k)=idx(i); i=i+1
                    else if (x(idx(i))<=x(idx(j))) then
                        temp(k)=idx(i); i=i+1
                    else
                        temp(k)=idx(j); j=j+1
                    end if
                end do
                left=right
            end do
            idx=temp
            if (width>n/2) exit
            width=2*width
        end do
    end subroutine

    ! Lower symmetric band storage: a(d,j)=A(j+d,j), d=0,1,2.
    subroutine factor_band(a,l,ok,da,dl)
        real(dp), intent(in) :: a(0:,:)
        real(dp), intent(out) :: l(0:,:)
        logical, intent(out) :: ok
        real(dp), intent(in), optional :: da(0:,:)
        real(dp), intent(out), optional :: dl(0:,:)
        integer :: n,i,j,k
        real(dp) :: t,dt
        logical :: deriv
        n=size(a,2)
        l=0.0_dp
        deriv=present(da).and.present(dl)
        if (deriv) dl=0.0_dp
        ok=.false.
        do j=1,n
            t=a(0,j)
            if (deriv) dt=da(0,j)
            do k=max(1,j-2),j-1
                t=t-l(j-k,k)**2
                if (deriv) dt=dt-2.0_dp*l(j-k,k)*dl(j-k,k)
            end do
            if (.not.ieee_is_finite(t).or.t<=0.0_dp) return
            l(0,j)=sqrt(t)
            if (deriv) dl(0,j)=dt/(2.0_dp*l(0,j))
            do i=j+1,min(n,j+2)
                t=a(i-j,j)
                if (deriv) dt=da(i-j,j)
                do k=max(1,i-2),j-1
                    t=t-l(i-k,k)*l(j-k,k)
                    if (deriv) dt=dt-dl(i-k,k)*l(j-k,k)-l(i-k,k)*dl(j-k,k)
                end do
                l(i-j,j)=t/l(0,j)
                if (deriv) dl(i-j,j)=(dt-l(i-j,j)*dl(0,j))/l(0,j)
            end do
        end do
        ok=all(ieee_is_finite(l))
        if (deriv) ok=ok.and.all(ieee_is_finite(dl))
    end subroutine

    subroutine solve_band(l,x)
        real(dp), intent(in) :: l(0:,:)
        real(dp), intent(inout) :: x(:)
        integer :: j,k,n
        n=size(x)
        do j=1,n
            do k=max(1,j-2),j-1
                x(j)=x(j)-l(j-k,k)*x(k)
            end do
            x(j)=x(j)/l(0,j)
        end do
        do j=n,1,-1
            do k=j+1,min(n,j+2)
                x(j)=x(j)-l(k-j,j)*x(k)
            end do
            x(j)=x(j)/l(0,j)
        end do
    end subroutine

    ! Takahashi selected inverse. Differentiating the recurrence yields
    ! selected entries of -A^{-1} dA A^{-1}, still in linear time.
    subroutine selected_inverse(l,s,dl,ds)
        real(dp), intent(in) :: l(0:,:)
        real(dp), intent(out) :: s(0:,:)
        real(dp), intent(in), optional :: dl(0:,:)
        real(dp), intent(out), optional :: ds(0:,:)
        integer :: n,i,j,k,u,v
        real(dp) :: t,dt
        logical :: deriv
        n=size(l,2)
        s=0.0_dp
        deriv=present(dl).and.present(ds)
        if (deriv) ds=0.0_dp
        do i=n,1,-1
            do j=i+1,min(n,i+2)
                t=0.0_dp
                dt=0.0_dp
                do k=i+1,min(n,i+2)
                    u=min(j,k); v=abs(j-k)
                    t=t-l(k-i,i)*s(v,u)
                    if (deriv) dt=dt-dl(k-i,i)*s(v,u)-l(k-i,i)*ds(v,u)
                end do
                s(j-i,i)=t/l(0,i)
                if (deriv) ds(j-i,i)=(dt-s(j-i,i)*dl(0,i))/l(0,i)
            end do
            t=1.0_dp/l(0,i)
            if (deriv) dt=-dl(0,i)/l(0,i)**2
            do k=i+1,min(n,i+2)
                t=t-l(k-i,i)*s(k-i,i)
                if (deriv) dt=dt-dl(k-i,i)*s(k-i,i)-l(k-i,i)*ds(k-i,i)
            end do
            s(0,i)=t/l(0,i)
            if (deriv) ds(0,i)=(dt-s(0,i)*dl(0,i))/l(0,i)
        end do
    end subroutine

    pure real(dp) function band_trace(a,b) result(t)
        real(dp), intent(in) :: a(0:,:)
        real(dp), intent(in) :: b(0:,:)
        t=sum(a(0,:)*b(0,:))+2.0_dp*sum(a(1:,:)*b(1:,:))
    end function

    subroutine qmult(q,c,y)
        real(dp), intent(in) :: q(:,:)
        real(dp), intent(in) :: c(:)
        real(dp), intent(out) :: y(:)
        integer :: j
        y=0.0_dp
        do j=1,size(c)
            y(j:j+2)=y(j:j+2)+q(:,j)*c(j)
        end do
    end subroutine

    subroutine prepare(x,y,w,ws,fit,group,ok)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: w(:)
        type(spline_workspace), intent(out) :: ws
        type(smoothing_spline_results), intent(inout) :: fit
        integer, intent(out) :: group(:)
        logical, intent(out) :: ok
        integer, allocatable :: idx(:)
        real(dp), allocatable :: z(:),yy(:),ww(:),h(:)
        integer :: n,g,i,j,k,u,d
        real(dp) :: a,t
        ok=.false.
        n=count(w>0.0_dp)
        ws%nobs=n
        if (n<2) return
        fit%weight_scale=maxval(w)
        if (any(w>0.0_dp.and.w/fit%weight_scale==0.0_dp)) return
        allocate(idx(n),z(n),yy(n),ww(n))
        idx=pack([(i,i=1,size(x))],w>0.0_dp)
        call sort_indices(x,idx)
        group=0
        g=0
        do j=1,n
            i=idx(j)
            if (g==0) then
                g=1; z(g)=x(i); yy(g)=y(i); ww(g)=w(i)/fit%weight_scale
            else if (x(i)/=z(g)) then
                g=g+1; z(g)=x(i); yy(g)=y(i); ww(g)=w(i)/fit%weight_scale
            else
                a=w(i)/fit%weight_scale
                t=ww(g)+a
                yy(g)=yy(g)+(a/t)*(y(i)-yy(g))
                ww(g)=t
            end if
            group(i)=g
        end do
        if (g<2.or.any(ww(:g)<=0.0_dp)) return
        fit%origin=z(1)
        fit%scale=z(g)-z(1)
        if (.not.ieee_is_finite(fit%scale).or.fit%scale<=0.0_dp) return
        fit%knots=z(:g)
        ws%n=g; ws%m=g-2
        ws%z=(z(:g)-fit%origin)/fit%scale
        ws%w=ww(:g); ws%y=yy(:g)
        h=ws%z(2:)-ws%z(:g-1)
        if (any(h<=0.0_dp)) return
        do j=1,n
            i=idx(j)
            ws%within=ws%within+(w(i)/fit%weight_scale)*(y(i)-ws%y(group(i)))**2
        end do
        a=sum(ws%w)
        ws%zmean=sum(ws%w*ws%z)/a
        ws%ymean=sum(ws%w*ws%y)/a
        ws%zss=sum(ws%w*(ws%z-ws%zmean)**2)
        if (ws%zss<=0.0_dp) return
        ws%slope=sum(ws%w*(ws%z-ws%zmean)*(ws%y-ws%ymean))/ws%zss
        ws%line=ws%ymean+ws%slope*(ws%z-ws%zmean)
        allocate(ws%q(3,g-2),ws%r(0:2,g-2),ws%b(0:2,g-2),ws%rhs(g-2))
        ws%r=0.0_dp; ws%b=0.0_dp
        do j=1,g-2
            ws%q(:,j)=[1.0_dp/h(j),-1.0_dp/h(j)-1.0_dp/h(j+1),1.0_dp/h(j+1)]
            ws%r(0,j)=(h(j)+h(j+1))/3.0_dp
            if (j<g-2) ws%r(1,j)=h(j+1)/6.0_dp
            ws%rhs(j)=(ws%y(j+2)-ws%y(j+1))/h(j+1)-(ws%y(j+1)-ws%y(j))/h(j)
        end do
        do j=1,g-2
            do d=0,min(2,g-2-j)
                k=j+d
                do u=k,j+2
                    ws%b(d,j)=ws%b(d,j)+ws%q(u-j+1,j)*ws%q(u-k+1,k)/ws%w(u)
                end do
            end do
        end do
        ok=all(ieee_is_finite(ws%b)).and.all(ieee_is_finite(ws%rhs)).and.all(ieee_is_finite(ws%line)) &
            .and.ieee_is_finite(ws%within)
    end subroutine

    ! Work on the normalized domain. Divide the system by max(1,lambda)
    ! to avoid overflow when a very large smoothing penalty is requested.
    subroutine evaluate(ws,lambda,df,rss,score,ok,fit,hat)
        type(spline_workspace), intent(in) :: ws
        real(dp), intent(in) :: lambda
        real(dp), intent(out) :: df
        real(dp), intent(out) :: rss
        real(dp), intent(out) :: score
        logical, intent(out) :: ok
        type(smoothing_spline_results), intent(inout), optional :: fit
        real(dp), intent(out), optional :: hat(:)
        real(dp), allocatable :: a(:,:),l(:,:),s(:,:),dl(:,:),ds(:,:),c(:),delta(:)
        real(dp) :: rs,bs,v,df2,t,gap,rdf
        integer :: n,m,i,j,k
        logical :: differentiate_b
        n=ws%n; m=ws%m
        df=nanval(); rss=infval(); score=infval(); ok=.false.
        if (m==0.or..not.ieee_is_finite(lambda)) then
            if (ieee_is_nan(lambda).or.lambda<0.0_dp) return
            df=2.0_dp; df2=2.0_dp
            gap=real(ws%nobs,dp)-df
            rss=ws%within+sum(ws%w*(ws%y-ws%line)**2)
            if (present(fit)) then
                fit%linear=.true.; fit%knot_values=ws%line
                allocate(fit%second(n)); fit%second=0.0_dp
                fit%trace_s2=df2
                fit%df_resid=real(ws%nobs,dp)-2.0_dp
            end if
            if (present(hat)) hat=ws%w*(1.0_dp/sum(ws%w)+(ws%z-ws%zmean)**2/ws%zss)
        else
            if (lambda<0.0_dp) return
            rs=1.0_dp/max(1.0_dp,lambda)
            bs=lambda/max(1.0_dp,lambda)
            allocate(a(0:2,m),l(0:2,m),s(0:2,m),c(m),delta(n))
            a=rs*ws%r+bs*ws%b
            if (present(fit)) then
                allocate(dl(0:2,m),ds(0:2,m))
                differentiate_b=bs*maxval(ws%b(0,:))<=rs*maxval(ws%r(0,:))
                if (differentiate_b) then
                    call factor_band(a,l,ok,bs*ws%b,dl)
                else
                    call factor_band(a,l,ok,rs*ws%r,dl)
                end if
            else
                call factor_band(a,l,ok)
            end if
            if (.not.ok) return
            ok=.false.
            c=ws%rhs
            call solve_band(l,c)
            if (present(fit)) then
                call selected_inverse(l,s,dl,ds)
            else
                call selected_inverse(l,s)
            end if
            if (.not.all(ieee_is_finite(s)).or..not.all(ieee_is_finite(c))) return
            df=2.0_dp+rs*band_trace(s,ws%r)
            if (df<2.0_dp-1.0e-6_dp.or.df>real(n,dp)+1.0e-6_dp) return
            df=max(2.0_dp,min(real(n,dp),df))
            gap=real(ws%nobs,dp)-df
            if (df>0.5_dp*(real(n,dp)+2.0_dp)) then
                gap=real(ws%nobs-n,dp)+bs*band_trace(s,ws%b)
                df=max(2.0_dp,min(real(n,dp),real(ws%nobs,dp)-gap))
            end if
            call qmult(ws%q,bs*c,delta)
            delta=delta/ws%w
            rss=ws%within+sum(ws%w*delta**2)
            if (present(fit)) then
                if (differentiate_b) then
                    ! Direct residual trace avoids subtracting two almost
                    ! equal effective degrees of freedom near interpolation.
                    rdf=real(ws%nobs-n,dp)-bs*band_trace(ds,ws%b)
                    df2=rdf-real(ws%nobs,dp)+2.0_dp*df
                else
                    df2=2.0_dp-rs*band_trace(ds,ws%r)
                    rdf=real(ws%nobs,dp)-2.0_dp*df+df2
                end if
                if (.not.ieee_is_finite(rdf).or.rdf< -1.0e-6_dp) return
                fit%df_resid=max(0.0_dp,rdf)
                if (.not.ieee_is_finite(df2)) return
                if (df2<2.0_dp-1.0e-6_dp.or.df2>df+1.0e-6_dp) return
                fit%trace_s2=max(2.0_dp,min(df,df2))
                fit%linear=.false.; fit%rscale=rs; fit%bscale=bs; fit%chol=l
                fit%knot_values=ws%y-delta
                allocate(fit%second(n)); fit%second=0.0_dp; fit%second(2:n-1)=rs*c
            end if
            if (present(hat)) then
                do i=1,n
                    v=0.0_dp
                    do j=max(1,i-2),min(m,i)
                        t=ws%q(i-j+1,j)
                        v=v+t*t*s(0,j)
                        do k=j+1,min(m,i)
                            v=v+2.0_dp*t*ws%q(i-k+1,k)*s(k-j,j)
                        end do
                    end do
                    hat(i)=1.0_dp-bs*v/ws%w(i)
                end do
                if (any(hat< -1.0e-5_dp).or.any(hat>1.0_dp+1.0e-5_dp)) return
                hat=max(0.0_dp,min(1.0_dp,hat))
                if (abs(sum(hat)-df)>1.0e-5_dp*max(1.0_dp,df)) return
            end if
        end if
        if (gap>sqrt(tiny(1.0_dp))) score=(rss/gap)*(real(ws%nobs,dp)/gap)
        ok=ieee_is_finite(rss)
    end subroutine

    function smoothing_spline_fit(x,y,penalty,weights,target_df,tol,max_iter,log_penalty_bounds) result(fit)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in), optional :: penalty
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: target_df
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: log_penalty_bounds(2)
        type(smoothing_spline_results) :: fit
        type(spline_workspace) :: ws
        real(dp), allocatable :: w(:),hat(:)
        integer, allocatable :: group(:)
        integer, parameter :: ng=81
        real(dp), parameter :: gold=0.6180339887498948482_dp
        real(dp) :: lam,df,rss,score,base,lower,upper,tolerance,offset,lg,grid(ng),scores(ng), &
            best,t1,t2,s1,s2,mid,goal,dflo,dfhi,err,besterr,lo,hi,localbest,locallam
        real(dp) :: dummy(3)
        integer :: n,i,j,budget,ib
        logical :: ok,valid,done,localdone
        n=size(x)
        if (n<2.or.size(y)/=n) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(y))) return
        if (present(penalty).and.present(target_df)) return
        allocate(w(n),group(n)); w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=n) return
            w=weights
        end if
        if (.not.all(ieee_is_finite(w)).or.any(w<0.0_dp)) return
        tolerance=1.0e-7_dp; budget=100
        if (present(tol)) tolerance=tol
        if (present(max_iter)) budget=max_iter
        if (.not.ieee_is_finite(tolerance).or.tolerance<=0.0_dp.or.budget<1) return
        call prepare(x,y,w,ws,fit,group,ok)
        if (.not.ok) return
        fit%nobs=ws%nobs; fit%nknots=ws%n
        fit%z=ws%z; fit%w=ws%w; fit%q=ws%q; fit%zmean=ws%zmean; fit%zss=ws%zss
        fit%xtrain=x
        ! lambda_normalized = lambda_original/(range**3 * max(weight)).
        offset=3.0_dp*log(fit%scale)+log(fit%weight_scale)
        done=.true.
        if (present(penalty)) then
            if (ieee_is_nan(penalty).or.penalty<0.0_dp) return
            if (.not.ieee_is_finite(penalty).or.penalty==0.0_dp) then
                lam=penalty
            else
                lg=log(penalty)-offset
                if (lg>log(huge(1.0_dp))) return
                lam=exp(lg)
            end if
        else
            base=0.0_dp
            if (ws%m>0) base=log(maxval(ws%r(0,:)))-log(maxval(ws%b(0,:)))
            lower=max(-700.0_dp,base-24.0_dp); upper=min(700.0_dp,base+32.0_dp)
            if (present(log_penalty_bounds)) then
                if (.not.all(ieee_is_finite(log_penalty_bounds))) return
                lower=log_penalty_bounds(1); upper=log_penalty_bounds(2)
            end if
            if (lower>=upper.or.lower< -700.0_dp.or.upper>700.0_dp) return
            if (present(target_df)) then
                fit%selection='target_df'; goal=target_df
                if (.not.ieee_is_finite(goal).or.goal<2.0_dp.or.goal>real(ws%n,dp)) return
                if (goal==2.0_dp) then
                    lam=infval()
                else if (goal==real(ws%n,dp)) then
                    lam=0.0_dp
                else
                    done=.false.; besterr=huge(1.0_dp); lam=0.0_dp
                    lo=lower; hi=upper
                    do i=1,budget
                        if (i==1) then
                            mid=lo
                        else if (i==2) then
                            mid=hi
                        else
                            mid=0.5_dp*(lo+hi)
                        end if
                        call evaluate(ws,exp(mid),df,rss,score,ok)
                        fit%evaluations=fit%evaluations+1
                        if (ok) then
                            err=abs(df-goal)
                            if (err<besterr) then
                                besterr=err; lam=exp(mid)
                            end if
                            if (err<=tolerance*max(1.0_dp,goal)) then
                                done=.true.; exit
                            end if
                        end if
                        if (i==1) then
                            if (.not.ok) exit
                            dflo=df
                            if (dflo<goal) exit
                        else if (i==2) then
                            if (ok) then
                                dfhi=df
                                if (dfhi>goal) exit
                            end if
                        else
                            if (.not.ok) then
                                hi=mid
                            else if (df>goal) then
                                lo=mid
                            else
                                hi=mid
                            end if
                        end if
                    end do
                    if (besterr==huge(1.0_dp)) then
                        fit%status=spline_numerical; return
                    end if
                end if
            else
                fit%selection='gcv'
                ! Include both endpoint models. A finite grid plus local
                ! refinement is not a proof of global GCV optimality.
                lam=infval()
                call evaluate(ws,lam,df,rss,best,ok)
                fit%evaluations=fit%evaluations+1
                call evaluate(ws,0.0_dp,df,rss,score,valid)
                fit%evaluations=fit%evaluations+1
                if (valid.and.score<best) then
                    best=score; lam=0.0_dp
                end if
                ib=0
                if (ws%m>0) then
                    do i=1,ng
                        grid(i)=lower+(upper-lower)*real(i-1,dp)/real(ng-1,dp)
                        call evaluate(ws,exp(grid(i)),df,rss,scores(i),ok)
                        fit%evaluations=fit%evaluations+1
                        if (ok.and.scores(i)<best) then
                            best=scores(i); ib=i; lam=exp(grid(i))
                        end if
                    end do
                    ! Refine each bracketed local minimum, not just the
                    ! lowest coarse-grid value: GCV need not be unimodal.
                    do j=1,ng
                        if (.not.ieee_is_finite(scores(j))) cycle
                        if (j>1) then
                            if (scores(j)>scores(j-1)) cycle
                        end if
                        if (j<ng) then
                            if (scores(j)>scores(j+1)) cycle
                        end if
                        lo=grid(max(1,j-1)); hi=grid(min(ng,j+1))
                        localbest=scores(j); locallam=exp(grid(j))
                        t1=hi-gold*(hi-lo); t2=lo+gold*(hi-lo)
                        call evaluate(ws,exp(t1),df,rss,s1,ok)
                        call evaluate(ws,exp(t2),df,rss,s2,ok)
                        fit%evaluations=fit%evaluations+2
                        localdone=.false.
                        do i=1,budget
                            if (s1<localbest) then
                                localbest=s1; locallam=exp(t1)
                            end if
                            if (s2<localbest) then
                                localbest=s2; locallam=exp(t2)
                            end if
                            if (hi-lo<=tolerance) then
                                localdone=.true.; exit
                            end if
                            if (s1<=s2) then
                                hi=t2; t2=t1; s2=s1; t1=hi-gold*(hi-lo)
                                call evaluate(ws,exp(t1),df,rss,s1,ok)
                            else
                                lo=t1; t1=t2; s1=s2; t2=lo+gold*(hi-lo)
                                call evaluate(ws,exp(t2),df,rss,s2,ok)
                            end if
                            fit%evaluations=fit%evaluations+1
                        end do
                        if (localbest<best.or.j==ib) then
                            best=localbest; lam=locallam; ib=j
                            done=localdone.and.j>1.and.j<ng
                        end if
                    end do
                end if
                if (.not.ieee_is_finite(best)) then
                    fit%status=spline_numerical; return
                end if
            end if
        end if
        allocate(hat(ws%n))
        call evaluate(ws,lam,df,rss,score,ok,fit,hat)
        fit%evaluations=fit%evaluations+1
        if (.not.ok) then
            fit%status=spline_numerical; return
        end if
        fit%normalized_penalty=lam
        if (present(penalty)) then
            fit%penalty=penalty
        else if (lam==0.0_dp.or..not.ieee_is_finite(lam)) then
            fit%penalty=lam
        else
            lg=log(lam)+offset
            fit%penalty=infval()
            if (lg<=log(huge(1.0_dp))) fit%penalty=exp(lg)
        end if
        fit%effective_df=df
        fit%weighted_rss=rss*fit%weight_scale
        fit%gcv=score*fit%weight_scale
        fit%noise=nanval(); fit%sigma2=nanval()
        if (fit%df_resid>tiny(1.0_dp)) then
            fit%noise=rss/fit%df_resid
            fit%sigma2=fit%noise*fit%weight_scale
        end if
        allocate(fit%fittedvalues(n),fit%resid(n),fit%leverage(n))
        do i=1,n
            j=group(i)
            if (j>0) then
                fit%fittedvalues(i)=fit%knot_values(j)
                fit%leverage(i)=hat(j)*(w(i)/fit%weight_scale)/ws%w(j)
            else
                call point_value(fit,x(i),dummy(1),dummy(2),dummy(3))
                fit%fittedvalues(i)=dummy(1); fit%leverage(i)=0.0_dp
            end if
        end do
        fit%resid=y-fit%fittedvalues
        if (.not.all(ieee_is_finite(fit%fittedvalues))) then
            fit%status=spline_numerical; return
        end if
        fit%converged=done
        fit%status=merge(spline_success,spline_budget,done)
    end function

    ! Cubic Hermite form with endpoint second derivatives. Outside the
    ! knot range, extend by the tangent line (natural spline extrapolation).
    subroutine point_basis(fit,x,j,a,b,ad,bd,a2,b2)
        class(smoothing_spline_results), intent(in) :: fit
        real(dp), intent(in) :: x
        integer, intent(out) :: j
        real(dp), intent(out) :: a(2)
        real(dp), intent(out) :: b(2)
        real(dp), intent(out) :: ad(2)
        real(dp), intent(out) :: bd(2)
        real(dp), intent(out) :: a2(2)
        real(dp), intent(out) :: b2(2)
        integer :: lo,hi,mid,n
        real(dp) :: z,h,u,v,t,extra
        n=fit%nknots
        z=(x-fit%origin)/fit%scale
        lo=1; hi=n
        do while (hi-lo>1)
            mid=lo+(hi-lo)/2
            if (z<fit%z(mid)) then
                hi=mid
            else
                lo=mid
            end if
        end do
        j=lo; h=fit%z(j+1)-fit%z(j)
        t=max(0.0_dp,min(1.0_dp,z))
        u=(t-fit%z(j))/h; v=1.0_dp-u
        a=[v,u]
        b=h*h/6.0_dp*[v*(v*v-1.0_dp),u*(u*u-1.0_dp)]
        ad=[-1.0_dp,1.0_dp]/h
        bd=h/6.0_dp*[1.0_dp-3.0_dp*v*v,3.0_dp*u*u-1.0_dp]
        a2=0.0_dp; b2=[v,u]
        extra=z-t
        if (extra/=0.0_dp) then
            a=a+extra*ad; b=b+extra*bd; b2=0.0_dp
        end if
    end subroutine

    subroutine point_value(fit,x,value,der,der2)
        class(smoothing_spline_results), intent(in) :: fit
        real(dp), intent(in) :: x
        real(dp), intent(out) :: value
        real(dp), intent(out) :: der
        real(dp), intent(out) :: der2
        real(dp) :: a(2),b(2),ad(2),bd(2),a2(2),b2(2)
        integer :: j
        call point_basis(fit,x,j,a,b,ad,bd,a2,b2)
        value=dot_product(a,fit%knot_values(j:j+1))+dot_product(b,fit%second(j:j+1))
        der=(dot_product(ad,fit%knot_values(j:j+1))+dot_product(bd,fit%second(j:j+1)))/fit%scale
        der2=(dot_product(b2,fit%second(j:j+1))/fit%scale)/fit%scale
    end subroutine

    function spline_predict(fit,x,alpha,noise_variance,inference) result(p)
        class(smoothing_spline_results), intent(in) :: fit
        real(dp), intent(in), optional :: x(:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: noise_variance
        logical, intent(in), optional :: inference
        type(smoothing_spline_prediction) :: p
        real(dp), allocatable :: xx(:),ell(:),rhs(:),tmp(:)
        real(dp) :: a(2),b(2),ad(2),bd(2),a2(2),b2(2),aa,crit,noise,zq
        integer :: i,j,k,n,m,nq
        logical :: infer
        if (fit%status/=spline_success.and.fit%status/=spline_budget) return
        if (present(x)) then
            xx=x
        else
            xx=fit%xtrain
        end if
        aa=0.05_dp; noise=fit%noise; infer=.true.
        if (present(alpha)) aa=alpha
        if (present(noise_variance)) then
            if (.not.ieee_is_finite(noise_variance).or.noise_variance<0.0_dp) return
            noise=noise_variance/fit%weight_scale
        end if
        if (present(inference)) infer=inference
        if (.not.ieee_is_finite(aa).or.aa<=0.0_dp.or.aa>=1.0_dp) return
        crit=-normal_ppf(aa/2.0_dp)
        nq=size(xx); n=fit%nknots; m=n-2
        allocate(p%mean(nq),p%derivative(nq),p%second_derivative(nq),p%variance(nq),p%stderr(nq), &
            p%lower(nq),p%upper(nq),p%point_status(nq))
        p%mean=nanval(); p%derivative=nanval(); p%second_derivative=nanval()
        p%variance=nanval(); p%stderr=nanval(); p%lower=nanval(); p%upper=nanval()
        p%point_status=spline_invalid; p%status=spline_success
        allocate(ell(n),tmp(n),rhs(m))
        do i=1,nq
            if (.not.ieee_is_finite(xx(i))) then
                p%status=spline_invalid; cycle
            end if
            call point_value(fit,xx(i),p%mean(i),p%derivative(i),p%second_derivative(i))
            if (.not.all(ieee_is_finite([p%mean(i),p%derivative(i),p%second_derivative(i)]))) then
                p%point_status(i)=spline_numerical; p%status=spline_numerical; cycle
            end if
            p%point_status(i)=spline_success
            if (.not.infer.or..not.ieee_is_finite(noise)) cycle
            if (fit%linear) then
                zq=(xx(i)-fit%origin)/fit%scale
                p%variance(i)=noise*(1.0_dp/sum(fit%w)+(zq-fit%zmean)**2/fit%zss)
            else
                call point_basis(fit,xx(i),j,a,b,ad,bd,a2,b2)
                ell=0.0_dp; ell(j:j+1)=a
                rhs=0.0_dp
                do k=max(1,j-2),min(m,j+1)
                    rhs(k)=-fit%bscale*dot_product(fit%q(:,k),ell(k:k+2)/fit%w(k:k+2))
                end do
                if (j>=2) rhs(j-1)=rhs(j-1)+fit%rscale*b(1)
                if (j<=m) rhs(j)=rhs(j)+fit%rscale*b(2)
                call solve_band(fit%chol,rhs)
                call qmult(fit%q,rhs,tmp)
                ell=ell+tmp
                p%variance(i)=noise*sum(ell**2/fit%w)
            end if
            if (.not.ieee_is_finite(p%variance(i))) then
                p%point_status(i)=spline_numerical; p%status=spline_numerical; cycle
            end if
            p%stderr(i)=sqrt(p%variance(i))
            p%lower(i)=p%mean(i)-crit*p%stderr(i)
            p%upper(i)=p%mean(i)+crit*p%stderr(i)
        end do
    end function
end module
