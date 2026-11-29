! SPDX-License-Identifier: MIT
! Weighted smoothing-spline backfitting and local scoring, inspired by
! statsmodels.sandbox.gam. Independent implementation of penalized IRLS.
module statsmodels_additive_backfit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_smoothing_spline, only : smoothing_spline_fit, smoothing_spline_results, &
        smoothing_spline_prediction, spline_success
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter, public :: backfit_success=0, backfit_invalid=1, backfit_numerical=2, backfit_budget=3
    public :: additive_model_fit, gam_backfit_fit, additive_backfit_results, additive_backfit_prediction

    type :: additive_backfit_prediction
        integer :: status=backfit_invalid
        real(dp), allocatable :: linear_predictor(:), mean(:), components(:,:), &
            link_derivatives(:,:), marginal_effects(:,:)
    end type

    type :: additive_backfit_results
        integer :: status=backfit_invalid, iterations=0, sweeps=0, nobs=0, nvars=0, halvings=0
        logical :: converged=.false.
        character(len=12) :: family='gaussian'
        real(dp) :: intercept=0.0_dp, deviance=0.0_dp, penalized_objective=0.0_dp, roughness_penalty=0.0_dp, &
            approx_df=0.0_dp, approx_df_resid=0.0_dp, dispersion=0.0_dp
        real(dp), allocatable :: penalties(:), component_df(:), components(:,:), linear_predictor(:), &
            fittedvalues(:), resid(:), objective_history(:)
        type(smoothing_spline_results), allocatable, private :: curves(:)
        real(dp), allocatable, private :: xtrain(:,:), ytrain(:)
    contains
        procedure :: predict => backfit_predict
        procedure :: partial_residuals => backfit_partial_residuals
    end type
contains
    pure elemental real(dp) function invlink(eta,family) result(mu)
        real(dp), intent(in) :: eta
        character(len=*), intent(in) :: family
        real(dp) :: t
        select case(family)
        case('gaussian')
            mu=eta
        case('binomial')
            t=exp(-abs(eta))
            if (eta>=0.0_dp) then
                mu=1.0_dp/(1.0_dp+t)
            else
                mu=t/(1.0_dp+t)
            end if
        case('poisson')
            if (eta>log(huge(1.0_dp))) then
                mu=ieee_value(0.0_dp,ieee_quiet_nan)
            else
                mu=exp(eta)
            end if
        case default
            mu=ieee_value(0.0_dp,ieee_quiet_nan)
        end select
    end function

    pure elemental real(dp) function log1p_pos(t) result(v)
        real(dp), intent(in) :: t
        real(dp) :: s
        s=1.0_dp+t
        if (s==1.0_dp) then
            v=t
        else
            v=log(s)*t/(s-1.0_dp)
        end if
    end function

    ! Weighted deviance, evaluated from eta instead of rounded fitted probabilities.
    subroutine deviance_at(y,w,eta,family,dev,ok)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(in) :: eta(:)
        character(len=*), intent(in) :: family
        real(dp), intent(out) :: dev
        logical, intent(out) :: ok
        real(dp) :: a,b,d,mu
        integer :: i
        dev=0.0_dp; ok=.false.
        if (.not.all(ieee_is_finite(eta))) return
        do i=1,size(y)
            if (w(i)==0.0_dp) cycle
            a=y(i); b=eta(i)
            select case(family)
            case('gaussian')
                d=0.5_dp*(a-b)**2
            case('binomial')
                d=log1p_pos(exp(-abs(b)))
                if (b>=0.0_dp) then
                    d=d+(1.0_dp-a)*b
                else
                    d=d-a*b
                end if
                if (a>0.0_dp) d=d+a*log(a)
                if (a<1.0_dp) d=d+(1.0_dp-a)*log(1.0_dp-a)
            case('poisson')
                mu=invlink(b,family)
                if (.not.ieee_is_finite(mu)) return
                if (a>0.0_dp) then
                    d=(mu-a)+a*(log(a)-b)
                else
                    d=mu
                end if
            case default
                return
            end select
            if (.not.ieee_is_finite(d)) return
            dev=dev+w(i)*max(0.0_dp,d)
        end do
        dev=2.0_dp*dev
        ok=ieee_is_finite(dev)
    end subroutine

    ! IRLS uses a lower bound on the Hessian weight, not on the likelihood
    ! or score. This makes steps conservative near degenerate fitted means.
    subroutine working_data(y,w,eta,family,z,ww,ok)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(in) :: eta(:)
        character(len=*), intent(in) :: family
        real(dp), intent(out) :: z(:)
        real(dp), intent(out) :: ww(:)
        logical, intent(out) :: ok
        real(dp) :: mu,t,v,r
        integer :: i
        ok=.false.; z=0.0_dp; ww=0.0_dp
        do i=1,size(y)
            if (w(i)==0.0_dp) cycle
            select case(family)
            case('gaussian')
                z(i)=y(i); ww(i)=w(i); cycle
            case('binomial')
                t=exp(-abs(eta(i)))
                v=t/(1.0_dp+t)**2
                if (eta(i)>=0.0_dp) then
                    r=(y(i)-1.0_dp)+t/(1.0_dp+t)
                else
                    r=y(i)-t/(1.0_dp+t)
                end if
            case('poisson')
                mu=invlink(eta(i),family)
                if (.not.ieee_is_finite(mu)) return
                v=mu; r=y(i)-mu
            case default
                return
            end select
            v=max(v,1.0e-12_dp)
            z(i)=eta(i)+r/v
            ww(i)=w(i)*v
        end do
        ok=all(ieee_is_finite(z)).and.all(ieee_is_finite(ww)).and. &
            all((w==0.0_dp).or.(ww>0.0_dp)).and.ieee_is_finite(sum(ww))
    end subroutine

    ! For a common knot grid the squared norm of this vector is
    ! lambda * integral (f''(x))^2 dx. It is linear in the spline, so
    ! exact quadratic penalties for damped steps require no new fit.
    subroutine penalty_vector(fit,lambda,v,ok)
        type(smoothing_spline_results), intent(in) :: fit
        real(dp), intent(in) :: lambda
        real(dp), intent(out) :: v(:)
        logical, intent(out) :: ok
        type(smoothing_spline_prediction) :: pr
        real(dp) :: a,b,t
        integer :: j
        v=0.0_dp; ok=.true.
        if (lambda==0.0_dp.or..not.ieee_is_finite(lambda)) return
        pr=fit%predict(fit%knots,inference=.false.)
        ok=.false.
        if (pr%status/=spline_success) return
        do j=1,fit%nknots-1
            t=sqrt(lambda)*sqrt((fit%knots(j+1)-fit%knots(j))/3.0_dp)
            a=t*pr%second_derivative(j); b=t*pr%second_derivative(j+1)
            v(2*j-1)=a+0.5_dp*b
            v(2*j)=sqrt(0.75_dp)*b
        end do
        ok=all(ieee_is_finite(v))
    end subroutine

    subroutine weighted_backfit(x,z,w,penalty,f,intercept,curves,df,tol,budget,sweeps,converged,ok)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(in) :: penalty(:)
        real(dp), intent(inout) :: f(:,:)
        real(dp), intent(out) :: intercept
        type(smoothing_spline_results), intent(out) :: curves(:)
        real(dp), intent(out) :: df(:)
        real(dp), intent(in) :: tol
        integer, intent(in) :: budget
        integer, intent(out) :: sweeps
        logical, intent(out) :: converged
        logical, intent(out) :: ok
        real(dp), allocatable :: r(:),wn(:),old(:)
        real(dp) :: err,scale,center
        integer :: j,i
        ok=.false.; converged=.false.; sweeps=0
        wn=w/sum(w)
        intercept=sum(wn*z)
        do j=1,size(x,2)
            f(:,j)=f(:,j)-sum(wn*f(:,j))
        end do
        r=z-intercept-sum(f,dim=2)
        do i=1,budget
            err=0.0_dp
            do j=1,size(x,2)
                old=f(:,j)
                r=r+old
                curves(j)=smoothing_spline_fit(x(:,j),r,penalty=penalty(j),weights=w)
                if (curves(j)%status/=spline_success) return
                center=sum(wn*curves(j)%fittedvalues)
                f(:,j)=curves(j)%fittedvalues-center
                r=r-f(:,j)
                err=max(err,maxval(abs(f(:,j)-old),mask=w>0.0_dp))
                df(j)=curves(j)%effective_df
            end do
            sweeps=i
            scale=max(1.0_dp,abs(intercept),maxval(abs(f),mask=spread(w>0.0_dp,2,size(x,2))))
            if (.not.ieee_is_finite(err).or..not.all(ieee_is_finite(r))) return
            if (err<=tol*scale) then
                converged=.true.; exit
            end if
        end do
        ok=.true.
    end subroutine

    function additive_model_fit(x,y,penalty,weights,tol,max_iter) result(fit)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: penalty(:)
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: max_iter
        type(additive_backfit_results) :: fit
        fit=gam_backfit_fit(x,y,penalty,family='gaussian',weights=weights,backfit_tol=tol,max_sweeps=max_iter)
    end function

    function gam_backfit_fit(x,y,penalty,family,weights,tol,backfit_tol,max_iter,max_sweeps) result(fit)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: penalty(:)
        character(len=*), intent(in), optional :: family
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: backfit_tol
        integer, intent(in), optional :: max_iter
        integer, intent(in), optional :: max_sweeps
        type(additive_backfit_results) :: fit
        type(smoothing_spline_results), allocatable :: smooth(:)
        real(dp), allocatable :: w(:),wn(:),z(:),ww(:),f(:,:),fn(:,:),eta(:),en(:), &
            trial(:),pv(:,:),pn(:,:),hist(:),df(:)
        real(dp) :: a,an,m,tolerance,inner_tol,step,dev,obj,newdev,newobj,pen,newpen,delta,scale,c
        integer :: n,p,j,it,outer,inner,ns,k,accepted,nh
        logical :: ok,done,inner_done,found
        n=size(x,1); p=size(x,2)
        if (n<2.or.p<1.or.size(y)/=n.or.size(penalty)/=p) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(y))) return
        if (any(ieee_is_nan(penalty)).or.any(penalty<0.0_dp)) return
        if (present(family)) then
            select case(family)
            case('gaussian','binomial','poisson')
                fit%family=family
            case default
                return
            end select
        end if
        allocate(w(n)); w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=n) return
            w=weights
        end if
        if (.not.all(ieee_is_finite(w)).or.any(w<0.0_dp).or.count(w>0.0_dp)<2) return
        if (.not.ieee_is_finite(sum(w))) return
        do j=1,p
            if (minval(x(:,j),mask=w>0.0_dp)==maxval(x(:,j),mask=w>0.0_dp)) return
        end do
        tolerance=1.0e-8_dp; inner_tol=1.0e-10_dp; outer=100; inner=500
        if (present(tol)) tolerance=tol
        if (present(backfit_tol)) inner_tol=backfit_tol
        if (present(max_iter)) outer=max_iter
        if (present(max_sweeps)) inner=max_sweeps
        if (.not.ieee_is_finite(tolerance).or..not.ieee_is_finite(inner_tol)) return
        if (min(tolerance,inner_tol)<=0.0_dp.or.outer<1.or.inner<1) return
        if (fit%family=='gaussian') outer=1
        wn=w/sum(w); m=sum(wn*y)
        select case(fit%family)
        case('gaussian')
            a=m
        case('binomial')
            if (any(y<0.0_dp).or.any(y>1.0_dp)) return
            if (.not.any(w>0.0_dp.and.y>0.0_dp).or..not.any(w>0.0_dp.and.y<1.0_dp)) return
            c=sum(wn*(1.0_dp-y))
            if (m<=0.0_dp.or.c<=0.0_dp) return
            a=log(m)-log(c)
        case('poisson')
            if (any(y<0.0_dp).or.m<=0.0_dp) return
            a=log(m)
        end select
        allocate(z(n),ww(n),f(n,p),fn(n,p),eta(n),en(n),trial(n), &
            pv(2*(n-1),p),pn(2*(n-1),p),hist(0:outer),df(p),smooth(p))
        f=0.0_dp; eta=a; pv=0.0_dp; pen=0.0_dp
        fit%status=backfit_numerical
        call deviance_at(y,w,eta,fit%family,dev,ok)
        if (.not.ok) return
        obj=0.5_dp*dev; hist(0)=obj; accepted=0; done=.false.
        do it=1,outer
            call working_data(y,w,eta,fit%family,z,ww,ok)
            if (.not.ok) return
            fn=f
            call weighted_backfit(x,z,ww,penalty,fn,an,smooth,df,inner_tol,inner,ns,inner_done,ok)
            fit%sweeps=fit%sweeps+ns
            if (.not.ok) return
            ! Center on original observation weights, not transient IRLS weights.
            do j=1,p
                c=sum(wn*fn(:,j)); fn(:,j)=fn(:,j)-c; an=an+c
                call penalty_vector(smooth(j),penalty(j),pn(:,j),ok)
                if (.not.ok) return
            end do
            en=an+sum(fn,dim=2)
            step=1.0_dp; found=.false.
            do k=0,40
                trial=(1.0_dp-step)*eta+step*en
                newpen=sum(((1.0_dp-step)*pv+step*pn)**2)
                call deviance_at(y,w,trial,fit%family,newdev,ok)
                if (ok.and.ieee_is_finite(newpen)) then
                    newobj=0.5_dp*(newdev+newpen)
                    if (newobj<=obj+32.0_dp*epsilon(obj)*max(1.0_dp,abs(obj))) then
                        found=.true.; exit
                    end if
                end if
                step=0.5_dp*step
            end do
            if (.not.found) exit
            nh=k; fit%halvings=fit%halvings+nh
            delta=step*max(abs(an-a),maxval(abs(fn-f),mask=spread(w>0.0_dp,2,p)))
            scale=max(1.0_dp,abs(a),maxval(abs(f),mask=spread(w>0.0_dp,2,p)))
            f=(1.0_dp-step)*f+step*fn; a=(1.0_dp-step)*a+step*an
            eta=a+sum(f,dim=2); pv=(1.0_dp-step)*pv+step*pn
            pen=newpen; dev=newdev; obj=newobj
            accepted=accepted+1; hist(accepted)=obj
            if (fit%family=='gaussian') then
                done=inner_done.and.step==1.0_dp; exit
            end if
            if (inner_done.and.step==1.0_dp.and.delta<=tolerance*scale) then
                done=.true.; exit
            end if
        end do
        ! Re-evaluate conditional smoother traces at final IRLS weights;
        ! this sum is an approximation to the joint additive hat trace.
        call working_data(y,w,eta,fit%family,z,ww,ok)
        if (.not.ok) return
        allocate(fit%curves(p))
        do j=1,p
            smooth(j)=smoothing_spline_fit(x(:,j),0.0_dp*y,penalty=penalty(j),weights=ww)
            if (smooth(j)%status/=spline_success) return
            df(j)=smooth(j)%effective_df-1.0_dp
            ! Every accepted curve is a natural spline on these same knots.
            ! Interpolating accepted values retains it, including damped steps.
            fit%curves(j)=smoothing_spline_fit(x(:,j),f(:,j),penalty=0.0_dp,weights=w)
            if (fit%curves(j)%status/=spline_success) return
            f(:,j)=fit%curves(j)%fittedvalues
        end do
        fit%linear_predictor=a+sum(f,dim=2)
        fit%fittedvalues=invlink(fit%linear_predictor,fit%family)
        if (.not.all(ieee_is_finite(fit%fittedvalues))) return
        call deviance_at(y,w,fit%linear_predictor,fit%family,dev,ok)
        if (.not.ok) return
        fit%intercept=a; fit%components=f; fit%resid=y-fit%fittedvalues
        fit%nobs=count(w>0.0_dp); fit%nvars=p; fit%iterations=accepted
        fit%penalties=penalty; fit%component_df=df; fit%approx_df=1.0_dp+sum(df)
        fit%approx_df_resid=real(fit%nobs,dp)-fit%approx_df
        fit%deviance=dev; fit%roughness_penalty=pen; fit%penalized_objective=0.5_dp*(dev+pen)
        fit%objective_history=hist(:accepted); fit%xtrain=x; fit%ytrain=y
        fit%dispersion=1.0_dp
        if (fit%family=='gaussian') then
            fit%dispersion=ieee_value(0.0_dp,ieee_quiet_nan)
            if (fit%approx_df_resid>0.0_dp) fit%dispersion=dev/fit%approx_df_resid
        end if
        fit%converged=done; fit%status=merge(backfit_success,backfit_budget,done)
    end function

    function backfit_predict(fit,x) result(pr)
        class(additive_backfit_results), intent(in) :: fit
        real(dp), intent(in), optional :: x(:,:)
        type(additive_backfit_prediction) :: pr
        type(smoothing_spline_prediction) :: sp
        real(dp), allocatable :: xx(:,:),der(:)
        integer :: n,j
        if (fit%status/=backfit_success.and.fit%status/=backfit_budget) return
        if (present(x)) then
            xx=x
        else
            xx=fit%xtrain
        end if
        if (size(xx,2)/=fit%nvars.or..not.all(ieee_is_finite(xx))) return
        n=size(xx,1)
        allocate(pr%components(n,fit%nvars),pr%link_derivatives(n,fit%nvars))
        do j=1,fit%nvars
            sp=fit%curves(j)%predict(xx(:,j),inference=.false.)
            if (sp%status/=spline_success) then
                pr%status=backfit_numerical; return
            end if
            pr%components(:,j)=sp%mean; pr%link_derivatives(:,j)=sp%derivative
        end do
        pr%linear_predictor=fit%intercept+sum(pr%components,dim=2)
        pr%mean=invlink(pr%linear_predictor,fit%family)
        select case(fit%family)
        case('gaussian')
            der=spread(1.0_dp,1,n)
        case('binomial')
            der=exp(-abs(pr%linear_predictor))/(1.0_dp+exp(-abs(pr%linear_predictor)))**2
        case('poisson')
            der=pr%mean
        end select
        pr%marginal_effects=pr%link_derivatives*spread(der,2,fit%nvars)
        pr%status=backfit_success
        if (.not.all(ieee_is_finite(pr%mean)).or..not.all(ieee_is_finite(pr%marginal_effects))) &
            pr%status=backfit_numerical
    end function

    function backfit_partial_residuals(fit) result(r)
        class(additive_backfit_results), intent(in) :: fit
        real(dp), allocatable :: r(:,:),z(:),ww(:),w(:)
        logical :: ok
        if (fit%status/=backfit_success.and.fit%status/=backfit_budget) return
        allocate(z(size(fit%resid)),ww(size(fit%resid)),w(size(fit%resid)))
        w=1.0_dp
        call working_data(fit%ytrain,w,fit%linear_predictor,fit%family,z,ww,ok)
        if (.not.ok) return
        r=fit%components+spread(z-fit%linear_predictor,2,fit%nvars)
    end function
end module
