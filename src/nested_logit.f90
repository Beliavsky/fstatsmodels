! SPDX-License-Identifier: MIT
! Two-level random-utility-consistent nested logit (RU2NMNL).
! The experimental statsmodels.sandbox.regression.runmnl tree walker is the
! motivation; likelihood, differentiation and optimization are independent.
module statsmodels_nested_logit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_negative_inf
    use scifort_linalg, only : cholesky_lower, solve_lower
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter, public :: nested_logit_success=0, nested_logit_budget=1, nested_logit_invalid=2, &
        nested_logit_numerical=3
    public :: nested_logit_fit, nested_logit_evaluate, nested_logit_predict, nested_logit_results, nested_logit_prediction

    type :: nested_logit_prediction
        integer :: status=nested_logit_invalid
        real(dp), allocatable :: probabilities(:,:), log_probabilities(:,:)
        ! Derivative of P(i,j) with respect to the utility of alternative l.
        real(dp), allocatable :: utility_derivatives(:,:,:)
    end type nested_logit_prediction

    type :: nested_logit_results
        integer :: status=nested_logit_invalid, iterations=0, nobs=0, nparams=0
        logical :: converged=.false., covariance_valid=.false.
        character(160) :: message='Invalid input'
        real(dp) :: loglike=0.0_dp, aic=0.0_dp, bic=0.0_dp, projected_score_norm=0.0_dp
        real(dp), allocatable :: params(:), tau(:), score(:), covariance(:,:), bse(:), loglike_history(:)
        logical, allocatable :: estimated_tau(:), at_bound(:), covariance_mask(:)
        integer, allocatable :: nest(:)
        type(nested_logit_prediction) :: fitted
    contains
        procedure :: predict => predict_fit
    end type nested_logit_results
contains
    logical function valid_design(x,nest,beta,tau,available) result(ok)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: nest(:)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: tau(:)
        logical, intent(in) :: available(:,:)
        integer :: n,j,g,k
        n=size(x,1)
        j=size(x,2)
        g=size(tau)
        k=size(x,3)
        ok=.false.
        if (n<1 .or. j<2 .or. k<1 .or. g<1 .or. g>j) return
        if (size(nest)/=j .or. size(beta)/=k .or. any(shape(available)/=[n,j])) return
        if (any(nest<1) .or. any(nest>g)) return
        if (any([(count(nest==k)==0,k=1,g)])) return
        if (.not.all(ieee_is_finite(tau)) .or. any(tau<=0.0_dp) .or. any(tau>1.0_dp)) return
        if (.not.all(ieee_is_finite(beta)) .or. .not.all(ieee_is_finite(x))) return
        if (any(count(available,dim=2)==0)) return
        ok=.true.
    end function valid_design

    ! Work with centered utilities and conditional logits to avoid overflow,
    ! including for large common utility offsets and small inclusive values.
    subroutine row_prob(v,nest,tau,available,lp,q,pg,u,entropy,ok)
        real(dp), intent(in) :: v(:)
        integer, intent(in) :: nest(:)
        real(dp), intent(in) :: tau(:)
        logical, intent(in) :: available(:)
        real(dp), intent(out) :: lp(:)
        real(dp), intent(out) :: q(:)
        real(dp), intent(out) :: pg(:)
        real(dp), intent(out) :: u(:)
        real(dp), intent(out) :: entropy(:)
        logical, intent(out) :: ok
        real(dp) :: w(size(tau)), logs(size(tau)), maxima(size(tau)), top, z, total, shift, lq
        integer :: h,j
        logical :: active(size(tau))
        ok=.false.
        q=0.0_dp
        pg=0.0_dp
        u=0.0_dp
        entropy=0.0_dp
        lp=ieee_value(0.0_dp,ieee_negative_inf)
        maxima=-huge(1.0_dp)
        w=-huge(1.0_dp)
        logs=0.0_dp
        active=.false.
        if (.not.all(ieee_is_finite(v))) return
        shift=maxval(v,mask=available)
        do j=1,size(v)
            if (.not.available(j)) cycle
            h=nest(j)
            active(h)=.true.
            maxima(h)=max(maxima(h),v(j)-shift)
        end do
        do j=1,size(v)
            if (.not.available(j)) cycle
            h=nest(j)
            u(j)=((v(j)-shift)-maxima(h))/tau(h)
            if (.not.ieee_is_finite(u(j))) return
            q(j)=exp(u(j))
            logs(h)=logs(h)+q(j)
        end do
        do h=1,size(tau)
            if (.not.active(h)) cycle
            logs(h)=log(logs(h))
            w(h)=maxima(h)+tau(h)*logs(h)
        end do
        top=maxval(w,mask=active)
        total=0.0_dp
        do h=1,size(tau)
            if (.not.active(h)) cycle
            pg(h)=exp(w(h)-top)
            total=total+pg(h)
        end do
        z=log(total)
        pg=pg/total
        do j=1,size(v)
            if (.not.available(j)) cycle
            h=nest(j)
            lq=u(j)-logs(h)
            q(j)=exp(lq)
            lp(j)=lq+(w(h)-top)-z
            entropy(h)=entropy(h)-q(j)*lq
        end do
        ok=all(ieee_is_finite(lp) .or. .not.available)
    end subroutine row_prob

    function nested_logit_predict(x,nest,beta,tau,available,marginal_effects) result(out)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: nest(:)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: tau(:)
        logical, intent(in), optional :: available(:,:)
        logical, intent(in), optional :: marginal_effects
        type(nested_logit_prediction) :: out
        logical, allocatable :: av(:,:)
        real(dp) :: v(size(x,2)), lp(size(x,2)), q(size(x,2)), pg(size(tau)), u(size(x,2)), h(size(tau)), term
        integer :: i,j,l,ng,ref,n,k
        logical :: deriv,ok
        n=size(x,1)
        k=size(x,2)
        allocate(av(n,k))
        av=.true.
        if (present(available)) then
            if (any(shape(available)/=shape(av))) return
            av=available
        end if
        if (.not.valid_design(x,nest,beta,tau,av)) return
        deriv=.false.
        if (present(marginal_effects)) deriv=marginal_effects
        allocate(out%probabilities(n,k),out%log_probabilities(n,k))
        if (deriv) allocate(out%utility_derivatives(n,k,k),source=0.0_dp)
        do i=1,n
            ref=findloc(av(i,:),.true.,dim=1)
            v=0.0_dp
            do j=1,k
                if (av(i,j)) v(j)=dot_product(x(i,j,:)-x(i,ref,:),beta)
            end do
            call row_prob(v,nest,tau,av(i,:),lp,q,pg,u,h,ok)
            if (.not.ok) then
                out%status=nested_logit_numerical
                return
            end if
            out%log_probabilities(i,:)=lp
            out%probabilities(i,:)=exp(lp)
            if (.not.deriv) cycle
            do l=1,k
                if (.not.av(i,l)) cycle
                ng=nest(l)
                do j=1,k
                    if (.not.av(i,j)) cycle
                    term=-pg(ng)*q(l)
                    if (nest(j)==ng) term=term+q(l)+(merge(1.0_dp,0.0_dp,j==l)-q(l))/tau(ng)
                    out%utility_derivatives(i,j,l)=out%probabilities(i,j)*term
                end do
            end do
        end do
        out%status=nested_logit_success
    end function nested_logit_predict

    function predict_fit(self,x,available,marginal_effects) result(out)
        class(nested_logit_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:,:)
        logical, intent(in), optional :: available(:,:)
        logical, intent(in), optional :: marginal_effects
        type(nested_logit_prediction) :: out
        if (.not.allocated(self%params)) return
        out=nested_logit_predict(x,self%nest,self%params,self%tau,available,marginal_effects)
    end function predict_fit

    subroutine nested_logit_evaluate(x,y,nest,beta,tau,loglike,score,status,available,score_obs)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        integer, intent(in) :: nest(:)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: tau(:)
        real(dp), intent(out) :: loglike
        real(dp), intent(out) :: score(:)
        integer, intent(out) :: status
        logical, intent(in), optional :: available(:,:)
        real(dp), intent(out), optional :: score_obs(:,:)
        logical, allocatable :: av(:,:)
        integer :: n,j,p,g,i
        n=size(x,1)
        j=size(x,2)
        p=size(x,3)
        g=size(tau)
        status=nested_logit_invalid
        loglike=ieee_value(0.0_dp,ieee_quiet_nan)
        score=loglike
        if (present(score_obs)) score_obs=loglike
        if (size(y)/=n .or. size(score)/=p+g) return
        if (any(y<1) .or. any(y>j)) return
        if (present(score_obs)) then
            if (any(shape(score_obs)/=[n,p+g])) return
        end if
        allocate(av(n,j))
        av=.true.
        if (present(available)) then
            if (any(shape(available)/=shape(av))) return
            av=available
        end if
        if (.not.valid_design(x,nest,beta,tau,av)) return
        if (any([(.not.av(i,y(i)),i=1,n)])) return
        call evaluate_core(x,y,nest,beta,tau,av,loglike,score,status,score_obs)
    end subroutine nested_logit_evaluate

    subroutine evaluate_core(x,y,nest,beta,tau,av,ll,score,status,score_obs)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        integer, intent(in) :: nest(:)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: tau(:)
        logical, intent(in) :: av(:,:)
        real(dp), intent(out) :: ll
        real(dp), intent(out) :: score(:)
        integer, intent(out) :: status
        real(dp), intent(out), optional :: score_obs(:,:)
        real(dp) :: v(size(x,2)), lp(size(x,2)), q(size(x,2)), u(size(x,2)), pg(size(tau)), ent(size(tau))
        real(dp) :: mx(size(beta),size(tau)), mu(size(tau)), centered(size(beta)), s(size(score))
        integer :: i,j,g,h,c,p,ref
        logical :: ok
        p=size(beta)
        g=size(tau)
        ll=0.0_dp
        score=0.0_dp
        status=nested_logit_numerical
        do i=1,size(y)
            ref=findloc(av(i,:),.true.,dim=1)
            v=0.0_dp
            do j=1,size(v)
                if (av(i,j)) v(j)=dot_product(x(i,j,:)-x(i,ref,:),beta)
            end do
            call row_prob(v,nest,tau,av(i,:),lp,q,pg,u,ent,ok)
            if (.not.ok) return
            mx=0.0_dp
            mu=0.0_dp
            do j=1,size(v)
                if (.not.av(i,j)) cycle
                h=nest(j)
                centered=x(i,j,:)-x(i,ref,:)
                mx(:,h)=mx(:,h)+q(j)*centered
                mu(h)=mu(h)+q(j)*u(j)
            end do
            c=y(i)
            h=nest(c)
            s(:p)=((x(i,c,:)-x(i,ref,:))-mx(:,h))/tau(h)+mx(:,h)-matmul(mx,pg)
            s(p+1:)=-pg*ent
            s(p+h)=s(p+h)+ent(h)+(mu(h)-u(c))/tau(h)
            ll=ll+lp(c)
            score=score+s
            if (present(score_obs)) score_obs(i,:)=s
        end do
        if (ieee_is_finite(ll) .and. all(ieee_is_finite(score))) status=nested_logit_success
    end subroutine evaluate_core

    function nested_logit_fit(x,y,nest,tau_start,estimate_tau,start_params,available,min_tau,maxiter,tol) result(out)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        integer, intent(in) :: nest(:)
        real(dp), intent(in), optional :: tau_start(:)
        logical, intent(in), optional :: estimate_tau(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: available(:,:)
        real(dp), intent(in), optional :: min_tau
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        type(nested_logit_results) :: out
        logical, allocatable :: av(:,:), free_tau(:), free(:), movable(:), infer(:)
        real(dp), allocatable :: theta(:), trial(:), gradient(:), nextgrad(:), direction(:), pg(:), step(:), delta(:), &
            hessinv(:,:), hy(:), history(:), lo(:), hi(:), raw_score(:), tau0(:), info(:,:), inv(:,:), &
            ga(:), gb(:), ta(:), tb(:)
        integer, allocatable :: ci(:)
        real(dp) :: lower,tolerance,f,fnew,llnew,rate,sy,yhy,stepmax,eps,h,na,nb,nan
        integer :: n,j,p,g,d,it,limit,st,k,l,bt,nc,completed
        logical :: ok
        n=size(x,1)
        j=size(x,2)
        p=size(x,3)
        out%nobs=n
        if (size(nest)/=j .or. size(y)/=n .or. n<1 .or. j<2 .or. p<1) return
        if (any(nest<1) .or. any(nest>j) .or. any(y<1) .or. any(y>j)) return
        g=maxval(nest)
        d=p+g
        lower=0.05_dp
        if (present(min_tau)) lower=min_tau
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        limit=500
        if (present(maxiter)) limit=maxiter
        if (.not.ieee_is_finite(lower) .or. lower<=0.0_dp .or. lower>=1.0_dp) return
        if (.not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp .or. limit<1 .or. limit>100000) return
        allocate(av(n,j),free_tau(g),tau0(g),theta(d),trial(d),gradient(d),nextgrad(d),direction(d),pg(d), &
            step(d),delta(d),hessinv(d,d),hy(d),history(limit+1),lo(d),hi(d),raw_score(d),free(d),movable(d),infer(d))
        av=.true.
        if (present(available)) then
            if (any(shape(available)/=shape(av))) return
            av=available
        end if
        if (any([(.not.av(k,y(k)),k=1,n)])) return
        ! A singleton nest has no identifiable scale. Nor does a single-nest
        ! model with free utility coefficients. Require these scales fixed.
        do k=1,g
            free_tau(k)=g>1 .and. count(nest==k)>1
        end do
        if (present(estimate_tau)) then
            if (size(estimate_tau)/=g) return
            if (any(estimate_tau .and. .not.free_tau)) return
            free_tau=estimate_tau
        end if
        tau0=1.0_dp
        where(free_tau) tau0=max(0.8_dp,lower)
        if (present(tau_start)) then
            if (size(tau_start)/=g) return
            tau0=tau_start
        end if
        if (any(tau0<lower .and. free_tau)) return
        theta(:p)=0.0_dp
        if (present(start_params)) then
            if (size(start_params)/=p) return
            theta(:p)=start_params
        end if
        theta(p+1:)=tau0
        if (.not.valid_design(x,nest,theta(:p),tau0,av)) return
        free(:p)=.true.
        free(p+1:)=free_tau
        lo=-huge(1.0_dp)
        hi=huge(1.0_dp)
        lo(p+1:)=lower
        hi(p+1:)=1.0_dp
        where(.not.free)
            lo=theta
            hi=theta
        end where
        out%nparams=count(free)
        call evaluate_core(x,y,nest,theta(:p),theta(p+1:),av,llnew,raw_score,st)
        if (st/=nested_logit_success) then
            out%status=nested_logit_numerical
            out%message='Nonfinite initial likelihood'
            return
        end if
        f=-llnew/real(n,dp)
        gradient=-raw_score/real(n,dp)
        where(.not.free) gradient=0.0_dp
        history(1)=llnew
        call identity(hessinv)
        completed=0
        out%status=nested_logit_budget
        out%message='Iteration budget exhausted'
        do it=1,limit+1
            call projected_gradient(theta,gradient,lo,hi,free,pg,movable)
            if (maxval(abs(pg))<=tolerance) then
                out%converged=.true.
                out%status=nested_logit_success
                out%message='Projected score converged'
                exit
            end if
            if (it>limit) exit
            direction=-matmul(hessinv,pg)
            where(.not.movable) direction=0.0_dp
            where((theta<=lo .and. direction<0.0_dp) .or. (theta>=hi .and. direction>0.0_dp)) direction=0.0_dp
            if (dot_product(direction,gradient)>=-1.0e-12_dp*dot_product(pg,pg)) direction=-pg
            stepmax=maxval(abs(direction))
            if (stepmax>10.0_dp) direction=direction*(10.0_dp/stepmax)
            ok=.false.
            do k=1,2
                rate=1.0_dp
                do bt=1,55
                    trial=max(lo,min(hi,theta+rate*direction))
                    step=trial-theta
                    if (maxval(abs(step))==0.0_dp) exit
                    if (dot_product(gradient,step)<0.0_dp) then
                        call evaluate_core(x,y,nest,trial(:p),trial(p+1:),av,llnew,raw_score,st)
                        if (st==nested_logit_success) then
                            fnew=-llnew/real(n,dp)
                            if (fnew<=f+1.0e-4_dp*dot_product(gradient,step)+4.0_dp*epsilon(f)*max(1.0_dp,abs(f))) then
                                ok=.true.
                                exit
                            end if
                        end if
                    end if
                    rate=rate*0.5_dp
                end do
                if (ok) exit
                call identity(hessinv)
                direction=-pg
            end do
            if (.not.ok) then
                out%status=nested_logit_numerical
                out%message='Projected line search failed'
                exit
            end if
            nextgrad=-raw_score/real(n,dp)
            where(.not.free) nextgrad=0.0_dp
            delta=nextgrad-gradient
            sy=dot_product(step,delta)
            if (sy>1.0e-12_dp*norm2(step)*norm2(delta) .and. sy>tiny(1.0_dp)) then
                hy=matmul(hessinv,delta)
                yhy=dot_product(delta,hy)
                do l=1,d
                    hessinv(:,l)=hessinv(:,l)+((1.0_dp+yhy/sy)*step*step(l)-hy*step(l)-step*hy(l))/sy
                end do
                if (.not.all(ieee_is_finite(hessinv))) call identity(hessinv)
            else
                call identity(hessinv)
            end if
            theta=trial
            f=fnew
            gradient=nextgrad
            completed=it
            history(it+1)=llnew
        end do
        out%iterations=completed
        out%loglike=history(completed+1)
        out%loglike_history=history(:completed+1)
        out%params=theta(:p)
        out%tau=theta(p+1:)
        out%nest=nest
        out%estimated_tau=free_tau
        out%aic=-2.0_dp*out%loglike+2.0_dp*real(out%nparams,dp)
        out%bic=-2.0_dp*out%loglike+log(real(n,dp))*real(out%nparams,dp)
        call evaluate_core(x,y,nest,out%params,out%tau,av,llnew,raw_score,st)
        out%score=raw_score
        call projected_gradient(theta,gradient,lo,hi,free,pg,movable)
        out%projected_score_norm=maxval(abs(pg))
        out%at_bound=free .and. ((theta<=lo+1.0e-10_dp) .or. (theta>=hi-1.0e-10_dp))
        out%fitted=nested_logit_predict(x,nest,out%params,out%tau,av)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(out%covariance(d,d),out%bse(d),out%covariance_mask(d))
        out%covariance=nan
        out%bse=nan
        out%covariance_mask=.false.
        if (.not.out%converged) return
        ! Observed-information covariance from central differences of the
        ! analytic score. Hold fixed and active-bound parameters fixed; do
        ! not report an ordinary Wald standard error for those parameters.
        infer=free .and. .not.out%at_bound
        nc=count(infer)
        if (nc==0) return
        ci=pack([(k,k=1,d)],infer)
        allocate(info(nc,nc),inv(nc,nc),ga(d),gb(d),ta(d),tb(d))
        eps=epsilon(1.0_dp)**(1.0_dp/3.0_dp)
        do k=1,nc
            l=ci(k)
            h=eps*max(1.0_dp,abs(theta(l)))
            if (l>p) h=min(h,0.45_dp*(theta(l)-lo(l)),0.45_dp*(hi(l)-theta(l)))
            if (h<=epsilon(1.0_dp)*max(1.0_dp,abs(theta(l)))) return
            ta=theta
            tb=theta
            ta(l)=ta(l)+h
            tb(l)=tb(l)-h
            call evaluate_core(x,y,nest,ta(:p),ta(p+1:),av,na,ga,st)
            if (st/=nested_logit_success) return
            call evaluate_core(x,y,nest,tb(:p),tb(p+1:),av,nb,gb,st)
            if (st/=nested_logit_success) return
            info(:,k)=-(ga(ci)-gb(ci))/(ta(l)-tb(l))
        end do
        info=0.5_dp*(info+transpose(info))
        call scaled_inverse(info,inv,ok)
        if (.not.ok) return
        do k=1,nc
            out%covariance(ci,ci(k))=inv(:,k)
            out%bse(ci(k))=sqrt(inv(k,k))
        end do
        out%covariance_mask=infer
        out%covariance_valid=.true.
    end function nested_logit_fit

    subroutine projected_gradient(theta,g,lo,hi,free,pg,movable)
        real(dp), intent(in) :: theta(:)
        real(dp), intent(in) :: g(:)
        real(dp), intent(in) :: lo(:)
        real(dp), intent(in) :: hi(:)
        logical, intent(in) :: free(:)
        real(dp), intent(out) :: pg(:)
        logical, intent(out) :: movable(:)
        movable=free .and. .not.((theta<=lo .and. g>0.0_dp) .or. (theta>=hi .and. g<0.0_dp))
        pg=0.0_dp
        where(movable) pg=g
    end subroutine projected_gradient

    subroutine identity(a)
        real(dp), intent(out) :: a(:,:)
        integer :: i
        a=0.0_dp
        do i=1,size(a,1)
            a(i,i)=1.0_dp
        end do
    end subroutine identity

    subroutine scaled_inverse(a,ainv,ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: ainv(:,:)
        logical, intent(out) :: ok
        real(dp) :: l(size(a,1),size(a,1)), b(size(a,1),size(a,1)), scale(size(a,1)), &
            rhs(size(a,1)), z(size(a,1))
        integer :: i,j,k,n,st
        ok=.false.
        n=size(a,1)
        if (.not.all(ieee_is_finite(a))) return
        do i=1,n
            if (a(i,i)<=0.0_dp) return
            scale(i)=sqrt(a(i,i))
        end do
        do i=1,n
            b(:,i)=(a(:,i)/scale)/scale(i)
        end do
        call cholesky_lower(b,l,st)
        if (st/=0) return
        if (minval([(l(i,i),i=1,n)])<1.0e-5_dp) return
        do j=1,n
            rhs=0.0_dp
            rhs(j)=1.0_dp
            call solve_lower(l,rhs,z,st)
            if (st/=0) return
            do i=n,1,-1
                ainv(i,j)=(z(i)-dot_product(l(i+1:n,i),ainv(i+1:n,j)))/l(i,i)
            end do
        end do
        do k=1,n
            ainv(:,k)=(ainv(:,k)/scale)/scale(k)
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
        ok=all(ieee_is_finite(ainv))
    end subroutine scaled_inverse
end module statsmodels_nested_logit
