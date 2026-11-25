! SPDX-License-Identifier: MIT
! Independent Fortran implementation of bivariate extreme-value copulas from
! statsmodels.distributions.copula.extreme_value / depfunc_ev (BSD-3-Clause).
! Analytical Pickands dependence functions, derivatives, CDF, PDF and
! copula pseudo-maximum-likelihood estimation. No Python source is copied.
module statsmodels_extreme_value_copula
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=1.4142135623730950488016887242097_dp
    real(dp), parameter :: invsqrt2pi=0.3989422804014326779399460599344_dp
    real(dp), parameter :: large_cost=1.0e90_dp
    integer, parameter :: tawn_id=1, hr_id=2, mixed_id=3
    public :: extreme_value_copula, extreme_value_fit_results
    public :: ev_asym_logistic, ev_husler_reiss, ev_asym_mixed, ev_fit_mle

    type :: extreme_value_copula
        !! Bivariate extreme-value copula with Pickands dependence A(t).
        character(len=20) :: family=''             !! asym_logistic, husler_reiss, asym_mixed
        real(dp) :: params(3)=0.0_dp               !! model parameters in documented order
        integer :: nparams=0                       !! 3, 1 or 2
        integer :: status=1                        !! 0 if parameters are valid
        character(len=160) :: message='Not initialized'
        integer :: kind=0                          !! private family identifier
    contains
        procedure :: pickands => ev_pickands         !! A(t), A'(t), A''(t)
        procedure :: cdf => ev_cdf                   !! C(u,v)
        procedure :: pdf => ev_pdf                   !! copula joint density
        procedure :: logpdf => ev_logpdf             !! log joint density
        procedure :: loglik => ev_loglik             !! log likelihood for n x 2 pseudo-observations
        procedure :: conditional_2_given_1 => ev_cond21 !! P(V<=v | U=u)
        procedure :: conditional_1_given_2 => ev_cond12 !! P(U<=u | V=v)
        procedure :: upper_tail_dependence => ev_upper_tail
    end type extreme_value_copula

    type :: extreme_value_fit_results
        type(extreme_value_copula) :: model          !! estimated model
        real(dp) :: loglik=-large_cost             !! fitted log pseudo-likelihood
        integer :: iterations=0                   !! Nelder-Mead iterations
        integer :: status=1                       !! 0 on convergence, 2 no convergence
        logical :: converged=.false.               !! simplex convergence
        character(len=160) :: message='Not estimated'
    end type extreme_value_fit_results

contains
    function ev_asym_logistic(a1,a2,theta) result(model)
        !! Tawn's asymmetric logistic, with Gumbel case a1=a2=1.
        real(dp), intent(in) :: a1                  !! first asymmetry, [0,1]
        real(dp), intent(in) :: a2                  !! second asymmetry, [0,1]
        real(dp), intent(in) :: theta               !! dependence power, (0,1]
        type(extreme_value_copula) :: model
        model%family='asym_logistic';model%kind=tawn_id;model%nparams=3
        model%params=[a1,a2,theta]
        model%message='Tawn parameters require 0<=a1,a2<=1 and 0<theta<=1'
        if (.not.all(ieee_is_finite(model%params))) return
        if (min(a1,a2)<0.0_dp .or. max(a1,a2)>1.0_dp) return
        if (theta<=0.0_dp.or.theta>1.0_dp) return
        model%status=0;model%message='OK'
    end function ev_asym_logistic

    function ev_husler_reiss(lambda) result(model)
        !! Husler-Reiss bivariate extreme-value copula.
        real(dp), intent(in) :: lambda              !! dependence parameter >0
        type(extreme_value_copula) :: model
        model%family='husler_reiss';model%kind=hr_id;model%nparams=1
        model%params(1)=lambda
        model%message='Husler-Reiss lambda must be positive and finite'
        if (.not.ieee_is_finite(lambda)) return
        if (lambda<=0.0_dp) return
        model%status=0;model%message='OK'
    end function ev_husler_reiss

    function ev_asym_mixed(theta,k) result(model)
        !! Tawn asymmetric mixed polynomial dependence function.
        real(dp), intent(in) :: theta               !! >=0, polynomial coefficient
        real(dp), intent(in) :: k                   !! cubic asymmetry coefficient
        type(extreme_value_copula) :: model
        model%family='asym_mixed';model%kind=mixed_id;model%nparams=2
        model%params(1:2)=[theta,k]
        model%message='Mixed parameters must obey theta>=0, theta+3k>0, theta+k<=1 and theta+2k<=1'
        if (.not.all(ieee_is_finite(model%params(1:2)))) return
        if (theta<0.0_dp.or.theta+3.0_dp*k<=0.0_dp) return
        if (theta+k>1.0_dp.or.theta+2.0_dp*k>1.0_dp) return
        model%status=0;model%message='OK'
    end function ev_asym_mixed

    pure subroutine ev_pickands(self,t,a,d1,d2)
        !! Evaluate Pickands dependence and two analytic derivatives.
        class(extreme_value_copula), intent(in) :: self !! initialized model
        real(dp), intent(in) :: t                   !! t in (0,1)
        real(dp), intent(out) :: a                  !! Pickands A(t)
        real(dp), intent(out) :: d1                 !! first derivative
        real(dp), intent(out) :: d2                 !! second derivative
        real(dp) :: a1,a2,b,p,x,lx,ly,logsum,weight1,weight2,f,g,lambda,zp,zm
        a=ieee_value(0.0_dp,ieee_quiet_nan);d1=a;d2=a
        if (self%status/=0 .or. .not.ieee_is_finite(t)) return
        if (t<=0.0_dp.or.t>=1.0_dp) return
        select case(self%kind)
        case(tawn_id)
            a1=self%params(1);a2=self%params(2);b=self%params(3)
            if (b>=1.0_dp.or.a1<=0.0_dp.or.a2<=0.0_dp) then
                a=1.0_dp;d1=0.0_dp;d2=0.0_dp
                return
            end if
            ! Log-sum-exp avoids overflow for theta near zero and unequal inputs.
            p=1.0_dp/b
            lx=p*log(a1*t);ly=p*log(a2*(1.0_dp-t))
            logsum=max(lx,ly)+log(exp(lx-max(lx,ly))+exp(ly-max(lx,ly)))
            weight1=exp(lx-logsum);weight2=exp(ly-logsum)
            f=exp(logsum/p)
            a=(1.0_dp-a1)*t+(1.0_dp-a2)*(1.0_dp-t)+f
            d1=-a1+a2+f*(weight1/t-weight2/(1.0_dp-t))
            d2=(p-1.0_dp)*f*weight1*weight2/(t*t*(1.0_dp-t)*(1.0_dp-t))
        case(hr_id)
            lambda=self%params(1)
            g=log((1.0_dp-t)/t)/(2.0_dp*lambda)
            zp=lambda+g;zm=lambda-g
            a=(1.0_dp-t)*normal_cdf(zp)+t*normal_cdf(zm)
            ! Density balance (1-t)*phi(zp) == t*phi(zm) cancels
            ! the chain-rule terms in the first derivative.
            d1=normal_cdf(zm)-normal_cdf(zp)
            d2=(normal_pdf(zp)+normal_pdf(zm))/(2.0_dp*lambda*t*(1.0_dp-t))
        case(mixed_id)
            b=self%params(1);x=self%params(2)
            a=1.0_dp-(b+x)*t+b*t*t+x*t**3
            d1=-(b+x)+2.0_dp*b*t+3.0_dp*x*t*t
            d2=2.0_dp*b+6.0_dp*x*t
        end select
    end subroutine ev_pickands

    pure real(dp) function ev_cdf(self,u) result(c)
        class(extreme_value_copula), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)                !! bivariate point in (0,1)^2
        real(dp) :: x,y,t,l,a,d1,d2
        c=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.valid_u(self,u)) return
        x=-log(u(1));y=-log(u(2));l=x+y;t=x/l
        call self%pickands(t,a,d1,d2)
        c=exp(-l*a)
    end function ev_cdf

    pure real(dp) function ev_pdf(self,u) result(density)
        class(extreme_value_copula), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)                !! bivariate point in (0,1)^2
        real(dp) :: x,y,t,l,a,d1,d2,bracket,g,lambda
        density=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.valid_u(self,u)) return
        x=-log(u(1));y=-log(u(2));l=x+y;t=x/l
        call self%pickands(t,a,d1,d2)
        if (self%kind==hr_id) then
            ! Exact identities avoid catastrophic cancellation for weak HR density:
            ! A+(1-t)A' = Phi(lambda-g), A-t*A' = Phi(lambda+g).
            lambda=self%params(1)
            g=log((1.0_dp-t)/t)/(2.0_dp*lambda)
            bracket=normal_cdf(lambda-g)*normal_cdf(lambda+g)+t*(1.0_dp-t)*d2/l
        else
            bracket=(a+(1.0_dp-t)*d1)*(a-t*d1)+t*(1.0_dp-t)*d2/l
        end if
        density=exp(-l*a)/(u(1)*u(2))*max(0.0_dp,bracket)
    end function ev_pdf

    pure real(dp) function ev_logpdf(self,u) result(logdensity)
        class(extreme_value_copula), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)                !! bivariate point in (0,1)^2
        real(dp) :: x,y,t,l,a,d1,d2,bracket,g,lambda
        logdensity=-large_cost
        if (.not.valid_u(self,u)) return
        x=-log(u(1));y=-log(u(2));l=x+y;t=x/l
        call self%pickands(t,a,d1,d2)
        if (self%kind==hr_id) then
            ! Exact identities avoid catastrophic cancellation for weak HR density:
            ! A+(1-t)A' = Phi(lambda-g), A-t*A' = Phi(lambda+g).
            lambda=self%params(1)
            g=log((1.0_dp-t)/t)/(2.0_dp*lambda)
            bracket=normal_cdf(lambda-g)*normal_cdf(lambda+g)+t*(1.0_dp-t)*d2/l
        else
            bracket=(a+(1.0_dp-t)*d1)*(a-t*d1)+t*(1.0_dp-t)*d2/l
        end if
        if (.not.ieee_is_finite(bracket).or.bracket<=0.0_dp) return
        logdensity=-l*a-log(u(1))-log(u(2))+log(bracket)
    end function ev_logpdf

    pure real(dp) function ev_cond21(self,u) result(value)
        !! P(U2<=u2 | U1=u1) = partial derivative of C with respect to u1.
        class(extreme_value_copula), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)                !! bivariate point in (0,1)^2
        real(dp) :: x,y,t,l,a,d1,d2,g,lambda
        value=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.valid_u(self,u)) return
        x=-log(u(1));y=-log(u(2));l=x+y;t=x/l
        call self%pickands(t,a,d1,d2)
        if (self%kind==hr_id) then
            lambda=self%params(1)
            g=log((1.0_dp-t)/t)/(2.0_dp*lambda)
            value=exp(-l*a)/u(1)*normal_cdf(lambda-g)
        else
            value=exp(-l*a)/u(1)*(a+(1.0_dp-t)*d1)
        end if
    end function ev_cond21

    pure real(dp) function ev_cond12(self,u) result(value)
        !! P(U1<=u1 | U2=u2) = partial derivative of C with respect to u2.
        class(extreme_value_copula), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)                !! bivariate point in (0,1)^2
        real(dp) :: x,y,t,l,a,d1,d2,g,lambda
        value=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.valid_u(self,u)) return
        x=-log(u(1));y=-log(u(2));l=x+y;t=x/l
        call self%pickands(t,a,d1,d2)
        if (self%kind==hr_id) then
            lambda=self%params(1)
            g=log((1.0_dp-t)/t)/(2.0_dp*lambda)
            value=exp(-l*a)/u(2)*normal_cdf(lambda+g)
        else
            value=exp(-l*a)/u(2)*(a-t*d1)
        end if
    end function ev_cond12

    pure real(dp) function ev_upper_tail(self) result(tail)
        !! Bivariate upper-tail dependence coefficient lambda_U = 2 - 2*A(1/2).
        class(extreme_value_copula), intent(in) :: self !! initialized copula
        real(dp) :: a,d1,d2
        call self%pickands(0.5_dp,a,d1,d2)
        tail=2.0_dp*(1.0_dp-a)
    end function ev_upper_tail

    pure real(dp) function ev_loglik(self,data) result(value)
        class(extreme_value_copula), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: data(:,:)          !! pseudo-observations (n,2)
        integer :: i
        real(dp) :: f
        value=-large_cost
        if (self%status/=0.or.size(data,2)/=2.or.size(data,1)==0) return
        if (.not.all(ieee_is_finite(data))) return
        if (any(data<=0.0_dp).or.any(data>=1.0_dp)) return
        value=0.0_dp
        do i=1,size(data,1)
            f=self%logpdf(data(i,:))
            if (f<=-0.5_dp*large_cost) then
                value=-large_cost
                return
            end if
            value=value+f
        end do
    end function ev_loglik

    pure logical function valid_u(self,u)
        class(extreme_value_copula), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)                !! bivariate probability point
        valid_u=.false.
        if (self%status/=0.or.size(u)/=2) return
        if (.not.all(ieee_is_finite(u))) return
        valid_u=all(u>0.0_dp).and.all(u<1.0_dp)
    end function valid_u

    pure real(dp) function normal_cdf(z)
        real(dp), intent(in) :: z                  !! standard normal quantile
        normal_cdf=0.5_dp*erfc(-z/sqrt2)
    end function normal_cdf

    pure real(dp) function normal_pdf(z)
        real(dp), intent(in) :: z                  !! standard normal quantile
        normal_pdf=invsqrt2pi*exp(-0.5_dp*z*z)
    end function normal_pdf

    pure real(dp) function sigmoid(z)
        real(dp), intent(in) :: z                  !! real unconstrained parameter
        if (z>=0.0_dp) then
            sigmoid=1.0_dp/(1.0_dp+exp(-z))
        else
            sigmoid=exp(z)/(1.0_dp+exp(z))
        end if
        sigmoid=max(1.0e-9_dp,min(1.0_dp-1.0e-9_dp,sigmoid))
    end function sigmoid

    function ev_fit_mle(data,family,start_params,max_iter,tol) result(fit)
        !! Copula pseudo-MLE using unconstrained Nelder-Mead parameter search.
        !! Supports Husler-Reiss lambda and asymmetric logistic (a1,a2,theta).
        real(dp), intent(in) :: data(:,:)           !! pseudo-observations (n,2) in (0,1)
        character(len=*), intent(in) :: family     !! 'husler_reiss' or 'asym_logistic'
        real(dp), intent(in), optional :: start_params(:) !! model-scale starting point
        integer, intent(in), optional :: max_iter  !! maximum simplex iterations (default 1000)
        real(dp), intent(in), optional :: tol      !! convergence tolerance (default 1e-8)
        type(extreme_value_fit_results) :: fit     !! fitted copula, log likelihood
        real(dp) :: verts(3,4),obj(4),cent(3),trial(3),other(3),ft,fe,fc
        real(dp) :: z(3),tolerance,fspread,diam
        integer :: q,it,i,j,best,limit
        fit%message='At least four valid bivariate pseudo-observations are required'
        if (size(data,2)/=2.or.size(data,1)<4) return
        if (.not.all(ieee_is_finite(data))) return
        if (any(data<=0.0_dp).or.any(data>=1.0_dp)) return
        select case(family)
        case('husler_reiss')
            q=1
            fit%model=ev_husler_reiss(1.0_dp)
        case('asym_logistic')
            q=3
            fit%model=ev_asym_logistic(0.85_dp,0.85_dp,0.6_dp)
        case default
            fit%message='Supported MLE families are husler_reiss and asym_logistic'
            return
        end select
        if (present(start_params)) then
            fit%message='Invalid model-scale starting parameters'
            if (size(start_params)/=q) return
            if (.not.all(ieee_is_finite(start_params))) return
            if (q==1) then
                fit%model=ev_husler_reiss(start_params(1))
            else
                fit%model=ev_asym_logistic(start_params(1),start_params(2),start_params(3))
            end if
            if (fit%model%status/=0) return
        end if
        limit=1000
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter and tol must be finite and positive'
        if (limit<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        z=0.0_dp
        if (q==1) then
            z(1)=log(fit%model%params(1))
        else
            do j=1,3
                z(j)=log(max(1.0e-9_dp,min(1.0_dp-1.0e-9_dp,fit%model%params(j)))/ &
                    max(1.0e-9_dp,1.0_dp-min(1.0_dp-1.0e-9_dp,fit%model%params(j))))
            end do
        end if
        verts=0.0_dp;verts(1:q,1)=z(1:q)
        do j=1,q
            verts(1:q,j+1)=z(1:q)
            verts(j,j+1)=verts(j,j+1)+0.32_dp
        end do
        obj=large_cost
        do j=1,q+1
            obj(j)=objective(verts(1:q,j))
        end do
        fit%message='Nelder-Mead optimization did not converge'
        do it=1,limit
            ! Sort q+1 simplex vertices in ascending objective value.
            do i=1,q
                do j=i+1,q+1
                    if (obj(j)<obj(i)) then
                        ft=obj(i);obj(i)=obj(j);obj(j)=ft
                        z(1:q)=verts(1:q,i)
                        verts(1:q,i)=verts(1:q,j)
                        verts(1:q,j)=z(1:q)
                    end if
                end do
            end do
            fspread=maxval(abs(obj(1:q+1)-obj(1)))
            diam=maxval(abs(verts(1:q,2:q+1)-spread(verts(1:q,1),2,q)))
            if (fspread<=tolerance*(1.0_dp+abs(obj(1))).and.diam<=sqrt(tolerance)) then
                fit%converged=.true.
                exit
            end if
            cent(1:q)=sum(verts(1:q,1:q),dim=2)/real(q,dp)
            trial(1:q)=2.0_dp*cent(1:q)-verts(1:q,q+1)
            ft=objective(trial(1:q))
            if (ft<obj(1)) then
                other(1:q)=cent(1:q)+2.0_dp*(trial(1:q)-cent(1:q))
                fe=objective(other(1:q))
                if (fe<ft) then
                    verts(1:q,q+1)=other(1:q);obj(q+1)=fe
                else
                    verts(1:q,q+1)=trial(1:q);obj(q+1)=ft
                end if
            else if (ft<obj(q)) then
                verts(1:q,q+1)=trial(1:q);obj(q+1)=ft
            else
                if (ft<obj(q+1)) then
                    other(1:q)=cent(1:q)+0.5_dp*(trial(1:q)-cent(1:q))
                else
                    other(1:q)=cent(1:q)+0.5_dp*(verts(1:q,q+1)-cent(1:q))
                end if
                fc=objective(other(1:q))
                if (fc<min(ft,obj(q+1))) then
                    verts(1:q,q+1)=other(1:q);obj(q+1)=fc
                else
                    do j=2,q+1
                        verts(1:q,j)=verts(1:q,1)+0.5_dp*(verts(1:q,j)-verts(1:q,1))
                        obj(j)=objective(verts(1:q,j))
                    end do
                end if
            end if
        end do
        fit%iterations=min(it,limit)
        best=minloc(obj(1:q+1),dim=1)
        fit%model=model_from_z(verts(1:q,best))
        fit%loglik=fit%model%loglik(data)
        if (fit%model%status/=0) return
        if (fit%converged) then
            fit%status=0;fit%message='OK'
        else
            fit%status=2
        end if
    contains
        function model_from_z(parameters) result(m)
            real(dp), intent(in) :: parameters(:) !! unconstrained parameters
            type(extreme_value_copula) :: m
            if (q==1) then
                m=ev_husler_reiss(exp(max(-7.0_dp,min(7.0_dp,parameters(1)))))
            else
                m=ev_asym_logistic(sigmoid(parameters(1)),sigmoid(parameters(2)),sigmoid(parameters(3)))
            end if
        end function model_from_z
        real(dp) function objective(parameters) result(f)
            real(dp), intent(in) :: parameters(:) !! unconstrained parameters
            type(extreme_value_copula) :: m
            m=model_from_z(parameters)
            f=-m%loglik(data)
        end function objective
    end function ev_fit_mle
end module statsmodels_extreme_value_copula
