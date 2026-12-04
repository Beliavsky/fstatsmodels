! SPDX-License-Identifier: MIT
! Binary and generalized linear mean marginal effects with analytical delta-method inference.
! Independent implementation of the mathematical definitions in statsmodels.
module statsmodels_binary_margins
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_normal, only: normal_isf
    use scifort_math, only: expm1_safe
    use statsmodels_count_margins, only: inflation_probability, inflation_logcdf, inflation_derivative
    implicit none
    private
    integer, parameter :: dp=real64
    public :: binary_marginal_effects, binary_marginal_effects_results
    public :: count_mean_marginal_effects, glm_mean_marginal_effects
    public :: glm_link_derivatives ! Shared inverse-link derivatives for GLM diagnostics
    public :: link_derivatives ! Shared stable binary-link derivatives for likelihoods

    type :: binary_marginal_effects_results
        integer :: status=1, n_eval=0
        character(len=160) :: message='Not evaluated'
        character(len=8) :: at='overall'
        character(len=4) :: method='dydx'
        character(len=20) :: link='logit'
        real(dp) :: alpha=0.05_dp
        logical :: has_inference=.false.
        integer, allocatable :: regressor_index(:), regressor_type(:)
        real(dp), allocatable :: margeff(:), margeff_obs(:,:)
        real(dp), allocatable :: jacobian(:,:), margeff_cov(:,:)
        real(dp), allocatable :: margeff_se(:), zvalues(:), pvalues(:), lower(:), upper(:)
    end type binary_marginal_effects_results

    interface glm_mean_marginal_effects
        module procedure binary_marginal_effects
    end interface
contains
    function binary_marginal_effects(params,x,link,cov_params,inserted_intercept,at,method,dummy,count, &
        atexog,alpha,offset,exposure,positive_mean,probability_mean,nb_alpha,link_power,signed_inverse) result(res)
        !! x is the reference design (used to classify variables); atexog sets evaluation rows.
        real(dp), intent(in) :: params(:)
        real(dp), intent(in) :: x(:,:)
        character(len=*), intent(in) :: link
        real(dp), intent(in), optional :: cov_params(:,:)
        logical, intent(in), optional :: inserted_intercept
        character(len=*), intent(in), optional :: at
        character(len=*), intent(in), optional :: method
        logical, intent(in), optional :: dummy
        logical, intent(in), optional :: count
        real(dp), intent(in), optional :: atexog(:,:)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: offset(:), exposure(:)
        logical, intent(in), optional :: positive_mean !! Require positive identity/square-root-link mean
        logical, intent(in), optional :: probability_mean !! Constrain binomial identity/log means to (0,1)
        real(dp), intent(in), optional :: nb_alpha, link_power !! Fixed NB2 alpha and power-link exponent
        logical, intent(in), optional :: signed_inverse !! Permit negative inverse-link means (Gaussian)
        type(binary_marginal_effects_results) :: res
        real(dp), allocatable :: reference(:,:), design(:,:), row(:), tmp(:), row0(:), row1(:), &
            effect(:), jac(:,:), cov(:,:), intermediate(:,:), fixed(:)
        integer, allocatable :: indices(:), kinds(:)
        logical :: discrete, counts, logy, logx, per_obs, valid, binary, inserted
        integer :: k,n,r,h,i,v
        real(dp) :: fac,step,critical,variance,roundoff,nan,invn,lower,upper,eta,eta0,eta1, &
            val,der,curv,val0,val1,der0,der1,unused,delta,diff,high
        character(len=:), allocatable :: where_at,transform
        character(len=20) :: lk
        logical :: new_link, positive, probability
        real(dp) :: a_nb, p_link

        res%message='Need finite coefficients and a supported GLM link'
        k=size(params)
        if (k<1.or..not.all(ieee_is_finite(params))) return
        select case(trim(link))
        case('logit','probit','log','sqrt','cloglog','loglog','cauchit','logc','negative_binomial','power')
            lk=link
        case('cauchy')
            lk='cauchit'
        case('log-complement','log_complement')
            lk='logc'
        case('identity','ident')
            lk='ident'
        case('inverse','inverse_power','inv')
            lk='inv'
        case('inverse_squared','invsq')
            lk='invsq'
        case default
            return
        end select
        new_link=lk/='logit'.and.lk/='probit'.and.lk/='log'
        res%link=lk
        positive=.false.
        if (present(positive_mean)) positive=positive_mean
        probability=.false.
        if (present(probability_mean)) probability=probability_mean
        a_nb=1.0_dp; p_link=1.0_dp
        if (present(nb_alpha)) a_nb=nb_alpha
        if (present(link_power)) p_link=link_power
        if (lk=='negative_binomial') then
            if (.not.ieee_is_finite(a_nb).or.a_nb<=0.0_dp) return
        end if
        if (lk=='power') then
            if (.not.ieee_is_finite(p_link).or.p_link==0.0_dp) return
        end if
        inserted=.false.
        if (present(inserted_intercept)) inserted=inserted_intercept
        res%message='Invalid marginal-effect evaluation option or transformation'
        where_at='overall'; transform='dydx'
        if (present(at)) where_at=trim(adjustl(at))
        if (present(method)) transform=trim(adjustl(method))
        select case(where_at)
        case('overall','mean','median','zero','all')
        case default
            return
        end select
        select case(transform)
        case('dydx','eydx','dyex','eyex')
        case default
            return
        end select
        res%at=where_at; res%method=transform
        logy=transform(1:2)=='ey'; logx=transform(3:4)=='ex'; per_obs=where_at=='all'
        discrete=.false.; counts=.false.
        if (present(dummy)) discrete=dummy
        if (present(count)) counts=count
        res%message='Discrete effects require dydx or eydx and overall, mean or all'
        if ((discrete.or.counts).and.(logx.or.where_at=='median'.or.where_at=='zero')) return
        res%alpha=0.05_dp
        if (present(alpha)) res%alpha=alpha
        res%message='alpha must be finite, strictly between zero and one'
        if (.not.ieee_is_finite(res%alpha)) return
        if (res%alpha<=0.0_dp.or.res%alpha>=1.0_dp.or.0.5_dp*res%alpha<=0.0_dp) return
        res%message='Supply a finite reference design (or fit a model with a stored design)'
        call margins_design(x,inserted,k,reference,valid)
        if (.not.valid) return
        allocate(indices(k),kinds(k)); r=0
        do h=1,k
            lower=minval(reference(:,h)); upper=maxval(reference(:,h))
            if (lower==upper) cycle ! exclude all constant columns, not just an intercept
            r=r+1; indices(r)=h; kinds(r)=0
            binary=lower==0.0_dp.and.upper==1.0_dp.and.all(reference(:,h)==anint(reference(:,h)))
            if (binary.and.discrete) kinds(r)=1
            if (counts.and..not.binary.and.lower>=0.0_dp.and. &
                all(reference(:,h)==anint(reference(:,h)))) kinds(r)=2
        end do
        res%message='No nonconstant regressors in the reference design'
        if (r==0) return
        res%regressor_index=indices(:r); res%regressor_type=kinds(:r)
        res%message='Invalid evaluation design'
        if (present(atexog)) then
            call margins_design(atexog,inserted,k,design,valid)
            if (.not.valid) return
        else
            design=reference
        end if
        n=size(design,1)
        allocate(fixed(n)); fixed=0.0_dp
        res%message='Need finite offsets and positive exposures on the evaluation design'
        if (present(offset)) then
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            fixed=offset
        end if
        if (present(exposure)) then
            if (lk/='log'.or.probability) return
            if (size(exposure)/=n.or..not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            fixed=fixed+log(exposure)
        end if
        if (.not.all(ieee_is_finite(fixed))) return
        select case(where_at)
        case('mean')
            ! Scale before summing to avoid overflowing the unscaled column sums.
            design=reshape(sum(design/real(n,dp),dim=1),[1,k])
            fixed=[sum(fixed/real(n,dp))]
        case('median')
            allocate(tmp(n),row(k))
            do h=1,k
                tmp=design(:,h)
                call margins_sort(tmp,1,n)
                row(h)=0.5_dp*tmp((n+1)/2)+0.5_dp*tmp(n/2+1)
            end do
            tmp=fixed
            call margins_sort(tmp,1,n)
            fixed=[0.5_dp*tmp((n+1)/2)+0.5_dp*tmp(n/2+1)]
            design=reshape(row,[1,k]); deallocate(tmp,row)
        case('zero')
            allocate(row(k)); row=reference(1,:)
            row(indices(:r))=0.0_dp
            design=reshape(row,[1,k]); deallocate(row)
            fixed=[sum(fixed/real(n,dp))]
        end select
        n=size(design,1); res%n_eval=n
        invn=1.0_dp/real(n,dp)
        allocate(row(k),row0(k),row1(k),effect(r))
        if (per_obs) then
            allocate(res%margeff_obs(n,r))
        else
            allocate(res%margeff(r),jac(r,k)); res%margeff=0.0_dp; jac=0.0_dp
        end if
        res%message='Nonfinite prediction or marginal-effect calculation'
        do i=1,n
            row=design(i,:)
            eta=dot_product(row,params)+fixed(i)
            if (.not.valid_evaluation(eta)) return
            if (positive.and.(lk=='ident'.or.lk=='sqrt').and.eta<=0.0_dp) return
            if (lk=='log'.and..not.logy) then
                if (eta>log(huge(1.0_dp))) return
            end if
            call glm_link_derivatives(eta,lk,logy,val,der,curv,a_nb,p_link)
            if (new_link.and..not.all(ieee_is_finite([val,der,curv]))) return
            do v=1,r
                h=indices(v)
                if (kinds(v)==0) then
                    fac=1.0_dp
                    if (logx) fac=row(h)
                    effect(v)=fac*params(h)*der
                    if (per_obs) cycle
                    jac(v,:)=jac(v,:)+invn*fac*params(h)*curv*row
                    jac(v,h)=jac(v,h)+invn*fac*der
                else
                    row0=row; row1=row; step=1.0_dp
                    if (kinds(v)==1) then
                        row0(h)=0.0_dp; row1(h)=1.0_dp
                    else
                        row0(h)=row(h)-1.0_dp; row1(h)=row(h)+1.0_dp; step=0.5_dp
                    end if
                    eta0=dot_product(row0,params)+fixed(i); eta1=dot_product(row1,params)+fixed(i)
                    if (.not.valid_evaluation(eta0).or..not.valid_evaluation(eta1)) return
                    if (positive.and.(lk=='ident'.or.lk=='sqrt').and.min(eta0,eta1)<=0.0_dp) return
                    if (lk=='log') then
                        ! Use the known predictor difference rather than subtracting large offsets.
                        delta=params(h)*(row1(h)-row0(h))
                        if (.not.ieee_is_finite(delta)) return
                        if (logy) then
                            effect(v)=step*delta
                            if (.not.per_obs) jac(v,h)=jac(v,h)+invn*step*(row1(h)-row0(h))
                        else
                            high=max(eta0,eta1)
                            if (high>log(huge(1.0_dp))) return
                            diff=sign(exp(high)*(-expm1_safe(-abs(delta))),delta)
                            effect(v)=step*diff
                            if (.not.per_obs) then
                                if (delta>=0.0_dp) then
                                    jac(v,:)=jac(v,:)+invn*step*diff*row0
                                    jac(v,h)=jac(v,h)+invn*step*exp(eta1)*(row1(h)-row0(h))
                                else
                                    jac(v,:)=jac(v,:)+invn*step*diff*row1
                                    jac(v,h)=jac(v,h)+invn*step*exp(eta0)*(row1(h)-row0(h))
                                end if
                            end if
                        end if
                        cycle
                    end if
                    if (lk=='ident'.and..not.logy) then
                        effect(v)=step*params(h)*(row1(h)-row0(h))
                        if (.not.per_obs) jac(v,h)=jac(v,h)+invn*step*(row1(h)-row0(h))
                        cycle
                    end if
                    call glm_link_derivatives(eta0,lk,logy,val0,der0,unused,a_nb,p_link)
                    call glm_link_derivatives(eta1,lk,logy,val1,der1,unused,a_nb,p_link)
                    if (.not.all(ieee_is_finite([val0,val1,der0,der1]))) return
                    if (.not.new_link.and..not.logy.and.min(eta0,eta1)>0.0_dp) then
                        ! Difference of complementary tails, avoiding subtraction from one.
                        effect(v)=step*(inflation_probability(-eta0,lk)-inflation_probability(-eta1,lk))
                    else
                        effect(v)=step*(val1-val0)
                    end if
                    if (per_obs) cycle
                    jac(v,:)=jac(v,:)+invn*step*(der1*row1-der0*row0)
                end if
            end do
            if (.not.all(ieee_is_finite(effect))) return
            if (per_obs) then
                res%margeff_obs(i,:)=effect
            else
                res%margeff=res%margeff+invn*effect
            end if
        end do
        res%status=0; res%message='OK'
        if (per_obs) return
        if (.not.all(ieee_is_finite(jac)).or..not.all(ieee_is_finite(res%margeff))) then
            res%status=2; res%message='Nonfinite marginal effects or Jacobian'; return
        end if
        res%jacobian=jac
        if (.not.present(cov_params)) then
            res%message='OK; coefficient covariance unavailable, point estimates only'
            return
        end if
        res%status=2; res%message='Invalid coefficient covariance or delta-method variance'
        if (any(shape(cov_params)/=[k,k])) return
        if (.not.all(ieee_is_finite(cov_params))) return
        cov=0.5_dp*cov_params+0.5_dp*transpose(cov_params)
        intermediate=matmul(jac,cov)
        res%margeff_cov=matmul(intermediate,transpose(jac))
        if (.not.all(ieee_is_finite(res%margeff_cov))) return
        res%margeff_cov=0.5_dp*res%margeff_cov+0.5_dp*transpose(res%margeff_cov)
        allocate(res%margeff_se(r),res%zvalues(r),res%pvalues(r),res%lower(r),res%upper(r))
        critical=normal_isf(0.5_dp*res%alpha)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        do v=1,r
            variance=res%margeff_cov(v,v)
            roundoff=128.0_dp*epsilon(1.0_dp)*sum(abs(intermediate(v,:)*jac(v,:)))
            if (variance< -roundoff) return
            variance=max(variance,0.0_dp); res%margeff_cov(v,v)=variance
            res%margeff_se(v)=sqrt(variance)
            res%lower(v)=res%margeff(v)-critical*res%margeff_se(v)
            res%upper(v)=res%margeff(v)+critical*res%margeff_se(v)
            res%zvalues(v)=nan; res%pvalues(v)=nan
            if (variance>0.0_dp) then
                res%zvalues(v)=res%margeff(v)/res%margeff_se(v)
                res%pvalues(v)=erfc(abs(res%zvalues(v))/sqrt(2.0_dp))
            end if
        end do
        res%has_inference=.true.; res%status=0; res%message='OK'
    contains
        pure logical function valid_evaluation(t) result(ok)
            real(dp), intent(in) :: t
            ok=valid_glm_eta(t,lk,logy)
            if (present(signed_inverse)) then
                if (signed_inverse.and.lk=='inv'.and..not.logy.and..not.positive.and..not.probability) &
                    ok=ieee_is_finite(t).and.t/=0.0_dp
            end if
            if (.not.ok) return
            if (probability) then
                if (lk=='ident') ok=t>0.0_dp.and.t<1.0_dp
                if (lk=='log') ok=t<0.0_dp
            end if
        end function valid_evaluation
    end function binary_marginal_effects

    function count_mean_marginal_effects(params,x,cov_params,inserted_intercept,at,method,dummy,count, &
        atexog,alpha,offset,exposure,n_exog) result(res)
        !! Marginal effects of exp(X*beta+offset+log(exposure)). Fixed predictors
        !! are held constant for derivatives and contrasts. Trailing ancillary
        !! parameters (if n_exog is specified) have zero effect on the mean.
        real(dp), intent(in) :: params(:), x(:,:)
        real(dp), intent(in), optional :: cov_params(:,:)
        logical, intent(in), optional :: inserted_intercept
        character(len=*), intent(in), optional :: at, method
        logical, intent(in), optional :: dummy, count
        real(dp), intent(in), optional :: atexog(:,:), alpha, offset(:), exposure(:)
        integer, intent(in), optional :: n_exog
        type(binary_marginal_effects_results) :: res
        real(dp), allocatable :: bcov(:,:), jac(:,:)
        integer :: k,m
        m=size(params); k=m
        if (present(n_exog)) k=n_exog
        res%message='Invalid coefficient count or nonfinite parameters'
        if (k<1.or.k>m.or..not.all(ieee_is_finite(params))) return
        if (present(cov_params)) then
            res%message='Invalid full coefficient covariance'
            if (any(shape(cov_params)/=[m,m])) return
            if (.not.all(ieee_is_finite(cov_params))) return
            bcov=cov_params(:k,:k)
        end if
        res=binary_marginal_effects(params(:k),x,'log',bcov,inserted_intercept,at,method,dummy,count, &
            atexog,alpha,offset,exposure)
        if (allocated(res%jacobian).and.k<m) then
            allocate(jac(size(res%jacobian,1),m)); jac=0.0_dp
            jac(:,:k)=res%jacobian
            call move_alloc(jac,res%jacobian)
        end if
    end function count_mean_marginal_effects

    pure logical function valid_eta(t,link) result(ok)
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: link
        ok=ieee_is_finite(t)
        if (link=='probit') ok=ok.and.abs(t)<sqrt(huge(1.0_dp))
    end function valid_eta

    pure logical function valid_glm_eta(t,link,logy) result(ok)
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: link
        logical, intent(in) :: logy
        ok=valid_eta(t,link)
        if (.not.ok) return
        select case(link)
        case('inv','invsq','power')
            ok=t>0.0_dp
        case('negative_binomial','logc')
            ok=t<0.0_dp
        case('cloglog')
            ok=t<=log(-log(epsilon(1.0_dp)))
        case('loglog')
            ok=-t<log(-log(tiny(1.0_dp)))
        case('sqrt')
            ok=t>=0.0_dp
            if (logy) ok=t>0.0_dp
        case('ident')
            if (logy) ok=t>0.0_dp
        end select
    end function valid_glm_eta

    pure subroutine glm_link_derivatives(t,link,logy,val,der,curv,nb_alpha,link_power)
        ! For a power inverse link F(t)=t**a, derivatives of log F(t)
        ! are a/t and -a/t**2. Use special cases at t=0 and avoid
        ! unnecessary powers or division in the identity case.
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: link
        logical, intent(in) :: logy
        real(dp), intent(out) :: val,der,curv
        real(dp), intent(in) :: nb_alpha,link_power
        real(dp) :: a,u,q,mu,d1,d2,pi,recip
        select case(link)
        case('cloglog','loglog','cauchit','logc','negative_binomial')
            pi=acos(-1.0_dp)
            select case(link)
            case('cloglog')
                u=exp(t); q=exp(-u); mu=-expm1_safe(-u)
                d1=u*q; d2=d1*(1.0_dp-u)
            case('loglog')
                u=exp(-t); mu=exp(-u); d1=u*mu; d2=d1*(u-1.0_dp)
                if (logy) then
                    val=-u; der=u; curv=-u
                    return
                end if
            case('cauchit')
                if (abs(t)>1.0_dp) then
                    recip=1.0_dp/t; mu=atan(abs(recip))/pi
                    if (t>0.0_dp) mu=1.0_dp-mu
                    d1=recip**2/(pi*(1.0_dp+recip**2)); d2=-2.0_dp*recip*d1/(1.0_dp+recip**2)
                else
                    mu=0.5_dp+atan(t)/pi; d1=1.0_dp/(pi*(1.0_dp+t*t)); d2=-2.0_dp*t*d1/(1.0_dp+t*t)
                end if
            case('logc')
                mu=-expm1_safe(t); d1=-exp(t); d2=d1
            case('negative_binomial')
                q=-expm1_safe(t); u=exp(t)
                ! log mean and derivatives avoid cancellation for the canonical link.
                if (logy) then
                    val=t-log(nb_alpha)-log(q); der=1.0_dp/q; curv=(u/q)/q
                    return
                end if
                mu=(u/q)/nb_alpha; d1=mu/q; d2=d1*(1.0_dp+u)/q
            end select
            if (logy) then
                if (mu<=0.0_dp) then
                    val=ieee_value(0.0_dp,ieee_quiet_nan); der=val; curv=val
                    return
                end if
                val=log(mu); der=d1/mu; curv=d2/mu-der*der
            else
                val=mu; der=d1; curv=d2
            end if
            return
        case('power')
            a=1.0_dp/link_power
        case('ident')
            a=1.0_dp
        case('sqrt')
            a=2.0_dp
        case('inv')
            a=-1.0_dp
        case('invsq')
            a=-0.5_dp
        case default
            call link_derivatives(t,link,logy,val,der,curv)
            return
        end select
        if (logy) then
            val=a*log(t); der=a/t; curv=-der/t
        else
            select case(link)
            case('ident')
                val=t; der=1.0_dp; curv=0.0_dp
            case('sqrt')
                val=t*t; der=2.0_dp*t; curv=2.0_dp
            case('inv','invsq','power')
                val=t**a; der=a*(val/t); curv=(a-1.0_dp)*(der/t)
            end select
        end if
    end subroutine glm_link_derivatives

    pure subroutine link_derivatives(t,link,logy,val,der,curv)
        !! Values and first two derivatives of F(t) or log F(t).
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: link
        logical, intent(in) :: logy
        real(dp), intent(out) :: val
        real(dp), intent(out) :: der
        real(dp), intent(out) :: curv
        real(dp) :: a,inv,u,prob,tail
        if (link=='log') then
            if (logy) then
                val=t; der=1.0_dp; curv=0.0_dp
            else
                val=exp(t); der=val; curv=val
            end if
        else if (.not.logy) then
            val=inflation_probability(t,link)
            der=inflation_derivative(t,link)
            if (link=='logit') then
                curv=der*(inflation_probability(-t,link)-val)
            else
                curv=-t*der
            end if
        else
            val=inflation_logcdf(t,link)
            if (link=='logit') then
                prob=inflation_probability(t,link); tail=inflation_probability(-t,link)
                der=tail; curv=-prob*tail
            else if (t< -30.0_dp) then
                ! Asymptotic inverse Mills ratio and its derivative: avoid subtracting t+r.
                a=-t; inv=1.0_dp/a; u=inv*inv
                der=a+inv*(1.0_dp+u*(-2.0_dp+u*(10.0_dp+u*(-74.0_dp+706.0_dp*u))))
                curv=-1.0_dp+u*(1.0_dp+u*(-6.0_dp+u*(50.0_dp+u*(-518.0_dp+6354.0_dp*u))))
            else
                if (t<=0.0_dp) then
                    der=sqrt(2.0_dp/acos(-1.0_dp))/erfc_scaled(-t/sqrt(2.0_dp))
                else
                    der=inflation_derivative(t,link)/inflation_probability(t,link)
                end if
                curv=-der*(t+der)
            end if
        end if
    end subroutine link_derivatives

    subroutine margins_design(x,inserted,k,design,valid)
        real(dp), intent(in) :: x(:,:)
        logical, intent(in) :: inserted
        integer, intent(in) :: k
        real(dp), allocatable, intent(out) :: design(:,:)
        logical, intent(out) :: valid
        valid=.false.
        if (size(x,1)<1.or..not.all(ieee_is_finite(x))) return
        if (inserted.and.size(x,2)==k-1) then
            allocate(design(size(x,1),k)); design(:,1)=1.0_dp; design(:,2:)=x
        else if (size(x,2)==k) then
            design=x
        else
            return
        end if
        valid=.true.
    end subroutine margins_design

    recursive subroutine margins_sort(x,lo,hi)
        real(dp), intent(inout) :: x(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: i,j
        real(dp) :: pivot,t
        if (lo>=hi) return
        i=lo; j=hi; pivot=x(lo+(hi-lo)/2)
        do
            do while (x(i)<pivot)
                i=i+1
            end do
            do while (x(j)>pivot)
                j=j-1
            end do
            if (i>j) exit
            t=x(i); x(i)=x(j); x(j)=t
            i=i+1; j=j-1
            if (i>j) exit
        end do
        if (lo<j) call margins_sort(x,lo,j)
        if (i<hi) call margins_sort(x,i,hi)
    end subroutine margins_sort

end module statsmodels_binary_margins
