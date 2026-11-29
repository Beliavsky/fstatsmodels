! SPDX-License-Identifier: MIT
! Fixed-dispersion elastic-net GLMs with log link and power variance.
module statsmodels_glm_power_enet
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_math, only: expm1_safe
    use statsmodels_glm_power, only: glm_power_results
    use statsmodels_regression, only: add_constant
    use statsmodels_conditional_enet, only: conditional_enet_result, fit_conditional_enet
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    public :: glm_power_fit_regularized, glm_power_regularized_results

    type, extends(glm_power_results) :: glm_power_regularized_results
        type(conditional_enet_result) :: regularization
        real(dp) :: pearson_scale=0.0_dp ! Available only after successful refit with positive residual df
        logical :: has_pearson_scale=.false.
    end type glm_power_regularized_results
contains
    function glm_power_fit_regularized(y,x,family,var_power,alpha,l1_wt,alpha_vector, &
                                       scale,add_intercept,offset,exposure,start_params, &
                                       refit,max_iter,max_cd_iter,tol) result(res)
        !! Minimize deviance/(2*n*scale) + elastic-net penalty, with scale fixed.
        !! Gamma and Tweedie objectives are convex; inverse Gaussian is not.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        character(len=*), intent(in) :: family
        real(dp), intent(in), optional :: var_power ! Required for Tweedie, in (1,2)
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        real(dp), intent(in), optional :: scale ! Fixed dispersion, default 1
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        real(dp), intent(in), optional :: exposure(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_iter
        integer, intent(in), optional :: max_cd_iter
        real(dp), intent(in), optional :: tol
        type(glm_power_regularized_results) :: res
        real(dp), allocatable :: design(:,:),extra(:),logy(:),eta(:),mu(:),score(:),info(:,:)
        real(dp) :: p,phi,pen,ll,nan,shape
        integer :: n,k,i,m,maxit
        logical :: ok

        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%llf=nan
        res%aic=nan
        res%bic_llf=nan
        res%pearson_scale=nan
        res%df_resid=-1
        n=size(y)
        res%nobs=n
        res%family=family
        res%message='Expected finite y(n), x(n,k) with n>=2 and k>=1'
        if (n<2 .or. size(x,1)/=n .or. size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        select case(family)
        case('gamma')
            p=2.0_dp
        case('inverse_gaussian')
            p=3.0_dp
        case('tweedie')
            res%message='Tweedie requires variance power strictly between 1 and 2'
            if (.not.present(var_power)) return
            p=var_power
            if (.not.ieee_is_finite(p)) return
            if (p<=1.0_dp .or. p>=2.0_dp) return
        case default
            res%message='Supported families: gamma, inverse_gaussian, tweedie'
            return
        end select
        if (present(var_power)) then
            res%message='Variance power does not match family'
            if (.not.ieee_is_finite(var_power)) return
            if (var_power/=p) return
        end if
        res%var_power=p
        res%message='Invalid response domain'
        if (any(y<0.0_dp)) return
        if (family/='tweedie' .and. any(y<=0.0_dp)) return
        if (maxval(y)<=0.0_dp) return
        allocate(logy(n),extra(n),eta(n),mu(n))
        logy=0.0_dp
        do i=1,n
            if (y(i)>0.0_dp) logy(i)=log(y(i))
        end do
        ! Explicit numerical envelope, also avoiding overflow in the deviance terms.
        res%message='Positive responses must have absolute log magnitude <= 200'
        if (maxval(abs(logy))>200.0_dp) return
        phi=1.0_dp
        if (present(scale)) phi=scale
        res%message='Scale must be finite and in [exp(-20),exp(20)]'
        if (.not.ieee_is_finite(phi)) return
        if (phi<exp(-20.0_dp) .or. phi>exp(20.0_dp)) return
        res%scale=phi
        extra=0.0_dp
        if (present(offset)) then
            res%message='Offset must be a finite n-vector'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=offset
        end if
        if (present(exposure)) then
            res%message='Exposure must be a positive finite n-vector'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure)) .or. any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        res%inserted_intercept=size(design,2)>size(x,2)
        k=size(design,2)
        allocate(score(k),info(k,k))
        ! Keep the same default penalty as the older elastic_net_fit interface.
        pen=0.05_dp
        if (present(alpha)) pen=alpha
        maxit=500
        if (present(max_iter)) maxit=max_iter
        if (present(alpha_vector)) then
            res%message='Specify alpha or alpha_vector, not both'
            if (present(alpha)) return
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha_vector=alpha_vector, &
                l1_wt=l1_wt,start_params=start_params,refit=refit,max_iter=maxit, &
                max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        else
            res%regularization=fit_conditional_enet(evaluate,k,n,alpha=pen, &
                l1_wt=l1_wt,start_params=start_params,refit=refit,max_iter=maxit, &
                max_cd_iter=max_cd_iter,tol=tol,keep_l1_free=.true.)
        end if
        res%status=res%regularization%status
        res%message=res%regularization%message
        res%converged=res%regularization%converged
        res%iterations=res%regularization%iterations
        if (.not.allocated(res%regularization%params)) return
        res%params=res%regularization%params
        call evaluate(res%params,ll,score,info,ok)
        if (.not.ok) then
            res%status=3
            res%message='Final mean or deviance is invalid'
            res%converged=.false.
            return
        end if
        eta=matmul(design,res%params)+extra
        mu=exp(eta)
        res%fittedvalues=mu
        res%resid_response=y-mu
        res%fitted_variance=phi*mu**p
        res%deviance=-2.0_dp*phi*ll
        res%pearson_chi2=sum((y-mu)**2/mu**p)
        ! Recover the true fixed-scale log density from the saturated density.
        ! Tweedie normalization is not implemented, so only quasi-likelihood is returned.
        select case(family)
        case('gamma')
            shape=1.0_dp/phi
            res%llf=ll-sum(logy)+real(n,dp)*gamma_saturated_constant(shape)
        case('inverse_gaussian')
            res%llf=ll-0.5_dp*(real(n,dp)*log(2.0_dp*pi*phi)+3.0_dp*sum(logy))
        end select
        if (res%regularization%refitted) then
            m=size(res%regularization%selected)
            res%df_resid=n-m
            res%cov_params=res%regularization%cov_params
            allocate(res%bse(k),res%zvalues(k),res%pvalues(k))
            res%bse=sqrt(max(0.0_dp,[(res%cov_params(i,i),i=1,k)]))
            res%zvalues=nan
            res%pvalues=nan
            do i=1,k
                if (res%bse(i)>0.0_dp) then
                    res%zvalues(i)=res%params(i)/res%bse(i)
                    res%pvalues(i)=erfc(abs(res%zvalues(i))/sqrt(2.0_dp))
                end if
            end do
            if (res%df_resid>0) then
                res%pearson_scale=res%pearson_chi2/real(res%df_resid,dp)
                res%has_pearson_scale=.true.
            end if
            res%aic=-2.0_dp*res%llf+2.0_dp*real(m,dp)
            res%bic_llf=-2.0_dp*res%llf+log(real(n,dp))*real(m,dp)
        end if
    contains
        subroutine evaluate(beta,ll,gradient,fisher,ok)
            real(dp), intent(in) :: beta(:)
            real(dp), intent(out) :: ll
            real(dp), intent(out) :: gradient(:)
            real(dp), intent(out) :: fisher(:,:)
            logical, intent(out) :: ok
            real(dp) :: lin(n),w(n),s(n),d,term,total
            integer :: i,j
            ok=.false.
            ll=0.0_dp
            gradient=0.0_dp
            fisher=0.0_dp
            lin=matmul(design,beta)+extra
            if (.not.all(ieee_is_finite(lin))) return
            if (maxval(abs(lin))>40.0_dp) return
            w=exp((2.0_dp-p)*lin)/phi
            total=0.0_dp
            do i=1,n
                if (y(i)>0.0_dp) then
                    d=lin(i)-logy(i)
                    term=exp((2.0_dp-p)*logy(i))*half_deviance_ratio(d,p)
                    s(i)=w(i)*expm1_safe(-d)
                else
                    term=exp((2.0_dp-p)*lin(i))/(2.0_dp-p)
                    s(i)=-w(i)
                end if
                total=total+term
            end do
            ll=-total/phi
            gradient=matmul(transpose(design),s)
            ! Positive Fisher curvature is used even when observed curvature is indefinite.
            do j=1,k
                fisher(:,j)=matmul(transpose(design),w*design(:,j))
            end do
            ok=ieee_is_finite(ll).and.all(ieee_is_finite(gradient)).and.all(ieee_is_finite(fisher))
        end subroutine evaluate
    end function glm_power_fit_regularized

    pure function gamma_saturated_constant(shape) result(v)
        !! shape*log(shape)-shape-log_gamma(shape) without large-term cancellation.
        real(dp), intent(in) :: shape
        real(dp) :: v, r
        if (shape>=100.0_dp) then
            r=1.0_dp/shape
            v=0.5_dp*(log(shape)-log(2.0_dp*pi))-r*(1.0_dp/12.0_dp &
                -r*r*(1.0_dp/360.0_dp-r*r*(1.0_dp/1260.0_dp-r*r/1680.0_dp)))
        else
            v=shape*log(shape)-shape-log_gamma(shape)
        end if
    end function gamma_saturated_constant

    pure function half_deviance_ratio(d,p) result(v)
        !! Half deviance divided by y**(2-p), d=log(mu/y), y>0.
        !! Series near d=0 removes cancellation of the two linear terms.
        real(dp), intent(in) :: d
        real(dp), intent(in) :: p
        real(dp) :: v,a,b,term
        integer :: j
        a=2.0_dp-p
        b=1.0_dp-p
        if (abs(d)<0.1_dp) then
            term=0.5_dp*d*d
            v=term
            do j=3,18
                term=term*d/real(j,dp)
                v=v+term*(a**(j-1)-b**(j-1))
            end do
        else if (a==0.0_dp) then
            v=d-expm1_safe(b*d)/b
        else
            v=expm1_safe(a*d)/a-expm1_safe(b*d)/b
        end if
        v=max(0.0_dp,v)
    end function half_deviance_ratio
end module statsmodels_glm_power_enet
