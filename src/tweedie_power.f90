! SPDX-License-Identifier: MIT
! Pearson estimating equation for the Tweedie variance exponent.
! Independent implementation of statsmodels GLM.estimate_tweedie_power.
module statsmodels_tweedie_power
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_glm_power, only: glm_power_results, glm_tweedie_log, prepare_power_weights
    implicit none
    private
    integer, parameter :: dp=real64
    public :: estimate_tweedie_power, tweedie_power_result
    public :: glm_tweedie_fit_power, tweedie_power_fit_result

    interface estimate_tweedie_power
        module procedure estimate_tweedie_power_integer, estimate_tweedie_power_real
    end interface

    type :: tweedie_power_result
        real(dp) :: power=0.0_dp
        real(dp) :: scale=0.0_dp
        real(dp) :: log_scale=0.0_dp
        real(dp) :: score=0.0_dp
        real(dp) :: score_derivative=0.0_dp
        real(dp) :: score_low=0.0_dp
        real(dp) :: score_high=0.0_dp
        integer :: iterations=0
        integer :: status=1
        logical :: converged=.false.
        character(len=180) :: message='Not estimated'
    end type tweedie_power_result

    type :: tweedie_power_fit_result
        type(glm_power_results) :: fit
        type(tweedie_power_result) :: power_estimate
        real(dp) :: power=0.0_dp
        real(dp) :: power_change=0.0_dp
        integer :: iterations=0
        integer :: status=1
        logical :: converged=.false.
        character(len=180) :: message='Not fitted'
    end type tweedie_power_fit_result
contains
    function estimate_tweedie_power_integer(y, mu, df_resid, low, high, tol, max_iter, &
            freq_weights, var_weights) result(res)
        real(dp), intent(in) :: y(:), mu(:)
        integer, intent(in) :: df_resid
        real(dp), intent(in), optional :: low, high, tol, freq_weights(:), var_weights(:)
        integer, intent(in), optional :: max_iter
        type(tweedie_power_result) :: res
        res=estimate_tweedie_power_real(y,mu,real(df_resid,dp),low,high,tol,max_iter,freq_weights,var_weights)
    end function estimate_tweedie_power_integer

    function estimate_tweedie_power_real(y, mu, df_resid, low, high, tol, max_iter, &
            freq_weights, var_weights) result(res)
        real(dp), intent(in) :: y(:)          !! Nonnegative observations
        real(dp), intent(in) :: mu(:)         !! Strictly positive fitted means
        real(dp), intent(in) :: df_resid      !! Positive effective residual degrees of freedom
        real(dp), intent(in), optional :: low !! Default 1.01
        real(dp), intent(in), optional :: high !! Default 5
        real(dp), intent(in), optional :: tol !! Relative bracket-width tolerance
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        type(tweedie_power_result) :: res
        real(dp), allocatable :: fw(:),vw(:),iw(:)
        logical, allocatable :: active(:)
        logical :: ok
        real(dp), allocatable :: logs(:), residual(:), centers(:), log_r(:), weight(:)
        real(dp) :: a,b,c,fa,fb,fc,deriv,ls,atol,mean_log,ratio,correction,base,roundoff,n_eff,w_total,log_weight_sum
        integer :: n,it,limit
        n=size(y)
        res%message='Expected finite nonnegative y and positive means'
        if (n<2 .or. size(mu)/=n) return
        res%message='Invalid weights or effective residual degrees of freedom'
        call prepare_power_weights(n,0,freq_weights,var_weights,fw,vw,iw,n_eff,ok)
        if (.not.ok.or..not.ieee_is_finite(df_resid)) return
        if (df_resid<=0.0_dp.or.df_resid>n_eff) return
        res%message='Expected finite nonnegative y and positive means'
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(mu))) return
        if (any(y<0.0_dp) .or. any(mu<=0.0_dp)) return
        a=1.01_dp
        b=5.0_dp
        atol=1.0e-10_dp
        limit=200
        if (present(low)) a=low
        if (present(high)) b=high
        if (present(tol)) atol=tol
        if (present(max_iter)) limit=max_iter
        res%message='Require finite ordered bounds in [-1000,1000], positive tolerance and max_iter'
        if (.not.ieee_is_finite(a) .or. .not.ieee_is_finite(b) .or. .not.ieee_is_finite(atol)) return
        if (a>=b .or. max(abs(a),abs(b))>1000.0_dp .or. atol<=0.0_dp .or. limit<1) return
        logs=log(mu)
        residual=abs(y-mu)
        ! Upstream uses iweights=freq_weights*var_weights in BOTH terms of
        ! the estimating equation and sum(freq_weights) in the denominator.
        w_total=sum(iw)
        mean_log=dot_product(iw/w_total,logs)
        active=(residual>0.0_dp.and.fw>0.0_dp)
        centers=pack(logs-mean_log,active)
        res%status=2
        res%message='Power is unidentified: no variation in log means with nonzero residuals'
        if (size(centers)<2) return
        if (maxval(centers)<=minval(centers)) return
        log_r=log(pack(residual,active))
        base=maxval(log_r)
        log_r=2.0_dp*(log_r-base)+log(pack(iw,active))
        log_weight_sum=maxval(log_r)
        log_r=log_r-log_weight_sum
        allocate(weight(size(centers)))
        ratio=df_resid/n_eff
        correction=((w_total-df_resid)/n_eff)*mean_log
        call evaluate(a,fa,deriv,ls)
        call evaluate(b,fb,deriv,ls)
        res%score_low=fa
        res%score_high=fb
        roundoff=16.0_dp*epsilon(1.0_dp)*max(abs(correction),ratio*maxval(abs(centers)))
        if (abs(fa)<=roundoff) fa=0.0_dp
        if (abs(fb)<=roundoff) fb=0.0_dp
        res%status=3
        res%message='Pearson equation has no sign-changing root in the specified interval'
        if (correction/ratio<=minval(centers) .or. correction/ratio>=maxval(centers)) return
        if (fa<0.0_dp .or. fb>0.0_dp) return
        ! A flat numerical score cannot identify a unique root.
        if (abs(fa)+abs(fb)<=tiny(1.0_dp)) then
            res%status=2
            res%message='Pearson equation is numerically flat over the bracket'
            return
        end if
        c=a
        if (abs(fb)<=tiny(1.0_dp)) then
            c=b
        else if (abs(fa)>tiny(1.0_dp)) then
            do it=1,limit
                c=a+0.5_dp*(b-a)
                call evaluate(c,fc,deriv,ls)
                res%iterations=it
                if (abs(fc)<=tiny(1.0_dp) .or. b-a<=atol*max(1.0_dp,abs(c))) exit
                if (fc>0.0_dp) then
                    if (c<=a) exit
                    a=c
                else
                    if (c>=b) exit
                    b=c
                end if
            end do
            if (it>limit) then
                res%status=5
                res%message='Pearson equation iteration limit reached'
                return
            end if
        end if
        call evaluate(c,res%score,res%score_derivative,res%log_scale)
        res%power=c
        res%status=4
        res%message='Estimated dispersion is outside the normal floating-point range'
        if (res%log_scale<log(tiny(1.0_dp)) .or. res%log_scale>=log(huge(1.0_dp))) return
        res%scale=exp(res%log_scale)
        res%status=0
        res%converged=.true.
        res%message='Converged'
    contains
        subroutine evaluate(power, score, derivative, log_scale)
            real(dp), intent(in) :: power
            real(dp), intent(out) :: score
            real(dp), intent(out) :: derivative
            real(dp), intent(out) :: log_scale
            real(dp) :: shift,total,mean_center
            weight=log_r-power*centers
            shift=maxval(weight)
            weight=exp(weight-shift)
            total=sum(weight)
            weight=weight/total
            mean_center=dot_product(weight,centers)
            ! Algebraically identical to the weighted statsmodels equation.
            score=ratio*mean_center-correction
            derivative=-ratio*sum(weight*(centers-mean_center)**2)
            log_scale=2.0_dp*base-power*mean_log+log_weight_sum+shift+log(total)-log(df_resid)
        end subroutine evaluate
    end function estimate_tweedie_power_real

    function glm_tweedie_fit_power(y,x,start_power,low,high,add_intercept,offset,exposure, &
                                   max_iter,tol,relaxation,glm_max_iter,glm_tol,freq_weights,var_weights,scale_type) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: start_power
        real(dp), intent(in), optional :: low
        real(dp), intent(in), optional :: high
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        real(dp), intent(in), optional :: exposure(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: relaxation
        integer, intent(in), optional :: glm_max_iter
        real(dp), intent(in), optional :: glm_tol
        real(dp), intent(in), optional :: freq_weights(:), var_weights(:)
        character(len=*), intent(in), optional :: scale_type
        type(tweedie_power_fit_result) :: res
        real(dp) :: p,a,b,atol,relax
        integer :: it,limit
        p=1.5_dp
        a=1.01_dp
        b=1.99_dp
        atol=1.0e-7_dp
        relax=1.0_dp
        limit=100
        if (present(start_power)) p=start_power
        if (present(low)) a=low
        if (present(high)) b=high
        if (present(tol)) atol=tol
        if (present(relaxation)) relax=relaxation
        if (present(max_iter)) limit=max_iter
        res%message='Require 0 <= low <= start_power <= high <= 4, ordered bounds and positive tolerance/relaxation'
        if (.not.ieee_is_finite(p) .or. .not.ieee_is_finite(a) .or. .not.ieee_is_finite(b) .or. &
            .not.ieee_is_finite(atol) .or. .not.ieee_is_finite(relax)) return
        if (a<0.0_dp .or. b>4.0_dp .or. a>=b .or. p<a .or. p>b) return
        if (b>=2.0_dp.and.any(y<=0.0_dp)) then
            res%message='Power brackets reaching 2 or higher require strictly positive responses'
            return
        end if
        if (atol<=0.0_dp .or. relax<=0.0_dp .or. relax>1.0_dp .or. limit<1) return
        do it=1,limit
            res%iterations=it
            res%power=p
            res%fit=glm_tweedie_log(y,x,p,add_intercept=add_intercept,offset=offset,exposure=exposure, &
                                    max_iter=glm_max_iter,tol=glm_tol,freq_weights=freq_weights, &
                                    var_weights=var_weights,scale_type=scale_type)
            if (res%fit%status/=0) then
                res%status=2
                res%message='Conditional GLM fit failed: '//trim(res%fit%message)
                return
            end if
            res%power_estimate=estimate_tweedie_power(y,res%fit%fittedvalues,res%fit%df_resid,a,b, &
                freq_weights=freq_weights,var_weights=var_weights)
            if (res%power_estimate%status/=0) then
                res%status=3
                res%message='Conditional power estimate failed: '//trim(res%power_estimate%message)
                return
            end if
            res%power_change=res%power_estimate%power-p
            if (abs(res%power_change)<=atol*max(1.0_dp,abs(p))) then
                res%status=0
                res%converged=.true.
                res%message='Converged'
                return
            end if
            p=max(a,min(b,p+relax*res%power_change))
        end do
        res%status=4
        res%message='Alternating variance-power and GLM estimation reached the iteration limit'
    end function glm_tweedie_fit_power
end module statsmodels_tweedie_power
