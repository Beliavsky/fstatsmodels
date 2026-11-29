! SPDX-License-Identifier: MIT
! Pearson estimating equation for the Tweedie variance exponent.
! Independent implementation of statsmodels GLM.estimate_tweedie_power.
module statsmodels_tweedie_power
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_glm_power, only: glm_power_results, glm_tweedie_log
    implicit none
    private
    integer, parameter :: dp=real64
    public :: estimate_tweedie_power, tweedie_power_result
    public :: glm_tweedie_fit_power, tweedie_power_fit_result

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
    function estimate_tweedie_power(y, mu, df_resid, low, high, tol, max_iter) result(res)
        real(dp), intent(in) :: y(:)          !! Nonnegative observations
        real(dp), intent(in) :: mu(:)         !! Strictly positive fitted means
        integer, intent(in) :: df_resid       !! Residual degrees of freedom (1..n)
        real(dp), intent(in), optional :: low !! Default 1.01
        real(dp), intent(in), optional :: high !! Default 5
        real(dp), intent(in), optional :: tol !! Relative bracket-width tolerance
        integer, intent(in), optional :: max_iter
        type(tweedie_power_result) :: res
        real(dp), allocatable :: logs(:), residual(:), centers(:), log_r(:), weight(:)
        real(dp) :: a,b,c,fa,fb,fc,deriv,ls,atol,mean_log,ratio,correction,base,roundoff
        integer :: n,it,limit
        n=size(y)
        res%message='Expected finite nonnegative y, positive means, and 1 <= df_resid <= n'
        if (n<2 .or. size(mu)/=n .or. df_resid<1 .or. df_resid>n) return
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
        mean_log=sum(logs)/real(n,dp)
        centers=pack(logs-mean_log,residual>0.0_dp)
        res%status=2
        res%message='Power is unidentified: no variation in log means with nonzero residuals'
        if (size(centers)<2) return
        if (maxval(centers)<=minval(centers)) return
        log_r=log(pack(residual,residual>0.0_dp))
        base=maxval(log_r)
        log_r=2.0_dp*(log_r-base)
        allocate(weight(size(centers)))
        ratio=real(df_resid,dp)/real(n,dp)
        correction=real(n-df_resid,dp)/real(n,dp)*mean_log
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
            ! Algebraically identical to the unweighted statsmodels equation.
            score=ratio*mean_center-correction
            derivative=-ratio*sum(weight*(centers-mean_center)**2)
            log_scale=2.0_dp*base-power*mean_log+shift+log(total)-log(real(df_resid,dp))
        end subroutine evaluate
    end function estimate_tweedie_power

    function glm_tweedie_fit_power(y,x,start_power,low,high,add_intercept,offset,exposure, &
                                   max_iter,tol,relaxation,glm_max_iter,glm_tol) result(res)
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
        res%message='Require 1 < low <= start_power <= high < 2, low < high, positive tolerance and relaxation in (0,1]'
        if (.not.ieee_is_finite(p) .or. .not.ieee_is_finite(a) .or. .not.ieee_is_finite(b) .or. &
            .not.ieee_is_finite(atol) .or. .not.ieee_is_finite(relax)) return
        if (a<=1.0_dp .or. b>=2.0_dp .or. a>=b .or. p<a .or. p>b) return
        if (atol<=0.0_dp .or. relax<=0.0_dp .or. relax>1.0_dp .or. limit<1) return
        do it=1,limit
            res%iterations=it
            res%power=p
            res%fit=glm_tweedie_log(y,x,p,add_intercept=add_intercept,offset=offset,exposure=exposure, &
                                    max_iter=glm_max_iter,tol=glm_tol)
            if (res%fit%status/=0) then
                res%status=2
                res%message='Conditional GLM fit failed: '//trim(res%fit%message)
                return
            end if
            res%power_estimate=estimate_tweedie_power(y,res%fit%fittedvalues,res%fit%df_resid,a,b)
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
