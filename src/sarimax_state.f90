! SPDX-License-Identifier: MIT
! One-step-ahead Kalman diagnostics and fixed-interval state smoothing for
! statsmodels-fortran SARIMAX.  Uses the fitted model's state representation;
! no re-estimation or external linear algebra library is required.
module statsmodels_sarimax_state
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_sarimax, only : sarimax_results
    use statsmodels_tsa, only : acorr_ljungbox, durbin_watson
    use statsmodels_diagnostic, only : normality_results, diagnostic_results, jarque_bera, het_arch
    implicit none
    private
    integer, parameter :: dp=real64
    public :: sarimax_smooth, sarimax_smoothing_results
    public :: sarimax_diagnostics, sarimax_diagnostic_results

    type :: sarimax_smoothing_results
        !! Filter and fixed-interval smoother at the fitted SARIMAX parameters.
        !! Time axis corresponds to original observations for diffuse models,
        !! or the differenced series for initialization='differenced'.
        integer :: status=1                     !! 0 success
        integer :: nobs=0                       !! number of processed time points
        integer :: nstates=0                    !! Kalman state dimension
        integer :: first_observation=1          !! 1-based original-series time of first output
        integer :: diffuse_periods=0           !! initial diffuse innovations skipped
        real(dp), allocatable :: one_step_forecast(:)       !! prediction on output observation scale
        real(dp), allocatable :: forecast_errors(:)         !! one-step innovations (NaN if diffuse)
        real(dp), allocatable :: forecast_error_variance(:)  !! fitted sigma2 * F_t (NaN if diffuse)
        real(dp), allocatable :: standardized_errors(:)     !! innovation / sqrt(variance)
        real(dp), allocatable :: predicted_state(:,:)        !! (nstates,nobs), before update
        real(dp), allocatable :: filtered_state(:,:)         !! (nstates,nobs), after update
        real(dp), allocatable :: smoothed_state(:,:)         !! (nstates,nobs), conditional on all data
        real(dp), allocatable :: smoothed_signal(:)          !! E[y_t | all y] on output observation scale
        real(dp), allocatable :: smoothed_shock(:)           !! E[eps_t | all y], when MA states exist
        character(len=180) :: message='Not computed'
    end type sarimax_smoothing_results

    type :: sarimax_diagnostic_results
        !! Residual diagnostics from finite standardized one-step innovations.
        integer :: status=1                    !! 0 success
        integer :: nobs=0                      !! regular innovations analyzed
        integer :: ljung_box_lags=0            !! maximum serial-correlation lag
        integer :: model_df=0                  !! p+q+P+Q default degrees-of-freedom correction
        integer :: arch_lags=0                 !! ARCH LM auxiliary regression lags
        real(dp) :: ljung_box_statistic=0.0_dp !! Ljung-Box Q
        real(dp) :: ljung_box_pvalue=0.0_dp    !! chi-square survival probability (NaN if df<=0)
        real(dp) :: jarque_bera_statistic=0.0_dp !! normality chi-square(2)
        real(dp) :: jarque_bera_pvalue=0.0_dp
        real(dp) :: arch_lm_statistic=0.0_dp   !! Engle ARCH LM
        real(dp) :: arch_lm_pvalue=0.0_dp
        real(dp) :: durbin_watson=0.0_dp       !! standardized-residual DW
        character(len=180) :: message='Not computed'
    end type sarimax_diagnostic_results

contains

    function sarimax_smooth(fit) result(res)
        !! Refilter the fitted model and apply an information-form Gaussian
        !! smoother, avoiding the inverse of singular state covariance matrices.
        !! Initial exact-diffuse states need a dedicated diffuse smoother:
        !! their smoothed states are intentionally NaN; t>K are supported.
        type(sarimax_results), intent(in) :: fit !! successfully estimated SARIMAX
        type(sarimax_smoothing_results) :: res !! filter and smoother result
        real(dp), allocatable :: z(:),state(:),pstar(:,:),pinf(:,:)
        real(dp), allocatable :: cov0(:,:),power(:,:),change(:,:),qsub(:,:),tsub(:,:)
        real(dp), allocatable :: obs_offset(:), raw(:), gain(:,:), predcov(:,:,:), raw_error(:), f(:)
        real(dp), allocatable :: rnext(:),rprev(:),kg(:),vs(:),vi(:)
        real(dp) :: v,finf,fstar,nan
        integer :: n,r,k,t,i,j,start,ma_index,ma_order,ar_order,nregular
        logical :: diffuse,regular

        res%message='Model must have status zero'
        if (fit%status/=0) return
        res%message='Missing fitted state space matrices or history'
        if (.not.allocated(fit%history) .or. .not.allocated(fit%transition) .or. &
            .not.allocated(fit%shock_cov) .or. .not.allocated(fit%diff_poly)) return
        r=size(fit%transition,1)
        if (r<1 .or. size(fit%transition,2)/=r .or. &
            size(fit%shock_cov,1)/=r .or. size(fit%shock_cov,2)/=r) return
        k=ubound(fit%diff_poly,1)
        diffuse=fit%diffuse_initialized .and. k>0
        n=fit%n_eff
        start=k+1
        if (diffuse) then
            n=fit%nobs
            start=1
        end if
        if (n<2) return
        if (.not.allocated(fit%exog_history) .or. .not.allocated(fit%exog_params)) return
        if (size(fit%exog_history,1)/=fit%nobs .or. &
            size(fit%exog_history,2)/=fit%n_exog) return
        if (size(fit%exog_params)/=fit%n_exog) return
        if (.not.ieee_is_finite(fit%sigma2) .or. fit%sigma2<=0.0_dp) return

        res%nobs=n
        res%nstates=r
        res%first_observation=start
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        raw=fit%history
        if (fit%n_exog>0) raw=raw-matmul(fit%exog_history,fit%exog_params)
        allocate(z(n),obs_offset(n))
        if (diffuse) then
            z=raw
            obs_offset=fit%history-raw
        else
            do t=1,n
                z(t)=0.0_dp
                obs_offset(t)=0.0_dp
                do j=0,k
                    z(t)=z(t)+fit%diff_poly(j)*raw(t+k-j)
                    obs_offset(t)=obs_offset(t)+fit%diff_poly(j)* &
                        (fit%history(t+k-j)-raw(t+k-j))
                end do
            end do
        end if
        allocate(res%one_step_forecast(n),res%forecast_errors(n), &
            res%forecast_error_variance(n),res%standardized_errors(n), &
            res%predicted_state(r,n),res%filtered_state(r,n), &
            res%smoothed_state(r,n),res%smoothed_signal(n),res%smoothed_shock(n), &
            state(r),pstar(r,r),pinf(r,r),gain(r,n),predcov(r,r,n), &
            raw_error(n),f(n),vi(r),vs(r),rnext(r),rprev(r),kg(r))
        res%forecast_errors=nan
        res%forecast_error_variance=nan
        res%standardized_errors=nan
        res%smoothed_state=nan
        res%smoothed_signal=nan
        res%smoothed_shock=nan
        raw_error=nan
        f=nan
        gain=0.0_dp
        state=0.0_dp
        pinf=0.0_dp
        pstar=0.0_dp

        ! Exact stationary covariance from the discrete Lyapunov equation,
        ! with a separate stationary ARMA sub-block under diffuse integration.
        i=1
        if (diffuse) then
            if (r<=k) then
                res%message='Integrated state has no ARMA component'
                return
            end if
            i=k+1
            do j=1,k
                pinf(j,j)=1.0_dp
            end do
        end if
        tsub=fit%transition(i:r,i:r)
        qsub=fit%shock_cov(i:r,i:r)
        cov0=qsub
        power=tsub
        do j=1,72
            change=matmul(matmul(power,cov0),transpose(power))
            cov0=cov0+change
            if (.not.all(ieee_is_finite(cov0)) .or. &
                maxval(abs(cov0))>1.0e15_dp) then
                res%message='Stationary Lyapunov initialization failed'
                return
            end if
            if (maxval(abs(change))<=2.0e-14_dp*max(1.0_dp,maxval(abs(cov0)))) exit
            power=matmul(power,power)
        end do
        pstar(i:r,i:r)=0.5_dp*(cov0+transpose(cov0))

        nregular=0
        do t=1,n
            res%predicted_state(:,t)=state
            predcov(:,:,t)=pstar
            res%one_step_forecast(t)=state(1)+obs_offset(t)
            if (.not.diffuse) res%one_step_forecast(t)=res%one_step_forecast(t)+fit%mean
            v=z(t)-state(1)
            if (.not.diffuse) v=v-fit%mean
            finf=pinf(1,1)
            fstar=pstar(1,1)
            vi=pinf(:,1)
            vs=pstar(:,1)
            regular=.not.diffuse .or. finf<=1.0e-9_dp
            if (.not.regular) then
                ! Exact diffuse update; first K innovations are not standard
                ! Gaussian errors of a finite-variance observation model.
                res%diffuse_periods=res%diffuse_periods+1
                state=state+vi*(v/finf)
                pinf=pinf-outer(vi,vi)/finf
                pstar=pstar-(outer(vi,vs)+outer(vs,vi))/finf &
                    +(fstar/(finf*finf))*outer(vi,vi)
            else
                if (fstar<=0.0_dp .or. .not.ieee_is_finite(fstar)) then
                    res%message='Nonpositive Kalman forecast variance'
                    return
                end if
                nregular=nregular+1
                raw_error(t)=v
                f(t)=fstar
                gain(:,t)=vs/fstar
                state=state+gain(:,t)*v
                pstar=pstar-outer(vs,vs)/fstar
                res%forecast_errors(t)=v
                res%forecast_error_variance(t)=fit%sigma2*fstar
                res%standardized_errors(t)=v/sqrt(fit%sigma2*fstar)
            end if
            pinf=0.5_dp*(pinf+transpose(pinf))
            pstar=0.5_dp*(pstar+transpose(pstar))
            res%filtered_state(:,t)=state
            if (t<n) then
                state=matmul(fit%transition,state)
                if (diffuse) state(1)=state(1)+fit%mean
                pinf=matmul(matmul(fit%transition,pinf),transpose(fit%transition))
                pstar=matmul(matmul(fit%transition,pstar),transpose(fit%transition))+fit%shock_cov
                pstar=0.5_dp*(pstar+transpose(pstar))
            end if
            if (.not.all(ieee_is_finite(state)) .or. .not.all(ieee_is_finite(pstar))) then
                res%message='Nonfinite Kalman state or covariance'
                return
            end if
        end do
        if (diffuse .and. (res%diffuse_periods/=k .or. nregular/=fit%n_eff)) then
            res%message='Unexpected diffuse collapse count'
            return
        end if
        if (diffuse .and. maxval(abs(pinf))>1.0e-7_dp) then
            res%message='Diffuse covariance did not collapse'
            return
        end if
        ! Information-form backward smoother (Durbin--Koopman):
        ! r_{t-1} = Z' v_t/F_t + (T - T P_t Z'/F_t Z)' r_t,
        ! a_{t|n} = a_t + P_t r_{t-1}.
        ! Works with singular filtered covariances (no matrix inverse).
        rnext=0.0_dp
        do t=n,1,-1
            if (.not.ieee_is_finite(f(t))) exit
            kg=matmul(fit%transition,gain(:,t))
            rprev=matmul(transpose(fit%transition),rnext)
            rprev(1)=rprev(1)-dot_product(kg,rnext)+raw_error(t)/f(t)
            res%smoothed_state(:,t)=res%predicted_state(:,t)+matmul(predcov(:,:,t),rprev)
            res%smoothed_signal(t)=res%smoothed_state(1,t)+obs_offset(t)
            if (.not.diffuse) res%smoothed_signal(t)=res%smoothed_signal(t)+fit%mean
            rnext=rprev
        end do
        ar_order=fit%order(1)+fit%seasonal_order(1)*max(1,fit%seasonal_order(4))
        ma_order=fit%order(3)+fit%seasonal_order(3)*max(1,fit%seasonal_order(4))
        if (ma_order>0) then
            ma_index=max(1,ar_order)+1
            if (diffuse) ma_index=ma_index+k
            if (ma_index<=r) res%smoothed_shock=res%smoothed_state(ma_index,:)
        end if
        res%status=0
        if (diffuse) then
            res%message='OK (regular-state smoothing after exact diffuse collapse)'
        else
            res%message='OK (stationary Gaussian state smoothing)'
        end if
    end function sarimax_smooth

    function sarimax_diagnostics(fit,lags,model_df,arch_lags) result(res)
        !! Ljung-Box, Jarque-Bera, ARCH LM and Durbin-Watson diagnostics
        !! of finite standardized one-step-ahead innovations.
        type(sarimax_results), intent(in) :: fit  !! fitted SARIMAX model
        integer, intent(in), optional :: lags    !! Ljung-Box maximum lag (default min(10,n/5))
        integer, intent(in), optional :: model_df !! chi-square df adjustment (default p+q+P+Q)
        integer, intent(in), optional :: arch_lags !! ARCH LM lags (default min(5,n/5))
        type(sarimax_diagnostic_results) :: res
        type(sarimax_smoothing_results) :: smoother
        type(normality_results) :: normality
        type(diagnostic_results) :: arch
        real(dp), allocatable :: z(:),lb_stat(:),lb_p(:)
        integer :: n,l,df,al
        smoother=sarimax_smooth(fit)
        if (smoother%status/=0) then
            res%message='Kalman refiltering failed: '//trim(smoother%message)
            return
        end if
        z=smoother%standardized_errors(smoother%diffuse_periods+1:)
        n=size(z)
        res%message='Not enough finite standardized errors'
        if (n<8 .or. .not.all(ieee_is_finite(z))) return
        l=min(10,n/5)
        if (present(lags)) l=lags
        al=min(5,n/5)
        if (present(arch_lags)) al=arch_lags
        df=fit%order(1)+fit%order(3)+fit%seasonal_order(1)+fit%seasonal_order(3)
        if (present(model_df)) df=model_df
        res%message='Require 1<=lags<n, 1<=arch_lags<n-2, model_df>=0'
        if (l<1 .or. l>=n .or. al<1 .or. al>=n-2 .or. df<0) return
        call acorr_ljungbox(z,l,lb_stat,lb_p,model_df=df)
        normality=jarque_bera(z)
        arch=het_arch(z,nlags=al)
        if (normality%status/=0 .or. arch%status/=0) then
            res%message='Jarque-Bera or ARCH test failed'
            return
        end if
        res%nobs=n
        res%ljung_box_lags=l
        res%arch_lags=al
        res%model_df=df
        res%ljung_box_statistic=lb_stat(l)
        res%ljung_box_pvalue=lb_p(l)
        res%jarque_bera_statistic=normality%statistic
        res%jarque_bera_pvalue=normality%pvalue
        res%arch_lm_statistic=arch%lm
        res%arch_lm_pvalue=arch%lm_pvalue
        res%durbin_watson=durbin_watson(z)
        res%status=0
        res%message='OK (standardized regular Kalman innovations)'
    end function sarimax_diagnostics

    pure function outer(a,b) result(c)
        real(dp), intent(in) :: a(:) !! first factor
        real(dp), intent(in) :: b(:) !! second factor
        real(dp) :: c(size(a),size(b))
        integer :: j
        do j=1,size(b)
            c(:,j)=a*b(j)
        end do
    end function outer

end module statsmodels_sarimax_state
