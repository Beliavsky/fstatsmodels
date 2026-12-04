! SPDX-License-Identifier: MIT
! Selected univariate time-series tools inspired by statsmodels.tsa.stattools.
module statsmodels_tsa
    use statsmodels_filters, only : hpfilter, filter_results
    use statsmodels_local_projections, only : local_projections_fit, local_projections_results, &
        lp_success, lp_invalid, lp_rank_deficient, lp_numerical
    use statsmodels_martingale_difference, only : lagged_mddm_fit, lagged_mddm_results, &
        mddm_select_rank, mddm_rank_selection, lagged_mddm_rank_fit, mddm_rank_results, &
        mdd_success, mdd_invalid, mdd_degenerate, mdd_budget, mdd_eigen_failure, &
        partial_mdd_statistics, partial_mdd_test, partial_mdd_results, partial_mdd_test_results, &
        vmddm_fit, vmddm_results, lagged_vmddm_fit, lagged_vmddm_results, &
        vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results, cuc_fit, cuc_results, &
        cuc_joint_diagonalize, cuc_diagonalization_results, mddm_test, mddm_test_results, &
        linmdd_test, linmdd_test_results, lagged_mddm_test, lagged_mddm_test_results, &
        var_mddm_test, mddm_refit_test, mddm_refit_results, mddm_mean_refit, mdd_refit_failure, &
        mddm_select_lag, mddm_lag_selection
    use statsmodels_multiple_breaks, only : bai_perron_fit, multiple_break_results, &
        bp_success, bp_invalid, bp_infeasible, bp_numerical, bp_budget
    use statsmodels_long_memory_diagnostics, only : lo_rs_test, rescaled_range, rs_limit_cdf, rs_limit_sf, &
        variance_ratio_test, detrended_fluctuation_analysis, rescaled_range_results, variance_ratio_results, &
        dfa_results, lmd_success, lmd_invalid, lmd_degenerate, lmd_numerical, lmd_budget, &
        chow_denning_test, chow_denning_results, maximum_modulus_sf, &
        wright_variance_ratio_test, wright_vr_results, automatic_variance_ratio_test, &
        automatic_vr_results, quadratic_spectral_kernel, &
        automatic_portmanteau_test, automatic_portmanteau_results, &
        generalized_spectral_test, generalized_spectral_results, &
        multivariate_spectral_test, multivariate_spectral_results, &
        spectral_independence_test, spectral_independence_results, &
        dominguez_lobato_test, dominguez_lobato_results
    use statsmodels_arfima, only : fractional_filter, fractional_difference, fractional_integrate, &
        arfima_filter, arfima_simulate, arfima_impulse_response, arfima_forecast, arfima_acovf, arfima_acf, &
        arfima_spectrum, fractional_periodogram, gph_fit, local_whittle_fit, arfima_whittle_fit, &
        arfima_filter_results, arfima_forecast_results, fractional_periodogram_results, long_memory_results, &
        arfima_success, arfima_invalid, arfima_numerical, arfima_budget
    use statsmodels_armax_gls, only : armax_gls_fit, armax_gls_results
    use statsmodels_ar_moment_estimators, only : durbin_levinson_ar_fit, yule_walker_ar_fit, &
        ar_moment_results
    use statsmodels_tsatools, only : lagmat, lagmat_result, lagmat_results, lagmat2ds, &
        add_lag, add_trend, detrend
    use statsmodels_filtertools, only : recursive_filter, convolution_filter, &
        miso_lfilter, miso_lfilter_result, miso_filter_results, fftconvolve3, fftconvolveinv
    use statsmodels_block_jackknife, only : block_jackknife, block_jackknife_scalar, &
        block_jackknife_vector, block_jackknife_results, block_jackknife_vector_results
    use statsmodels_leybourne, only : leybourne, leybourne_results
    use statsmodels_granger, only : grangercausalitytests, granger_tests_results, granger_lag_results
    use statsmodels_pccf, only : pccf, pccf_result, pccf_results
    use statsmodels_pacf_burg, only : pacf_burg, pacf_burg_result, pacf_burg_results
    use statsmodels_burg_ar, only : burg_ar_fit, burg_ar, burg_ar_results
    use statsmodels_pacf_ols, only : pacf_ols, pacf_ols_result, pacf_ols_results
    use statsmodels_levinson_durbin, only : levinson_durbin, levinson_durbin_result, levinson_durbin_results
    use statsmodels_arma_order, only : arma_order_select_ic, arma_order_selection_results
    use statsmodels_arma_process, only : arma_acovf, arma_acf, arma_acovf_result, &
        arma_acf_result, arma_theoretical_results, arma_pacf, arma_pacf_result, &
        arma_impulse_response, arma_impulse_response_result, arma2ma, arma2ar, &
        arma2ma_result, arma2ar_result, arma_generate_sample, arma_generate_sample_result, &
        arma_simulation_results, arma_periodogram, arma_periodogram_result, arma_periodogram_results, &
        lpol_fima, lpol_fiar, lpol_sdiff, lpol_fima_result, lpol_fiar_result, lpol_sdiff_result, &
        lpol2index, lpol2index_values, index2lpol, index2lpol_result, &
        lag_polynomial_results, lag_polynomial_sparse, &
        deconvolve, deconvolve_result, deconvolve_values, deconvolution_results, &
        ar2arma, ar2arma_values, ar2arma_results
    use statsmodels_innovations_estimator, only : innovations, innovations_ma_fit, innovations_estimation_results
    use statsmodels_innovations, only : innovations_algo, innovations_algo_values, &
        innovations_filter, innovations_results
    use statsmodels_crosscorr, only : ccovf, ccf, ccf_result, ccf_results
    use statsmodels_breakvar, only : breakvar_heteroskedasticity_test, &
        breakvar_results, breakvar_matrix_results
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_negative_inf
    use statsmodels_coint_tables, only : mackinnon_coint_pvalue, mackinnon_coint_critical
    use scifort_incomplete_gamma, only : gammaincc
    use statsmodels_regression, only : regression_results, ols
    implicit none
    private
    public :: hpfilter, filter_results
    public :: local_projections_fit, local_projections_results, &
        lp_success, lp_invalid, lp_rank_deficient, lp_numerical
    public :: bai_perron_fit, multiple_break_results, bp_success, bp_invalid, bp_infeasible, bp_numerical, bp_budget
    public :: chow_denning_test, chow_denning_results, maximum_modulus_sf
    public :: wright_variance_ratio_test, wright_vr_results, automatic_variance_ratio_test, &
        automatic_vr_results, quadratic_spectral_kernel, &
        automatic_portmanteau_test, automatic_portmanteau_results, &
        generalized_spectral_test, generalized_spectral_results, &
        multivariate_spectral_test, multivariate_spectral_results, &
        spectral_independence_test, spectral_independence_results, &
        dominguez_lobato_test, dominguez_lobato_results
    public :: lo_rs_test, rescaled_range, rs_limit_cdf, rs_limit_sf, variance_ratio_test, &
        detrended_fluctuation_analysis, rescaled_range_results, variance_ratio_results, dfa_results, &
        lmd_success, lmd_invalid, lmd_degenerate, lmd_numerical, lmd_budget
    public :: fractional_filter, fractional_difference, fractional_integrate, &
        arfima_filter, arfima_simulate, arfima_impulse_response, arfima_forecast, arfima_acovf, arfima_acf, &
        arfima_spectrum, fractional_periodogram, gph_fit, local_whittle_fit, arfima_whittle_fit, &
        arfima_filter_results, arfima_forecast_results, fractional_periodogram_results, long_memory_results, &
        arfima_success, arfima_invalid, arfima_numerical, arfima_budget
    integer, parameter :: dp = real64
    public :: lagged_mddm_fit, lagged_mddm_results, mdd_success, mdd_invalid, mdd_budget, mdd_eigen_failure
    public :: mddm_select_rank, mddm_rank_selection, lagged_mddm_rank_fit, mddm_rank_results
    public :: mdd_degenerate
    public :: partial_mdd_statistics, partial_mdd_test, partial_mdd_results, partial_mdd_test_results
    public :: vmddm_fit, vmddm_results, lagged_vmddm_fit, lagged_vmddm_results, &
        vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results, cuc_fit, cuc_results, &
        cuc_joint_diagonalize, cuc_diagonalization_results, mddm_test, mddm_test_results, &
        linmdd_test, linmdd_test_results, lagged_mddm_test, lagged_mddm_test_results, &
        var_mddm_test, mddm_refit_test, mddm_refit_results, mddm_mean_refit, mdd_refit_failure, &
        mddm_select_lag, mddm_lag_selection
    public :: armax_gls_fit, armax_gls_results
    public :: acf, acovf, pacf_yw, pccf, pccf_result, pccf_results, &
        ccovf, ccf, ccf_result, ccf_results, acorr_ljungbox, durbin_watson
    public :: leybourne, leybourne_results
    public :: recursive_filter, convolution_filter, miso_lfilter, miso_lfilter_result, miso_filter_results
    public :: fftconvolve3, fftconvolveinv
    public :: lagmat, lagmat_result, lagmat_results, lagmat2ds, add_lag, add_trend, detrend
    public :: grangercausalitytests, granger_tests_results, granger_lag_results
    public :: pacf_burg, pacf_burg_result, pacf_burg_results
    public :: burg_ar_fit, burg_ar, burg_ar_results
    public :: durbin_levinson_ar_fit, yule_walker_ar_fit, ar_moment_results
    public :: pacf_ols, pacf_ols_result, pacf_ols_results
    public :: levinson_durbin, levinson_durbin_result, levinson_durbin_results
    public :: arma_order_select_ic, arma_order_selection_results
    public :: arma_acovf, arma_acf, arma_acovf_result, arma_acf_result, arma_theoretical_results
    public :: arma_pacf, arma_pacf_result, arma_impulse_response, arma_impulse_response_result
    public :: arma2ma, arma2ar, arma2ma_result, arma2ar_result
    public :: arma_generate_sample, arma_generate_sample_result, arma_simulation_results
    public :: arma_periodogram, arma_periodogram_result, arma_periodogram_results
    public :: lpol_fima, lpol_fiar, lpol_sdiff, lpol_fima_result, lpol_fiar_result, lpol_sdiff_result
    public :: lpol2index, lpol2index_values, index2lpol, index2lpol_result
    public :: lag_polynomial_results, lag_polynomial_sparse
    public :: deconvolve, deconvolve_result, deconvolve_values, deconvolution_results
    public :: ar2arma, ar2arma_values, ar2arma_results
    public :: innovations, innovations_ma_fit, innovations_estimation_results
    public :: innovations_algo, innovations_algo_values, innovations_filter, innovations_results
    public :: breakvar_heteroskedasticity_test, breakvar_results, breakvar_matrix_results
    public :: block_jackknife, block_jackknife_scalar, block_jackknife_vector
    public :: block_jackknife_results, block_jackknife_vector_results
    public :: autoreg_results, autoreg_fit
    public :: adfuller, kpss, stationarity_results, autoreg_select_order, lag_order_results
    public :: coint, coint_results

    interface coint
        module procedure coint_vector, coint_matrix
    end interface coint

    type :: coint_results
        !! Asymmetric Engle-Granger cointegration test: null=no cointegration.
        real(dp) :: statistic = 0.0_dp           !! residual ADF test statistic
        real(dp) :: pvalue = 1.0_dp              !! MacKinnon N-series asymptotic p-value
        real(dp) :: critical_values(3) = 0.0_dp !! 1%, 5%, 10% critical values (NaN for n)
        real(dp) :: r_squared = 0.0_dp           !! first-stage OLS R-squared
        real(dp), allocatable :: coefficients(:) !! stage-one parameters, y1 then trend terms
        real(dp), allocatable :: residuals(:)    !! stage-one OLS residual series
        integer :: usedlag = -1                  !! selected ADF difference lag
        integer :: maxlag = -1                   !! maximum ADF lag searched
        integer :: nobs = 0                      !! original length of the series
        integer :: nseries = 0                   !! total number of I(1) series
        integer :: status = 1                    !! 0=success,1=invalid,2=OLS,3=ADF error
        logical :: collinear = .false.           !! near-perfect first-stage fit
        character(len=3) :: trend = 'c'          !! c, ct, ctt, n
        character(len=6) :: autolag = 'aic'      !! aic, bic, t-stat, none
        character(len=160) :: message = 'Not evaluated'
    end type coint_results

    type :: autoreg_results
        !! Conditional OLS AutoReg(p), with optional intercept.
        type(regression_results) :: regression !! OLS coefficient fit (ML-scaled SE)
        integer :: lags = 0                     !! autoregressive order p
        logical :: intercept = .true.           !! whether constant term was included
        integer :: status = 1                   !! 0 when fitted successfully
        real(dp) :: sigma2 = 0.0_dp              !! MLE SSR / effective sample size
        real(dp), allocatable :: history(:)      !! observations for forecasting
    contains
        procedure :: forecast => autoreg_forecast
    end type autoreg_results

    type :: stationarity_results
        real(dp) :: statistic = 0.0_dp
        real(dp) :: pvalue = 0.0_dp
        real(dp) :: critical_values(3) = 0.0_dp !! ADF 1%, 5%, 10% or KPSS 10%, 5%, 1%
        integer :: usedlag = 0
        integer :: nobs = 0
        integer :: status = 1
        real(dp) :: icbest = 0.0_dp             !! selected IC or final |t|, if automatic
    end type

    type :: lag_order_results
        integer :: selected_lag = -1
        integer :: status = 1
        real(dp), allocatable :: aic(:), bic(:), hqic(:) !! indexed by p=0:maxlag
    end type

contains

    function coint_vector(y0, y1, trend, method, maxlag, autolag) result(res)
        !! Augmented Engle-Granger two-step cointegration test (one explanatory I(1) series).
        real(dp), intent(in) :: y0(:)              !! dependent I(1) time series, length n
        real(dp), intent(in) :: y1(:)              !! independent I(1) time series, length n
        character(len=*), intent(in), optional :: trend !! c (default), ct, ctt, n
        character(len=*), intent(in), optional :: method !! only aeg (default)
        integer, intent(in), optional :: maxlag    !! ADF residual-difference lag cap
        character(len=*), intent(in), optional :: autolag !! aic (default), bic, t-stat, none
        type(coint_results) :: res
        real(dp), allocatable :: matrix(:,:)
        matrix=reshape(y1,[size(y1),1])
        res=coint_matrix(y0,matrix,trend=trend,method=method,maxlag=maxlag,autolag=autolag)
    end function coint_vector

    function coint_matrix(y0, y1, trend, method, maxlag, autolag) result(res)
        !! Engle-Granger residual ADF with MacKinnon N-series cointegration surfaces.
        !! Null: no cointegration of integrated I(1) variables. Regresses y0 on
        !! y1 and deterministic terms, then tests the fitted residual with no
        !! extra deterministic term in its ADF regression.
        real(dp), intent(in) :: y0(:)              !! dependent I(1) series (n)
        real(dp), intent(in) :: y1(:,:)            !! other I(1) series (n,k), 1<=k<=5
        character(len=*), intent(in), optional :: trend !! c (default), ct, ctt, n
        character(len=*), intent(in), optional :: method !! aeg (default)
        integer, intent(in), optional :: maxlag    !! maximum residual ADF lag
        character(len=*), intent(in), optional :: autolag !! aic (default), bic, t-stat, none
        type(coint_results) :: res
        type(regression_results) :: fit
        type(stationarity_results) :: adf
        real(dp), allocatable :: x(:,:)
        integer :: n,k,p,ndeterministic,i
        character(len=3) :: tr
        character(len=6) :: automatic

        n=size(y0)
        k=size(y1,2)
        res%nobs=n
        res%nseries=k+1
        res%message='Require n>=20, 1:5 regressors, and matching first dimensions'
        if (n<20 .or. k<1 .or. k>5 .or. size(y1,1)/=n) return
        res%message='All observed series must be finite'
        if (.not.all(ieee_is_finite(y0)) .or. .not.all(ieee_is_finite(y1))) return
        tr='c'
        if (present(trend)) tr=trim(trend)
        res%message='trend must be c, ct, ctt, or n'
        select case(trim(tr))
        case('n')
            ndeterministic=0
        case('c')
            ndeterministic=1
        case('ct')
            ndeterministic=2
        case('ctt')
            ndeterministic=3
        case default
            return
        end select
        res%trend=tr
        res%message='Only method=aeg is supported'
        if (present(method)) then
            if (trim(method)/='aeg') return
        end if
        automatic='aic'
        if (present(autolag)) automatic=trim(autolag)
        res%message='autolag must be aic, bic, t-stat, or none'
        select case(trim(automatic))
        case('aic','AIC','bic','BIC','t-stat','T-STAT','none','NONE')
        case default
            return
        end select
        p=ceiling(12.0_dp*(real(n,dp)/100.0_dp)**0.25_dp)
        p=min(p,n/2-1)
        if (present(maxlag)) p=maxlag
        res%message='Invalid maximum lag for residual ADF regression'
        if (p<0 .or. n<=2*p+5) return
        res%maxlag=p
        res%autolag=automatic

        allocate(x(n,k+ndeterministic))
        x(:,1:k)=y1
        if (ndeterministic>=1) x(:,k+1)=1.0_dp
        if (ndeterministic>=2) then
            do i=1,n
                x(i,k+2)=real(i,dp)
            end do
        end if
        if (ndeterministic>=3) then
            do i=1,n
                x(i,k+3)=real(i,dp)**2
            end do
        end if
        fit=ols(y0,x,add_intercept=.false.)
        res%status=2
        res%message='First-stage cointegration regression failed or is rank deficient'
        if (fit%status/=0) return
        if (fit%rank<size(x,2)) return
        res%coefficients=fit%params
        res%residuals=fit%resid
        res%r_squared=fit%rsquared
        res%critical_values=mackinnon_coint_critical(tr,res%nseries,n-1)
        if (fit%rsquared >= 1.0_dp-100.0_dp*sqrt(epsilon(1.0_dp))) then
            ! Follow statsmodels: warning-level nearly perfect collinearity.
            res%statistic=ieee_value(0.0_dp,ieee_negative_inf)
            res%pvalue=0.0_dp
            res%collinear=.true.
            res%usedlag=-1
            res%status=0
            res%message='Nearly perfectly collinear series: statistic is -infinity'
            return
        end if
        res%status=3
        res%message='Residual ADF regression failed'
        adf=adfuller(fit%resid,p,regression='n',autolag=automatic)
        if (adf%status/=0) return
        res%usedlag=adf%usedlag
        res%statistic=adf%statistic
        res%pvalue=mackinnon_coint_pvalue(res%statistic,tr,res%nseries)
        res%status=0
        res%message='OK'
    end function coint_matrix

    function acovf(x, nlags, adjusted) result(acov)
        !! Sample autocovariances of demeaned x, divided by n or (n-lag).
        real(dp), intent(in) :: x(:)           !! univariate observations, n
        integer, intent(in) :: nlags          !! maximum lag in 0:n-1
        logical, intent(in), optional :: adjusted !! unbiased lag denominator (default F)
        real(dp), allocatable :: acov(:)      !! autocovariances, indexed 0:nlags
        real(dp), allocatable :: centered(:)
        logical :: adj
        integer :: n, lag
        real(dp) :: nan
        n = size(x)
        if (n < 2 .or. nlags<0 .or. nlags>=n) error stop 'acovf: require 0 <= nlags < n and n >= 2'
        allocate(acov(0:nlags))
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not. all(ieee_is_finite(x))) then
            acov=nan
            return
        end if
        adj=.false.
        if (present(adjusted)) adj=adjusted
        centered=x-sum(x)/real(n,dp)
        do lag=0,nlags
            if (adj) then
                acov(lag)=dot_product(centered(1:n-lag),centered(1+lag:n))/real(n-lag,dp)
            else
                acov(lag)=dot_product(centered(1:n-lag),centered(1+lag:n))/real(n,dp)
            end if
        end do
    end function acovf

    function acf(x, nlags, adjusted) result(cor)
        !! ACF using a common (full-sample) mean, as in statsmodels.tsa.acf.
        real(dp), intent(in) :: x(:)           !! univariate series, n
        integer, intent(in) :: nlags          !! largest lag, 0 <= nlags < n
        logical, intent(in), optional :: adjusted !! unbiased autocovariances (default F)
        real(dp), allocatable :: cor(:)       !! correlations, indexed from 0
        real(dp) :: nan
        allocate(cor(0:nlags))
        cor=acovf(x,nlags,adjusted)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not. ieee_is_finite(cor(0)) .or. cor(0) <= 0.0_dp) then
            cor=nan
        else
            cor=cor/cor(0)
        end if
    end function acf

    function pacf_yw(x, nlags, adjusted) result(partial)
        !! Partial ACF from Yule-Walker equations via Durbin-Levinson recursion.
        !! adjusted=T uses denominators (n-lag), like pacf_yw(method='adjusted');
        !! adjusted=F uses MLE denominators, like pacf_yw(method='mle').
        real(dp), intent(in) :: x(:)              !! series, n
        integer, intent(in) :: nlags             !! highest lag, 0 <= nlags < n
        logical, intent(in), optional :: adjusted !! use adjusted estimator (default T)
        real(dp), allocatable :: partial(:)      !! partial autocorrelations, 0:nlags
        real(dp), allocatable :: r(:), phi(:), old(:)
        real(dp) :: denom, reflection, nan
        logical :: adj
        integer :: k, j
        if (nlags<0 .or. nlags>=size(x) .or. size(x)<2) &
            error stop 'pacf_yw: require 0 <= nlags < n and n >= 2'
        adj=.true.
        if (present(adjusted)) adj=adjusted
        allocate(r(0:nlags))
        r=acf(x,nlags,adjusted=adj)
        allocate(partial(0:nlags),phi(nlags),old(nlags))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        partial=nan
        if (.not. all(ieee_is_finite(r))) return
        partial(0)=1.0_dp
        phi=0.0_dp
        denom=1.0_dp
        do k=1,nlags
            if (denom <= 0.0_dp) exit
            reflection=r(k)
            do j=1,k-1
                reflection=reflection-phi(j)*r(k-j)
            end do
            reflection=reflection/denom
            old=phi
            do j=1,k-1
                phi(j)=old(j)-reflection*old(k-j)
            end do
            phi(k)=reflection
            partial(k)=reflection
            denom=denom*(1.0_dp-reflection**2)
        end do
    end function pacf_yw

    subroutine acorr_ljungbox(x, nlags, statistic, pvalue, model_df)
        !! Ljung-Box portmanteau diagnostic, like sm.stats.acorr_ljungbox.
        real(dp), intent(in) :: x(:)                 !! series, n
        integer, intent(in) :: nlags                !! max tested lag
        real(dp), allocatable, intent(out) :: statistic(:) !! Q statistics, 1:nlags
        real(dp), allocatable, intent(out) :: pvalue(:)    !! chi2 p-values, 1:nlags
        integer, intent(in), optional :: model_df    !! degrees consumed by fitted ARMA model
        real(dp), allocatable :: rho(:)
        real(dp) :: nreal, q, nan
        integer :: df, lag, n
        n=size(x)
        if (n<2 .or. nlags<1 .or. nlags>=n) &
            error stop 'acorr_ljungbox: require 1 <= nlags < n'
        df=0
        if (present(model_df)) df=model_df
        if (df<0) error stop 'acorr_ljungbox: model_df must be nonnegative'
        allocate(statistic(nlags),pvalue(nlags))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(rho(0:nlags))
        rho=acf(x,nlags)
        nreal=real(n,dp)
        q=0.0_dp
        do lag=1,nlags
            q=q+nreal*(nreal+2.0_dp)*rho(lag)**2/real(n-lag,dp)
            statistic(lag)=q
            if (lag>df) then
                pvalue(lag)=gammaincc(0.5_dp*real(lag-df,dp),0.5_dp*q)
            else
                pvalue(lag)=nan
            end if
        end do
    end subroutine acorr_ljungbox

    pure function durbin_watson(resid) result(dw)
        !! Sum((e_t-e_(t-1))**2) / Sum(e_t**2).
        real(dp), intent(in) :: resid(:)          !! residual series, n
        real(dp) :: dw
        real(dp) :: denom
        denom=sum(resid**2)
        dw=ieee_value(0.0_dp,ieee_quiet_nan)
        if (size(resid)<2 .or. denom<=0.0_dp) return
        dw=sum((resid(2:)-resid(:size(resid)-1))**2)/denom
    end function durbin_watson

    function autoreg_fit(y, lags, trend) result(res)
        !! Fit a consecutive-lag AutoReg(p), constant or no trend.
        !! Default trend 'c', as in statsmodels.tsa.ar_model.AutoReg.
        real(dp), intent(in) :: y(:)             !! series observations, n
        integer, intent(in) :: lags             !! autoregressive order >= 1
        character(len=*), intent(in), optional :: trend !! 'c' intercept (default), 'n' no constant
        type(autoreg_results) :: res
        real(dp), allocatable :: x(:,:), yy(:)
        integer :: n, n_eff, j
        character(len=1) :: tr
        real(dp) :: correction
        n=size(y)
        tr='c'
        if (present(trend)) tr=trim(trend)
        if (lags<1 .or. n<=lags+lags+2) return
        if (tr/='c' .and. tr/='n') return
        if (.not. all(ieee_is_finite(y))) return
        n_eff=n-lags
        allocate(x(n_eff,lags),yy(n_eff))
        yy=y(lags+1:n)
        do j=1,lags
            x(:,j)=y(lags+1-j:n-j)
        end do
        res%regression=ols(yy,x,add_intercept=(tr=='c'))
        if (res%regression%status/=0) return
        ! statsmodels AutoReg uses the maximum-likelihood variance estimate
        ! sigma2 = SSR/n_eff and asymptotic normal (rather than Student t) tests.
        correction=real(res%regression%df_resid,dp)/real(n_eff,dp)
        res%regression%cov_params=res%regression%cov_params*correction
        res%regression%bse=res%regression%bse*sqrt(correction)
        res%regression%scale=res%regression%scale*correction
        res%regression%use_t=.false.
        where (res%regression%bse > 0.0_dp)
            res%regression%tvalues=res%regression%params/res%regression%bse
        elsewhere
            res%regression%tvalues=ieee_value(0.0_dp,ieee_quiet_nan)
        end where
        res%regression%pvalues=erfc(abs(res%regression%tvalues)/sqrt(2.0_dp))
        res%regression%aic=res%regression%aic+2.0_dp
        res%regression%bic=res%regression%bic+log(real(n_eff,dp))
        res%sigma2=res%regression%scale
        res%lags=lags
        res%intercept=(tr=='c')
        res%history=y
        res%status=0
    end function autoreg_fit

    function autoreg_forecast(self, steps) result(pred)
        !! Recursive out-of-sample forecast, conditioning on observed history.
        class(autoreg_results), intent(in) :: self !! fitted AutoReg model
        integer, intent(in) :: steps            !! positive forecast horizon
        real(dp), allocatable :: pred(:)         !! future means, length steps
        real(dp), allocatable :: past(:)
        real(dp) :: yhat
        integer :: j, t, i, p
        if (self%status/=0) error stop 'autoreg_forecast: model not fitted'
        if (steps<0) error stop 'autoreg_forecast: steps must be nonnegative'
        allocate(pred(steps))
        p=self%lags
        past=[self%history,spread(0.0_dp,1,steps)]
        do t=1,steps
            i=size(self%history)+t
            yhat=0.0_dp
            if (self%intercept) yhat=self%regression%params(1)
            do j=1,p
                if (self%intercept) then
                    yhat=yhat+self%regression%params(j+1)*past(i-j)
                else
                    yhat=yhat+self%regression%params(j)*past(i-j)
                end if
            end do
            past(i)=yhat
            pred(t)=yhat
        end do
    end function autoreg_forecast



    function adfuller(y, maxlag, regression, autolag) result(res)
        !! Fixed-lag augmented Dickey-Fuller t-test for coefficient on y_(t-1).
        !! Uses MacKinnon (1994) approximate p-values and 2010 critical values.
        !! autolag='aic'/'bic'/'t-stat' chooses among 0:maxlag using
        !! the same observations for every candidate; then refits the selected
        !! number of lags using all available observations.
        !! autolag='none' (default) preserves the original fixed-lag API.
        real(dp), intent(in) :: y(:)                   !! observed series, n
        integer, intent(in) :: maxlag                 !! fixed number of lagged differences
        character(len=*), intent(in), optional :: regression !! 'c' (default), 'n', 'ct'
        character(len=*), intent(in), optional :: autolag !! 'none' (default), 'aic', 'bic', 't-stat'
        type(stationarity_results) :: res
        type(regression_results) :: fit
        real(dp), allocatable :: dy(:), x(:,:), target(:)
        real(dp) :: coeff(4), z, invn, critical(3,4)
        integer :: n, neff, p, i, j, idx, offset, candidate, burn, bestlag
        real(dp) :: criterion, best
        real(dp), parameter :: tcritical=1.6448536269514722_dp
        character(len=6) :: method
        character(len=2) :: tr
        n=size(y)
        p=maxlag
        if (p<0 .or. n<=2*p+5 .or. .not.all(ieee_is_finite(y))) return
        tr='c'
        if (present(regression)) tr=trim(regression)
        select case(tr)
        case('n')
            idx=1
        case('c')
            idx=2
        case('ct')
            idx=3
        case default
            return
        end select
        method='none'
        if (present(autolag)) method=trim(autolag)
        select case(method)
        case ('none','NONE','aic','AIC','bic','BIC','t-stat','T-STAT')
        case default
            return
        end select
        if (method/='none' .and. method/='NONE') then
            ! Every lag candidate must use an identical estimation sample.
            burn=p
            neff=n-1-burn
            dy=y(2:n)-y(1:n-1)
            best=huge(1.0_dp)
            bestlag=0
            do candidate=0,burn
                if (tr=='ct') then
                    allocate(x(neff,2+candidate))
                else
                    allocate(x(neff,1+candidate))
                end if
                x(:,1)=y(burn+1:n-1)
                offset=1
                if (tr=='ct') then
                    do i=1,neff
                        x(i,2)=real(burn+i+1,dp)
                    end do
                    offset=2
                end if
                do j=1,candidate
                    x(:,offset+j)=dy(burn+1-j:n-1-j)
                end do
                target=dy(burn+1:n-1)
                fit=ols(target,x,add_intercept=(tr/='n'))
                deallocate(x)
                if (fit%status/=0) return
                select case(method)
                case('aic','AIC')
                    criterion=fit%aic
                case('bic','BIC')
                    criterion=fit%bic
                case('t-stat','T-STAT')
                    if (candidate==0) then
                        ! The lag-zero t-stat is on the level regressor, not trend.
                        if (tr=='n') then
                            criterion=abs(fit%tvalues(1))
                        else
                            criterion=abs(fit%tvalues(2))
                        end if
                    else
                        criterion=abs(fit%tvalues(size(fit%tvalues)))
                    end if
                end select
                if (.not.ieee_is_finite(criterion)) return
                if (method=='t-stat' .or. method=='T-STAT') then
                    ! Scan in ascending order, retaining the *last* significant
                    ! lag; if none qualifies, use lag zero.
                    if (criterion>=tcritical) then
                        bestlag=candidate
                        best=criterion
                    else if (candidate==0) then
                        best=criterion
                    end if
                else if (criterion < best) then
                    best=criterion
                    bestlag=candidate
                end if
            end do
            p=bestlag
            res%icbest=best
        end if
        neff=n-1-p
        dy=y(2:n)-y(1:n-1)
        if (tr=='ct') then
            allocate(x(neff,2+p))
        else
            allocate(x(neff,1+p))
        end if
        x(:,1)=y(1+p:n-1)
        offset=1
        if (tr=='ct') then
            do i=1,neff
                x(i,2)=real(p+i+1,dp)
            end do
            offset=2
        end if
        do j=1,p
            x(:,j+offset)=dy(p+1-j:n-1-j)
        end do
        target=dy(p+1:n-1)
        fit=ols(target,x,add_intercept=(tr/='n'))
        if (fit%status/=0) return
        if (tr=='n') then
            res%statistic=fit%tvalues(1)
        else
            res%statistic=fit%tvalues(2)
        end if
        invn=1.0_dp/real(neff,dp)
        select case(idx)
        case(1)
            if (res%statistic <= -1.04_dp) then
                coeff=[0.6344_dp, 1.2378_dp, 0.032496_dp, 0.0_dp]
            else
                coeff=[0.4797_dp, 0.93557_dp, -0.06999_dp, 0.033066_dp]
            end if
            critical(1,:)=[-2.56574_dp, -2.2358_dp, -3.627_dp, 0.0_dp]
            critical(2,:)=[-1.941_dp, -0.2686_dp, -3.365_dp, 31.223_dp]
            critical(3,:)=[-1.61682_dp, 0.2656_dp, -2.714_dp, 25.364_dp]
            if (res%statistic < -19.04_dp) then
                res%pvalue=0.0_dp
            else if (res%statistic > huge(1.0_dp)) then
                res%pvalue=1.0_dp
            else
                z=coeff(1)+res%statistic*(coeff(2)+res%statistic*(coeff(3)+res%statistic*coeff(4)))
                res%pvalue=0.5_dp*erfc(-z/sqrt(2.0_dp))
            end if
        case(2)
            if (res%statistic <= -1.61_dp) then
                coeff=[2.1659_dp, 1.4412_dp, 0.038269_dp, 0.0_dp]
            else
                coeff=[1.7339_dp, 0.93202_dp, -0.12745_dp, -0.010368_dp]
            end if
            critical(1,:)=[-3.43035_dp, -6.5393_dp, -16.786_dp, -79.433_dp]
            critical(2,:)=[-2.86154_dp, -2.8903_dp, -4.234_dp, -40.04_dp]
            critical(3,:)=[-2.56677_dp, -1.5384_dp, -2.809_dp, 0.0_dp]
            if (res%statistic < -18.83_dp) then
                res%pvalue=0.0_dp
            else if (res%statistic > 2.74_dp) then
                res%pvalue=1.0_dp
            else
                z=coeff(1)+res%statistic*(coeff(2)+res%statistic*(coeff(3)+res%statistic*coeff(4)))
                res%pvalue=0.5_dp*erfc(-z/sqrt(2.0_dp))
            end if
        case(3)
            if (res%statistic <= -2.89_dp) then
                coeff=[3.2512_dp, 1.6047_dp, 0.049588_dp, 0.0_dp]
            else
                coeff=[2.5261_dp, 0.61654_dp, -0.37956_dp, -0.060285_dp]
            end if
            critical(1,:)=[-3.95877_dp, -9.0531_dp, -28.428_dp, -134.155_dp]
            critical(2,:)=[-3.41049_dp, -4.3904_dp, -9.036_dp, -45.374_dp]
            critical(3,:)=[-3.12705_dp, -2.5856_dp, -3.925_dp, -22.38_dp]
            if (res%statistic < -16.18_dp) then
                res%pvalue=0.0_dp
            else if (res%statistic > 0.7_dp) then
                res%pvalue=1.0_dp
            else
                z=coeff(1)+res%statistic*(coeff(2)+res%statistic*(coeff(3)+res%statistic*coeff(4)))
                res%pvalue=0.5_dp*erfc(-z/sqrt(2.0_dp))
            end if
        end select
        do j=1,3
            res%critical_values(j)=critical(j,1)+invn*(critical(j,2)+ &
                invn*(critical(j,3)+invn*critical(j,4)))
        end do
        res%usedlag=p
        res%nobs=neff
        res%status=0
    end function adfuller

    function kpss(y, regression, nlags) result(res)
        !! KPSS level ('c') or trend ('ct') stationarity test, Bartlett HAC.
        !! nlags=-1 (default) selects Hobijn automatic bandwidth; >=0 fixes bandwidth.
        real(dp), intent(in) :: y(:)                    !! observed series, n
        character(len=*), intent(in), optional :: regression !! 'c' or 'ct'
        integer, intent(in), optional :: nlags         !! HAC truncation, -1 auto
        type(stationarity_results) :: res
        type(regression_results) :: fit
        real(dp), allocatable :: e(:), t(:,:)
        real(dp) :: crit(4), probs(4), eta, s_hat, v, s0, s1, gamma, cum
        integer :: n, lag, i, covlags, j
        character(len=2) :: tr
        n=size(y)
        if (n < 4 .or. .not. all(ieee_is_finite(y))) return
        tr='c'
        if (present(regression)) tr=trim(regression)
        if (tr=='c') then
            e=y-sum(y)/real(n,dp)
            crit=[0.347_dp,0.463_dp,0.574_dp,0.739_dp]
        else if (tr=='ct') then
            allocate(t(n,1))
            do i=1,n
                t(i,1)=real(i,dp)
            end do
            fit=ols(y,t,add_intercept=.true.)
            if (fit%status /= 0) return
            e=fit%resid
            crit=[0.119_dp,0.146_dp,0.176_dp,0.216_dp]
        else
            return
        end if
        lag=-1
        if (present(nlags)) lag=nlags
        if (lag < -1 .or. lag >= n) return
        if (lag==-1) then
            covlags=int(real(n,dp)**(2.0_dp/9.0_dp))
            s0=dot_product(e,e)/real(n,dp)
            s1=0.0_dp
            do i=1,covlags
                v=2.0_dp*dot_product(e(i+1:n),e(1:n-i))/real(n,dp)
                s0=s0+v
                s1=s1+real(i,dp)*v
            end do
            if (abs(s0)<tiny(s0)) return
            gamma=1.1447_dp*(abs(s1/s0))**(2.0_dp/3.0_dp)
            lag=min(n-1,int(gamma*real(n,dp)**(1.0_dp/3.0_dp)))
        end if
        s_hat=dot_product(e,e)
        do i=1,lag
            s_hat=s_hat+2.0_dp*(1.0_dp-real(i,dp)/real(lag+1,dp))* &
                        dot_product(e(i+1:n),e(1:n-i))
        end do
        s_hat=s_hat/real(n,dp)
        if (s_hat<=0.0_dp) return
        cum=0.0_dp
        eta=0.0_dp
        do i=1,n
            cum=cum+e(i)
            eta=eta+cum*cum
        end do
        res%statistic=eta/(real(n,dp)**2*s_hat)
        probs=[0.10_dp,0.05_dp,0.025_dp,0.01_dp]
        if (res%statistic<=crit(1)) then
            res%pvalue=probs(1)
        else if (res%statistic>=crit(4)) then
            res%pvalue=probs(4)
        else
            do j=1,3
                if (res%statistic<=crit(j+1)) then
                    res%pvalue=probs(j)+(probs(j+1)-probs(j))* &
                     (res%statistic-crit(j))/(crit(j+1)-crit(j))
                    exit
                end if
            end do
        end if
        res%critical_values=[crit(1),crit(2),crit(4)]
        res%usedlag=lag
        res%nobs=n
        res%status=0
    end function kpss

    function autoreg_select_order(y,maxlag,ic,trend) result(res)
        !! Consecutive-lag order selection on a common maxlag-trimmed sample.
        !! p=0 allowed; ICs include likelihood variance parameter, as AutoReg.
        real(dp), intent(in) :: y(:)                    !! series, n
        integer, intent(in) :: maxlag                  !! maximum AR order, >=0
        character(len=*), intent(in), optional :: ic   !! 'aic', 'bic' (default), 'hqic'
        character(len=*), intent(in), optional :: trend !! 'c' (default) or 'n'
        type(lag_order_results) :: res
        type(regression_results) :: fit
        real(dp), allocatable :: x(:,:), target(:)
        real(dp) :: llf, best, variance, penalty, nn
        integer :: n, neff, p, j, k, selected
        character(len=4) :: criterion
        character(len=1) :: tr
        n=size(y)
        criterion='bic'
        if (present(ic)) criterion=trim(ic)
        tr='c'
        if (present(trend)) tr=trim(trend)
        if (maxlag<0 .or. n<=2*maxlag+3) return
        if (criterion/='aic' .and. criterion/='bic' .and. criterion/='hqic') return
        if (tr/='c' .and. tr/='n') return
        if (.not. all(ieee_is_finite(y))) return
        allocate(res%aic(0:maxlag),res%bic(0:maxlag),res%hqic(0:maxlag))
        neff=n-maxlag
        nn=real(neff,dp)
        target=y(maxlag+1:n)
        best=huge(1.0_dp)
        selected=-1
        do p=0,maxlag
            k=p
            if (tr=='c') k=k+1
            if (k==0) then
                variance=dot_product(target,target)/nn
            else
                allocate(x(neff,p))
                do j=1,p
                    x(:,j)=y(maxlag+1-j:n-j)
                end do
                fit=ols(target,x,add_intercept=(tr=='c'))
                deallocate(x)
                if (fit%status/=0) return
                variance=fit%ssr/nn
            end if
            if (variance<=0.0_dp) return
            llf=-0.5_dp*nn*(log(2.0_dp*acos(-1.0_dp))+1.0_dp+log(variance))
            ! Consistent with AutoReg: k mean parameters plus the innovation variance.
            penalty=real(k+1,dp)
            res%aic(p)=-2.0_dp*llf+2.0_dp*penalty
            res%bic(p)=-2.0_dp*llf+log(nn)*penalty
            res%hqic(p)=-2.0_dp*llf+2.0_dp*log(log(nn))*penalty
            select case (criterion)
            case ('aic')
                variance=res%aic(p)
            case ('bic')
                variance=res%bic(p)
            case ('hqic')
                variance=res%hqic(p)
            end select
            if (variance < best) then
                best=variance
                selected=p
            end if
        end do
        res%selected_lag=selected
        res%status=0
    end function autoreg_select_order

end module statsmodels_tsa
