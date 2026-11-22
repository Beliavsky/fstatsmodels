! SPDX-License-Identifier: MIT
! Autoregressive distributed lag and unrestricted error-correction models.
! Adapted to the conventions of statsmodels.tsa.ardl (statsmodels 0.14.6).
module statsmodels_ardl
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, hypothesis_results, ols
    use statsmodels_pss_tables, only : pss_lookup
    implicit none
    private
    integer, parameter :: dp = real64
    public :: ardl_fit, uecm_fit, ardl_select_order, ardl_order_selection_results, &
              ardl_results, uecm_results, bounds_test_results

    type :: ardl_results
        !! Conditional least-squares ARDL(p,q1,...,qk) fit.
        type(regression_results) :: regression !! ordinary least-squares results
        real(dp), allocatable :: endog(:)         !! original response observations (n)
        real(dp), allocatable :: exog(:,:)        !! original exogenous data (n,k)
        real(dp), allocatable :: fixed(:,:)       !! unlagged additional regressors (n,nfixed)
        integer, allocatable :: order(:)         !! exogenous maximum lags, -1 omits a predictor
        real(dp) :: llf = 0.0_dp                !! Gaussian maximized log likelihood
        real(dp) :: aic = 0.0_dp                !! ARDL AIC including innovation variance
        real(dp) :: bic = 0.0_dp                !! ARDL BIC including innovation variance
        integer :: lags = 0                     !! number of response lags
        integer :: hold_back = 0                !! observations removed from start
        integer :: status = 1                   !! 0: success
        logical :: causal = .false.             !! omit contemporaneous exogenous values
        character(len=3) :: trend = 'c'         !! 'n', 'c', 't', 'ct' or 'ctt'
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: forecast => ardl_forecast
    end type ardl_results

    type :: ardl_order_selection_results
        !! Best contiguous lag specification by Gaussian AIC, BIC or HQIC.
        type(ardl_results) :: model             !! fitted model at selected lags
        integer, allocatable :: order(:)         !! selected max lag, -1 excludes predictor
        integer :: lags = -1                    !! selected response lag length
        integer :: evaluated = 0                 !! number of candidates evaluated
        integer :: status = 1                    !! 0: success
        real(dp) :: criterion = huge(1.0_dp)    !! minimum selection criterion
        character(len=4) :: ic = 'bic'            !! 'aic', 'bic', or 'hqic'
        character(len=160) :: message = 'Not selected'
    end type ardl_order_selection_results

    type :: bounds_test_results
        !! PSS asymptotic bounds-test F statistic, critical values and p-values.
        real(dp) :: statistic = 0.0_dp                !! joint levels Wald/F statistic
        real(dp) :: critical_values(4,2) = 0.0_dp    !! 90/95/99/99.9%, lower/upper
        real(dp) :: p_values(2) = 0.0_dp              !! lower/upper p-value approximations
        integer :: case = 0                         !! deterministic specification, 1:5
        integer :: k = 0                            !! number of levels terms
        integer :: status = 1                       !! 0: success
        character(len=160) :: message = 'Not tested'
    end type bounds_test_results

    type :: uecm_results
        !! Unrestricted ECM with changes in response as the dependent variable.
        type(regression_results) :: regression !! OLS on the ECM design matrix
        real(dp), allocatable :: endog(:)         !! original observations (n)
        real(dp), allocatable :: exog(:,:)        !! original exogenous variables (n,k)
        real(dp), allocatable :: fixed(:,:)       !! fixed regressors (n,nfixed)
        integer, allocatable :: order(:)         !! maximal lag of each exogenous variable
        real(dp), allocatable :: long_run(:)     !! long-run multipliers for each predictor
        real(dp) :: adjustment = 0.0_dp          !! coefficient of lagged response level
        real(dp) :: llf = 0.0_dp                !! Gaussian maximized log likelihood
        real(dp) :: aic = 0.0_dp                !! UECM AIC including innovation variance
        real(dp) :: bic = 0.0_dp                !! UECM BIC including innovation variance
        integer :: lags = 0                     !! AR lag order, >=1
        integer :: hold_back = 0                !! observations removed from start
        integer :: status = 1                   !! 0: success
        logical :: causal = .false.             !! omit contemporaneous exogenous changes
        character(len=3) :: trend = 'c'         !! 'n', 'c', 't', 'ct', or 'ctt'
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: bounds_test => uecm_bounds_test
    end type uecm_results

contains

    function ardl_fit(y, lags, exog, order, trend, causal, hold_back, fixed, order_scalar) result(res)
        !! Fit an ARDL with contiguous response lags and per-predictor exogenous lags.
        real(dp), intent(in) :: y(:)                 !! response time series, n
        integer, intent(in) :: lags                 !! response lag length p, >=0
        real(dp), intent(in), optional :: exog(:,:)  !! predictors (n,k); optional
        integer, intent(in), optional :: order(:)   !! max lag of each predictor, -1 omits
        character(len=*), intent(in), optional :: trend !! 'n', 'c', 'ct', 'ctt', default 'c'
        logical, intent(in), optional :: causal     !! exclude contemporaneous predictor lag 0
        integer, intent(in), optional :: hold_back  !! initial observations to discard
        real(dp), intent(in), optional :: fixed(:,:) !! additional unlagged regressors (n,r)
        integer, intent(in), optional :: order_scalar !! common predictor maximum lag
        type(ardl_results) :: res
        real(dp), allocatable :: x(:,:), fx(:,:), yy(:), design(:,:)
        integer, allocatable :: q(:)
        integer :: n, k, hb, status
        character(len=160) :: msg
        character(len=3) :: tr
        logical :: is_causal
        n = size(y)
        k = 0
        if (present(exog)) k = size(exog,2)
        allocate(x(n,k),q(k))
        if (present(exog)) then
            if (size(exog,1) /= n) then
                res%message = 'exog number of observations differs from endog'
                return
            end if
            x = exog
        end if
        q = 0
        if (present(order_scalar)) q = order_scalar
        if (present(order)) then
            if (size(order) /= k) then
                res%message = 'order must have one value per exogenous variable'
                return
            end if
            q = order
        end if
        allocate(fx(n,0))
        if (present(fixed)) then
            if (size(fixed,1) /= n) then
                res%message = 'fixed number of observations differs from endog'
                return
            end if
            fx = fixed
        end if
        tr = 'c'
        if (present(trend)) tr = trim(trend)
        is_causal = .false.
        if (present(causal)) is_causal = causal
        hb = -1
        if (present(hold_back)) hb = hold_back
        call build_design(y,x,fx,lags,q,tr,is_causal,hb,.false.,yy,design,status,msg)
        if (status /= 0) then
            res%message = msg
            return
        end if
        res%regression = ols(yy,design)
        if (res%regression%status /= 0) then
            res%message = res%regression%message
            return
        end if
        res%endog = y
        res%exog = x
        res%fixed = fx
        res%order = q
        res%lags = lags
        res%hold_back = hb
        res%causal = is_causal
        res%trend = tr
        res%llf = res%regression%llf
        res%aic = res%regression%aic + 2.0_dp
        res%bic = res%regression%bic + log(real(res%regression%nobs,dp))
        res%status = 0
        res%message = 'OK'
    end function ardl_fit

    function uecm_fit(y, lags, exog, order, trend, causal, hold_back, fixed, order_scalar) result(res)
        !! Fit a UECM (response difference, lagged levels and lagged differences).
        real(dp), intent(in) :: y(:)                 !! response time series, n
        integer, intent(in) :: lags                 !! response lag length p, >=1
        real(dp), intent(in) :: exog(:,:)           !! predictors (n,k), k>=1
        integer, intent(in), optional :: order(:)   !! per-predictor maximum lag, -1 or >=1
        character(len=*), intent(in), optional :: trend !! trend convention, default c
        logical, intent(in), optional :: causal     !! exclude contemporaneous predictor changes
        integer, intent(in), optional :: hold_back  !! initial observations to discard
        real(dp), intent(in), optional :: fixed(:,:) !! additional unlagged regressors (n,r)
        integer, intent(in), optional :: order_scalar !! common predictor maximum lag
        type(uecm_results) :: res
        real(dp), allocatable :: fx(:,:), yy(:), design(:,:)
        integer, allocatable :: q(:)
        integer :: n, k, hb, status, lev_index, j, lev
        character(len=160) :: msg
        character(len=3) :: tr
        logical :: is_causal
        n = size(y)
        k = size(exog,2)
        if (size(exog,1) /= n) then
            res%message = 'exog number of observations differs from endog'
            return
        end if
        allocate(q(k),fx(n,0))
        q = 1
        if (present(order_scalar)) q = order_scalar
        if (present(order)) then
            if (size(order) /= k) then
                res%message = 'order must have one value per exogenous variable'
                return
            end if
            q = order
        end if
        if (present(fixed)) then
            if (size(fixed,1) /= n) then
                res%message = 'fixed number of observations differs from endog'
                return
            end if
            fx = fixed
        end if
        tr = 'c'
        if (present(trend)) tr = trim(trend)
        is_causal = .false.
        if (present(causal)) is_causal = causal
        hb = -1
        if (present(hold_back)) hb = hold_back
        call build_design(y,exog,fx,lags,q,tr,is_causal,hb,.true.,yy,design,status,msg)
        if (status /= 0) then
            res%message = msg
            return
        end if
        res%regression = ols(yy,design)
        if (res%regression%status /= 0) then
            res%message = res%regression%message
            return
        end if
        res%endog = y
        res%exog = exog
        res%fixed = fx
        res%order = q
        res%lags = lags
        res%hold_back = hb
        res%causal = is_causal
        res%trend = tr
        lev_index = trend_columns(tr)+1
        res%adjustment = res%regression%params(lev_index)
        allocate(res%long_run(k))
        res%long_run = ieee_value(0.0_dp,ieee_quiet_nan)
        lev = lev_index
        do j = 1,k
            if (q(j) < 1) cycle
            lev = lev+1
            if (abs(res%adjustment) > 64.0_dp*tiny(1.0_dp)) &
                res%long_run(j) = -res%regression%params(lev)/res%adjustment
        end do
        res%llf = res%regression%llf
        res%aic = res%regression%aic + 2.0_dp
        res%bic = res%regression%bic + log(real(res%regression%nobs,dp))
        res%status = 0
        res%message = 'OK'
    end function uecm_fit

    function ardl_select_order(y, maxlag, exog, maxorder, ic, trend, causal, hold_back, fixed) result(out)
        !! Enumerate contiguous AR and distributed-lag orders on a common sample.
        !! Following statsmodels glob=.false.; does not enumerate arbitrary lag subsets.
        real(dp), intent(in) :: y(:)                 !! response series, n
        integer, intent(in) :: maxlag                !! maximum AR lag, >=0
        real(dp), intent(in) :: exog(:,:)           !! exogenous variables (n,k)
        integer, intent(in) :: maxorder             !! maximum exog lag, 0 or greater
        character(len=*), intent(in), optional :: ic !! 'aic', 'bic', or 'hqic'
        character(len=*), intent(in), optional :: trend !! 'n','c','t','ct', default c
        logical, intent(in), optional :: causal     !! exclude lag 0 exog
        integer, intent(in), optional :: hold_back  !! common sample start, default maxlag/maxorder
        real(dp), intent(in), optional :: fixed(:,:) !! extra unlagged regressors (n,r)
        type(ardl_order_selection_results) :: out
        type(ardl_results) :: candidate
        integer, allocatable :: q(:), bestq(:)
        integer :: k, n, low, radix, ncomb, candidate_index, tmp, digit, p, j, hb, final_hb
        real(dp) :: value, best, nh, rankn
        character(len=4) :: criterion
        character(len=3) :: tr
        logical :: is_causal
        real(dp), allocatable :: fx(:,:)
        k=size(exog,2)
        n=size(y)
        criterion='bic'
        if (present(ic)) criterion=trim(ic)
        tr='c'
        if (present(trend)) tr=trim(trend)
        is_causal=.false.
        if (present(causal)) is_causal=causal
        out%ic=criterion
        if (maxlag<0 .or. maxorder<0 .or. trend_columns(tr)<0 .or. &
            (criterion/='aic' .and. criterion/='bic' .and. criterion/='hqic')) then
            out%message='Invalid maximum lags, trend, or information criterion'
            return
        end if
        if (size(exog,1)/=n .or. .not. all(ieee_is_finite(y)) .or. &
            .not. all(ieee_is_finite(exog))) then
            out%message='Response and predictors must be finite and conformable'
            return
        end if
        allocate(fx(n,0),q(k),bestq(k))
        if (present(fixed)) then
            if (size(fixed,1)/=n .or. .not. all(ieee_is_finite(fixed))) then
                out%message='Invalid fixed regressors'
                return
            end if
            fx=fixed
        end if
        low=merge(1,0,is_causal)
        if (k>0 .and. maxorder<low) then
            out%message='causal order selection requires maxorder >= 1'
            return
        end if
        radix=maxorder-low+2
        ncomb=1
        do j=1,k
            if (ncomb>25000/max(1,radix)) then
                out%message='Too many candidate models; reduce maxorder or predictors'
                return
            end if
            ncomb=ncomb*radix
        end do
        if (ncomb>25000/max(1,maxlag+1)) then
            out%message='Too many candidate models; reduce maxlag'
            return
        end if
        hb=max(maxlag,maxorder)
        if (present(hold_back)) hb=hold_back
        if (hb<max(maxlag,maxorder) .or. hb>=n) then
            out%message='hold_back must cover all maximum lags and leave observations'
            return
        end if
        best=huge(1.0_dp)
        bestq=-1
        out%lags=-1
        do candidate_index=0,ncomb-1
            tmp=candidate_index
            do j=1,k
                digit=mod(tmp,radix)
                tmp=tmp/radix
                q(j)=-1
                if (digit>0) q(j)=low+digit-1
            end do
            do p=0,maxlag
                candidate=ardl_fit(y,p,exog,order=q,trend=tr,causal=is_causal,hold_back=hb,fixed=fx)
                if (candidate%status/=0) cycle
                out%evaluated=out%evaluated+1
                select case (criterion)
                case ('aic')
                    value=candidate%aic
                case ('bic')
                    value=candidate%bic
                case ('hqic')
                    nh=real(candidate%regression%nobs,dp)
                    rankn=real(candidate%regression%rank+1,dp)
                    value=-2.0_dp*candidate%llf+2.0_dp*log(log(nh))*rankn
                end select
                if (ieee_is_finite(value) .and. value<best) then
                    best=value
                    out%lags=p
                    bestq=q
                end if
            end do
        end do
        if (out%lags < 0) then
            out%message='No estimable candidate specification'
            return
        end if
        out%order=bestq
        out%criterion=best
        final_hb=-1
        if (present(hold_back)) final_hb=hold_back
        out%model=ardl_fit(y,out%lags,exog,order=bestq,trend=tr,causal=is_causal, &
                           hold_back=final_hb,fixed=fx)
        out%status=out%model%status
        out%message=out%model%message
    end function ardl_select_order

    subroutine build_design(y, x, fixed, p, order, trend, causal, holdback, ecm, target, reg, status, message)
        real(dp), intent(in) :: y(:)            !! response, n
        real(dp), intent(in) :: x(:,:)         !! exogenous variables (n,k)
        real(dp), intent(in) :: fixed(:,:)     !! fixed regressors (n,nfixed)
        integer, intent(in) :: p              !! AR order
        integer, intent(in) :: order(:)       !! exogenous max lag, -1 excludes
        character(len=*), intent(in) :: trend !! deterministic specification
        logical, intent(in) :: causal        !! exclude exog lag zero
        integer, intent(inout) :: holdback   !! -1 automatic, else supplied
        logical, intent(in) :: ecm           !! whether to form unrestricted ECM
        real(dp), allocatable, intent(out) :: target(:) !! estimation response (n-hb)
        real(dp), allocatable, intent(out) :: reg(:,:) !! regressor matrix (n-hb,ncoef)
        integer, intent(out) :: status       !! 0 success
        character(len=*), intent(out) :: message !! error text
        integer :: n, nx, nf, nd, ncoef, t, col, j, lag, low, maxlag, q
        n = size(y)
        nx = size(x,2)
        nf = size(fixed,2)
        status = 1
        message = 'Invalid input'
        if (n < 4 .or. size(x,1) /= n .or. size(fixed,1) /= n .or. size(order) /= nx) then
            message = 'Requires n>=4 and conformable predictor/fixed arrays'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(fixed))) then
            message = 'Nonfinite observation or predictor'
            return
        end if
        nd = trend_columns(trend)
        if (nd < 0 .or. p < 0 .or. any(order < -1)) then
            message = 'Invalid trend, AR order, or exogenous order'
            return
        end if
        if (causal .and. any(order == 0)) then
            message = 'causal model requires exogenous lag >=1 or exclusion (-1)'
            return
        end if
        if (ecm) then
            if (p < 1 .or. all(order == -1) .or. any(order == 0)) then
                message = 'UECM requires p>=1 and at least one exogenous series with q>=1'
                return
            end if
        end if
        maxlag = p
        if (size(order) > 0) maxlag = max(maxlag,maxval(order))
        if (ecm) maxlag = max(maxlag,1)
        if (holdback == -1) holdback = maxlag
        if (holdback < maxlag .or. holdback >= n) then
            message = 'hold_back must be >= all model lags and smaller than n'
            return
        end if
        ncoef = nd+nf
        low = merge(1,0,causal)
        if (ecm) then
            ncoef = ncoef + 1 + count(order >= 1) + p-1
            do j=1,nx
                if (order(j) >= 1) ncoef = ncoef + order(j)-low
            end do
        else
            ncoef = ncoef + p
            do j=1,nx
                if (order(j) >= 0) ncoef = ncoef + order(j)-low+1
            end do
        end if
        if (ncoef < 1 .or. ncoef >= n-holdback) then
            message = 'Require 1<=regressors<nobs after lagging'
            return
        end if
        allocate(target(n-holdback),reg(n-holdback,ncoef))
        do t = holdback+1,n
            if (ecm) then
                target(t-holdback) = y(t)-y(t-1)
            else
                target(t-holdback) = y(t)
            end if
            col = 0
            select case (trend)
            case ('c','ct','ctt')
                col = col+1
                reg(t-holdback,col) = 1.0_dp
            end select
            if (trend == 't' .or. trend == 'ct' .or. trend == 'ctt') then
                col = col+1
                reg(t-holdback,col) = real(t,dp)
            end if
            if (trend == 'ctt') then
                col = col+1
                reg(t-holdback,col) = real(t,dp)**2
            end if
            if (ecm) then
                col = col+1
                reg(t-holdback,col) = y(t-1)
                do j=1,nx
                    if (order(j) < 1) cycle
                    col = col+1
                    reg(t-holdback,col) = x(t-1,j)
                end do
                do lag = 1,p-1
                    col = col+1
                    reg(t-holdback,col) = y(t-lag)-y(t-lag-1)
                end do
                do j=1,nx
                    if (order(j) < 1) cycle
                    q = order(j)
                    do lag=low,q-1
                        col = col+1
                        reg(t-holdback,col) = x(t-lag,j)-x(t-lag-1,j)
                    end do
                end do
            else
                do lag = 1,p
                    col = col+1
                    reg(t-holdback,col) = y(t-lag)
                end do
                do j=1,nx
                    if (order(j) < 0) cycle
                    do lag=low,order(j)
                        col = col+1
                        reg(t-holdback,col) = x(t-lag,j)
                    end do
                end do
            end if
            do j=1,nf
                col = col+1
                reg(t-holdback,col) = fixed(t,j)
            end do
        end do
        status = 0
        message = 'OK'
    end subroutine build_design

    integer function trend_columns(trend) result(n)
        character(len=*), intent(in) :: trend  !! 'n','c','ct','ctt'
        select case (trim(trend))
        case ('n')
            n=0
        case ('c','t')
            n=1
        case ('ct')
            n=2
        case ('ctt')
            n=3
        case default
            n=-1
        end select
    end function trend_columns

    function ardl_forecast(self, steps, exog_future, fixed_future) result(pred)
        !! Recursive out-of-sample prediction using supplied future regressors.
        class(ardl_results), intent(in) :: self    !! fitted ARDL results
        integer, intent(in) :: steps               !! number of forecast periods, >=0
        real(dp), intent(in), optional :: exog_future(:,:) !! future predictors (steps,k)
        real(dp), intent(in), optional :: fixed_future(:,:) !! future fixed variables (steps,r)
        real(dp), allocatable :: pred(:)           !! forecasts of original response, steps
        real(dp), allocatable :: response(:), xp(:,:), fp(:,:), row(:)
        integer :: n, k, nf, j, t, lag, col, low, s
        if (self%status /= 0 .or. steps < 0) error stop 'ardl_forecast: invalid fit or steps'
        n = size(self%endog)
        k = size(self%exog,2)
        nf = size(self%fixed,2)
        allocate(pred(steps),response(n+steps),xp(n+steps,k),fp(n+steps,nf))
        response(1:n) = self%endog
        xp(1:n,:) = self%exog
        fp(1:n,:) = self%fixed
        if (steps > 0) then
            if (any(self%order >= 0)) then
                if (.not. present(exog_future)) error stop 'ardl_forecast: exog_future required'
            end if
            if (present(exog_future)) then
                if (size(exog_future,1) < steps .or. size(exog_future,2) /= k) &
                    error stop 'ardl_forecast: exog_future dimensions invalid'
                xp(n+1:,:) = exog_future(1:steps,:)
            end if
            if (nf > 0) then
                if (.not. present(fixed_future)) error stop 'ardl_forecast: fixed_future required'
            end if
            if (present(fixed_future)) then
                if (size(fixed_future,1) < steps .or. size(fixed_future,2) /= nf) &
                    error stop 'ardl_forecast: fixed_future dimensions invalid'
                fp(n+1:,:) = fixed_future(1:steps,:)
            end if
        end if
        allocate(row(size(self%regression%params)))
        low = merge(1,0,self%causal)
        do s=1,steps
            t = n+s
            col=0
            if (self%trend == 'c' .or. self%trend == 'ct' .or. self%trend == 'ctt') then
                col=col+1
                row(col)=1.0_dp
            end if
            if (self%trend == 't' .or. self%trend == 'ct' .or. self%trend == 'ctt') then
                col=col+1
                row(col)=real(t,dp)
            end if
            if (self%trend == 'ctt') then
                col=col+1
                row(col)=real(t,dp)**2
            end if
            do lag=1,self%lags
                col=col+1
                row(col)=response(t-lag)
            end do
            do j=1,k
                if (self%order(j) < 0) cycle
                do lag=low,self%order(j)
                    col=col+1
                    row(col)=xp(t-lag,j)
                end do
            end do
            do j=1,nf
                col=col+1
                row(col)=fp(t,j)
            end do
            pred(s)=dot_product(row,self%regression%params)
            response(t)=pred(s)
        end do
    end function ardl_forecast

    function uecm_bounds_test(self, case) result(out)
        !! Pesaran-Shin-Smith bounds test (asymptotic tables for k=1:10).
        class(uecm_results), intent(in) :: self  !! fitted UECM
        integer, intent(in) :: case             !! 1: no terms; 2,3: constant; 4,5: trend
        type(bounds_test_results) :: out        !! PSS F statistic and 2 bounds
        type(uecm_results) :: restricted
        type(hypothesis_results) :: wald
        real(dp), allocatable :: r(:,:)
        integer :: nlev, nd, nrestr, i, j, status
        character(len=3) :: tr
        out%case = case
        if (self%status /= 0 .or. case < 1 .or. case > 5) then
            out%message = 'Require a successfully fitted UECM and case in 1:5'
            return
        end if
        select case (case)
        case (1)
            tr = 'n'
        case (2,3)
            tr = 'c'
        case default
            tr = 'ct'
        end select
        ! statsmodels re-fits with the case-specific deterministic specification.
        restricted = uecm_fit(self%endog, self%lags, self%exog, order=self%order, &
                              trend=tr, causal=self%causal)
        if (restricted%status /= 0) then
            out%message = 'Bounds test refit failed: '//trim(restricted%message)
            return
        end if
        nd = trend_columns(tr)
        nlev = 1+count(self%order>=1)
        nrestr = nlev
        if (case == 2 .or. case == 4) nrestr = nrestr+1
        allocate(r(nrestr,size(restricted%regression%params)))
        r = 0.0_dp
        j=0
        if (case == 2) then
            j=j+1
            r(j,1)=1.0_dp
        else if (case == 4) then
            j=j+1
            r(j,2)=1.0_dp
        end if
        do i=1,nlev
            j=j+1
            r(j,nd+i)=1.0_dp
        end do
        wald = restricted%regression%f_test(r)
        if (wald%status /= 0) then
            out%message = 'Bounds test restriction covariance is singular'
            return
        end if
        out%statistic = wald%statistic
        out%k = nlev
        call pss_lookup(out%statistic,nlev,case,out%critical_values,out%p_values,status)
        if (status /= 0) then
            out%message = 'Asymptotic PSS tables only available for k=1:10 and F>0'
            return
        end if
        out%status = 0
        out%message = 'OK'
    end function uecm_bounds_test
end module statsmodels_ardl
