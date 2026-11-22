! SPDX-License-Identifier: MIT
! Leybourne-McCabe stationarity test (statsmodels 0.15.x).
! Critical-value table: BSD-3-Clause statsmodels/tsa/_leybourne.py;
! original values reproduced with attribution in THIRD_PARTY_NOTICES.md.
module statsmodels_leybourne
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, regression_results
    use statsmodels_arima, only : arima_results
    use statsmodels_arima_mle, only : arima_mle
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter :: n_critical = 65
    real(dp), parameter :: prob_percent(n_critical) = [ &
        99.9999000_dp, 99.9990000_dp, 99.9900000_dp, 99.9000000_dp, 99.8000000_dp, &
        99.7000000_dp, 99.6000000_dp, 99.5000000_dp, 99.4000000_dp, 99.3000000_dp, &
        99.2000000_dp, 99.1000000_dp, 99.0000000_dp, 97.5000000_dp, 95.0000000_dp, &
        92.5000000_dp, 90.0000000_dp, 87.5000000_dp, 85.0000000_dp, 82.5000000_dp, &
        80.0000000_dp, 77.5000000_dp, 75.0000000_dp, 72.5000000_dp, 70.0000000_dp, &
        67.5000000_dp, 65.0000000_dp, 62.5000000_dp, 60.0000000_dp, 57.5000000_dp, &
        55.0000000_dp, 52.5000000_dp, 50.0000000_dp, 47.5000000_dp, 45.0000000_dp, &
        42.5000000_dp, 40.0000000_dp, 37.5000000_dp, 35.0000000_dp, 32.5000000_dp, &
        30.0000000_dp, 27.5000000_dp, 25.0000000_dp, 22.5000000_dp, 20.0000000_dp, &
        17.5000000_dp, 15.0000000_dp, 12.5000000_dp, 10.0000000_dp, 7.5000000_dp, &
        5.0000000_dp, 2.5000000_dp, 1.0000000_dp, 0.9000000_dp, 0.8000000_dp, &
        0.7000000_dp, 0.6000000_dp, 0.5000000_dp, 0.4000000_dp, 0.3000000_dp, &
        0.2000000_dp, 0.1000000_dp, 0.0100000_dp, 0.0010000_dp, 0.0001000_dp &
    ]
    real(dp), parameter :: crit_c(n_critical) = [ &
        0.0081900_dp, 0.0105000_dp, 0.0129800_dp, 0.0170100_dp, 0.0188000_dp, &
        0.0200500_dp, 0.0210200_dp, 0.0218600_dp, 0.0225800_dp, 0.0232100_dp, &
        0.0238200_dp, 0.0243700_dp, 0.0248800_dp, 0.0304500_dp, 0.0366200_dp, &
        0.0416200_dp, 0.0460800_dp, 0.0502400_dp, 0.0542900_dp, 0.0582700_dp, &
        0.0622200_dp, 0.0662100_dp, 0.0702600_dp, 0.0743900_dp, 0.0785900_dp, &
        0.0829500_dp, 0.0874700_dp, 0.0921400_dp, 0.0970300_dp, 0.1021200_dp, &
        0.1075000_dp, 0.1131500_dp, 0.1190700_dp, 0.1253500_dp, 0.1320800_dp, &
        0.1391900_dp, 0.1467900_dp, 0.1550300_dp, 0.1640300_dp, 0.1738000_dp, &
        0.1844300_dp, 0.1963800_dp, 0.2094300_dp, 0.2244000_dp, 0.2413200_dp, &
        0.2612300_dp, 0.2843800_dp, 0.3124200_dp, 0.3469900_dp, 0.3935400_dp, &
        0.4599500_dp, 0.5809800_dp, 0.7457300_dp, 0.7645300_dp, 0.7857200_dp, &
        0.8100500_dp, 0.8386300_dp, 0.8738500_dp, 0.9107600_dp, 0.9650100_dp, &
        1.0365700_dp, 1.1665800_dp, 1.6021100_dp, 2.0331200_dp, 2.5787800_dp &
    ]
    real(dp), parameter :: crit_ct(n_critical) = [ &
        0.0075900_dp, 0.0087000_dp, 0.0102300_dp, 0.0127200_dp, 0.0137800_dp, &
        0.0145400_dp, 0.0150900_dp, 0.0155900_dp, 0.0159800_dp, 0.0163700_dp, &
        0.0167300_dp, 0.0170400_dp, 0.0173100_dp, 0.0202900_dp, 0.0234200_dp, &
        0.0258400_dp, 0.0279100_dp, 0.0298000_dp, 0.0315800_dp, 0.0332700_dp, &
        0.0349200_dp, 0.0365300_dp, 0.0381300_dp, 0.0397300_dp, 0.0413500_dp, &
        0.0429800_dp, 0.0446400_dp, 0.0463100_dp, 0.0480500_dp, 0.0498100_dp, &
        0.0516300_dp, 0.0535100_dp, 0.0554600_dp, 0.0575300_dp, 0.0597000_dp, &
        0.0619500_dp, 0.0643400_dp, 0.0668900_dp, 0.0696200_dp, 0.0725200_dp, &
        0.0756400_dp, 0.0790200_dp, 0.0827300_dp, 0.0868500_dp, 0.0915000_dp, &
        0.0967200_dp, 0.1028500_dp, 0.1101300_dp, 0.1191700_dp, 0.1310400_dp, &
        0.1479700_dp, 0.1777500_dp, 0.2180100_dp, 0.2228200_dp, 0.2279900_dp, &
        0.2338700_dp, 0.2410900_dp, 0.2492800_dp, 0.2588800_dp, 0.2717300_dp, &
        0.2893900_dp, 0.3220000_dp, 0.4321800_dp, 0.5470800_dp, 0.6953800_dp &
    ]
    public :: leybourne, leybourne_results

    type :: leybourne_results
        !! H0: level series is stationary, against a nonstationary alternative.
        real(dp) :: statistic = 0.0_dp   !! Leybourne-McCabe eta / variance
        real(dp) :: pvalue = 0.0_dp      !! simulated-reference interpolated upper-tail probability
        real(dp) :: critical_values(3) = 0.0_dp !! 1%, 5%, and 10% critical statistics
        real(dp) :: theta = 0.0_dp       !! ARIMA MA(1) parameter, if available
        real(dp) :: var94 = 0.0_dp       !! filtered-series detrended residual variance
        real(dp) :: var99 = 0.0_dp       !! |theta| * fitted ARIMA innovation variance
        real(dp), allocatable :: arparams(:) !! autoregressive lag coefficients
        integer :: arlags = 0           !! fitted AR(p) order
        integer :: nobs = 0             !! original time-series length
        integer :: status = 1           !! zero indicates success
        character(len=160) :: message = 'Invalid Leybourne-McCabe input'
    end type leybourne_results

contains

    function leybourne(x, arlags, regression, method, varest) result(res)
        !! Leybourne-McCabe stationarity test, statsmodels.tsa.stattools.leybourne.
        !! Estimate ARIMA(p,1,1) by two-stage OLS or existing Gaussian MLE.
        !! Set arlags=-1 to select p empirically from OLS partial autocorrelations.
        !! The default 'ols' follows the callable statsmodels class default;
        !! the upstream .run() entry point defaults to 'mle'.
        real(dp), intent(in) :: x(:)              !! chronological observations
        integer, intent(in), optional :: arlags  !! p in [0,n/2], -1 for automatic; default 1
        character(len=*), intent(in), optional :: regression !! 'c' or 'ct'; default 'c'
        character(len=*), intent(in), optional :: method !! 'ols' or 'mle'; default 'ols'
        character(len=*), intent(in), optional :: varest !! 'var94' or 'var99'; default 'var94'
        type(leybourne_results) :: res
        type(arima_results) :: ml
        type(regression_results) :: trend_fit
        real(dp), allocatable :: innovation(:), z(:), resid(:), trend(:,:), ar(:)
        real(dp) :: accum, eta, denom
        integer :: n, p, k, j, code
        character(len=8) :: reg, fitmethod, variance
        n=size(x)
        res%nobs=n
        if (n<8 .or. .not.all(ieee_is_finite(x))) then
            res%message='Need at least 8 finite observations'
            return
        end if
        reg='c'
        if (present(regression)) reg=lower(trim(adjustl(regression)))
        fitmethod='ols'
        if (present(method)) fitmethod=lower(trim(adjustl(method)))
        variance='var94'
        if (present(varest)) variance=lower(trim(adjustl(varest)))
        if (reg/='c' .and. reg/='ct') then
            res%message='regression must be c or ct'
            return
        end if
        if (fitmethod/='ols' .and. fitmethod/='mle') then
            res%message='method must be ols or mle'
            return
        end if
        if (variance/='var94' .and. variance/='var99') then
            res%message='varest must be var94 or var99'
            return
        end if
        p=1
        if (present(arlags)) p=arlags
        if (p==-1) then
            call select_arlags(x,p,code)
            if (code/=0) then
                res%message='OLS PACF auto-lag selection failed'
                return
            end if
        end if
        if (p<0 .or. p>n/2 .or. n-1-p<=p+3) then
            res%message='AR order outside supported sample-size bounds'
            return
        end if
        res%arlags=p
        allocate(ar(p))
        if (fitmethod=='ols') then
            call estimate_twostage(x,p,reg,ar,res%theta,innovation,code)
            if (code/=0) then
                res%status=2
                res%message='Two-stage ARIMA regression failed'
                return
            end if
        else
            ! Reuse a genuine Gaussian Kalman-filter MLE, rather than relabeling OLS.
            ! The existing Fortran ARIMA optimizer is not the statsmodels SARIMAX
            ! optimizer; small finite-sample differences can remain.
            ml=arima_mle(x,p,1,1,include_intercept=(reg=='ct'),initialization='diffuse')
            if (ml%status/=0) then
                res%status=3
                res%message='Gaussian ARIMA MLE failed: '//trim(ml%message)
                return
            end if
            ar=ml%ar
            res%theta=ml%ma(1)
            innovation=ml%resid
            ! The diffuse Kalman filter deliberately reports a NaN for the
            ! first uninformative level innovation. statsmodels ARIMA reports
            ! the first level minus its fitted deterministic trend instead.
            ! Reconstruct that first observation innovation for var99.
            if (size(innovation)/=n) then
                res%status=3
                res%message='Unexpected MLE innovation length'
                return
            end if
            if (.not.ieee_is_finite(innovation(1))) innovation(1)=x(1)-ml%mean
            if (.not.all(ieee_is_finite(innovation))) then
                res%status=3
                res%message='Nonfinite Gaussian MLE innovation'
                return
            end if
        end if
        res%arparams=ar
        res%var99=abs(res%theta*dot_product(innovation,innovation)/real(size(innovation),dp))
        allocate(z(n-p))
        do k=1,n-p
            z(k)=x(k+p)
            do j=1,p
                z(k)=z(k)-ar(j)*x(k+p-j)
            end do
        end do
        if (reg=='c') then
            resid=z-sum(z)/real(size(z),dp)
            res%critical_values=[0.74573_dp,0.45995_dp,0.34699_dp]
        else
            allocate(trend(n-p,2))
            trend(:,1)=1.0_dp
            trend(:,2)=[(real(k,dp),k=1,n-p)]
            trend_fit=ols(z,trend)
            if (trend_fit%status/=0) then
                res%status=4
                res%message='Trend detrending failed'
                return
            end if
            resid=trend_fit%resid
            res%critical_values=[0.21801_dp,0.14797_dp,0.11917_dp]
        end if
        res%var94=dot_product(resid,resid)/real(size(resid),dp)
        denom=res%var94
        if (variance=='var99') denom=res%var99
        if (.not.ieee_is_finite(denom) .or. denom<=tiny(1.0_dp)) then
            res%status=5
            res%message='Variance estimator is zero or nonfinite'
            return
        end if
        accum=0.0_dp
        eta=0.0_dp
        do k=1,size(resid)
            accum=accum+resid(k)
            eta=eta+accum**2
        end do
        eta=eta/real(size(resid),dp)**2
        res%statistic=eta/denom
        if (.not.ieee_is_finite(res%statistic)) then
            res%status=5
            res%message='Nonfinite test statistic'
            return
        end if
        if (reg=='c') then
            res%pvalue=critical_tail(res%statistic,crit_c)
        else
            res%pvalue=critical_tail(res%statistic,crit_ct)
        end if
        res%status=0
        res%message='success'
    end function leybourne

    subroutine estimate_twostage(x, p, regression, ar, theta, innovation, status)
        !! Reproduce statsmodels _tsls_arima: regress differences on p lags,
        !! then include the NEGATIVE of lagged first-stage residuals.
        real(dp), intent(in) :: x(:)                   !! levels series
        integer, intent(in) :: p                      !! AR difference-model order
        character(len=*), intent(in) :: regression    !! c/ct
        real(dp), intent(out) :: ar(:)                 !! p autoregression coefficients
        real(dp), intent(out) :: theta                !! MA(1) coefficient
        real(dp), allocatable, intent(out) :: innovation(:) !! second-stage residuals
        integer, intent(out) :: status                !! 0 success; nonzero OLS failure
        type(regression_results) :: first, second
        real(dp), allocatable :: diff(:), y(:), design(:,:), lagged_error(:)
        integer :: n, m, offset, j, k
        status=1
        n=size(x)
        m=n-1-p
        diff=x(2:n)-x(1:n-1)
        y=diff(p+1:)
        offset=0
        if (regression=='ct') offset=1
        allocate(design(m,p+offset+1),lagged_error(m))
        if (offset==1) design(:,1)=1.0_dp
        do j=1,p
            do k=1,m
                design(k,offset+j)=diff(p+k-j)
            end do
        end do
        if (p>0) then
            first=ols(y,design(:,:offset+p))
            if (first%status/=0) return
            lagged_error(1)=0.0_dp
            lagged_error(2:)=first%resid(:m-1)
        else
            lagged_error(1)=0.0_dp
            lagged_error(2:)=-y(:m-1)
        end if
        design(:,p+offset+1)=-lagged_error
        second=ols(y,design)
        if (second%status/=0) return
        if (p>0) ar=second%params(offset+1:offset+p)
        theta=second%params(offset+p+1)
        innovation=second%resid
        status=0
    end subroutine estimate_twostage

    subroutine select_arlags(x, p, status)
        !! statsmodels _autolag uses PACF(method='ols') and the first PACF
        !! inside +-1.96/sqrt(n), returning one less than that PACF lag.
        real(dp), intent(in) :: x(:) !! original series, chronological
        integer, intent(out) :: p    !! selected AR(p) order
        integer, intent(out) :: status !! 0 if valid
        type(regression_results) :: fit
        real(dp), allocatable :: rhs(:), design(:,:)
        real(dp) :: ci
        integer :: n, maxlag, lag, k, j, m
        n=size(x)
        maxlag=min(n/2,10)
        ci=1.96_dp/sqrt(real(n,dp))
        p=maxlag
        status=0
        do lag=1,maxlag
            m=n-lag
            rhs=x(lag+1:n)
            allocate(design(m,lag+1))
            design(:,1)=1.0_dp
            do j=1,lag
                do k=1,m
                    design(k,j+1)=x(lag+k-j)
                end do
            end do
            fit=ols(rhs,design)
            if (fit%status/=0) then
                status=1
                return
            end if
            if (abs(fit%params(lag+1))<ci) then
                p=lag-1
                return
            end if
            deallocate(design)
        end do
    end subroutine select_arlags

    real(dp) function critical_tail(stat, critical) result(p)
        !! Linear interpolation of original table (upper-tail percentages).
        real(dp), intent(in) :: stat                 !! LM test statistic
        real(dp), intent(in) :: critical(:)          !! increasing statistics
        integer :: i
        p=prob_percent(n_critical)*0.01_dp
        if (stat<=critical(1)) then
            p=prob_percent(1)*0.01_dp
            return
        end if
        if (stat>=critical(n_critical)) then
            p=prob_percent(n_critical)*0.01_dp
            return
        end if
        do i=1,n_critical-1
            if (stat<=critical(i+1)) then
                p=(prob_percent(i)+(prob_percent(i+1)-prob_percent(i))* &
                    (stat-critical(i))/(critical(i+1)-critical(i)))*0.01_dp
                return
            end if
        end do
    end function critical_tail

    pure function lower(s) result(t)
        !! ASCII case folding for option strings.
        character(len=*), intent(in) :: s !! original string
        character(len=len(s)) :: t
        integer :: i, ic
        t=s
        do i=1,len(s)
            ic=iachar(s(i:i))
            if (ic>=iachar('A') .and. ic<=iachar('Z')) t(i:i)=achar(ic+32)
        end do
    end function lower

end module statsmodels_leybourne
