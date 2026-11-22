! SPDX-License-Identifier: MIT
! ARMA(p,q) information-criterion order grid, as in
! statsmodels.tsa.stattools.arma_order_select_ic.
module statsmodels_arma_order
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_arima, only : arima_results
    use statsmodels_arima_mle, only : arima_mle
    implicit none
    private
    integer, parameter :: dp = real64
    public :: arma_order_select_ic, arma_order_selection_results

    type :: arma_order_selection_results
        !! All matrices have zero-based AR and MA orders: (0:max_ar,0:max_ma).
        real(dp), allocatable :: aic(:,:)       !! -2 loglike + 2 k
        real(dp), allocatable :: bic(:,:)       !! -2 loglike + log(n) k
        real(dp), allocatable :: hqic(:,:)      !! -2 loglike + 2 log(log(n)) k
        real(dp), allocatable :: llf(:,:)       !! exact Gaussian log likelihood
        integer, allocatable :: fit_status(:,:) !! zero=successful ARIMA MLE fit
        integer, allocatable :: iterations(:,:) !! optimizer iterations per model
        integer :: aic_min_order(2) = -1       !! minimizing (p,q) or -1 if none
        integer :: bic_min_order(2) = -1       !! minimizing (p,q) or -1 if none
        integer :: hqic_min_order(2) = -1      !! minimizing (p,q) or -1 if none
        integer :: selected_order(2) = -1      !! minimizing (p,q) for requested IC
        integer :: max_ar = -1                !! largest AR lag searched
        integer :: max_ma = -1                !! largest MA lag searched
        integer :: attempted = 0             !! ARMA specifications attempted
        integer :: converged = 0             !! successful Gaussian MLE fits
        integer :: failed = 0                !! failed or unsupported specifications
        integer :: status = 1                !! 0=some fits; 1=invalid input; 2=no fits
        character(len=4) :: ic = 'bic'        !! selected criterion: aic, bic, hqic, all
        character(len=1) :: trend = 'c'      !! 'c' includes a mean; 'n' excludes it
        character(len=160) :: message = 'Invalid input'
    end type arma_order_selection_results

contains

    function arma_order_select_ic(y, max_ar, max_ma, ic, trend, max_iter, tol) result(res)
        !! Fit every ARMA(p,q) for p=0..max_ar, q=0..max_ma by stationary
        !! exact Gaussian MLE. Failed model cells contain quiet NaNs.  The
        !! matrices are always produced for all three information criteria;
        !! ic selects res%selected_order, with 'all' selecting BIC by default.
        !! Unlike Python, the Fortran interface does not accept model_kw or
        !! fit_kw dictionaries. max_iter and tol control the existing optimizer.
        real(dp), intent(in) :: y(:)              !! finite univariate series, >=6 samples
        integer, intent(in), optional :: max_ar    !! highest AR lag (default 4; 0:12)
        integer, intent(in), optional :: max_ma    !! highest MA lag (default 2; 0:12)
        character(len=*), intent(in), optional :: ic !! aic, bic (default), hqic, all
        character(len=*), intent(in), optional :: trend !! 'c' (default) or 'n'
        integer, intent(in), optional :: max_iter !! maximum Gaussian MLE iterations
        real(dp), intent(in), optional :: tol     !! Gaussian MLE gradient tolerance
        type(arma_order_selection_results) :: res
        type(arima_results) :: fit
        integer :: p, q, k, n, nar, nma
        real(dp) :: nan, nreal, ll, penalty

        n = size(y)
        nar = 4
        if (present(max_ar)) nar = max_ar
        nma = 2
        if (present(max_ma)) nma = max_ma
        if (present(ic)) res%ic = trim(ic)
        if (present(trend)) res%trend = trim(trend)
        if (n < 6 .or. nar < 0 .or. nma < 0 .or. nar > 12 .or. nma > 12) then
            res%message = 'Need >=6 observations and AR/MA maxima in 0:12'
            return
        end if
        if (.not.all(ieee_is_finite(y))) then
            res%message = 'Series must contain only finite observations'
            return
        end if
        if (res%trend /= 'c' .and. res%trend /= 'n') then
            res%message = 'trend must be c or n'
            return
        end if
        select case(res%ic)
        case('aic','bic','hqic','all')
        case default
            res%message = 'ic must be aic, bic, hqic or all'
            return
        end select
        if (present(max_iter)) then
            if (max_iter < 1) then
                res%message = 'max_iter must be positive'
                return
            end if
        end if
        if (present(tol)) then
            if (.not.ieee_is_finite(tol)) then
                res%message = 'tol must be positive and finite'
                return
            end if
            if (tol <= 0.0_dp) then
                res%message = 'tol must be positive and finite'
                return
            end if
        end if

        res%max_ar = nar
        res%max_ma = nma
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(res%aic(0:nar,0:nma),res%bic(0:nar,0:nma), &
            res%hqic(0:nar,0:nma),res%llf(0:nar,0:nma), &
            res%fit_status(0:nar,0:nma),res%iterations(0:nar,0:nma))
        res%aic = nan
        res%bic = nan
        res%hqic = nan
        res%llf = nan
        res%fit_status = 1
        res%iterations = 0
        nreal = real(n,dp)
        do p=0,nar
            do q=0,nma
                res%attempted = res%attempted+1
                ! The existing ARIMA fitter limits the total degree to 12.
                if (p+q > 12) then
                    res%failed = res%failed+1
                    cycle
                end if
                fit = arima_mle(y,p,0,q,include_intercept=(res%trend=='c'), &
                    max_iter=max_iter,tol=tol)
                res%fit_status(p,q) = fit%status
                res%iterations(p,q) = fit%iterations
                if (fit%status /= 0) then
                    res%failed = res%failed+1
                    cycle
                end if
                ll = fit%llf
                if (.not.ieee_is_finite(ll)) then
                    res%fit_status(p,q) = 1
                    res%failed = res%failed+1
                    cycle
                end if
                res%converged = res%converged+1
                k = p+q+1
                if (res%trend == 'c') k = k+1
                penalty = real(k,dp)
                res%llf(p,q) = ll
                res%aic(p,q) = -2.0_dp*ll+2.0_dp*penalty
                res%bic(p,q) = -2.0_dp*ll+log(nreal)*penalty
                res%hqic(p,q) = -2.0_dp*ll+2.0_dp*log(log(nreal))*penalty
                call update_minimum(res%aic(p,q),res%aic,res%aic_min_order,p,q)
                call update_minimum(res%bic(p,q),res%bic,res%bic_min_order,p,q)
                call update_minimum(res%hqic(p,q),res%hqic,res%hqic_min_order,p,q)
            end do
        end do
        if (res%converged == 0) then
            res%status = 2
            res%message = 'No ARMA models converged'
            return
        end if
        res%status = 0
        res%message = 'OK'
        if (res%failed /= 0) res%message = 'OK; unsuccessful grid cells are NaN'
        select case(res%ic)
        case('aic')
            res%selected_order = res%aic_min_order
        case('hqic')
            res%selected_order = res%hqic_min_order
        case default
            res%selected_order = res%bic_min_order
        end select
    end function arma_order_select_ic

    subroutine update_minimum(score, grid, best_order, p, q)
        !! Preserve the first (p,q) on ties, as Python's row-major argmin.
        real(dp), intent(in) :: score            !! finite criterion for candidate p,q
        real(dp), intent(in) :: grid(0:,0:)       !! scores for already visited cells
        integer, intent(inout) :: best_order(2)  !! current winning (p,q), -1 initially
        integer, intent(in) :: p                 !! candidate AR order
        integer, intent(in) :: q                 !! candidate MA order
        if (best_order(1) < 0) then
            best_order = [p,q]
        else if (score < grid(best_order(1),best_order(2))) then
            best_order = [p,q]
        end if
    end subroutine update_minimum

end module statsmodels_arma_order
