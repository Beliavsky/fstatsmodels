! SPDX-License-Identifier: MIT
! Rolling ordinary and weighted least squares, following statsmodels.regression.rolling.
module statsmodels_rolling
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_normal, only : normal_ppf
    use scifort_student_t, only : t_ppf, t_sf
    use scifort_incomplete_beta, only : betainc
    use statsmodels_regression, only : regression_results, ols, wls
    implicit none
    private
    integer, parameter :: dp = real64
    public :: rolling_results, rolling_ols_fit, rolling_wls_fit, rolling_ols, rolling_wls

    type :: rolling_results
        !! One regression fit per window endpoint, aligned to the input rows.
        !! Unavailable endpoints are NaN-filled and have nobs(i)=0.
        real(dp), allocatable :: params(:,:)     !! coefficients (n, k)
        real(dp), allocatable :: bse(:,:)        !! standard errors (n, k)
        real(dp), allocatable :: tvalues(:,:)    !! coefficient / SE (n, k)
        real(dp), allocatable :: pvalues(:,:)    !! two-sided p-values (n, k)
        real(dp), allocatable :: cov_params(:,:,:) !! covariance (n, k, k)
        real(dp), allocatable :: rsquared(:)     !! within-window R-squared (n)
        real(dp), allocatable :: rsquared_adj(:) !! adjusted R-squared (n)
        real(dp), allocatable :: ssr(:)          !! weighted residual SS (n)
        real(dp), allocatable :: scale(:)        !! SSR / residual df (n)
        real(dp), allocatable :: llf(:)          !! Gaussian log likelihood (n)
        real(dp), allocatable :: aic(:)          !! Akaike information criterion (n)
        real(dp), allocatable :: bic(:)          !! Bayesian information criterion (n)
        real(dp), allocatable :: fvalue(:)       !! overall model F (n)
        real(dp), allocatable :: f_pvalue(:)     !! overall model F p-values (n)
        integer, allocatable :: nobs(:)          !! valid window observations (n)
        integer, allocatable :: df_model(:)      !! model df (n)
        integer, allocatable :: df_resid(:)      !! residual df (n)
        logical, allocatable :: valid_window(:)  !! true for successfully fitted windows
        integer :: window = 0                   !! nominal moving window size
        integer :: min_nobs = 0                 !! minimum nonmissing observations
        logical :: expanding = .false.         !! begin fitting before a complete window
        logical :: weighted = .false.          !! WLS if true
        logical :: use_t = .false.             !! Student t, else Gaussian inference
        logical :: params_only = .false.       !! only parameters and counts populated
        character(len=12) :: missing = 'drop'   !! drop, skip, raise
        character(len=12) :: cov_type = 'nonrobust' !! nonrobust, HC0/HCCM; optional HC1-3
        character(len=12) :: method = 'refit'    !! refit or incremental
        integer :: reset = 50                    !! cross-product reconstruction interval
        integer :: n_resets = 0                 !! number of incremental full reconstructions
        integer :: n_fallback = 0               !! windows sent to rank-revealing backend
        integer :: status = 1                  !! zero means at least one fit succeeded
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: conf_int => rolling_conf_int
    end type rolling_results

    interface rolling_ols
        module procedure rolling_ols_fit
    end interface rolling_ols
    interface rolling_wls
        module procedure rolling_wls_fit
    end interface rolling_wls

contains

    function rolling_ols_fit(y, x, window, min_nobs, missing, expanding, &
                             cov_type, use_t, params_only, method, reset) result(res)
        !! RollingOLS: fit a separate OLS to each eligible window.
        !! No intercept is added implicitly (use add_constant before calling).
        real(dp), intent(in) :: y(:)                  !! response, n
        real(dp), intent(in) :: x(:,:)                !! regressor matrix (n,k)
        integer, intent(in) :: window                 !! number of rows per moving window
        integer, intent(in), optional :: min_nobs     !! min usable rows (default k)
        character(len=*), intent(in), optional :: missing !! drop, skip, raise (default drop)
        logical, intent(in), optional :: expanding    !! fit before full window (default false)
        character(len=*), intent(in), optional :: cov_type !! nonrobust, HC0, HCCM, HC1-3
        logical, intent(in), optional :: use_t         !! Student-t inference (default false)
        logical, intent(in), optional :: params_only   !! suppress inference results
        character(len=*), intent(in), optional :: method !! refit (default), incremental
        integer, intent(in), optional :: reset         !! cross-product rebuild frequency (default 50)
        type(rolling_results) :: res
        call fit_rolling(y, x, window, res, min_nobs=min_nobs, missing=missing, &
                         expanding=expanding, cov_type=cov_type, use_t=use_t, &
                         params_only=params_only, method=method, reset=reset)
    end function rolling_ols_fit

    function rolling_wls_fit(y, x, weights, window, min_nobs, missing, &
                             expanding, cov_type, use_t, params_only, method, reset) result(res)
        !! RollingWLS: weighted rolling regressions; weights are inverse variances.
        !! No intercept is added implicitly (use add_constant before calling).
        real(dp), intent(in) :: y(:)                  !! response, n
        real(dp), intent(in) :: x(:,:)                !! regressor matrix (n,k)
        real(dp), intent(in) :: weights(:)            !! positive weights (n), NaN denotes missing
        integer, intent(in) :: window                 !! number of rows per moving window
        integer, intent(in), optional :: min_nobs     !! min usable rows (default k)
        character(len=*), intent(in), optional :: missing !! drop, skip, raise (default drop)
        logical, intent(in), optional :: expanding    !! fit before full window (default false)
        character(len=*), intent(in), optional :: cov_type !! nonrobust, HC0, HCCM, HC1-3
        logical, intent(in), optional :: use_t         !! Student-t inference (default false)
        logical, intent(in), optional :: params_only   !! suppress inference results
        character(len=*), intent(in), optional :: method !! refit (default), incremental
        integer, intent(in), optional :: reset         !! cross-product rebuild frequency (default 50)
        type(rolling_results) :: res
        call fit_rolling(y, x, window, res, weights=weights, min_nobs=min_nobs, &
                         missing=missing, expanding=expanding, cov_type=cov_type, &
                         use_t=use_t, params_only=params_only, method=method, reset=reset)
    end function rolling_wls_fit

    subroutine fit_rolling(y, x, window, res, weights, min_nobs, missing, &
                           expanding, cov_type, use_t, params_only, method, reset)
        real(dp), intent(in) :: y(:)                  !! response (n)
        real(dp), intent(in) :: x(:,:)                !! predictors (n,k)
        integer, intent(in) :: window                 !! moving-window length
        type(rolling_results), intent(out) :: res     !! filled result arrays and diagnostics
        real(dp), intent(in), optional :: weights(:)  !! weights, n
        integer, intent(in), optional :: min_nobs     !! minimum valid observations
        character(len=*), intent(in), optional :: missing !! missing-data strategy
        logical, intent(in), optional :: expanding    !! expanding initial fit
        character(len=*), intent(in), optional :: cov_type !! covariance method
        logical, intent(in), optional :: use_t         !! Student t inference
        logical, intent(in), optional :: params_only   !! compute parameters only
        character(len=*), intent(in), optional :: method !! refit or incremental
        integer, intent(in), optional :: reset         !! interval between exact window rebuilds
        type(regression_results) :: fit
        real(dp), allocatable :: yw(:), xx(:,:), ww(:)
        logical, allocatable :: observed(:)
        real(dp) :: nan
        integer :: n, k, mn, first, i, j, lo, num, r, accepted
        character(len=12) :: cm
        n=size(y)
        k=size(x,2)
        res%window=window
        res%weighted=present(weights)
        if (present(expanding)) res%expanding=expanding
        if (present(use_t)) res%use_t=use_t
        if (present(params_only)) res%params_only=params_only
        if (present(missing)) res%missing=trim(missing)
        if (present(cov_type)) res%cov_type=trim(cov_type)
        if (present(method)) res%method=trim(method)
        if (present(reset)) res%reset=reset
        cm=res%cov_type
        if (cm == 'HCCM') cm='HC0'
        res%cov_type=cm
        mn=k
        if (present(min_nobs)) mn=min_nobs
        res%min_nobs=mn
        res%message='Invalid input'
        if (k<1 .or. size(x,1)/=n .or. n<2) then
            res%message='Require n>=2, k>=1 and size(X,1)==size(y)'
            return
        end if
        if (window<=k .or. window>n) then
            res%message='Require k < window <= n for positive residual degrees of freedom'
            return
        end if
        if (mn<k .or. mn>window) then
            res%message='Require k <= min_nobs <= window'
            return
        end if
        if (res%method/='refit' .and. res%method/='incremental') then
            res%message='method must be refit or incremental'
            return
        end if
        if (res%reset<1) then
            res%message='reset must be a positive integer'
            return
        end if
        if (res%missing/='drop' .and. res%missing/='skip' .and. res%missing/='raise') then
            res%message='Missing strategy must be drop, skip, or raise'
            return
        end if
        select case(cm)
        case ('nonrobust','HC0','HC1','HC2','HC3')
        case default
            res%message='cov_type must be nonrobust, HC0/HCCM, or HC1-3'
            return
        end select
        if (present(weights)) then
            if (size(weights)/=n) then
                res%message='weights must have length n'
                return
            end if
            if (any(weights<=0.0_dp .and. ieee_is_finite(weights))) then
                res%message='Finite weights must be strictly positive'
                return
            end if
        end if
        allocate(observed(n))
        do i=1,n
            observed(i)=ieee_is_finite(y(i)) .and. all(ieee_is_finite(x(i,:)))
            if (present(weights)) observed(i)=observed(i) .and. ieee_is_finite(weights(i))
        end do
        if (res%missing=='raise' .and. .not.all(observed)) then
            res%message='Nonfinite response, predictor, or weight with missing=raise'
            return
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(res%params(n,k), res%bse(n,k), res%tvalues(n,k), res%pvalues(n,k))
        allocate(res%cov_params(n,k,k), res%rsquared(n), res%rsquared_adj(n))
        allocate(res%ssr(n),res%scale(n),res%llf(n),res%aic(n),res%bic(n))
        allocate(res%fvalue(n),res%f_pvalue(n))
        allocate(res%nobs(n),res%df_model(n),res%df_resid(n),res%valid_window(n))
        res%params=nan
        res%bse=nan
        res%tvalues=nan
        res%pvalues=nan
        res%cov_params=nan
        res%rsquared=nan
        res%rsquared_adj=nan
        res%ssr=nan
        res%scale=nan
        res%llf=nan
        res%aic=nan
        res%bic=nan
        res%fvalue=nan
        res%f_pvalue=nan
        res%nobs=0
        res%df_model=0
        res%df_resid=0
        res%valid_window=.false.
        first=window
        if (res%expanding) first=mn
        if (res%method=='incremental') then
            call fit_incremental(y,x,observed,first,res,weights=weights)
            return
        end if
        accepted=0
        do i=first,n
            lo=max(1,i-window+1)
            if (res%missing=='skip' .and. .not.all(observed(lo:i))) cycle
            num=count(observed(lo:i))
            if (num<mn .or. num<=k) cycle
            allocate(yw(num),xx(num,k))
            if (present(weights)) allocate(ww(num))
            r=0
            do j=lo,i
                if (.not.observed(j)) cycle
                r=r+1
                yw(r)=y(j)
                xx(r,:)=x(j,:)
                if (present(weights)) ww(r)=weights(j)
            end do
            if (present(weights)) then
                fit=wls(yw,xx,ww,cov_type=cm,use_t=res%use_t)
            else
                fit=ols(yw,xx,cov_type=cm,use_t=res%use_t)
            end if
            if (allocated(ww)) deallocate(ww)
            deallocate(yw,xx)
            if (fit%status/=0) cycle
            ! RollingOLS's default inverse method skips singular windows.
            if (fit%rank/=k) cycle
            accepted=accepted+1
            res%valid_window(i)=.true.
            res%nobs(i)=num
            res%df_model(i)=fit%df_model
            res%df_resid(i)=fit%df_resid
            res%params(i,:)=fit%params
            if (res%params_only) cycle
            res%bse(i,:)=fit%bse
            res%tvalues(i,:)=fit%tvalues
            res%pvalues(i,:)=fit%pvalues
            res%cov_params(i,:,:)=fit%cov_params
            res%rsquared(i)=fit%rsquared
            res%rsquared_adj(i)=fit%rsquared_adj
            res%ssr(i)=fit%ssr
            res%scale(i)=fit%scale
            res%llf(i)=fit%llf
            res%aic(i)=fit%aic
            res%bic(i)=fit%bic
            res%fvalue(i)=fit%fvalue
            res%f_pvalue(i)=fit%f_pvalue
        end do
        if (accepted==0) then
            res%status=2
            res%message='No estimable windows (insufficient observations or singular designs)'
        else
            res%status=0
            res%message='OK'
        end if
    end subroutine fit_rolling


    subroutine fit_incremental(y,x,observed,first,res,weights)
        !! Maintain sufficient statistics for the *current* moving window.
        !! Every observation is added/removed, including through skipped windows.
        !! Periodic reconstruction bounds drift; ill-conditioned designs use SVD refits.
        real(dp), intent(in) :: y(:)                !! response, n
        real(dp), intent(in) :: x(:,:)              !! design, (n,k)
        logical, intent(in) :: observed(:)          !! validity by observation
        integer, intent(in) :: first                 !! first eligible endpoint
        type(rolling_results), intent(inout) :: res   !! fitted endpoints and diagnostics
        real(dp), intent(in), optional :: weights(:)  !! optional positive weights, n
        type(regression_results) :: refit_fit
        real(dp), allocatable :: gram(:,:), rhs(:), wx(:), yr(:), xx(:,:), ww(:)
        real(dp) :: sw, sy, sy2, sumlogw
        integer :: n,k,i,j,lo,num,ninvalid,r,accepted
        logical :: successful
        n=size(y)
        k=size(x,2)
        allocate(gram(k,k),rhs(k),wx(k))
        gram=0.0_dp
        rhs=0.0_dp
        wx=0.0_dp
        sw=0.0_dp
        sy=0.0_dp
        sy2=0.0_dp
        sumlogw=0.0_dp
        num=0
        ninvalid=0
        accepted=0
        do i=1,n
            lo=max(1,i-res%window+1)
            if (i==1 .or. mod(i-1,res%reset)==0) then
                gram=0.0_dp
                rhs=0.0_dp
                wx=0.0_dp
                sw=0.0_dp
                sy=0.0_dp
                sy2=0.0_dp
                sumlogw=0.0_dp
                num=0
                ninvalid=0
                do j=lo,i
                    if (observed(j)) then
                        call change_row(j,1.0_dp)
                        num=num+1
                    else
                        ninvalid=ninvalid+1
                    end if
                end do
                res%n_resets=res%n_resets+1
            else
                if (i>res%window) then
                    j=i-res%window
                    if (observed(j)) then
                        call change_row(j,-1.0_dp)
                        num=num-1
                    else
                        ninvalid=ninvalid-1
                    end if
                end if
                if (observed(i)) then
                    call change_row(i,1.0_dp)
                    num=num+1
                else
                    ninvalid=ninvalid+1
                end if
            end if
            if (i<first) cycle
            if (res%missing=='skip' .and. ninvalid>0) cycle
            if (num<res%min_nobs .or. num<=k) cycle
            successful=.false.
            call fit_incremental_endpoint(y,x,observed,lo,i,num,gram,rhs,wx,sw,sy,sy2, &
                                          sumlogw,res,successful,weights=weights)
            if (successful) then
                accepted=accepted+1
                cycle
            end if
            ! Reject singular or poorly conditioned normal equations: use the
            ! original rank-revealing SVD implementation, with identical API.
            res%n_fallback=res%n_fallback+1
            allocate(yr(num),xx(num,k))
            if (present(weights)) allocate(ww(num))
            r=0
            do j=lo,i
                if (.not.observed(j)) cycle
                r=r+1
                yr(r)=y(j)
                xx(r,:)=x(j,:)
                if (present(weights)) ww(r)=weights(j)
            end do
            if (present(weights)) then
                refit_fit=wls(yr,xx,ww,cov_type=res%cov_type,use_t=res%use_t)
            else
                refit_fit=ols(yr,xx,cov_type=res%cov_type,use_t=res%use_t)
            end if
            if (allocated(ww)) deallocate(ww)
            deallocate(yr,xx)
            if (refit_fit%status/=0) cycle
            if (refit_fit%rank/=k) cycle
            call store_refit_endpoint(res,i,num,refit_fit)
            accepted=accepted+1
        end do
        if (accepted==0) then
            res%status=2
            res%message='No estimable windows (insufficient observations or singular designs)'
        else
            res%status=0
            res%message='OK'
        end if
    contains
        subroutine change_row(j,sign)
            integer, intent(in) :: j          !! observation to add or remove
            real(dp), intent(in) :: sign      !! +1 to add, -1 to remove
            real(dp) :: w, a
            integer :: l
            w=1.0_dp
            if (present(weights)) w=weights(j)
            a=sign*w
            do l=1,k
                gram(:,l)=gram(:,l)+a*x(j,:)*x(j,l)
            end do
            rhs=rhs+a*x(j,:)*y(j)
            wx=wx+a*x(j,:)
            sw=sw+a
            sy=sy+a*y(j)
            sy2=sy2+a*y(j)**2
            if (present(weights)) sumlogw=sumlogw+sign*log(w)
        end subroutine change_row
    end subroutine fit_incremental

    subroutine store_refit_endpoint(res,i,num,fit)
        !! Copy one successful fallback fit into the endpoint-aligned result.
        type(rolling_results), intent(inout) :: res !! output arrays
        integer, intent(in) :: i                  !! window endpoint
        integer, intent(in) :: num                !! valid observations
        type(regression_results), intent(in) :: fit !! SVD/QR fallback fit
        res%valid_window(i)=.true.
        res%nobs(i)=num
        res%df_model(i)=fit%df_model
        res%df_resid(i)=fit%df_resid
        res%params(i,:)=fit%params
        if (res%params_only) return
        res%bse(i,:)=fit%bse
        res%tvalues(i,:)=fit%tvalues
        res%pvalues(i,:)=fit%pvalues
        res%cov_params(i,:,:)=fit%cov_params
        res%rsquared(i)=fit%rsquared
        res%rsquared_adj(i)=fit%rsquared_adj
        res%ssr(i)=fit%ssr
        res%scale(i)=fit%scale
        res%llf(i)=fit%llf
        res%aic(i)=fit%aic
        res%bic(i)=fit%bic
        res%fvalue(i)=fit%fvalue
        res%f_pvalue(i)=fit%f_pvalue
    end subroutine store_refit_endpoint

    subroutine fit_incremental_endpoint(y,x,observed,lo,hi,num,gram,rhs,wx,sw,sy,sy2, &
                                        sumlogw,res,successful,weights)
        !! Fast full-rank solve and inference using updated normal equations.
        !! Compute residual-based quantities directly to avoid cancellation in RSS.
        real(dp), intent(in) :: y(:)                  !! responses
        real(dp), intent(in) :: x(:,:)                !! design
        logical, intent(in) :: observed(:)            !! valid rows
        integer, intent(in) :: lo                     !! first window index
        integer, intent(in) :: hi                     !! endpoint
        integer, intent(in) :: num                    !! number of valid rows
        real(dp), intent(in) :: gram(:,:)             !! sum(w*x*x')
        real(dp), intent(in) :: rhs(:)                !! sum(w*x*y)
        real(dp), intent(in) :: wx(:)                 !! sum(w*x)
        real(dp), intent(in) :: sw                    !! sum(w)
        real(dp), intent(in) :: sy                    !! sum(w*y)
        real(dp), intent(in) :: sy2                   !! sum(w*y*y), for diagnostics
        real(dp), intent(in) :: sumlogw               !! sum(log(w))
        type(rolling_results), intent(inout) :: res   !! fitted results
        logical, intent(out) :: successful            !! true if fast solve worked
        real(dp), intent(in), optional :: weights(:)  !! optional WLS weights
        real(dp) :: beta(size(rhs)),ainv(size(rhs),size(rhs))
        real(dp) :: cov(size(rhs),size(rhs)), meat(size(rhs),size(rhs))
        real(dp) :: xrow(size(rhs)), cx(size(rhs)), subcov(size(rhs),size(rhs))
        real(dp) :: subinv(size(rhs),size(rhs)), slopes(size(rhs))
        real(dp) :: bse(size(rhs)), tval(size(rhs)), pval(size(rhs))
        real(dp) :: nan, w, err, rss, tss, centered_tss, mu, scale, value, h, fac, llf
        real(dp) :: rsq, rsq_adj, fval, fpval, q, loglike_constant, const_value, candidate
        integer :: k,j,l,iconst,first_valid,nmodel,dfr,idx,m
        logical :: solved, isconst
        successful=.false.
        k=size(rhs)
        if (.not.ieee_is_finite(sw) .or. sw<=0.0_dp) return
        if (.not.all(ieee_is_finite(gram)) .or. .not.all(ieee_is_finite(rhs))) return
        if (.not.all(ieee_is_finite(wx)) .or. .not.ieee_is_finite(sy2)) return
        call solve_spd(gram,rhs,beta,ainv,solved,params_only=res%params_only)
        if (.not.solved) return
        first_valid=0
        do j=lo,hi
            if (observed(j)) then
                first_valid=j
                exit
            end if
        end do
        if (first_valid==0) return
        iconst=0
        do j=1,k
            const_value=x(first_valid,j)
            if (const_value==0.0_dp) cycle
            candidate=gram(j,j)-2.0_dp*const_value*wx(j)+const_value**2*sw
            if (abs(candidate)>256.0_dp*epsilon(1.0_dp) * &
                max(1.0_dp,abs(gram(j,j)),abs(const_value**2*sw))) cycle
            isconst=.true.
            do l=lo,hi
                if (.not.observed(l)) cycle
                if (x(l,j)/=const_value) then
                    isconst=.false.
                    exit
                end if
            end do
            if (isconst) then
                iconst=j
                exit
            end if
        end do
        nmodel=k-merge(1,0,iconst>0)
        dfr=num-k
        if (dfr<=0) return
        if (res%params_only) then
            res%valid_window(hi)=.true.
            res%nobs(hi)=num
            res%df_model(hi)=nmodel
            res%df_resid(hi)=dfr
            res%params(hi,:)=beta
            successful=.true.
            return
        end if
        mu=sy/sw
        rss=0.0_dp
        centered_tss=0.0_dp
        tss=0.0_dp
        meat=0.0_dp
        do j=lo,hi
            if (.not.observed(j)) cycle
            w=1.0_dp
            if (present(weights)) w=weights(j)
            xrow=x(j,:)
            err=y(j)-dot_product(xrow,beta)
            rss=rss+w*err*err
            centered_tss=centered_tss+w*(y(j)-mu)**2
            tss=tss+w*y(j)*y(j)
            if (res%cov_type=='nonrobust') cycle
            fac=1.0_dp
            if (res%cov_type=='HC1') fac=real(num,dp)/real(dfr,dp)
            if (res%cov_type=='HC2' .or. res%cov_type=='HC3') then
                cx=matmul(ainv,xrow)
                h=w*dot_product(xrow,cx)
                if (.not.ieee_is_finite(h)) return
                if (1.0_dp-h<=16.0_dp*epsilon(1.0_dp)) return
                fac=1.0_dp/(1.0_dp-h)
                if (res%cov_type=='HC3') fac=fac*fac
            end if
            fac=fac*(w*err)**2
            do l=1,k
                meat(:,l)=meat(:,l)+fac*xrow*xrow(l)
            end do
        end do
        if (iconst>0) tss=centered_tss
        if (rss<0.0_dp .or. .not.ieee_is_finite(rss)) return
        scale=rss/real(dfr,dp)
        cov=scale*ainv
        if (res%cov_type/='nonrobust') cov=matmul(ainv,matmul(meat,ainv))
        cov=0.5_dp*(cov+transpose(cov))
        if (.not.all(ieee_is_finite(cov))) return
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        tval=nan
        pval=nan
        do j=1,k
            bse(j)=sqrt(max(0.0_dp,cov(j,j)))
            if (bse(j)>0.0_dp) then
                tval(j)=beta(j)/bse(j)
                if (res%use_t) then
                    pval(j)=min(1.0_dp,2.0_dp*t_sf(abs(tval(j)),real(dfr,dp)))
                else
                    pval(j)=erfc(abs(tval(j))/sqrt(2.0_dp))
                end if
            end if
        end do
        rsq=nan
        rsq_adj=nan
        if (tss>0.0_dp) then
            rsq=1.0_dp-rss/tss
            if (iconst>0) then
                rsq_adj=1.0_dp-(1.0_dp-rsq)*real(num-1,dp)/real(dfr,dp)
            else
                rsq_adj=1.0_dp-(1.0_dp-rsq)*real(num,dp)/real(dfr,dp)
            end if
        end if
        fval=nan
        fpval=nan
        if (nmodel>0) then
            if (res%cov_type=='nonrobust') then
                if (scale>0.0_dp) fval=max(0.0_dp,(tss-rss)/(real(nmodel,dp)*scale))
            else
                m=0
                do j=1,k
                    if (j==iconst) cycle
                    m=m+1
                    slopes(m)=beta(j)
                end do
                m=0
                do j=1,k
                    if (j==iconst) cycle
                    m=m+1
                    idx=0
                    do l=1,k
                        if (l==iconst) cycle
                        idx=idx+1
                        subcov(m,idx)=cov(j,l)
                    end do
                end do
                call solve_spd(subcov(:nmodel,:nmodel),slopes(:nmodel), &
                               cx(:nmodel),subinv(:nmodel,:nmodel),solved)
                if (.not.solved) return
                fval=max(0.0_dp,dot_product(slopes(:nmodel),cx(:nmodel))/real(nmodel,dp))
            end if
            if (ieee_is_finite(fval)) then
                q=real(dfr,dp)/(real(dfr,dp)+real(nmodel,dp)*fval)
                fpval=betainc(0.5_dp*real(dfr,dp),0.5_dp*real(nmodel,dp),q)
            end if
        end if
        llf=nan
        if (rss>0.0_dp) then
            loglike_constant=log(2.0_dp*acos(-1.0_dp))+1.0_dp
            llf=-0.5_dp*real(num,dp)*(loglike_constant+log(rss/real(num,dp)))
            if (present(weights)) llf=llf+0.5_dp*sumlogw
        end if
        res%valid_window(hi)=.true.
        res%nobs(hi)=num
        res%df_model(hi)=nmodel
        res%df_resid(hi)=dfr
        res%params(hi,:)=beta
        res%bse(hi,:)=bse
        res%tvalues(hi,:)=tval
        res%pvalues(hi,:)=pval
        res%cov_params(hi,:,:)=cov
        res%ssr(hi)=rss
        res%scale(hi)=scale
        res%rsquared(hi)=rsq
        res%rsquared_adj(hi)=rsq_adj
        res%fvalue(hi)=fval
        res%f_pvalue(hi)=fpval
        res%llf(hi)=llf
        if (ieee_is_finite(llf)) then
            res%aic(hi)=-2.0_dp*llf+2.0_dp*real(k,dp)
            res%bic(hi)=-2.0_dp*llf+log(real(num,dp))*real(k,dp)
        end if
        successful=.true.
    end subroutine fit_incremental_endpoint

    subroutine solve_spd(a,b,solution,ainv,ok,params_only)
        !! Small dense SPD Cholesky solve; fail safely on ill conditioning.
        real(dp), intent(in) :: a(:,:)                !! symmetric normal matrix
        real(dp), intent(in) :: b(:)                  !! right-hand side
        real(dp), intent(out) :: solution(:)         !! solution
        real(dp), intent(out) :: ainv(:,:)            !! inverse, unused if params_only
        logical, intent(out) :: ok                    !! true when stable
        logical, intent(in), optional :: params_only  !! skip inverse computation
        real(dp) :: L(size(b),size(b)), ytmp(size(b)),col(size(b))
        real(dp) :: md, v
        integer :: n,i,j,z
        logical :: no_inverse
        n=size(b)
        ok=.false.
        ainv=0.0_dp
        solution=0.0_dp
        if (n==0) return
        md=maxval(abs([(a(i,i),i=1,n)]))
        if (.not.ieee_is_finite(md) .or. md<=0.0_dp) return
        L=0.0_dp
        do j=1,n
            do i=j,n
                v=a(i,j)-dot_product(L(i,1:j-1),L(j,1:j-1))
                if (.not.ieee_is_finite(v)) return
                if (i==j) then
                    if (v<=1.0e-12_dp*md) return
                    L(j,j)=sqrt(v)
                else
                    L(i,j)=v/L(j,j)
                end if
            end do
        end do
        do i=1,n
            ytmp(i)=(b(i)-dot_product(L(i,1:i-1),ytmp(1:i-1)))/L(i,i)
        end do
        do i=n,1,-1
            solution(i)=(ytmp(i)-dot_product(L(i+1:n,i),solution(i+1:n)))/L(i,i)
        end do
        if (.not.all(ieee_is_finite(solution))) return
        no_inverse=.false.
        if (present(params_only)) no_inverse=params_only
        if (.not.no_inverse) then
            do z=1,n
                ytmp=0.0_dp
                do i=1,n
                    v=0.0_dp
                    if (i==z) v=1.0_dp
                    ytmp(i)=(v-dot_product(L(i,1:i-1),ytmp(1:i-1)))/L(i,i)
                end do
                col=0.0_dp
                do i=n,1,-1
                    col(i)=(ytmp(i)-dot_product(L(i+1:n,i),col(i+1:n)))/L(i,i)
                end do
                ainv(:,z)=col
            end do
            ainv=0.5_dp*(ainv+transpose(ainv))
            if (.not.all(ieee_is_finite(ainv))) return
        end if
        ok=.true.
    end subroutine solve_spd

    function rolling_conf_int(self, alpha) result(interval)
        !! Wald confidence intervals, shape (n, 2, k): lower/upper on axis 2.
        class(rolling_results), intent(in) :: self !! rolling fit result
        real(dp), intent(in), optional :: alpha      !! two-sided tail probability (default .05)
        real(dp), allocatable :: interval(:,:,:)     !! (n,2,k), NaN for unavailable windows
        real(dp) :: a, crit, nan
        integer :: n,k,i
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.allocated(self%params)) then
            allocate(interval(0,2,0))
            return
        end if
        n=size(self%params,1)
        k=size(self%params,2)
        allocate(interval(n,2,k))
        interval=nan
        if (self%params_only) return
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (.not.ieee_is_finite(a)) return
        if (a<=0.0_dp .or. a>=1.0_dp) return
        do i=1,n
            if (.not.self%valid_window(i)) cycle
            if (self%use_t) then
                if (self%df_resid(i)<=0) cycle
                crit=t_ppf(1.0_dp-0.5_dp*a,real(self%df_resid(i),dp))
            else
                crit=normal_ppf(1.0_dp-0.5_dp*a)
            end if
            interval(i,1,:)=self%params(i,:)-crit*self%bse(i,:)
            interval(i,2,:)=self%params(i,:)+crit*self%bse(i,:)
        end do
    end function rolling_conf_int
end module statsmodels_rolling
