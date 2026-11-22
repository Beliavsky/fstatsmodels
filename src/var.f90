! SPDX-License-Identifier: MIT
! Multivariate vector autoregressions (VAR) in the spirit of statsmodels.tsa.vector_ar.
!
! Observations: y(time, variable), regression parameters: (regressor, response),
! AR matrices: (response, predictor, lag). All public indices are one-based.
module statsmodels_var
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, ols
    use scifort_incomplete_beta, only : betainc
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_normal, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)

    public :: var_fit, var_select_order, var_results, var_order_results, granger_causality_results

    type :: granger_causality_results
        !! Linear exclusion F or Wald chi-square test (system covariance).
        real(dp) :: statistic = 0.0_dp      !! test statistic
        real(dp) :: pvalue = 1.0_dp         !! upper tail probability
        integer :: df_num = 0              !! number of tested restrictions
        integer :: df_denom = 0            !! number of system residual degrees of freedom (F test)
        integer :: status = 1              !! zero on success
        character(len=12) :: distribution = '' !! F or chi2
        character(len=160) :: message = 'Not tested'
    end type granger_causality_results

    type :: var_results
        !! Gaussian VAR(p) fitted equation-by-equation using OLS.
        real(dp), allocatable :: params(:,:)            !! (deterministics + k*p, k responses)
        real(dp), allocatable :: coefs(:,:,:)           !! AR coefficients (response, predictor, lag)
        real(dp), allocatable :: intercept(:)          !! constant coefficients (k), zero if absent
        real(dp), allocatable :: sigma_u(:,:)          !! unbiased residual covariance (k,k)
        real(dp), allocatable :: sigma_u_mle(:,:)      !! ML residual covariance (k,k)
        real(dp), allocatable :: resid(:,:)            !! residuals (nobs,k)
        real(dp), allocatable :: fittedvalues(:,:)     !! predicted in-sample means (nobs,k)
        real(dp), allocatable :: endog(:,:)            !! full original sample (n_total,k)
        real(dp), allocatable :: design(:,:)           !! OLS design matrix (nobs,k_reg)
        real(dp), allocatable :: normalized_cov_params(:,:) !! inverse X'X (k_reg,k_reg)
        real(dp) :: llf = 0.0_dp                       !! Gaussian maximized log-likelihood
        real(dp) :: aic = 0.0_dp                       !! per-observation Lütkepohl AIC
        real(dp) :: bic = 0.0_dp                       !! per-observation Lütkepohl BIC
        real(dp) :: hqic = 0.0_dp                      !! per-observation Hannan-Quinn IC
        real(dp) :: fpe = 0.0_dp                       !! multivariate final prediction error
        integer :: k_ar = 0                           !! AR order
        integer :: neqs = 0                           !! number of equations
        integer :: k_trend = 0                        !! number of deterministic regressors
        integer :: nobs = 0                           !! regression rows after hold_back
        integer :: n_total = 0                        !! total observations
        integer :: df_resid = 0                       !! regression residual degrees of freedom
        integer :: status = 1                         !! zero if fitted
        character(len=3) :: trend = 'c'                !! n, c, ct or ctt
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: forecast => var_forecast
        procedure :: forecast_cov => var_forecast_cov
        procedure :: forecast_interval => var_forecast_interval
        procedure :: irf => var_irf
        procedure :: fevd => var_fevd
        procedure :: granger_causality => var_granger_causality
    end type var_results

    type :: var_order_results
        !! Fit each candidate on the SAME observations for IC comparison.
        type(var_results) :: fit                   !! refitted selected order, on all available data
        real(dp), allocatable :: aic(:)             !! candidate scores, indexed by lag 0:maxlags
        real(dp), allocatable :: bic(:)             !! candidate scores, indexed by lag 0:maxlags
        real(dp), allocatable :: hqic(:)            !! candidate scores, indexed by lag 0:maxlags
        real(dp), allocatable :: fpe(:)             !! candidate scores, indexed by lag 0:maxlags
        integer :: selected_lag = -1                !! lag selected by requested criterion
        integer :: attempted = 0                    !! number of candidate models attempted
        integer :: successful = 0                   !! number of models fitted
        integer :: status = 1                       !! zero when an order was selected
        real(dp) :: criterion_value = 0.0_dp        !! selection score on common sample
        character(len=160) :: message = 'Not selected'
    end type var_order_results

contains

    function var_fit(y, lags, trend, hold_back) result(fit)
        !! Estimate VAR(lags) by equation-wise least squares; default includes a constant.
        real(dp), intent(in) :: y(:,:)             !! observed system (n_time,n_variables)
        integer, intent(in) :: lags               !! number of past observation vectors, >=0
        character(len=*), intent(in), optional :: trend !! 'c' default; also 'n','ct','ctt'
        integer, intent(in), optional :: hold_back !! common sample start, >= lags (default lags)
        type(var_results) :: fit                  !! fitted VAR parameters, covariance and IC
        type(regression_results) :: reg
        real(dp), allocatable :: z(:,:), response(:,:), sse(:,:), chol(:,:)
        real(dp) :: logdet, ld
        integer :: n, k, kdet, kreg, drop, m, lag, i, j, r
        character(len=3) :: trend_code
        logical :: success

        n=size(y,1)
        k=size(y,2)
        fit%n_total=n
        fit%neqs=k
        fit%k_ar=lags
        fit%message='Invalid VAR input'
        if (k<1 .or. n<3 .or. lags<0) then
            fit%message='Need n>=3, one or more series, and nonnegative lags'
            return
        end if
        if (.not.all(ieee_is_finite(y))) then
            fit%message='VAR observations must be finite'
            return
        end if
        trend_code='c'
        if (present(trend)) trend_code=trim(trend)
        select case (trim(trend_code))
        case('n')
            kdet=0
        case('c')
            kdet=1
        case('ct')
            kdet=2
        case('ctt')
            kdet=3
        case default
            fit%message='trend must be n, c, ct, or ctt'
            return
        end select
        fit%trend=trend_code
        fit%k_trend=kdet
        drop=lags
        if (present(hold_back)) drop=hold_back
        if (drop<lags .or. drop>=n) then
            fit%message='hold_back must satisfy lags <= hold_back < nobs'
            return
        end if
        kreg=kdet+k*lags
        m=n-drop
        if (kreg<1 .or. m<=kreg) then
            fit%message='Insufficient observations for full rank VAR regression'
            return
        end if
        allocate(z(m,kreg),response(m,k),fit%params(kreg,k), &
                 fit%resid(m,k),fit%fittedvalues(m,k), &
                 fit%normalized_cov_params(kreg,kreg))
        z=0.0_dp
        do i=1,m
            r=drop+i
            if (kdet>=1) z(i,1)=1.0_dp
            if (kdet>=2) z(i,2)=real(r,dp)
            if (kdet>=3) z(i,3)=real(r,dp)*real(r,dp)
            do lag=1,lags
                z(i,kdet+(lag-1)*k+1:kdet+lag*k)=y(r-lag,:)
            end do
            response(i,:)=y(r,:)
        end do
        do j=1,k
            reg=ols(response(:,j),z)
            if (reg%status/=0) then
                fit%message='VAR OLS fit failed: '//trim(reg%message)
                return
            end if
            if (reg%rank/=kreg) then
                fit%message='VAR design is rank deficient'
                return
            end if
            fit%params(:,j)=reg%params
            fit%resid(:,j)=reg%resid
            fit%fittedvalues(:,j)=reg%fittedvalues
            if (j==1) fit%normalized_cov_params=reg%normalized_cov_params
        end do
        fit%df_resid=m-kreg
        fit%nobs=m
        fit%design=z
        fit%endog=y
        allocate(fit%intercept(k),fit%coefs(k,k,lags))
        fit%intercept=0.0_dp
        if (kdet>=1) fit%intercept=fit%params(1,:)
        do lag=1,lags
            do j=1,k
                fit%coefs(j,:,lag)=fit%params(kdet+(lag-1)*k+1:kdet+lag*k,j)
            end do
        end do
        sse=matmul(transpose(fit%resid),fit%resid)
        fit%sigma_u=sse/real(fit%df_resid,dp)
        fit%sigma_u_mle=sse/real(m,dp)
        call cholesky_lower(fit%sigma_u_mle,chol,success,logdet)
        if (.not.success) then
            fit%message='Residual covariance must be positive definite'
            return
        end if
        ld=logdet
        fit%llf=-0.5_dp*real(m,dp)*(real(k,dp)*(1.0_dp+log(2.0_dp*pi))+ld)
        fit%aic=ld+2.0_dp*real(kreg*k,dp)/real(m,dp)
        fit%bic=ld+log(real(m,dp))*real(kreg*k,dp)/real(m,dp)
        fit%hqic=ld+2.0_dp*log(log(real(m,dp)))*real(kreg*k,dp)/real(m,dp)
        fit%fpe=((real(m+kreg,dp)/real(fit%df_resid,dp))**k)*exp(ld)
        fit%status=0
        fit%message='OK'
    end function var_fit

    function var_select_order(y, maxlags, ic, trend) result(choice)
        !! Select lag using common sample y(maxlags+1:n,:); refit winning order on full sample.
        real(dp), intent(in) :: y(:,:)              !! observations, (time,k)
        integer, intent(in) :: maxlags             !! maximum candidate order
        character(len=*), intent(in), optional :: ic    !! aic(default), bic, hqic, fpe
        character(len=*), intent(in), optional :: trend !! n, c, ct, ctt
        type(var_order_results) :: choice           !! selection result and refit
        type(var_results) :: candidate
        real(dp) :: best, current
        integer :: p, pmin, k, n, nkdet
        character(len=4) :: criterion
        character(len=3) :: tr

        n=size(y,1)
        k=size(y,2)
        tr='c'
        if (present(trend)) tr=trim(trend)
        criterion='aic'
        if (present(ic)) criterion=trim(ic)
        select case(trim(criterion))
        case('aic','bic','hqic','fpe')
        case default
            choice%message='ic must be aic, bic, hqic, or fpe'
            return
        end select
        select case(trim(tr))
        case('n')
            nkdet=0
            pmin=1
        case('c')
            nkdet=1
            pmin=0
        case('ct')
            nkdet=2
            pmin=0
        case('ctt')
            nkdet=3
            pmin=0
        case default
            choice%message='trend must be n, c, ct, or ctt'
            return
        end select
        if (maxlags<pmin .or. k<1 .or. n-maxlags<=k*maxlags+nkdet) then
            choice%message='maxlags cannot be estimated on the common sample'
            return
        end if
        allocate(choice%aic(0:maxlags),choice%bic(0:maxlags), &
                 choice%hqic(0:maxlags),choice%fpe(0:maxlags))
        choice%aic=huge(1.0_dp)
        choice%bic=huge(1.0_dp)
        choice%hqic=huge(1.0_dp)
        choice%fpe=huge(1.0_dp)
        best=huge(1.0_dp)
        current=huge(1.0_dp)
        do p=pmin,maxlags
            choice%attempted=choice%attempted+1
            candidate=var_fit(y,p,trend=tr,hold_back=maxlags)
            if (candidate%status/=0) cycle
            choice%successful=choice%successful+1
            choice%aic(p)=candidate%aic
            choice%bic(p)=candidate%bic
            choice%hqic(p)=candidate%hqic
            choice%fpe(p)=candidate%fpe
            select case(trim(criterion))
            case('aic')
                current=candidate%aic
            case('bic')
                current=candidate%bic
            case('hqic')
                current=candidate%hqic
            case('fpe')
                current=candidate%fpe
            end select
            if (current<best) then
                best=current
                choice%selected_lag=p
                choice%criterion_value=current
            end if
        end do
        if (choice%selected_lag<0) then
            choice%message='No candidate VAR model converged'
            return
        end if
        choice%fit=var_fit(y,choice%selected_lag,trend=tr)
        if (choice%fit%status/=0) then
            choice%message='Chosen VAR failed full-sample refit'
            return
        end if
        choice%message='OK'
        choice%status=0
    end function var_select_order

    function var_forecast(self, steps, history) result(pred)
        !! Conditional mean forecast. For trend ct/ctt, time advances from original sample end.
        class(var_results), intent(in) :: self     !! estimated VAR
        integer, intent(in) :: steps              !! forecast horizons, >=0
        real(dp), intent(in), optional :: history(:,:) !! most recent y, (>=p,k); default training data
        real(dp), allocatable :: pred(:,:)         !! shape (steps,k)
        real(dp), allocatable :: recent(:,:), val(:)
        integer :: h, j, k, p, t, index
        if (self%status/=0 .or. steps<0) then
            allocate(pred(0,0))
            return
        end if
        k=self%neqs
        p=self%k_ar
        if (present(history)) then
            if (size(history,1)<p .or. size(history,2)/=k) then
                allocate(pred(0,0))
                return
            end if
            if (.not.all(ieee_is_finite(history))) then
                allocate(pred(0,0))
                return
            end if
            allocate(recent(size(history,1),k))
            recent=history
        else
            allocate(recent(size(self%endog,1),k))
            recent=self%endog
        end if
        allocate(pred(steps,k),val(k))
        do h=1,steps
            t=self%n_total+h
            val=0.0_dp
            if (self%k_trend>=1) val=val+self%params(1,:)
            if (self%k_trend>=2) val=val+real(t,dp)*self%params(2,:)
            if (self%k_trend>=3) val=val+real(t,dp)**2*self%params(3,:)
            do j=1,p
                index=size(recent,1)+h-j
                if (index<=size(recent,1)) then
                    val=val+matmul(self%coefs(:,:,j),recent(index,:))
                else
                    val=val+matmul(self%coefs(:,:,j),pred(index-size(recent,1),:))
                end if
            end do
            pred(h,:)=val
        end do
    end function var_forecast

    function var_irf(self, periods, orth) result(phi)
        !! IRF including impact horizon 0; phi(:,:,1) is impact, phi(:,:,h+1) horizon h.
        class(var_results), intent(in) :: self     !! fitted VAR
        integer, intent(in) :: periods            !! maximum IRF horizon, >=0
        logical, intent(in), optional :: orth      !! Cholesky-orthogonalize using unbiased Sigma_u
        real(dp), allocatable :: phi(:,:,:)         !! (response, shock, horizons 0:periods as 1:periods+1)
        real(dp), allocatable :: unorth(:,:,:), chol(:,:)
        integer :: k,p,h,j,i
        logical :: do_orth, success
        if (self%status/=0 .or. periods<0) then
            allocate(phi(0,0,0))
            return
        end if
        k=self%neqs
        p=self%k_ar
        allocate(unorth(k,k,periods+1),phi(k,k,periods+1))
        unorth=0.0_dp
        do i=1,k
            unorth(i,i,1)=1.0_dp
        end do
        do h=1,periods
            do j=1,min(p,h)
                unorth(:,:,h+1)=unorth(:,:,h+1) + &
                      matmul(self%coefs(:,:,j),unorth(:,:,h-j+1))
            end do
        end do
        do_orth=.false.
        if (present(orth)) do_orth=orth
        if (.not.do_orth) then
            phi=unorth
            return
        end if
        call cholesky_lower(self%sigma_u,chol,success)
        if (.not.success) then
            phi=0.0_dp
            return
        end if
        do h=1,periods+1
            phi(:,:,h)=matmul(unorth(:,:,h),chol)
        end do
    end function var_irf

    function var_forecast_cov(self, steps) result(cov)
        !! Forecast error covariance at horizons 1..steps; fixed-parameter covariance only.
        class(var_results), intent(in) :: self     !! estimated VAR
        integer, intent(in) :: steps              !! maximum forecast horizon
        real(dp), allocatable :: cov(:,:,:)        !! (variable,variable,horizon), using unbiased Sigma_u
        real(dp), allocatable :: phi(:,:,:)
        integer :: k,h
        if (self%status/=0 .or. steps<0) then
            allocate(cov(0,0,0))
            return
        end if
        k=self%neqs
        allocate(cov(k,k,steps))
        phi=self%irf(max(0,steps-1))
        cov=0.0_dp
        do h=1,steps
            if (h>1) cov(:,:,h)=cov(:,:,h-1)
            cov(:,:,h)=cov(:,:,h)+matmul(phi(:,:,h), &
                            matmul(self%sigma_u,transpose(phi(:,:,h))))
        end do
    end function var_forecast_cov

    function var_forecast_interval(self, steps, alpha) result(bounds)
        !! Pointwise marginal Gaussian prediction intervals; no parameter uncertainty.
        class(var_results), intent(in) :: self    !! estimated VAR
        integer, intent(in) :: steps             !! horizons
        real(dp), intent(in), optional :: alpha  !! two-sided tail area, default 0.05
        real(dp), allocatable :: bounds(:,:,:)    !! shape (steps,k,2); (:,:,1) lower, (:,:,2) upper
        real(dp), allocatable :: pred(:,:), cov(:,:,:)
        real(dp) :: tail, critical, se
        integer :: h,j
        if (self%status/=0 .or. steps<0) then
            allocate(bounds(0,0,0))
            return
        end if
        tail=0.05_dp
        if (present(alpha)) tail=alpha
        if (tail<=0.0_dp .or. tail>=1.0_dp) then
            allocate(bounds(0,0,0))
            return
        end if
        critical=normal_ppf(1.0_dp-tail/2.0_dp)
        pred=self%forecast(steps)
        cov=self%forecast_cov(steps)
        allocate(bounds(steps,self%neqs,2))
        do h=1,steps
            do j=1,self%neqs
                se=sqrt(max(0.0_dp,cov(j,j,h)))
                bounds(h,j,1)=pred(h,j)-critical*se
                bounds(h,j,2)=pred(h,j)+critical*se
            end do
        end do
    end function var_forecast_interval

    function var_fevd(self, periods) result(shares)
        !! Cholesky-ordered FEVD, matching statsmodels' response/horizon/shock ordering.
        class(var_results), intent(in) :: self    !! estimated VAR
        integer, intent(in) :: periods           !! horizons 1..periods
        real(dp), allocatable :: shares(:,:,:)    !! (response,horizon,shock), each row sums to one
        real(dp), allocatable :: orth_phi(:,:,:), accum(:,:)
        real(dp) :: denom
        integer :: k,h,i
        if (self%status/=0 .or. periods<0) then
            allocate(shares(0,0,0))
            return
        end if
        k=self%neqs
        allocate(shares(k,periods,k),accum(k,k))
        orth_phi=self%irf(max(periods-1,0),orth=.true.)
        accum=0.0_dp
        do h=1,periods
            accum=accum+orth_phi(:,:,h)**2
            do i=1,k
                denom=sum(accum(i,:))
                if (denom>0.0_dp) then
                    shares(i,h,:)=accum(i,:)/denom
                else
                    shares(i,h,:)=0.0_dp
                end if
            end do
        end do
    end function var_fevd

    function var_granger_causality(self, caused, causing, kind) result(test)
        !! Test all lags of causing variables in caused equations jointly.
        class(var_results), intent(in) :: self   !! fitted VAR
        integer, intent(in) :: caused(:)         !! 1-based response variables tested
        integer, intent(in) :: causing(:)        !! 1-based excluded predictor variables
        character(len=*), intent(in), optional :: kind !! f (default) or wald
        type(granger_causality_results) :: test
        real(dp), allocatable :: v(:), w(:,:), z(:), chol(:,:)
        integer, allocatable :: ii(:), rr(:)
        real(dp) :: wald, fval
        integer :: n_restr, e, cidx, lag, row, s, m, k, nreg
        logical :: success
        character(len=12) :: typ
        if (self%status/=0) then
            test%message='VAR must be successfully fitted'
            return
        end if
        typ='f'
        if (present(kind)) typ=trim(kind)
        if (typ/='f' .and. typ/='wald') then
            test%message='kind must be f or wald'
            return
        end if
        k=self%neqs
        if (self%k_ar<1 .or. size(caused)<1 .or. size(causing)<1) then
            test%message='Need at least one lag and nonempty caused and causing lists'
            return
        end if
        if (any(caused<1) .or. any(caused>k) .or. &
            any(causing<1) .or. any(causing>k)) then
            test%message='Variable indices must be between 1 and neqs'
            return
        end if
        do e=1,size(caused)
            if (count(caused==caused(e))>1) then
                test%message='Duplicate caused variable index'
                return
            end if
        end do
        do e=1,size(causing)
            if (count(causing==causing(e))>1) then
                test%message='Duplicate causing variable index'
                return
            end if
        end do
        n_restr=size(caused)*size(causing)*self%k_ar
        nreg=size(self%params,1)
        allocate(v(n_restr),w(n_restr,n_restr),z(n_restr), &
                 ii(n_restr),rr(n_restr))
        row=0
        do lag=1,self%k_ar
            do cidx=1,size(causing)
                do e=1,size(caused)
                    row=row+1
                    ii(row)=caused(e)
                    rr(row)=self%k_trend+(lag-1)*k+causing(cidx)
                    v(row)=self%params(rr(row),ii(row))
                end do
            end do
        end do
        do s=1,n_restr
            do m=1,n_restr
                w(s,m)=self%sigma_u(ii(s),ii(m))* &
                        self%normalized_cov_params(rr(s),rr(m))
            end do
        end do
        call cholesky_lower(w,chol,success)
        if (.not.success) then
            test%message='Restriction covariance is not positive definite'
            return
        end if
        call cholesky_solve(chol,v,z)
        wald=max(0.0_dp,dot_product(v,z))
        test%df_num=n_restr
        test%df_denom=self%neqs*self%df_resid
        test%distribution=typ
        if (typ=='wald') then
            test%statistic=wald
            test%pvalue=gammaincc(real(n_restr,dp)/2.0_dp,wald/2.0_dp)
        else
            fval=wald/real(n_restr,dp)
            test%statistic=fval
            test%pvalue=betainc(0.5_dp*real(test%df_denom,dp), &
                0.5_dp*real(n_restr,dp), &
                real(test%df_denom,dp)/ &
                (real(test%df_denom,dp)+real(n_restr,dp)*fval))
        end if
        test%status=0
        test%message='OK'
    end function var_granger_causality

    subroutine cholesky_lower(a, l, ok, logdet)
        !! Lower Cholesky factor of a symmetric positive definite matrix.
        real(dp), intent(in) :: a(:,:)              !! symmetric matrix (n,n)
        real(dp), allocatable, intent(out) :: l(:,:) !! lower factor L with A=L*L'
        logical, intent(out) :: ok                   !! successful factorization
        real(dp), intent(out), optional :: logdet    !! log determinant of input SPD matrix
        real(dp) :: value, diag_scale
        integer :: i,j,n
        n=size(a,1)
        ok=.false.
        if (present(logdet)) logdet=0.0_dp
        if (n<1 .or. size(a,2)/=n) return
        allocate(l(n,n))
        l=0.0_dp
        diag_scale=maxval(abs(a))
        if (diag_scale<=0.0_dp) return
        do i=1,n
            do j=1,i
                value=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i==j) then
                    if (value<=max(tiny(1.0_dp),epsilon(1.0_dp)*diag_scale*1.0e-4_dp)) return
                    l(i,j)=sqrt(value)
                    if (present(logdet)) logdet=logdet+2.0_dp*log(l(i,j))
                else
                    l(i,j)=value/l(j,j)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky_lower

    subroutine cholesky_solve(l, b, x)
        !! Solve LL'x=b using triangular substitution.
        real(dp), intent(in) :: l(:,:)              !! lower Cholesky factor (n,n)
        real(dp), intent(in) :: b(:)                !! right-hand vector (n)
        real(dp), intent(out) :: x(:)               !! solution vector (n)
        real(dp) :: yy(size(b))
        integer :: i,n
        n=size(b)
        do i=1,n
            yy(i)=(b(i)-dot_product(l(i,1:i-1),yy(1:i-1)))/l(i,i)
        end do
        do i=n,1,-1
            x(i)=(yy(i)-dot_product(l(i+1:n,i),x(i+1:n)))/l(i,i)
        end do
    end subroutine cholesky_solve

end module statsmodels_var
