! SPDX-License-Identifier: MIT
! ARMAX feasible GLS by iteration between ARMA error estimation and GLS.
! Algorithm follows statsmodels.tsa.arima.estimators.gls.gls (stationary,
! nonseasonal specialization).  Independent Fortran implementation.
! The reference Python code whitens with the innovations algorithm;
! this version uses the equivalent finite-sample Toeplitz ARMA covariance.
module statsmodels_armax_gls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, regression_results, add_constant
    use statsmodels_gls, only : gls_fit, gls_results
    use statsmodels_ar_moment_estimators, only : yule_walker_ar_fit, ar_moment_results
    use statsmodels_burg_ar, only : burg_ar_fit, burg_ar_results
    use statsmodels_hannan_rissanen, only : hannan_rissanen, hannan_rissanen_results
    use statsmodels_innovations_estimator, only : innovations, innovations_estimation_results
    use statsmodels_innovations_mle, only : innovations_mle, innovations_mle_results
    use statsmodels_arma_process, only : arma_acovf
    implicit none
    private
    integer, parameter :: dp=real64
    public :: armax_gls_fit, armax_gls_results

    type :: armax_gls_results
        !! Iterated feasible GLS estimates for regression with stationary ARMA errors.
        type(gls_results) :: regression                   !! Final whitened regression
        real(dp), allocatable :: params(:)                 !! Mean-regression parameters (k)
        real(dp), allocatable :: ar(:)                     !! AR error coefficients (p)
        real(dp), allocatable :: ma(:)                     !! MA error coefficients (q)
        real(dp), allocatable :: fittedvalues(:)           !! Conditional regression mean (n)
        real(dp), allocatable :: resid(:)                  !! Untransformed regression errors (n)
        real(dp), allocatable :: params_history(:,:)       !! OLS then GLS iterations (k,0:n_iter)
        real(dp), allocatable :: ar_history(:,:)           !! Estimated AR parameters (p,1:n_iter)
        real(dp), allocatable :: ma_history(:,:)           !! Estimated MA parameters (q,1:n_iter)
        real(dp), allocatable :: sigma2_history(:)         !! Estimated ARMA innovation variance (1:n_iter)
        real(dp), allocatable :: changes(:,:)              !! Absolute coefficient changes (k,1:n_iter)
        real(dp) :: sigma2=0.0_dp                         !! Final ARMA innovation variance
        integer :: nobs=0                                !! Number of observations
        integer :: nvars=0                               !! Number of regression terms
        integer :: ar_order=0                            !! AR order p
        integer :: ma_order=0                            !! MA order q
        integer :: iterations=0                          !! Feasible GLS iterations performed
        integer :: status=1                              !! 0 success, 1 input, 2 ARMA, 3 GLS
        logical :: converged=.false.                     !! Whether the coefficient-change criterion passed
        logical :: inserted_intercept=.false.            !! Whether constant was prepended to X
        character(len=20) :: arma_estimator='innovations_mle' !! ARMA estimation method
        character(len=180) :: message='Not fitted'
    contains
        procedure :: predict => armax_gls_predict
    end type armax_gls_results
contains
    function armax_gls_fit(y,x,ar_order,ma_order,arma_estimator,n_iter,max_iter,tol,add_intercept,m) result(res)
        !! Estimate y=X*b + ARMA(p,q) disturbances via feasible GLS.
        !! Nonseasonal, undifferenced ARMA; X can have zero columns when adding intercept.
        real(dp), intent(in) :: y(:)                 !! Time-ordered response (n)
        real(dp), intent(in) :: x(:,:)               !! Exogenous design (n,k), excluding automatic constant
        integer, intent(in) :: ar_order             !! Error AR order (0 <= p <= 10)
        integer, intent(in) :: ma_order             !! Error MA order (0 <= q <= 10)
        character(len=*), optional, intent(in) :: arma_estimator !! innovations_mle, yule_walker, burg, innovations, hannan_rissanen
        integer, optional, intent(in) :: n_iter      !! Exact number of GLS steps (0 or more), overrides convergence
        integer, optional, intent(in) :: max_iter    !! Maximum GLS steps absent n_iter, default 50
        real(dp), optional, intent(in) :: tol       !! Relative maximum coefficient change for convergence, default 1e-8
        logical, optional, intent(in) :: add_intercept !! Append constant unless present (default true)
        integer, optional, intent(in) :: m           !! Innovations recursion level (only for innovations)
        type(armax_gls_results) :: res             !! Fitted coefficients and ARMA error estimates
        type(regression_results) :: initial
        type(gls_results) :: gls_result
        type(ar_moment_results) :: yw
        type(burg_ar_results) :: burg
        type(hannan_rissanen_results) :: hr
        type(innovations_estimation_results) :: inv
        type(innovations_mle_results) :: mle
        real(dp), allocatable :: design(:,:),beta(:),ar(:),ma(:),old(:),gamma(:),sigma(:,:),ar_poly(:),ma_poly(:)
        real(dp) :: variance, tolerance
        integer :: n,k,p,q,ns,it,i,j,info
        logical :: want_constant,fixed_steps
        character(len=20) :: method

        n=size(y);p=ar_order;q=ma_order
        res%nobs=n;res%ar_order=p;res%ma_order=q
        res%message='Require finite y(n), X(n,k), 0<=p,q<=10 and n>k+p+q+4'
        if (p<0.or.q<0.or.p>10.or.q>10.or.n<8.or.size(x,1)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        want_constant=.true.
        if (present(add_intercept)) want_constant=add_intercept
        if (want_constant) then
            design=add_constant(x)
        else
            design=x
        end if
        res%inserted_intercept=size(design,2)>size(x,2)
        k=size(design,2);res%nvars=k
        if (k<1.or.n<=k+p+q+4) return
        ns=50
        if (present(max_iter)) ns=max_iter
        fixed_steps=.false.
        if (present(n_iter)) then
            ns=n_iter
            fixed_steps=.true.
        end if
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        res%message='Require nonnegative iterations and finite positive tolerance'
        if (ns<0.or.ns>1000.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        method='innovations_mle'
        if (present(arma_estimator)) method=trim(arma_estimator)
        res%arma_estimator=method
        res%message='ARMA estimator incompatible with AR and MA orders'
        select case (trim(method))
        case ('yule_walker','burg')
            if (p<=0.or.q/=0) return
        case ('innovations')
            if (present(m)) then
                if (m<p+q.or.m>=n.or.m>1024) return
            end if
        case ('hannan_rissanen','innovations_mle')
            continue
        case default
            return
        end select
        if (present(m).and.method/='innovations') return
        initial=ols(y,design)
        if (initial%status/=0.or.initial%rank/=k) then
            res%status=3
            res%message='Initial OLS regression failed or has deficient rank'
            return
        end if
        beta=initial%params
        allocate(res%params_history(k,0:ns),res%ar_history(p,ns),res%ma_history(q,ns), &
            res%sigma2_history(ns),res%changes(k,ns))
        res%params_history(:,0)=beta
        res%ar_history=0.0_dp;res%ma_history=0.0_dp
        res%sigma2_history=0.0_dp;res%changes=0.0_dp
        allocate(ar(p),ma(q),ar_poly(p+1),ma_poly(q+1),sigma(n,n))
        ar=0.0_dp;ma=0.0_dp
        variance=initial%scale
        res%converged=.false.
        do it=1,ns
            old=beta
            select case (trim(method))
            case ('yule_walker')
                yw=yule_walker_ar_fit(y-matmul(design,beta),ar_order=p,demean=.false.)
                if (yw%status/=0) then
                    res%message='Yule-Walker AR estimation failed: '//trim(yw%message)
                    res%status=2
                    return
                end if
                ar=yw%ar;variance=yw%sigma2
            case ('burg')
                burg=burg_ar_fit(y-matmul(design,beta),ar_order=p,demean=.false.)
                if (burg%status/=0) then
                    res%message='Burg AR estimation failed: '//trim(burg%message)
                    res%status=2
                    return
                end if
                ar=burg%ar;variance=burg%sigma2
            case ('innovations')
                inv=innovations(y-matmul(design,beta),ma_order=q,demean=.false.,ar_order=p,m=m)
                if (inv%status/=0) then
                    res%message='ARMA innovations estimation failed: '//trim(inv%message)
                    res%status=2
                    return
                end if
                ar=inv%ar_coefficients(q);ma=inv%coefficients(q);variance=inv%sigma2(q+1)
            case ('hannan_rissanen')
                hr=hannan_rissanen(y-matmul(design,beta),ar_order=p,ma_order=q,demean=.false.)
                if (hr%status/=0) then
                    res%message='Hannan-Rissanen estimation failed: '//trim(hr%message)
                    res%status=2
                    return
                end if
                ar=hr%ar;ma=hr%ma;variance=hr%sigma2
            case ('innovations_mle')
                mle=innovations_mle(y-matmul(design,beta),ar_order=p,ma_order=q,demean=.false.)
                if (mle%status/=0) then
                    res%message='Innovations MLE ARMA estimation failed: '//trim(mle%message)
                    res%status=2
                    return
                end if
                ar=mle%ar;ma=mle%ma;variance=mle%sigma2
            end select
            if (.not.ieee_is_finite(variance).or.variance<=0.0_dp.or. &
                .not.all(ieee_is_finite(ar)).or..not.all(ieee_is_finite(ma))) then
                res%message='Invalid ARMA parameters or innovation variance'
                res%status=2
                return
            end if
            ar_poly=[1.0_dp,-ar];ma_poly=[1.0_dp,ma]
            gamma=arma_acovf(ar_poly,ma_poly,nobs=n,sigma2=1.0_dp,status=info)
            if (info/=0.or.size(gamma)/=n) then
                res%message='ARMA error model is not stationary / covariance unavailable'
                res%status=2
                return
            end if
            do j=1,n
                do i=1,n
                    sigma(i,j)=gamma(abs(i-j)+1)
                end do
            end do
            gls_result=gls_fit(y,design,sigma)
            if (gls_result%status/=0) then
                res%status=3
                res%message='ARMA-whitened GLS fit failed: '//trim(gls_result%message)
                return
            end if
            beta=gls_result%params
            res%params_history(:,it)=beta
            res%ar_history(:,it)=ar
            res%ma_history(:,it)=ma
            res%sigma2_history(it)=variance
            res%changes(:,it)=abs(beta-old)
            res%iterations=it
            if (.not.fixed_steps) then
                if (all(res%changes(:,it)<tolerance)) then
                    res%converged=.true.
                    exit
                end if
            end if
        end do
        res%params=beta;res%ar=ar;res%ma=ma;res%sigma2=variance
        res%fittedvalues=matmul(design,beta)
        res%resid=y-res%fittedvalues
        if (ns>0) then
            res%regression=gls_result
        else
            ! With zero GLS iterations, statsmodels returns its initial OLS.
            res%regression=gls_fit(y,design)
        end if
        if (fixed_steps.or.ns==0) res%converged=.false.
        res%status=0
        res%message='OK'
    end function armax_gls_fit

    function armax_gls_predict(self,x) result(pred)
        !! Mean prediction at new exogenous observations (not ARMA error forecasts).
        class(armax_gls_results), intent(in) :: self !! Successful fitted regression
        real(dp), intent(in) :: x(:,:)                !! Design rows with same columns as original X
        real(dp), allocatable :: pred(:)               !! Predicted conditional means (nnew)
        real(dp), allocatable :: design(:,:),with_constant(:,:)
        allocate(pred(0))
        if (self%status/=0.or..not.allocated(self%params)) return
        if (.not.all(ieee_is_finite(x))) return
        design=x
        if (self%inserted_intercept) then
            ! One-row X has all columns constant; add_constant would mistake
            ! such a column for an existing intercept.  Insert explicitly.
            allocate(with_constant(size(x,1),size(x,2)+1))
            with_constant(:,1)=1.0_dp
            with_constant(:,2:)=x
            design=with_constant
        end if
        if (size(design,2)/=size(self%params)) return
        pred=matmul(design,self%params)
    end function armax_gls_predict
end module statsmodels_armax_gls
