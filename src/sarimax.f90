! SPDX-License-Identifier: MIT
! Multiplicative seasonal SARIMA and regression with SARIMA errors.
! Exact stationary Gaussian likelihood after ordinary / seasonal differencing,
! and optional exact diffuse initial states for integrated seasonal models.
module statsmodels_sarimax
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_arima_mle, only : kalman_likelihood, schur_stable, inverse_from_cholesky
    use statsmodels_regression, only : ols, regression_results
    use scifort_linalg, only : cholesky_lower
    use scifort_normal, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: bad_objective=huge(1.0_dp)/1.0e8_dp
    public :: sarimax_mle, sarimax_results, sarimax_select_order, sarimax_order_selection_results

    type :: sarimax_results
        !! Seasonal Gaussian SARIMAX fit with differenced or diffuse initialization.
        integer :: order(3)=0            !! (p,d,q)
        integer :: seasonal_order(4)=0   !! (P,D,Q,s)
        integer :: nobs=0                !! number of original observations
        integer :: n_eff=0               !! number after ordinary and seasonal differencing
        integer :: iterations=0          !! BFGS steps
        integer :: status=1              !! 0 success, else error
        integer :: n_exog=0              !! number of external regressors
        logical :: include_intercept=.false. !! mean in residual differenced ARMA process
        logical :: inference_available=.false. !! observed information invertible and positive definite
        logical :: diffuse_initialized=.false.  !! true: seasonal exact diffuse likelihood
        real(dp) :: llf=0.0_dp           !! Gaussian log likelihood with chosen initialization
        real(dp) :: sigma2=0.0_dp        !! profiled shock variance
        real(dp) :: aic=0.0_dp           !! Gaussian AIC including variance
        real(dp) :: bic=0.0_dp           !! Gaussian BIC including variance
        real(dp) :: mean=0.0_dp          !! residual differenced-process mean
        real(dp), allocatable :: params(:)         !! [mean], exog, ar, ma, seasonal_ar, seasonal_ma
        real(dp), allocatable :: bse(:)            !! observed-profile-Hessian standard errors
        real(dp), allocatable :: cov_params(:,:)   !! covariance of params (excludes sigma2)
        real(dp), allocatable :: exog_params(:)    !! regression coefficients for X
        real(dp), allocatable :: ar(:)             !! ordinary AR coefficients
        real(dp), allocatable :: ma(:)             !! ordinary MA coefficients
        real(dp), allocatable :: seasonal_ar(:)    !! seasonal AR coefficients
        real(dp), allocatable :: seasonal_ma(:)    !! seasonal MA coefficients
        real(dp), allocatable :: resid(:)          !! one-step errors on differenced residuals
        real(dp), allocatable :: history(:)        !! original observed y
        real(dp), allocatable :: exog_history(:,:) !! observed exogenous regressors (nobs,k)
        real(dp), allocatable :: diff_poly(:)      !! coefficients delta(0:K) of differencing polynomial
        real(dp), allocatable :: filtered_state(:) !! last stationary ARMA filtered state
        real(dp), allocatable :: filtered_cov(:,:) !! last state covariance divided by sigma2
        real(dp), allocatable :: transition(:,:)   !! state transition G
        real(dp), allocatable :: shock_cov(:,:)    !! state noise covariance divided by sigma2
        character(len=180) :: message='Not fitted'
    contains
        procedure :: forecast => sarimax_forecast
        procedure :: forecast_variance => sarimax_forecast_variance
        procedure :: forecast_interval => sarimax_forecast_interval
    end type sarimax_results

    type :: sarimax_order_selection_results
        !! Best model from grid of p, q, P and Q, with d, D and s held fixed.
        integer :: selected_order(3)=0        !! (p,d,q) of best fit
        integer :: selected_seasonal_order(4)=0 !! (P,D,Q,s) of best fit
        integer :: attempted=0                !! number of specifications attempted
        integer :: converged=0                !! number of successful fits
        integer :: status=1                   !! 0 if at least one model succeeded
        real(dp) :: criterion_value=huge(1.0_dp) !! best information criterion
        character(len=4) :: ic='bic'          !! 'aic', 'bic' or 'hqic'
        character(len=180) :: message='No models fitted'
        type(sarimax_results) :: fit           !! full fitted best model
    end type sarimax_order_selection_results

contains

    function sarimax_mle(y,order,seasonal_order,exog,include_intercept,max_iter,tol,initialization) result(res)
        !! Fit multiplicative SARIMA by exact stationary Gaussian likelihood on
        !! data filtered with (1-B)^d (1-B^s)^D, using profiled sigma2.
        !! Exogenous terms are linear regression with SARIMA errors, applied to
        !! *both* y and exog through the SAME differencing polynomial.
        !! This is analogous to SARIMAX(simple_differencing=True) by default.
        !! initialization='diffuse' uses exact diffuse integrated states on
        !! the original-level observations, including seasonal differences.
        real(dp), intent(in) :: y(:)                      !! level observations, n
        integer, intent(in) :: order(3)                   !! (p,d,q), nonnegative
        integer, intent(in) :: seasonal_order(4)          !! (P,D,Q,s), nonnegative, s>=2 if seasonal
        real(dp), intent(in), optional :: exog(:,:)       !! exogenous features (n,k), can omit
        logical, intent(in), optional :: include_intercept !! mean in differenced residual process
        integer, intent(in), optional :: max_iter         !! BFGS iterations, default 160
        real(dp), intent(in), optional :: tol             !! gradient tolerance, default 1e-6
        character(len=*), intent(in), optional :: initialization !! 'differenced' (default) or 'diffuse' 
        type(sarimax_results) :: res
        type(regression_results) :: init
        real(dp), allocatable :: delta(:), z(:), x(:,:), beta(:), hessian(:,:), info(:,:), inv(:,:), lo(:,:)
        real(dp), allocatable :: arfull(:), mafull(:), residual_y(:), work_y(:), work_x(:,:)
        real(dp) :: f,s2,tolerance,nan,diffuse_logdet
        integer :: p,d,q,sp,Dseason,sq,s,n,m,nexog,k,nar,nma,nstate,off,it,limit,istat,i,j,idx
        logical :: constant, converged, diffuse

        res%message='Invalid SARIMAX model specification or data'
        p=order(1); d=order(2); q=order(3)
        sp=seasonal_order(1); Dseason=seasonal_order(2)
        sq=seasonal_order(3); s=seasonal_order(4)
        n=size(y)
        diffuse=.false.
        if (present(initialization)) then
            select case (trim(initialization))
            case ('differenced')
                diffuse=.false.
            case ('diffuse')
                diffuse=.true.
            case default
                res%message='initialization must be differenced or diffuse'
                return
            end select
        end if
        if (any(order<0) .or. any(seasonal_order<0)) return
        if (p>3 .or. q>3 .or. sp>2 .or. sq>2 .or. d>2 .or. Dseason>1) return
        if (sp+Dseason+sq>0) then
            if (s<2 .or. s>12) return
        else
            if (s/=0 .and. s/=1) return
            s=1
        end if
        nar=p+sp*s
        nma=q+sq*s
        if (nar+nma>32) then
            res%message='Combined AR/MA lag orders exceed the supported limit (32)'
            return
        end if
        if (n<12 .or. .not.all(ieee_is_finite(y))) return
        nexog=0
        if (present(exog)) then
            if (size(exog,1)/=n .or. .not.all(ieee_is_finite(exog))) return
            nexog=size(exog,2)
        end if
        constant=(d+Dseason==0)
        if (present(include_intercept)) constant=include_intercept
        off=0
        if (constant) off=1
        k=off+nexog+p+q+sp+sq
        limit=160
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-6_dp
        if (present(tol)) tolerance=tol
        if (limit<1 .or. tolerance<=0.0_dp .or. .not.ieee_is_finite(tolerance)) return
        call differencing_poly(d,Dseason,s,delta)
        m=n-ubound(delta,1)
        if (m<=max(k+5,max(nar,nma)+2)) then
            res%message='Not enough observations after differencing for this model'
            return
        end if
        allocate(z(m),x(m,nexog),beta(k),residual_y(m))
        call apply_differencing(y,delta,z)
        if (nexog>0) then
            do j=1,nexog
                call apply_differencing(exog(:,j),delta,x(:,j))
            end do
        end if
        beta=0.0_dp
        if (nexog>0 .or. constant) then
            init=ols(z,x,add_intercept=constant)
            if (init%status==0 .and. size(init%params)==off+nexog) then
                beta(1:off+nexog)=init%params
            else if (constant) then
                beta(1)=sum(z)/real(m,dp)
            end if
        end if
        if (diffuse) then
            work_y=y
            if (present(exog)) then
                work_x=exog
            else
                allocate(work_x(n,0))
            end if
        else
            work_y=z
            work_x=x
        end if
        call objective(work_y,work_x,beta,p,q,sp,sq,s,off,delta,diffuse,f,s2)
        if (f==bad_objective) then
            res%message='Stationary Kalman filter could not initialize'
            return
        end if
        converged=.true.
        it=0
        if (k>0) call optimize_bfgs(work_y,work_x,beta,p,q,sp,sq,s,off,delta,diffuse, &
            limit,tolerance,it,converged)
        if (.not.converged) then
            res%message='SARIMAX likelihood optimization did not converge'
            return
        end if
        call expand_polynomials(beta,nexog,p,q,sp,sq,s,off,arfull,mafull)
        residual_y=work_y
        if (nexog>0) residual_y=residual_y-matmul(work_x,beta(off+1:off+nexog))
        nstate=max(1,nar)+nma
        if (diffuse) nstate=nstate+ubound(delta,1)
        res%order=order
        res%seasonal_order=seasonal_order
        res%nobs=n
        res%n_eff=m
        res%n_exog=nexog
        res%iterations=it
        res%include_intercept=constant
        res%diffuse_initialized=diffuse .and. ubound(delta,1)>0
        res%params=beta
        res%mean=0.0_dp
        if (constant) res%mean=beta(1)
        res%exog_params=beta(off+1:off+nexog)
        idx=off+nexog
        res%ar=beta(idx+1:idx+p)
        res%ma=beta(idx+p+1:idx+p+q)
        res%seasonal_ar=beta(idx+p+q+1:idx+p+q+sp)
        res%seasonal_ma=beta(idx+p+q+sp+1:k)
        res%history=y
        if (present(exog)) then
            res%exog_history=exog
        else
            allocate(res%exog_history(n,0))
        end if
        res%diff_poly=delta
        allocate(res%resid(size(work_y)),res%filtered_state(nstate),res%filtered_cov(nstate,nstate), &
                 res%transition(nstate,nstate),res%shock_cov(nstate,nstate))
        diffuse_logdet=0.0_dp
        if (diffuse .and. ubound(delta,1)>0) then
            call seasonal_diffuse_evaluation(residual_y,beta,off,arfull,mafull,delta,f,s2, &
                residuals=res%resid,filtered_state=res%filtered_state,filtered_cov=res%filtered_cov, &
                transition=res%transition,shock_cov=res%shock_cov, &
                diffuse_logdet=diffuse_logdet)
        else
            call exact_evaluation(residual_y,beta,off,arfull,mafull,f,s2, &
                residuals=res%resid,filtered_state=res%filtered_state,filtered_cov=res%filtered_cov, &
                transition=res%transition,shock_cov=res%shock_cov)
        end if
        if (f==bad_objective .or. s2<=0.0_dp) then
            res%message='Nonfinite final likelihood'
            return
        end if
        res%sigma2=s2
        res%llf=-0.5_dp*real(m,dp)*(log(2.0_dp*pi)+1.0_dp+f)
        if (diffuse .and. ubound(delta,1)>0) then
            res%llf=res%llf-0.5_dp*(real(ubound(delta,1),dp)*log(2.0_dp*pi)+diffuse_logdet)
        end if
        ! Match statsmodels' exact-diffuse information-criterion convention:
        ! each K diffuse initial states contributes one model degree of freedom.
        ! The BIC sample size is the full n, including diffuse observations.
        if (diffuse .and. ubound(delta,1)>0) then
            res%aic=-2.0_dp*res%llf+2.0_dp*real(k+1+ubound(delta,1),dp)
            res%bic=-2.0_dp*res%llf+log(real(n,dp))*real(k+1+ubound(delta,1),dp)
        else
            res%aic=-2.0_dp*res%llf+2.0_dp*real(k+1,dp)
            res%bic=-2.0_dp*res%llf+log(real(m,dp))*real(k+1,dp)
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(res%bse(k),res%cov_params(k,k))
        res%bse=nan
        res%cov_params=nan
        if (k>0) then
            allocate(hessian(k,k),info(k,k),inv(k,k),lo(k,k))
            call objective_hessian(work_y,work_x,beta,p,q,sp,sq,s,off,delta,diffuse,hessian)
            info=0.5_dp*real(m,dp)*hessian
            if (all(ieee_is_finite(info))) then
                call cholesky_lower(info,lo,istat)
                if (istat==0) then
                    call inverse_from_cholesky(lo,inv,istat)
                    if (istat==0) then
                        res%cov_params=0.5_dp*(inv+transpose(inv))
                        if (all([(res%cov_params(i,i)>0.0_dp,i=1,k)])) then
                            res%bse=sqrt([(res%cov_params(i,i),i=1,k)])
                            res%inference_available=.true.
                        end if
                    end if
                end if
            end if
        end if
        res%status=0
        if (diffuse .and. ubound(delta,1)>0) then
            res%message='OK (exact diffuse seasonal Gaussian state-space likelihood)'
        else
            res%message='OK (exact stationary Gaussian likelihood after seasonal differencing)'
        end if
    end function sarimax_mle

    function sarimax_select_order(y,max_order,max_seasonal_order,ic,exog, &
            include_intercept,max_iter,tol,initialization) result(res)
        !! Evaluate an inclusive grid 0:pmax, 0:qmax, 0:Pmax, 0:Qmax.
        !! Ordinary and seasonal differencing orders (d,D), seasonal period
        !! (s), data and X are held fixed, so the Gaussian information
        !! criteria are comparable across these candidate lag orders.
        real(dp), intent(in) :: y(:)                       !! observed y, n
        integer, intent(in) :: max_order(3)                !! (max p, fixed d, max q)
        integer, intent(in) :: max_seasonal_order(4)       !! (max P, fixed D, max Q, s)
        character(len=*), intent(in), optional :: ic      !! 'bic' default; 'aic', 'hqic'
        real(dp), intent(in), optional :: exog(:,:)        !! exogenous data, (n,k)
        logical, intent(in), optional :: include_intercept !! include mean in difference process
        integer, intent(in), optional :: max_iter          !! per-fit BFGS limit
        real(dp), intent(in), optional :: tol              !! per-fit gradient tolerance
        character(len=*), intent(in), optional :: initialization !! 'differenced' or 'diffuse'
        type(sarimax_order_selection_results) :: res
        type(sarimax_results) :: candidate
        integer :: p,q,sp,sq,m,df,k,period,nfit
        real(dp) :: value, logsample, df_model
        character(len=4) :: criterion
        res%message='Invalid SARIMAX order-selection specification'
        if (any(max_order<0) .or. any(max_seasonal_order<0)) return
        if (max_order(1)>3 .or. max_order(2)>2 .or. max_order(3)>3) return
        if (max_seasonal_order(1)>2 .or. max_seasonal_order(2)>1 .or. max_seasonal_order(3)>2) return
        if (max_seasonal_order(1)+max_seasonal_order(2)+max_seasonal_order(3)>0) then
            if (max_seasonal_order(4)<2 .or. max_seasonal_order(4)>12) return
        else
            if (max_seasonal_order(4)<0 .or. max_seasonal_order(4)>1) return
        end if
        nfit=(max_order(1)+1)*(max_order(3)+1)* &
            (max_seasonal_order(1)+1)*(max_seasonal_order(3)+1)
        if (nfit>81) then
            res%message='Order search is limited to 81 candidate specifications'
            return
        end if
        criterion='bic'
        if (present(ic)) criterion=trim(ic)
        if (criterion/='aic' .and. criterion/='bic' .and. criterion/='hqic') then
            res%message='ic must be aic, bic or hqic'
            return
        end if
        res%ic=criterion
        period=max_seasonal_order(4)
        df=max_order(2)+max_seasonal_order(2)*period
        m=size(y)-df
        if (m<2) return
        logsample=real(m,dp)
        if (present(initialization)) then
            if (trim(initialization)=='diffuse') logsample=real(size(y),dp)
        end if
        do p=0,max_order(1)
            do q=0,max_order(3)
                do sp=0,max_seasonal_order(1)
                    do sq=0,max_seasonal_order(3)
                        res%attempted=res%attempted+1
                        candidate=sarimax_mle(y,[p,max_order(2),q], &
                            [sp,max_seasonal_order(2),sq,period],exog=exog, &
                            include_intercept=include_intercept,max_iter=max_iter, &
                            tol=tol,initialization=initialization)
                        if (candidate%status/=0) cycle
                        res%converged=res%converged+1
                        select case (criterion)
                        case ('aic')
                            value=candidate%aic
                        case ('bic')
                            value=candidate%bic
                        case ('hqic')
                            k=size(candidate%params)+1
                            if (candidate%diffuse_initialized) k=k+df
                            df_model=real(k,dp)
                            value=-2.0_dp*candidate%llf &
                                +2.0_dp*log(log(logsample))*df_model
                        end select
                        if (.not.ieee_is_finite(value)) cycle
                        if (res%status/=0 .or. value<res%criterion_value) then
                            res%status=0
                            res%criterion_value=value
                            res%selected_order=candidate%order
                            res%selected_seasonal_order=candidate%seasonal_order
                            res%fit=candidate
                        end if
                    end do
                end do
            end do
        end do
        if (res%status==0) then
            res%message='OK (best converged model on fixed-differencing SARIMAX grid)'
        else
            res%message='No candidate SARIMAX model converged'
        end if
    end function sarimax_select_order

    subroutine differencing_poly(d,seasonal_d,s,delta)
        !! Coefficients of (1-B)^d(1-B^s)^D, with 0-based indices.
        integer, intent(in) :: d                 !! ordinary difference count
        integer, intent(in) :: seasonal_d        !! seasonal difference count
        integer, intent(in) :: s                 !! seasonal period
        real(dp), allocatable, intent(out) :: delta(:) !! polynomial (0:d+D*s)
        real(dp), allocatable :: temp(:)
        integer :: j,order,i,lag
        order=d+seasonal_d*s
        allocate(delta(0:order),temp(0:order))
        delta=0.0_dp
        delta(0)=1.0_dp
        lag=0
        do i=1,d
            temp=delta
            do j=1,lag+1
                delta(j)=temp(j)-temp(j-1)
            end do
            lag=lag+1
        end do
        do i=1,seasonal_d
            temp=delta
            do j=s,lag+s
                delta(j)=temp(j)-temp(j-s)
            end do
            lag=lag+s
        end do
    end subroutine differencing_poly

    subroutine apply_differencing(raw,delta,filtered)
        !! Direct convolution with 0-based (1-B) seasonal polynomial.
        real(dp), intent(in) :: raw(:)         !! original level series
        real(dp), intent(in) :: delta(0:)      !! differencing coefficients (0:K)
        real(dp), intent(out) :: filtered(:)   !! n-K filtered observations
        integer :: i,j,k
        k=ubound(delta,1)
        do i=1,size(filtered)
            filtered(i)=0.0_dp
            do j=0,k
                filtered(i)=filtered(i)+delta(j)*raw(i+k-j)
            end do
        end do
    end subroutine apply_differencing

    subroutine expand_polynomials(beta,nexog,p,q,sp,sq,s,off,ar,ma)
        !! Multiply 1-phi(B) and 1-Phi(B**s), and similarly MA factors.
        real(dp), intent(in) :: beta(:)            !! params
        integer, intent(in) :: nexog               !! count of X regressors
        integer, intent(in) :: p                   !! ordinary AR degree
        integer, intent(in) :: q                   !! ordinary MA degree
        integer, intent(in) :: sp                  !! seasonal AR degree
        integer, intent(in) :: sq                  !! seasonal MA degree
        integer, intent(in) :: s                   !! seasonal period
        integer, intent(in) :: off                 !! intercept count
        real(dp), allocatable, intent(out) :: ar(:) !! expanded AR coeff, p+sp*s
        real(dp), allocatable, intent(out) :: ma(:) !! expanded MA coeff, q+sq*s
        real(dp) :: arpoly(0:p+sp*s), mapoly(0:q+sq*s)
        integer :: i,j,idx
        idx=off+nexog
        arpoly=0.0_dp
        arpoly(0)=1.0_dp
        do i=1,p
            arpoly(i)=-beta(idx+i)
        end do
        do j=1,sp
            arpoly(j*s)=arpoly(j*s)-beta(idx+p+q+j)
            do i=1,p
                arpoly(i+j*s)=arpoly(i+j*s)+beta(idx+i)*beta(idx+p+q+j)
            end do
        end do
        allocate(ar(p+sp*s))
        ar=-arpoly(1:p+sp*s)
        mapoly=0.0_dp
        mapoly(0)=1.0_dp
        do i=1,q
            mapoly(i)=beta(idx+p+i)
        end do
        do j=1,sq
            mapoly(j*s)=mapoly(j*s)+beta(idx+p+q+sp+j)
            do i=1,q
                mapoly(i+j*s)=mapoly(i+j*s)+beta(idx+p+i)*beta(idx+p+q+sp+j)
            end do
        end do
        allocate(ma(q+sq*s))
        ma=mapoly(1:q+sq*s)
    end subroutine expand_polynomials

    pure logical function valid_parameters(beta,nexog,p,q,sp,sq,off) result(ok)
        real(dp), intent(in) :: beta(:)           !! parameters
        integer, intent(in) :: nexog               !! exogenous coefficient count
        integer, intent(in) :: p                   !! ordinary AR degree
        integer, intent(in) :: q                   !! ordinary MA degree
        integer, intent(in) :: sp                  !! seasonal AR degree
        integer, intent(in) :: sq                  !! seasonal MA degree
        integer, intent(in) :: off                 !! intercept count
        integer :: idx
        ok=.false.
        if (.not.all(ieee_is_finite(beta))) return
        idx=off+nexog
        if (.not.schur_stable(beta(idx+1:idx+p))) return
        if (.not.schur_stable(-beta(idx+p+1:idx+p+q))) return
        if (.not.schur_stable(beta(idx+p+q+1:idx+p+q+sp))) return
        if (.not.schur_stable(-beta(idx+p+q+sp+1:idx+p+q+sp+sq))) return
        ok=.true.
    end function valid_parameters

    subroutine exact_evaluation(z,beta,off,ar,ma,f,s2,residuals,filtered_state,filtered_cov,transition,shock_cov)
        real(dp), intent(in) :: z(:)                   !! residualized differenced observations
        real(dp), intent(in) :: beta(:)                !! fitted params [mu], exog, AR, MA, SAR, SMA
        integer, intent(in) :: off                    !! intercept count
        real(dp), intent(in) :: ar(:)                  !! expanded AR polynomial coeff
        real(dp), intent(in) :: ma(:)                  !! expanded MA polynomial coeff
        real(dp), intent(out) :: f                     !! profile objective
        real(dp), intent(out) :: s2                    !! profiled scale
        real(dp), intent(out), optional :: residuals(:)     !! n filtered innovations
        real(dp), intent(out), optional :: filtered_state(:) !! state
        real(dp), intent(out), optional :: filtered_cov(:,:) !! state covariance / s2
        real(dp), intent(out), optional :: transition(:,:)   !! state G
        real(dp), intent(out), optional :: shock_cov(:,:)    !! state Q
        real(dp) :: expanded(off+size(ar)+size(ma))
        integer :: pa,qa
        pa=size(ar); qa=size(ma)
        if (off==1) expanded(1)=beta(1)
        expanded(off+1:off+pa)=ar
        expanded(off+pa+1:off+pa+qa)=ma
        call kalman_likelihood(z,expanded,pa,qa,off,f,s2, &
            residuals=residuals,filtered_state=filtered_state,filtered_cov=filtered_cov, &
            transition=transition,shock_cov=shock_cov)
    end subroutine exact_evaluation


    subroutine seasonal_diffuse_evaluation(z,beta,off,ar,ma,delta,f,s2, &
            residuals,filtered_state,filtered_cov,transition,shock_cov,diffuse_logdet)
        !! Exact diffuse Kalman filtering for the integrated process
        !! delta(B)*(y-X*beta) = mean + ARMA(ar,ma).
        !! Initial K level states are diffuse, while ARMA states have their
        !! exact stationary covariance. The companion integration states
        !! are [w_t,w_{t-1},...,w_{t-K+1}], K=degree(delta).
        !! Diffuse innovations do not enter the profiled shock variance.
        real(dp), intent(in) :: z(:)            !! original-level residualized y, n
        real(dp), intent(in) :: beta(:)         !! [mean], exog, AR, MA parameters
        integer, intent(in) :: off             !! 1 for stationary process mean
        real(dp), intent(in) :: ar(:)          !! expanded stationary AR coefficients
        real(dp), intent(in) :: ma(:)          !! expanded invertible MA coefficients
        real(dp), intent(in) :: delta(0:)      !! leading 1, degree K>0
        real(dp), intent(out) :: f             !! log(sigma2) + logdet_regular/(n-K)
        real(dp), intent(out) :: s2            !! profiled innovation variance
        real(dp), intent(out), optional :: residuals(:)       !! regular one-step errors, early NaNs
        real(dp), intent(out), optional :: filtered_state(:)  !! posterior full state
        real(dp), intent(out), optional :: filtered_cov(:,:)  !! posterior scaled covariance
        real(dp), intent(out), optional :: transition(:,:)    !! full integrated transition
        real(dp), intent(out), optional :: shock_cov(:,:)     !! full integrated process covariance
        real(dp), intent(out), optional :: diffuse_logdet     !! sum log(Finf) before collapse
        real(dp), allocatable :: g(:,:),qarma(:,:),stationary_cov(:,:),power(:,:),change(:,:)
        real(dp), allocatable :: tmat(:,:),qmat(:,:),state(:),pinf(:,:),pstar(:,:)
        real(dp), allocatable :: rv(:),rfull(:),vi(:),vs(:)
        real(dp) :: mu,finf,fstar,v,sumsq,logdet,difflog
        integer :: k,p,q,m,r,nn,n,i,t,j,nregular,ndiffuse

        f=bad_objective
        s2=bad_objective
        k=ubound(delta,1)
        if (k<1 .or. .not.all(ieee_is_finite(z))) return
        n=size(z)
        if (n<=k) return
        p=size(ar); q=size(ma)
        m=max(1,p)
        r=m+q
        nn=k+r
        mu=0.0_dp
        if (off==1) mu=beta(1)
        allocate(g(r,r),qarma(r,r),stationary_cov(r,r),power(r,r),change(r,r), &
            tmat(nn,nn),qmat(nn,nn),state(nn),pinf(nn,nn),pstar(nn,nn), &
            rv(r),rfull(nn),vi(nn),vs(nn))
        g=0.0_dp
        rv=0.0_dp
        rv(1)=1.0_dp
        if (q>0) rv(m+1)=1.0_dp
        if (p>0) g(1,1:p)=ar
        if (q>0) g(1,m+1:m+q)=ma
        do i=2,m
            g(i,i-1)=1.0_dp
        end do
        do i=2,q
            g(m+i,m+i-1)=1.0_dp
        end do
        do i=1,r
            qarma(:,i)=rv*rv(i)
        end do
        ! Stationary covariance of the ARMA state: Lyapunov doubling.
        stationary_cov=qarma
        power=g
        do i=1,72
            change=matmul(matmul(power,stationary_cov),transpose(power))
            stationary_cov=stationary_cov+change
            if (.not.all(ieee_is_finite(stationary_cov))) return
            if (maxval(abs(stationary_cov))>1.0e15_dp) return
            if (maxval(abs(change))<=2.0e-14_dp*max(1.0_dp,maxval(abs(stationary_cov)))) exit
            power=matmul(power,power)
        end do
        stationary_cov=0.5_dp*(stationary_cov+transpose(stationary_cov))
        tmat=0.0_dp
        tmat(1,1:k)=-delta(1:k)
        tmat(1,k+1:nn)=g(1,:)
        do i=2,k
            tmat(i,i-1)=1.0_dp
        end do
        tmat(k+1:nn,k+1:nn)=g
        rfull=0.0_dp
        rfull(1)=1.0_dp
        rfull(k+1:nn)=rv
        do i=1,nn
            qmat(:,i)=rfull*rfull(i)
        end do
        state=0.0_dp
        pinf=0.0_dp
        pstar=0.0_dp
        do i=1,k
            pinf(i,i)=1.0_dp
        end do
        pstar(k+1:nn,k+1:nn)=stationary_cov
        sumsq=0.0_dp
        logdet=0.0_dp
        difflog=0.0_dp
        nregular=0
        ndiffuse=0
        if (present(residuals)) residuals=ieee_value(0.0_dp,ieee_quiet_nan)
        do t=1,n
            finf=pinf(1,1)
            fstar=pstar(1,1)
            v=z(t)-state(1)
            vi=pinf(:,1)
            vs=pstar(:,1)
            if (finf>1.0e-9_dp) then
                ndiffuse=ndiffuse+1
                difflog=difflog+log(finf)
                state=state+(vi/finf)*v
                pinf=pinf-outer(vi,vi)/finf
                pstar=pstar-(outer(vi,vs)+outer(vs,vi))/finf &
                    +(fstar/(finf*finf))*outer(vi,vi)
            else
                if (.not.ieee_is_finite(fstar) .or. fstar<=0.0_dp) return
                state=state+(vs/fstar)*v
                pstar=pstar-outer(vs,vs)/fstar
                sumsq=sumsq+v*v/fstar
                logdet=logdet+log(fstar)
                nregular=nregular+1
                if (present(residuals)) residuals(t)=v
            end if
            pinf=0.5_dp*(pinf+transpose(pinf))
            pstar=0.5_dp*(pstar+transpose(pstar))
            if (t<n) then
                state=matmul(tmat,state)
                state(1)=state(1)+mu
                pinf=matmul(matmul(tmat,pinf),transpose(tmat))
                pstar=matmul(matmul(tmat,pstar),transpose(tmat))+qmat
            end if
            if (.not.all(ieee_is_finite(state)) .or. .not.all(ieee_is_finite(pstar))) return
            if (.not.all(ieee_is_finite(pinf))) return
        end do
        if (ndiffuse/=k .or. nregular/=n-k) return
        if (maxval(abs(pinf))>1.0e-7_dp) return
        s2=sumsq/real(nregular,dp)
        if (.not.ieee_is_finite(s2) .or. s2<=tiny(1.0_dp)*1.0e6_dp) return
        f=log(s2)+logdet/real(nregular,dp)
        if (.not.ieee_is_finite(f)) then
            f=bad_objective
            return
        end if
        if (present(filtered_state)) filtered_state=state
        if (present(filtered_cov)) filtered_cov=pstar
        if (present(transition)) transition=tmat
        if (present(shock_cov)) shock_cov=qmat
        if (present(diffuse_logdet)) diffuse_logdet=difflog
    end subroutine seasonal_diffuse_evaluation

    subroutine objective(z,x,beta,p,q,sp,sq,s,off,delta,diffuse,f,s2)
        real(dp), intent(in) :: z(:)              !! differenced observations
        real(dp), intent(in) :: x(:,:)            !! differenced exogenous regressors
        real(dp), intent(in) :: beta(:)           !! model parameters
        integer, intent(in) :: p                  !! ordinary AR order
        integer, intent(in) :: q                  !! ordinary MA order
        integer, intent(in) :: sp                 !! seasonal AR order
        integer, intent(in) :: sq                 !! seasonal MA order
        integer, intent(in) :: s                  !! seasonal period
        integer, intent(in) :: off                !! mean count
        real(dp), intent(in) :: delta(0:)          !! seasonal difference polynomial
        logical, intent(in) :: diffuse            !! filter full original series with diffuse states
        real(dp), intent(out) :: f                !! profile objective
        real(dp), intent(out) :: s2               !! innovation variance
        real(dp), allocatable :: ar(:),ma(:)
        real(dp) :: residual(size(z))
        integer :: ne
        ne=size(x,2)
        f=bad_objective
        s2=bad_objective
        if (.not.valid_parameters(beta,ne,p,q,sp,sq,off)) return
        call expand_polynomials(beta,ne,p,q,sp,sq,s,off,ar,ma)
        residual=z
        if (ne>0) residual=residual-matmul(x,beta(off+1:off+ne))
        if (diffuse .and. ubound(delta,1)>0) then
            call seasonal_diffuse_evaluation(residual,beta,off,ar,ma,delta,f,s2)
        else
            call exact_evaluation(residual,beta,off,ar,ma,f,s2)
        end if
    end subroutine objective

    subroutine gradient(z,x,beta,p,q,sp,sq,s,off,delta,diffuse,g)
        real(dp), intent(in) :: z(:)         !! observations
        real(dp), intent(in) :: x(:,:)       !! exogenous regressors
        real(dp), intent(in) :: beta(:)      !! params
        integer, intent(in) :: p            !! nonseasonal AR degree
        integer, intent(in) :: q            !! nonseasonal MA degree
        integer, intent(in) :: sp           !! seasonal AR degree
        integer, intent(in) :: sq           !! seasonal MA degree
        integer, intent(in) :: s            !! seasonal period
        integer, intent(in) :: off          !! mean count
        real(dp), intent(in) :: delta(0:)    !! difference polynomial
        logical, intent(in) :: diffuse       !! exact diffuse initial states
        real(dp), intent(out) :: g(:)        !! objective gradient
        real(dp) :: plus(size(beta)),minus(size(beta)),fp,fm,f0,s2,h
        integer :: j
        call objective(z,x,beta,p,q,sp,sq,s,off,delta,diffuse,f0,s2)
        do j=1,size(beta)
            h=2.0e-5_dp*max(1.0_dp,abs(beta(j)))
            plus=beta
            minus=beta
            plus(j)=plus(j)+h
            minus(j)=minus(j)-h
            call objective(z,x,plus,p,q,sp,sq,s,off,delta,diffuse,fp,s2)
            call objective(z,x,minus,p,q,sp,sq,s,off,delta,diffuse,fm,s2)
            if (fp/=bad_objective .and. fm/=bad_objective) then
                g(j)=(fp-fm)/(2.0_dp*h)
            else if (fp/=bad_objective) then
                g(j)=(fp-f0)/h
            else if (fm/=bad_objective) then
                g(j)=(f0-fm)/h
            else
                g(j)=0.0_dp
            end if
        end do
    end subroutine gradient

    subroutine optimize_bfgs(z,x,beta,p,q,sp,sq,s,off,delta,diffuse,max_iter,tol,iterations,converged)
        real(dp), intent(in) :: z(:)               !! filtered y
        real(dp), intent(in) :: x(:,:)             !! filtered X
        real(dp), intent(inout) :: beta(:)         !! starting/final model parameters
        integer, intent(in) :: p                   !! AR degree
        integer, intent(in) :: q                   !! MA degree
        integer, intent(in) :: sp                  !! seasonal AR degree
        integer, intent(in) :: sq                  !! seasonal MA degree
        integer, intent(in) :: s                   !! seasonal period
        integer, intent(in) :: off                 !! mean count
        real(dp), intent(in) :: delta(0:)          !! difference polynomial
        logical, intent(in) :: diffuse            !! exact diffuse filtering
        integer, intent(in) :: max_iter           !! maximum steps
        real(dp), intent(in) :: tol                !! gradient tolerance
        integer, intent(out) :: iterations        !! accepted steps
        logical, intent(out) :: converged         !! success if true
        real(dp) :: h(size(beta),size(beta)),ident(size(beta),size(beta))
        real(dp) :: cand(size(beta)),grad(size(beta)),grad_new(size(beta))
        real(dp) :: direction(size(beta)),step(size(beta)),delta_grad(size(beta))
        real(dp) :: f,newf,s2,scale,slope,curvature,rho,alpha
        integer :: k,it,j,trial,ne
        logical :: accepted
        k=size(beta)
        ne=size(x,2)
        ident=0.0_dp
        do j=1,k
            ident(j,j)=1.0_dp
        end do
        h=ident
        iterations=0
        converged=.false.
        call objective(z,x,beta,p,q,sp,sq,s,off,delta,diffuse,f,s2)
        if (f==bad_objective) return
        call gradient(z,x,beta,p,q,sp,sq,s,off,delta,diffuse,grad)
        do it=1,max_iter
            if (maxval(abs(grad))<tol) then
                converged=.true.
                exit
            end if
            direction=-matmul(h,grad)
            slope=dot_product(grad,direction)
            if (slope>=-tiny(1.0_dp) .or. .not.ieee_is_finite(slope)) then
                h=ident
                direction=-grad
                slope=-dot_product(grad,grad)
            end if
            scale=max(1.0_dp,maxval(abs(direction)))
            direction=direction/scale
            slope=slope/scale
            alpha=1.0_dp
            accepted=.false.
            do trial=1,42
                cand=beta+alpha*direction
                if (valid_parameters(cand,ne,p,q,sp,sq,off)) then
                    call objective(z,x,cand,p,q,sp,sq,s,off,delta,diffuse,newf,s2)
                    if (newf < f+1.0e-4_dp*alpha*slope) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=0.5_dp*alpha
            end do
            if (.not.accepted) then
                converged=maxval(abs(grad))<=max(20.0_dp*tol,3.0e-5_dp)
                exit
            end if
            step=cand-beta
            call gradient(z,x,cand,p,q,sp,sq,s,off,delta,diffuse,grad_new)
            delta_grad=grad_new-grad
            curvature=dot_product(delta_grad,step)
            if (curvature>1.0e-12_dp*max(1.0_dp,dot_product(step,step))) then
                rho=1.0_dp/curvature
                h=matmul(matmul(ident-rho*outer(step,delta_grad),h),ident-rho*outer(delta_grad,step)) &
                    +rho*outer(step,step)
            else
                h=ident
            end if
            beta=cand
            f=newf
            grad=grad_new
            iterations=it
            if (maxval(abs(grad))<tol) then
                converged=.true.
                exit
            end if
        end do
        if (.not.converged .and. maxval(abs(grad))<=max(20.0_dp*tol,3.0e-5_dp)) converged=.true.
    end subroutine optimize_bfgs

    pure function outer(a,b) result(c)
        real(dp), intent(in) :: a(:)   !! left vector
        real(dp), intent(in) :: b(:)   !! right vector
        real(dp) :: c(size(a),size(b))
        integer :: j
        do j=1,size(b)
            c(:,j)=a*b(j)
        end do
    end function outer

    subroutine objective_hessian(z,x,beta,p,q,sp,sq,s,off,delta,diffuse,hess)
        real(dp), intent(in) :: z(:)          !! filtered observations
        real(dp), intent(in) :: x(:,:)        !! filtered X
        real(dp), intent(in) :: beta(:)       !! model parameters
        integer, intent(in) :: p             !! ordinary AR order
        integer, intent(in) :: q             !! ordinary MA order
        integer, intent(in) :: sp            !! seasonal AR order
        integer, intent(in) :: sq            !! seasonal MA order
        integer, intent(in) :: s             !! seasonal period
        integer, intent(in) :: off           !! intercept count
        real(dp), intent(in) :: delta(0:)    !! difference polynomial
        logical, intent(in) :: diffuse       !! exact diffuse filter
        real(dp), intent(out) :: hess(:,:)   !! Hessian of objective
        real(dp) :: point(size(beta)),h(size(beta)),f0,fp,fm,fpp,fpm,fmp,fmm,s2
        integer :: i,j,k
        k=size(beta)
        h=3.0e-4_dp*max(1.0_dp,abs(beta))
        call objective(z,x,beta,p,q,sp,sq,s,off,delta,diffuse,f0,s2)
        hess=0.0_dp
        do i=1,k
            point=beta
            point(i)=beta(i)+h(i)
            call objective(z,x,point,p,q,sp,sq,s,off,delta,diffuse,fp,s2)
            point(i)=beta(i)-h(i)
            call objective(z,x,point,p,q,sp,sq,s,off,delta,diffuse,fm,s2)
            if (fp==bad_objective .or. fm==bad_objective) then
                hess=ieee_value(0.0_dp,ieee_quiet_nan)
                return
            end if
            hess(i,i)=(fp-2.0_dp*f0+fm)/(h(i)*h(i))
            do j=1,i-1
                point=beta
                point(i)=beta(i)+h(i)
                point(j)=beta(j)+h(j)
                call objective(z,x,point,p,q,sp,sq,s,off,delta,diffuse,fpp,s2)
                point(j)=beta(j)-h(j)
                call objective(z,x,point,p,q,sp,sq,s,off,delta,diffuse,fpm,s2)
                point(i)=beta(i)-h(i)
                call objective(z,x,point,p,q,sp,sq,s,off,delta,diffuse,fmm,s2)
                point(j)=beta(j)+h(j)
                call objective(z,x,point,p,q,sp,sq,s,off,delta,diffuse,fmp,s2)
                if (any([fpp,fpm,fmp,fmm]==bad_objective)) then
                    hess=ieee_value(0.0_dp,ieee_quiet_nan)
                    return
                end if
                hess(i,j)=(fpp-fpm-fmp+fmm)/(4.0_dp*h(i)*h(j))
                hess(j,i)=hess(i,j)
            end do
        end do
    end subroutine objective_hessian

    function sarimax_forecast(self,steps,exog_future) result(pred)
        !! Conditional expectation on original levels; future X is required
        !! when regressors were included at estimation time.
        class(sarimax_results), intent(in) :: self      !! fitted model
        integer, intent(in) :: steps                   !! forecast horizon, >=0
        real(dp), intent(in), optional :: exog_future(:,:) !! future X (steps,k)
        real(dp), allocatable :: pred(:)               !! forecast y, steps
        real(dp), allocatable :: y(:),x(:,:),state(:)
        real(dp) :: next_z
        integer :: h,j,k,n,idx
        if (self%status/=0) error stop 'sarimax_forecast: model not fitted'
        if (steps<0) error stop 'sarimax_forecast: steps must be nonnegative'
        n=size(self%history)
        k=ubound(self%diff_poly,1)
        if (self%n_exog>0) then
            if (.not.present(exog_future)) error stop 'sarimax_forecast: future exogenous data required'
            if (size(exog_future,1)/=steps .or. size(exog_future,2)/=self%n_exog) &
                error stop 'sarimax_forecast: invalid exog_future dimensions'
            if (.not.all(ieee_is_finite(exog_future))) error stop 'sarimax_forecast: nonfinite future exog'
            allocate(x(n+steps,self%n_exog))
            x(1:n,:)=self%exog_history
            x(n+1:n+steps,:)=exog_future
        else
            allocate(x(n+steps,0))
        end if
        y=[self%history,spread(0.0_dp,1,steps)]
        state=self%filtered_state
        allocate(pred(steps))
        if (self%diffuse_initialized .and. k>0) then
            ! State begins with the integrated residual series y-X*beta.
            ! The subsequent state components hold past levels and ARMA states.
            do h=1,steps
                state=matmul(self%transition,state)
                state(1)=state(1)+self%mean
                pred(h)=state(1)
                if (self%n_exog>0) pred(h)=pred(h)+dot_product(exog_future(h,:),self%exog_params)
            end do
            return
        end if
        do h=1,steps
            state=matmul(self%transition,state)
            next_z=self%mean+state(1)
            if (self%n_exog>0) then
                do j=0,k
                    idx=n+h-j
                    next_z=next_z+self%diff_poly(j)*dot_product(x(idx,:),self%exog_params)
                end do
            end if
            y(n+h)=next_z
            do j=1,k
                y(n+h)=y(n+h)-self%diff_poly(j)*y(n+h-j)
            end do
            pred(h)=y(n+h)
        end do
    end function sarimax_forecast

    function sarimax_forecast_variance(self,steps) result(var)
        !! Forecast-error variance on original scale, conditional on parameters.
        !! Construct augmented integrated-state dynamics to retain cross-covariance.
        class(sarimax_results), intent(in) :: self !! fitted model
        integer, intent(in) :: steps              !! number of future periods
        real(dp), allocatable :: var(:)           !! original-level variances
        real(dp), allocatable :: tr(:,:),noise(:,:),cov(:,:)
        integer :: k,r,n,h,i
        if (self%status/=0) error stop 'sarimax_forecast_variance: model not fitted'
        if (steps<0) error stop 'sarimax_forecast_variance: negative steps'
        allocate(var(steps))
        var=0.0_dp
        if (steps==0) return
        k=ubound(self%diff_poly,1)
        if (self%diffuse_initialized .and. k>0) then
            ! Posterior covariance of the full integrated state (Pinf=0).
            r=size(self%transition,1)
            allocate(cov(r,r))
            cov=self%filtered_cov
            do h=1,steps
                cov=matmul(matmul(self%transition,cov),transpose(self%transition))+self%shock_cov
                cov=0.5_dp*(cov+transpose(cov))
                var(h)=self%sigma2*max(0.0_dp,cov(1,1))
            end do
            return
        end if
        r=size(self%transition,1)
        n=k+r
        allocate(tr(n,n),noise(n,n),cov(n,n))
        tr=0.0_dp
        noise=0.0_dp
        cov=0.0_dp
        if (k==0) then
            tr=self%transition
            noise=self%shock_cov
            cov=self%filtered_cov
        else
            tr(1,1:k)=-self%diff_poly(1:k)
            tr(1,k+1:n)=self%transition(1,:)
            do i=2,k
                tr(i,i-1)=1.0_dp
            end do
            tr(k+1:n,k+1:n)=self%transition
            noise(1,1)=self%shock_cov(1,1)
            noise(1,k+1:n)=self%shock_cov(1,:)
            noise(k+1:n,1)=self%shock_cov(:,1)
            noise(k+1:n,k+1:n)=self%shock_cov
            cov(k+1:n,k+1:n)=self%filtered_cov
        end if
        do h=1,steps
            cov=matmul(matmul(tr,cov),transpose(tr))+noise
            cov=0.5_dp*(cov+transpose(cov))
            var(h)=self%sigma2*max(0.0_dp,cov(1,1))
        end do
    end function sarimax_forecast_variance

    function sarimax_forecast_interval(self,steps,alpha,exog_future) result(bounds)
        !! Pointwise Gaussian intervals; parameter uncertainty excluded.
        class(sarimax_results), intent(in) :: self      !! fitted model
        integer, intent(in) :: steps                   !! horizon
        real(dp), intent(in), optional :: alpha        !! significance, default 0.05
        real(dp), intent(in), optional :: exog_future(:,:) !! future exogenous data
        real(dp), allocatable :: bounds(:,:)           !! shape (steps,2)
        real(dp), allocatable :: pred(:),var(:)
        real(dp) :: significance,crit
        significance=0.05_dp
        if (present(alpha)) significance=alpha
        if (.not.ieee_is_finite(significance) .or. significance<=0.0_dp .or. significance>=1.0_dp) &
            error stop 'sarimax_forecast_interval: alpha must lie in (0,1)'
        pred=self%forecast(steps,exog_future)
        var=self%forecast_variance(steps)
        crit=normal_ppf(1.0_dp-0.5_dp*significance)
        allocate(bounds(steps,2))
        bounds(:,1)=pred-crit*sqrt(var)
        bounds(:,2)=pred+crit*sqrt(var)
    end function sarimax_forecast_interval
end module statsmodels_sarimax
