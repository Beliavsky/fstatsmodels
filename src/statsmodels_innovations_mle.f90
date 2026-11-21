! SPDX-License-Identifier: MIT
! Exact stationary Gaussian ARMA innovations likelihood and maximum-likelihood
! estimation. Based on the innovations-method estimators in statsmodels.
module statsmodels_innovations_mle
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_arma_process, only : arma_acovf
    use statsmodels_arima_mle, only : schur_stable
    use statsmodels_hannan_rissanen, only : hannan_rissanen, hannan_rissanen_results
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: invalid_value = huge(1.0_dp)*1.0e-10_dp

    public :: arma_innovations_exact, innovations_likelihood_results
    public :: innovations_mle, innovations_mle_results

    type :: innovations_likelihood_results
        !! Exact innovations and Gaussian likelihood for a stationary ARMA process.
        real(dp), allocatable :: innovations(:)       !! One-step prediction errors (nobs)
        real(dp), allocatable :: innovation_variance(:) !! One-step mean-square errors (nobs)
        real(dp), allocatable :: loglike_obs(:)       !! Gaussian log-likelihood contributions (nobs)
        real(dp) :: llf = 0.0_dp                    !! Log-likelihood sum
        real(dp) :: sigma2 = 0.0_dp                 !! Provided or profiled innovation variance
        real(dp) :: mean = 0.0_dp                   !! Subtracted sample mean if demean is true
        integer :: status = 1                       !! 0 successful; 1 invalid input; 2 invalid covariance
        character(len=160) :: message = 'Not evaluated' !! Error or success message
    end type innovations_likelihood_results

    type :: innovations_mle_results
        !! Exact Gaussian ARMA coefficients estimated using innovations likelihood.
        real(dp), allocatable :: ar(:)               !! AR lags, 1:p
        real(dp), allocatable :: ma(:)               !! MA lags, 1:q
        real(dp), allocatable :: innovations(:)      !! Conditional innovations (nobs)
        real(dp), allocatable :: innovation_variance(:) !! Conditional innovation MSEs (nobs)
        real(dp) :: sigma2 = 0.0_dp                 !! Maximum-likelihood innovation variance
        real(dp) :: mean = 0.0_dp                   !! Mean removed when demean=true
        real(dp) :: llf = 0.0_dp                    !! Maximized Gaussian log-likelihood
        real(dp) :: aic = 0.0_dp                    !! Akaike information criterion
        real(dp) :: bic = 0.0_dp                    !! Bayesian information criterion
        integer :: nobs = 0                        !! Number of observations in estimation sample
        integer :: original_nobs = 0               !! Original sample length before differencing
        integer :: difference_order = 0            !! Nonseasonal differencing order
        integer :: iterations = 0                  !! Nelder-Mead simplex iterations
        integer :: evaluations = 0                 !! Number of objective evaluations
        integer :: status = 1                      !! 0 converged; 1 input; 2 covariance; 3 limit reached
        logical :: converged = .false.             !! Convergence flag
        character(len=160) :: message = 'Not estimated' !! Error or success message
    end type innovations_mle_results

contains

    function arma_innovations_exact(y, ar, ma, sigma2, demean) result(res)
        !! Gaussian innovations calculated by Levinson--Durbin/innovations recursion.
        !! The AR model is y(t)=sum_j ar(j)*y(t-j)+e(t)+sum_j ma(j)*e(t-j).
        !! If sigma2 is omitted, its MLE is profiled out of the likelihood.
        real(dp), intent(in) :: y(:)                !! Real observations (nobs)
        real(dp), intent(in) :: ar(:)               !! Autoregressive coefficients (p)
        real(dp), intent(in) :: ma(:)               !! Moving-average coefficients (q)
        real(dp), intent(in), optional :: sigma2    !! Fixed innovation variance, positive
        logical, intent(in), optional :: demean    !! Subtract mean, default false
        type(innovations_likelihood_results) :: res !! Conditional innovations and LLF
        real(dp), allocatable :: gamma(:), z(:), coeff(:), old(:), error_scale(:)
        real(dp) :: kappa, var, scale, sumsq, logdet, candidate
        integer :: n, p, q, t, j, info
        logical :: centered

        n=size(y);p=size(ar);q=size(ma)
        res%message='Input needs a finite nonempty series and valid ARMA coefficients'
        if (n<2 .or. p>32 .or. q>32 .or. p+q>=n) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(ar)) .or. &
            .not.all(ieee_is_finite(ma))) return
        if (.not.schur_stable(ar)) then
            res%message='AR coefficients must specify a stationary process'
            return
        end if
        if (present(sigma2)) then
            if (.not.ieee_is_finite(sigma2)) return
            if (sigma2<=0.0_dp) return
        end if
        gamma=arma_acovf([1.0_dp,-ar],[1.0_dp,ma],nobs=n,sigma2=1.0_dp,status=info)
        if (info/=0 .or. size(gamma)/=n) then
            res%status=2
            res%message='Could not compute stationary theoretical autocovariances'
            return
        end if
        if (gamma(1)<=0.0_dp .or. .not.all(ieee_is_finite(gamma))) then
            res%status=2
            res%message='Invalid lag-zero autocovariance'
            return
        end if
        centered=.false.
        if (present(demean)) centered=demean
        z=y
        if (centered) then
            res%mean=sum(z)/real(n,dp)
            z=z-res%mean
        end if
        allocate(res%innovations(n),res%innovation_variance(n), &
                 res%loglike_obs(n),coeff(n-1),old(n-1),error_scale(n))
        coeff=0.0_dp
        error_scale(1)=gamma(1)
        res%innovations(1)=z(1)
        do t=2,n
            ! Compute the order-(t-1) predictor from the previous predictor.
            ! The reflection coefficient is the partial autocorrelation at lag t-1.
            candidate=gamma(t)
            do j=1,t-2
                candidate=candidate-coeff(j)*gamma(t-j)
            end do
            kappa=candidate/error_scale(t-1)
            if (.not.ieee_is_finite(kappa) .or. abs(kappa)>=1.0_dp) then
                res%status=2
                res%message='Nonpositive conditional covariance in innovations recursion'
                return
            end if
            old(1:t-2)=coeff(1:t-2)
            do j=1,t-2
                coeff(j)=old(j)-kappa*old(t-1-j)
            end do
            coeff(t-1)=kappa
            res%innovations(t)=z(t)-dot_product(coeff(1:t-1),z(t-1:1:-1))
            error_scale(t)=error_scale(t-1)*(1.0_dp-kappa*kappa)
            if (.not.ieee_is_finite(error_scale(t)) .or. error_scale(t)<=0.0_dp) then
                res%status=2
                res%message='Nonpositive prediction-error variance'
                return
            end if
        end do
        sumsq=sum(res%innovations**2/error_scale)
        logdet=sum(log(error_scale))
        scale=sumsq/real(n,dp)
        if (present(sigma2)) scale=sigma2
        if (.not.ieee_is_finite(scale) .or. scale<=tiny(1.0_dp)*1.0e5_dp) then
            res%status=2
            res%message='Invalid fitted innovation variance'
            return
        end if
        var=2.0_dp*pi*scale
        res%sigma2=scale
        res%innovation_variance=scale*error_scale
        res%loglike_obs=-0.5_dp*(log(var)+log(error_scale)+ &
            res%innovations**2/res%innovation_variance)
        res%llf=sum(res%loglike_obs)
        if (.not.ieee_is_finite(res%llf)) then
            res%status=2
            res%message='Nonfinite Gaussian likelihood'
            return
        end if
        res%status=0
        res%message='OK'
    end function arma_innovations_exact

    function innovations_mle(y,ar_order,ma_order,demean,enforce_invertibility, &
                             start_ar,start_ma,max_iter,tol,difference_order) result(fit)
        !! Exact stationary ARMA MLE using innovations and Nelder--Mead.
        !! Reflective partial-autocorrelation coordinates guarantee stationarity,
        !! and optionally constrain the MA polynomial to be invertible.
        real(dp), intent(in) :: y(:)                     !! Observed scalar series (n)
        integer, intent(in) :: ar_order                   !! AR order (p), 0:10
        integer, intent(in) :: ma_order                   !! MA order (q), 0:10
        logical, intent(in), optional :: demean           !! Subtract sample mean, default true
        logical, intent(in), optional :: enforce_invertibility !! Enforce invertible MA polynomial, default true
        real(dp), intent(in), optional :: start_ar(:)     !! Initial stationary AR coefficients (p)
        real(dp), intent(in), optional :: start_ma(:)     !! Initial MA coefficients (q)
        integer, intent(in), optional :: max_iter         !! Maximum simplex iterations, default 900
        real(dp), intent(in), optional :: tol             !! Simplex convergence tolerance, default 1e-8
        integer, intent(in), optional :: difference_order !! Differences before ARMA estimation, 0:2
        type(innovations_mle_results) :: fit              !! Fitted model and diagnostics
        type(innovations_likelihood_results) :: lik
        type(hannan_rissanen_results) :: hr
        real(dp), allocatable :: series(:), x(:), ar(:), ma(:), ar0(:), ma0(:), &
                                 candidate(:), best_x(:)
        real(dp) :: tolerance, val, best_val
        integer :: n,p,q,m,limit,iter,evals,j,d,n_eff,trial,total_iter,total_evals
        logical :: center,constrain_ma,conv,best_conv

        n=size(y);p=ar_order;q=ma_order;m=p+q
        d=0
        if (present(difference_order)) d=difference_order
        fit%original_nobs=n
        fit%difference_order=d
        n_eff=n-d
        fit%nobs=n_eff
        fit%message='Invalid ARMA order, sample or starting parameters'
        if (d<0 .or. d>2 .or. n_eff<8 .or. p<0 .or. q<0 .or. &
            p>10 .or. q>10 .or. m>=n_eff-3) return
        if (.not.all(ieee_is_finite(y))) return
        center=.true.
        if (present(demean)) center=demean
        constrain_ma=.true.
        if (present(enforce_invertibility)) constrain_ma=enforce_invertibility
        limit=900
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        if (limit<1 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) return
        allocate(ar0(p),ma0(q),x(m),ar(p),ma(q))
        series=y
        do j=1,d
            series=series(2:)-series(:size(series)-1)
        end do
        if (center) then
            fit%mean=sum(series)/real(n_eff,dp)
            series=series-fit%mean
        end if
        ar0=0.0_dp
        ma0=0.0_dp
        if (m>0 .and. .not.present(start_ar) .and. .not.present(start_ma)) then
            hr=hannan_rissanen(series,p,q,demean=.false.,unbiased=.false.)
            if (hr%status==0) then
                if (schur_stable(hr%ar)) ar0=hr%ar
                if (.not.constrain_ma .or. schur_stable(-hr%ma)) ma0=hr%ma
            end if
        end if
        if (present(start_ar)) then
            if (size(start_ar)/=p) return
            if (.not.all(ieee_is_finite(start_ar))) return
            if (.not.schur_stable(start_ar)) return
            ar0=start_ar
        end if
        if (present(start_ma)) then
            if (size(start_ma)/=q) return
            if (.not.all(ieee_is_finite(start_ma))) return
            if (constrain_ma .and. .not.schur_stable(-start_ma)) return
            ma0=start_ma
        end if
        call unconstrain(ar0,x(1:p))
        if (constrain_ma) then
            call unconstrain(-ma0,x(p+1:p+q))
        else
            x(p+1:p+q)=ma0
        end if
        iter=0; evals=0;conv=.true.
        total_iter=0; total_evals=0
        if (m>0) then
            allocate(best_x(m),candidate(m))
            best_val=invalid_value
            best_conv=.false.
            do trial=1,merge(4,1,m>=3 .and. .not.present(start_ar) .and. .not.present(start_ma))
                candidate=x
                select case(trial)
                case(2)
                    candidate=0.0_dp
                case(3)
                    candidate(1:p)=-0.6_dp
                    if (p>=2) candidate(2:p)=0.15_dp
                    candidate(p+1:p+q)=-2.0_dp
                    if (q>=2) candidate(p+2:p+q)=-0.52_dp
                    if (.not.constrain_ma) candidate(p+1:p+q)=-candidate(p+1:p+q)
                case(4)
                    candidate(1:p)=0.45_dp
                    if (p>=2) candidate(2:p)=-0.15_dp
                    candidate(p+1:p+q)=0.45_dp
                    if (q>=2) candidate(p+2:p+q)=0.2_dp
                end select
                call nelder_mead(series,p,q,constrain_ma,candidate,limit,tolerance,iter,evals,conv)
                total_iter=total_iter+iter
                total_evals=total_evals+evals
                val=objective(series,p,q,constrain_ma,candidate)
                if (val<best_val) then
                    best_val=val
                    best_x=candidate
                    best_conv=conv
                end if
            end do
            x=best_x
            conv=best_conv
        end if
        call from_coordinates(x,p,q,constrain_ma,ar,ma)
        lik=arma_innovations_exact(series,ar,ma)
        if (lik%status/=0) then
            fit%status=2
            fit%message='Could not compute likelihood for final parameters'
            return
        end if
        fit%ar=ar
        fit%ma=ma
        fit%llf=lik%llf
        fit%sigma2=lik%sigma2
        fit%innovations=lik%innovations
        fit%innovation_variance=lik%innovation_variance
        fit%aic=-2.0_dp*fit%llf+2.0_dp*real(m+1,dp)
        fit%bic=-2.0_dp*fit%llf+log(real(n_eff,dp))*real(m+1,dp)
        fit%iterations=total_iter
        fit%evaluations=total_evals+1
        fit%converged=conv
        fit%status=0
        fit%message='OK'
        if (.not.conv) then
            fit%status=3
            fit%message='Optimization reached iteration limit (final estimates are available)'
        end if
    end function innovations_mle

    subroutine from_coordinates(x,p,q,constrain_ma,ar,ma)
        real(dp), intent(in) :: x(:)       !! Unconstrained AR/MA coordinates
        integer, intent(in) :: p           !! AR order
        integer, intent(in) :: q           !! MA order
        logical, intent(in) :: constrain_ma !! Apply MA invertibility transform
        real(dp), intent(out) :: ar(:)     !! Stationary AR coefficients
        real(dp), intent(out) :: ma(:)     !! Moving-average coefficients
        call constrain(x(1:p),ar)
        if (constrain_ma) then
            call constrain(x(p+1:p+q),ma)
            ma=-ma
        else
            ma=x(p+1:p+q)
        end if
    end subroutine from_coordinates

    subroutine constrain(x,phi)
        !! Step up from reflection coefficients to stationary AR coefficients.
        real(dp), intent(in) :: x(:)     !! Unconstrained reflection coordinates
        real(dp), intent(out) :: phi(:)  !! Stable AR coefficients
        real(dp) :: old(size(x)), kappa
        integer :: i,j
        phi=0.0_dp
        do i=1,size(x)
            kappa=tanh(x(i))
            old=phi
            do j=1,i-1
                phi(j)=old(j)-kappa*old(i-j)
            end do
            phi(i)=kappa
        end do
    end subroutine constrain

    subroutine unconstrain(phi,x)
        !! Reverse Schur recursion followed by inverse tanh (starting point).
        real(dp), intent(in) :: phi(:)   !! Stationary AR coefficients
        real(dp), intent(out) :: x(:)    !! Unconstrained reflection coordinates
        real(dp) :: a(size(phi)), old(size(phi)), kappa
        integer :: i,j
        a=phi
        do i=size(phi),1,-1
            kappa=max(-0.999_dp,min(0.999_dp,a(i)))
            x(i)=atanh(kappa)
            old=a
            do j=1,i-1
                a(j)=(old(j)+kappa*old(i-j))/(1.0_dp-kappa*kappa)
            end do
        end do
    end subroutine unconstrain

    function objective(y,p,q,constrain_ma,x) result(val)
        real(dp), intent(in) :: y(:)     !! Centered time series
        integer, intent(in) :: p         !! AR order
        integer, intent(in) :: q         !! MA order
        logical, intent(in) :: constrain_ma !! Invertibility flag
        real(dp), intent(in) :: x(:)     !! Optimizer coordinates
        real(dp) :: val                 !! Negative profiled log-likelihood
        real(dp) :: ar(p), ma(q)
        type(innovations_likelihood_results) :: lik
        val=invalid_value
        if (.not.all(ieee_is_finite(x))) return
        call from_coordinates(x,p,q,constrain_ma,ar,ma)
        lik=arma_innovations_exact(y,ar,ma)
        if (lik%status==0) val=-lik%llf
    end function objective

    subroutine nelder_mead(y,p,q,constrain_ma,x,maxiter,tol,iterations,evaluations,converged)
        !! Adaptive Nelder--Mead simplex with deterministic initialization.
        real(dp), intent(in) :: y(:)          !! Centered series
        integer, intent(in) :: p              !! AR degree
        integer, intent(in) :: q              !! MA degree
        logical, intent(in) :: constrain_ma   !! Invertibility flag
        real(dp), intent(inout) :: x(:)        !! Initial coordinates on entry, optimum on exit
        integer, intent(in) :: maxiter        !! Iteration limit
        real(dp), intent(in) :: tol           !! Convergence tolerance
        integer, intent(out) :: iterations   !! Iterations performed
        integer, intent(out) :: evaluations  !! Function evaluations
        logical, intent(out) :: converged    !! True if converged
        real(dp), allocatable :: simplex(:,:), f(:), centroid(:), xr(:), xe(:), xc(:)
        real(dp) :: fr,fe,fc,alpha,gamma,rho,shrink,spreadx,spreadf
        integer :: m,i,j,k,worst,second,highest,low
        m=size(x)
        allocate(simplex(m,m+1),f(m+1),centroid(m),xr(m),xe(m),xc(m))
        simplex(:,1)=x
        do i=1,m
            simplex(:,i+1)=x
            simplex(i,i+1)=x(i)+0.10_dp*max(1.0_dp,abs(x(i)))
        end do
        do j=1,m+1
            f(j)=objective(y,p,q,constrain_ma,simplex(:,j))
        end do
        evaluations=m+1
        alpha=1.0_dp;gamma=1.0_dp+2.0_dp/real(m,dp)
        rho=0.75_dp-0.5_dp/real(m,dp)
        shrink=1.0_dp-1.0_dp/real(m,dp)
        converged=.false.
        do iterations=1,maxiter
            call order_simplex(f,low,second,worst)
            spreadx=0.0_dp
            do i=1,m+1
                spreadx=max(spreadx,maxval(abs(simplex(:,i)-simplex(:,low))))
            end do
            spreadf=maxval(abs(f-f(low)))
            if (spreadx<=tol*(1.0_dp+maxval(abs(simplex(:,low)))) .and. &
                spreadf<=tol*(1.0_dp+abs(f(low)))) then
                converged=.true.
                exit
            end if
            centroid=(sum(simplex,dim=2)-simplex(:,worst))/real(m,dp)
            xr=centroid+alpha*(centroid-simplex(:,worst))
            fr=objective(y,p,q,constrain_ma,xr);evaluations=evaluations+1
            if (fr<f(low)) then
                xe=centroid+gamma*(xr-centroid)
                fe=objective(y,p,q,constrain_ma,xe);evaluations=evaluations+1
                if (fe<fr) then
                    simplex(:,worst)=xe;f(worst)=fe
                else
                    simplex(:,worst)=xr;f(worst)=fr
                end if
            else if (fr<f(second)) then
                simplex(:,worst)=xr;f(worst)=fr
            else
                if (fr<f(worst)) then
                    xc=centroid+rho*(xr-centroid)
                else
                    xc=centroid+rho*(simplex(:,worst)-centroid)
                end if
                fc=objective(y,p,q,constrain_ma,xc);evaluations=evaluations+1
                if (fc<min(fr,f(worst))) then
                    simplex(:,worst)=xc;f(worst)=fc
                else
                    do j=1,m+1
                        if (j==low) cycle
                        simplex(:,j)=simplex(:,low)+shrink*(simplex(:,j)-simplex(:,low))
                        f(j)=objective(y,p,q,constrain_ma,simplex(:,j))
                        evaluations=evaluations+1
                    end do
                end if
            end if
        end do
        if (.not.converged) iterations=maxiter
        low=minloc(f,dim=1)
        x=simplex(:,low)
    end subroutine nelder_mead

    subroutine order_simplex(f,low,second,worst)
        real(dp), intent(in) :: f(:)   !! Objective values per vertex
        integer, intent(out) :: low   !! Best vertex
        integer, intent(out) :: second !! Second-highest objective vertex
        integer, intent(out) :: worst !! Highest objective vertex
        integer :: i,j
        low=minloc(f,dim=1)
        worst=maxloc(f,dim=1)
        second=low
        do i=1,size(f)
            if (i==worst) cycle
            if (f(i)>=f(second)) second=i
        end do
    end subroutine order_simplex

end module statsmodels_innovations_mle
