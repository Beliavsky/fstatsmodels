! SPDX-License-Identifier: MIT
! Instrumental-variable two-stage least squares and generalized method of moments.
! Independent Fortran 2008 implementation of the algorithms used in
! statsmodels.sandbox.regression.gmm (IV2SLS, LinearIVGMM, and IVGMM).
module statsmodels_iv_gmm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: small = 1.0e-13_dp
    public :: iv2sls_fit, linear_ivgmm_fit, ivgmm_fit, iv_gmm_results, iv_prediction_callback

    abstract interface
        subroutine iv_prediction_callback(beta, x, predicted)
            import :: dp
            real(dp), intent(in) :: beta(:)       !! Parameter vector, (k)
            real(dp), intent(in) :: x(:,:)        !! Model covariates, (n,p)
            real(dp), intent(out) :: predicted(:) !! Predicted observations, (n)
        end subroutine iv_prediction_callback
    end interface

    type :: iv_gmm_results
        !! Fitted linear or nonlinear IV/GMM estimator.
        real(dp), allocatable :: params(:)            !! Coefficients, (k)
        real(dp), allocatable :: bse(:)               !! Sandwich or conventional standard errors, (k)
        real(dp), allocatable :: cov_params(:,:)      !! Parameter covariance, (k,k)
        real(dp), allocatable :: tvalues(:)           !! Coefficient / bse, (k)
        real(dp), allocatable :: pvalues(:)           !! Two-sided normal approximation, (k)
        real(dp), allocatable :: fittedvalues(:)      !! Fitted observations, (n)
        real(dp), allocatable :: resid(:)             !! y - fittedvalues, (n)
        real(dp), allocatable :: moments(:)           !! Sample mean of instruments times errors, (l)
        real(dp), allocatable :: weight_matrix(:,:)   !! Weight used for final estimation, (l,l)
        real(dp), allocatable :: moment_cov(:,:)      !! Estimated moment long-run covariance, (l,l)
        real(dp) :: objective = 0.0_dp               !! n*g'W*g (also J statistic for optimal GMM)
        real(dp) :: j_stat = 0.0_dp                  !! Hansen J when overidentified and optimal weighted
        real(dp) :: j_pvalue = 1.0_dp                !! chi-square upper-tail probability
        real(dp) :: ssr = 0.0_dp                     !! Residual sum of squares
        integer :: nobs = 0                         !! Number of observations
        integer :: k_params = 0                     !! Number of parameters
        integer :: k_instruments = 0                !! Number of instruments
        integer :: df_resid = 0                     !! nobs - k_params
        integer :: df_j = 0                         !! k_instruments - k_params
        integer :: iterations = 0                   !! Total nonlinear optimizer iterations
        integer :: nstep = 0                        !! Number of GMM weighting stages
        integer :: status = 1                       !! 0 success; otherwise inspect message
        logical :: converged = .false.              !! Optimizer converged
        logical :: j_test_valid = .false.           !! True for feasible efficient GMM, df_j>0
        character(len=16) :: method = ''             !! 'IV2SLS', 'LinearIVGMM', 'IVGMM'
        character(len=16) :: weight_method = ''      !! 'HC0', 'HC1', 'HAC', or 'iid'
        character(len=200) :: message = 'Not fitted'
    contains
        procedure :: predict => iv_predict
        procedure :: predict_nonlinear => iv_predict_nonlinear
    end type iv_gmm_results

contains

    function iv2sls_fit(y, x, z, cov_type, hac_lags) result(res)
        !! IV2SLS; x includes ALL regressors, z includes exogenous regressors.
        real(dp), intent(in) :: y(:)                  !! Dependent variable, (n)
        real(dp), intent(in) :: x(:,:)                !! Regressors including intercept, (n,k)
        real(dp), intent(in) :: z(:,:)                !! Full instrument matrix, (n,l), l>=k
        character(len=*), intent(in), optional :: cov_type !! 'nonrobust' default, HC0, HC1, HAC
        integer, intent(in), optional :: hac_lags     !! Bartlett HAC lags, 0 <= lag < n
        type(iv_gmm_results) :: res
        real(dp), allocatable :: w(:,:), beta(:), fitted(:), d(:,:), s(:,:)
        integer :: n,k,l,lag
        logical :: ok
        character(len=16) :: ct

        call validate_data(y,x,z,res)
        if (res%status/=0) return
        n=size(y); k=size(x,2); l=size(z,2)
        ct='nonrobust'
        if (present(cov_type)) ct=trim(cov_type)
        lag=0
        if (present(hac_lags)) lag=hac_lags
        if ((ct/='nonrobust'.and.ct/='HC0'.and.ct/='HC1'.and.ct/='HAC') .or. &
            (ct=='HAC'.and.(lag<0.or.lag>=n))) then
            res%status=1
            res%message='Invalid covariance type or HAC bandwidth'
            return
        end if
        call initial_weight(z,w,ok)
        if (.not.ok) then
            res%status=2
            res%message='Rank-deficient instrument matrix'
            return
        end if
        call linear_weighted_estimate(y,x,z,w,beta,ok)
        if (.not.ok) then
            res%status=2
            res%message='Regressors not identified by instruments'
            return
        end if
        fitted=matmul(x,beta)
        d=matmul(transpose(z),x)/real(n,dp)
        if (ct=='nonrobust') then
            call moment_covariance(y-fitted,z,'iid',0,.false.,s,ok)
        else
            call moment_covariance(y-fitted,z,ct,lag,.false.,s,ok,k)
        end if
        if (.not.ok) then
            res%status=2
            res%message='Unable to calculate moment covariance'
            return
        end if
        call complete_result(res,y,z,beta,fitted,d,w,s,ct,1,.false.,ok)
        if (.not.ok) return
        if (ct=='nonrobust') then
            ! statsmodels.IV2SLS uses SSR / (n-k), not SSR/n.
            res%cov_params=res%cov_params*real(n,dp)/real(n-k,dp)
            call update_inference(res)
        end if
        res%method='IV2SLS'
        res%converged=.true.
        res%message='OK'
    end function iv2sls_fit

    function linear_ivgmm_fit(y, x, z, nstep, weight_method, hac_lags, centered, &
                               weight_matrix, tol) result(res)
        !! Closed-form efficient/iterated linear GMM, with optional first-stage W.
        real(dp), intent(in) :: y(:)                !! Dependent variable, (n)
        real(dp), intent(in) :: x(:,:)              !! Design matrix, (n,k)
        real(dp), intent(in) :: z(:,:)              !! Instruments, (n,l), l>=k
        integer, intent(in), optional :: nstep      !! Number of reweightings: 1=one-step; default 2
        character(len=*), intent(in), optional :: weight_method !! HC0 (default), HC1, HAC, iid
        integer, intent(in), optional :: hac_lags   !! HAC Bartlett lags (default 0)
        logical, intent(in), optional :: centered   !! Center each instrument moment (default false)
        real(dp), intent(in), optional :: weight_matrix(:,:) !! Initial positive definite W, (l,l)
        real(dp), intent(in), optional :: tol        !! Parameter convergence tolerance, default 1e-8
        type(iv_gmm_results) :: res
        real(dp), allocatable :: w(:,:),s(:,:),beta(:),old_beta(:),d(:,:),fitted(:),neww(:,:)
        integer :: it,ns,n,lag
        real(dp) :: tolerance
        logical :: ok,isc
        character(len=16) :: wm

        call validate_data(y,x,z,res)
        if (res%status/=0) return
        n=size(y)
        call options_gmm(n,nstep,weight_method,hac_lags,centered,tol,ns,wm,lag,isc,tolerance,res)
        if (res%status/=0) return
        call setup_weight(z,weight_matrix,w,ok)
        if (.not.ok) then
            res%status=2
            res%message='Initial GMM weight or instrument Gram matrix is singular'
            return
        end if
        allocate(old_beta(size(x,2)))
        old_beta=huge(1.0_dp)
        do it=1,ns
            call linear_weighted_estimate(y,x,z,w,beta,ok)
            if (.not.ok) exit
            if (it==ns) exit
            call moment_covariance(y-matmul(x,beta),z,wm,lag,isc,s,ok,size(x,2))
            if (.not.ok) exit
            call inverse_spd(s,neww,ok)
            if (.not.ok) exit
            if (it>=3 .and. maxval(abs(beta-old_beta))<=tolerance*(1.0_dp+maxval(abs(beta)))) exit
            old_beta=beta
            w=neww
        end do
        if (.not.ok) then
            res%status=2
            res%message='GMM iteration failed (rank or moment covariance)'
            return
        end if
        fitted=matmul(x,beta)
        d=matmul(transpose(z),x)/real(n,dp)
        call moment_covariance(y-fitted,z,wm,lag,isc,s,ok,size(beta))
        if (.not.ok) then
            res%status=2
            res%message='Final GMM moment covariance failed'
            return
        end if
        call complete_result(res,y,z,beta,fitted,d,w,s,wm,it,it>=2,ok)
        if (.not.ok) return
        res%method='LinearIVGMM'
        res%converged=.true.
        res%message='OK'
    end function linear_ivgmm_fit

    function ivgmm_fit(y,x,z,start_params,predictor,nstep,weight_method,hac_lags,centered, &
                       weight_matrix,max_iter,tol) result(res)
        !! Nonlinear IVGMM, numerical differentiation and damped Gauss-Newton.
        !! The user-supplied predictor must implement yhat=f(beta,x).
        real(dp), intent(in) :: y(:)                      !! Dependent variable, (n)
        real(dp), intent(in) :: x(:,:)                    !! Model covariates, (n,p)
        real(dp), intent(in) :: z(:,:)                    !! Instruments, (n,l)
        real(dp), intent(in) :: start_params(:)           !! Starting coefficient values, (k)
        procedure(iv_prediction_callback) :: predictor    !! Computes predicted response for beta
        integer, intent(in), optional :: nstep            !! GMM stages, 1 or more; default 2
        character(len=*), intent(in), optional :: weight_method !! HC0,HC1,HAC,iid
        integer, intent(in), optional :: hac_lags         !! Bartlett lags (default zero)
        logical, intent(in), optional :: centered         !! Center moments by column (default false)
        real(dp), intent(in), optional :: weight_matrix(:,:) !! Starting W (l,l)
        integer, intent(in), optional :: max_iter          !! Optimizer iterations/stage, default 100
        real(dp), intent(in), optional :: tol              !! Parameter convergence, default 1e-8
        type(iv_gmm_results) :: res
        real(dp), allocatable :: w(:,:),s(:,:),beta(:),d(:,:),fitted(:),neww(:,:),jac(:,:)
        integer :: n,ns,it,niters,lim,lag,its
        real(dp) :: tolerance
        logical :: ok,isc,conv
        character(len=16) :: wm

        call validate_data(y,x,z,res,.true.,size(start_params))
        if (res%status/=0) return
        if (.not.all(ieee_is_finite(start_params))) then
            res%status=1
            res%message='Nonfinite start_params'
            return
        end if
        n=size(y)
        call options_gmm(n,nstep,weight_method,hac_lags,centered,tol,ns,wm,lag,isc,tolerance,res)
        if (res%status/=0) return
        lim=100
        if (present(max_iter)) lim=max_iter
        if (lim<1) then
            res%status=1
            res%message='max_iter must be positive'
            return
        end if
        call setup_weight(z,weight_matrix,w,ok)
        if (.not.ok) then
            res%status=2
            res%message='Initial GMM weight matrix is singular'
            return
        end if
        beta=start_params
        niters=0
        conv=.false.
        do it=1,ns
            call nonlinear_optimize(y,x,z,w,predictor,beta,tolerance,lim,conv,its,ok)
            niters=niters+its
            if (.not.ok) exit
            if (it==ns) exit
            allocate(fitted(n))
            call predictor(beta,x,fitted)
            if (.not.all(ieee_is_finite(fitted))) then
                ok=.false.
                exit
            end if
            call moment_covariance(y-fitted,z,wm,lag,isc,s,ok,size(beta))
            if (.not.ok) exit
            call inverse_spd(s,neww,ok)
            if (.not.ok) exit
            w=neww
            deallocate(fitted)
        end do
        if (.not.ok) then
            res%status=2
            res%message='Nonlinear IVGMM optimization or weighting failed'
            return
        end if
        if (allocated(fitted)) deallocate(fitted)
        allocate(fitted(n))
        call predictor(beta,x,fitted)
        call numeric_moment_jacobian(y,x,z,beta,predictor,jac,ok)
        if (.not.ok) then
            res%status=2
            res%message='Nonfinite or singular nonlinear moment gradient'
            return
        end if
        d=-jac
        call moment_covariance(y-fitted,z,wm,lag,isc,s,ok,size(beta))
        if (.not.ok) then
            res%status=2
            res%message='Final IVGMM moment covariance failed'
            return
        end if
        call complete_result(res,y,z,beta,fitted,d,w,s,wm,it,it>=2,ok)
        if (.not.ok) return
        res%method='IVGMM'
        res%iterations=niters
        res%converged=conv
        res%message='OK'
        if (.not.conv) res%message='GMM fit evaluated, nonlinear optimizer not converged'
    end function ivgmm_fit

    subroutine moment_from_callback(y,x,z,beta,predictor,g,ok)
        real(dp), intent(in) :: y(:)                      !! Dependent observations, (n)
        real(dp), intent(in) :: x(:,:)                    !! Predictor covariates, (n,p)
        real(dp), intent(in) :: z(:,:)                    !! Instrument matrix, (n,l)
        real(dp), intent(in) :: beta(:)                   !! Nonlinear coefficients, (k)
        procedure(iv_prediction_callback) :: predictor   !! Model prediction callback
        real(dp), allocatable, intent(out) :: g(:)       !! Mean instrument moments, (l)
        logical, intent(out) :: ok                        !! Finite prediction/moments
        real(dp) :: fitted(size(y))
        call predictor(beta,x,fitted)
        ok=all(ieee_is_finite(fitted))
        if (.not.ok) return
        g=matmul(transpose(z),y-fitted)/real(size(y),dp)
        ok=all(ieee_is_finite(g))
    end subroutine moment_from_callback

    subroutine numeric_moment_jacobian(y,x,z,beta,predictor,jac,ok)
        !! Central differences of the mean moment function.
        real(dp), intent(in) :: y(:)                      !! Dependent variable
        real(dp), intent(in) :: x(:,:)                    !! Covariates
        real(dp), intent(in) :: z(:,:)                    !! Instruments
        real(dp), intent(in) :: beta(:)                   !! Evaluation coefficients
        procedure(iv_prediction_callback) :: predictor   !! Nonlinear response callback
        real(dp), allocatable, intent(out) :: jac(:,:)   !! dg/d(beta), (l,k)
        logical, intent(out) :: ok                        !! Finite perturbation evaluations
        real(dp), allocatable :: v(:),gp(:),gm(:)
        real(dp) :: h
        integer :: j
        v=beta
        allocate(jac(size(z,2),size(beta)))
        do j=1,size(beta)
            h=1.0e-5_dp*max(1.0_dp,abs(beta(j)))
            v(j)=beta(j)+h
            call moment_from_callback(y,x,z,v,predictor,gp,ok)
            if (.not.ok) return
            v(j)=beta(j)-h
            call moment_from_callback(y,x,z,v,predictor,gm,ok)
            if (.not.ok) return
            jac(:,j)=(gp-gm)/(2.0_dp*h)
            v(j)=beta(j)
        end do
    end subroutine numeric_moment_jacobian

    subroutine nonlinear_optimize(y,x,z,w,predictor,beta,tol,max_iter,converged,iterations,ok)
        !! Damped Gauss-Newton minimization of n*g(beta)' W g(beta).
        real(dp), intent(in) :: y(:)                     !! Dependent variable
        real(dp), intent(in) :: x(:,:)                   !! Regressors/independent covariates
        real(dp), intent(in) :: z(:,:)                   !! Instrument matrix
        real(dp), intent(in) :: w(:,:)                   !! Fixed positive-definite GMM weight
        procedure(iv_prediction_callback) :: predictor  !! Nonlinear regression callback
        real(dp), intent(inout) :: beta(:)               !! Initial and fitted coefficients
        real(dp), intent(in) :: tol                      !! Relative stopping threshold
        integer, intent(in) :: max_iter                  !! Maximum optimizer iterations
        logical, intent(out) :: converged               !! Reached stopping criterion
        integer, intent(out) :: iterations              !! Number of attempted iterations
        logical, intent(out) :: ok                       !! All numerical operations valid
        real(dp), allocatable :: g(:),gc(:),jac(:,:),a(:,:),b(:),stepvec(:,:),candidate(:)
        real(dp) :: obj,newobj,alpha,gradnorm
        integer :: it,trial
        logical :: accepted
        converged=.false.
        iterations=0
        ok=.true.
        do it=1,max_iter
            iterations=it
            call moment_from_callback(y,x,z,beta,predictor,g,ok)
            if (.not.ok) return
            call numeric_moment_jacobian(y,x,z,beta,predictor,jac,ok)
            if (.not.ok) return
            obj=dot_product(g,matmul(w,g))
            b=matmul(transpose(jac),matmul(w,g))
            gradnorm=maxval(abs(b))
            if (gradnorm<tol*max(1.0_dp,abs(obj))) then
                converged=.true.
                return
            end if
            a=matmul(transpose(jac),matmul(w,jac))
            call solve_spd(a,reshape(-b,[size(b),1]),stepvec,ok)
            if (.not.ok) return
            alpha=1.0_dp
            accepted=.false.
            do trial=1,30
                candidate=beta+alpha*stepvec(:,1)
                call moment_from_callback(y,x,z,candidate,predictor,gc,ok)
                if (ok) then
                    newobj=dot_product(gc,matmul(w,gc))
                    if (newobj<obj) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=alpha*0.5_dp
            end do
            ok=.true.
            if (.not.accepted) then
                converged=gradnorm<1.0e-5_dp
                return
            end if
            beta=candidate
            if (maxval(abs(alpha*stepvec(:,1)))<tol*(1.0_dp+maxval(abs(beta)))) then
                converged=.true.
                return
            end if
        end do
    end subroutine nonlinear_optimize

    function iv_predict(this, xnew) result(yhat)
        class(iv_gmm_results), intent(in) :: this     !! Fitted result
        real(dp), intent(in) :: xnew(:,:)             !! Exogenous design, (nnew,k)
        real(dp), allocatable :: yhat(:)              !! Fitted linear response
        if (.not.allocated(this%params)) then
            allocate(yhat(0))
        else if (this%method=='IVGMM') then
            ! The nonlinear callback is required for predictions.
            allocate(yhat(0))
        else if (size(xnew,2)/=size(this%params)) then
            allocate(yhat(0))
        else
            yhat=matmul(xnew,this%params)
        end if
    end function iv_predict

    function iv_predict_nonlinear(this, xnew, predictor) result(yhat)
        !! Evaluate a nonlinear IVGMM fit using the original model callback.
        class(iv_gmm_results), intent(in) :: this     !! Estimated nonlinear GMM model
        real(dp), intent(in) :: xnew(:,:)             !! Prediction covariates, (nnew,p)
        procedure(iv_prediction_callback) :: predictor !! User's nonlinear prediction function
        real(dp), allocatable :: yhat(:)             !! Nonlinear predictions, (nnew)
        if (.not.allocated(this%params)) then
            allocate(yhat(0))
            return
        end if
        allocate(yhat(size(xnew,1)))
        call predictor(this%params,xnew,yhat)
    end function iv_predict_nonlinear

    subroutine validate_data(y,x,z,res,nonlinear,npar)
        real(dp), intent(in) :: y(:)                   !! Dependent values, (n)
        real(dp), intent(in) :: x(:,:)                 !! Regressors/covariates, (n,p)
        real(dp), intent(in) :: z(:,:)                 !! Instruments, (n,l)
        type(iv_gmm_results), intent(inout) :: res   !! Status/dimensions updated
        logical, intent(in), optional :: nonlinear   !! Permit p different from parameter count
        integer, intent(in), optional :: npar        !! Nonlinear parameter count
        integer :: n,k,l
        logical :: nl
        n=size(y); l=size(z,2); k=size(x,2)
        nl=.false.
        if (present(nonlinear)) nl=nonlinear
        if (present(npar)) k=npar
        res%nobs=n; res%k_params=k; res%k_instruments=l
        res%df_resid=n-k; res%df_j=l-k
        res%status=1
        res%message='Invalid instrument or regressor dimensions'
        if (n<=max(1,k) .or. l<k .or. l>=n .or. k<1) return
        if (size(x,1)/=n .or. size(z,1)/=n) return
        if (.not.nl .and. size(x,2)/=k) return
        res%message='y, x, and z must be finite'
        if (.not.all(ieee_is_finite(y))) return
        if (.not.all(ieee_is_finite(x))) return
        if (.not.all(ieee_is_finite(z))) return
        res%status=0
        res%message='OK'
    end subroutine validate_data

    subroutine options_gmm(n,nstep,weight_method,hac_lags,centered,tol,ns,wm,lag,isc,tolerance,res)
        integer, intent(in) :: n                    !! Observations
        integer, intent(in), optional :: nstep      !! Requested weight stages
        character(len=*), intent(in), optional :: weight_method !! HC0, HC1, HAC, iid
        integer, intent(in), optional :: hac_lags   !! Bartlett bandwidth
        logical, intent(in), optional :: centered   !! Center moments
        real(dp), intent(in), optional :: tol        !! Parameter stopping threshold
        integer, intent(out) :: ns                   !! Resolved stages
        character(len=16), intent(out) :: wm         !! Resolved weighting method
        integer, intent(out) :: lag                  !! Resolved bandwidth
        logical, intent(out) :: isc                 !! Resolved centering flag
        real(dp), intent(out) :: tolerance          !! Resolved convergence tolerance
        type(iv_gmm_results), intent(inout) :: res  !! Error reporting
        ns=2; lag=0; wm='HC0'; isc=.false.; tolerance=1.0e-8_dp
        if (present(nstep)) ns=nstep
        if (present(weight_method)) wm=trim(weight_method)
        if (present(hac_lags)) lag=hac_lags
        if (present(centered)) isc=centered
        if (present(tol)) tolerance=tol
        if (ns<1 .or. ns>30 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp .or. &
            (wm/='HC0'.and.wm/='HC1'.and.wm/='HAC'.and.wm/='iid') .or. &
            (wm=='HAC'.and.(lag<0.or.lag>=n))) then
            res%status=1
            res%message='Invalid GMM iteration/weight/bandwidth/tolerance option'
        end if
    end subroutine options_gmm

    subroutine setup_weight(z, weight_matrix, w, ok)
        real(dp), intent(in) :: z(:,:)                       !! Instruments, (n,l)
        real(dp), intent(in), optional :: weight_matrix(:,:) !! Optional initial W, (l,l)
        real(dp), allocatable, intent(out) :: w(:,:)         !! Inverse instrument Gram or supplied W
        logical, intent(out) :: ok                          !! SPD condition
        if (present(weight_matrix)) then
            ok=.false.
            if (size(weight_matrix,1)/=size(z,2).or.size(weight_matrix,2)/=size(z,2)) return
            if (.not.all(ieee_is_finite(weight_matrix))) return
            call check_spd(weight_matrix,ok)
            if (ok) w=weight_matrix
        else
            call initial_weight(z,w,ok)
        end if
    end subroutine setup_weight

    subroutine initial_weight(z,w,ok)
        real(dp), intent(in) :: z(:,:)              !! Instrument matrix, (n,l)
        real(dp), allocatable, intent(out) :: w(:,:) !! inverse(Z'Z/n), (l,l)
        logical, intent(out) :: ok                  !! full-column-rank Z
        real(dp), allocatable :: zz(:,:)
        zz=matmul(transpose(z),z)/real(size(z,1),dp)
        call inverse_spd(zz,w,ok)
    end subroutine initial_weight

    subroutine linear_weighted_estimate(y,x,z,w,beta,ok)
        real(dp), intent(in) :: y(:)                !! Response (n)
        real(dp), intent(in) :: x(:,:)              !! Regressors (n,k)
        real(dp), intent(in) :: z(:,:)              !! Instruments (n,l)
        real(dp), intent(in) :: w(:,:)              !! GMM weight (l,l)
        real(dp), allocatable, intent(out) :: beta(:) !! Parameters (k)
        logical, intent(out) :: ok                  !! Numerical identification
        real(dp), allocatable :: d(:,:),zy(:),a(:,:),rhs(:)
        integer :: n
        n=size(y)
        d=matmul(transpose(z),x)/real(n,dp)
        zy=matmul(transpose(z),y)/real(n,dp)
        a=matmul(transpose(d),matmul(w,d))
        rhs=matmul(transpose(d),matmul(w,zy))
        block
            real(dp), allocatable :: sol(:,:)
            call solve_spd(a,reshape(rhs,[size(rhs),1]),sol,ok)
            if (ok) beta=sol(:,1)
        end block
    end subroutine linear_weighted_estimate

    subroutine moment_covariance(u,z,method,lag,centered,s,ok,k_params)
        real(dp), intent(in) :: u(:)           !! Regression errors, (n)
        real(dp), intent(in) :: z(:,:)         !! Instruments, (n,l)
        character(len=*), intent(in) :: method !! HC0,HC1,HAC,iid
        integer, intent(in) :: lag             !! Bartlett HAC lags
        logical, intent(in) :: centered        !! Center each moment column
        real(dp), allocatable, intent(out) :: s(:,:) !! Estimated long-run covariance, (l,l)
        logical, intent(out) :: ok
        integer, intent(in), optional :: k_params !! Effective regression parameter count
        real(dp), allocatable :: v(:,:), c(:,:)
        real(dp) :: fac
        integer :: n,k,l,npar
        n=size(u); l=size(z,2)
        npar=l
        if (present(k_params)) npar=k_params
        ok=.false.
        if (n<=0.or.size(z,1)/=n) return
        if (method=='iid') then
            s=(sum(u*u)/real(n,dp)) * matmul(transpose(z),z)/real(n,dp)
        else
            v=z*spread(u,dim=2,ncopies=l)
            if (centered) v=v-spread(sum(v,dim=1)/real(n,dp),dim=1,ncopies=n)
            s=matmul(transpose(v),v)/real(n,dp)
            if (method=='HAC') then
                do k=1,lag
                    fac=(1.0_dp-real(k,dp)/real(lag+1,dp))/real(n,dp)
                    c=matmul(transpose(v(k+1:n,:)),v(1:n-k,:))
                    s=s+fac*(c+transpose(c))
                end do
            end if
            if (method=='HC1') then
                if (n<=npar) return
                s=s*real(n,dp)/real(n-npar,dp)
            end if
        end if
        s=0.5_dp*(s+transpose(s))
        ok=all(ieee_is_finite(s))
    end subroutine moment_covariance

    subroutine complete_result(res,y,z,beta,fitted,d,w,s,wm,nsteps,valid_j,ok)
        type(iv_gmm_results), intent(inout) :: res !! Result to populate
        real(dp), intent(in) :: y(:)              !! Response (n)
        real(dp), intent(in) :: z(:,:)            !! Instruments (n,l)
        real(dp), intent(in) :: beta(:)           !! Final parameter vector (k)
        real(dp), intent(in) :: fitted(:)         !! Fitted means (n)
        real(dp), intent(in) :: d(:,:)            !! Negative sample moment gradient (l,k)
        real(dp), intent(in) :: w(:,:)            !! Estimation weight (l,l)
        real(dp), intent(in) :: s(:,:)            !! Final moment covariance (l,l)
        character(len=*), intent(in) :: wm        !! Weight type
        integer, intent(in) :: nsteps            !! Number of stages
        logical, intent(in) :: valid_j           !! Valid efficient GMM J test
        logical, intent(out) :: ok               !! Invertible GMM information
        real(dp), allocatable :: info(:,:),ib(:,:),middle(:,:),tmp(:,:)
        integer :: n
        n=size(y)
        res%params=beta
        res%resid=y-fitted
        res%fittedvalues=fitted
        res%moments=matmul(transpose(z),res%resid)/real(n,dp)
        res%weight_matrix=w
        res%moment_cov=s
        res%ssr=sum(res%resid*res%resid)
        res%objective=real(n,dp)*dot_product(res%moments,matmul(w,res%moments))
        res%j_stat=res%objective
        res%j_test_valid=valid_j.and.res%df_j>0
        res%j_pvalue=1.0_dp
        if (res%j_test_valid) res%j_pvalue=gamma_upper_reg(0.5_dp*real(res%df_j,dp),0.5_dp*res%j_stat)
        res%nstep=nsteps
        res%weight_method=wm
        info=matmul(transpose(d),matmul(w,d))
        call inverse_spd(info,ib,ok)
        if (.not.ok) then
            res%status=2
            res%message='Singular GMM moment-gradient information matrix'
            return
        end if
        tmp=matmul(w,matmul(s,w))
        middle=matmul(transpose(d),matmul(tmp,d))
        res%cov_params=matmul(ib,matmul(middle,ib))/real(n,dp)
        res%cov_params=0.5_dp*(res%cov_params+transpose(res%cov_params))
        res%status=0
        call update_inference(res)
    end subroutine complete_result

    subroutine update_inference(res)
        type(iv_gmm_results), intent(inout) :: res !! Fitted results to update
        integer :: j,k
        real(dp) :: nan
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        k=size(res%params)
        if (allocated(res%bse)) deallocate(res%bse)
        if (allocated(res%tvalues)) deallocate(res%tvalues)
        if (allocated(res%pvalues)) deallocate(res%pvalues)
        allocate(res%bse(k),res%tvalues(k),res%pvalues(k))
        do j=1,k
            res%bse(j)=sqrt(max(0.0_dp,res%cov_params(j,j)))
            res%tvalues(j)=nan
            res%pvalues(j)=nan
            if (res%bse(j)>0.0_dp) then
                res%tvalues(j)=res%params(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%tvalues(j))/sqrt(2.0_dp))
            end if
        end do
    end subroutine update_inference

    subroutine check_spd(a,ok)
        real(dp), intent(in) :: a(:,:)    !! Square candidate SPD matrix
        logical, intent(out) :: ok       !! True if sufficiently positive definite
        real(dp), allocatable :: c(:,:),scale(:)
        call cholesky_scaled(a,c,scale,ok)
    end subroutine check_spd

    subroutine inverse_spd(a,ainv,ok)
        real(dp), intent(in) :: a(:,:)                    !! Symmetric positive definite matrix
        real(dp), allocatable, intent(out) :: ainv(:,:)    !! Inverse matrix
        logical, intent(out) :: ok                        !! Numerical success
        real(dp), allocatable :: b(:,:),eye(:,:)
        integer :: n,i
        n=size(a,1)
        allocate(eye(n,n))
        eye=0.0_dp
        do i=1,n
            eye(i,i)=1.0_dp
        end do
        call solve_spd(a,eye,b,ok)
        if (ok) ainv=0.5_dp*(b+transpose(b))
    end subroutine inverse_spd

    subroutine solve_spd(a,b,tmp,ok)
        !! Diagonally scaled Cholesky solve; no external LAPACK dependency.
        real(dp), intent(in) :: a(:,:)                  !! Positive definite A (n,n)
        real(dp), intent(in) :: b(:,:)                  !! Right-hand matrix B (n,nrhs)
        real(dp), allocatable, intent(out) :: tmp(:,:)  !! Solution A^-1 B
        logical, intent(out) :: ok                      !! Numerical success
        real(dp), allocatable :: c(:,:),scale(:),v(:,:),sol(:,:)
        integer :: n,nrhs,i,j
        call cholesky_scaled(a,c,scale,ok)
        if (.not.ok) return
        n=size(a,1)
        if (size(b,1)/=n) then
            ok=.false.
            return
        end if
        nrhs=size(b,2)
        allocate(v(n,nrhs),sol(n,nrhs),tmp(n,nrhs))
        do j=1,nrhs
            do i=1,n
                v(i,j)=b(i,j)/scale(i)
            end do
            do i=1,n
                if (i>1) v(i,j)=v(i,j)-dot_product(c(i,1:i-1),v(1:i-1,j))
                v(i,j)=v(i,j)/c(i,i)
            end do
            do i=n,1,-1
                sol(i,j)=v(i,j)
                if (i<n) sol(i,j)=sol(i,j)-dot_product(c(i+1:n,i),sol(i+1:n,j))
                sol(i,j)=sol(i,j)/c(i,i)
            end do
            tmp(:,j)=sol(:,j)/scale
        end do
        ok=all(ieee_is_finite(tmp))
    end subroutine solve_spd

    subroutine cholesky_scaled(a,c,scale,ok)
        real(dp), intent(in) :: a(:,:)                   !! Symmetric matrix, (n,n)
        real(dp), allocatable, intent(out) :: c(:,:)     !! Lower triangular Cholesky of scaled A
        real(dp), allocatable, intent(out) :: scale(:)   !! Square roots of the diagonal of A
        logical, intent(out) :: ok                       !! SPD/rank status
        integer :: n,i,j
        real(dp) :: diag,elem
        n=size(a,1)
        ok=.false.
        if (n<1.or.size(a,2)/=n) return
        if (.not.all(ieee_is_finite(a))) return
        if (any(abs(a-transpose(a))>1.0e-10_dp*max(1.0_dp,maxval(abs(a))))) return
        allocate(c(n,n),scale(n))
        c=0.0_dp
        do i=1,n
            if (a(i,i)<=0.0_dp) return
            scale(i)=sqrt(a(i,i))
        end do
        do i=1,n
            do j=1,i-1
                elem=a(i,j)/(scale(i)*scale(j))
                if (j>1) elem=elem-dot_product(c(i,1:j-1),c(j,1:j-1))
                c(i,j)=elem/c(j,j)
            end do
            diag=1.0_dp-sum(c(i,1:i-1)**2)
            if (diag<small) return
            c(i,i)=sqrt(diag)
        end do
        ok=.true.
    end subroutine cholesky_scaled

    real(dp) function gamma_upper_reg(a,x) result(q)
        !! Regularized upper incomplete gamma, to compute Hansen J p-values.
        real(dp), intent(in) :: a !! Shape > 0
        real(dp), intent(in) :: x !! Nonnegative argument
        real(dp) :: ap,s,del,b,c,d,h,an,lng
        integer :: i
        real(dp), parameter :: tiny=1.0e-300_dp, epsilon=1.0e-13_dp
        if (a<=0.0_dp.or.x<0.0_dp) then
            q=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        if (x<=0.0_dp) then
            q=1.0_dp
            return
        end if
        lng=log_gamma(a)
        if (x<a+1.0_dp) then
            ap=a; s=1.0_dp/a; del=s
            do i=1,1000
                ap=ap+1.0_dp
                del=del*x/ap
                s=s+del
                if (abs(del)<=epsilon*abs(s)) exit
            end do
            q=max(0.0_dp,min(1.0_dp,1.0_dp-s*exp(-x+a*log(x)-lng)))
        else
            b=x+1.0_dp-a; c=1.0_dp/tiny; d=1.0_dp/max(b,tiny); h=d
            do i=1,1000
                an=-real(i,dp)*(real(i,dp)-a)
                b=b+2.0_dp
                d=an*d+b
                if (abs(d)<tiny) d=tiny
                c=b+an/c
                if (abs(c)<tiny) c=tiny
                d=1.0_dp/d
                del=d*c
                h=h*del
                if (abs(del-1.0_dp)<epsilon) exit
            end do
            q=max(0.0_dp,min(1.0_dp,h*exp(-x+a*log(x)-lng)))
        end if
    end function gamma_upper_reg

end module statsmodels_iv_gmm
