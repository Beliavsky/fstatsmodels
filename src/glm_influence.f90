! SPDX-License-Identifier: MIT
! GLM one-step case-deletion diagnostics. Independent translation of the
! mathematical definitions in statsmodels.stats.outliers_influence.GLMInfluence
! and statsmodels.genmod.generalized_linear_model.GLMResults.get_influence.
! Python numerical reference: statsmodels 0.14.6 (BSD-3-Clause).
module statsmodels_glm_influence
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use scifort_incomplete_beta, only : betainc
    implicit none
    private
    public :: glm_influence, glm_influence_results

    type :: glm_influence_results
        !! GLMInfluence one-step influence diagnostics for an unweighted GLM.
        integer :: nobs = 0                       !! number of observations
        integer :: k_vars = 0                     !! number of fitted coefficients
        integer :: df_resid = 0                   !! nobs - k_vars
        integer :: status = 1                     !! 0 success, 1 bad input, 2 singular/unstable
        character(len=160) :: message = 'Not evaluated' !! success/failure description
        character(len=24) :: family = ''           !! gaussian, binomial, poisson, gamma, inverse_gaussian, tweedie
        real(dp) :: scale = 0.0_dp                !! dispersion used for Pearson standardization
        logical :: observed = .true.              !! observed rather than expected curvature
        real(dp), allocatable :: fitted_mean(:)   !! conditional mean at each observation (n)
        real(dp), allocatable :: weights(:)       !! GLM Hessian weights including scale (n)
        real(dp), allocatable :: cov_params(:,:)  !! expected Fisher covariance (k,k)
        real(dp), allocatable :: bse(:)           !! full-model parameter standard errors (k)
        real(dp), allocatable :: hat_matrix_diag(:) !! GLM generalized leverage (n)
        real(dp), allocatable :: resid_studentized(:) !! standardized Pearson residual (n)
        real(dp), allocatable :: cooks_distance(:) !! Cook's distance (n)
        real(dp), allocatable :: cooks_pvalue(:)  !! approximate F(k,n-k) upper tails (n)
        real(dp), allocatable :: d_params(:,:)    !! one-step deletion coefficient change (n,k)
        real(dp), allocatable :: dfbetas(:,:)     !! d_params / bse (n,k)
        real(dp), allocatable :: params_one(:,:)  !! params - d_params (n,k)
        real(dp), allocatable :: d_linpred(:)     !! linear predictor change (n)
        real(dp), allocatable :: d_linpred_scaled(:) !! standardized linear predictor change (n)
        real(dp), allocatable :: d_fittedvalues(:) !! response prediction change (n)
        real(dp), allocatable :: d_fittedvalues_scaled(:) !! standardized mean change (n)
    end type glm_influence_results

contains

    function glm_influence(y, exog, params, family, scale, observed, offset, exposure, variance_power, cov_params) result(out)
        !! Translate statsmodels GLMResults.get_influence (one-step, no deletion refits).
        !! Exog must already contain any intercept, in the same order as params.
        !! Unweighted Bernoulli logit, Poisson log, Gaussian identity, Gamma log,
        !! inverse-Gaussian log and Tweedie log (1 < variance_power < 2).
        real(dp), intent(in) :: y(:)                 !! observations, shape (n)
        real(dp), intent(in) :: exog(:,:)            !! full-rank design, shape (n,k)
        real(dp), intent(in) :: params(:)            !! previously fitted coefficients, shape (k)
        character(len=*), intent(in) :: family      !! 'gaussian','binomial','poisson','gamma','inverse_gaussian','tweedie'
        real(dp), intent(in), optional :: scale      !! GLM dispersion, default Pearson estimate (1 for Poisson/binomial)
        logical, intent(in), optional :: observed    !! use observed Hessian for influence, default true
        real(dp), intent(in), optional :: offset(:)  !! additive linear-predictor offset, shape (n)
        real(dp), intent(in), optional :: exposure(:) !! positive exposure, shape (n), log link only
        real(dp), intent(in), optional :: variance_power !! Tweedie variance exponent (default 1.5)
        real(dp), intent(in), optional :: cov_params(:,:) !! optional fitted coefficient covariance (k,k)
        type(glm_influence_results) :: out            !! fitted influence diagnostics / status
        real(dp), allocatable :: eta(:), mean(:), variance(:), derivative(:), expected_weight(:), weights(:)
        real(dp), allocatable :: information(:,:), info_expected(:,:), inv_information(:,:), covariance(:,:)
        real(dp), allocatable :: vector(:), raw_residual(:), weighted_design(:,:)
        real(dp) :: phi, vpower, h, denominator, pred_var, eta_val, base_eta, base_deriv, r, v, mean_val, dmu
        integer :: n, k, i, j, ierr
        logical :: obs
        character(len=24) :: fam

        n = size(y)
        k = size(params)
        out%nobs=n
        out%k_vars=k
        out%df_resid=n-k
        fam=trim(adjustl(family))
        out%family=fam
        if (n < 3 .or. k < 1 .or. k >= n .or. size(exog,1) /= n .or. size(exog,2) /= k) then
            out%message='Need finite y(n), x(n,k), params(k), n>k>=1'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(exog)) .or. &
            .not.all(ieee_is_finite(params))) then
            out%message='Nonfinite response, design, or coefficients'
            return
        end if
        select case(fam)
        case('gaussian','binomial','poisson','gamma','inverse_gaussian','tweedie')
        case default
            out%message='Unsupported GLM family or link'
            return
        end select
        if (present(offset)) then
            if (size(offset) /= n) then
                out%message='Offset must have length n'
                return
            end if
            if (.not.all(ieee_is_finite(offset))) then
                out%message='Offset must be finite'
                return
            end if
        end if
        if (present(exposure)) then
            if (size(exposure) /= n .or. fam == 'gaussian' .or. fam == 'binomial') then
                out%message='Exposure requires log link and length n'
                return
            end if
            if (.not.all(ieee_is_finite(exposure))) then
                out%message='Exposure must be finite'
                return
            end if
            if (any(exposure <= 0.0_dp)) then
                out%message='Exposure must be strictly positive'
                return
            end if
        end if
        vpower=1.5_dp
        if (present(variance_power)) vpower=variance_power
        if (fam == 'tweedie') then
            if (.not.ieee_is_finite(vpower)) then
                out%message='Tweedie variance exponent must be finite'
                return
            end if
            if (vpower <= 1.0_dp .or. vpower >= 2.0_dp) then
                out%message='Tweedie exponent must lie strictly between 1 and 2'
                return
            end if
        end if
        obs=.true.
        if (present(observed)) obs=observed
        out%observed=obs
        allocate(eta(n),mean(n),variance(n),derivative(n),expected_weight(n),weights(n),raw_residual(n))
        eta=matmul(exog,params)
        if (present(offset)) eta=eta+offset
        if (present(exposure)) eta=eta+log(exposure)
        if (.not.all(ieee_is_finite(eta))) then
            out%message='Nonfinite linear predictor'
            return
        end if
        do i=1,n
            eta_val=eta(i)
            v=0.0_dp
            select case(fam)
            case('gaussian')
                mean_val=eta_val
                v=1.0_dp
                dmu=1.0_dp
            case('binomial')
                if (eta_val >= 0.0_dp) then
                    mean_val=1.0_dp/(1.0_dp+exp(-eta_val))
                else
                    mean_val=exp(eta_val)/(1.0_dp+exp(eta_val))
                end if
                v=mean_val*(1.0_dp-mean_val)
                dmu=v
            case default
                if (eta_val > 600.0_dp .or. eta_val < -600.0_dp) then
                    out%message='Log-link predictor outside safe exponent range'
                    return
                end if
                mean_val=exp(eta_val)
                dmu=mean_val
                select case(fam)
                case('poisson')
                    v=mean_val
                case('gamma')
                    v=mean_val**2
                case('inverse_gaussian')
                    v=mean_val**3
                case('tweedie')
                    v=mean_val**vpower
                end select
            end select
            mean(i)=mean_val
            variance(i)=v
            derivative(i)=dmu
        end do
        if (.not.all(ieee_is_finite(mean)) .or. .not.all(ieee_is_finite(variance)) .or. &
            any(variance <= 0.0_dp)) then
            out%message='Nonfinite or nonpositive GLM variance'
            return
        end if
        if (fam == 'binomial' .and. (any(y<0.0_dp) .or. any(y>1.0_dp))) then
            out%message='Bernoulli response must lie in [0,1]'
            return
        end if
        if (fam == 'poisson' .and. any(y<0.0_dp)) then
            out%message='Poisson response must be nonnegative'
            return
        end if
        if ((fam == 'gamma' .or. fam == 'inverse_gaussian') .and. any(y <= 0.0_dp)) then
            out%message='Gamma/inverse-Gaussian response must be positive'
            return
        end if
        if (fam == 'tweedie' .and. any(y < 0.0_dp)) then
            out%message='Tweedie response must be nonnegative'
            return
        end if
        raw_residual=y-mean
        phi=1.0_dp
        if (fam /= 'poisson' .and. fam /= 'binomial') then
            phi=sum(raw_residual**2/variance)/real(n-k,dp)
        end if
        if (present(scale)) phi=scale
        if (.not.ieee_is_finite(phi) .or. phi <= 0.0_dp) then
            out%message='Dispersion scale must be finite and positive'
            return
        end if
        out%scale=phi
        expected_weight=derivative**2/(variance*phi)
        weights=expected_weight
        if (obs) then
            select case(fam)
            case('gamma')
                weights=expected_weight*(y/mean)
            case('inverse_gaussian')
                weights=expected_weight*(2.0_dp*y/mean-1.0_dp)
            case('tweedie')
                weights=expected_weight*((2.0_dp-vpower)+(vpower-1.0_dp)*y/mean)
            end select
        end if
        if (.not.all(ieee_is_finite(weights)) .or. any(weights <= 0.0_dp)) then
            out%status=2
            out%message='Observed GLM Hessian has nonpositive weights; try observed=.false.'
            return
        end if
        if (.not.all(ieee_is_finite(expected_weight)) .or. any(expected_weight<=0.0_dp)) then
            out%status=2
            out%message='Invalid GLM expected information weights'
            return
        end if
        allocate(information(k,k),info_expected(k,k),inv_information(k,k),covariance(k,k), &
            vector(k),weighted_design(n,k))
        do j=1,k
            weighted_design(:,j)=sqrt(weights)*exog(:,j)
        end do
        information=matmul(transpose(weighted_design),weighted_design)
        call inverse_spd(information, inv_information, ierr)
        if (ierr/=0) then
            out%status=2
            out%message='Singular or nonpositive GLM observed information'
            return
        end if
        do j=1,k
            weighted_design(:,j)=sqrt(expected_weight)*exog(:,j)
        end do
        info_expected=matmul(transpose(weighted_design),weighted_design)
        call inverse_spd(info_expected,covariance,ierr)
        if (ierr/=0) then
            out%status=2
            out%message='Singular or nonpositive GLM expected information'
            return
        end if
        if (present(cov_params)) then
            if (size(cov_params,1)/=k .or. size(cov_params,2)/=k) then
                out%message='Provided covariance must be k by k'
                return
            end if
            if (.not.all(ieee_is_finite(cov_params))) then
                out%message='Provided covariance must be finite'
                return
            end if
            covariance=cov_params
        end if
        do j=1,k
            if (.not.ieee_is_finite(covariance(j,j)) .or. covariance(j,j) <= 0.0_dp) then
                out%status=2
                out%message='Coefficient variance must be finite and positive'
                return
            end if
        end do
        allocate(out%fitted_mean(n),out%weights(n),out%cov_params(k,k),out%bse(k), &
            out%hat_matrix_diag(n),out%resid_studentized(n),out%cooks_distance(n),out%cooks_pvalue(n), &
            out%d_params(n,k),out%dfbetas(n,k),out%params_one(n,k), &
            out%d_linpred(n),out%d_linpred_scaled(n),out%d_fittedvalues(n),out%d_fittedvalues_scaled(n))
        out%fitted_mean=mean
        out%weights=weights
        out%cov_params=covariance
        do j=1,k
            out%bse(j)=sqrt(covariance(j,j))
        end do
        do i=1,n
            vector=matmul(inv_information,exog(i,:))
            h=weights(i)*dot_product(exog(i,:),vector)
            if (.not.ieee_is_finite(h) .or. h < -1.0e-10_dp .or. h>=1.0_dp-1.0e-12_dp) then
                out%status=2
                out%message='Undefined influence statistics: hat diagonal not in [0,1)'
                return
            end if
            h=max(0.0_dp,h)
            denominator=1.0_dp-h
            r=raw_residual(i)/sqrt(phi*variance(i))
            out%hat_matrix_diag(i)=h
            out%resid_studentized(i)=r/sqrt(denominator)
            out%cooks_distance(i)=r**2*h/(real(k,dp)*denominator**2)
            out%cooks_pvalue(i)=betainc(0.5_dp*real(n-k,dp),0.5_dp*real(k,dp), &
                real(n-k,dp)/(real(n-k,dp)+real(k,dp)*out%cooks_distance(i)))
            out%d_params(i,:)=sqrt(weights(i))*vector*r/denominator
            out%dfbetas(i,:)=out%d_params(i,:)/out%bse
            out%params_one(i,:)=params-out%d_params(i,:)
            out%d_linpred(i)=dot_product(exog(i,:),out%d_params(i,:))
            pred_var=dot_product(exog(i,:),matmul(covariance,exog(i,:)))
            if (.not.ieee_is_finite(pred_var) .or. pred_var <= 0.0_dp) then
                out%status=2
                out%message='Undefined linear-prediction standard error'
                return
            end if
            out%d_linpred_scaled(i)=out%d_linpred(i)/sqrt(pred_var)
            out%d_fittedvalues(i)=derivative(i)*out%d_linpred(i)
            ! Match statsmodels 0.14 GLMInfluence: d_fittedvalues uses the
            ! fitted mean (including model offset/exposure), but the implicit
            ! results.get_prediction() call in its standard-error divisor
            ! defaults to prediction without either extra term.
            base_eta=dot_product(exog(i,:),params)
            if (fam=='gaussian') then
                base_deriv=1.0_dp
            else if (fam=='binomial') then
                if (base_eta>=0.0_dp) then
                    base_deriv=1.0_dp/(1.0_dp+exp(-base_eta))
                else
                    base_deriv=exp(base_eta)/(1.0_dp+exp(base_eta))
                end if
                base_deriv=base_deriv*(1.0_dp-base_deriv)
            else
                base_deriv=exp(base_eta)
            end if
            if (.not.ieee_is_finite(base_deriv) .or. base_deriv <= 0.0_dp) then
                out%status=2
                out%message='Undefined response-prediction standard error'
                return
            end if
            out%d_fittedvalues_scaled(i)=out%d_fittedvalues(i)/(base_deriv*sqrt(pred_var))
        end do
        if (.not.all(ieee_is_finite(out%cooks_distance)) .or. &
            .not.all(ieee_is_finite(out%d_params)) .or. .not.all(ieee_is_finite(out%d_linpred_scaled))) then
            out%status=2
            out%message='Nonfinite GLM case-deletion diagnostics'
            return
        end if
        out%status=0
        out%message='ok'
    end function glm_influence

    subroutine inverse_spd(a, inverse, status)
        !! Invert a positive-definite information matrix by Cholesky solves.
        real(dp), intent(in) :: a(:,:)       !! symmetric SPD matrix, shape (k,k)
        real(dp), intent(out) :: inverse(:,:) !! inverse covariance, shape (k,k)
        integer, intent(out) :: status       !! zero for positive definite
        real(dp), allocatable :: lower(:,:), rhs(:), tmp(:), x(:)
        integer :: n, j, i
        status=1
        inverse=0.0_dp
        n=size(a,1)
        if (n < 1 .or. size(a,2)/=n .or. size(inverse,1)/=n .or. size(inverse,2)/=n) return
        allocate(lower(n,n),rhs(n),tmp(n),x(n))
        call cholesky_lower(a,lower,status)
        if (status/=linalg_status_success) return
        do j=1,n
            rhs=0.0_dp
            rhs(j)=1.0_dp
            call solve_lower(lower,rhs,tmp,status)
            if (status/=linalg_status_success) return
            do i=n,1,-1
                x(i)=(tmp(i)-dot_product(lower(i+1:n,i),x(i+1:n)))/lower(i,i)
            end do
            inverse(:,j)=x
        end do
        inverse=0.5_dp*(inverse+transpose(inverse))
        if (.not.all(ieee_is_finite(inverse))) status=1
    end subroutine inverse_spd
end module statsmodels_glm_influence
