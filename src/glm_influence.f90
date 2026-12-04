! SPDX-License-Identifier: MIT
! GLM one-step case-deletion diagnostics. Independent translation of the
! mathematical definitions in statsmodels.stats.outliers_influence.GLMInfluence
! and statsmodels.genmod.generalized_linear_model.GLMResults.get_influence.
! Python numerical reference: statsmodels 0.14.6 (BSD-3-Clause).
module statsmodels_glm_influence
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use scifort_incomplete_beta, only : betainc
    use statsmodels_binary_margins, only : glm_link_derivatives
    implicit none
    private
    public :: glm_influence, glm_influence_results
    public :: inverse_link, inverse_spd ! Internal helpers shared with general GLM score tests

    type :: glm_influence_results
        !! GLMInfluence one-step influence diagnostics for a fitted GLM.
        integer :: nobs = 0                       !! number of observations
        integer :: k_vars = 0                     !! number of fitted coefficients
        real(dp) :: df_resid = 0.0_dp              !! sum of frequency weights - k_vars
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

    function glm_influence(y, exog, params, family, scale, observed, offset, exposure, variance_power, cov_params, &
        link, link_power, nb_alpha, freq_weights, var_weights, n_trials, restricted) result(out)
        !! Translate statsmodels GLMResults.get_influence (one-step, no deletion refits).
        !! Exog must already contain any intercept, in the same order as params.
        !! All translated ordinary GLM links; binomial y is a proportion with
        !! optional trial counts. Weighted diagnostics follow GLMInfluence,
        !! not literal deletion of an entire frequency-weighted row.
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
        character(len=*), intent(in), optional :: link
        real(dp), intent(in), optional :: link_power, nb_alpha, freq_weights(:), var_weights(:), n_trials(:)
        logical, intent(in), optional :: restricted  !! Internal: fixed-coordinate diagnostics, use actual fitted offset
        type(glm_influence_results) :: out            !! fitted influence diagnostics / status
        real(dp), allocatable :: eta(:), mean(:), variance(:), derivative(:), expected_weight(:), weights(:)
        real(dp), allocatable :: information(:,:), info_expected(:,:), inv_information(:,:), covariance(:,:)
        real(dp), allocatable :: vector(:), raw_residual(:), weighted_design(:,:), fw(:), vw(:), nt(:), curv(:), dv(:)
        real(dp) :: phi, vpower, h, denominator, pred_var, base_eta, base_deriv, r, v, mean_val, dmu, a, lp, d2
        integer :: n, k, i, j, ierr
        logical :: obs, ok, restr
        character(len=24) :: fam, lnk

        restr=.false.
        if (present(restricted)) restr=restricted
        n = size(y)
        k = size(params)
        out%nobs=n
        out%k_vars=k
        out%df_resid=real(n-k,dp)
        fam=trim(adjustl(family))
        out%family=fam
        if (n < 3 .or. (k < 1 .and. .not.restr) .or. k >= n .or. size(exog,1) /= n .or. size(exog,2) /= k) then
            out%message='Need finite y(n), x(n,k), params(k), n>k>=1'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(exog)) .or. &
            .not.all(ieee_is_finite(params))) then
            out%message='Nonfinite response, design, or coefficients'
            return
        end if
        select case(fam)
        case('gaussian','binomial','poisson','gamma','inverse_gaussian','tweedie','negative_binomial')
        case default
            out%message='Unsupported GLM family or link'
            return
        end select
        lnk='log'
        if (fam=='binomial') lnk='logit'
        if (fam=='gaussian') lnk='ident'
        if (present(link)) lnk=trim(adjustl(link))
        select case(lnk)
        case('identity'); lnk='ident'
        case('inverse','inverse_power'); lnk='inv'
        case('inverse_squared'); lnk='invsq'
        case('cauchy'); lnk='cauchit'
        case('log-complement','log_complement'); lnk='logc'
        end select
        select case(fam)
        case('gaussian'); ok=lnk=='ident'.or.lnk=='log'.or.lnk=='inv'
        case('binomial')
            ok=lnk=='logit'.or.lnk=='probit'.or.lnk=='cloglog'.or.lnk=='loglog'.or. &
                lnk=='cauchit'.or.lnk=='ident'.or.lnk=='log'.or.lnk=='logc'
        case('poisson'); ok=lnk=='log'.or.lnk=='ident'.or.lnk=='sqrt'
        case('gamma'); ok=lnk=='log'.or.lnk=='ident'.or.lnk=='inv'
        case('inverse_gaussian'); ok=lnk=='log'.or.lnk=='ident'.or.lnk=='inv'.or.lnk=='invsq'
        case('negative_binomial')
            ok=lnk=='log'.or.lnk=='ident'.or.lnk=='cloglog'.or.lnk=='negative_binomial'.or. &
                lnk=='power'.or.lnk=='sqrt'.or.lnk=='inv'.or.lnk=='invsq'
        case('tweedie')
            ok=lnk=='log'.or.lnk=='ident'.or.lnk=='sqrt'.or.lnk=='inv'.or.lnk=='invsq'.or.lnk=='power'
        end select
        if (.not.ok) then
            out%message="Unsupported GLM family/link combination"
            return
        end if
        a=1.0_dp
        if (present(nb_alpha)) a=nb_alpha
        lp=0.0_dp
        if (present(link_power)) lp=link_power
        if (fam=='negative_binomial') then
            out%message='Negative-binomial alpha must be finite and positive'
            if (.not.ieee_is_finite(a).or.a<=0.0_dp) return
        end if
        if (lnk=='power') then
            out%message='Power-link exponent outside supported range'
            if (.not.ieee_is_finite(lp)) return
            if (fam=='negative_binomial') then
                if (abs(lp)<1.0e-6_dp.or.abs(lp)>10.0_dp) return
            else
                if (abs(lp)<0.01_dp.or.abs(lp)>4.0_dp) return
            end if
        end if
        out%message='Observation weights or trial counts must have length n'
        allocate(fw(n),vw(n),nt(n))
        fw=1.0_dp; vw=1.0_dp; nt=1.0_dp
        if (present(freq_weights)) then
            if (size(freq_weights)/=n) return
            fw=freq_weights
        end if
        if (present(var_weights)) then
            if (size(var_weights)/=n) return
            vw=var_weights
        end if
        if (present(n_trials)) then
            if (fam/='binomial'.or.size(n_trials)/=n) return
            nt=n_trials
        end if
        out%message='Invalid GLM observation weights or effective residual degrees of freedom'
        if (.not.all(ieee_is_finite(fw)).or..not.all(ieee_is_finite(vw)).or..not.all(ieee_is_finite(nt))) return
        if (any(fw<0.0_dp).or.any(vw<=0.0_dp).or.any(nt<=0.0_dp)) return
        out%df_resid=sum(fw)-real(k,dp)
        if (.not.ieee_is_finite(out%df_resid).or.out%df_resid<=0.0_dp) return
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
            if (size(exposure) /= n .or. lnk /= 'log' .or. fam == 'binomial') then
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
            if (vpower < 0.0_dp .or. vpower > 4.0_dp) then
                out%message='Tweedie exponent must lie in [0,4]'
                return
            end if
        end if
        obs=.true.
        if (present(observed)) obs=observed
        out%observed=obs
        allocate(eta(n),mean(n),variance(n),derivative(n),expected_weight(n),weights(n),raw_residual(n),curv(n),dv(n))
        eta=matmul(exog,params)
        if (present(offset)) eta=eta+offset
        if (present(exposure)) eta=eta+log(exposure)
        if (.not.all(ieee_is_finite(eta))) then
            out%message='Nonfinite linear predictor'
            return
        end if
        do i=1,n
            call inverse_link(eta(i),lnk,a,lp,mean_val,dmu,d2,ok)
            if (.not.ok) then
                out%message='Invalid GLM inverse-link predictor'
                return
            end if
            if (fam=='binomial') then
                if (mean_val<=0.0_dp.or.mean_val>=1.0_dp) then
                    out%message='Binomial fitted probability must be interior'
                    return
                end if
            else if (fam/='gaussian') then
                if (mean_val<=0.0_dp) then
                    out%message='GLM fitted mean must be positive'
                    return
                end if
            end if
            select case(fam)
            case('gaussian'); v=1.0_dp; dv(i)=0.0_dp
            case('binomial'); v=mean_val*(1.0_dp-mean_val); dv(i)=1.0_dp-2.0_dp*mean_val
            case('poisson'); v=mean_val; dv(i)=1.0_dp
            case('gamma'); v=mean_val**2; dv(i)=2.0_dp*mean_val
            case('inverse_gaussian'); v=mean_val**3; dv(i)=3.0_dp*mean_val**2
            case('tweedie'); v=mean_val**vpower; dv(i)=vpower*v/mean_val
            case('negative_binomial'); v=mean_val*(1.0_dp+a*mean_val); dv(i)=1.0_dp+2.0_dp*a*mean_val
            end select
            mean(i)=mean_val; variance(i)=v; derivative(i)=dmu; curv(i)=d2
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
        if ((fam == 'poisson'.or.fam=='negative_binomial') .and. any(y<0.0_dp)) then
            out%message='Count response must be nonnegative'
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
        if (fam /= 'poisson' .and. fam /= 'binomial' .and. fam/='negative_binomial') then
            phi=sum(fw*vw*nt*raw_residual**2/variance)/out%df_resid
        end if
        if (present(scale)) phi=scale
        if (.not.ieee_is_finite(phi) .or. phi <= 0.0_dp) then
            out%message='Dispersion scale must be finite and positive'
            return
        end if
        out%scale=phi
        expected_weight=fw*vw*nt*derivative**2/(variance*phi)
        weights=expected_weight
        if (obs) weights=expected_weight-fw*vw*nt*raw_residual/phi* &
            (curv/variance-dv*(derivative/variance)**2)
        if (.not.all(ieee_is_finite(weights)) .or. (k>0.and.any(weights < 0.0_dp))) then
            out%status=2
            out%message='Observed GLM Hessian has negative weights; try observed=.false.'
            return
        end if
        if (.not.all(ieee_is_finite(expected_weight)) .or. any(expected_weight<0.0_dp)) then
            out%status=2
            out%message='Invalid GLM expected information weights'
            return
        end if
        allocate(information(k,k),info_expected(k,k),inv_information(k,k),covariance(k,k), &
            vector(k),weighted_design(n,k))
        if (k>0) then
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
            if (k==0) then
                out%hat_matrix_diag(i)=0.0_dp
                out%resid_studentized(i)=raw_residual(i)*sqrt(vw(i)*nt(i)/(phi*variance(i)))
                out%cooks_distance(i)=ieee_value(0.0_dp,ieee_quiet_nan)
                out%cooks_pvalue(i)=ieee_value(0.0_dp,ieee_quiet_nan)
                out%d_linpred(i)=0.0_dp; out%d_fittedvalues(i)=0.0_dp
                out%d_linpred_scaled(i)=ieee_value(0.0_dp,ieee_quiet_nan)
                out%d_fittedvalues_scaled(i)=ieee_value(0.0_dp,ieee_quiet_nan)
                cycle
            end if
            vector=matmul(inv_information,exog(i,:))
            h=weights(i)*dot_product(exog(i,:),vector)
            if (.not.ieee_is_finite(h) .or. h < -1.0e-10_dp .or. h>=1.0_dp-1.0e-12_dp) then
                out%status=2
                out%message='Undefined influence statistics: hat diagonal not in [0,1)'
                return
            end if
            h=max(0.0_dp,h)
            denominator=1.0_dp-h
            r=raw_residual(i)*sqrt(vw(i)*nt(i)/(phi*variance(i)))
            out%hat_matrix_diag(i)=h
            out%resid_studentized(i)=r/sqrt(denominator)
            out%cooks_distance(i)=r**2*h/(real(k,dp)*denominator**2)
            out%cooks_pvalue(i)=betainc(0.5_dp*out%df_resid,0.5_dp*real(k,dp), &
                out%df_resid/(out%df_resid+real(k,dp)*out%cooks_distance(i)))
            out%d_params(i,:)=sqrt(weights(i))*vector*r/denominator
            out%dfbetas(i,:)=out%d_params(i,:)/out%bse
            out%params_one(i,:)=params-out%d_params(i,:)
            out%d_linpred(i)=dot_product(exog(i,:),out%d_params(i,:))
            pred_var=dot_product(exog(i,:),matmul(covariance,exog(i,:)))
            ! A fixed predictor has no uncertainty and its standardized change
            ! is undefined, but the other diagnostics remain meaningful.
            if (restr.and.all(exog(i,:)==0.0_dp)) then
                out%d_linpred_scaled(i)=ieee_value(0.0_dp,ieee_quiet_nan)
                out%d_fittedvalues(i)=0.0_dp
                out%d_fittedvalues_scaled(i)=ieee_value(0.0_dp,ieee_quiet_nan)
                cycle
            end if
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
            if (restr) then
                ! The reduced-model offset includes the fixed coefficient
                ! contribution; dropping it can even leave the link domain.
                base_deriv=derivative(i); ok=.true.
            else
                base_eta=dot_product(exog(i,:),params)
                call inverse_link(base_eta,lnk,a,lp,mean_val,base_deriv,d2,ok)
            end if
            if (.not.ok.or.base_deriv==0.0_dp) then
                out%status=2
                out%message='Undefined response-prediction standard error'
                return
            end if
            out%d_fittedvalues_scaled(i)=out%d_fittedvalues(i)/(abs(base_deriv)*sqrt(pred_var))
        end do
        if (.not.all(ieee_is_finite(out%d_params)) .or. .not.all(ieee_is_finite(out%resid_studentized)) .or. &
            .not.all(ieee_is_finite(out%dfbetas)) .or. .not.all(ieee_is_finite(out%d_fittedvalues))) then
            out%status=2
            out%message='Nonfinite GLM case-deletion diagnostics'
            return
        end if
        if (k>0) then
            if (.not.all(ieee_is_finite(out%cooks_distance)).or..not.all(ieee_is_finite(out%cooks_pvalue))) then
                out%status=2; out%message='Nonfinite Cook diagnostics'; return
            end if
            do i=1,n
                if (restr.and.all(exog(i,:)==0.0_dp)) cycle
                if (.not.ieee_is_finite(out%d_linpred_scaled(i)).or..not.ieee_is_finite(out%d_fittedvalues_scaled(i))) then
                    out%status=2; out%message='Nonfinite standardized prediction change'; return
                end if
            end do
        end if
        out%status=0
        out%message='ok'
    end function glm_influence

    pure subroutine inverse_link(eta,link,a,lp,mu,d1,d2,ok)
        real(dp), intent(in) :: eta,a,lp
        character(len=*), intent(in) :: link
        real(dp), intent(out) :: mu,d1,d2
        logical, intent(out) :: ok
        ok=.false.; mu=0.0_dp; d1=0.0_dp; d2=0.0_dp
        if (.not.ieee_is_finite(eta)) return
        select case(link)
        case('log','logit','probit','cloglog','loglog','logc','negative_binomial')
            if (abs(eta)>600.0_dp) return
        end select
        select case(link)
        case('inv')
            if (eta==0.0_dp) return
            mu=1.0_dp/eta; d1=-mu*mu; d2=-2.0_dp*mu*d1
        case('negative_binomial','logc')
            if (eta>=0.0_dp) return
            call glm_link_derivatives(eta,link,.false.,mu,d1,d2,a,lp)
        case('power','invsq','sqrt')
            if (eta<=0.0_dp) return
            call glm_link_derivatives(eta,link,.false.,mu,d1,d2,a,lp)
        case default
            call glm_link_derivatives(eta,link,.false.,mu,d1,d2,a,lp)
        end select
        ok=ieee_is_finite(mu).and.ieee_is_finite(d1).and.ieee_is_finite(d2).and.d1/=0.0_dp
    end subroutine inverse_link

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
