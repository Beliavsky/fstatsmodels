! SPDX-License-Identifier: MIT
! Fixed-alpha NB2 generalized linear model with a log link.
! Based on the public mathematical specification of
! statsmodels.genmod.families.family.NegativeBinomial and GLM IRLS.
! This estimator does not estimate alpha.  It is distinct from NB2 discrete MLE.
module statsmodels_glm_negative_binomial
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, wls, add_constant
    use statsmodels_binary_margins, only: count_mean_marginal_effects, binary_marginal_effects_results
    implicit none
    private
    public :: glm_negative_binomial_log, glm_negative_binomial_results
    public :: glm_nb_loglike

    type :: glm_negative_binomial_results
        real(dp), allocatable :: params(:)            !! Fixed-effect coefficients (k)
        real(dp), allocatable :: cov_params(:,:)      !! Inverse expected Fisher information (k,k)
        real(dp), allocatable :: bse(:)               !! Coefficient standard errors (k)
        real(dp), allocatable :: zvalues(:)           !! Wald normal statistics (k)
        real(dp), allocatable :: pvalues(:)           !! Two-sided Wald normal p-values (k)
        real(dp), allocatable :: fittedvalues(:)      !! Fitted means mu, (n)
        real(dp), allocatable :: fitted_variance(:)   !! mu + alpha*mu**2 (n)
        real(dp), allocatable :: zero_probability(:)  !! Fitted P(Y=0), (n)
        real(dp), allocatable :: resid_response(:)    !! y - fitted mean (n)
        real(dp) :: alpha = 1.0_dp                   !! FIXED ancillary NB2 dispersion parameter
        real(dp) :: scale = 1.0_dp                   !! GLM scale fixed at one
        real(dp) :: llf = 0.0_dp                     !! Weighted NB2 log likelihood
        real(dp) :: deviance = 0.0_dp                !! Weighted NB2 deviance
        real(dp) :: pearson_chi2 = 0.0_dp            !! Weighted Pearson chi-square
        real(dp) :: aic = 0.0_dp                     !! -2*llf + 2*k, alpha NOT estimated
        real(dp) :: bic_llf = 0.0_dp                 !! -2*llf + log(sum(freq))*k
        integer :: nobs = 0                         !! Number of input rows
        integer :: df_resid = 0                     !! Sum of integer frequency weights - k
        integer :: iterations = 0                   !! Accepted IRLS iterations
        integer :: status = 1                       !! 0 success; 1 invalid input; 2 numerical failure
        logical :: converged = .false.              !! Whether IRLS converged
        logical :: inserted_intercept = .false.     !! Whether a leading one column was inserted
        character(len=180) :: message = 'Not fitted' !! Explanatory status
        real(dp), allocatable :: exog(:,:), offset(:) !! Training design and combined offset
    contains
        procedure :: get_margeff => glm_nb_marginal_effects
        procedure :: predict => glm_nb_predict
    end type glm_negative_binomial_results
contains
    function glm_nb_marginal_effects(self,x,at,method,dummy,count,atexog,alpha,offset,exposure) result(res)
        class(glm_negative_binomial_results), intent(in) :: self
        real(dp), intent(in), optional :: x(:,:), atexog(:,:), alpha, offset(:), exposure(:)
        character(len=*), intent(in), optional :: at, method
        logical, intent(in), optional :: dummy, count
        type(binary_marginal_effects_results) :: res
        real(dp), allocatable :: design(:,:), fixed(:)
        res%message='Need a successful NB fit and reference design'
        if (self%status/=0.or..not.allocated(self%params)) return
        if (present(x)) then
            design=x
        else if (allocated(self%exog)) then
            design=self%exog
        else
            return
        end if
        if (present(offset)) then
            fixed=offset
        else if (.not.present(exposure).and..not.present(x).and..not.present(atexog)) then
            if (allocated(self%offset)) fixed=self%offset
        end if
        res=count_mean_marginal_effects(self%params,design,self%cov_params,self%inserted_intercept, &
            at,method,dummy,count,atexog,alpha,fixed,exposure)
    end function glm_nb_marginal_effects

    function glm_negative_binomial_log(y,x,alpha,add_intercept,offset,exposure, &
                                       freq_weights,var_weights,max_iter,tol) result(fit)
        !! Fit a log-linked NB2 GLM with known alpha and scale fixed to 1.
        !! Unlike discrete NB2 regression, alpha is not estimated.
        real(dp), intent(in) :: y(:)                 !! Nonnegative integer count responses (n)
        real(dp), intent(in) :: x(:,:)               !! Design matrix (n,p), optionally without intercept
        real(dp), intent(in), optional :: alpha      !! Fixed alpha>0; default 1
        logical, intent(in), optional :: add_intercept !! Add constant if needed; default false
        real(dp), intent(in), optional :: offset(:)  !! Additive predictor offsets (n)
        real(dp), intent(in), optional :: exposure(:) !! Positive exposures (n); adds log(exposure)
        real(dp), intent(in), optional :: freq_weights(:) !! Positive integer replication weights (n)
        real(dp), intent(in), optional :: var_weights(:)  !! Positive analytic variance weights (n)
        integer, intent(in), optional :: max_iter    !! Maximum Fisher-scoring iterations; default 200
        real(dp), intent(in), optional :: tol        !! Relative coefficient tolerance; default 1e-10
        type(glm_negative_binomial_results) :: fit   !! Fitted coefficients and inference
        type(regression_results) :: stepfit
        real(dp), allocatable :: design(:,:), extra(:), freq(:), variance_weights(:), fw(:)
        real(dp), allocatable :: beta(:), proposal(:), eta(:), trial_eta(:), mu(:), trial_mu(:)
        real(dp), allocatable :: work_weight(:), work_y(:), direction(:)
        real(dp) :: a, tolerance, old_ll, trial_ll, factor, initial_y, max_score
        integer :: n,k,i,it,maxit,trial
        logical :: accept, add_const

        n=size(y)
        fit%nobs=n
        fit%message='Expected y(n), X(n,p), n>p>=1'
        if (n<3 .or. size(x,1)/=n .or. size(x,2)<1 .or. size(x,2)>=n) return
        fit%message='Nonfinite counts or regressors'
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        fit%message='NB2 GLM requires nonnegative integer counts'
        if (any(y<0.0_dp) .or. any(abs(y-anint(y))>0.0_dp)) return
        a=1.0_dp
        if (present(alpha)) a=alpha
        fit%message='NB2 GLM fixed alpha must be positive and finite'
        if (.not.ieee_is_finite(a)) return
        if (a<=0.0_dp) return
        fit%alpha=a
        allocate(extra(n),freq(n),variance_weights(n))
        extra=0.0_dp
        freq=1.0_dp
        variance_weights=1.0_dp
        if (present(offset)) then
            fit%message='Offset must be a finite vector of length n'
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            extra=extra+offset
        end if
        if (present(exposure)) then
            fit%message='Exposure must be finite, strictly positive, and length n'
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            extra=extra+log(exposure)
        end if
        if (present(freq_weights)) then
            fit%message='Frequency weights must be positive finite integers, length n'
            if (size(freq_weights)/=n) return
            if (.not.all(ieee_is_finite(freq_weights))) return
            if (any(freq_weights<=0.0_dp) .or. any(abs(freq_weights-anint(freq_weights))>0.0_dp)) return
            freq=freq_weights
        end if
        if (present(var_weights)) then
            fit%message='Variance weights must be finite and strictly positive, length n'
            if (size(var_weights)/=n) return
            if (.not.all(ieee_is_finite(var_weights))) return
            if (any(var_weights<=0.0_dp)) return
            variance_weights=var_weights
        end if
        fw=freq*variance_weights
        fit%message='Observation weights or offsets overflow'
        if (.not.all(ieee_is_finite(fw)) .or. .not.all(ieee_is_finite(extra))) return
        fit%message='All observed counts are zero (no finite intercept MLE)'
        if (all(y<=0.0_dp)) return
        add_const=.false.
        if (present(add_intercept)) add_const=add_intercept
        design=x
        if (add_const) design=add_constant(x)
        fit%inserted_intercept=size(design,2)>size(x,2)
        k=size(design,2)
        fit%message='Design must have fewer columns than rows and positive residual df'
        if (n<=k) return
        if (sum(freq)<=real(k,dp)) return
        fit%df_resid=nint(sum(freq))-k
        maxit=200
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-10_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter must be positive; tol must be finite and positive'
        if (maxit<1 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return

        ! Initialize by a weighted log-count regression with smoothed response.
        initial_y=sum(fw*y)/sum(fw)
        stepfit=wls(log(0.5_dp*(y+initial_y)+0.25_dp)-extra,design,fw)
        fit%message='Unable to initialize NB2 GLM; possibly rank-deficient predictors'
        if (stepfit%status/=0 .or. stepfit%rank/=k) return
        beta=stepfit%params
        allocate(eta(n),mu(n),work_weight(n),work_y(n))
        eta=matmul(design,beta)+extra
        fit%message='Initial log mean lies outside supported [-40,40] range'
        if (minval(eta)<-40.0_dp .or. maxval(eta)>40.0_dp) return
        mu=exp(eta)
        old_ll=glm_nb_loglike(y,mu,a,fw)
        fit%message='Initial NB2 likelihood is not finite'
        if (.not.ieee_is_finite(old_ll)) return

        do it=1,maxit
            work_weight=fw*mu/(1.0_dp+a*mu)
            work_y=eta+(y-mu)/mu-extra
            stepfit=wls(work_y,design,work_weight)
            fit%message='NB2 IRLS weighted solve is singular or failed'
            if (stepfit%status/=0 .or. stepfit%rank/=k) then
                fit%status=2
                return
            end if
            direction=stepfit%params-beta
            factor=1.0_dp
            accept=.false.
            do trial=1,45
                proposal=beta+factor*direction
                trial_eta=matmul(design,proposal)+extra
                if (minval(trial_eta)>=-40.0_dp .and. maxval(trial_eta)<=40.0_dp) then
                    trial_mu=exp(trial_eta)
                    trial_ll=glm_nb_loglike(y,trial_mu,a,fw)
                    if (ieee_is_finite(trial_ll)) then
                        if (trial_ll>=old_ll-1.0e-12_dp*max(1.0_dp,abs(old_ll))) then
                            accept=.true.
                            exit
                        end if
                    end if
                end if
                factor=0.5_dp*factor
            end do
            fit%message='NB2 IRLS line search failed'
            if (.not.accept) then
                fit%status=2
                return
            end if
            beta=proposal
            eta=trial_eta
            mu=trial_mu
            old_ll=trial_ll
            fit%iterations=it
            max_score=maxval(abs(matmul(transpose(design),fw*(y-mu)/(1.0_dp+a*mu))))
            if (maxval(abs(factor*direction))<=tolerance*(1.0_dp+maxval(abs(beta))) .and. &
                max_score<=1.0e-7_dp*max(1.0_dp,sum(fw))) then
                fit%converged=.true.
                exit
            end if
        end do
        fit%message='NB2 GLM did not converge before max_iter'
        if (.not.fit%converged) then
            fit%status=2
            return
        end if
        work_weight=fw*mu/(1.0_dp+a*mu)
        work_y=eta+(y-mu)/mu-extra
        stepfit=wls(work_y,design,work_weight)
        fit%message='NB2 final information matrix is singular'
        if (stepfit%status/=0 .or. stepfit%rank/=k) then
            fit%status=2
            return
        end if
        fit%exog=design
        fit%offset=extra
        fit%params=beta
        fit%cov_params=stepfit%normalized_cov_params
        fit%message='Final NB2 covariance matrix contains nonpositive diagonal'
        if (.not.all(ieee_is_finite(fit%cov_params)) .or. &
            any([(fit%cov_params(i,i)<=0.0_dp,i=1,k)])) then
            fit%status=2
            return
        end if
        fit%bse=sqrt([(fit%cov_params(i,i),i=1,k)])
        fit%zvalues=beta/fit%bse
        fit%pvalues=erfc(abs(fit%zvalues)/sqrt(2.0_dp))
        fit%fittedvalues=mu
        fit%fitted_variance=mu*(1.0_dp+a*mu)
        fit%zero_probability=exp(-log(1.0_dp+a*mu)/a)
        fit%resid_response=y-mu
        fit%llf=old_ll
        fit%pearson_chi2=sum(fw*(y-mu)**2/fit%fitted_variance)
        fit%deviance=glm_nb_deviance(y,mu,a,fw)
        fit%aic=-2.0_dp*fit%llf+2.0_dp*real(k,dp)
        fit%bic_llf=-2.0_dp*fit%llf+log(sum(freq))*real(k,dp)
        fit%status=0
        fit%message='OK'
    end function glm_negative_binomial_log

    pure function glm_nb_loglike(y,mu,alpha,weights) result(ll)
        !! Total fixed-alpha NB2 likelihood; weights are freq*var weights.
        real(dp), intent(in) :: y(:)                 !! Nonnegative counts (n)
        real(dp), intent(in) :: mu(:)                !! Strictly positive mean (n)
        real(dp), intent(in) :: alpha                !! Fixed alpha>0
        real(dp), intent(in), optional :: weights(:) !! Positive combined weights (n)
        real(dp) :: ll                             !! Weighted total log likelihood
        real(dp) :: a_inv, amu, logterm, term, w
        integer :: i
        ll=0.0_dp
        a_inv=1.0_dp/alpha
        do i=1,size(y)
            amu=alpha*mu(i)
            logterm=log(1.0_dp+amu)
            term=log_gamma(y(i)+a_inv)-log_gamma(a_inv)-log_gamma(y(i)+1.0_dp) &
                -a_inv*logterm
            if (y(i)>0.0_dp) term=term+y(i)*(log(amu)-logterm)
            w=1.0_dp
            if (present(weights)) w=weights(i)
            ll=ll+w*term
        end do
    end function glm_nb_loglike

    pure function glm_nb_deviance(y,mu,alpha,weights) result(dev)
        !! NB2 deviance with saturated mean y; alpha fixed.
        real(dp), intent(in) :: y(:)                 !! Counts (n)
        real(dp), intent(in) :: mu(:)                !! Predicted means (n)
        real(dp), intent(in) :: alpha                !! Fixed dispersion
        real(dp), intent(in) :: weights(:)           !! Combined positive weights (n)
        real(dp) :: dev
        real(dp) :: term
        integer :: i
        dev=0.0_dp
        do i=1,size(y)
            term=-(y(i)+1.0_dp/alpha)*log((1.0_dp+alpha*y(i))/(1.0_dp+alpha*mu(i)))
            if (y(i)>0.0_dp) term=term+y(i)*log(y(i)/mu(i))
            dev=dev+2.0_dp*weights(i)*term
        end do
    end function glm_nb_deviance

    function glm_nb_predict(self,xnew,offset,exposure,valid) result(mean)
        !! Predict E[Y|X] with the fitted log link, optionally including offsets/exposures.
        class(glm_negative_binomial_results), intent(in) :: self !! Fitted model
        real(dp), intent(in) :: xnew(:,:)            !! New design (m,p), with or without added intercept
        real(dp), intent(in), optional :: offset(:)  !! New additive offsets (m)
        real(dp), intent(in), optional :: exposure(:) !! New positive exposures (m)
        logical, intent(out), optional :: valid      !! True if input is valid and predictions computed
        real(dp), allocatable :: mean(:)             !! Predicted means (m); empty when invalid
        real(dp), allocatable :: eta(:)
        integer :: m,k
        if (present(valid)) valid=.false.
        allocate(mean(0))
        if (self%status/=0 .or. .not.allocated(self%params)) return
        m=size(xnew,1)
        k=size(self%params)
        if (.not.all(ieee_is_finite(xnew))) return
        if (self%inserted_intercept .and. size(xnew,2)==k-1) then
            eta=self%params(1)+matmul(xnew,self%params(2:))
        else if (size(xnew,2)==k) then
            eta=matmul(xnew,self%params)
        else
            return
        end if
        if (present(offset)) then
            if (size(offset)/=m) return
            if (.not.all(ieee_is_finite(offset))) return
            eta=eta+offset
        end if
        if (present(exposure)) then
            if (size(exposure)/=m) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            eta=eta+log(exposure)
        end if
        if (any(eta>40.0_dp) .or. any(eta< -40.0_dp)) return
        mean=exp(eta)
        if (present(valid)) valid=.true.
    end function glm_nb_predict
end module statsmodels_glm_negative_binomial
