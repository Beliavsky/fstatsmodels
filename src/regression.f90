! SPDX-License-Identifier: MIT
! Array-oriented OLS/WLS estimates in the spirit of statsmodels.regression.
module statsmodels_regression
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : linalg_status_success
    use scifort_linalg_svd, only : svd, pinv
    use scifort_incomplete_beta, only : betainc
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_normal, only : normal_ppf
    use scifort_student_t, only : t_ppf, t_sf
    implicit none
    private
    integer, parameter :: dp = real64
    public :: regression_results, hypothesis_results, ols, wls, add_constant
    public :: cluster_jackknife_linear

    type :: hypothesis_results
        !! Results of linear coefficient tests R beta = q.
        real(dp) :: statistic = 0.0_dp      !! t, F or chi-square test statistic
        real(dp) :: pvalue = 0.0_dp         !! reference distribution survival probability
        real(dp) :: effect = 0.0_dp         !! R beta (for a single restriction)
        real(dp) :: sd = 0.0_dp             !! standard deviation of effect (single restriction)
        integer :: df_num = 0              !! number of independent restrictions
        integer :: df_denom = 0            !! residual degrees of freedom for t/F
        integer :: status = 1              !! zero when test successfully computed
        character(len=12) :: distribution = '' !! 't', 'normal', 'F', 'chi2'
        character(len=160) :: message = 'Not tested'
    end type hypothesis_results

    type :: regression_results
        !! Results for least squares. Covariances and degrees of freedom
        !! reflect the numerical rank of the weighted design matrix.
        real(dp), allocatable :: params(:)           !! regression coefficients (k)
        real(dp), allocatable :: bse(:)              !! coefficient standard errors (k)
        real(dp), allocatable :: tvalues(:)          !! coefficient / standard error (k)
        real(dp), allocatable :: pvalues(:)          !! two-sided t or normal p-values (k)
        real(dp), allocatable :: cov_params(:,:)     !! coefficient covariance (k,k)
        real(dp), allocatable :: fittedvalues(:)     !! fitted means (n)
        real(dp), allocatable :: resid(:)            !! unweighted residuals (n)
        real(dp), allocatable :: exog(:,:)          !! fitted design matrix (n,k) for diagnostics
        real(dp), allocatable :: normalized_cov_params(:,:) !! pseudoinverse(X'WX) (k,k)
        real(dp) :: ssr = 0.0_dp                     !! weighted sum of squared residuals
        real(dp) :: centered_tss = 0.0_dp            !! weighted, centered total SS
        real(dp) :: scale = 0.0_dp                   !! SSR / (n - rank)
        real(dp) :: rsquared = 0.0_dp                !! centered or uncentered R squared
        real(dp) :: rsquared_adj = 0.0_dp            !! rank-adjusted R squared
        real(dp) :: fvalue = 0.0_dp                  !! F for joint slopes, if defined
        real(dp) :: f_pvalue = 0.0_dp                !! F survival function
        real(dp) :: llf = 0.0_dp                     !! Gaussian maximized loglikelihood
        real(dp) :: aic = 0.0_dp                     !! -2*LL + 2*rank
        real(dp) :: bic = 0.0_dp                     !! -2*LL + log(n)*rank
        integer :: nobs = 0                         !! number of input observations
        integer :: rank = 0                         !! SVD rank of whitened X
        integer :: df_model = 0                     !! rank - k_constant
        integer :: df_resid = 0                     !! nobs - rank
        integer :: k_constant = 0                   !! 1 when constant is in span(X)
        integer :: status = 1                       !! 0 success, otherwise invalid inputs
        logical :: inserted_intercept = .false.     !! did fit prepend a column of ones?
        logical :: use_t = .true.                   !! t for p-values and confidence intervals
        character(len=12) :: cov_type = 'nonrobust'  !! nonrobust, HC0-3, HAC or cluster jackknife
        character(len=160) :: message = 'Not fitted'
        real(dp), allocatable :: weights(:)         !! WLS weights; absent for OLS
        integer :: n_clusters = 0                  !! distinct groups for CRV3 / cluster-jk
        integer :: df_resid_inference = 0          !! adjusted inference df; 0 means df_resid
    contains
        procedure :: predict => regression_predict
        procedure :: conf_int => regression_conf_int
        procedure :: t_test => regression_t_test
        procedure :: f_test => regression_f_test
        procedure :: wald_test => regression_wald_test
    end type regression_results

contains

    function add_constant(x) result(design)
        !! Prepend ones, except when X already contains a nonzero constant column.
        real(dp), intent(in) :: x(:,:) !! predictor matrix, shape (n,k)
        real(dp), allocatable :: design(:,:) !! shape (n,k) or (n,k+1)
        if (has_constant_column(x)) then
            design = x
        else
            allocate(design(size(x,1), size(x,2)+1))
            design(:,1) = 1.0_dp
            design(:,2:) = x
        end if
    end function add_constant

    function ols(y, x, add_intercept, cov_type, hac_lags, use_t, hac_correction, &
                 groups, use_correction, df_correction) result(res)
        !! Like sm.OLS(y, X).fit(...); no constant is included by default.
        real(dp), intent(in) :: y(:)                !! dependent observations, n
        real(dp), intent(in) :: x(:,:)              !! design matrix, (n,k)
        logical, intent(in), optional :: add_intercept !! prepend ones when needed (default F)
        character(len=*), intent(in), optional :: cov_type !! nonrobust/HC0/HC1/HC2/HC3/HAC
        integer, intent(in), optional :: hac_lags    !! HAC Bartlett bandwidth, >=0
        logical, intent(in), optional :: use_t       !! use Student t inference (default nonrobust)
        logical, intent(in), optional :: hac_correction !! HAC n/(n-k) correction (default F)
        integer, intent(in), optional :: groups(:) !! one cluster label per observation
        logical, intent(in), optional :: use_correction !! jackknife (G-1)/G factor (default true)
        logical, intent(in), optional :: df_correction !! use G-1 inference df (default true)
        type(regression_results) :: res
        call fit_linear(y, x, res, add_intercept=add_intercept, cov_type=cov_type, &
                        hac_lags=hac_lags, use_t=use_t, hac_correction=hac_correction, &
                        groups=groups, use_correction=use_correction, df_correction=df_correction)
    end function ols

    function wls(y, x, weights, add_intercept, cov_type, hac_lags, use_t, hac_correction, &
                 groups, use_correction, df_correction) result(res)
        !! Like sm.WLS(y, X, weights=w).fit(); w is proportional to 1/variance.
        real(dp), intent(in) :: y(:)                !! dependent observations, n
        real(dp), intent(in) :: x(:,:)              !! design matrix, (n,k)
        real(dp), intent(in) :: weights(:)          !! strictly positive weights, n
        logical, intent(in), optional :: add_intercept !! prepend ones when needed
        character(len=*), intent(in), optional :: cov_type !! covariance estimator
        integer, intent(in), optional :: hac_lags    !! HAC Bartlett bandwidth
        logical, intent(in), optional :: use_t       !! use Student t reference distribution
        logical, intent(in), optional :: hac_correction !! HAC correction
        integer, intent(in), optional :: groups(:) !! one cluster label per observation
        logical, intent(in), optional :: use_correction !! jackknife (G-1)/G factor (default true)
        logical, intent(in), optional :: df_correction !! use G-1 inference df (default true)
        type(regression_results) :: res
        call fit_linear(y, x, res, weights=weights, add_intercept=add_intercept, &
                        cov_type=cov_type, hac_lags=hac_lags, use_t=use_t, &
                        hac_correction=hac_correction, groups=groups, &
                        use_correction=use_correction, df_correction=df_correction)
    end function wls

    subroutine fit_linear(y, x, res, weights, add_intercept, cov_type, hac_lags, use_t, hac_correction, &
                          groups, use_correction, df_correction)
        real(dp), intent(in) :: y(:)                   !! dependent observations, n
        real(dp), intent(in) :: x(:,:)                 !! predictors, (n,k)
        type(regression_results), intent(out) :: res  !! regression result object
        real(dp), intent(in), optional :: weights(:)  !! WLS weights, n
        logical, intent(in), optional :: add_intercept !! include intercept (default false)
        character(len=*), intent(in), optional :: cov_type !! covariance estimator
        integer, intent(in), optional :: hac_lags       !! HAC lags (if cov_type HAC)
        logical, intent(in), optional :: use_t          !! reference distribution override
        logical, intent(in), optional :: hac_correction !! HAC small-sample correction
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: use_correction
        logical, intent(in), optional :: df_correction
        real(dp), allocatable :: design(:,:), whitened(:,:), yw(:), w(:), jack_cov(:,:)
        real(dp), allocatable :: u(:,:), s(:), vt(:,:), rawscore(:,:), meat(:,:)
        real(dp), allocatable :: beta(:), ip(:,:), uproj(:), h(:), v(:), cov_slopes(:,:), cov_slopes_inv(:,:)
        real(dp), allocatable :: fs(:), fu(:,:), fv(:,:)
        real(dp) :: tol, nan, scale_factor, tss, mu, fnum, q
        integer :: n, k, j, l, m, i, rank, const_col, qdf, maxlags, svd_status
        character(len=12) :: ct
        logical :: make_const, small_corr, jackknife, jack_corr, jack_df

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        n = size(y)
        res%nobs = n
        res%status = 1
        res%message = 'Invalid input'
        if (n < 2 .or. size(x,1) /= n) then
            res%message = 'Expected n>=2 and size(X,1)==size(y)'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message = 'Nonfinite y or X values'
            return
        end if
        w = spread(1.0_dp, 1, n)
        if (present(weights)) then
            if (size(weights) /= n) then
                res%message = 'weights size differs from nobs'
                return
            end if
            if (.not. all(ieee_is_finite(weights)) .or. any(weights <= 0.0_dp)) then
                res%message = 'weights must be finite and strictly positive'
                return
            end if
            w = weights
            res%weights = weights
        end if
        ct = 'nonrobust'
        if (present(cov_type)) then
            if (len_trim(cov_type)>len(ct)) then
                res%message = 'Unknown cov_type'
                return
            end if
            ct = trim(cov_type)
        end if
        select case (trim(ct))
        case ('nonrobust', 'HC0', 'HC1', 'HC2', 'HC3', 'HAC', 'cluster-crv3', 'cluster-jk')
        case default
            res%message = 'Unknown cov_type: use nonrobust, HC0-3, HAC, cluster-crv3 or cluster-jk'
            return
        end select
        jackknife = ct == 'cluster-crv3' .or. ct == 'cluster-jk'
        jack_corr = .true.
        jack_df = .true.
        if (present(use_correction)) jack_corr = use_correction
        if (present(df_correction)) jack_df = df_correction
        if (jackknife) then
            if (.not. present(groups)) then
                res%message = 'Cluster jackknife requires groups'
                return
            end if
            if (size(groups) /= n) then
                res%message = 'Cluster labels must have one entry per observation'
                return
            end if
        end if
        res%cov_type = ct
        res%use_t = ct == 'nonrobust'
        if (present(use_t)) res%use_t = use_t
        maxlags = 0
        if (present(hac_lags)) maxlags = hac_lags
        if (ct == 'HAC' .and. (maxlags < 0 .or. maxlags >= n)) then
            res%message = 'HAC requires 0 <= hac_lags < nobs'
            return
        end if
        small_corr = .false.
        if (present(hac_correction)) small_corr = hac_correction
        make_const = .false.
        if (present(add_intercept)) make_const = add_intercept
        if (make_const .and. .not. has_constant_column(x)) then
            design = add_constant(x)
            res%inserted_intercept = .true.
        else
            design = x
        end if
        k = size(design,2)
        if (k < 1 .or. n <= k) then
            res%message = 'Require 1 <= number of columns < number of rows'
            return
        end if
        const_col = constant_column_index(design)
        res%k_constant = merge(1,0,const_col>0)
        whitened = design * spread(sqrt(w),2,k)
        yw = sqrt(w)*y
        allocate(u(n,k),s(k),vt(k,k))
        call svd(whitened, u, s, vt, svd_status)
        if (svd_status /= linalg_status_success) then
            res%message = 'SVD did not converge'
            return
        end if
        tol = real(max(n,k),dp)*epsilon(1.0_dp)*s(1)
        rank = count(s > tol)
        res%rank = rank
        if (rank == 0) then
            res%message = 'Design matrix has zero numerical rank'
            return
        end if
        res%df_resid = n-rank
        res%df_model = rank-res%k_constant
        allocate(beta(k), ip(k,k), uproj(rank))
        beta = 0.0_dp
        ip = 0.0_dp
        do j=1,rank
            uproj(j) = dot_product(u(:,j),yw)/s(j)
            beta = beta + vt(j,:)*uproj(j)
            do l=1,k
                ip(:,l) = ip(:,l) + (vt(j,:)*vt(j,l))/(s(j)*s(j))
            end do
        end do
        res%exog = design
        res%params = beta
        res%normalized_cov_params = ip
        res%fittedvalues = matmul(design,beta)
        res%resid = y-res%fittedvalues
        res%ssr = sum(w*res%resid**2)
        res%scale = res%ssr/real(res%df_resid,dp)
        mu = sum(w*y)/sum(w)
        res%centered_tss = sum(w*(y-mu)**2)
        tss = res%centered_tss
        if (res%k_constant == 0) tss = sum(w*y*y)
        res%rsquared = nan
        res%rsquared_adj = nan
        if (tss > 0.0_dp) then
            res%rsquared = 1.0_dp - res%ssr/tss
            if (res%k_constant > 0) then
                res%rsquared_adj = 1.0_dp - (1.0_dp-res%rsquared) * &
                    real(n-1,dp)/real(res%df_resid,dp)
            else
                res%rsquared_adj = 1.0_dp - (1.0_dp-res%rsquared) * &
                    real(n,dp)/real(res%df_resid,dp)
            end if
        end if

        allocate(res%cov_params(k,k))
        select case (trim(ct))
        case ('nonrobust')
            res%cov_params = res%scale*ip
        case ('cluster-crv3','cluster-jk')
            if (rank /= k) then
                res%message = 'Cluster jackknife requires a full-rank design'
                return
            end if
            call jackknife_from_svd(u,s,vt,sqrt(w)*res%resid,groups,ct=='cluster-jk', &
                                    jack_corr,jack_cov,res%n_clusters,res%message)
            if (.not. allocated(jack_cov)) return
            res%cov_params = jack_cov
            if (jack_df) res%df_resid_inference = res%n_clusters-1
        case ('HC0','HC1','HC2','HC3','HAC')
            allocate(rawscore(n,k),meat(k,k),h(n))
            rawscore = whitened*spread(sqrt(w)*res%resid,2,k)
            h = 0.0_dp
            do j=1,rank
                h = h + u(:,j)**2
            end do
            meat = 0.0_dp
            if (ct == 'HAC') then
                do i=1,n
                    do j=1,k
                        meat(:,j) = meat(:,j)+rawscore(i,:)*rawscore(i,j)
                    end do
                end do
                do m=1,maxlags
                    scale_factor = 1.0_dp-real(m,dp)/real(maxlags+1,dp)
                    do i=m+1,n
                        do j=1,k
                            meat(:,j) = meat(:,j)+scale_factor * &
                                 (rawscore(i,:)*rawscore(i-m,j) + &
                                  rawscore(i-m,:)*rawscore(i,j))
                        end do
                    end do
                end do
                if (small_corr) meat = meat*real(n,dp)/real(res%df_resid,dp)
            else
                do i=1,n
                    scale_factor = 1.0_dp
                    select case (trim(ct))
                    case ('HC1')
                        scale_factor = real(n,dp)/real(res%df_resid,dp)
                    case ('HC2')
                        if (1.0_dp-h(i) <= 16.0_dp*epsilon(1.0_dp)) then
                            res%message = 'HC2 undefined when leverage is one'
                            return
                        end if
                        scale_factor = 1.0_dp/(1.0_dp-h(i))
                    case ('HC3')
                        if (1.0_dp-h(i) <= 16.0_dp*epsilon(1.0_dp)) then
                            res%message = 'HC3 undefined when leverage is one'
                            return
                        end if
                        scale_factor = 1.0_dp/(1.0_dp-h(i))**2
                    end select
                    do j=1,k
                        meat(:,j) = meat(:,j) + scale_factor*rawscore(i,:)*rawscore(i,j)
                    end do
                end do
            end if
            res%cov_params = matmul(ip, matmul(meat,ip))
        end select
        ! Remove tiny asymmetry from finite precision matrix multiplication.
        res%cov_params = 0.5_dp*(res%cov_params+transpose(res%cov_params))
        allocate(res%bse(k),res%tvalues(k),res%pvalues(k))
        res%tvalues = nan
        res%pvalues = nan
        do j=1,k
            res%bse(j) = sqrt(max(0.0_dp,res%cov_params(j,j)))
            if (res%bse(j) > 0.0_dp) then
                res%tvalues(j) = res%params(j)/res%bse(j)
                if (res%use_t) then
                    res%pvalues(j) = min(1.0_dp,2.0_dp*t_sf(abs(res%tvalues(j)),real(inference_df(res),dp)))
                else
                    res%pvalues(j) = erfc(abs(res%tvalues(j))/sqrt(2.0_dp))
                end if
            end if
        end do
        res%fvalue = nan
        res%f_pvalue = nan
        qdf = res%df_model
        if (qdf > 0 .and. rank == k) then
            if (ct == 'nonrobust') then
                fnum = (tss-res%ssr)/real(qdf,dp)
                if (res%scale > 0.0_dp) res%fvalue = max(0.0_dp,fnum/res%scale)
            else
                ! Robust model F is the Wald F-test of all nonconstant slopes.
                allocate(v(qdf),cov_slopes(qdf,qdf))
                m=0
                do j=1,k
                    if (j == const_col) cycle
                    m=m+1
                    v(m) = beta(j)
                end do
                m=0
                do i=1,k
                    if (i == const_col) cycle
                    m=m+1
                    l=0
                    do j=1,k
                        if (j == const_col) cycle
                        l=l+1
                        cov_slopes(m,l)=res%cov_params(i,j)
                    end do
                end do
                ! Only calculate for nonsingular slope covariance.
                if (minval(abs([(cov_slopes(i,i),i=1,qdf)])) > 0.0_dp) then
                    allocate(cov_slopes_inv(qdf,qdf))
                    call pinv(cov_slopes,cov_slopes_inv,svd_status)
                    if (jackknife .and. svd_status == linalg_status_success) then
                        allocate(fs(qdf),fu(qdf,qdf),fv(qdf,qdf))
                        call svd(cov_slopes,fu,fs,fv,svd_status)
                        if (fs(qdf) <= 64.0_dp*real(qdf,dp)*epsilon(1.0_dp)*fs(1)) svd_status=1
                    end if
                    if (svd_status == linalg_status_success) then
                        res%fvalue = max(0.0_dp,dot_product(v,matmul(cov_slopes_inv,v))/real(qdf,dp))
                    end if
                end if
            end if
            if (ieee_is_finite(res%fvalue)) then
                q = real(inference_df(res),dp)/(real(inference_df(res),dp)+real(qdf,dp)*res%fvalue)
                res%f_pvalue = betainc(0.5_dp*real(inference_df(res),dp), &
                                    0.5_dp*real(qdf,dp),q)
            end if
        end if
        res%llf = nan
        res%aic = nan
        res%bic = nan
        if (res%ssr > 0.0_dp) then
            res%llf = -0.5_dp*real(n,dp)*(log(2.0_dp*acos(-1.0_dp))+1.0_dp+ &
                      log(res%ssr/real(n,dp)))
            if (present(weights)) res%llf=res%llf+0.5_dp*sum(log(w))
            res%aic = -2.0_dp*res%llf+2.0_dp*real(rank,dp)
            res%bic = -2.0_dp*res%llf+log(real(n,dp))*real(rank,dp)
        end if
        res%status = 0
        res%message = 'OK'
    end subroutine fit_linear

    function regression_predict(self, new_exog) result(yhat)
        class(regression_results), intent(in) :: self !! fitted model
        real(dp), intent(in) :: new_exog(:,:)        !! predictor matrix, (n,k) or (n,k-1)
        real(dp), allocatable :: yhat(:)             !! predictions, n
        integer :: k
        if (self%status/=0) error stop 'predict: fit was not successful'
        k = size(self%params)
        if (self%inserted_intercept .and. size(new_exog,2)==k-1) then
            yhat = self%params(1)+matmul(new_exog,self%params(2:))
        else if (size(new_exog,2)==k) then
            yhat = matmul(new_exog,self%params)
        else
            error stop 'predict: unexpected number of predictor columns'
        end if
    end function regression_predict

    function regression_conf_int(self, alpha) result(bounds)
        class(regression_results), intent(in) :: self !! fitted model
        real(dp), intent(in), optional :: alpha     !! two-sided error probability, default 0.05
        real(dp), allocatable :: bounds(:,:)         !! lower and upper limits, (k,2)
        real(dp) :: a, z
        integer :: k
        if (self%status/=0) error stop 'conf_int: fit was not successful'
        a = 0.05_dp
        if (present(alpha)) a = alpha
        if (a <= 0.0_dp .or. a >= 1.0_dp) error stop 'conf_int: require 0 < alpha < 1'
        if (self%use_t) then
            z = t_ppf(1.0_dp-a/2.0_dp,real(inference_df(self),dp))
        else
            z = normal_ppf(1.0_dp-a/2.0_dp)
        end if
        k = size(self%params)
        allocate(bounds(k,2))
        bounds(:,1) = self%params-z*self%bse
        bounds(:,2) = self%params+z*self%bse
    end function regression_conf_int

    function regression_t_test(self, r, q) result(test)
        !! Test r'beta=q using fitted covariance and Student t or normal reference.
        class(regression_results), intent(in) :: self !! fitted regression results
        real(dp), intent(in) :: r(:)                  !! restriction coefficients, length k
        real(dp), intent(in), optional :: q           !! null-hypothesis value, default zero
        type(hypothesis_results) :: test             !! test statistic, p-value, and status
        real(dp) :: diff, variance, target
        if (self%status /= 0) then
            test%message='Model not successfully fitted'
            return
        end if
        if (size(r) /= size(self%params) .or. .not. all(ieee_is_finite(r))) then
            test%message='Restriction must be a finite vector of length k'
            return
        end if
        if (all(r == 0.0_dp)) then
            test%message='Restriction vector must be nonzero'
            return
        end if
        target=0.0_dp
        if (present(q)) target=q
        if (.not. ieee_is_finite(target)) then
            test%message='Null-hypothesis value must be finite'
            return
        end if
        diff=dot_product(r,self%params)-target
        variance=dot_product(r,matmul(self%cov_params,r))
        if (.not. ieee_is_finite(variance) .or. variance <= 0.0_dp) then
            test%message='Restriction covariance is not strictly positive'
            return
        end if
        test%effect=dot_product(r,self%params)
        test%sd=sqrt(variance)
        test%statistic=diff/test%sd
        test%df_num=1
        test%df_denom=inference_df(self)
        if (self%use_t) then
            test%distribution='t'
            test%pvalue=min(1.0_dp,2.0_dp*t_sf(abs(test%statistic),real(inference_df(self),dp)))
        else
            test%distribution='normal'
            test%pvalue=erfc(abs(test%statistic)/sqrt(2.0_dp))
        end if
        test%status=0
        test%message='OK'
    end function regression_t_test

    function regression_f_test(self, r, q) result(test)
        !! Joint linear restriction R beta=q; F reference with (m,df_resid) DOF.
        class(regression_results), intent(in) :: self !! fitted regression results
        real(dp), intent(in) :: r(:,:)                !! restriction matrix, shape (m,k)
        real(dp), intent(in), optional :: q(:)        !! target values, shape (m), default zeros
        type(hypothesis_results) :: test             !! F statistic, p-value, and status
        real(dp) :: fval
        call regression_joint_wald(self,r,q,test)
        if (test%status /= 0) return
        fval=test%statistic/real(test%df_num,dp)
        test%statistic=fval
        test%distribution='F'
        test%pvalue=betainc(0.5_dp*real(inference_df(self),dp),0.5_dp*real(test%df_num,dp), &
                            real(inference_df(self),dp)/(real(inference_df(self),dp) + &
                            real(test%df_num,dp)*fval))
    end function regression_f_test

    function regression_wald_test(self, r, q) result(test)
        !! Asymptotic chi-square Wald statistic for R beta=q (not an F test).
        class(regression_results), intent(in) :: self !! fitted regression results
        real(dp), intent(in) :: r(:,:)                !! restriction matrix, shape (m,k)
        real(dp), intent(in), optional :: q(:)        !! target values, shape (m), default zeros
        type(hypothesis_results) :: test             !! chi-square statistic and p-value
        call regression_joint_wald(self,r,q,test)
        if (test%status /= 0) return
        test%distribution='chi2'
        test%pvalue=gammaincc(0.5_dp*real(test%df_num,dp),0.5_dp*test%statistic)
    end function regression_wald_test

    subroutine regression_joint_wald(self,r,q,test)
        !! Shared quadratic form for the joint F and chi-square Wald tests.
        class(regression_results), intent(in) :: self !! fitted regression results
        real(dp), intent(in) :: r(:,:)                !! (m,k) restriction coefficients
        real(dp), intent(in), optional :: q(:)        !! m null-hypothesis targets
        type(hypothesis_results), intent(out) :: test !! computed Wald quadratic form
        real(dp), allocatable :: v(:), matrix(:,:), inverse(:,:), u(:,:), s(:), vt(:,:)
        integer :: m, k, info
        if (self%status /= 0) then
            test%message='Model not successfully fitted'
            return
        end if
        m=size(r,1)
        k=size(self%params)
        if (m < 1 .or. m > k .or. size(r,2) /= k) then
            test%message='Restriction matrix must have shape (m,k), 1<=m<=k'
            return
        end if
        if (.not. all(ieee_is_finite(r))) then
            test%message='Restriction matrix must be finite'
            return
        end if
        if (present(q)) then
            if (size(q) /= m) then
                test%message='Null-hypothesis vector must have length m'
                return
            end if
            if (.not. all(ieee_is_finite(q))) then
                test%message='Null-hypothesis vector must be finite'
                return
            end if
        end if
        v=matmul(r,self%params)
        if (present(q)) v=v-q
        matrix=matmul(r,matmul(self%cov_params,transpose(r)))
        matrix=0.5_dp*(matrix+transpose(matrix))
        allocate(u(m,m),s(m),vt(m,m),inverse(m,m))
        call svd(matrix,u,s,vt,info)
        if (info /= linalg_status_success) then
            test%message='Restriction covariance SVD failed'
            return
        end if
        if (s(1) <= 0.0_dp .or. s(m) <= real(m,dp)*epsilon(1.0_dp)*s(1)*64.0_dp) then
            test%message='Restriction covariance is singular'
            return
        end if
        call pinv(matrix,inverse,info)
        if (info /= linalg_status_success) then
            test%message='Restriction covariance pseudoinverse failed'
            return
        end if
        test%statistic=max(0.0_dp,dot_product(v,matmul(inverse,v)))
        test%df_num=m
        test%df_denom=inference_df(self)
        test%status=0
        test%message='OK'
    end subroutine regression_joint_wald

    pure logical function has_constant_column(x) result(has_const)
        real(dp), intent(in) :: x(:,:) !! design matrix, (n,k)
        has_const = constant_column_index(x)>0
    end function has_constant_column

    pure integer function constant_column_index(x) result(jcol)
        real(dp), intent(in) :: x(:,:) !! design matrix, (n,k)
        integer :: j
        jcol=0
        if (size(x,1)<1) return
        do j=1,size(x,2)
            if (x(1,j)==0.0_dp) cycle
            if (all(x(:,j)==x(1,j))) then
                jcol=j
                return
            end if
        end do
    end function constant_column_index

    pure integer function inference_df(fit) result(df)
        class(regression_results), intent(in) :: fit
        df = fit%df_resid
        if (fit%df_resid_inference > 0) df = fit%df_resid_inference
    end function inference_df

    subroutine cluster_jackknife_linear(fit, group, center_mean, corrected, cov, ng, message)
        !! Reconstruct the weighted design of an existing OLS/WLS result.
        type(regression_results), intent(in) :: fit
        integer, intent(in) :: group(:)
        logical, intent(in) :: center_mean
        logical, intent(in) :: corrected
        real(dp), allocatable, intent(out) :: cov(:,:)
        integer, intent(out) :: ng
        character(len=*), intent(out) :: message
        real(dp), allocatable :: x(:,:), e(:), u(:,:), s(:), vt(:,:)
        integer :: n, k, info

        ng=0
        message='A successful OLS or WLS fit is required'
        if (fit%status/=0) return
        if (.not. allocated(fit%exog) .or. .not. allocated(fit%resid)) return
        n=size(fit%resid)
        k=size(fit%exog,2)
        message='Inconsistent fitted regression dimensions or rank'
        if (n<=k .or. k<1 .or. size(fit%exog,1)/=n .or. fit%rank/=k) return
        if (size(group)/=n) then
            message='Cluster labels must have one entry per observation'
            return
        end if
        x=fit%exog
        e=fit%resid
        if (allocated(fit%weights)) then
            if (size(fit%weights)/=n) return
            if (.not. all(ieee_is_finite(fit%weights))) return
            if (any(fit%weights<=0.0_dp)) return
            x=x*spread(sqrt(fit%weights),2,k)
            e=e*sqrt(fit%weights)
        end if
        message='Nonfinite weighted design or residuals'
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(e))) return
        allocate(u(n,k),s(k),vt(k,k))
        call svd(x,u,s,vt,info)
        message='Cluster jackknife requires a full-rank design'
        if (info/=linalg_status_success) return
        if (s(k)<=real(max(n,k),dp)*epsilon(1.0_dp)*s(1)) return
        call jackknife_from_svd(u,s,vt,e,group,center_mean,corrected,cov,ng,message)
    end subroutine cluster_jackknife_linear

    subroutine jackknife_from_svd(u, s, vt, e, group, center_mean, corrected, cov, ng, message)
        !! Solve deleted-cluster normal equations in the orthonormal design basis.
        !! Xw=U*S*V'; delta_beta=V*S^-1*(I-Ug'Ug)^-1*(-Ug'e_g).
        real(dp), intent(in) :: u(:,:)
        real(dp), intent(in) :: s(:)
        real(dp), intent(in) :: vt(:,:)
        real(dp), intent(in) :: e(:)
        integer, intent(in) :: group(:)
        logical, intent(in) :: center_mean
        logical, intent(in) :: corrected
        real(dp), allocatable, intent(out) :: cov(:,:)
        integer, intent(out) :: ng
        character(len=*), intent(out) :: message
        integer, allocatable :: order(:)
        real(dp), allocatable :: gram(:,:), left(:,:), ss(:), right(:,:), rhs(:), z(:), delta(:), &
            running_mean(:), diff(:), meat(:,:), ug(:,:), kept(:,:), ke(:), ku(:,:), ks(:), kv(:,:)
        real(dp) :: factor, escale, threshold
        integer :: n, k, i, j, lo, hi, g, m, info

        n=size(u,1)
        k=size(u,2)
        ng=0
        message='Cluster jackknife requires at least two clusters and a full-rank design'
        if (n<=k .or. k<1 .or. size(group)/=n) return
        if (all(group==group(1))) return
        if (.not. all(ieee_is_finite(e))) return
        allocate(order(n),gram(k,k),left(k,k),ss(k),right(k,k),rhs(k),z(k),delta(k), &
                 running_mean(k),diff(k),meat(k,k))
        order=[(i,i=1,n)]
        call jack_sort(order,group,1,n)
        escale=maxval(abs(e))
        if (escale==0.0_dp) escale=1.0_dp
        threshold=16.0_dp*real(k,dp)*epsilon(1.0_dp)
        running_mean=0.0_dp
        meat=0.0_dp
        lo=1
        do while (lo<=n)
            hi=lo
            do while (hi<n)
                if (group(order(hi+1))/=group(order(lo))) exit
                hi=hi+1
            end do
            g=hi-lo+1
            m=n-g
            if (m<k) then
                write(message,'(a,i0,a)') 'Removing cluster ',group(order(lo)),' leaves a rank-deficient design'
                return
            end if
            ug=u(order(lo:hi),:)
            gram=-matmul(transpose(ug),ug)
            do j=1,k
                gram(j,j)=gram(j,j)+1.0_dp
            end do
            rhs=-matmul(transpose(ug),e(order(lo:hi))/escale)
            call svd(gram,left,ss,right,info)
            ! High-leverage clusters: avoid cancellation in I-Ug'Ug by factoring the retained rows.
            if (info/=linalg_status_success .or. ss(k)<1.0e-5_dp) then
                allocate(kept(m,k),ke(m),ku(m,k),ks(k),kv(k,k))
                if (lo>1) then
                    kept(:lo-1,:)=u(order(:lo-1),:)
                    ke(:lo-1)=e(order(:lo-1))/escale
                end if
                if (hi<n) then
                    kept(lo:m,:)=u(order(hi+1:n),:)
                    ke(lo:m)=e(order(hi+1:n))/escale
                end if
                call svd(kept,ku,ks,kv,info)
                if (info/=linalg_status_success .or. ks(k)<=sqrt(threshold)) then
                    write(message,'(a,i0,a)') 'Removing cluster ',group(order(lo)),' leaves a rank-deficient design'
                    return
                end if
                z=matmul(transpose(kv),matmul(transpose(ku),ke)/ks)
                deallocate(kept,ke,ku,ks,kv)
            else
                z=matmul(transpose(right),matmul(transpose(left),rhs)/ss)
            end if
            delta=matmul(transpose(vt),z/s)*escale
            if (.not. all(ieee_is_finite(delta))) then
                message='Nonfinite deleted-cluster coefficient displacement'
                return
            end if
            ng=ng+1
            if (center_mean) then
                ! Welford centered scatter of coefficient displacements (same as beta_jack).
                diff=delta-running_mean
                running_mean=running_mean+diff/real(ng,dp)
                factor=real(ng-1,dp)/real(ng,dp)
                do j=1,k
                    meat(:,j)=meat(:,j)+factor*diff*diff(j)
                end do
            else
                do j=1,k
                    meat(:,j)=meat(:,j)+delta*delta(j)
                end do
            end if
            lo=hi+1
        end do
        if (ng<2) return
        if (corrected) meat=meat*(real(ng-1,dp)/real(ng,dp))
        if (.not. all(ieee_is_finite(meat))) then
            message='Cluster jackknife covariance exceeds real64 range'
            return
        end if
        cov=0.5_dp*meat+0.5_dp*transpose(meat)
        message='OK'
    end subroutine jackknife_from_svd

    recursive subroutine jack_sort(order, group, lo, hi)
        integer, intent(inout) :: order(:)
        integer, intent(in) :: group(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: i, j, pivot, tmp
        if (lo>=hi) return
        i=lo
        j=hi
        pivot=group(order(lo+(hi-lo)/2))
        do
            do while (i<=hi)
                if (group(order(i))>=pivot) exit
                i=i+1
            end do
            do while (j>=lo)
                if (group(order(j))<=pivot) exit
                j=j-1
            end do
            if (i>j) exit
            tmp=order(i)
            order(i)=order(j)
            order(j)=tmp
            i=i+1
            j=j-1
            if (i>j) exit
        end do
        if (lo<j) call jack_sort(order,group,lo,j)
        if (i<hi) call jack_sort(order,group,i,hi)
    end subroutine jack_sort

end module statsmodels_regression
