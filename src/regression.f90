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
        character(len=12) :: cov_type = 'nonrobust'  !! nonrobust, HC0-3 or HAC
        character(len=160) :: message = 'Not fitted'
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

    function ols(y, x, add_intercept, cov_type, hac_lags, use_t, hac_correction) result(res)
        !! Like sm.OLS(y, X).fit(...); no constant is included by default.
        real(dp), intent(in) :: y(:)                !! dependent observations, n
        real(dp), intent(in) :: x(:,:)              !! design matrix, (n,k)
        logical, intent(in), optional :: add_intercept !! prepend ones when needed (default F)
        character(len=*), intent(in), optional :: cov_type !! nonrobust/HC0/HC1/HC2/HC3/HAC
        integer, intent(in), optional :: hac_lags    !! HAC Bartlett bandwidth, >=0
        logical, intent(in), optional :: use_t       !! use Student t inference (default nonrobust)
        logical, intent(in), optional :: hac_correction !! HAC n/(n-k) correction (default F)
        type(regression_results) :: res
        call fit_linear(y, x, res, add_intercept=add_intercept, cov_type=cov_type, &
                        hac_lags=hac_lags, use_t=use_t, hac_correction=hac_correction)
    end function ols

    function wls(y, x, weights, add_intercept, cov_type, hac_lags, use_t, hac_correction) result(res)
        !! Like sm.WLS(y, X, weights=w).fit(); w is proportional to 1/variance.
        real(dp), intent(in) :: y(:)                !! dependent observations, n
        real(dp), intent(in) :: x(:,:)              !! design matrix, (n,k)
        real(dp), intent(in) :: weights(:)          !! strictly positive weights, n
        logical, intent(in), optional :: add_intercept !! prepend ones when needed
        character(len=*), intent(in), optional :: cov_type !! covariance estimator
        integer, intent(in), optional :: hac_lags    !! HAC Bartlett bandwidth
        logical, intent(in), optional :: use_t       !! use Student t reference distribution
        logical, intent(in), optional :: hac_correction !! HAC correction
        type(regression_results) :: res
        call fit_linear(y, x, res, weights=weights, add_intercept=add_intercept, &
                        cov_type=cov_type, hac_lags=hac_lags, use_t=use_t, &
                        hac_correction=hac_correction)
    end function wls

    subroutine fit_linear(y, x, res, weights, add_intercept, cov_type, hac_lags, use_t, hac_correction)
        real(dp), intent(in) :: y(:)                   !! dependent observations, n
        real(dp), intent(in) :: x(:,:)                 !! predictors, (n,k)
        type(regression_results), intent(out) :: res  !! regression result object
        real(dp), intent(in), optional :: weights(:)  !! WLS weights, n
        logical, intent(in), optional :: add_intercept !! include intercept (default false)
        character(len=*), intent(in), optional :: cov_type !! covariance estimator
        integer, intent(in), optional :: hac_lags       !! HAC lags (if cov_type HAC)
        logical, intent(in), optional :: use_t          !! reference distribution override
        logical, intent(in), optional :: hac_correction !! HAC small-sample correction
        real(dp), allocatable :: design(:,:), whitened(:,:), yw(:), w(:)
        real(dp), allocatable :: u(:,:), s(:), vt(:,:), rawscore(:,:), meat(:,:)
        real(dp), allocatable :: beta(:), ip(:,:), uproj(:), h(:), v(:), cov_slopes(:,:), cov_slopes_inv(:,:)
        real(dp) :: tol, nan, scale_factor, tss, mu, fnum, q
        integer :: n, k, j, l, m, i, rank, const_col, qdf, maxlags, svd_status
        character(len=12) :: ct
        logical :: make_const, small_corr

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
        end if
        ct = 'nonrobust'
        if (present(cov_type)) ct = trim(cov_type)
        select case (trim(ct))
        case ('nonrobust', 'HC0', 'HC1', 'HC2', 'HC3', 'HAC')
        case default
            res%message = 'Unknown cov_type: use nonrobust, HC0-3 or HAC'
            return
        end select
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
                    res%pvalues(j) = min(1.0_dp,2.0_dp*t_sf(abs(res%tvalues(j)),real(res%df_resid,dp)))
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
                    if (svd_status == linalg_status_success) then
                        res%fvalue = max(0.0_dp,dot_product(v,matmul(cov_slopes_inv,v))/real(qdf,dp))
                    end if
                end if
            end if
            if (ieee_is_finite(res%fvalue)) then
                q = real(res%df_resid,dp)/(real(res%df_resid,dp)+real(qdf,dp)*res%fvalue)
                res%f_pvalue = betainc(0.5_dp*real(res%df_resid,dp), &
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
            z = t_ppf(1.0_dp-a/2.0_dp,real(self%df_resid,dp))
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
        test%df_denom=self%df_resid
        if (self%use_t) then
            test%distribution='t'
            test%pvalue=min(1.0_dp,2.0_dp*t_sf(abs(test%statistic),real(self%df_resid,dp)))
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
        test%pvalue=betainc(0.5_dp*real(self%df_resid,dp),0.5_dp*real(test%df_num,dp), &
                            real(self%df_resid,dp)/(real(self%df_resid,dp) + &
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
        test%df_denom=self%df_resid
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

end module statsmodels_regression
