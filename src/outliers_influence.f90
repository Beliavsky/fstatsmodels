! SPDX-License-Identifier: MIT
! OLS leverage, deletion diagnostics and outlier tests.
! Implements the OLS subset of statsmodels.stats.outliers_influence.
module statsmodels_outliers_influence
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_positive_inf
    use statsmodels_regression, only : regression_results, ols
    use statsmodels_multitest, only : multipletests, multitest_results
    use scifort_incomplete_beta, only : betainc
    use scifort_student_t, only : t_sf
    implicit none
    private
    integer, parameter :: dp = real64
    public :: ols_influence, outlier_test, variance_inflation_factor
    public :: ols_influence_results, outlier_test_results, vif_results

    type :: ols_influence_results
        !! Diagnostics corresponding to a full-column-rank, unweighted OLS fit.
        integer :: status = 1
        integer :: nobs = 0
        integer :: k_vars = 0
        integer :: df_resid = 0
        character(len=160) :: message = 'Not evaluated'
        real(dp) :: ess_press = 0.0_dp                !! PRESS sum of squares
        real(dp) :: dffits_threshold = 0.0_dp         !! 2 sqrt(k/n)
        real(dp), allocatable :: hat_matrix_diag(:)   !! h_i
        real(dp), allocatable :: hat_diag_factor(:)   !! h_i / (1-h_i)
        real(dp), allocatable :: influence(:)         !! e_i h_i / (1-h_i)
        real(dp), allocatable :: resid_press(:)       !! e_i / (1-h_i)
        real(dp), allocatable :: resid_var(:)         !! s^2 (1-h_i)
        real(dp), allocatable :: resid_std(:)         !! sqrt(resid_var)
        real(dp), allocatable :: resid_studentized_internal(:) !! e_i/[s sqrt(1-h_i)]
        real(dp), allocatable :: resid_studentized_external(:) !! e_i/[s_{(-i)} sqrt(1-h_i)]
        real(dp), allocatable :: sigma2_not_obsi(:)   !! leave-one-out MSE
        real(dp), allocatable :: cooks_distance(:)    !! Cook's D
        real(dp), allocatable :: cooks_pvalue(:)      !! F(k, n-k) survival of Cook's D
        real(dp), allocatable :: dffits(:)            !! external DFFITS
        real(dp), allocatable :: dffits_internal(:)   !! internal DFFITS
        real(dp), allocatable :: cov_ratio(:)         !! |Cov(beta_-i)| / |Cov(beta)|
        real(dp), allocatable :: dfbeta(:,:)          !! beta_full - beta_without_i, (n,k)
        real(dp), allocatable :: dfbetas(:,:)         !! externally scaled DFBETAS, (n,k)
        real(dp), allocatable :: params_not_obsi(:,:) !! deletion coefficients, (n,k)
    contains
        procedure :: test_outliers => influence_test_outliers
    end type ols_influence_results

    type :: outlier_test_results
        !! Studentized deletion residuals and adjusted two-sided p-values.
        integer :: status = 1
        character(len=160) :: message = 'Not evaluated'
        character(len=32) :: method = ''
        real(dp) :: alpha = 0.05_dp
        real(dp), allocatable :: student_resid(:)
        real(dp), allocatable :: unadjusted_pvalue(:)
        real(dp), allocatable :: adjusted_pvalue(:)
        logical, allocatable :: reject(:)
        integer, allocatable :: indices(:)        !! original 1-based observation indices
    end type outlier_test_results

    type :: vif_results
        !! Variance inflation factor (auxiliary OLS).
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp) :: value=0.0_dp
        real(dp) :: rsquared=0.0_dp
    end type vif_results

contains

    function ols_influence(fit) result(res)
        !! Compute OLSInfluence deletion statistics from a successful OLS fit.
        !! Unweighted OLS, full column rank, n >= k+2 and nonzero residual
        !! variance are required. No regression refitting is necessary.
        type(regression_results), intent(in) :: fit !! result from statsmodels_regression::ols
        type(ols_influence_results) :: res
        real(dp), allocatable :: x(:), direction(:)
        real(dp) :: leverage, denom, sigma2, sigma2_loo, scale, e, &
            num, diagval, hscale, tol, fden
        integer :: n, k, dfe, i, j

        if (fit%status /= 0) then
            res%message = 'OLS fit is unsuccessful'
            return
        end if
        if (.not. allocated(fit%exog) .or. .not. allocated(fit%resid) .or. &
            .not. allocated(fit%params) .or. .not. allocated(fit%normalized_cov_params)) then
            res%message = 'OLS design, residual, coefficient or covariance array missing'
            return
        end if
        n = size(fit%resid)
        k = size(fit%exog,2)
        dfe = n-k
        res%nobs = n
        res%k_vars = k
        res%df_resid = dfe
        if (k < 1 .or. n <= k+1 .or. fit%rank /= k .or. fit%df_resid /= dfe) then
            res%message = 'Requires full-rank OLS with n > k+1'
            return
        end if
        if (size(fit%exog,1) /= n .or. size(fit%params) /= k .or. &
            size(fit%normalized_cov_params,1) /= k .or. &
            size(fit%normalized_cov_params,2) /= k) then
            res%message = 'Inconsistent OLS coefficient/design dimensions'
            return
        end if
        scale = fit%scale
        if (.not. ieee_is_finite(scale) .or. scale <= 0.0_dp .or. &
            .not. all(ieee_is_finite(fit%exog)) .or. &
            .not. all(ieee_is_finite(fit%resid)) .or. &
            .not. all(ieee_is_finite(fit%normalized_cov_params))) then
            res%message = 'Nonfinite inputs or nonpositive residual variance'
            return
        end if
        if (trim(fit%cov_type) /= 'nonrobust') then
            res%message = 'OLS influence requires nonrobust OLS covariance'
            return
        end if
        ! WLS uses weighted SSR; the deletion identities here require OLS.
        if (abs(sum(fit%resid**2)-fit%ssr)>1.0e-8_dp*(1.0_dp+abs(fit%ssr))) then
            res%message = 'Weighted least-squares results are unsupported'
            return
        end if

        allocate(res%hat_matrix_diag(n), res%hat_diag_factor(n), &
            res%influence(n), res%resid_press(n), res%resid_var(n), res%resid_std(n), &
            res%resid_studentized_internal(n), res%resid_studentized_external(n), &
            res%sigma2_not_obsi(n), res%cooks_distance(n), res%cooks_pvalue(n), &
            res%dffits(n), res%dffits_internal(n), res%cov_ratio(n), &
            res%dfbeta(n,k), res%dfbetas(n,k), res%params_not_obsi(n,k), &
            x(k), direction(k))
        tol = 32.0_dp * epsilon(1.0_dp)
        res%dffits_threshold = 2.0_dp * sqrt(real(k,dp)/real(n,dp))
        res%ess_press = 0.0_dp
        fden = real(dfe,dp)
        do i=1,n
            x = fit%exog(i,:)
            direction = matmul(fit%normalized_cov_params, x)
            leverage = dot_product(x,direction)
            if (leverage < -tol .or. leverage >= 1.0_dp - tol .or. &
                .not. ieee_is_finite(leverage)) then
                res%message = 'Undefined deletion statistics: leverage outside [0,1)'
                return
            end if
            leverage = max(0.0_dp, leverage)
            denom = 1.0_dp - leverage
            e = fit%resid(i)
            sigma2 = scale*(1.0_dp-leverage)
            ! PRESS deletion identity and one-degree-of-freedom MSE update.
            num = fden*scale - e**2/denom
            sigma2_loo = num/real(dfe-1,dp)
            if (sigma2_loo <= 0.0_dp .or. .not. ieee_is_finite(sigma2_loo)) then
                res%message = 'Undefined deletion statistics: nonpositive leave-one-out variance'
                return
            end if
            res%hat_matrix_diag(i) = leverage
            res%hat_diag_factor(i) = leverage/denom
            res%influence(i) = e*res%hat_diag_factor(i)
            res%resid_press(i) = e/denom
            res%ess_press = res%ess_press + (e/denom)**2
            res%resid_var(i) = sigma2
            res%resid_std(i) = sqrt(sigma2)
            res%resid_studentized_internal(i) = e/sqrt(sigma2)
            res%resid_studentized_external(i) = e/sqrt(sigma2_loo*denom)
            res%sigma2_not_obsi(i) = sigma2_loo
            res%cooks_distance(i) = res%resid_studentized_internal(i)**2 * &
                leverage/(real(k,dp)*denom)
            ! statsmodels OLSInfluence uses the F(k,df_resid) survival function.
            res%cooks_pvalue(i) = betainc(0.5_dp*fden,0.5_dp*real(k,dp), &
                fden/(fden+real(k,dp)*res%cooks_distance(i)))
            hscale = sqrt(leverage/denom)
            res%dffits(i) = res%resid_studentized_external(i)*hscale
            res%dffits_internal(i) = res%resid_studentized_internal(i)*hscale
            res%cov_ratio(i) = (sigma2_loo/scale)**k/denom
            res%dfbeta(i,:) = (e/denom)*direction
            res%params_not_obsi(i,:) = fit%params - res%dfbeta(i,:)
            do j=1,k
                diagval = fit%normalized_cov_params(j,j)
                if (diagval <= 0.0_dp .or. .not. ieee_is_finite(diagval)) then
                    res%message = 'Invalid diagonal of normalized coefficient covariance'
                    return
                end if
                res%dfbetas(i,j) = res%dfbeta(i,j)/sqrt(sigma2_loo*diagval)
            end do
        end do
        res%status = 0
        res%message = 'OK'
    end function ols_influence

    function influence_test_outliers(self, method, alpha) result(res)
        !! Two-sided external studentized t tests with multiplicity correction.
        class(ols_influence_results), intent(in) :: self !! successful influence result
        character(len=*), intent(in), optional :: method !! any statsmodels_multitest alias; default bonf
        real(dp), intent(in), optional :: alpha !! FWER/FDR threshold, default 0.05
        type(outlier_test_results) :: res
        type(multitest_results) :: adjusted
        real(dp), allocatable :: pv(:)
        character(len=32) :: meth
        real(dp) :: a
        integer :: i
        if (self%status /= 0) then
            res%message = 'Influence calculation was unsuccessful'
            return
        end if
        a = 0.05_dp
        if (present(alpha)) a = alpha
        meth = 'bonferroni'
        if (present(method)) meth = method
        allocate(pv(self%nobs))
        do i=1,self%nobs
            pv(i) = min(1.0_dp,2.0_dp*t_sf(abs(self%resid_studentized_external(i)), &
                real(self%df_resid-1,dp)))
        end do
        adjusted = multipletests(pv,alpha=a,method=trim(meth))
        if (adjusted%status /= 0) then
            res%message = adjusted%message
            return
        end if
        res%student_resid = self%resid_studentized_external
        res%unadjusted_pvalue = pv
        res%adjusted_pvalue = adjusted%pvalues_corrected
        res%reject = adjusted%reject
        res%indices = [(i,i=1,self%nobs)]
        res%method = meth
        res%alpha = a
        res%status = 0
        res%message = 'OK'
    end function influence_test_outliers

    function outlier_test(fit, method, alpha, order, cutoff) result(res)
        !! Studentized residuals, raw p-values and multiplicity corrections.
        !! Optional order sorts by descending abs(studentized residual).
        !! Optional cutoff keeps only adjusted p-values strictly below cutoff.
        type(regression_results), intent(in) :: fit !! full rank nonrobust OLS fit
        character(len=*), intent(in), optional :: method !! correction name, default bonferroni
        real(dp), intent(in), optional :: alpha !! significance level, default 0.05
        logical, intent(in), optional :: order !! sort by decreasing abs studentization
        real(dp), intent(in), optional :: cutoff !! return p-adjusted < cutoff, in [0,1]
        type(outlier_test_results) :: res
        type(outlier_test_results) :: full
        type(ols_influence_results) :: infl
        integer, allocatable :: ix(:)
        integer :: n,i,j,key,m,q
        logical :: do_order
        if (present(cutoff)) then
            if (.not.ieee_is_finite(cutoff)) then
                res%message='cutoff must be finite and in [0,1]'
                return
            end if
            if (cutoff<0.0_dp .or. cutoff>1.0_dp) then
                res%message='cutoff must be in [0,1]'
                return
            end if
        end if
        infl = ols_influence(fit)
        full = infl%test_outliers(method=method, alpha=alpha)
        if (full%status/=0) then
            res%message=full%message
            return
        end if
        n=size(full%student_resid)
        allocate(ix(n))
        ix=[(i,i=1,n)]
        do_order=.false.
        if (present(order)) do_order=order
        if (do_order) then
            do i=2,n
                key=ix(i)
                j=i-1
                do while(j>=1)
                    if(abs(full%student_resid(ix(j))) >= abs(full%student_resid(key))) exit
                    ix(j+1)=ix(j)
                    j=j-1
                end do
                ix(j+1)=key
            end do
        end if
        m=n
        if (present(cutoff)) m=count(full%adjusted_pvalue<cutoff)
        allocate(res%indices(m),res%student_resid(m),res%unadjusted_pvalue(m), &
            res%adjusted_pvalue(m),res%reject(m))
        j=0
        do i=1,n
            q=ix(i)
            if (present(cutoff)) then
                if (full%adjusted_pvalue(q)>=cutoff) cycle
            end if
            j=j+1
            res%indices(j)=q
            res%student_resid(j)=full%student_resid(q)
            res%unadjusted_pvalue(j)=full%unadjusted_pvalue(q)
            res%adjusted_pvalue(j)=full%adjusted_pvalue(q)
            res%reject(j)=full%reject(q)
        end do
        res%alpha=full%alpha
        res%method=full%method
        res%status=0
        res%message='OK'
    end function outlier_test

    function variance_inflation_factor(exog,index) result(res)
        !! Auxiliary OLS VIF, using a 1-based column index.
        real(dp), intent(in) :: exog(:,:)    !! predictors (n,k), intercept if desired
        integer, intent(in) :: index        !! 1-based explanatory variable index
        type(vif_results) :: res
        type(regression_results) :: aux
        real(dp), allocatable :: others(:,:)
        integer :: n,k,j,l
        n=size(exog,1)
        k=size(exog,2)
        res%message='Require n>k>=2 and an index in 1:k'
        if (k<2 .or. n<=k .or. index<1 .or. index>k) return
        if (.not.all(ieee_is_finite(exog))) then
            res%message='Nonfinite predictor matrix'
            return
        end if
        allocate(others(n,k-1))
        l=0
        do j=1,k
            if (j==index) cycle
            l=l+1
            others(:,l)=exog(:,j)
        end do
        aux=ols(exog(:,index),others)
        if (aux%status/=0) then
            res%message=aux%message
            return
        end if
        res%rsquared=aux%rsquared
        if (1.0_dp-res%rsquared<=1.0e-13_dp) then
            res%value=ieee_value(0.0_dp,ieee_positive_inf)
        else
            res%value=1.0_dp/(1.0_dp-res%rsquared)
        end if
        res%status=0
        res%message='OK'
    end function variance_inflation_factor
end module statsmodels_outliers_influence
