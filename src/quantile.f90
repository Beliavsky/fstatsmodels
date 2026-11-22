! SPDX-License-Identifier: MIT
! Quantile (check-loss) regression in the style of statsmodels QuantReg.
! The IRLS procedure and kernel-density covariance are independently written
! from the published Koenker/Greene regression formulas.  Inference uses the
! statsmodels 0.14.x kernel and bandwidth conventions.
module statsmodels_quantile
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_regression, only: add_constant, ols, wls, regression_results
    use scifort_normal, only: normal_pdf, normal_ppf
    use scifort_student_t, only: t_sf, t_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    public :: quantreg_fit, quantreg_results

    type :: quantreg_results
        !! Quantile regression; inference uses asymptotic kernel-density covariance.
        real(dp), allocatable :: params(:)         !! regression coefficients, (k)
        real(dp), allocatable :: bse(:)            !! asymptotic standard errors, (k)
        real(dp), allocatable :: tvalues(:)        !! coefficient / bse, (k)
        real(dp), allocatable :: pvalues(:)        !! two-sided Student-t p-values, (k)
        real(dp), allocatable :: cov_params(:,:)   !! asymptotic covariance, (k,k)
        real(dp), allocatable :: fittedvalues(:)   !! fitted conditional quantile, (n)
        real(dp), allocatable :: resid(:)          !! y - fittedvalues, (n)
        real(dp), allocatable :: exog(:,:)         !! design matrix including any added intercept
        real(dp) :: q = 0.5_dp                    !! conditional quantile, 0 < q < 1
        real(dp) :: bandwidth = 0.0_dp            !! estimated density bandwidth
        real(dp) :: sparsity = 0.0_dp             !! inverse residual density at zero
        real(dp) :: prsquared = 0.0_dp            !! Koenker-Machado pseudo R squared
        real(dp) :: check_loss = 0.0_dp           !! quantile regression objective
        integer :: nobs = 0                       !! number of observations
        integer :: df_resid = 0                   !! nobs - k
        integer :: iterations = 0                 !! IRLS iterations (OLS initialization included)
        integer :: status = 1                     !! 0: success; otherwise failure
        logical :: converged = .false.            !! IRLS parameter tolerance reached
        logical :: inserted_intercept = .false.   !! automatic intercept prepended
        character(len=12) :: vcov = 'robust'       !! robust or iid
        character(len=12) :: kernel = 'epa'        !! epa, gau, biw, cos, par
        character(len=16) :: bandwidth_method = 'hsheather' !! hsheather, bofinger, chamberlain
        character(len=160) :: message = 'Not fitted' !! readable status
    contains
        procedure :: predict => quantreg_predict
        procedure :: conf_int => quantreg_conf_int
    end type quantreg_results

contains

    function quantreg_fit(y, x, q, add_intercept, vcov, kernel, bandwidth, max_iter, p_tol) result(fit)
        !! Fit a conditional linear quantile by iteratively reweighted least squares.
        !! The conventional QuantReg solver is not a general linear-programming solver;
        !! it can stagnate for highly discrete or nearly unidentified samples.
        real(dp), intent(in) :: y(:)                      !! responses, n
        real(dp), intent(in) :: x(:,:)                    !! design columns, (n,k)
        real(dp), optional, intent(in) :: q               !! conditional quantile, default 0.5
        logical, optional, intent(in) :: add_intercept    !! prepend intercept if needed, default false
        character(len=*), optional, intent(in) :: vcov    !! 'robust' or 'iid', default robust
        character(len=*), optional, intent(in) :: kernel  !! 'epa','gau','biw','cos','par'
        character(len=*), optional, intent(in) :: bandwidth !! 'hsheather','bofinger','chamberlain'
        integer, optional, intent(in) :: max_iter         !! maximum IRLS iterations, default 1000
        real(dp), optional, intent(in) :: p_tol           !! absolute parameter tolerance, default 1e-6
        type(quantreg_results) :: fit                    !! estimates and diagnostics
        type(regression_results) :: ls, weighted
        real(dp), allocatable :: design(:,:), beta(:), old_beta(:), e(:), weights(:), &
            xtdx(:,:), cov(:,:), xtxi(:,:), d(:)
        real(dp) :: quantile, tolerance, h_prob, h, iqr, sy, density, z, pct, loss_null
        integer :: n, k, it, maxit, i, j
        logical :: with_intercept

        n = size(y)
        fit%nobs = n
        if (size(x,1) /= n .or. size(x,2) < 1 .or. n <= size(x,2) + 1) then
            fit%message = 'Need y(n) and X(n,k) with n>k+1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            fit%message = 'Nonfinite observations or predictors'
            return
        end if
        quantile = 0.5_dp
        if (present(q)) quantile = q
        if (.not. ieee_is_finite(quantile)) then
            fit%message = 'Quantile is nonfinite'
            return
        end if
        if (quantile <= 0.0_dp .or. quantile >= 1.0_dp) then
            fit%message = 'q must be strictly between 0 and 1'
            return
        end if
        fit%q = quantile
        if (present(vcov)) fit%vcov = trim(vcov)
        if (present(kernel)) fit%kernel = trim(kernel)
        if (present(bandwidth)) fit%bandwidth_method = trim(bandwidth)
        select case (trim(fit%vcov))
        case ('robust', 'iid')
        case default
            fit%message = 'vcov must be robust or iid'
            return
        end select
        select case (trim(fit%kernel))
        case ('epa', 'gau', 'biw', 'cos', 'par')
        case default
            fit%message = 'Unknown quantile regression kernel'
            return
        end select
        select case (trim(fit%bandwidth_method))
        case ('hsheather', 'bofinger', 'chamberlain')
        case default
            fit%message = 'Unknown quantile regression bandwidth method'
            return
        end select
        maxit = 1000
        if (present(max_iter)) maxit = max_iter
        tolerance = 1.0e-6_dp
        if (present(p_tol)) tolerance = p_tol
        if (maxit < 2 .or. .not. ieee_is_finite(tolerance)) then
            fit%message = 'Invalid max_iter or tolerance'
            return
        end if
        if (tolerance <= 0.0_dp) then
            fit%message = 'p_tol must be positive'
            return
        end if
        with_intercept = .false.
        if (present(add_intercept)) with_intercept = add_intercept
        if (with_intercept) then
            design = add_constant(x)
            fit%inserted_intercept = size(design,2) > size(x,2)
        else
            design = x
        end if
        k = size(design,2)
        if (n <= k) then
            fit%message = 'More observations than coefficients required'
            return
        end if
        ls = ols(y, design)
        if (ls%status /= 0 .or. ls%rank /= k) then
            fit%message = 'Full column rank required for quantile regression'
            return
        end if
        allocate(beta(k), old_beta(k), e(n), weights(n), d(n), xtdx(k,k))
        beta = ls%params
        e = y - matmul(design,beta)
        fit%iterations = 1
        do it = 2, maxit
            old_beta = beta
            do i=1,n
                ! statsmodels QuantReg uses a 1e-6 floor on |resid|.
                if (e(i) < 0.0_dp) then
                    weights(i) = 1.0_dp/(max(abs(e(i)),1.0e-6_dp)*quantile)
                else
                    weights(i) = 1.0_dp/(max(abs(e(i)),1.0e-6_dp)*(1.0_dp-quantile))
                end if
            end do
            ! Weighted SVD instead of inverse(X' W X), improving stability.
            weighted = wls(y, design, weights)
            if (weighted%status /= 0 .or. weighted%rank /= k) then
                fit%message = 'IRLS weighted regression failed or lost rank'
                return
            end if
            beta = weighted%params
            e = y-matmul(design,beta)
            fit%iterations = it
            if (maxval(abs(beta-old_beta)) <= tolerance) then
                fit%converged = .true.
                exit
            end if
        end do
        if (.not. fit%converged) then
            fit%message = 'Quantile IRLS did not converge within max_iter'
            return
        end if
        ! Kernel density estimate of f_e(0). Match the statsmodels 0.14.x
        ! Hall-Sheather/Bofinger/Chamberlain bandwidth conventions.
        z = normal_ppf(quantile)
        select case (trim(fit%bandwidth_method))
        case ('hsheather')
            h_prob = real(n,dp)**(-1.0_dp/3.0_dp) * normal_ppf(0.975_dp)**(2.0_dp/3.0_dp) * &
                (1.5_dp*normal_pdf(z)**2/(2.0_dp*z*z+1.0_dp))**(1.0_dp/3.0_dp)
        case ('bofinger')
            h_prob = real(n,dp)**(-0.2_dp) * &
                (4.5_dp*normal_pdf(2.0_dp*z)**4 / (2.0_dp*z*z+1.0_dp)**2)**0.2_dp
        case ('chamberlain')
            h_prob = normal_ppf(0.975_dp) * sqrt(quantile*(1.0_dp-quantile)/real(n,dp))
        end select
        if (h_prob >= min(quantile,1.0_dp-quantile)) then
            fit%message = 'Bandwidth requires q +/- h inside (0,1); increase sample size'
            return
        end if
        iqr = quantile_percentile(e,0.75_dp)-quantile_percentile(e,0.25_dp)
        sy = sqrt(sum((y-sum(y)/real(n,dp))**2)/real(n,dp))
        h = min(sy,iqr/1.34_dp)*(normal_ppf(quantile+h_prob)-normal_ppf(quantile-h_prob))
        if (.not. ieee_is_finite(h)) then
            fit%message = 'Nonfinite kernel density bandwidth'
            return
        end if
        if (h <= tiny(h)) then
            fit%message = 'Zero kernel density bandwidth'
            return
        end if
        density = 0.0_dp
        do i=1,n
            density = density + quantreg_kernel(e(i)/h,trim(fit%kernel))
        end do
        density = density/(real(n,dp)*h)
        if (.not. ieee_is_finite(density) .or. density <= tiny(density)) then
            fit%message = 'Zero or nonfinite estimated residual density'
            return
        end if
        xtxi = ls%normalized_cov_params
        if (fit%vcov == 'iid') then
            cov = quantile*(1.0_dp-quantile)/(density*density)*xtxi
        else
            do i=1,n
                if (e(i) > 0.0_dp) then
                    d(i) = (quantile/density)**2
                else
                    d(i) = ((1.0_dp-quantile)/density)**2
                end if
            end do
            xtdx = 0.0_dp
            do i=1,n
                do j=1,k
                    xtdx(:,j) = xtdx(:,j)+d(i)*design(i,:)*design(i,j)
                end do
            end do
            cov = matmul(xtxi,matmul(xtdx,xtxi))
        end if
        cov = 0.5_dp*(cov + transpose(cov))
        if (.not. all(ieee_is_finite(cov))) then
            fit%message = 'Invalid quantile covariance'
            return
        end if
        do j=1,k
            if (cov(j,j) <= 0.0_dp) then
                fit%message = 'Nonpositive covariance diagonal'
                return
            end if
        end do
        fit%params = beta
        fit%cov_params = cov
        allocate(fit%bse(k),fit%tvalues(k),fit%pvalues(k))
        do j=1,k
            fit%bse(j) = sqrt(cov(j,j))
        end do
        fit%tvalues = beta/fit%bse
        fit%pvalues = 2.0_dp*t_sf(abs(fit%tvalues),real(n-k,dp))
        fit%fittedvalues = matmul(design,beta)
        fit%resid = e
        fit%exog = design
        fit%df_resid = n-k
        fit%bandwidth = h
        fit%sparsity = 1.0_dp/density
        fit%check_loss = quantreg_check_loss(e,quantile)
        pct = quantile_percentile(y,quantile)
        loss_null = quantreg_check_loss(y-pct,quantile)
        if (loss_null > 0.0_dp) then
            fit%prsquared = 1.0_dp-fit%check_loss/loss_null
        end if
        fit%status = 0
        fit%message = 'OK'
    end function quantreg_fit

    function quantreg_predict(self, new_exog) result(yhat)
        class(quantreg_results), intent(in) :: self !! fitted quantile regression
        real(dp), intent(in) :: new_exog(:,:)       !! new design rows; intercept optional if auto-added
        real(dp), allocatable :: yhat(:)           !! fitted conditional quantiles; empty for bad shapes
        integer :: k
        if (self%status /= 0) then
            allocate(yhat(0))
            return
        end if
        k = size(self%params)
        if (self%inserted_intercept .and. size(new_exog,2) == k-1) then
            yhat = self%params(1)+matmul(new_exog,self%params(2:))
        else if (size(new_exog,2) == k) then
            yhat = matmul(new_exog,self%params)
        else
            allocate(yhat(0))
        end if
    end function quantreg_predict

    function quantreg_conf_int(self, alpha) result(interval)
        class(quantreg_results), intent(in) :: self !! fitted model
        real(dp), optional, intent(in) :: alpha    !! two-sided significance level, default .05
        real(dp), allocatable :: interval(:,:)     !! coefficient CI, shape (k,2); empty on error
        real(dp) :: level, threshold
        integer :: k
        allocate(interval(0,2))
        if (self%status /= 0) return
        level = 0.05_dp
        if (present(alpha)) level = alpha
        if (.not. ieee_is_finite(level)) return
        if (level <= 0.0_dp .or. level >= 1.0_dp) return
        threshold = t_ppf(1.0_dp-0.5_dp*level,real(self%df_resid,dp))
        k = size(self%params)
        deallocate(interval)
        allocate(interval(k,2))
        interval(:,1) = self%params-threshold*self%bse
        interval(:,2) = self%params+threshold*self%bse
    end function quantreg_conf_int

    pure real(dp) function quantreg_kernel(u, kernel) result(v)
        real(dp), intent(in) :: u                   !! scaled residual
        character(len=*), intent(in) :: kernel     !! kernel choice
        real(dp) :: a
        a = abs(u)
        v = 0.0_dp
        select case (kernel)
        case ('gau')
            v = normal_pdf(u)
        case ('epa')
            if (a <= 1.0_dp) v = 0.75_dp*(1.0_dp-u*u)
        case ('biw')
            if (a <= 1.0_dp) v = 15.0_dp/16.0_dp*(1.0_dp-u*u)**2
        case ('cos')
            if (a <= 0.5_dp) v = 1.0_dp+cos(2.0_dp*acos(-1.0_dp)*u)
        case ('par')
            if (a <= 0.5_dp) then
                v = 4.0_dp/3.0_dp-8.0_dp*u*u+8.0_dp*a*a*a
            else if (a <= 1.0_dp) then
                v = 8.0_dp*(1.0_dp-a)**3/3.0_dp
            end if
        end select
    end function quantreg_kernel

    pure real(dp) function quantreg_check_loss(e,q) result(loss)
        real(dp), intent(in) :: e(:)                !! residuals
        real(dp), intent(in) :: q                   !! quantile
        loss = sum(max(q*e,(q-1.0_dp)*e))
    end function quantreg_check_loss

    real(dp) function quantile_percentile(data,p) result(value)
        !! NumPy 'linear' percentile interpolation on a sorted copy.
        real(dp), intent(in) :: data(:)             !! input data, nonempty
        real(dp), intent(in) :: p                   !! percentile in [0,1]
        real(dp), allocatable :: scratch(:)
        real(dp) :: location, frac
        integer :: low
        scratch = data
        call quicksort(scratch,1,size(scratch))
        location = 1.0_dp+real(size(data)-1,dp)*p
        low = floor(location)
        low = max(1,min(low,size(data)))
        frac = location-real(low,dp)
        if (low >= size(data)) then
            value = scratch(size(data))
        else
            value = scratch(low)*(1.0_dp-frac)+scratch(low+1)*frac
        end if
    end function quantile_percentile

    recursive subroutine quicksort(a,left,right)
        real(dp), intent(inout) :: a(:)             !! numbers to sort in place
        integer, intent(in) :: left                 !! first subscript, inclusive
        integer, intent(in) :: right                !! last subscript, inclusive
        integer :: i,j
        real(dp) :: pivot,tmp
        if (left >= right) return
        i=left
        j=right
        pivot=a(left+(right-left)/2)
        do
            do while (a(i) < pivot)
                i=i+1
            end do
            do while (a(j) > pivot)
                j=j-1
            end do
            if (i > j) exit
            tmp=a(i)
            a(i)=a(j)
            a(j)=tmp
            i=i+1
            j=j-1
            if (i > j) exit
        end do
        if (left < j) call quicksort(a,left,j)
        if (i < right) call quicksort(a,i,right)
    end subroutine quicksort

end module statsmodels_quantile
