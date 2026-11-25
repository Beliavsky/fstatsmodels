! SPDX-License-Identifier: MIT
! Robust linear regression (statsmodels.RLM-style M estimation).
! Based on the public mathematical definitions of Huber, Tukey and Hampel
! M estimators and the H1/H2/H3 covariance conventions in statsmodels.
module statsmodels_robust
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_regression, only: regression_results, ols, wls, add_constant
    use scifort_normal, only: normal_sf
    use statsmodels_robust_scale, only : robust_mad, robust_iqr, qn_scale, &
        huber_proposal2, huber_scale_fit, robust_scale_results
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: mad_normalizer = 0.6744897501960817_dp
    public :: rlm_fit, rlm_results
    public :: robust_mad, robust_iqr, qn_scale, huber_proposal2, &
        huber_scale_fit, robust_scale_results

    type :: rlm_results
        !! Robust M-estimation result. H1/H2/H3 are asymptotic covariances.
        real(dp), allocatable :: params(:)          !! coefficients, length k
        real(dp), allocatable :: bse(:)             !! robust standard errors
        real(dp), allocatable :: zvalues(:)         !! asymptotic z statistics
        real(dp), allocatable :: pvalues(:)         !! asymptotic normal p-values
        real(dp), allocatable :: cov_params(:,:)    !! estimated covariance of coefficients
        real(dp), allocatable :: fittedvalues(:)    !! fitted responses, n
        real(dp), allocatable :: resid(:)           !! response residuals, n
        real(dp), allocatable :: weights(:)         !! final IRLS weights, n (can contain zero)
        real(dp), allocatable :: exog(:,:)          !! fitted design matrix (n,k)
        real(dp) :: scale = 0.0_dp                 !! MAD scale of residuals
        integer :: nobs = 0                       !! number of observations
        integer :: df_resid = 0                   !! n - number of regressors
        integer :: iterations = 0                 !! number of reweighting iterations
        integer :: status = 1                     !! 0 success; nonzero failure
        logical :: converged = .false.            !! IRLS termination criterion met
        logical :: inserted_intercept = .false.   !! true if intercept was prepended
        character(len=16) :: norm = 'huber'        !! huber, tukey or hampel
        character(len=2) :: cov_type = 'H1'        !! H1, H2 or H3
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: predict => rlm_predict
    end type rlm_results

contains

    function rlm_fit(y, x, norm, add_intercept, tuning, cov_type, max_iter, tol, update_scale, &
                     hampel_a, hampel_b, hampel_c) result(fit)
        !! Fit robust regression using M-estimation / iteratively reweighted least squares.
        real(dp), intent(in) :: y(:)                  !! response, n
        real(dp), intent(in) :: x(:,:)                !! predictors (n,k), without automatic intercept
        character(len=*), optional, intent(in) :: norm !! huber(default), tukey, hampel
        logical, optional, intent(in) :: add_intercept !! add intercept if absent; default false
        real(dp), optional, intent(in) :: tuning     !! Huber c (default 1.345); Tukey c (default 4.685)
        character(len=*), optional, intent(in) :: cov_type !! H1(default), H2 or H3
        integer, optional, intent(in) :: max_iter   !! maximum IRLS iterations, default 100
        real(dp), optional, intent(in) :: tol       !! relative convergence criterion, default 1e-10
        logical, optional, intent(in) :: update_scale !! update MAD after each iteration, default true
        real(dp), optional, intent(in) :: hampel_a  !! Hampel a, default 2
        real(dp), optional, intent(in) :: hampel_b  !! Hampel b, default 4
        real(dp), optional, intent(in) :: hampel_c  !! Hampel c, default 8
        type(rlm_results) :: fit                   !! estimates, covariance, weights, status
        type(regression_results) :: ls, weighted
        real(dp), allocatable :: design(:,:), beta(:), new_beta(:), r(:), u(:), weights(:), &
            psi(:), psip(:), gram(:,:), wgram(:,:), inverse_wgram(:,:), covariance(:,:)
        real(dp) :: cutoff, ha, hb, hc, tolerance, old_scale, current_scale, m, var_psi_prime, &
            correction, p2, ps2, coefficient, bnorm
        integer :: n, k, i, j, iteration, maxit, inv_status
        logical :: change_scale, with_constant
        character(len=16) :: choice
        character(len=2) :: covariance_choice

        n = size(y)
        fit%nobs = n
        if (n < 3 .or. size(x,1) /= n .or. size(x,2) < 1) then
            fit%message = 'Need y(n), X(n,k), n>=3 and k>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            fit%message = 'Nonfinite response or predictor'
            return
        end if
        choice = 'huber'
        if (present(norm)) choice = trim(norm)
        if (choice /= 'huber' .and. choice /= 'tukey' .and. choice /= 'hampel') then
            fit%message = 'norm must be huber, tukey or hampel'
            return
        end if
        fit%norm = choice
        covariance_choice = 'H1'
        if (present(cov_type)) covariance_choice = trim(cov_type)
        if (covariance_choice /= 'H1' .and. covariance_choice /= 'H2' .and. covariance_choice /= 'H3') then
            fit%message = 'cov_type must be H1, H2 or H3'
            return
        end if
        fit%cov_type = covariance_choice
        cutoff = 1.345_dp
        if (choice == 'tukey') cutoff = 4.685_dp
        if (present(tuning)) cutoff = tuning
        ha = 2.0_dp
        hb = 4.0_dp
        hc = 8.0_dp
        if (present(hampel_a)) ha = hampel_a
        if (present(hampel_b)) hb = hampel_b
        if (present(hampel_c)) hc = hampel_c
        if (.not. ieee_is_finite(cutoff) .or. cutoff <= 0.0_dp .or. &
            .not. ieee_is_finite(ha) .or. .not. ieee_is_finite(hb) .or. .not. ieee_is_finite(hc) .or. &
            ha <= 0.0_dp .or. ha >= hb .or. hb >= hc) then
            fit%message = 'Invalid robust tuning constants'
            return
        end if
        maxit = 100
        if (present(max_iter)) maxit = max_iter
        tolerance = 1.0e-10_dp
        if (present(tol)) tolerance = tol
        if (maxit < 1 .or. .not. ieee_is_finite(tolerance) .or. tolerance <= 0.0_dp) then
            fit%message = 'max_iter and tol must be positive'
            return
        end if
        change_scale = .true.
        if (present(update_scale)) change_scale = update_scale
        with_constant = .false.
        if (present(add_intercept)) with_constant = add_intercept
        design = x
        if (with_constant) then
            design = add_constant(x)
            fit%inserted_intercept = size(design,2) > size(x,2)
        end if
        k = size(design,2)
        if (n <= k) then
            fit%message = 'Need more observations than predictors'
            return
        end if
        ls = ols(y, design)
        if (ls%status /= 0 .or. ls%rank /= k) then
            fit%message = 'Design matrix must have full column rank'
            return
        end if
        beta = ls%params
        r = y - matmul(design,beta)
        current_scale = median_absolute(r) / mad_normalizer
        if (current_scale <= tiny(1.0_dp) .or. .not. ieee_is_finite(current_scale)) then
            fit%message = 'Zero or invalid initial MAD scale'
            return
        end if
        allocate(u(n), weights(n), psi(n), psip(n), new_beta(k))
        do iteration=1,maxit
            u = r/current_scale
            call robust_psi(u, choice, cutoff, ha, hb, hc, weights, psi, psip)
            ! Tukey and Hampel assign exactly zero weights to distant outliers;
            ! the shared WLS solver requires strictly positive weights. The
            ! tiny floor is for the numerical solve only, not reported weights.
            weighted = wls(y, design, max(weights, 1.0e-14_dp))
            if (weighted%status /= 0 .or. weighted%rank /= k) then
                fit%message = 'IRLS weighted least squares failed'
                return
            end if
            new_beta = weighted%params
            r = y - matmul(design,new_beta)
            old_scale = current_scale
            if (change_scale) current_scale = median_absolute(r)/mad_normalizer
            fit%iterations = iteration
            bnorm = max(1.0_dp, maxval(abs(new_beta)))
            fit%converged = (maxval(abs(new_beta-beta)) <= tolerance*bnorm) .and. &
                (abs(current_scale-old_scale) <= tolerance*max(1.0_dp, old_scale))
            beta = new_beta
            if (.not. ieee_is_finite(current_scale) .or. current_scale <= tiny(1.0_dp)) then
                fit%message = 'Zero or invalid MAD scale in IRLS'
                return
            end if
            if (fit%converged) exit
        end do
        if (.not. fit%converged) then
            fit%message = 'IRLS did not converge within max_iter'
            return
        end if
        u = r/current_scale
        call robust_psi(u, choice, cutoff, ha, hb, hc, weights, psi, psip)
        m = sum(psip)/real(n,dp)
        if (abs(m) < 1.0e-12_dp) then
            fit%message = 'Mean psi derivative too small for robust covariance'
            return
        end if
        p2 = sum(psip*psip)/real(n,dp)
        var_psi_prime = max(0.0_dp,p2-m*m)
        correction = 1.0_dp + (real(k,dp)/real(n,dp)) * var_psi_prime/(m*m)
        ps2 = sum(psi*psi)/real(n-k,dp)*current_scale*current_scale
        gram = matmul(transpose(design),design)
        select case (covariance_choice)
        case ('H1')
            covariance = correction**2 * ps2/(m*m) * ls%normalized_cov_params
        case ('H2','H3')
            allocate(wgram(k,k), inverse_wgram(k,k))
            wgram = 0.0_dp
            do i=1,n
                do j=1,k
                    wgram(:,j) = wgram(:,j) + psip(i)*design(i,:)*design(i,j)
                end do
            end do
            call inverse_pivoted(wgram,inverse_wgram,inv_status)
            if (inv_status /= 0) then
                fit%message = 'Psi derivative information matrix singular'
                return
            end if
            if (covariance_choice == 'H2') then
                covariance = correction*ps2/m * inverse_wgram
            else
                covariance = ps2/correction * matmul(inverse_wgram,matmul(gram,inverse_wgram))
            end if
        end select
        covariance = 0.5_dp*(covariance+transpose(covariance))
        if (.not. all(ieee_is_finite(covariance))) then
            fit%message = 'Nonfinite robust covariance'
            return
        end if
        do j=1,k
            if (covariance(j,j) <= 0.0_dp) then
                fit%message = 'Robust covariance not positive on diagonal'
                return
            end if
        end do
        fit%params = beta
        fit%cov_params = covariance
        allocate(fit%bse(k),fit%zvalues(k),fit%pvalues(k))
        do j=1,k
            fit%bse(j) = sqrt(covariance(j,j))
        end do
        fit%zvalues = beta/fit%bse
        fit%pvalues = 2.0_dp*normal_sf(abs(fit%zvalues))
        fit%weights = weights
        fit%fittedvalues = matmul(design,beta)
        fit%resid = r
        fit%exog = design
        fit%scale = current_scale
        fit%df_resid = n-k
        fit%status = 0
        fit%message = 'OK'
    end function rlm_fit

    subroutine robust_psi(u, choice, cutoff, ha, hb, hc, weight, psi, psip)
        real(dp), intent(in) :: u(:)               !! standardized residuals
        character(len=*), intent(in) :: choice    !! robust norm identifier
        real(dp), intent(in) :: cutoff             !! Huber/Tukey tuning
        real(dp), intent(in) :: ha                 !! Hampel first threshold
        real(dp), intent(in) :: hb                 !! Hampel second threshold
        real(dp), intent(in) :: hc                 !! Hampel third threshold
        real(dp), intent(out) :: weight(:)         !! psi(u)/u, with continuous zero limit
        real(dp), intent(out) :: psi(:)            !! influence function
        real(dp), intent(out) :: psip(:)           !! derivative of psi
        real(dp) :: az, t
        integer :: i
        weight = 0.0_dp
        psi = 0.0_dp
        psip = 0.0_dp
        do i=1,size(u)
            az = abs(u(i))
            select case(choice)
            case ('huber')
                if (az <= cutoff) then
                    weight(i) = 1.0_dp
                    psip(i) = 1.0_dp
                else
                    weight(i) = cutoff/az
                end if
            case ('tukey')
                if (az <= cutoff) then
                    t = 1.0_dp - (u(i)/cutoff)**2
                    weight(i) = t*t
                    psip(i) = t*(1.0_dp-5.0_dp*(u(i)/cutoff)**2)
                end if
            case ('hampel')
                if (az <= ha) then
                    weight(i) = 1.0_dp
                    psip(i) = 1.0_dp
                else if (az <= hb) then
                    weight(i) = ha/az
                else if (az <= hc) then
                    weight(i) = ha*(hc-az)/(az*(hc-hb))
                    psip(i) = -ha/(hc-hb)
                end if
            end select
            psi(i) = weight(i)*u(i)
        end do
    end subroutine robust_psi

    function median_absolute(x) result(v)
        !! MAD about zero, matching statsmodels.robust.scale.mad(resid, center=0).
        real(dp), intent(in) :: x(:)        !! residual sample
        real(dp) :: v                     !! median absolute deviation before normalization
        real(dp), allocatable :: sorted(:)
        integer :: n
        sorted = abs(x)
        n = size(sorted)
        if (n == 0) then
            v = 0.0_dp
            return
        end if
        call quick_sort(sorted,1,n)
        if (mod(n,2) == 1) then
            v = sorted((n+1)/2)
        else
            v = 0.5_dp*(sorted(n/2)+sorted(n/2+1))
        end if
    end function median_absolute

    recursive subroutine quick_sort(a,left,right)
        real(dp), intent(inout) :: a(:) !! data sorted in place
        integer, intent(in) :: left    !! first included index
        integer, intent(in) :: right   !! last included index
        real(dp) :: pivot, swap
        integer :: i, j
        if (left >= right) return
        i = left
        j = right
        pivot = a(left+(right-left)/2)
        do
            do while (a(i) < pivot)
                i = i+1
            end do
            do while (a(j) > pivot)
                j = j-1
            end do
            if (i > j) exit
            swap = a(i)
            a(i) = a(j)
            a(j) = swap
            i = i+1
            j = j-1
            if (i > j) exit
        end do
        if (left < j) call quick_sort(a,left,j)
        if (i < right) call quick_sort(a,i,right)
    end subroutine quick_sort

    subroutine inverse_pivoted(a, ainverse, status)
        !! Small dense inverse with scaled partial pivoting, used only for H2/H3.
        real(dp), intent(in) :: a(:,:)             !! square information matrix
        real(dp), intent(out) :: ainverse(:,:)     !! inverse matrix on success
        integer, intent(out) :: status              !! 0 success, 1 ill conditioned
        real(dp), allocatable :: b(:,:), row_scale(:)
        real(dp) :: factor, mx, tmp
        integer :: n, i, j, k, ipiv
        n = size(a,1)
        status = 1
        ainverse = 0.0_dp
        if (n == 0 .or. size(a,2) /= n .or. size(ainverse,1) /= n .or. size(ainverse,2) /= n) return
        b = a
        allocate(row_scale(n))
        do i=1,n
            ainverse(i,i) = 1.0_dp
            row_scale(i) = maxval(abs(a(i,:)))
        end do
        if (any(row_scale <= tiny(1.0_dp))) return
        do k=1,n
            ipiv = k
            mx = abs(b(k,k))/row_scale(k)
            do i=k+1,n
                if (abs(b(i,k))/row_scale(i) > mx) then
                    mx = abs(b(i,k))/row_scale(i)
                    ipiv = i
                end if
            end do
            if (mx < 1.0e-12_dp) return
            if (ipiv /= k) then
                do j=1,n
                    tmp=b(k,j); b(k,j)=b(ipiv,j); b(ipiv,j)=tmp
                    tmp=ainverse(k,j); ainverse(k,j)=ainverse(ipiv,j); ainverse(ipiv,j)=tmp
                end do
                tmp=row_scale(k); row_scale(k)=row_scale(ipiv); row_scale(ipiv)=tmp
            end if
            factor = b(k,k)
            b(k,:) = b(k,:)/factor
            ainverse(k,:) = ainverse(k,:)/factor
            do i=1,n
                if (i == k) cycle
                factor = b(i,k)
                b(i,:) = b(i,:) - factor*b(k,:)
                ainverse(i,:) = ainverse(i,:) - factor*ainverse(k,:)
            end do
        end do
        if (.not. all(ieee_is_finite(ainverse))) return
        status = 0
    end subroutine inverse_pivoted

    function rlm_predict(self, x) result(yhat)
        class(rlm_results), intent(in) :: self        !! fitted robust model
        real(dp), intent(in) :: x(:,:)               !! predictors, n_new x original k (or fitted design)
        real(dp), allocatable :: yhat(:)            !! predictions, n_new; empty on shape error
        real(dp), allocatable :: design(:,:)
        if (.not. allocated(self%params)) then
            allocate(yhat(0))
            return
        end if
        if (size(x,2) == size(self%params)) then
            design = x
        else if (self%inserted_intercept .and. size(x,2)+1 == size(self%params)) then
            allocate(design(size(x,1),size(x,2)+1))
            design(:,1) = 1.0_dp
            design(:,2:) = x
        else
            allocate(yhat(0))
            return
        end if
        yhat = matmul(design,self%params)
    end function rlm_predict
end module statsmodels_robust
