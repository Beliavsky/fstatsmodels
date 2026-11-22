! SPDX-License-Identifier: MIT
! Independent portable Fortran implementation of the classical dimension-
! reduction algorithms in statsmodels.regression.dimred (BSD-3-Clause).
module statsmodels_dimred
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64

    public :: dimred_results
    public :: sir_fit, phd_fit, save_fit
    public :: sliced_inverse_regression_fit
    public :: principal_hessian_directions_fit
    public :: sliced_average_variance_fit

    type :: dimred_results
        !! Each column of params spans one estimated dimension-reduction direction.
        real(dp), allocatable :: params(:,:)     !! (p,p), decreasing eigs or |eigs| for PHD
        real(dp), allocatable :: eigs(:)         !! (p), corresponding eigenvalues
        integer, allocatable :: slice_sizes(:)  !! sizes of response-ordered slices
        integer :: n_slices = 0                 !! number of slices (SIR and SAVE only)
        integer :: status = 1                   !! 0 success, 1 invalid, 2 singular, 3 eigensolver
        character(len=160) :: message = 'Not calculated'
    end type dimred_results

    interface sir_fit
        module procedure sliced_inverse_regression_fit
    end interface
    interface phd_fit
        module procedure principal_hessian_directions_fit
    end interface
    interface save_fit
        module procedure sliced_average_variance_fit
    end interface

contains

    function sliced_inverse_regression_fit(endog, exog, slice_n) result(out)
        !! SIR: eigenvectors of Cov(E[Z|slice]), mapped to original X coordinates.
        !! Matches statsmodels' n_slice=floor(n/slice_n) and array_split convention.
        real(dp), intent(in) :: endog(:)     !! response, n observations
        real(dp), intent(in) :: exog(:,:)    !! explanatory variables, (n,p)
        integer, optional, intent(in) :: slice_n !! target observations per slice, default 20
        type(dimred_results) :: out
        real(dp), allocatable :: z(:,:), chol(:,:), means(:), kernel(:,:)
        real(dp), allocatable :: vec(:,:), vals(:), linv(:,:)
        integer, allocatable :: starts(:), counts(:)
        integer :: n, p, ns, i, j, n_target, istat
        logical :: ok

        if (.not. valid_input(endog, exog, out)) return
        n = size(endog)
        p = size(exog, 2)
        n_target = 20
        if (present(slice_n)) n_target = slice_n
        if (n_target < 1 .or. n_target > n) then
            out%message = 'slice_n must be positive and not exceed the sample size'
            return
        end if
        ns = n / n_target
        call prep_slices(endog, exog, ns, z, chol, starts, counts, istat)
        if (istat /= 0) then
            out%status = istat
            out%message = 'Predictor covariance is singular or numerically degenerate'
            return
        end if
        allocate(means(p), kernel(p,p))
        kernel = 0.0_dp
        do i = 1, ns
            means = sum(z(starts(i):starts(i)+counts(i)-1,:), dim=1) / real(counts(i), dp)
            do j = 1, p
                kernel(:,j) = kernel(:,j) + (real(counts(i),dp)/real(n,dp))*means*means(j)
            end do
        end do
        call symmetric_eigen(kernel, vals, vec, .false., ok)
        if (.not. ok) then
            out%status = 3
            out%message = 'Symmetric eigenvalue decomposition did not converge'
            return
        end if
        call triangular_inverse(chol, linv)
        out%params = matmul(transpose(linv), vec)
        out%eigs = vals
        out%n_slices = ns
        out%slice_sizes = counts
        out%status = 0
        out%message = 'OK'
    end function sliced_inverse_regression_fit

    function principal_hessian_directions_fit(endog, exog, resid) result(out)
        !! PHD: symmetric whitening of inv(cov(X))*E[(Y-EY)(X-EX)(X-EX)^T].
        !! Eigenvalues sorted by magnitude and Euclidean-unit eigenvectors.
        real(dp), intent(in) :: endog(:)      !! response, n observations
        real(dp), intent(in) :: exog(:,:)     !! covariates, (n,p)
        logical, optional, intent(in) :: resid !! remove linear dependence first, default false
        type(dimred_results) :: out
        real(dp), allocatable :: xc(:,:), yc(:), covx(:,:), cm(:,:), chol(:,:)
        real(dp), allocatable :: linv(:,:), vec(:,:), vals(:), kernel(:,:), coef(:)
        real(dp) :: normv
        integer :: n, p, i, j
        logical :: ok, residualize

        if (.not. valid_input(endog, exog, out)) return
        n = size(endog)
        p = size(exog, 2)
        allocate(xc(n,p), yc(n), covx(p,p), cm(p,p))
        do j = 1, p
            xc(:,j) = exog(:,j) - sum(exog(:,j))/real(n,dp)
        end do
        yc = endog - sum(endog)/real(n,dp)
        covx = matmul(transpose(xc), xc)/real(n-1,dp)  ! np.cov ddof=1
        call cholesky_factor(covx, chol, ok)
        if (.not. ok) then
            out%status = 2
            out%message = 'Predictor sample covariance is not positive definite'
            return
        end if
        residualize = .false.
        if (present(resid)) residualize = resid
        if (residualize) then
            allocate(coef(p))
            coef = matmul(transpose(xc), yc)/real(n-1,dp)
            call chol_solve(chol, coef)
            yc = yc - matmul(xc, coef)
        end if
        cm = 0.0_dp
        do i = 1, n
            do j = 1, p
                cm(:,j) = cm(:,j) + (yc(i)/real(n,dp))*xc(i,:)*xc(i,j)
            end do
        end do
        call triangular_inverse(chol, linv)
        kernel = matmul(matmul(linv, cm), transpose(linv))
        kernel = 0.5_dp*(kernel + transpose(kernel))
        call symmetric_eigen(kernel, vals, vec, .true., ok)
        if (.not. ok) then
            out%status = 3
            out%message = 'Symmetric eigenvalue decomposition did not converge'
            return
        end if
        out%params = matmul(transpose(linv), vec)
        do j = 1, p
            normv = sqrt(dot_product(out%params(:,j),out%params(:,j)))
            out%params(:,j) = out%params(:,j)/normv
        end do
        out%eigs = vals
        out%status = 0
        out%message = 'OK'
    end function principal_hessian_directions_fit

    function sliced_average_variance_fit(endog, exog, slice_n, bc) result(out)
        !! SAVE / bias-corrected CSAVE, using sample within-slice covariance.
        !! Original statsmodels weighting divides sum(n_slice*(I-C_slice)^2)
        !! by the NUMBER of slices (not by number of observations).
        real(dp), intent(in) :: endog(:)     !! response, n observations
        real(dp), intent(in) :: exog(:,:)    !! explanatory variables, (n,p)
        integer, optional, intent(in) :: slice_n  !! target observations per slice, default 50
        logical, optional, intent(in) :: bc       !! Li-Zhu bias correction, default false
        type(dimred_results) :: out
        real(dp), allocatable :: z(:,:), chol(:,:), cv(:,:,:), meanx(:)
        real(dp), allocatable :: kernel(:,:), eye(:,:), diff(:,:), avg(:,:), av(:,:), vn(:,:)
        real(dp), allocatable :: vec(:,:), vals(:), linv(:,:), r(:)
        integer, allocatable :: starts(:), counts(:)
        real(dp) :: c, k1, k2, norm2
        integer :: n, p, ns, n_target, i, j, k, istat
        logical :: corrected, ok

        if (.not. valid_input(endog, exog, out)) return
        n = size(endog)
        p = size(exog,2)
        n_target = 50
        if (present(slice_n)) n_target = slice_n
        if (n_target < 2 .or. n_target > n) then
            out%message = 'SAVE requires slice_n >= 2 and slice_n <= sample size'
            return
        end if
        ns = n / n_target
        call prep_slices(endog, exog, ns, z, chol, starts, counts, istat)
        if (istat /= 0) then
            out%status = istat
            out%message = 'Predictor covariance is singular or numerically degenerate'
            return
        end if
        if (minval(counts) < 2) then
            out%message = 'SAVE needs at least two observations in every slice'
            return
        end if
        allocate(cv(p,p,ns), meanx(p), eye(p,p), diff(p,p), kernel(p,p))
        allocate(avg(p,p), av(p,p), vn(p,p), r(p))
        eye = 0.0_dp
        do i = 1, p
            eye(i,i) = 1.0_dp
        end do
        corrected = .false.
        if (present(bc)) corrected = bc
        avg = 0.0_dp
        av = 0.0_dp
        vn = 0.0_dp
        kernel = 0.0_dp
        do k = 1, ns
            meanx = sum(z(starts(k):starts(k)+counts(k)-1,:),dim=1) / real(counts(k),dp)
            cv(:,:,k) = 0.0_dp
            do i = starts(k), starts(k)+counts(k)-1
                r = z(i,:) - meanx
                do j = 1, p
                    cv(:,j,k) = cv(:,j,k) + r*r(j)/real(counts(k)-1,dp)
                end do
                if (corrected) then
                    norm2 = dot_product(r,r)
                    do j = 1, p
                        vn(:,j) = vn(:,j) + r*r(j)*(norm2/real(n,dp))
                    end do
                end if
            end do
            if (corrected) then
                avg = avg + cv(:,:,k)/real(ns,dp)
                av = av + matmul(cv(:,:,k), cv(:,:,k))/real(ns,dp)
            else
                diff = eye - cv(:,:,k)
                kernel = kernel + real(counts(k),dp)*matmul(diff,diff)/real(ns,dp)
            end if
        end do
        if (corrected) then
            c = real(n,dp)/real(ns,dp)
            k1 = c*(c-1.0_dp)/((c-1.0_dp)**2 + 1.0_dp)
            k2 = (c-1.0_dp)/((c-1.0_dp)**2 + 1.0_dp)
            kernel = eye - 2.0_dp*avg + k1*av - k2*vn
        end if
        kernel = 0.5_dp*(kernel + transpose(kernel))
        call symmetric_eigen(kernel, vals, vec, .false., ok)
        if (.not. ok) then
            out%status = 3
            out%message = 'Symmetric eigenvalue decomposition did not converge'
            return
        end if
        call triangular_inverse(chol, linv)
        out%params = matmul(transpose(linv), vec)
        out%eigs = vals
        out%n_slices = ns
        out%slice_sizes = counts
        out%status = 0
        out%message = 'OK'
    end function sliced_average_variance_fit

    logical function valid_input(y,x,out) result(ok)
        real(dp), intent(in) :: y(:)   !! n observations
        real(dp), intent(in) :: x(:,:) !! n by p design matrix
        type(dimred_results), intent(inout) :: out !! result status and diagnostics
        ok = .false.
        if (size(y) < 2 .or. size(x,2) < 1 .or. size(x,1) /= size(y)) then
            out%message = 'Require n >= 2, p >= 1 and size(endog) == size(exog,1)'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            out%message = 'endog and exog must be finite'
            return
        end if
        ok = .true.
    end function valid_input

    subroutine prep_slices(y,x,ns,z,chol,starts,counts,status)
        real(dp), intent(in) :: y(:)   !! responses for sorting
        real(dp), intent(in) :: x(:,:) !! n by p predictors
        integer, intent(in) :: ns     !! number of slices, at least one
        real(dp), allocatable, intent(out) :: z(:,:)    !! sorted and whitened predictors
        real(dp), allocatable, intent(out) :: chol(:,:) !! lower Cholesky of population cov
        integer, allocatable, intent(out) :: starts(:) !! starting row for each slice
        integer, allocatable, intent(out) :: counts(:) !! number of rows in each slice
        integer, intent(out) :: status                 !! 0 success, 2 covariance singular
        real(dp), allocatable :: centered(:,:), covx(:,:)
        integer, allocatable :: order(:)
        integer :: n,p,i,j,k
        logical :: ok

        status = 2
        n = size(y)
        p = size(x,2)
        allocate(centered(n,p), covx(p,p), z(n,p), starts(ns), counts(ns))
        do j = 1, p
            centered(:,j) = x(:,j) - sum(x(:,j))/real(n,dp)
        end do
        covx = matmul(transpose(centered),centered)/real(n,dp)
        call cholesky_factor(covx,chol,ok)
        if (.not. ok) return
        call stable_order(y,order)
        do i = 1, n
            k = order(i)
            do j = 1, p
                z(i,j) = (centered(k,j) - dot_product(chol(j,1:j-1),z(i,1:j-1)))/chol(j,j)
            end do
        end do
        counts = n/ns
        counts(1:mod(n,ns)) = counts(1:mod(n,ns)) + 1
        starts(1) = 1
        do i = 2, ns
            starts(i) = starts(i-1) + counts(i-1)
        end do
        status = 0
    end subroutine prep_slices

    subroutine stable_order(y,order)
        !! Stable bottom-up merge sorting of indices (ties retain source order).
        real(dp), intent(in) :: y(:)               !! key values, n
        integer, allocatable, intent(out) :: order(:) !! indices in ascending-key order
        integer, allocatable :: tmp(:)
        integer :: n, width, lo, mid, hi, i, j, k
        n = size(y)
        allocate(order(n), tmp(n))
        order = [(i,i=1,n)]
        width = 1
        do while (width < n)
            lo = 1
            do while (lo <= n)
                mid = min(lo+width-1,n)
                hi = min(lo+2*width-1,n)
                i = lo
                j = mid+1
                do k = lo,hi
                    if (i > mid) then
                        tmp(k) = order(j)
                        j = j+1
                    else if (j > hi) then
                        tmp(k) = order(i)
                        i = i+1
                    else if (y(order(i)) <= y(order(j))) then
                        tmp(k) = order(i)
                        i = i+1
                    else
                        tmp(k) = order(j)
                        j = j+1
                    end if
                end do
                lo = hi+1
            end do
            order = tmp
            width = 2*width
        end do
    end subroutine stable_order

    subroutine cholesky_factor(a,l,ok)
        !! Relative-pivot-checked lower Cholesky, without external LAPACK.
        real(dp), intent(in) :: a(:,:)            !! symmetric covariance, p by p
        real(dp), allocatable, intent(out) :: l(:,:) !! lower triangular Cholesky
        logical, intent(out) :: ok                !! success
        real(dp) :: diag_scale, q, cutoff
        integer :: p, i, j
        p = size(a,1)
        allocate(l(p,p))
        l = 0.0_dp
        ok = .false.
        if (size(a,2) /= p .or. .not. all(ieee_is_finite(a))) return
        diag_scale = 0.0_dp
        do i = 1, p
            diag_scale = max(diag_scale, abs(a(i,i)))
        end do
        if (diag_scale <= 0.0_dp) return
        cutoff = 64.0_dp*epsilon(1.0_dp)*real(max(1,p),dp)*diag_scale
        do i = 1, p
            do j = 1, i-1
                q = a(i,j) - dot_product(l(i,1:j-1),l(j,1:j-1))
                l(i,j) = q/l(j,j)
            end do
            q = a(i,i) - dot_product(l(i,1:i-1),l(i,1:i-1))
            if (.not. ieee_is_finite(q) .or. q <= cutoff) return
            l(i,i) = sqrt(q)
        end do
        ok = .true.
    end subroutine cholesky_factor

    subroutine chol_solve(l,b)
        !! Overwrite vector b by solution of (L L^T) x = b.
        real(dp), intent(in) :: l(:,:)    !! lower triangular Cholesky, p by p
        real(dp), intent(inout) :: b(:)   !! right-hand side and solution, p
        integer :: i, p
        p = size(b)
        do i = 1, p
            b(i) = (b(i)-dot_product(l(i,1:i-1),b(1:i-1)))/l(i,i)
        end do
        do i = p, 1, -1
            b(i) = (b(i)-dot_product(l(i+1:p,i),b(i+1:p)))/l(i,i)
        end do
    end subroutine chol_solve

    subroutine triangular_inverse(l,linv)
        !! Construct inverse of nonsingular lower triangular matrix L.
        real(dp), intent(in) :: l(:,:)       !! lower triangular matrix, p by p
        real(dp), allocatable, intent(out) :: linv(:,:) !! inverse, p by p
        integer :: i, j, p
        p = size(l,1)
        allocate(linv(p,p))
        linv = 0.0_dp
        do j = 1, p
            do i = j, p
                if (i == j) then
                    linv(i,j) = 1.0_dp/l(i,i)
                else
                    linv(i,j) = -dot_product(l(i,j:i-1),linv(j:i-1,j))/l(i,i)
                end if
            end do
        end do
    end subroutine triangular_inverse

    subroutine symmetric_eigen(a,eigs,vec,by_magnitude,ok)
        !! Jacobi eigendecomposition for small/medium real symmetric matrices.
        !! Return descending eigenvalues or descending absolute eigenvalues.
        real(dp), intent(in) :: a(:,:)  !! p by p symmetric matrix
        real(dp), allocatable, intent(out) :: eigs(:) !! sorted eigenvalues, p
        real(dp), allocatable, intent(out) :: vec(:,:) !! corresponding orthonormal eigenvectors
        logical, intent(in) :: by_magnitude  !! sort by abs(eigenvalue) if true
        logical, intent(out) :: ok           !! iteration convergence
        real(dp), allocatable :: work(:,:)
        real(dp) :: threshold, apq, tau, t, c, s, w, v, val, weight, candidate
        real(dp), allocatable :: scratch(:)
        integer :: p, i, j, k, ip, iq, iter, imax, limit
        p = size(a,1)
        allocate(eigs(p),vec(p,p),work(p,p),scratch(p))
        work = 0.5_dp*(a+transpose(a))
        vec = 0.0_dp
        do i = 1,p
            vec(i,i) = 1.0_dp
        end do
        ok = .false.
        if (.not. all(ieee_is_finite(work))) return
        threshold = 16.0_dp*epsilon(1.0_dp)*maxval(abs(work))
        limit = 100*p*p
        do iter = 1, limit
            apq = 0.0_dp
            ip = 1
            iq = 1
            do j = 2,p
                do i = 1,j-1
                    if (abs(work(i,j)) > apq) then
                        apq = abs(work(i,j))
                        ip = i
                        iq = j
                    end if
                end do
            end do
            if (apq <= threshold) then
                ok = .true.
                exit
            end if
            tau = (work(iq,iq)-work(ip,ip))/(2.0_dp*work(ip,iq))
            if (tau >= 0.0_dp) then
                t = 1.0_dp/(tau + sqrt(1.0_dp+tau*tau))
            else
                t = -1.0_dp/(-tau + sqrt(1.0_dp+tau*tau))
            end if
            c = 1.0_dp/sqrt(1.0_dp+t*t)
            s = t*c
            val = work(ip,iq)
            work(ip,ip) = work(ip,ip) - t*val
            work(iq,iq) = work(iq,iq) + t*val
            work(ip,iq) = 0.0_dp
            work(iq,ip) = 0.0_dp
            do k = 1,p
                if (k /= ip .and. k /= iq) then
                    w = work(k,ip)
                    v = work(k,iq)
                    work(k,ip) = c*w - s*v
                    work(ip,k) = work(k,ip)
                    work(k,iq) = s*w + c*v
                    work(iq,k) = work(k,iq)
                end if
                w = vec(k,ip)
                v = vec(k,iq)
                vec(k,ip) = c*w - s*v
                vec(k,iq) = s*w + c*v
            end do
        end do
        if (.not. ok) return
        do i = 1,p
            eigs(i) = work(i,i)
        end do
        do i = 1,p-1
            imax = i
            weight = eigs(i)
            if (by_magnitude) weight = abs(weight)
            do j = i+1,p
                candidate = eigs(j)
                if (by_magnitude) candidate = abs(candidate)
                if (candidate > weight) then
                    imax = j
                    weight = candidate
                end if
            end do
            if (imax /= i) then
                val = eigs(i)
                eigs(i) = eigs(imax)
                eigs(imax) = val
                scratch = vec(:,i)
                vec(:,i) = vec(:,imax)
                vec(:,imax) = scratch
            end if
        end do
    end subroutine symmetric_eigen

end module statsmodels_dimred
