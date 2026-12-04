! SPDX-License-Identifier: MIT
! Independent Fortran 2008 implementation of selected algorithms from
! statsmodels.stats.correlation_tools, verified against statsmodels 0.14.6.
! No external BLAS/LAPACK dependency (symmetric Jacobi eigensolver).
module statsmodels_correlation_tools
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    public :: corr_clipped, corr_nearest, cov_nearest, corr_thresholded
    public :: cov_ridge_regularize, correlation_dense
    public :: correlation_repair_results, thresholded_correlation_results
    public :: cov_nearest_factor_homog, corr_nearest_factor
    public :: factored_psd_matrix, factor_correlation_results
    public :: symmetric_eigen

    type :: correlation_repair_results
        real(dp), allocatable :: matrix(:,:)        !! repaired correlation/covariance
        real(dp), allocatable :: correlation(:,:)   !! covariance repair: intermediate correlation
        real(dp), allocatable :: standard_deviation(:) !! marginal standard deviations (after optional floor)
        real(dp) :: min_eigenvalue = 0.0_dp         !! minimum eigenvalue of output
        real(dp) :: frobenius_change = 0.0_dp       !! ||repaired - original||_F
        real(dp) :: ridge_added = 0.0_dp           !! diagonal shift for ridge procedure
        integer :: iterations = 0                  !! number of projection iterations
        integer :: status = 1                      !! 0 success; 2 iteration limit; 1 invalid
        character(len=180) :: message = 'Not computed'
        integer :: n_diagonal_raised = 0           !! variances raised by cov_nearest min_diag
    end type correlation_repair_results

    type :: thresholded_correlation_results
        integer, allocatable :: row(:)             !! 1-based sparse COO row indices
        integer, allocatable :: col(:)             !! 1-based sparse COO column indices
        real(dp), allocatable :: value(:)          !! nonzero row-wise correlations
        integer :: nrows = 0                       !! number of observations/rows
        integer :: nnz = 0                         !! sparse nonzero count
        integer :: status = 1                      !! 0 success
        character(len=180) :: message = 'Not computed'
    end type thresholded_correlation_results

    type :: factored_psd_matrix
        !! Symmetric PSD representation diag(diag)+root*transpose(root).
        real(dp), allocatable :: diag(:)     !! nonnegative diagonal, n
        real(dp), allocatable :: root(:,:)   !! n-by-r low-rank factor
        real(dp) :: frobenius_error = 0.0_dp !! Frobenius distance to target
        integer :: status = 1               !! 0 success, 1 invalid input
        character(len=180) :: message = 'Not computed'
    contains
        procedure :: to_matrix => factored_to_matrix
        procedure :: solve => factored_solve
        procedure :: logdet => factored_logdet
    end type factored_psd_matrix

    type :: factor_correlation_results
        !! Spectral projected gradient fit (Borsdorf--Higham--Raydan).
        type(factored_psd_matrix) :: corr !! fitted PSD correlation model
        real(dp) :: initial_objective = 0.0_dp !! initial squared error
        real(dp) :: objective = 0.0_dp         !! final squared Frobenius error
        real(dp) :: projected_gradient = 0.0_dp !! projected optimality residual
        integer :: iterations = 0               !! iterations completed
        integer :: status = 1                   !! 0 converged; 1 invalid; 2 nonconvergence
        logical :: converged = .false.           !! reached projected stationarity
        character(len=180) :: message = 'Not computed'
    end type factor_correlation_results

contains

    subroutine check_symmetric(a, status, message, unit_diagonal, positive_diagonal)
        real(dp), intent(in) :: a(:,:)               !! candidate square matrix
        integer, intent(out) :: status               !! 0 if admissible
        character(len=*), intent(out) :: message     !! diagnostic
        logical, intent(in) :: unit_diagonal         !! require correlation diagonal
        logical, intent(in) :: positive_diagonal     !! require strictly positive diagonal
        real(dp) :: mag
        integer :: n, j

        status = 1
        message = 'Input must be a nonempty square matrix'
        n = size(a,1)
        if (n == 0 .or. size(a,2) /= n) return
        message = 'Nonfinite matrix element'
        if (.not. all(ieee_is_finite(a))) return
        mag = max(1.0_dp,maxval(abs(a)))
        message = 'Input matrix must be symmetric'
        if (maxval(abs(a-transpose(a))) > 1.0e-10_dp*mag) return
        if (unit_diagonal) then
            message = 'A correlation matrix must have a unit diagonal'
            do j = 1,n
                if (abs(a(j,j)-1.0_dp) > 1.0e-8_dp) return
            end do
        end if
        if (positive_diagonal) then
            message = 'Covariance diagonal must be strictly positive'
            do j = 1,n
                if (a(j,j) <= 0.0_dp) return
            end do
        end if
        status = 0
        message = 'OK'
    end subroutine check_symmetric

    subroutine symmetric_eigen(a, eigenvalue, eigenvector, success)
        !! Classic maximum-pivot Jacobi diagonalization for small to medium
        !! symmetric matrices. Avoids any third-party linear algebra dependency.
        real(dp), intent(in) :: a(:,:)               !! symmetric n x n matrix
        real(dp), intent(out) :: eigenvalue(:)       !! diagonal eigenvalues, unsorted
        real(dp), intent(out) :: eigenvector(:,:)    !! orthonormal eigenvectors
        logical, intent(out) :: success              !! converged flag
        real(dp) :: work(size(a,1),size(a,1))
        real(dp) :: off, app, aqq, apq, tau, t, cs, sn, x, y, scale
        integer :: n, i, j, k, p, q, iteration

        n = size(a,1)
        work = 0.5_dp*(a+transpose(a))
        eigenvector = 0.0_dp
        do i = 1,n
            eigenvector(i,i) = 1.0_dp
        end do
        success = .true.
        if (n <= 1) then
            if (n == 1) eigenvalue(1) = work(1,1)
            return
        end if
        success = .false.
        do iteration = 1,100*n*n
            off = 0.0_dp
            p = 1
            q = 2
            do j = 2,n
                do i = 1,j-1
                    if (abs(work(i,j)) > off) then
                        off = abs(work(i,j))
                        p = i
                        q = j
                    end if
                end do
            end do
            scale = max(1.0_dp,maxval(abs(work)))
            if (off <= 4.0_dp*epsilon(1.0_dp)*scale) then
                success = .true.
                exit
            end if
            app = work(p,p)
            aqq = work(q,q)
            apq = work(p,q)
            tau = (aqq-app)/(2.0_dp*apq)
            t = sign(1.0_dp,tau)/(abs(tau)+sqrt(1.0_dp+tau*tau))
            cs = 1.0_dp/sqrt(1.0_dp+t*t)
            sn = t*cs
            work(p,p) = app-t*apq
            work(q,q) = aqq+t*apq
            work(p,q) = 0.0_dp
            work(q,p) = 0.0_dp
            do k = 1,n
                if (k /= p .and. k /= q) then
                    x = work(k,p)
                    y = work(k,q)
                    work(k,p) = cs*x-sn*y
                    work(p,k) = work(k,p)
                    work(k,q) = sn*x+cs*y
                    work(q,k) = work(k,q)
                end if
                x = eigenvector(k,p)
                y = eigenvector(k,q)
                eigenvector(k,p) = cs*x-sn*y
                eigenvector(k,q) = sn*x+cs*y
            end do
        end do
        do i = 1,n
            eigenvalue(i) = work(i,i)
        end do
    end subroutine symmetric_eigen

    subroutine clip_eigenvalues(a, threshold, repaired, clipped, min_eig, status)
        real(dp), intent(in) :: a(:,:)             !! symmetric input matrix
        real(dp), intent(in) :: threshold          !! minimum retained eigenvalue
        real(dp), intent(out) :: repaired(:,:)     !! reconstructed clipped matrix
        logical, intent(out) :: clipped            !! any eigenvalue below threshold?
        real(dp), intent(out) :: min_eig           !! minimum raw input eigenvalue
        integer, intent(out) :: status             !! 0 success
        real(dp) :: eig(size(a,1)), vec(size(a,1),size(a,1)), lambda
        logical :: ok
        integer :: i, n

        n = size(a,1)
        call symmetric_eigen(a,eig,vec,ok)
        status = 1
        if (.not. ok) return
        min_eig = minval(eig)
        clipped = any(eig < threshold)
        repaired = 0.0_dp
        do i = 1,n
            lambda = max(eig(i),threshold)
            repaired = repaired+lambda*spread(vec(:,i),2,n)*spread(vec(:,i),1,n)
        end do
        repaired = 0.5_dp*(repaired+transpose(repaired))
        status = 0
    end subroutine clip_eigenvalues

    function corr_clipped(corr, threshold) result(res)
        !! statsmodels' one-shot eigenvalue clipping, followed by unit-diagonal
        !! normalization. The result is not in general Frobenius-nearest.
        real(dp), intent(in) :: corr(:,:)              !! correlation matrix
        real(dp), intent(in), optional :: threshold    !! eigenvalue floor, default 1e-15
        type(correlation_repair_results) :: res
        real(dp), allocatable :: projected(:,:)
        real(dp) :: floor_value, raw_min, sd(size(corr,1)), min2(size(corr,1))
        real(dp) :: vec(size(corr,1),size(corr,1))
        logical :: modified, ok
        integer :: n, j, status

        call check_symmetric(corr,res%status,res%message,.true.,.false.)
        if (res%status /= 0) return
        floor_value = 1.0e-15_dp
        if (present(threshold)) floor_value = threshold
        res%status = 1
        res%message = 'Threshold must be finite and nonnegative'
        if (.not. ieee_is_finite(floor_value)) return
        if (floor_value < 0.0_dp) return
        n = size(corr,1)
        allocate(projected(n,n),res%matrix(n,n))
        call clip_eigenvalues(corr,floor_value,projected,modified,raw_min,status)
        if (status /= 0) then
            res%message = 'Jacobi eigendecomposition did not converge'
            return
        end if
        if (modified) then
            res%message = 'Projected matrix has a nonpositive diagonal'
            do j = 1,n
                if (projected(j,j) <= 0.0_dp) return
                sd(j) = sqrt(projected(j,j))
            end do
            do j = 1,n
                res%matrix(:,j) = projected(:,j)/sd(:)/sd(j)
            end do
        else
            ! statsmodels returns the *original* input if no clipping is needed.
            res%matrix = corr
        end if
        call symmetric_eigen(res%matrix,min2,vec,ok)
        if (.not. ok) then
            res%message = 'Final matrix eigendecomposition did not converge'
            return
        end if
        res%min_eigenvalue = minval(min2)
        res%frobenius_change = sqrt(sum((res%matrix-corr)**2))
        res%iterations = 1
        res%status = 0
        res%message = 'OK'
    end function corr_clipped

    function corr_nearest(corr, threshold, n_fact) result(res)
        !! Higham-style alternating PSD projection with Dykstra correction,
        !! matching the iteration and termination convention in statsmodels.
        real(dp), intent(in) :: corr(:,:)              !! correlation matrix
        real(dp), intent(in), optional :: threshold    !! eigenvalue floor, default 1e-15
        integer, intent(in), optional :: n_fact        !! max iterations = size*n_fact, default 100
        type(correlation_repair_results) :: res
        real(dp), allocatable :: difference(:,:), adjusted(:,:), projected(:,:)
        real(dp) :: floor_value, raw_min, eig(size(corr,1)), vec(size(corr,1),size(corr,1))
        logical :: clipped, ok, converged
        integer :: n, j, it, max_iter, status

        call check_symmetric(corr,res%status,res%message,.true.,.false.)
        if (res%status /= 0) return
        floor_value = 1.0e-15_dp
        if (present(threshold)) floor_value = threshold
        max_iter = 100
        if (present(n_fact)) max_iter = n_fact
        res%status = 1
        res%message = 'Threshold must be finite and nonnegative'
        if (.not. ieee_is_finite(floor_value)) return
        if (floor_value < 0.0_dp) return
        res%message = 'n_fact must be strictly positive'
        if (max_iter <= 0) return
        n = size(corr,1)
        max_iter = max_iter*n
        allocate(difference(n,n),adjusted(n,n),projected(n,n),res%matrix(n,n))
        difference = 0.0_dp
        res%matrix = corr
        converged = .false.
        do it = 1,max_iter
            adjusted = res%matrix-difference
            call clip_eigenvalues(adjusted,floor_value,projected,clipped,raw_min,status)
            if (status /= 0) then
                res%message = 'Jacobi eigendecomposition did not converge'
                return
            end if
            if (.not. clipped) then
                res%matrix = projected
                converged = .true.
                exit
            end if
            difference = projected-adjusted
            res%matrix = projected
            do j = 1,n
                res%matrix(j,j) = 1.0_dp
            end do
        end do
        res%iterations = min(it,max_iter)
        call symmetric_eigen(res%matrix,eig,vec,ok)
        if (.not. ok) then
            res%message = 'Final matrix eigendecomposition did not converge'
            return
        end if
        res%min_eigenvalue = minval(eig)
        res%frobenius_change = sqrt(sum((res%matrix-corr)**2))
        if (converged) then
            res%status = 0
            res%message = 'OK'
        else
            res%status = 2
            res%message = 'Reached iteration limit (as in statsmodels warning)'
        end if
    end function corr_nearest

    function cov_nearest(cov, method, threshold, n_fact, min_diag) result(res)
        !! Project a correlation matrix, retaining variances except for an
        !! optional positive lower bound (statsmodels 0.15+ min_diag).
        real(dp), intent(in) :: cov(:,:)               !! symmetric covariance
        character(len=*), intent(in), optional :: method !! 'clipped' (default) or 'nearest'
        real(dp), intent(in), optional :: threshold     !! eigenvalue floor on correlation
        integer, intent(in), optional :: n_fact        !! iteration scale for nearest
        real(dp), intent(in), optional :: min_diag      !! strictly positive variance floor
        type(correlation_repair_results) :: res, rcor
        real(dp), allocatable :: c(:,:), variances(:)
        real(dp) :: floor_value, eigen(size(cov,1)), vec(size(cov,1),size(cov,1)), mag
        character(len=:), allocatable :: mode
        logical :: ok
        integer :: n, i, j

        call check_symmetric(cov,res%status,res%message,.false.,.not.present(min_diag))
        if (res%status /= 0) return
        n = size(cov,1)
        res%status = 1
        if (present(min_diag)) then
            res%message = 'min_diag must be finite and strictly positive'
            if (.not. ieee_is_finite(min_diag)) return
            if (min_diag <= 0.0_dp) return
        end if
        mode = 'clipped'
        if (present(method)) mode = trim(adjustl(method))
        if (mode /= 'clipped' .and. mode /= 'nearest') then
            res%message = 'Unknown method; use clipped or nearest'
            return
        end if
        floor_value = 1.0e-15_dp
        if (present(threshold)) floor_value = threshold
        res%message = 'Threshold must be finite and nonnegative'
        if (.not. ieee_is_finite(floor_value)) return
        if (floor_value < 0.0_dp) return
        if (mode == 'nearest' .and. present(n_fact)) then
            res%message = 'n_fact must be strictly positive and not overflow iteration limit'
            if (n_fact <= 0 .or. n_fact > huge(n)/n) return
        end if
        allocate(c(n,n),variances(n),res%standard_deviation(n))
        variances = [(cov(j,j),j=1,n)]
        if (present(min_diag)) then
            res%n_diagonal_raised = count(variances < min_diag)
            variances = max(variances,min_diag)
        end if
        res%standard_deviation = sqrt(variances)
        if (present(min_diag)) then
            ! Normalize using the larger standard deviation first to reduce
            ! overflow risk with very unequal scales. The diagonal is exact.
            do j = 1,n
                c(j,j) = 1.0_dp
                do i = 1,j-1
                    c(i,j) = cov(i,j)/max(res%standard_deviation(i),res%standard_deviation(j)) &
                        /min(res%standard_deviation(i),res%standard_deviation(j))
                    c(j,i) = cov(j,i)/max(res%standard_deviation(i),res%standard_deviation(j)) &
                        /min(res%standard_deviation(i),res%standard_deviation(j))
                end do
            end do
        else
            do j = 1,n
                c(:,j) = cov(:,j)/res%standard_deviation(:)/res%standard_deviation(j)
            end do
        end if
        res%message = 'Covariance normalization is not finite'
        if (.not. all(ieee_is_finite(c))) return
        select case (mode)
        case ('clipped')
            rcor = corr_clipped(c,threshold=floor_value)
        case ('nearest')
            rcor = corr_nearest(c,threshold=floor_value,n_fact=n_fact)
        end select
        res%status = rcor%status
        res%message = rcor%message
        if (res%status /= 0 .and. res%status /= 2) return
        if (.not. allocated(rcor%matrix)) return
        res%correlation = rcor%matrix
        allocate(res%matrix(n,n))
        do j = 1,n
            res%matrix(:,j) = rcor%matrix(:,j)*res%standard_deviation(:)*res%standard_deviation(j)
        end do
        if (present(min_diag)) then
            ! Restore requested marginal variances exactly, avoiding a
            ! roundoff-sized violation of the lower bound.
            do j = 1,n
                res%matrix(j,j) = variances(j)
                res%correlation(j,j) = 1.0_dp
            end do
        end if
        if (.not. all(ieee_is_finite(res%matrix))) then
            res%status = 1
            res%message = 'Repaired covariance is not finite'
            return
        end if
        res%iterations = rcor%iterations
        res%frobenius_change = norm2(reshape(res%matrix-cov,[n*n]))
        ! Scale the diagnostic eigensystem independently of covariance units.
        mag = maxval(abs(res%matrix))
        if (mag > 0.0_dp) then
            call symmetric_eigen(res%matrix/mag,eigen,vec,ok)
            if (ok) res%min_eigenvalue = minval(eigen)*mag
        end if
        if (res%n_diagonal_raised > 0 .and. res%status == 0) then
            res%message = 'OK; variances below min_diag raised'
        end if
    end function cov_nearest

    function cov_ridge_regularize(cov, eigenvalue_floor) result(res)
        !! FORTRAN EXTENSION (not a named statsmodels function): minimum
        !! diagonal ridge shift that forces the *covariance* eigenvalues
        !! above a chosen positive floor. Unlike cov_nearest, variances change.
        real(dp), intent(in) :: cov(:,:)                    !! symmetric covariance
        real(dp), intent(in), optional :: eigenvalue_floor  !! minimum eigenvalue, default 1e-8
        type(correlation_repair_results) :: res
        real(dp) :: floor_value, eig(size(cov,1)), vec(size(cov,1),size(cov,1))
        logical :: ok
        integer :: n, j

        call check_symmetric(cov,res%status,res%message,.false.,.false.)
        if (res%status /= 0) return
        floor_value = 1.0e-8_dp
        if (present(eigenvalue_floor)) floor_value = eigenvalue_floor
        res%status = 1
        res%message = 'Eigenvalue floor must be finite and strictly positive'
        if (.not. ieee_is_finite(floor_value)) return
        if (floor_value <= 0.0_dp) return
        call symmetric_eigen(cov,eig,vec,ok)
        if (.not. ok) then
            res%message = 'Jacobi eigendecomposition did not converge'
            return
        end if
        res%ridge_added = max(0.0_dp,floor_value-minval(eig))
        n = size(cov,1)
        res%matrix = cov
        do j = 1,n
            res%matrix(j,j) = res%matrix(j,j)+res%ridge_added
        end do
        res%min_eigenvalue = minval(eig)+res%ridge_added
        res%frobenius_change = sqrt(real(n,dp))*res%ridge_added
        res%status = 0
        res%message = 'OK'
    end function cov_ridge_regularize

    function corr_thresholded(data, minabs) result(res)
        !! statsmodels corr_thresholded: *rows* are variables, *columns* are
        !! replicate observations. Sparse 1-based COO output; zero-variance
        !! rows are set to zero. Exact 0.14.6 default minabs=1/ncolumns.
        real(dp), intent(in) :: data(:,:)           !! N variables x T replicates
        real(dp), intent(in), optional :: minabs    !! keep abs correlation >= minabs
        type(thresholded_correlation_results) :: res
        real(dp), allocatable :: standardized(:,:), vals(:)
        integer, allocatable :: rows(:), cols(:)
        real(dp) :: cutoff, mu, sd, v
        integer :: n, nt, i, j, count, capacity, new_capacity

        n = size(data,1)
        nt = size(data,2)
        res%message = 'Need at least one row and two observations'
        if (n <= 0 .or. nt < 2) return
        res%message = 'All observed values must be finite'
        if (.not. all(ieee_is_finite(data))) return
        cutoff = 1.0_dp/real(nt,dp)
        if (present(minabs)) cutoff = minabs
        res%message = 'Correlation threshold must be finite and nonnegative'
        if (.not. ieee_is_finite(cutoff)) return
        if (cutoff < 0.0_dp) return
        allocate(standardized(n,nt))
        do i = 1,n
            mu = sum(data(i,:))/real(nt,dp)
            standardized(i,:) = data(i,:)-mu
            sd = sqrt(sum(standardized(i,:)**2)/real(nt-1,dp))
            if (sd > 1.0e-5_dp) then
                standardized(i,:) = standardized(i,:)/sd
            else
                standardized(i,:) = 0.0_dp
            end if
        end do
        capacity = max(16,n)
        allocate(rows(capacity),cols(capacity),vals(capacity))
        count = 0
        do i = 1,n
            do j = 1,n
                v = dot_product(standardized(i,:),standardized(j,:))/real(nt-1,dp)
                if (abs(v) < cutoff) cycle
                if (count == capacity) then
                    new_capacity = capacity*2
                    call grow_sparse(rows,cols,vals,count,new_capacity)
                    capacity = new_capacity
                end if
                count = count+1
                rows(count) = i
                cols(count) = j
                vals(count) = v
            end do
        end do
        res%nrows = n
        res%nnz = count
        res%row = rows(:count)
        res%col = cols(:count)
        res%value = vals(:count)
        res%status = 0
        res%message = 'OK'
    end function corr_thresholded

    subroutine grow_sparse(rows, cols, vals, count, capacity)
        integer, allocatable, intent(inout) :: rows(:)  !! sparse row buffer
        integer, allocatable, intent(inout) :: cols(:)  !! sparse column buffer
        real(dp), allocatable, intent(inout) :: vals(:) !! sparse values buffer
        integer, intent(in) :: count                  !! filled entries
        integer, intent(in) :: capacity               !! larger allocation size
        integer, allocatable :: new_rows(:), new_cols(:)
        real(dp), allocatable :: new_vals(:)

        allocate(new_rows(capacity),new_cols(capacity),new_vals(capacity))
        new_rows(:count) = rows(:count)
        new_cols(:count) = cols(:count)
        new_vals(:count) = vals(:count)
        call move_alloc(new_rows,rows)
        call move_alloc(new_cols,cols)
        call move_alloc(new_vals,vals)
    end subroutine grow_sparse

    function correlation_dense(res) result(a)
        type(thresholded_correlation_results), intent(in) :: res !! COO result
        real(dp), allocatable :: a(:,:)       !! materialized dense matrix
        integer :: k

        allocate(a(res%nrows,res%nrows))
        a = 0.0_dp
        if (res%status /= 0) return
        do k = 1,res%nnz
            a(res%row(k),res%col(k)) = res%value(k)
        end do
    end function correlation_dense
    function cov_nearest_factor_homog(cov, rank) result(out)
        !! Frobenius-nearest symmetric positive semidefinite k*I+X*X' with
        !! nonnegative k and at most rank columns in X.  This exact dense
        !! eigenspectrum solution avoids a stochastic SVD and scalar search.
        real(dp), intent(in) :: cov(:,:)  !! symmetric covariance target, n by n
        integer, intent(in) :: rank        !! maximum number of factor columns (0..n)
        type(factored_psd_matrix) :: out  !! low-rank plus homogeneous diagonal
        real(dp), allocatable :: eig(:), q(:,:), reconstructed(:,:)
        real(dp) :: k
        integer :: n, i
        logical :: ok

        call check_symmetric(cov,out%status,out%message,.false.,.false.)
        if (out%status /= 0) return
        n = size(cov,1)
        out%status = 1
        out%message = 'rank must be between zero and the matrix order'
        if (rank < 0 .or. rank > n) return
        allocate(eig(n),q(n,n))
        call symmetric_eigen(cov,eig,q,ok)
        out%message = 'Jacobi eigendecomposition failed to converge'
        if (.not. ok) return
        call sort_eigen_descending(eig,q)

        ! The leading eigenmodes must be fitted by the factor.  For fixed
        ! factor rank r, the homogeneous diagonal is the nonnegative mean
        ! of the remaining eigenvalues, and leading factor eigenvalues are
        ! max(lambda_i-k,0).  For r=n, choose the canonical k=0.
        k = 0.0_dp
        if (rank < n) k = max(0.0_dp,sum(eig(rank+1:n))/real(n-rank,dp))
        allocate(out%diag(n),out%root(n,rank))
        out%diag = k
        do i = 1,rank
            out%root(:,i) = sqrt(max(eig(i)-k,0.0_dp))*q(:,i)
        end do
        reconstructed = out%to_matrix()
        out%frobenius_error = sqrt(sum((reconstructed-cov)**2))
        out%status = 0
        out%message = 'OK'
    end function cov_nearest_factor_homog

    function corr_nearest_factor(corr, rank, ctol, lam_min, lam_max, maxiter) result(res)
        !! Nearest rank-r correlation factor model I+XX'-diag(XX') in
        !! Frobenius norm. Spectral projected gradient (SPG) with
        !! nonmonotone Armijo line search and Barzilai--Borwein step sizes.
        !! The objective is nonconvex; this returns a local optimum only.
        real(dp), intent(in) :: corr(:,:)          !! symmetric n by n unit-diagonal target
        integer, intent(in) :: rank                !! rank of factor approximation, 0..n
        real(dp), optional, intent(in) :: ctol     !! projected gradient tolerance, default 1e-6
        real(dp), optional, intent(in) :: lam_min  !! minimum spectral step, default 1e-30
        real(dp), optional, intent(in) :: lam_max  !! maximum spectral step, default 1e30
        integer, optional, intent(in) :: maxiter   !! iteration cap, default 1000
        type(factor_correlation_results) :: res    !! fitted model and convergence data
        real(dp), allocatable :: x(:,:), xp(:,:), xn(:,:), d(:,:), grad(:,:), gn(:,:), &
            previous_grad(:,:), eig(:), q(:,:), target(:,:), history(:)
        real(dp) :: tolerance, step_low, step_high, step, alpha, f, fn, fmax, gd, &
            sy, ss, pg
        integer :: n, i, it, iter_limit, ls
        logical :: ok, converged, accepted

        call check_symmetric(corr,res%status,res%message,.true.,.false.)
        if (res%status /= 0) return
        res%status = 1
        n = size(corr,1)
        res%message = 'rank must be between zero and the matrix order'
        if (rank < 0 .or. rank > n) return
        tolerance = 1.0e-6_dp
        if (present(ctol)) tolerance = ctol
        step_low = 1.0e-30_dp
        if (present(lam_min)) step_low = lam_min
        step_high = 1.0e30_dp
        if (present(lam_max)) step_high = lam_max
        iter_limit = 1000
        if (present(maxiter)) iter_limit = maxiter
        res%message = 'Need finite ctol > 0, lam_min > 0, lam_max >= lam_min and maxiter >= 1'
        if (.not. ieee_is_finite(tolerance) .or. .not. ieee_is_finite(step_low) .or. &
            .not. ieee_is_finite(step_high)) return
        if (tolerance <= 0.0_dp .or. step_low <= 0.0_dp .or. &
            step_high < step_low .or. iter_limit < 1) return

        allocate(x(n,rank),target(n,n),eig(n),q(n,n))
        target = 0.5_dp*(corr+transpose(corr))
        do i = 1,n
            target(i,i) = 0.0_dp
        end do
        if (rank > 0) then
            ! Spectral initialization on the off-diagonal target avoids
            ! artificial unit-row saturation for weak correlations.  Keep
            ! small, nonzero later columns so the optimizer can discover
            ! higher-rank factors (zero columns are stationary saddles).
            call symmetric_eigen(target,eig,q,ok)
            res%message = 'Jacobi eigendecomposition did not converge'
            if (.not. ok) return
            call sort_eigen_descending(eig,q)
            do i = 1,rank
                x(:,i) = sqrt(max(eig(i),max(1.0e-6_dp,0.03_dp*eig(1))))*q(:,i)
            end do
            call project_factor_rows(x)
        end if
        allocate(xp(n,rank),xn(n,rank),d(n,rank),grad(n,rank), &
            gn(n,rank),previous_grad(n,rank),history(iter_limit+1))
        call correlation_factor_gradient(target,x,grad)
        f = correlation_factor_objective(target,x)
        res%initial_objective = f
        history(1) = f
        step = min(max(1.0_dp,step_low),step_high)
        converged = .false.
        res%iterations = 0
        do it = 1,iter_limit
            xp = x-grad
            call project_factor_rows(xp)
            pg = maxval(abs(xp-x))
            res%projected_gradient = pg
            if (pg < tolerance) then
                converged = .true.
                exit
            end if

            xp = x-step*grad
            call project_factor_rows(xp)
            d = xp-x
            gd = sum(grad*d)
            fmax = maxval(history(max(1,it-9):it))
            alpha = 1.0_dp
            accepted = .false.
            do ls = 1,60
                xn = x+alpha*d
                fn = correlation_factor_objective(target,xn)
                if (ieee_is_finite(fn)) then
                    if (fn <= fmax+1.0e-4_dp*alpha*gd) then
                        accepted = .true.
                        exit
                    end if
                end if
                alpha = alpha/2.0_dp
            end do
            if (.not. accepted) exit
            call correlation_factor_gradient(target,xn,gn)
            xp = xn-x
            previous_grad = gn-grad
            sy = sum(xp*previous_grad)
            if (sy > 0.0_dp) then
                ss = sum(xp*xp)
                step = min(step_high,max(step_low,ss/sy))
            else
                step = min(step_high,max(step_low,1.0_dp))
            end if
            x = xn
            grad = gn
            f = fn
            history(it+1) = f
            res%iterations = it
        end do
        ! A second check is important if the last allowed step converged.
        xp = x-grad
        call project_factor_rows(xp)
        res%projected_gradient = maxval(abs(xp-x))
        if (res%projected_gradient < tolerance) converged = .true.
        allocate(res%corr%diag(n),res%corr%root(n,rank))
        res%corr%root = x
        do i = 1,n
            res%corr%diag(i) = max(0.0_dp,1.0_dp-sum(x(i,:)**2))
        end do
        res%objective = correlation_factor_objective(target,x)
        res%corr%frobenius_error = sqrt(res%objective)
        res%corr%status = 0
        res%corr%message = 'OK'
        res%converged = converged
        if (converged) then
            res%status = 0
            res%message = 'Converged'
        else
            res%status = 2
            res%message = 'SPG iteration limit or line search failure'
        end if
    end function corr_nearest_factor

    subroutine sort_eigen_descending(eig, q)
        !! Sort real eigenpairs in descending algebraic eigenvalue order.
        real(dp), intent(inout) :: eig(:)   !! eigenvalues
        real(dp), intent(inout) :: q(:,:)   !! corresponding eigenvector columns
        integer :: i, j, k, n
        real(dp) :: t
        real(dp) :: v(size(q,1))

        n = size(eig)
        do i = 1,n-1
            k = i
            do j = i+1,n
                if (eig(j) > eig(k)) k = j
            end do
            if (k /= i) then
                t = eig(i)
                eig(i) = eig(k)
                eig(k) = t
                v = q(:,i)
                q(:,i) = q(:,k)
                q(:,k) = v
            end if
        end do
    end subroutine sort_eigen_descending

    subroutine project_factor_rows(x)
        !! Project every row of X onto the closed unit Euclidean ball.
        real(dp), intent(inout) :: x(:,:) !! factor matrix to project
        real(dp) :: normrow
        integer :: i
        do i = 1,size(x,1)
            normrow = norm2(x(i,:))
            if (normrow > 1.0_dp) x(i,:) = x(i,:)/normrow
        end do
    end subroutine project_factor_rows

    real(dp) function correlation_factor_objective(a, x) result(f)
        !! Squared Frobenius discrepancy, with zero residual on diagonal.
        real(dp), intent(in) :: a(:,:)  !! input zero-diagonal target
        real(dp), intent(in) :: x(:,:)  !! rank-r factor
        real(dp) :: r(size(a,1),size(a,1))
        integer :: i
        r = matmul(x,transpose(x))-a
        do i = 1,size(a,1)
            r(i,i) = 0.0_dp
        end do
        f = sum(r*r)
    end function correlation_factor_objective

    subroutine correlation_factor_gradient(a, x, g)
        !! Exact gradient: 4*(X(X'X)-A X-diag(XX') X).
        real(dp), intent(in) :: a(:,:)  !! zero-diagonal target
        real(dp), intent(in) :: x(:,:)  !! rank-r factor
        real(dp), intent(out) :: g(:,:) !! gradient at x
        real(dp) :: norms(size(x,1))
        integer :: i
        do i = 1,size(x,1)
            norms(i) = sum(x(i,:)**2)
        end do
        g = 4.0_dp*(matmul(x,matmul(transpose(x),x))-matmul(a,x))
        do i = 1,size(x,1)
            g(i,:) = g(i,:)-4.0_dp*norms(i)*x(i,:)
        end do
    end subroutine correlation_factor_gradient

    function factored_to_matrix(self) result(matrix)
        !! Materialize the represented symmetric PSD matrix.
        class(factored_psd_matrix), intent(in) :: self !! factor representation
        real(dp), allocatable :: matrix(:,:) !! dense covariance/correlation matrix
        integer :: i, n
        if (.not. allocated(self%diag) .or. .not. allocated(self%root)) then
            allocate(matrix(0,0))
            return
        end if
        n = size(self%diag)
        allocate(matrix(n,n))
        matrix = matmul(self%root,transpose(self%root))
        do i = 1,n
            matrix(i,i) = matrix(i,i)+self%diag(i)
        end do
    end function factored_to_matrix

    function factored_solve(self,rhs,status) result(solution)
        !! Woodbury solve (D+XX')^-1 RHS using a k-by-k Cholesky system.
        !! Requires a strictly positive diagonal D (not just PSD).
        class(factored_psd_matrix), intent(in) :: self !! factorization
        real(dp), intent(in) :: rhs(:,:)             !! multiple right-hand-side columns
        integer, optional, intent(out) :: status     !! 0 success, 1 invalid/singular
        real(dp), allocatable :: solution(:,:)
        real(dp), allocatable :: u(:,:), gram(:,:), chol(:,:), y(:,:)
        integer :: n, k, i, j, nrhs
        logical :: ok

        if (present(status)) status = 1
        allocate(solution(size(rhs,1),size(rhs,2)))
        solution = 0.0_dp
        if (.not. allocated(self%diag) .or. .not. allocated(self%root)) return
        n = size(self%diag)
        k = size(self%root,2)
        if (size(rhs,1) /= n .or. size(self%root,1) /= n) return
        if (.not. all(ieee_is_finite(rhs)) .or. .not. all(self%diag > 0.0_dp)) return
        if (.not. all(ieee_is_finite(self%diag)) .or. .not. all(ieee_is_finite(self%root))) return
        nrhs = size(rhs,2)
        do i = 1,n
            solution(i,:) = rhs(i,:)/self%diag(i)
        end do
        if (k > 0) then
            allocate(u(n,k),gram(k,k),chol(k,k),y(k,nrhs))
            do i = 1,n
                u(i,:) = self%root(i,:)/self%diag(i)
            end do
            gram = matmul(transpose(self%root),u)
            do i = 1,k
                gram(i,i) = gram(i,i)+1.0_dp
            end do
            call cholesky_small(gram,chol,ok)
            if (.not. ok) return
            y = matmul(transpose(self%root),solution)
            ! Forward and backward substitution for (LL')^-1 y.
            do i = 1,k
                do j = 1,i-1
                    y(i,:) = y(i,:)-chol(i,j)*y(j,:)
                end do
                y(i,:) = y(i,:)/chol(i,i)
            end do
            do i = k,1,-1
                do j = i+1,k
                    y(i,:) = y(i,:)-chol(j,i)*y(j,:)
                end do
                y(i,:) = y(i,:)/chol(i,i)
            end do
            solution = solution-matmul(u,y)
        end if
        if (present(status)) status = 0
    end function factored_solve

    real(dp) function factored_logdet(self,status) result(val)
        !! Matrix determinant lemma with a stable small-rank Cholesky factor.
        class(factored_psd_matrix), intent(in) :: self !! factorization
        integer, optional, intent(out) :: status     !! 0 success, 1 invalid/singular
        real(dp), allocatable :: u(:,:), gram(:,:), chol(:,:)
        logical :: ok
        integer :: n, k, i
        val = -huge(1.0_dp)
        if (present(status)) status = 1
        if (.not. allocated(self%diag) .or. .not. allocated(self%root)) return
        n = size(self%diag)
        k = size(self%root,2)
        if (size(self%root,1) /= n) return
        if (.not. all(self%diag > 0.0_dp)) return
        if (.not. all(ieee_is_finite(self%diag)) .or. .not. all(ieee_is_finite(self%root))) return
        val = sum(log(self%diag))
        if (k > 0) then
            allocate(u(n,k),gram(k,k),chol(k,k))
            do i = 1,n
                u(i,:) = self%root(i,:)/sqrt(self%diag(i))
            end do
            gram = matmul(transpose(u),u)
            do i = 1,k
                gram(i,i) = gram(i,i)+1.0_dp
            end do
            call cholesky_small(gram,chol,ok)
            if (.not. ok) return
            do i = 1,k
                val = val+2.0_dp*log(chol(i,i))
            end do
        end if
        if (present(status)) status = 0
    end function factored_logdet

    subroutine cholesky_small(a,l,ok)
        !! Lower triangular Cholesky without external linear algebra libraries.
        real(dp), intent(in) :: a(:,:)    !! symmetric positive definite matrix
        real(dp), intent(out) :: l(:,:)   !! lower triangular factor
        logical, intent(out) :: ok        !! true if positive definite
        real(dp) :: t
        integer :: i,j,n
        n = size(a,1)
        ok = .false.
        l = 0.0_dp
        do j = 1,n
            t = a(j,j)-sum(l(j,1:j-1)**2)
            if (.not. ieee_is_finite(t)) return
            if (t <= 0.0_dp) return
            l(j,j) = sqrt(t)
            do i = j+1,n
                t = a(i,j)-sum(l(i,1:j-1)*l(j,1:j-1))
                l(i,j) = t/l(j,j)
            end do
        end do
        ok = .true.
    end subroutine cholesky_small

end module statsmodels_correlation_tools
