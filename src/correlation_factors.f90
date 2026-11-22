! SPDX-License-Identifier: MIT
! Low-rank factor-structured correlation/covariance approximations,
! independently implemented for Fortran 2008.  Reference: statsmodels 0.14.6.
module statsmodels_correlation_factors
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_correlation_tools, only : symmetric_eigen
    implicit none
    private
    integer, parameter :: dp = real64
    public :: corr_nearest_factor, cov_nearest_factor_homog
    public :: factored_psd_matrix, factor_fit_results

    type :: factored_psd_matrix
        real(dp), allocatable :: diagonal(:) !! diagonal of D in D + U U'
        real(dp), allocatable :: root(:,:)    !! factor loading U (n x k)
    contains
        procedure :: to_matrix => dense_matrix
        procedure :: solve => woodbury_solve
        procedure :: logdet => determinant_log
        procedure :: decorrelate => whiten_factor
    end type factored_psd_matrix

    type :: factor_fit_results
        type(factored_psd_matrix) :: factor
        real(dp) :: objective = huge(1.0_dp)
        real(dp) :: projected_gradient = huge(1.0_dp)
        integer :: iterations = 0
        integer :: status = 1                 !! 0 converged, 1 invalid, 2 warning
        logical :: converged = .false.
        character(len=180) :: message = 'Not computed'
    end type factor_fit_results
contains
    subroutine check_input(a, k, correlation, status, message)
        real(dp), intent(in) :: a(:,:)         !! candidate symmetric matrix
        integer, intent(in) :: k             !! factor rank
        logical, intent(in) :: correlation   !! require diagonal=1
        integer, intent(out) :: status       !! 0 if valid
        character(len=*), intent(out) :: message !! diagnostic
        integer :: i, n
        n = size(a,1)
        status = 1
        message = 'Expected a square matrix with dimension >= 2'
        if (n < 2 .or. size(a,2) /= n) return
        message = 'Factor rank must be between 1 and n-1'
        if (k < 1 .or. k >= n) return
        message = 'Nonfinite input'
        if (.not. all(ieee_is_finite(a))) return
        message = 'Input matrix is not symmetric'
        if (maxval(abs(a-transpose(a))) > 1.0e-10_dp*max(1.0_dp,maxval(abs(a)))) return
        if (correlation) then
            message = 'Input must have unit diagonal'
            do i = 1,n
                if (abs(a(i,i)-1.0_dp) > 1.0e-8_dp) return
            end do
        end if
        status = 0
        message = 'OK'
    end subroutine check_input

    function dense_matrix(self) result(a)
        class(factored_psd_matrix), intent(in) :: self !! diagonal plus low rank
        real(dp), allocatable :: a(:,:)    !! dense output
        integer :: n, i
        if (.not. allocated(self%diagonal) .or. .not. allocated(self%root)) then
            allocate(a(0,0))
            return
        end if
        n = size(self%diagonal)
        if (size(self%root,1) /= n) then
            allocate(a(0,0))
            return
        end if
        a = matmul(self%root,transpose(self%root))
        do i = 1,n
            a(i,i) = a(i,i)+self%diagonal(i)
        end do
    end function dense_matrix

    subroutine small_gram(self,v,eig,vec,status)
        class(factored_psd_matrix), intent(in) :: self !! factor data
        real(dp), allocatable, intent(out) :: v(:,:) !! D^(-1/2)*root
        real(dp), allocatable, intent(out) :: eig(:) !! Gram eigenvalues
        real(dp), allocatable, intent(out) :: vec(:,:) !! Gram eigenvectors
        integer, intent(out) :: status        !! 0 if valid SPD factor data
        integer :: n, k, i
        logical :: ok
        status = 1
        if (.not. allocated(self%diagonal) .or. .not. allocated(self%root)) return
        n = size(self%diagonal)
        k = size(self%root,2)
        if (n == 0 .or. size(self%root,1) /= n) return
        if (.not. all(ieee_is_finite(self%diagonal)) .or. .not. all(ieee_is_finite(self%root))) return
        if (any(self%diagonal <= 0.0_dp)) return
        allocate(v(n,k),eig(k),vec(k,k))
        do i = 1,n
            v(i,:) = self%root(i,:)/sqrt(self%diagonal(i))
        end do
        if (k > 0) then
            call symmetric_eigen(matmul(transpose(v),v),eig,vec,ok)
            if (.not. ok) return
            eig = max(0.0_dp,eig)
        end if
        status = 0
    end subroutine small_gram

    function woodbury_solve(self,rhs,status) result(x)
        !! Woodbury inverse, O(n*k^2+k^3) for k factors.
        class(factored_psd_matrix), intent(in) :: self !! factors
        real(dp), intent(in) :: rhs(:,:)          !! n x nrhs
        integer, intent(out), optional :: status !! 0 for success
        real(dp) :: x(size(rhs,1),size(rhs,2))   !! solution
        real(dp), allocatable :: v(:,:), eig(:), vec(:,:), w(:,:), z(:,:)
        integer :: st, i, n, k
        x = ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status = 1
        call small_gram(self,v,eig,vec,st)
        if (st /= 0) return
        n = size(v,1)
        k = size(v,2)
        if (size(rhs,1) /= n .or. .not. all(ieee_is_finite(rhs))) return
        do i = 1,n
            x(i,:) = rhs(i,:)/sqrt(self%diagonal(i))
        end do
        if (k > 0) then
            w = matmul(v,vec)
            z = matmul(transpose(w),x)
            do i = 1,k
                z(i,:) = -z(i,:)/(1.0_dp+eig(i))
            end do
            x = x+matmul(w,z)
        end if
        do i = 1,n
            x(i,:) = x(i,:)/sqrt(self%diagonal(i))
        end do
        if (present(status)) status = 0
    end function woodbury_solve

    function whiten_factor(self,rhs,status) result(x)
        !! Compatible with FactoredPSDMatrix.decorrelate: symmetric whitening
        !! in D-standardized coordinates, (I + VV')^-1/2 * D^-1/2 rhs.
        class(factored_psd_matrix), intent(in) :: self !! factors
        real(dp), intent(in) :: rhs(:,:)          !! n x nrhs
        integer, intent(out), optional :: status !! 0 for success
        real(dp) :: x(size(rhs,1),size(rhs,2))   !! whitened columns
        real(dp), allocatable :: v(:,:), eig(:), vec(:,:), w(:,:), z(:,:)
        real(dp) :: q
        integer :: st, i, n, k
        x = ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status = 1
        call small_gram(self,v,eig,vec,st)
        if (st /= 0) return
        n = size(v,1)
        k = size(v,2)
        if (size(rhs,1) /= n .or. .not. all(ieee_is_finite(rhs))) return
        do i = 1,n
            x(i,:) = rhs(i,:)/sqrt(self%diagonal(i))
        end do
        if (k > 0) then
            w = matmul(v,vec)
            z = matmul(transpose(w),x)
            do i = 1,k
                q = sqrt(1.0_dp+eig(i))
                z(i,:) = -z(i,:)/(q*(q+1.0_dp))
            end do
            x = x+matmul(w,z)
        end if
        if (present(status)) status = 0
    end function whiten_factor

    function determinant_log(self,status) result(value)
        !! logdet(D + UU') = sum(log(D)) + logdet(I + U'D^-1 U).
        class(factored_psd_matrix), intent(in) :: self !! factors
        integer, intent(out), optional :: status !! 0 for success
        real(dp) :: value                        !! log determinant
        real(dp), allocatable :: v(:,:), eig(:), vec(:,:)
        integer :: st
        value = ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(status)) status = 1
        call small_gram(self,v,eig,vec,st)
        if (st /= 0) return
        value = sum(log(self%diagonal))+sum(log(1.0_dp+eig))
        if (present(status)) status = 0
    end function determinant_log

    subroutine project_factors(x, strict)
        !! Project each row onto the closed unit Euclidean ball.
        real(dp), intent(inout) :: x(:,:) !! factor matrix
        logical, intent(in) :: strict    !! ensure diagonal noise remains positive
        integer :: i
        real(dp) :: radius, s
        radius = 1.0_dp
        if (strict) radius = sqrt(1.0_dp-1.0e-12_dp)
        do i = 1,size(x,1)
            s = sqrt(sum(x(i,:)**2))
            if (s > radius) x(i,:) = x(i,:)*(radius/s)
        end do
    end subroutine project_factors

    function offdiag_objective(x,c) result(f)
        real(dp), intent(in) :: x(:,:) !! factors
        real(dp), intent(in) :: c(:,:) !! zero-diagonal target
        real(dp) :: f               !! residual Frobenius norm squared
        real(dp) :: e(size(x,1),size(x,1))
        integer :: i
        e = matmul(x,transpose(x))-c
        do i = 1,size(x,1)
            e(i,i) = 0.0_dp
        end do
        f = sum(e*e)
    end function offdiag_objective

    subroutine offdiag_gradient(x,c,g)
        real(dp), intent(in) :: x(:,:) !! factor matrix
        real(dp), intent(in) :: c(:,:) !! zero-diagonal target
        real(dp), intent(out) :: g(:,:) !! objective gradient
        integer :: i
        g = matmul(x,matmul(transpose(x),x))-matmul(c,x)
        do i = 1,size(x,1)
            g(i,:) = 4.0_dp*(g(i,:)-sum(x(i,:)**2)*x(i,:))
        end do
    end subroutine offdiag_gradient

    function corr_nearest_factor(corr,rank,ctol,lam_min,lam_max,maxiter) result(res)
        !! Non-convex spectral projected-gradient factor approximation,
        !! C = I - diag(XX') + XX', with row norms of X <= 1.
        real(dp), intent(in) :: corr(:,:)      !! symmetric unit-diagonal target
        integer, intent(in) :: rank           !! factor rank, 1..n-1
        real(dp), intent(in), optional :: ctol    !! projected tolerance, 1e-6
        real(dp), intent(in), optional :: lam_min !! BB step minimum, 1e-30
        real(dp), intent(in), optional :: lam_max !! BB step maximum, 1e30
        integer, intent(in), optional :: maxiter  !! iteration limit, default 1000
        type(factor_fit_results) :: res
        real(dp), allocatable :: eig(:), vec(:,:), x(:,:), g(:,:), g2(:,:)
        real(dp), allocatable :: d(:,:), trial(:,:), proj(:,:), c(:,:), history(:)
        integer, allocatable :: order(:)
        integer :: n, k, i, j, m, idx, iteration, limit, inner, nh
        real(dp) :: tol, lo, hi, lam, fi, f2, alpha, pg, gtd, sy, ss, r, best
        logical :: ok, accepted

        call check_input(corr,rank,.true.,res%status,res%message)
        if (res%status /= 0) return
        tol = 1.0e-6_dp
        if (present(ctol)) tol = ctol
        lo = 1.0e-30_dp
        if (present(lam_min)) lo = lam_min
        hi = 1.0e30_dp
        if (present(lam_max)) hi = lam_max
        limit = 1000
        if (present(maxiter)) limit = maxiter
        res%status = 1
        res%message = 'Invalid convergence tolerance or step limits'
        if (.not. ieee_is_finite(tol) .or. .not. ieee_is_finite(lo) .or. .not. ieee_is_finite(hi)) return
        if (tol <= 0.0_dp .or. lo <= 0.0_dp .or. hi < lo .or. limit < 1) return
        n = size(corr,1)
        k = rank
        allocate(eig(n),vec(n,n),order(n),x(n,k),g(n,k),g2(n,k),d(n,k),trial(n,k),proj(n,k),c(n,n),history(10))
        call symmetric_eigen(corr,eig,vec,ok)
        res%message = 'Initial eigenvalue decomposition failed'
        if (.not. ok) return
        order = [(i,i=1,n)]
        ! statsmodels svds uses eigenvectors with greatest absolute eigenvalue.
        do i = 1,n-1
            idx = i
            best = abs(eig(order(i)))
            do j = i+1,n
                if (abs(eig(order(j))) > best) then
                    idx = j
                    best = abs(eig(order(j)))
                end if
            end do
            m = order(i)
            order(i) = order(idx)
            order(idx) = m
        end do
        do j = 1,k
            x(:,j) = sqrt(abs(eig(order(j))))*vec(:,order(j))
        end do
        do i = 1,n
            r = sqrt(sum(x(i,:)**2))
            if (r > 1.0e-5_dp) x(i,:) = x(i,:)/r
        end do
        call project_factors(x,.false.)
        c = corr
        do i = 1,n
            c(i,i) = 0.0_dp
        end do
        fi = offdiag_objective(x,c)
        call offdiag_gradient(x,c,g)
        history(1) = fi
        nh = 1
        lam = max(lo,min(hi,0.25_dp/max(1.0_dp,maxval(abs(g)))))
        do iteration = 1,limit
            proj = x-g
            call project_factors(proj,.false.)
            pg = maxval(abs(proj-x))
            if (pg <= tol) exit
            proj = x-min(lam,1.0e12_dp)*g
            call project_factors(proj,.false.)
            d = proj-x
            gtd = sum(g*d)
            alpha = 1.0_dp
            accepted = .false.
            do inner = 1,80
                trial = x+alpha*d
                call project_factors(trial,.false.)
                f2 = offdiag_objective(trial,c)
                if (f2 <= maxval(history(:nh))+1.0e-4_dp*alpha*gtd) then
                    accepted = .true.
                    exit
                end if
                alpha = 0.5_dp*alpha
            end do
            if (.not. accepted) exit
            call offdiag_gradient(trial,c,g2)
            sy = sum((trial-x)*(g2-g))
            ss = sum((trial-x)**2)
            if (sy > 1.0e-24_dp .and. ss > 0.0_dp) then
                lam = min(hi,max(lo,ss/sy))
            else
                lam = min(hi,max(lo,1.0_dp/max(1.0_dp,maxval(abs(g2)))))
            end if
            x = trial
            g = g2
            fi = f2
            if (nh < 10) then
                nh = nh+1
            else
                history(:9) = history(2:10)
            end if
            history(nh) = fi
        end do
        res%iterations = min(iteration-1,limit)
        call project_factors(x,.true.)
        allocate(res%factor%diagonal(n),res%factor%root(n,k))
        res%factor%root = x
        do i = 1,n
            res%factor%diagonal(i) = max(1.0e-12_dp,1.0_dp-sum(x(i,:)**2))
        end do
        res%objective = offdiag_objective(x,c)
        proj = x-g
        call project_factors(proj,.false.)
        res%projected_gradient = maxval(abs(proj-x))
        res%converged = (res%projected_gradient <= tol)
        if (res%converged) then
            res%status = 0
            res%message = 'OK'
        else
            res%status = 2
            res%message = 'Non-convex optimizer reached iteration/line-search limit'
        end if
    end function corr_nearest_factor

    function cov_nearest_factor_homog(cov,rank) result(res)
        !! Optimal homogeneous diagonal plus rank-k PSD correction.
        !! For PSD input, this is the eigenspace and scalar-noise solution
        !! of statsmodels' covariance factor routine, without scalar search.
        real(dp), intent(in) :: cov(:,:) !! symmetric target covariance
        integer, intent(in) :: rank      !! factor rank, 1..n-1
        type(factor_fit_results) :: res
        real(dp), allocatable :: eig(:), vec(:,:), full(:,:)
        integer, allocatable :: order(:)
        real(dp) :: k0, best
        logical :: ok
        integer :: n, i, j, idx, m
        call check_input(cov,rank,.false.,res%status,res%message)
        if (res%status /= 0) return
        n = size(cov,1)
        allocate(eig(n),vec(n,n),order(n))
        call symmetric_eigen(cov,eig,vec,ok)
        res%status = 1
        res%message = 'Initial eigenvalue decomposition failed'
        if (.not. ok) return
        order = [(i,i=1,n)]
        do i = 1,n-1
            idx = i
            best = eig(order(i))
            do j = i+1,n
                if (eig(order(j)) > best) then
                    idx = j
                    best = eig(order(j))
                end if
            end do
            m = order(i)
            order(i) = order(idx)
            order(idx) = m
        end do
        k0 = 0.0_dp
        do i = rank+1,n
            k0 = k0+eig(order(i))
        end do
        k0 = max(0.0_dp,k0/real(n-rank,dp))
        allocate(res%factor%diagonal(n),res%factor%root(n,rank))
        res%factor%diagonal = k0
        do j = 1,rank
            res%factor%root(:,j) = sqrt(max(0.0_dp,eig(order(j))-k0))*vec(:,order(j))
        end do
        full = res%factor%to_matrix()
        res%objective = sum((full-cov)**2)
        res%projected_gradient = 0.0_dp
        res%iterations = 0
        res%converged = .true.
        res%status = 0
        res%message = 'OK'
        if (k0 <= 0.0_dp) then
            res%status = 2
            res%message = 'Zero homogeneous noise; factor-based inverse may be singular'
        end if
    end function cov_nearest_factor_homog
end module statsmodels_correlation_factors
