! SPDX-License-Identifier: MIT
! Regularized sliced inverse regression (SIR), after the mathematical
! formulation of statsmodels.regression.dimred.SlicedInverseReg.
! Independent Fortran implementation; no Python / BLAS / LAPACK required.
module statsmodels_dimred_regularized
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64

    public :: regularized_sir_model, regularized_sir_results
    public :: regularized_sir_prepare, sir_fit_regularized
    public :: sliced_inverse_regression_fit_regularized

    type :: regularized_sir_model
        !! Reusable centered/sliced covariance model, with the exact
        !! statsmodels 0.14.6 sample-covariance and slice-size conventions.
        integer :: nobs = 0
        integer :: nvars = 0
        integer :: ndim = 0
        integer :: n_slices = 0
        integer :: status = 1
        character(len=160) :: message = 'Not initialized'
        integer, allocatable :: slice_sizes(:)        !! numbers per slice
        real(dp), allocatable :: covariance(:,:)       !! (p,p), sample ddof=1
        real(dp), allocatable :: slice_means(:,:)      !! (n_slices,p), centered X
        real(dp), allocatable :: slice_props(:)        !! (n_slices), sizes/n
        real(dp), allocatable :: penalty(:,:)          !! (m,p), regularizes PA
        real(dp), allocatable :: sliced_covariance(:,:) !! (p,p), sum props*mean*mean'
    contains
        procedure :: objective => sir_objective
        procedure :: gradient => sir_gradient
        procedure :: fit => sir_fit_prepared
    end type regularized_sir_model

    type :: regularized_sir_results
        !! Orthogonal columns span the effective dimension reduction space.
        real(dp), allocatable :: params(:,:)       !! (p,ndim), orthonormal
        integer, allocatable :: slice_sizes(:)    !! n_slices
        real(dp) :: objective = huge(1.0_dp)    !! minimized residual+penalty
        real(dp) :: grad_norm = huge(1.0_dp)    !! Grassmann tangent gradient
        integer :: iterations = 0
        integer :: n_slices = 0
        logical :: converged = .false.
        integer :: status = 1                   !! 0 success, 1 bad input, 2 singular, 3 bad start, 4 iteration limit
        character(len=160) :: message = 'Not calculated'
    end type regularized_sir_results

    interface sir_fit_regularized
        module procedure sliced_inverse_regression_fit_regularized
    end interface sir_fit_regularized

contains

    function sliced_inverse_regression_fit_regularized(endog, exog, pen_mat, ndim, slice_n, &
            maxiter, gtol, start_params) result(out)
        !! Penalized SIR with Grassmann optimization. The rows of pen_mat
        !! define linear combinations to penalize (e.g. second differences).
        real(dp), intent(in) :: endog(:)                    !! (n), response
        real(dp), intent(in) :: exog(:,:)                   !! (n,p), predictors
        real(dp), intent(in) :: pen_mat(:,:)                !! (m,p), penalty matrix
        integer, intent(in), optional :: ndim              !! number of EDR directions, default 1
        integer, intent(in), optional :: slice_n           !! target observations per slice, default 20
        integer, intent(in), optional :: maxiter           !! max iterations, default 100
        real(dp), intent(in), optional :: gtol             !! tangent norm tolerance, default 1e-3
        real(dp), intent(in), optional :: start_params(:,:) !! (p,ndim), optional start
        type(regularized_sir_results) :: out
        type(regularized_sir_model) :: mdl

        mdl = regularized_sir_prepare(endog, exog, pen_mat, ndim, slice_n)
        out = mdl%fit(start_params=start_params, maxiter=maxiter, gtol=gtol)
    end function sliced_inverse_regression_fit_regularized

    function regularized_sir_prepare(endog, exog, pen_mat, ndim, slice_n) result(mdl)
        !! Form the within-slice means and the sample covariance as used by
        !! Python statsmodels. np.array_split puts leftovers in early slices.
        real(dp), intent(in) :: endog(:)          !! (n), response
        real(dp), intent(in) :: exog(:,:)         !! (n,p), predictors
        real(dp), intent(in) :: pen_mat(:,:)      !! (m,p), penalty matrix
        integer, intent(in), optional :: ndim    !! number of EDR directions, default 1
        integer, intent(in), optional :: slice_n !! target observations per slice, default 20
        type(regularized_sir_model) :: mdl
        integer, allocatable :: order(:)
        real(dp), allocatable :: x(:,:), c(:,:), l(:,:), meanx(:), sm(:)
        integer :: n, p, d, target, ns, k, j, lo, hi, i
        logical :: ok

        n = size(endog)
        p = size(exog,2)
        d = 1
        if (present(ndim)) d = ndim
        target = 20
        if (present(slice_n)) target = slice_n
        if (n < 3 .or. p < 1 .or. n <= p .or. size(exog,1) /= n) then
            mdl%message = 'Require exog(n,p), n > p, n >= 3, and p >= 1'
            return
        end if
        if (d < 1 .or. d > p .or. target < 1 .or. target > n) then
            mdl%message = 'Require 1 <= ndim <= p and 1 <= slice_n <= n'
            return
        end if
        if (size(pen_mat,2) /= p) then
            mdl%message = 'pen_mat must have exactly p columns'
            return
        end if
        if (.not. all(ieee_is_finite(endog)) .or. .not. all(ieee_is_finite(exog)) .or. &
                .not. all(ieee_is_finite(pen_mat))) then
            mdl%message = 'All data and penalty entries must be finite'
            return
        end if
        ns = n / target
        mdl%nobs = n
        mdl%nvars = p
        mdl%ndim = d
        mdl%n_slices = ns
        allocate(mdl%slice_sizes(ns),mdl%slice_props(ns),mdl%slice_means(ns,p), &
            mdl%covariance(p,p),mdl%sliced_covariance(p,p),mdl%penalty(size(pen_mat,1),p))
        mdl%penalty = pen_mat
        mdl%slice_sizes = n/ns
        mdl%slice_sizes(1:mod(n,ns)) = mdl%slice_sizes(1:mod(n,ns)) + 1
        mdl%slice_props = real(mdl%slice_sizes,dp)/real(n,dp)
        call stable_sort_indices(endog,order)
        allocate(x(n,p), meanx(p), c(p,p), sm(p))
        x = exog(order,:)
        meanx = sum(x,dim=1)/real(n,dp)
        do j = 1,p
            x(:,j) = x(:,j)-meanx(j)
        end do
        c = matmul(transpose(x),x)/real(n-1,dp)
        call cholesky(c,l,ok)
        if (.not. ok) then
            mdl%status = 2
            mdl%message = 'Predictor sample covariance is singular or nearly singular'
            return
        end if
        mdl%covariance = c
        mdl%sliced_covariance = 0.0_dp
        lo = 1
        do k = 1,ns
            hi = lo + mdl%slice_sizes(k)-1
            sm = sum(x(lo:hi,:),dim=1)/real(mdl%slice_sizes(k),dp)
            mdl%slice_means(k,:) = sm
            do i = 1,p
                mdl%sliced_covariance(:,i) = mdl%sliced_covariance(:,i) + &
                    mdl%slice_props(k)*sm*sm(i)
            end do
            lo = hi+1
        end do
        mdl%status = 0
        mdl%message = 'OK'
    end function regularized_sir_prepare

    function sir_objective(self, a, status) result(value)
        class(regularized_sir_model), intent(in) :: self !! prepared model
        real(dp), intent(in) :: a(:,:)                   !! (p,ndim) directions
        integer, optional, intent(out) :: status         !! 0 valid or error code
        real(dp) :: value
        real(dp), allocatable :: grad(:,:)
        integer :: st
        call evaluate(self,a,value,grad,st)
        if (present(status)) status = st
    end function sir_objective

    function sir_gradient(self, a, status) result(grad)
        class(regularized_sir_model), intent(in) :: self !! prepared model
        real(dp), intent(in) :: a(:,:)                   !! (p,ndim) directions
        integer, optional, intent(out) :: status         !! 0 valid or error code
        real(dp), allocatable :: grad(:,:)               !! (p,ndim) unconstrained gradient
        real(dp) :: value
        integer :: st
        call evaluate(self,a,value,grad,st)
        if (present(status)) status = st
    end function sir_gradient

    subroutine evaluate(self, a, value, grad, status)
        !! F = ||P*A||_F^2 + tr(S) - tr((B'B)^-1 * B'SB), B=C*A.
        !! dF/dA = 2P'PA - 2C(I-B(B'B)^-1B')SB(B'B)^-1.
        class(regularized_sir_model), intent(in) :: self !! prepared model
        real(dp), intent(in) :: a(:,:)                    !! (p,d), full rank
        real(dp), intent(out) :: value                    !! penalized SIR objective
        real(dp), allocatable, intent(out) :: grad(:,:)   !! unconstrained gradient (p,d)
        integer, intent(out) :: status                    !! 0 valid, 1 input, 2 rank deficient
        real(dp), allocatable :: b(:,:), gram(:,:), ch(:,:), invg(:,:), tmp(:,:), &
            q(:,:), pa(:,:), sg(:,:), weighted(:,:)
        integer :: p, d, j
        logical :: ok
        status = 1
        value = huge(1.0_dp)
        if (self%status /= 0) return
        p = self%nvars
        d = self%ndim
        if (size(a,1) /= p .or. size(a,2) /= d) return
        if (.not. all(ieee_is_finite(a))) return
        allocate(grad(p,d))
        grad = 0.0_dp
        b = matmul(self%covariance,a)
        gram = matmul(transpose(b),b)
        call cholesky(gram,ch,ok)
        if (.not. ok) then
            status = 2
            return
        end if
        allocate(invg(d,d))
        invg = 0.0_dp
        do j = 1,d
            invg(j,j) = 1.0_dp
        end do
        call cholesky_solve(ch,invg)
        sg = matmul(self%sliced_covariance,b)
        weighted = matmul(transpose(b),sg)
        pa = matmul(self%penalty,a)
        q = matmul(invg,weighted)
        value = sum(pa*pa)
        do j = 1,p
            value = value + self%sliced_covariance(j,j)
        end do
        do j = 1,d
            value = value - q(j,j)
        end do
        tmp = sg-matmul(b,matmul(invg,weighted))
        grad = 2.0_dp*matmul(transpose(self%penalty),pa) &
            - 2.0_dp*matmul(self%covariance,matmul(tmp,invg))
        if (ieee_is_finite(value) .and. all(ieee_is_finite(grad))) then
            status = 0
        else
            status = 2
            value = huge(1.0_dp)
        end if
    end subroutine evaluate

    function sir_fit_prepared(self, start_params, maxiter, gtol) result(out)
        !! QR-retracted Armijo descent in the Grassmann tangent space.
        !! Unlike the older Python optimizer, this projects the full
        !! matrix gradient to (I-AA')G for ndim>1.
        class(regularized_sir_model), intent(in) :: self !! prepared model
        real(dp), optional, intent(in) :: start_params(:,:) !! initial (p,ndim)
        integer, optional, intent(in) :: maxiter          !! iterations, default 100
        real(dp), optional, intent(in) :: gtol            !! tangent tolerance, default 1e-3
        type(regularized_sir_results) :: out
        real(dp), allocatable :: a(:,:), gg(:,:), tang(:,:), trial(:,:), g(:,:)
        real(dp) :: val, test_val, normg, tol, step, laststep, slope
        integer :: it, lim, p, d, status, backtrack, j
        logical :: ok, accepted
        if (self%status /= 0) then
            out%status = self%status
            out%message = self%message
            return
        end if
        p = self%nvars
        d = self%ndim
        lim = 100
        if (present(maxiter)) lim = maxiter
        tol = 1.0e-3_dp
        if (present(gtol)) tol = gtol
        if (lim < 0 .or. .not. ieee_is_finite(tol) .or. tol <= 0.0_dp) then
            out%message = 'Require maxiter >= 0 and finite gtol > 0'
            return
        end if
        allocate(a(p,d))
        if (present(start_params)) then
            if (size(start_params,1) /= p .or. size(start_params,2) /= d) then
                out%status = 3
                out%message = 'start_params must have shape (p,ndim)'
                return
            end if
            if (.not. all(ieee_is_finite(start_params))) then
                out%status = 3
                out%message = 'start_params must be finite'
                return
            end if
            a = start_params
        else
            a = 0.0_dp
            do j = 1,d
                a(j,j) = 1.0_dp
            end do
        end if
        call orthonormalize(a,ok)
        if (.not. ok) then
            out%status = 3
            out%message = 'start_params columns must be independent'
            return
        end if
        out%n_slices = self%n_slices
        out%slice_sizes = self%slice_sizes
        call evaluate(self,a,val,g,status)
        if (status /= 0) then
            out%status = 2
            out%message = 'Initial projected covariance is singular'
            return
        end if
        laststep = 1.0_dp
        do it = 0,lim
            tang = g-matmul(a,matmul(transpose(a),g))
            normg = sqrt(sum(tang*tang))
            if (normg <= tol) then
                out%converged = .true.
                out%status = 0
                out%message = 'OK'
                exit
            end if
            if (it == lim) exit
            slope = normg*normg
            step = min(4.0_dp,2.0_dp*laststep)
            accepted = .false.
            do backtrack = 1,60
                trial = a-step*tang
                call orthonormalize(trial,ok)
                if (ok) then
                    call evaluate(self,trial,test_val,gg,status)
                    if (status == 0 .and. test_val <= val-1.0e-4_dp*step*slope) then
                        accepted = .true.
                        exit
                    end if
                end if
                step = 0.5_dp*step
                if (step < 1.0e-13_dp) exit
            end do
            if (.not. accepted) then
                out%message = 'Line search failed to decrease objective'
                exit
            end if
            a = trial
            g = gg
            val = test_val
            laststep = step
            out%iterations = it+1
        end do
        if (.not. out%converged) then
            out%status = 4
            if (out%message == 'Not calculated') out%message = 'Iteration limit reached before convergence'
        end if
        out%params = a
        out%objective = val
        out%grad_norm = sqrt(sum(tang*tang))
    end function sir_fit_prepared

    subroutine orthonormalize(a,ok)
        !! Twice-reorthogonalized modified Gram-Schmidt QR, Q only.
        real(dp), intent(inout) :: a(:,:) !! candidate (p,d), replaced with Q
        logical, intent(out) :: ok         !! false for dependent columns
        real(dp) :: nrm, scale, original
        integer :: i,j,pass
        ok = .false.
        do j = 1,size(a,2)
            original = sqrt(sum(a(:,j)*a(:,j)))
            if (.not. ieee_is_finite(original) .or. original <= tiny(1.0_dp)) return
            do pass = 1,2
                do i = 1,j-1
                    a(:,j) = a(:,j)-dot_product(a(:,i),a(:,j))*a(:,i)
                end do
            end do
            nrm = sqrt(sum(a(:,j)*a(:,j)))
            scale = 64.0_dp*epsilon(1.0_dp)*real(max(1,size(a,1)),dp)*original
            if (.not. ieee_is_finite(nrm) .or. nrm <= scale) return
            a(:,j) = a(:,j)/nrm
        end do
        ok = .true.
    end subroutine orthonormalize

    subroutine cholesky(a,l,ok)
        !! Positive definiteness check relative to diagonal scale.
        real(dp), intent(in) :: a(:,:)                 !! symmetric (p,p)
        real(dp), allocatable, intent(out) :: l(:,:)    !! Cholesky lower
        logical, intent(out) :: ok                      !! positive definite
        integer :: p,i,j
        real(dp) :: v, diagscale, cutoff
        ok = .false.
        p = size(a,1)
        if (size(a,2) /= p .or. p < 1 .or. .not. all(ieee_is_finite(a))) return
        diagscale = maxval(abs([(a(i,i),i=1,p)]))
        if (diagscale <= 0.0_dp) return
        cutoff = 64.0_dp*epsilon(1.0_dp)*real(p,dp)*diagscale
        allocate(l(p,p))
        l = 0.0_dp
        do i = 1,p
            v = a(i,i)-sum(l(i,1:i-1)**2)
            if (v <= cutoff) return
            l(i,i) = sqrt(v)
            do j = i+1,p
                l(j,i) = (a(j,i)-sum(l(j,1:i-1)*l(i,1:i-1)))/l(i,i)
            end do
        end do
        ok = .true.
    end subroutine cholesky

    subroutine cholesky_solve(l,x)
        !! Solve L L' X = B in place, all right-hand sides.
        real(dp), intent(in) :: l(:,:)   !! lower Cholesky (p,p)
        real(dp), intent(inout) :: x(:,:) !! (p,k), overwritten with solution
        integer :: n,i,j
        n = size(l,1)
        do i = 1,n
            do j = 1,i-1
                x(i,:) = x(i,:) - l(i,j)*x(j,:)
            end do
            x(i,:) = x(i,:)/l(i,i)
        end do
        do i = n,1,-1
            do j = i+1,n
                x(i,:) = x(i,:) - l(j,i)*x(j,:)
            end do
            x(i,:) = x(i,:)/l(i,i)
        end do
    end subroutine cholesky_solve

    subroutine stable_sort_indices(y,order)
        !! Stable merge sort of response indices, O(n log n).
        real(dp), intent(in) :: y(:)                 !! response values (n)
        integer, allocatable, intent(out) :: order(:) !! sorted row indices
        integer, allocatable :: tmp(:)
        integer :: n,width,lo,mid,hi,i,j,k
        n = size(y)
        allocate(order(n),tmp(n))
        order = [(i,i=1,n)]
        width = 1
        do while(width<n)
            lo = 1
            do while(lo<=n)
                mid = min(lo+width-1,n)
                hi = min(lo+2*width-1,n)
                i = lo
                j = mid+1
                do k = lo,hi
                    if (i>mid) then
                        tmp(k)=order(j)
                        j=j+1
                    else if (j>hi) then
                        tmp(k)=order(i)
                        i=i+1
                    else if (y(order(i))<=y(order(j))) then
                        tmp(k)=order(i)
                        i=i+1
                    else
                        tmp(k)=order(j)
                        j=j+1
                    end if
                end do
                lo=hi+1
            end do
            order=tmp
            width=2*width
        end do
    end subroutine stable_sort_indices

end module statsmodels_dimred_regularized
