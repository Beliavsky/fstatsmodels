! SPDX-License-Identifier: MIT
! Independent portable implementation of covariance reduction (CORE).
! API and likelihood conventions follow statsmodels.regression.dimred
! CovarianceReduction (statsmodels BSD-3-Clause).  No Python code is copied.
module statsmodels_core
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    public :: covariance_reduction_model, covariance_reduction_results
    public :: covariance_reduction_prepare, covariance_reduction_fit, core_fit

    type :: covariance_reduction_model
        !! Sample group covariances (ddof=1), weighted marginal covariance.
        real(dp), allocatable :: covs(:,:,:) !! p,p,groups
        real(dp), allocatable :: covm(:,:)   !! p,p, sum(n_g*C_g)/n
        real(dp), allocatable :: labels(:)   !! sorted distinct group labels
        integer, allocatable :: group_sizes(:) !! n_g, aligned with covs
        integer :: nobs = 0                 !! total observations
        integer :: nvars = 0                !! predictor count
        integer :: ngroups = 0              !! group count
        integer :: status = 1              !! 0 OK, 1 invalid inputs
        character(len=160) :: message = 'Not initialized'
    contains
        procedure :: loglike => covariance_reduction_loglike
        procedure :: score => covariance_reduction_score
        procedure :: fit => covariance_reduction_model_fit
    end type covariance_reduction_model

    type :: covariance_reduction_results
        !! Orthogonal columns span the estimated covariance reduction space.
        real(dp), allocatable :: params(:,:) !! p,dim; orthonormal columns
        integer, allocatable :: group_sizes(:) !! n_g, sorted group order
        real(dp) :: llf = -huge(1.0_dp)       !! maximized CORE log likelihood
        real(dp) :: grad_norm = huge(1.0_dp) !! Grassmann tangent gradient norm
        integer :: iterations = 0           !! accepted optimization steps
        integer :: status = 1               !! 0 convergence; 1 invalid; 2 SPD; 3 bad start; 4 nonconverged
        logical :: converged = .false.
        character(len=160) :: message = 'Not calculated'
    end type covariance_reduction_results

    interface covariance_reduction_prepare
        module procedure prepare_core_real
        module procedure prepare_core_integer
    end interface
    interface covariance_reduction_fit
        module procedure fit_core_real
        module procedure fit_core_integer
    end interface
    interface core_fit
        module procedure fit_core_real
        module procedure fit_core_integer
    end interface

contains

    function prepare_core_integer(endog, exog) result(model)
        integer, intent(in) :: endog(:) !! group labels (n)
        real(dp), intent(in) :: exog(:,:) !! predictors (n,p)
        type(covariance_reduction_model) :: model
        model = prepare_core_real(real(endog,dp), exog)
    end function prepare_core_integer

    function prepare_core_real(endog, exog) result(model)
        !! Replicate statsmodels' within-group sample covariance convention.
        real(dp), intent(in) :: endog(:) !! finite group labels (n)
        real(dp), intent(in) :: exog(:,:) !! predictors (n,p)
        type(covariance_reduction_model) :: model
        real(dp), allocatable :: labels(:), means(:,:), delta(:), swap_cov(:,:)
        integer, allocatable :: group_id(:), counts(:)
        integer :: n, p, ng, i, j, k, g, ix
        real(dp) :: swap_label
        integer :: swap_count

        n = size(endog)
        p = size(exog,2)
        if (n < 4 .or. p < 1 .or. size(exog,1) /= n) then
            model%message = 'Require matching endog(n), exog(n,p) with n >= 4 and p >= 1'
            return
        end if
        if (.not. all(ieee_is_finite(endog)) .or. .not. all(ieee_is_finite(exog))) then
            model%message = 'Group labels and predictors must be finite'
            return
        end if
        allocate(labels(n), counts(n), group_id(n))
        counts = 0
        ng = 0
        do i = 1,n
            g = 1
            do while (g <= ng)
                ! Exact equality is deliberate for categorical numeric labels.
                if (endog(i) == labels(g)) exit
                g = g + 1
            end do
            if (g > ng) then
                ng = ng + 1
                labels(ng) = endog(i)
            end if
            group_id(i) = g
            counts(g) = counts(g) + 1
        end do
        if (ng < 2 .or. any(counts(1:ng) < 2)) then
            model%message = 'CORE requires at least two groups with at least two rows per group'
            return
        end if
        allocate(model%covs(p,p,ng),model%covm(p,p),model%labels(ng), &
            model%group_sizes(ng),means(p,ng),delta(p),swap_cov(p,p))
        model%labels = labels(1:ng)
        model%group_sizes = counts(1:ng)
        means = 0.0_dp
        model%covs = 0.0_dp
        do i = 1,n
            means(:,group_id(i)) = means(:,group_id(i)) + exog(i,:)
        end do
        do g = 1,ng
            means(:,g) = means(:,g)/real(counts(g),dp)
        end do
        do i = 1,n
            g = group_id(i)
            delta = exog(i,:) - means(:,g)
            do j = 1,p
                model%covs(:,j,g) = model%covs(:,j,g) + delta*delta(j)
            end do
        end do
        do g = 1,ng
            model%covs(:,:,g) = model%covs(:,:,g)/real(counts(g)-1,dp)
        end do
        ! pandas.groupby returns groups sorted by label by default.
        do i = 1,ng-1
            ix = i
            do j = i+1,ng
                if (model%labels(j) < model%labels(ix)) ix = j
            end do
            if (ix /= i) then
                swap_label = model%labels(i)
                model%labels(i) = model%labels(ix)
                model%labels(ix) = swap_label
                swap_count = model%group_sizes(i)
                model%group_sizes(i) = model%group_sizes(ix)
                model%group_sizes(ix) = swap_count
                swap_cov = model%covs(:,:,i)
                model%covs(:,:,i) = model%covs(:,:,ix)
                model%covs(:,:,ix) = swap_cov
            end if
        end do
        model%covm = 0.0_dp
        do k = 1,ng
            model%covm = model%covm + real(model%group_sizes(k),dp)*model%covs(:,:,k)/real(n,dp)
        end do
        model%nobs = n
        model%nvars = p
        model%ngroups = ng
        model%status = 0
        model%message = 'OK'
    end function prepare_core_real

    function covariance_reduction_loglike(self, params, status) result(llf)
        class(covariance_reduction_model), intent(in) :: self !! prepared group covariance model
        real(dp), intent(in) :: params(:,:) !! projection (p,dim), full column rank
        integer, optional, intent(out) :: status !! 0 valid; 1 shape; 2 singular projected matrix
        real(dp) :: llf
        integer :: istat
        call core_evaluate(self,params,llf,istat)
        if (present(status)) status = istat
    end function covariance_reduction_loglike

    function covariance_reduction_score(self, params, status) result(grad)
        class(covariance_reduction_model), intent(in) :: self !! prepared group covariance model
        real(dp), intent(in) :: params(:,:) !! projection (p,dim)
        integer, optional, intent(out) :: status !! 0 valid; 1 shape; 2 singular projected matrix
        real(dp), allocatable :: grad(:,:) !! p,dim Euclidean log-likelihood gradient
        real(dp) :: llf
        integer :: istat
        allocate(grad(size(params,1),size(params,2)))
        call core_evaluate(self,params,llf,istat,grad)
        if (present(status)) status = istat
    end function covariance_reduction_score

    subroutine core_evaluate(model, params, llf, status, grad)
        !! Positive definite Wishart criterion and analytical Euclidean score.
        !! objective = n/2 logdet(P' covm P) - sum n_g/2 logdet(P' cov_g P)
        type(covariance_reduction_model), intent(in) :: model
        real(dp), intent(in) :: params(:,:) !! p,dim projection
        real(dp), intent(out) :: llf !! objective (minus HUGE if invalid)
        integer, intent(out) :: status !! 0 OK; 1 invalid; 2 singular
        real(dp), optional, intent(out) :: grad(:,:) !! p,dim gradient
        real(dp), allocatable :: cp(:,:), mat(:,:), chol(:,:), rhs(:)
        real(dp) :: weight, ldet
        integer :: p, d, j, k
        logical :: ok

        llf = -huge(1.0_dp)
        status = 1
        if (present(grad)) grad = 0.0_dp
        p = model%nvars
        d = size(params,2)
        if (model%status /= 0 .or. d < 1 .or. d > p .or. size(params,1) /= p) return
        if (.not. all(ieee_is_finite(params))) return
        if (present(grad)) then
            if (size(grad,1) /= p .or. size(grad,2) /= d) return
        end if
        allocate(cp(p,d),mat(d,d),chol(d,d),rhs(d))
        llf = 0.0_dp
        status = 2
        do k = 0,model%ngroups
            if (k == 0) then
                weight = real(model%nobs,dp)
                cp = matmul(model%covm,params)
            else
                weight = -real(model%group_sizes(k),dp)
                cp = matmul(model%covs(:,:,k),params)
            end if
            mat = matmul(transpose(params),cp)
            call lower_cholesky(mat,chol,ok)
            if (.not. ok) then
                llf = -huge(1.0_dp)
                if (present(grad)) grad = 0.0_dp
                return
            end if
            ldet = 0.0_dp
            do j = 1,d
                ldet = ldet + 2.0_dp*log(chol(j,j))
            end do
            llf = llf + 0.5_dp*weight*ldet
            if (present(grad)) then
                do j = 1,p
                    rhs = cp(j,:)
                    call cholesky_solve(chol,rhs)
                    grad(j,:) = grad(j,:) + weight*rhs
                end do
            end if
        end do
        if (.not. ieee_is_finite(llf)) then
            llf = -huge(1.0_dp)
            if (present(grad)) grad = 0.0_dp
            return
        end if
        if (present(grad)) then
            if (.not. all(ieee_is_finite(grad))) return
        end if
        status = 0
    end subroutine core_evaluate

    function fit_core_integer(endog,exog,dim,start_params,maxiter,gtol) result(out)
        integer, intent(in) :: endog(:)       !! group labels
        real(dp), intent(in) :: exog(:,:)     !! predictors (n,p)
        integer, intent(in) :: dim            !! reduction dimension 1..p
        real(dp), optional, intent(in) :: start_params(:,:) !! initial p,dim projection
        integer, optional, intent(in) :: maxiter !! maximum optimization steps, default 200
        real(dp), optional, intent(in) :: gtol    !! tangent-gradient norm tolerance, default 1e-4
        type(covariance_reduction_results) :: out
        type(covariance_reduction_model) :: model
        model = prepare_core_integer(endog,exog)
        out = model%fit(dim,start_params,maxiter,gtol)
    end function fit_core_integer

    function fit_core_real(endog,exog,dim,start_params,maxiter,gtol) result(out)
        real(dp), intent(in) :: endog(:)      !! group labels
        real(dp), intent(in) :: exog(:,:)     !! predictors (n,p)
        integer, intent(in) :: dim            !! reduction dimension 1..p
        real(dp), optional, intent(in) :: start_params(:,:) !! initial p,dim projection
        integer, optional, intent(in) :: maxiter !! maximum optimization steps, default 200
        real(dp), optional, intent(in) :: gtol    !! tangent-gradient norm tolerance, default 1e-4
        type(covariance_reduction_results) :: out
        type(covariance_reduction_model) :: model
        model = prepare_core_real(endog,exog)
        out = model%fit(dim,start_params,maxiter,gtol)
    end function fit_core_real

    function covariance_reduction_model_fit(self,dim,start_params,maxiter,gtol) result(out)
        !! Gradient ascent on Grassmann/Stiefel with QR retraction and Armijo search.
        class(covariance_reduction_model), intent(in) :: self !! model with group covariances
        integer, intent(in) :: dim     !! projected dimension, 1..p
        real(dp), optional, intent(in) :: start_params(:,:) !! p by dim starting matrix
        integer, optional, intent(in) :: maxiter !! defaults to 200
        real(dp), optional, intent(in) :: gtol  !! defaults to 1e-4
        type(covariance_reduction_results) :: out
        real(dp), allocatable :: params(:,:), grad(:,:), tangent(:,:), trial(:,:), trial0(:,:)
        real(dp) :: llf, lltrial, gnorm, gnorm2, alpha, tolerance
        integer :: niter, limit, p, j, step, istat
        logical :: ok, accepted

        if (self%status /= 0) then
            out%message = self%message
            return
        end if
        p = self%nvars
        limit = 200
        tolerance = 1.0e-4_dp
        if (present(maxiter)) limit = maxiter
        if (present(gtol)) tolerance = gtol
        if (dim < 1 .or. dim > p .or. limit < 0 .or. .not. ieee_is_finite(tolerance) &
            .or. tolerance <= 0.0_dp .or. any(self%group_sizes <= dim)) then
            out%message = 'Require 1 <= dim <= p, every group size > dim, maxiter >= 0, gtol > 0'
            return
        end if
        allocate(params(p,dim), grad(p,dim), tangent(p,dim),trial(p,dim),trial0(p,dim))
        params = 0.0_dp
        do j = 1,dim
            params(j,j) = 1.0_dp
        end do
        if (present(start_params)) then
            if (size(start_params,1) /= p .or. size(start_params,2) /= dim) then
                out%status = 3
                out%message = 'start_params must have shape (p,dim)'
                return
            end if
            if (.not. all(ieee_is_finite(start_params))) then
                out%status = 3
                out%message = 'start_params must be finite'
                return
            end if
            call orthonormalize(start_params,params,ok)
            if (.not. ok) then
                out%status = 3
                out%message = 'start_params columns must be linearly independent'
                return
            end if
        end if
        call core_evaluate(self,params,llf,istat,grad)
        if (istat /= 0) then
            out%status = 2
            out%message = 'Initial projected covariance is singular'
            return
        end if
        out%group_sizes = self%group_sizes
        out%status = 4
        out%message = 'CORE optimization did not converge'
        do niter = 0,limit
            ! For right-orthogonally invariant likelihood, G-P(P'G) is
            ! the Grassmann tangent gradient and respects P'P = I.
            tangent = grad - matmul(params,matmul(transpose(params),grad))
            gnorm2 = sum(tangent*tangent)
            gnorm = sqrt(gnorm2)
            out%grad_norm = gnorm
            if (gnorm <= tolerance) then
                out%status = 0
                out%converged = .true.
                out%message = 'OK'
                exit
            end if
            if (niter == limit) exit
            ! Scale the first step to avoid overshooting when n is large;
            ! Armijo backtracking supplies globalized ascent.
            alpha = min(1.0_dp, 1.0_dp/max(1.0_dp,gnorm))
            accepted = .false.
            do step = 1,55
                trial0 = params + alpha*tangent
                call orthonormalize(trial0,trial,ok)
                if (ok) then
                    call core_evaluate(self,trial,lltrial,istat)
                    if (istat == 0) then
                        if (lltrial >= llf + 1.0e-4_dp*alpha*gnorm2) then
                            accepted = .true.
                            exit
                        end if
                    end if
                end if
                alpha = alpha*0.5_dp
            end do
            if (.not. accepted) exit
            params = trial
            llf = lltrial
            call core_evaluate(self,params,llf,istat,grad)
            if (istat /= 0) then
                out%status = 2
                out%message = 'Projected covariance became singular'
                exit
            end if
            out%iterations = out%iterations+1
        end do
        out%params = params
        out%llf = llf
    end function covariance_reduction_model_fit

    subroutine lower_cholesky(a,l,ok)
        !! Cholesky of projected covariance with a relative pivot cutoff.
        real(dp), intent(in) :: a(:,:)  !! positive definite d,d matrix
        real(dp), intent(out) :: l(:,:) !! lower triangular output d,d
        logical, intent(out) :: ok !! true if positive definite
        real(dp) :: cutoff, scale, t
        integer :: d, i, j
        ok = .false.
        d = size(a,1)
        l = 0.0_dp
        if (size(a,2) /= d .or. size(l,1) /= d .or. size(l,2) /= d) return
        scale = 0.0_dp
        do i = 1,d
            scale = max(scale,abs(a(i,i)))
        end do
        if (.not. ieee_is_finite(scale) .or. scale <= 0.0_dp) return
        cutoff = 64.0_dp*epsilon(1.0_dp)*real(d,dp)*scale
        do i = 1,d
            do j = 1,i-1
                t = a(i,j) - dot_product(l(i,1:j-1),l(j,1:j-1))
                l(i,j) = t/l(j,j)
            end do
            t = a(i,i) - dot_product(l(i,1:i-1),l(i,1:i-1))
            if (.not. ieee_is_finite(t) .or. t <= cutoff) return
            l(i,i) = sqrt(t)
        end do
        ok = .true.
    end subroutine lower_cholesky

    subroutine cholesky_solve(l,b)
        !! In-place (L L^T)^{-1} b for small dense projected covariances.
        real(dp), intent(in) :: l(:,:)  !! lower Cholesky d,d
        real(dp), intent(inout) :: b(:) !! RHS overwritten by solution, d
        integer :: d, i
        d = size(b)
        do i = 1,d
            b(i) = (b(i)-dot_product(l(i,1:i-1),b(1:i-1)))/l(i,i)
        end do
        do i = d,1,-1
            b(i) = (b(i)-dot_product(l(i+1:d,i),b(i+1:d)))/l(i,i)
        end do
    end subroutine cholesky_solve

    subroutine orthonormalize(a,q,ok)
        !! Two-pass modified Gram-Schmidt (QR) retraction for modest p,dim.
        real(dp), intent(in) :: a(:,:) !! candidate p,dim
        real(dp), intent(out) :: q(:,:) !! orthonormal p,dim columns
        logical, intent(out) :: ok !! whether full rank
        real(dp), allocatable :: v(:)
        real(dp) :: normv, scale
        integer :: i, j, pass, p, d
        p = size(a,1)
        d = size(a,2)
        ok = .false.
        if (size(q,1) /= p .or. size(q,2) /= d) return
        if (.not. all(ieee_is_finite(a))) return
        scale = maxval(abs(a))
        if (scale <= 0.0_dp) return
        allocate(v(p))
        q = 0.0_dp
        do j = 1,d
            v = a(:,j)
            do pass = 1,2
                do i = 1,j-1
                    v = v - dot_product(q(:,i),v)*q(:,i)
                end do
            end do
            normv = sqrt(dot_product(v,v))
            if (.not. ieee_is_finite(normv) .or. normv <= 64.0_dp*epsilon(1.0_dp)*scale) return
            q(:,j) = v/normv
        end do
        ok = .true.
    end subroutine orthonormalize

end module statsmodels_core
