! SPDX-License-Identifier: MIT
! Nodewise L1-regularized regressions for approximate inverse covariance.
! Independent Fortran 2008 implementation of the estimator in
! statsmodels.stats.regularized_covariance.RegularizedInvCovariance.
module statsmodels_regularized_covariance
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64

    public :: regularized_inv_covariance_fit, regularized_inv_covariance
    public :: regularized_inverse_covariance_results

    type :: regularized_inverse_covariance_results
        !! Nodewise-lasso approximate precision matrix, NOT necessarily symmetric.
        real(dp), allocatable :: approx_inv_cov(:,:)  !! p by p, row i is node i
        real(dp), allocatable :: nodewise_coeff(:,:)  !! regression of column i, row i; zero diagonal
        real(dp), allocatable :: nodewise_weight(:)   !! sqrt(RSS/n + L1 penalty), p
        real(dp), allocatable :: nodewise_rmse(:)     !! sqrt(RSS/n), p
        real(dp), allocatable :: nodewise_penalty(:)  !! sum alpha(j)*abs(beta(j)), p
        integer, allocatable :: iterations(:)        !! coordinate-descent sweeps, p
        logical, allocatable :: converged(:)        !! coordinate stationarity met, p
        real(dp) :: max_kkt_residual = 0.0_dp        !! maximum absolute (unscaled) KKT violation
        integer :: status = 1                      !! 0 success, 1 invalid, 2 nonconvergence, 3 singular
        character(len=160) :: message = 'Not calculated'
    end type regularized_inverse_covariance_results

    interface regularized_inv_covariance_fit
        module procedure fit_scalar_penalty, fit_vector_penalty
    end interface regularized_inv_covariance_fit

    interface regularized_inv_covariance
        module procedure fit_scalar_penalty, fit_vector_penalty
    end interface regularized_inv_covariance

contains

    function fit_scalar_penalty(exog,alpha,maxiter,tol) result(out)
        !! Fit nodewise LASSO with one L1 penalty for every predictor.
        !! Exog is used as provided: no centering, scaling, or intercept.
        real(dp), intent(in) :: exog(:,:)        !! weighted/raw design; observations by variables
        real(dp), optional, intent(in) :: alpha !! nonnegative L1 coefficient, default 0
        integer, optional, intent(in) :: maxiter !! maximum coordinate sweeps, default 5000
        real(dp), optional, intent(in) :: tol    !! relative KKT tolerance, default 1e-10
        type(regularized_inverse_covariance_results) :: out
        real(dp), allocatable :: penalties(:)
        real(dp) :: a
        a = 0.0_dp
        if (present(alpha)) a = alpha
        penalties = spread(a,1,size(exog,2))
        call fit_core(exog,penalties,out,maxiter,tol)
    end function fit_scalar_penalty

    function fit_vector_penalty(exog,alpha,maxiter,tol) result(out)
        !! For row i, coefficient j (j /= i) has L1 penalty alpha(j).
        !! This extends the scalar-only working Python interface.
        real(dp), intent(in) :: exog(:,:)    !! observations by variables
        real(dp), intent(in) :: alpha(:)     !! nonnegative coefficient penalties; length p
        integer, optional, intent(in) :: maxiter !! maximum coordinate sweeps
        real(dp), optional, intent(in) :: tol !! relative KKT tolerance
        type(regularized_inverse_covariance_results) :: out
        call fit_core(exog,alpha,out,maxiter,tol)
    end function fit_vector_penalty

    subroutine fit_core(exog,alpha,out,maxiter,tol)
        !! Estimate p nodewise regressions min_beta RSS/(2*n) + sum_j alpha_j*abs(beta_j).
        !! The original statsmodels row normalization is 1/(RSS/n + penalty).
        real(dp), intent(in) :: exog(:,:)  !! n observations by p original regressors
        real(dp), intent(in) :: alpha(:)   !! penalty per original regressor, p
        type(regularized_inverse_covariance_results), intent(out) :: out !! output and diagnostics
        integer, optional, intent(in) :: maxiter !! maximum iterations per node
        real(dp), optional, intent(in) :: tol !! relative tolerance for KKT violations
        real(dp), allocatable :: gram(:,:), beta(:), residual(:), errors(:)
        real(dp) :: convergence_tol, denom, penalty, rmse2, kkt
        real(dp) :: candidate, delta, z, thresh, local_scale
        integer :: n,p,iterations_limit,i,j,sweep,used_iterations
        logical :: done, solved
        character(len=160) :: why

        n = size(exog,1)
        p = size(exog,2)
        if (n < 2 .or. p < 1 .or. size(alpha) /= p) then
            out%message = 'Require exog shape (n >= 2,p >= 1) and alpha length p'
            return
        end if
        if (.not. all(ieee_is_finite(exog)) .or. .not. all(ieee_is_finite(alpha))) then
            out%message = 'Design and penalties must contain only finite values'
            return
        end if
        if (any(alpha < 0.0_dp)) then
            out%message = 'Penalty values must be nonnegative'
            return
        end if
        iterations_limit = 5000
        convergence_tol = 1.0e-10_dp
        if (present(maxiter)) iterations_limit = maxiter
        if (present(tol)) convergence_tol = tol
        if (iterations_limit < 1 .or. .not. ieee_is_finite(convergence_tol) .or. convergence_tol <= 0.0_dp) then
            out%message = 'maxiter must be positive and tol must be finite and positive'
            return
        end if

        gram = matmul(transpose(exog),exog)/real(n,dp)
        if (.not. all(ieee_is_finite(gram))) then
            out%message = 'Nonfinite Gram matrix; rescale the design'
            return
        end if
        do i = 1,p
            if (gram(i,i) <= tiny(1.0_dp)) then
                out%message = 'Zero or underflowed design column norm'
                out%status = 3
                return
            end if
        end do
        allocate(out%approx_inv_cov(p,p),out%nodewise_coeff(p,p), &
            out%nodewise_weight(p),out%nodewise_rmse(p),out%nodewise_penalty(p), &
            out%iterations(p),out%converged(p))
        out%approx_inv_cov = 0.0_dp
        out%nodewise_coeff = 0.0_dp
        out%nodewise_weight = 0.0_dp
        out%nodewise_rmse = 0.0_dp
        out%nodewise_penalty = 0.0_dp
        out%iterations = 0
        out%converged = .false.
        out%status = 0
        out%message = 'OK'
        allocate(beta(p),residual(p),errors(n))

        do i = 1,p
            beta = 0.0_dp
            used_iterations = 0
            done = .false.
            if (.not. any(alpha > 0.0_dp)) then
                ! Avoid slow coordinate descent at alpha=0, especially for
                ! moderately correlated designs. Equivalent normal-equation
                ! solution to statsmodels' unpenalized nodewise OLS.
                call unpenalized_node(gram,i,beta,solved)
                if (.not. solved) then
                    out%status = 3
                    write(why,'(a,i0)') 'Unpenalized nodewise design is singular at column ',i
                    out%message = why
                    return
                end if
                used_iterations = 1
                done = .true.
            else
                residual = gram(:,i)
                local_scale = max(1.0_dp,maxval(abs(gram(:,i))))
                do sweep = 1,iterations_limit
                    do j = 1,p
                        if (j == i) cycle
                        z = beta(j)+residual(j)/gram(j,j)
                        thresh = alpha(j)/gram(j,j)
                        candidate = sign(max(0.0_dp,abs(z)-thresh),z)
                        delta = candidate-beta(j)
                        if (abs(delta) > tiny(1.0_dp)) then
                            beta(j) = candidate
                            residual = residual - gram(:,j)*delta
                        end if
                    end do
                    used_iterations = sweep
                    kkt = kkt_residual(residual,beta,alpha,i)
                    if (kkt <= convergence_tol*local_scale) then
                        done = .true.
                        exit
                    end if
                end do
            end if

            ! Compute sample residual variance directly to avoid catastrophic
            ! cancellation of G(i,i)-2*G(i,:)*beta+beta'*G*beta.
            errors = exog(:,i)-matmul(exog,beta)
            rmse2 = sum(errors**2)/real(n,dp)
            penalty = sum(alpha*abs(beta))
            denom = rmse2 + penalty
            if (.not. ieee_is_finite(denom) .or. &
                denom <= 64.0_dp*epsilon(1.0_dp)*gram(i,i)) then
                out%status = 3
                write(why,'(a,i0)') 'Zero/invalid nodewise residual scale at column ',i
                out%message = why
                return
            end if

            residual = gram(:,i)-matmul(gram,beta)
            kkt = kkt_residual(residual,beta,alpha,i)
            out%max_kkt_residual = max(out%max_kkt_residual,kkt)
            out%nodewise_coeff(i,:) = beta
            out%nodewise_weight(i) = sqrt(denom)
            out%nodewise_rmse(i) = sqrt(rmse2)
            out%nodewise_penalty(i) = penalty
            out%iterations(i) = used_iterations
            out%converged(i) = done
            out%approx_inv_cov(i,:) = -beta/denom
            out%approx_inv_cov(i,i) = 1.0_dp/denom
            if (.not. done .and. out%status == 0) then
                out%status = 2
                write(why,'(a,i0)') 'Nodewise LASSO did not converge at column ',i
                out%message = why
            end if
        end do
    end subroutine fit_core

    pure real(dp) function kkt_residual(residual,beta,alpha,excluded) result(worst)
        !! Exact coordinate KKT error for the weighted L1 objective.
        real(dp), intent(in) :: residual(:) !! Gram response minus Gram*beta
        real(dp), intent(in) :: beta(:) !! fitted nodewise parameters
        real(dp), intent(in) :: alpha(:) !! penalties
        integer, intent(in) :: excluded !! omitted response column
        real(dp) :: v
        integer :: j
        worst = 0.0_dp
        do j = 1,size(beta)
            if (j == excluded) cycle
            if (abs(beta(j)) <= tiny(1.0_dp)) then
                v = max(0.0_dp,abs(residual(j))-alpha(j))
            else
                v = abs(residual(j)-sign(alpha(j),beta(j)))
            end if
            worst = max(worst,v)
        end do
    end function kkt_residual

    subroutine unpenalized_node(gram,excluded,beta,solved)
        !! Cholesky on the (p-1) square Gram submatrix; no BLAS dependency.
        real(dp), intent(in) :: gram(:,:) !! Gram matrix, p by p
        integer, intent(in) :: excluded !! response index (not regressed upon itself)
        real(dp), intent(out) :: beta(:) !! p coefficients with beta(excluded)=0
        logical, intent(out) :: solved !! true if design has full column rank
        real(dp), allocatable :: a(:,:), lower(:,:), b(:), y(:), x(:)
        real(dp) :: t, pivot_floor
        integer :: p,m,i,j,k,orig_i,orig_j
        p = size(beta)
        m = p-1
        beta = 0.0_dp
        solved = .true.
        if (m == 0) return
        allocate(a(m,m),lower(m,m),b(m),y(m),x(m))
        lower = 0.0_dp
        orig_i = 0
        do i = 1,p
            if (i == excluded) cycle
            orig_i = orig_i+1
            b(orig_i) = gram(i,excluded)
            orig_j = 0
            do j = 1,p
                if (j == excluded) cycle
                orig_j = orig_j+1
                a(orig_i,orig_j) = gram(i,j)
            end do
        end do
        pivot_floor = maxval(abs(a))*64.0_dp*epsilon(1.0_dp)
        do i = 1,m
            do j = 1,i
                t = a(i,j)
                do k = 1,j-1
                    t = t-lower(i,k)*lower(j,k)
                end do
                if (i == j) then
                    if (t <= pivot_floor) then
                        solved = .false.
                        return
                    end if
                    lower(i,j) = sqrt(t)
                else
                    lower(i,j) = t/lower(j,j)
                end if
            end do
        end do
        do i = 1,m
            t = b(i)
            do j = 1,i-1
                t = t-lower(i,j)*y(j)
            end do
            y(i) = t/lower(i,i)
        end do
        do i = m,1,-1
            t = y(i)
            do j = i+1,m
                t = t-lower(j,i)*x(j)
            end do
            x(i) = t/lower(i,i)
        end do
        k = 0
        do i = 1,p
            if (i == excluded) cycle
            k = k+1
            beta(i) = x(k)
        end do
    end subroutine unpenalized_node
end module statsmodels_regularized_covariance
