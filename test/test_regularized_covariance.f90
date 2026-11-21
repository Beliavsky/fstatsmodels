! SPDX-License-Identifier: MIT
! Regression comparisons with statsmodels 0.14.6 + weighted NumPy oracle.
program test_regularized_covariance
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_regularized_covariance, only : regularized_inv_covariance, &
        regularized_inv_covariance_fit, regularized_inverse_covariance_results
    implicit none
    integer, parameter :: dp = real64
    type(regularized_inverse_covariance_results) :: fit, fit2
    real(dp), allocatable :: x(:,:), alpha(:), expected(:,:), gamma(:,:), weights(:), gram(:,:)
    real(dp) :: err, worst, difference, nan
    integer :: u, nc, ic, n, p, mode, i, errors, reference_cases, vector_cases, corrected_cases

    errors = 0
    worst = 0.0_dp
    reference_cases = 0
    vector_cases = 0
    corrected_cases = 0
    open(newunit=u,file='test/fixtures/regularized_covariance_reference.txt', &
        status='old',action='read')
    read(u,*) nc
    do ic = 1,nc
        read(u,*) n,p,mode
        allocate(x(n,p),alpha(p),expected(p,p),gamma(p,p),weights(p))
        read(u,*) alpha
        do i = 1,n
            read(u,*) x(i,:)
        end do
        do i = 1,p
            read(u,*) expected(i,:)
        end do
        do i = 1,p
            read(u,*) gamma(i,:)
        end do
        read(u,*) weights
        if (mode /= 1) then
            fit = regularized_inv_covariance_fit(x,alpha(1),maxiter=6000,tol=1.0e-12_dp)
            if (mode == 0) reference_cases = reference_cases+1
            if (mode == 2) corrected_cases = corrected_cases+1
        else
            fit = regularized_inv_covariance(x,alpha,maxiter=6000,tol=1.0e-12_dp)
            vector_cases = vector_cases+1
        end if
        if (fit%status /= 0) then
            print *, 'Fit error at case',ic,n,p,mode,trim(fit%message),fit%max_kkt_residual
            errors = errors+1
        else
            if (.not. all(fit%converged) .or. any(fit%iterations < 1)) errors = errors+1
            if (size(fit%approx_inv_cov,1) /= p .or. size(fit%nodewise_coeff,2) /= p) errors = errors+1
            err = maxval(abs(fit%approx_inv_cov-expected)/(1.0_dp+abs(expected)))
            err = max(err,maxval(abs(fit%nodewise_coeff-gamma)/(1.0_dp+abs(gamma))))
            err = max(err,maxval(abs(fit%nodewise_weight-weights)/(1.0_dp+abs(weights))))
            worst = max(worst,err)
            if (err > 4.0e-6_dp) then
                print *, 'Reference disagreement:',ic,n,p,mode,err
                errors = errors+1
            end if
            if (any(fit%nodewise_weight <= 0.0_dp) .or. any(fit%nodewise_penalty < 0.0_dp)) errors = errors+1
            do i = 1,p
                difference = fit%nodewise_weight(i)**2 - &
                    (fit%nodewise_rmse(i)**2+fit%nodewise_penalty(i))
                if (abs(difference) > 1.0e-10_dp*(1.0_dp+fit%nodewise_weight(i)**2)) errors = errors+1
                if (abs(fit%nodewise_coeff(i,i)) > tiny(1.0_dp)) errors = errors+1
                if (abs(fit%approx_inv_cov(i,i) - 1.0_dp/fit%nodewise_weight(i)**2) > 1.0e-10_dp) errors = errors+1
            end do
            if (.not. any(alpha > 0.0_dp)) then
                gram = matmul(transpose(x),x)/real(n,dp)
                if (n >= p .and. p > 1) then
                    if (maxval(abs(matmul(fit%approx_inv_cov,gram)-identity(p))) > 1.0e-7_dp) errors = errors+1
                end if
                deallocate(gram)
            end if
        end if
        deallocate(x,alpha,expected,gamma,weights)
    end do
    close(u)

    ! Public generic and independent status/shape checks.
    allocate(x(12,3))
    do i = 1,12
        x(i,1) = cos(real(i,dp))
        x(i,2) = sin(real(i,dp))
        x(i,3) = x(i,1)*0.6_dp+x(i,2)*0.8_dp
    end do
    fit = regularized_inv_covariance_fit(x,0.02_dp)
    if (fit%status /= 0) then
        print *, 'Penalized rank-deficient example should be usable',trim(fit%message)
        errors = errors+1
    end if
    fit2 = regularized_inv_covariance_fit(x,0.0_dp)
    if (fit2%status /= 3) errors = errors+1
    fit2 = regularized_inv_covariance_fit(x,-0.1_dp)
    if (fit2%status /= 1) errors = errors+1
    fit2 = regularized_inv_covariance_fit(x,[0.02_dp,0.1_dp])
    if (fit2%status /= 1) errors = errors+1
    fit2 = regularized_inv_covariance_fit(x,0.1_dp,maxiter=0)
    if (fit2%status /= 1) errors = errors+1
    fit2 = regularized_inv_covariance_fit(x,0.1_dp,tol=-1.0_dp)
    if (fit2%status /= 1) errors = errors+1
    fit2 = regularized_inv_covariance_fit(x,0.0_dp,maxiter=1)
    if (fit2%status /= 3) errors = errors+1
    fit2 = regularized_inv_covariance_fit(x,0.003_dp,maxiter=1,tol=1.0e-16_dp)
    if (fit2%status /= 2 .or. any(fit2%converged)) errors = errors+1
    x(:,1) = 0.0_dp
    fit2 = regularized_inv_covariance_fit(x,0.1_dp)
    if (fit2%status /= 3) errors = errors+1
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    x(:,1) = nan
    fit2 = regularized_inv_covariance_fit(x,0.1_dp)
    if (fit2%status /= 1) errors = errors+1
    deallocate(x)
    allocate(x(2,0))
    fit2 = regularized_inv_covariance_fit(x)
    if (fit2%status /= 1) errors = errors+1
    deallocate(x)
    allocate(x(1,3))
    fit2 = regularized_inv_covariance_fit(x)
    if (fit2%status /= 1) errors = errors+1
    deallocate(x)

    if (errors /= 0) then
        print *, 'FAILED',errors,'assertions; worst scaled error:',worst
        error stop 1
    end if
    print *, 'Regularized inverse covariance:',reference_cases,'statsmodels cases,', &
        corrected_cases,'corrected scalar cases,', &
        vector_cases,'vector-penalty cases passed; worst scaled error:',worst

contains
    function identity(n) result(a)
        integer, intent(in) :: n  !! size of identity matrix
        real(dp) :: a(n,n)
        integer :: j
        a = 0.0_dp
        do j = 1,n
            a(j,j) = 1.0_dp
        end do
    end function identity
end program test_regularized_covariance
