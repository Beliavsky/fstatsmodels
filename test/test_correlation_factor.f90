! SPDX-License-Identifier: MIT
! Python/NumPy reference projection and statsmodels factor optimization tests.
program test_correlation_factor
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
    use statsmodels_correlation_tools, only : factored_psd_matrix, &
        factor_correlation_results, cov_nearest_factor_homog, corr_nearest_factor
    implicit none
    integer, parameter :: dp = real64
    real(dp), allocatable :: input(:,:), expected(:,:), fitted(:,:), rhs(:,:), sol(:,:)
    real(dp) :: err, worst, objective, bound, diag_err, norm_error, nan, logdet, expected_logdet
    integer :: u, n_cov, n_corr, ic, i, n, rank, rep, status, errors
    type(factored_psd_matrix) :: cov
    type(factor_correlation_results) :: corr

    errors = 0
    worst = 0.0_dp
    open(newunit=u, file='test/fixtures/correlation_factor_reference.txt', &
        status='old', action='read')
    read(u,*) n_cov,n_corr
    do ic = 1,n_cov
        read(u,*) n,rank
        allocate(input(n,n),expected(n,n))
        do i = 1,n
            read(u,*) input(i,:)
        end do
        do i = 1,n
            read(u,*) expected(i,:)
        end do
        read(u,*) expected_logdet
        cov = cov_nearest_factor_homog(input,rank)
        if (cov%status /= 0) then
            print *, 'Covariance status:',ic,n,rank,trim(cov%message)
            errors = errors+1
        else
            fitted = cov%to_matrix()
            err = maxval(abs(fitted-expected)/(1.0_dp+abs(expected)))
            worst = max(worst,err)
            if (err > 3.0e-9_dp) then
                print *, 'Covariance reference mismatch:',ic,n,rank,err
                errors = errors+1
            end if
            if (minval(cov%diag) < -1.0e-12_dp .or. &
                size(cov%root,1) /= n .or. size(cov%root,2) /= rank) errors = errors+1
            if (maxval(abs(fitted-transpose(fitted))) > 1.0e-10_dp) errors = errors+1
            if (minval(cov%diag) > 1.0e-8_dp) then
                ! Check the Woodbury inverse against a full dense product.
                allocate(rhs(n,2))
                do i = 1,n
                    rhs(i,1) = cos(real(i,dp))
                    rhs(i,2) = 0.5_dp+sin(real(i,dp))
                end do
                sol = cov%solve(rhs,status)
                if (status /= 0) then
                    print *, 'Solve status:',ic,n,rank
                    errors = errors+1
                else
                    err = maxval(abs(matmul(fitted,sol)-rhs))/(1.0_dp+maxval(abs(rhs)))
                    if (err > 1.0e-8_dp) then
                        print *, 'Woodbury solve mismatch:',ic,err
                        errors = errors+1
                    end if
                end if
                logdet = cov%logdet(status)
                if (status /= 0 .or. abs(logdet-expected_logdet) > 2.0e-8_dp*(1.0_dp+abs(expected_logdet))) then
                    print *, 'Log determinant failed:',ic,logdet,expected_logdet
                    errors = errors+1
                end if
                deallocate(rhs,sol)
            end if
            deallocate(fitted)
        end if
        deallocate(input,expected)
    end do
    do ic = 1,n_corr
        read(u,*) n,rank,rep,bound
        allocate(input(n,n))
        do i = 1,n
            read(u,*) input(i,:)
        end do
        corr = corr_nearest_factor(input,rank,ctol=1.0e-7_dp,maxiter=1500)
        if (corr%status == 1 .or. corr%corr%status /= 0) then
            print *, 'Correlation invalid:',ic,n,rank,rep,trim(corr%message)
            errors = errors+1
        else
            fitted = corr%corr%to_matrix()
            objective = sum((fitted-input)**2)
            err = abs(objective-corr%objective)/(1.0_dp+objective)
            if (err > 1.0e-10_dp) errors = errors+1
            if (minval(corr%corr%diag) < -1.0e-12_dp) errors = errors+1
            diag_err = 0.0_dp
            norm_error = 0.0_dp
            do i = 1,n
                diag_err = max(diag_err,abs(fitted(i,i)-1.0_dp))
                norm_error = max(norm_error,sum(corr%corr%root(i,:)**2))
            end do
            if (diag_err > 1.0e-9_dp .or. norm_error > 1.0_dp+1.0e-9_dp) then
                print *, 'Factor correlation invalid:',ic,diag_err,norm_error
                errors = errors+1
            end if
            if (rep == 0) then
                if (objective > 3.0e-5_dp) then
                    print *, 'Exact-factor reference mismatch:',ic,n,rank,objective, &
                        'iter=',corr%iterations,'status=',corr%status
                    errors = errors+1
                end if
            else
                ! A statsmodels 0.14.6 fit (where successful) or an
                ! independent zero-factor baseline gives an upper target.
                if (objective > bound*1.03_dp+2.0e-4_dp) then
                    print *, 'Correl factor objective worse:',ic,n,rank,rep,objective,bound, &
                        'iter=',corr%iterations,'status=',corr%status
                    errors = errors+1
                end if
            end if
            deallocate(fitted)
        end if
        deallocate(input)
    end do
    close(u)

    ! Input handling includes invalid symmetry, dimensions, rank, nonfinite
    ! values, and nonconvergent factor fits (without terminating the caller).
    cov = cov_nearest_factor_homog(reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp],[2,3]),1)
    if (cov%status == 0) errors=errors+1
    cov = cov_nearest_factor_homog(reshape([1.0_dp,2.0_dp,0.0_dp,1.0_dp],[2,2]),1)
    if (cov%status == 0) errors=errors+1
    cov = cov_nearest_factor_homog(reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2]),-1)
    if (cov%status == 0) errors=errors+1
    cov = cov_nearest_factor_homog(reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2]),3)
    if (cov%status == 0) errors=errors+1
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    cov = cov_nearest_factor_homog(reshape([nan,0.0_dp,0.0_dp,1.0_dp],[2,2]),1)
    if (cov%status == 0) errors=errors+1
    corr = corr_nearest_factor(reshape([1.0_dp,0.1_dp,0.1_dp,0.5_dp],[2,2]),1)
    if (corr%status == 0) errors=errors+1
    corr = corr_nearest_factor(reshape([1.0_dp,0.1_dp,0.1_dp,1.0_dp],[2,2]),1,ctol=0.0_dp)
    if (corr%status == 0) errors=errors+1
    corr = corr_nearest_factor(reshape([1.0_dp,0.1_dp,0.1_dp,1.0_dp],[2,2]),1,lam_min=-1.0_dp)
    if (corr%status == 0) errors=errors+1
    corr = corr_nearest_factor(reshape([1.0_dp,0.1_dp,0.1_dp,1.0_dp],[2,2]),1,maxiter=0)
    if (corr%status == 0) errors=errors+1
    corr = corr_nearest_factor(reshape([1.0_dp,0.1_dp,0.1_dp,1.0_dp],[2,2]),-2)
    if (corr%status == 0) errors=errors+1
    corr = corr_nearest_factor(reshape([1.0_dp,0.1_dp,0.1_dp,1.0_dp],[2,2]),1, &
        maxiter=1,ctol=1.0e-15_dp)
    if (corr%status /= 2 .or. .not. allocated(corr%corr%diag)) errors=errors+1
    corr = corr_nearest_factor(reshape([1.0_dp,0.1_dp,0.1_dp,1.0_dp],[2,2]),0)
    if (corr%status /= 0) errors=errors+1
    if (maxval(abs(corr%corr%to_matrix()-reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2]))) &
        > 1.0e-12_dp) errors=errors+1
    cov = cov_nearest_factor_homog(reshape([-1.0_dp,0.0_dp,0.0_dp,-2.0_dp],[2,2]),0)
    logdet = cov%logdet(status)
    if (status == 0) errors=errors+1

    print *, 'correlation_factor: cov reference cases=',n_cov,'corr reference cases=',n_corr
    print *, 'max covariance scaled error=',worst,'errors=',errors
    if (errors /= 0) error stop 'correlation_factor tests failed'
end program test_correlation_factor
