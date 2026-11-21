! SPDX-License-Identifier: MIT
program test_correlation_tools
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
    use statsmodels_correlation_tools, only : corr_clipped, corr_nearest, &
        cov_nearest, corr_thresholded, correlation_dense, cov_ridge_regularize, &
        correlation_repair_results, thresholded_correlation_results
    implicit none
    integer, parameter :: dp = real64
    integer :: u, matrix_cases, sparse_cases, ic, mode, n, nt, i, failures, passed
    real(dp) :: threshold, err, worst, tol, nan
    real(dp), allocatable :: input(:,:), expected(:,:), data(:,:), observed(:,:)
    type(correlation_repair_results) :: r
    type(thresholded_correlation_results) :: sparse

    passed = 0
    failures = 0
    worst = 0.0_dp
    open(newunit=u,file='test/fixtures/correlation_tools_reference.txt',&
        status='old',action='read')
    read(u,*) matrix_cases,sparse_cases
    do ic = 1,matrix_cases
        read(u,*) mode,n,threshold
        allocate(input(n,n),expected(n,n))
        do i = 1,n
            read(u,*) input(i,:)
        end do
        do i = 1,n
            read(u,*) expected(i,:)
        end do
        select case(mode)
        case(1)
            r = corr_clipped(input,threshold)
        case(2)
            r = corr_nearest(input,threshold)
        case(3)
            r = cov_nearest(input,'clipped',threshold)
        case(4)
            r = cov_nearest(input,'nearest',threshold)
        case(5)
            r = cov_ridge_regularize(input,threshold)
        case default
            error stop 'Invalid fixture mode'
        end select
        if (r%status /= 0 .and. .not. (r%status == 2 .and. (mode == 2 .or. mode == 4))) then
            print *, 'Matrix case failed:',ic,'mode=',mode,'reason=',trim(r%message)
            failures = failures+1
        else
            err = maxval(abs(r%matrix-expected)/(1.0_dp+abs(expected)))
            worst = max(worst,err)
            tol = 3.0e-8_dp
            if (mode == 1 .or. mode == 3 .or. mode == 5) tol = 5.0e-10_dp
            if (err > tol) then
                print *, 'Matrix mismatch: case=',ic,'mode=',mode,'n=',n,'error=',err
                failures = failures+1
            else if (mode == 5 .and. r%min_eigenvalue < threshold-2.0e-8_dp) then
                print *, 'Ridge floor failed:',ic,r%min_eigenvalue,threshold
                failures = failures+1
            else if (mode == 1 .or. mode == 2) then
                if (maxval(abs([(r%matrix(i,i)-1.0_dp,i=1,n)])) > 1.0e-8_dp .or. &
                    r%min_eigenvalue < -2.0e-8_dp) then
                    print *, 'Invalid final correlation:',ic,r%min_eigenvalue
                    failures = failures+1
                else
                    passed = passed+1
                end if
            else
                passed = passed+1
            end if
        end if
        deallocate(input,expected)
    end do
    do ic = 1,sparse_cases
        read(u,*) n,nt,threshold
        allocate(data(n,nt),expected(n,n))
        do i = 1,n
            read(u,*) data(i,:)
        end do
        do i = 1,n
            read(u,*) expected(i,:)
        end do
        if (threshold < 0.0_dp) then
            sparse = corr_thresholded(data)
        else
            sparse = corr_thresholded(data,threshold)
        end if
        if (sparse%status /= 0) then
            print *, 'Sparse case failed:',ic,trim(sparse%message)
            failures = failures+1
        else
            observed = correlation_dense(sparse)
            err = maxval(abs(observed-expected)/(1.0_dp+abs(expected)))
            worst = max(worst,err)
            if (err > 5.0e-11_dp) then
                print *, 'Sparse matrix mismatch:',ic,'n=',n,'obs=',nt,'error=',err
                failures = failures+1
            else if (sparse%nnz /= count(abs(expected) > 0.0_dp .or. abs(threshold) < epsilon(1.0_dp))) then
                print *, 'Sparse matrix nonzero count mismatch:',ic
                failures = failures+1
            else
                passed = passed+1
            end if
            deallocate(observed)
        end if
        deallocate(data,expected)
    end do
    close(u)

    ! Error inputs must return a status rather than abort the application.
    r = corr_clipped(reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp],[2,3]))
    if (r%status == 0) failures = failures+1
    r = corr_nearest(reshape([1.0_dp,0.5_dp,0.2_dp,1.0_dp],[2,2]))
    if (r%status == 0) failures = failures+1
    r = corr_clipped(reshape([1.0_dp,0.0_dp,0.0_dp,2.0_dp],[2,2]))
    if (r%status == 0) failures = failures+1
    r = corr_clipped(reshape([1.0_dp,0.5_dp,0.5_dp,1.0_dp],[2,2]),-0.1_dp)
    if (r%status == 0) failures = failures+1
    r = corr_nearest(reshape([1.0_dp,0.5_dp,0.5_dp,1.0_dp],[2,2]),n_fact=0)
    if (r%status == 0) failures = failures+1
    r = cov_nearest(reshape([-1.0_dp,0.0_dp,0.0_dp,2.0_dp],[2,2]))
    if (r%status == 0) failures = failures+1
    r = cov_nearest(reshape([1.0_dp,0.0_dp,0.0_dp,2.0_dp],[2,2]),'unknown')
    if (r%status == 0) failures = failures+1
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    r = cov_ridge_regularize(reshape([1.0_dp,nan,nan,1.0_dp],[2,2]))
    if (r%status == 0) failures = failures+1
    sparse = corr_thresholded(reshape([1.0_dp,2.0_dp,3.0_dp],[3,1]))
    if (sparse%status == 0) failures = failures+1
    sparse = corr_thresholded(reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[2,2]),-1.0_dp)
    if (sparse%status == 0) failures = failures+1
    sparse = corr_thresholded(reshape([1.0_dp,nan,3.0_dp,4.0_dp],[2,2]))
    if (sparse%status == 0) failures = failures+1
    ! Prove that a positive-definite covariance stays unchanged at zero ridge.
    r = cov_ridge_regularize(reshape([2.0_dp,0.5_dp,0.5_dp,3.0_dp],[2,2]))
    if (r%status /= 0) then
        failures = failures+1
    else if (abs(r%ridge_added) > epsilon(1.0_dp)) then
        failures = failures+1
    end if

    print *, 'correlation_tools: reference cases=',passed,'/',matrix_cases+sparse_cases
    print *, 'max scaled error=',worst,'errors=',failures
    if (failures /= 0 .or. passed /= matrix_cases+sparse_cases) error stop 'correlation_tools tests failed'
end program test_correlation_tools
