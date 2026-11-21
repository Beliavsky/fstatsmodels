! SPDX-License-Identifier: MIT
program test_denton
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
    use statsmodels_denton, only : dentonm, denton_results, denton_results_matrix
    implicit none
    integer, parameter :: dp = real64
    integer :: unit, nc, ic, n, m, k, ns, i, j, failures, passed
    real(dp) :: err, worst, benchmark_error, nan
    real(dp), allocatable :: indicator(:,:), benchmark(:,:), expected(:,:)
    real(dp), allocatable :: large_indicator(:), large_benchmark(:)
    type(denton_results) :: r
    type(denton_results_matrix) :: rm
    character(len=5) :: frequency

    failures = 0
    passed = 0
    worst = 0.0_dp
    open(newunit=unit,file='test/fixtures/denton_reference.txt',status='old',action='read')
    read(unit,*) nc
    do ic=1,nc
        read(unit,*) n,m,k,ns
        allocate(indicator(n,ns),benchmark(m,ns),expected(n,ns))
        do i=1,n
            read(unit,*) indicator(i,:)
        end do
        do i=1,m
            read(unit,*) benchmark(i,:)
        end do
        do i=1,n
            read(unit,*) expected(i,:)
        end do
        frequency = 'other'
        if (k == 4) frequency = 'aq'
        if (k == 3) frequency = 'qm'
        if (frequency == 'other') then
            rm = dentonm(indicator,benchmark,frequency,k)
        else
            rm = dentonm(indicator,benchmark,frequency)
        end if
        if (rm%status/=0) then
            print *, 'Denton matrix failed',ic,trim(rm%message)
            failures = failures+1
        else
            err = maxval(abs(rm%adjusted-expected)/(1.0_dp+abs(expected)))
            worst = max(worst,err)
            benchmark_error = 0.0_dp
            do j=1,ns
                do i=1,m
                    benchmark_error = max(benchmark_error, &
                        abs(sum(rm%adjusted((i-1)*k+1:i*k,j))-benchmark(i,j))/ &
                        (1.0_dp+abs(benchmark(i,j))))
                end do
            end do
            if (err > 2.0e-9_dp .or. benchmark_error > 2.0e-12_dp) then
                print *, 'Denton matrix mismatch',ic,'k=',k,'n=',n,'err=',err, &
                    'sum error=',benchmark_error
                failures = failures+1
            else
                passed = passed+1
            end if
        end if
        if (ns == 1) then
            if (frequency == 'other') then
                r = dentonm(indicator(:,1),benchmark(:,1),frequency,k)
            else
                r = dentonm(indicator(:,1),benchmark(:,1),frequency)
            end if
            if (r%status /= 0) then
                print *, 'Denton series failed',ic,trim(r%message)
                failures = failures+1
            else if (maxval(abs(r%adjusted-expected(:,1))/ &
                    (1.0_dp+abs(expected(:,1)))) > 2.0e-9_dp) then
                print *, 'Denton series mismatch',ic
                failures = failures+1
            end if
        end if
        deallocate(indicator,benchmark,expected)
    end do
    close(unit)

    ! Validate the one-observation case (Python statsmodels 0.14.6 raises
    ! IndexError here from squeezing a scalar, but the constraint is unambiguous).
    r = dentonm([2.0_dp],[7.5_dp],freq='other',k=1)
    if (r%status /= 0) then
        failures = failures+1
    else if (abs(r%adjusted(1)-7.5_dp)>1.0e-14_dp) then
        failures = failures+1
    end if
    ! Input error cases.
    r = dentonm([1.0_dp,2.0_dp,3.0_dp],[4.0_dp],freq='aq')
    if (r%status == 0) failures = failures+1
    r = dentonm([1.0_dp,2.0_dp,3.0_dp],[4.0_dp],freq='other')
    if (r%status == 0) failures = failures+1
    r = dentonm([1.0_dp,0.0_dp,2.0_dp],[4.0_dp],freq='qm')
    if (r%status == 0) failures = failures+1
    r = dentonm([1.0_dp,2.0_dp,3.0_dp],[4.0_dp],freq='bogus')
    if (r%status == 0) failures = failures+1
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    r = dentonm([1.0_dp,nan,3.0_dp],[4.0_dp],freq='qm')
    if (r%status == 0) failures = failures+1
    rm = dentonm(reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[2,2]), &
        reshape([3.0_dp],[1,1]),freq='other',k=2)
    if (rm%status == 0) failures = failures+1

    ! Long-series test demonstrates scalable banded solution, not dense KKT.
    allocate(large_indicator(4004),large_benchmark(1000))
    do i=1,4004
        large_indicator(i) = 5.0_dp+0.5_dp*sin(real(i,dp)*0.031_dp)
    end do
    do i=1,1000
        large_benchmark(i) = sum(large_indicator(4*i-3:4*i))*(1.1_dp+0.12_dp*sin(real(i,dp)*0.023_dp))
    end do
    r = dentonm(large_indicator,large_benchmark,'aq')
    if (r%status /= 0) then
        print *, 'Long-series Denton failed: ',trim(r%message)
        failures = failures+1
    else
        do i=1,1000
            if (abs(sum(r%adjusted(4*i-3:4*i))-large_benchmark(i)) > 1.0e-10_dp) failures = failures+1
        end do
        if (abs(r%adjusted(4004)/large_indicator(4004)- &
                r%adjusted(4000)/large_indicator(4000)) > 1.0e-12_dp) failures = failures+1
    end if

    print '(a,i0,a,es12.4,a,i0)', 'Denton cases passed: ',passed, &
        ', maximum scaled deviation: ',worst,', failures: ',failures
    if (passed /= nc .or. failures /= 0) error stop 'Denton verification failed'
end program test_denton
