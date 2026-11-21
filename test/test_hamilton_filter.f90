! SPDX-License-Identifier: MIT
program test_hamilton_filter
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_filters, only : filter_results, filter_results_2d, hamilton_filter
    implicit none
    integer, parameter :: dp = real64
    real(dp), allocatable :: x(:,:), t_expected(:,:), c_expected(:,:)
    real(dp), allocatable :: empty(:,:)
    real(dp) :: maxdiff, delta, scale, nan
    integer :: unit, io, numcases, c, n, nc, h, p, m, j, k, comparisons
    character(len=1024) :: path
    type(filter_results) :: fit1, bad
    type(filter_results_2d) :: fit2

    path = 'test/fixtures/hamilton_filter_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1, path)
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=io)
    if (io /= 0) error stop 'Hamilton fixture not found'
    read(unit,*) numcases
    maxdiff = 0.0_dp
    comparisons = 0
    do c = 1, numcases
        read(unit,*) n, nc, h, p
        m = n-h-p+1
        allocate(x(n,nc),t_expected(m,nc),c_expected(m,nc))
        do j = 1, nc
            read(unit,*) x(:,j)
        end do
        do j = 1, nc
            read(unit,*) t_expected(:,j)
        end do
        do j = 1, nc
            read(unit,*) c_expected(:,j)
        end do
        fit2 = hamilton_filter(x,h=h,p=p)
        if (fit2%status /= 0) then
            print *, 'Hamilton 2D failed case ',c,trim(fit2%message)
            error stop 'Unexpected Hamilton error'
        end if
        if (fit2%first_index /= h+p .or. fit2%last_index /= n) error stop 'Hamilton 2D alignment'
        if (any(shape(fit2%cycle) /= [n,nc])) error stop 'Hamilton 2D cycle shape'
        if (any(shape(fit2%trend) /= [n,nc])) error stop 'Hamilton 2D trend shape'
        if (.not. all(ieee_is_nan(fit2%cycle(1:h+p-1,:)))) error stop 'Hamilton 2D cycle padding'
        if (.not. all(ieee_is_nan(fit2%trend(1:h+p-1,:)))) error stop 'Hamilton 2D trend padding'
        do j = 1, nc
            fit1 = hamilton_filter(x(:,j),h=h,p=p)
            if (fit1%status /= 0) error stop 'Hamilton 1D failed'
            if (fit1%first_index /= h+p .or. fit1%last_index /= n) error stop 'Hamilton 1D alignment'
            if (.not. all(ieee_is_nan(fit1%cycle(1:h+p-1)))) error stop 'Hamilton 1D cycle padding'
            if (.not. all(ieee_is_nan(fit1%trend(1:h+p-1)))) error stop 'Hamilton 1D trend padding'
            do k = 1, m
                scale = max(1.0_dp,abs(t_expected(k,j)))
                delta = abs(fit1%trend(k+h+p-1)-t_expected(k,j))/scale
                if (delta > 1.0e-9_dp) then
                    print *, 'Case ',c,' trend obs ',k,' delta ',delta
                    error stop 'Hamilton trend mismatch'
                end if
                maxdiff = max(maxdiff,delta)
                comparisons = comparisons+1
                scale = max(1.0_dp,abs(c_expected(k,j)))
                delta = abs(fit1%cycle(k+h+p-1)-c_expected(k,j))/scale
                if (delta > 1.0e-9_dp) then
                    print *, 'Case ',c,' cycle obs ',k,' delta ',delta
                    error stop 'Hamilton cycle mismatch'
                end if
                maxdiff = max(maxdiff,delta)
                comparisons = comparisons+1
            end do
            delta = maxval(abs(fit1%trend(h+p:n)-fit2%trend(h+p:n,j)))
            if (delta > 1.0e-11_dp) error stop 'Hamilton 1D/2D trend disagreement'
            delta = maxval(abs(fit1%cycle(h+p:n)-fit2%cycle(h+p:n,j)))
            if (delta > 1.0e-11_dp) error stop 'Hamilton 1D/2D cycle disagreement'
            delta = maxval(abs(x(h+p:n,j)-fit1%trend(h+p:n)-fit1%cycle(h+p:n)))
            if (delta > 1.0e-11_dp) error stop 'Hamilton cycle/trend does not reconstruct data'
        end do
        deallocate(x,t_expected,c_expected)
    end do
    close(unit)
    nan = ieee_value(0.0_dp, ieee_quiet_nan)
    bad = hamilton_filter([1.0_dp,2.0_dp,3.0_dp])
    if (bad%status == 0) error stop 'Hamilton accepted too-short series'
    bad = hamilton_filter([(real(k,dp),k=1,20)],h=0,p=2)
    if (bad%status == 0) error stop 'Hamilton accepted h=0'
    bad = hamilton_filter([(real(k,dp),k=1,20)],h=2,p=0)
    if (bad%status == 0) error stop 'Hamilton accepted p=0'
    bad = hamilton_filter([1.0_dp,nan,2.0_dp,3.0_dp,4.0_dp],h=1,p=1)
    if (bad%status == 0) error stop 'Hamilton accepted NaN'
    allocate(empty(20,0))
    fit2 = hamilton_filter(empty,h=1,p=1)
    if (fit2%status == 0) error stop 'Hamilton accepted zero variables'
    ! Rank-deficient constant data must not cause a numerical failure.
    bad = hamilton_filter([(5.0_dp,k=1,28)],h=3,p=4)
    if (bad%status /= 0) error stop 'Hamilton rejected constant input'
    if (maxval(abs(bad%cycle(7:))) > 1.0e-11_dp) error stop 'Hamilton constant-series cycle nonzero'
    print '(a,i0,a,i0,a,es11.3)', 'Hamilton tests passed: ',numcases, &
          ' reference datasets, ',comparisons,' comparisons, maximum scaled error ',maxdiff
end program test_hamilton_filter
