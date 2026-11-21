! SPDX-License-Identifier: MIT
program test_innovations
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : innovations_algo, innovations_algo_values, innovations_filter, innovations_results
    implicit none
    integer, parameter :: dp = real64
    real(dp), parameter :: tolerance = 2.0e-11_dp
    real(dp), allocatable :: acov(:), data(:), sigma_expected(:), theta_expected(:,:)
    real(dp), allocatable :: filtered_expected(:), filtered(:), theta(:,:), sigma2(:)
    type(innovations_results) :: res
    integer :: nc, n, q, na, ic, j, i, st, unit, ios, passed, checks, filtercases
    real(dp) :: rtol, d, maxdiff, nan
    character(len=1024) :: path, extra

    path='test/fixtures/innovations_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,path)
    extra='test/fixtures/innovations_filter_reference.dat'
    if (command_argument_count()>=2) call get_command_argument(2,extra)
    if (len_trim(path) == 0 .or. len_trim(extra) == 0) error stop 'Expected two fixture paths'
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Cannot open innovations fixture'
    read(unit,*) nc
    checks=0
    passed=0
    maxdiff=0.0_dp
    do ic = 1, nc
        read(unit,*) na,n,q,rtol
        allocate(acov(na),data(n),sigma_expected(n),theta_expected(n,q),filtered_expected(n))
        read(unit,*) acov
        read(unit,*) data
        read(unit,*) sigma_expected
        do i=1,n
            if (q > 0) read(unit,*) theta_expected(i,:)
        end do
        read(unit,*) filtered_expected
        res=innovations_algo(acov,nobs=n,rtol=rtol)
        if (res%status /= 0) then
            print *, 'Error case',ic,trim(res%message)
            error stop 'Innovations algorithm returned error'
        end if
        if (res%nobs /= n .or. res%q /= q) error stop 'Incorrect metadata'
        if (any(shape(res%theta) /= [n,q]) .or. size(res%sigma2) /= n) error stop 'Incorrect shapes'
        checks=checks+2
        do i=1,n
            call compare(res%sigma2(i),sigma_expected(i),ic)
            do j=1,q
                call compare(res%theta(i,j),theta_expected(i,j),ic)
            end do
        end do
        filtered=innovations_filter(data,res%theta,status=st)
        if (st /= 0) error stop 'Innovations filtering returned error'
        do i=1,n
            call compare(filtered(i),filtered_expected(i),ic)
        end do
        if (mod(ic,7) == 0) then
            call innovations_algo_values(acov,theta,sigma2,nobs=n,rtol=rtol,status=st)
            if (st /= 0) error stop 'Array-output innovations algorithm failed'
            do i=1,n
                call compare(sigma2(i),sigma_expected(i),ic)
                do j=1,q
                    call compare(theta(i,j),theta_expected(i,j),ic)
                end do
            end do
        end if
        if (n == na .and. rtol == 0.0_dp) then
            res=innovations_algo(acov)
            if (res%status /= 0) error stop 'Default innovations algorithm failed'
            checks=checks+1
            call compare(res%sigma2(n),sigma_expected(n),ic)
        end if
        deallocate(acov,data,sigma_expected,theta_expected,filtered_expected)
        if (allocated(filtered)) deallocate(filtered)
        if (allocated(theta)) deallocate(theta)
        if (allocated(sigma2)) deallocate(sigma2)
        passed=passed+1
    end do
    close(unit)

    open(newunit=unit,file=trim(extra),status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Cannot open independent filter fixture'
    read(unit,*) filtercases
    do ic = 1, filtercases
        read(unit,*) n,q
        allocate(data(n),theta(n,q),filtered_expected(n))
        read(unit,*) data
        do i=1,n
            if (q > 0) read(unit,*) theta(i,:)
        end do
        read(unit,*) filtered_expected
        filtered=innovations_filter(data,theta,status=st)
        if (st /= 0) error stop 'Independent filter failed'
        do i=1,n
            call compare(filtered(i),filtered_expected(i),ic)
        end do
        deallocate(data,theta,filtered_expected,filtered)
    end do
    close(unit)

    res=innovations_algo([real(dp)::])
    if (res%status == 0) error stop 'Empty autocovariance should fail'
    res=innovations_algo([0.0_dp,0.0_dp])
    if (res%status == 0) error stop 'Zero covariance should fail'
    res=innovations_algo([-1.0_dp,0.0_dp])
    if (res%status == 0) error stop 'Negative covariance should fail'
    res=innovations_algo([1.0_dp,1.2_dp],nobs=5)
    if (res%status == 0) error stop 'Nonpositive covariance matrix should fail'
    res=innovations_algo([1.0_dp,0.1_dp],nobs=0)
    if (res%status == 0) error stop 'Zero nobs should fail'
    res=innovations_algo([1.0_dp,0.1_dp],rtol=-1.0_dp)
    if (res%status == 0) error stop 'Negative rtol should fail'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    res=innovations_algo([1.0_dp,nan])
    if (res%status == 0) error stop 'Nonfinite covariance should fail'
    filtered=innovations_filter([1.0_dp,2.0_dp],reshape([0.1_dp],[1,1]),status=st)
    if (st == 0 .or. any(ieee_is_finite(filtered))) error stop 'Wrong theta shape should fail'
    filtered=innovations_filter([1.0_dp,nan],reshape([0.1_dp,0.2_dp],[2,1]),status=st)
    if (st == 0 .or. any(ieee_is_finite(filtered))) error stop 'Nonfinite series should fail'
    checks=checks+9
    print '(a,i0,a,i0,a,i0)', 'Innovations: ',passed,' reference algorithms, ',filtercases, &
        ' independent filters, ',checks,' checks passed'
    print '(a,es14.6)', 'Maximum scaled discrepancy: ',maxdiff

contains

    subroutine compare(actual,expected,icase)
        real(dp), intent(in) :: actual             !! computed Fortran value
        real(dp), intent(in) :: expected           !! reference value
        integer, intent(in) :: icase              !! reference case number
        d=abs(actual-expected)/(1.0_dp+abs(expected))
        if (.not.ieee_is_finite(d)) error stop 'Nonfinite comparison'
        if (d > maxdiff) maxdiff=d
        checks=checks+1
        if (d > tolerance) then
            print *, 'Case',icase,' actual',actual,' expected',expected,'scaled error',d
            error stop 'Innovations numerical mismatch'
        end if
    end subroutine compare

end program test_innovations
