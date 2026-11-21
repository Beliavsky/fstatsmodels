! SPDX-License-Identifier: MIT
program test_block_jackknife
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_block_jackknife, only : block_jackknife, block_jackknife_scalar, &
        block_jackknife_vector, block_jackknife_results, block_jackknife_vector_results
    implicit none
    integer, parameter :: dp = real64
    real(dp), parameter :: tolerance = 3.0e-12_dp
    real(dp), allocatable :: x(:)
    real(dp) :: theta(3), stderr(3), full(3), error_scale, max_error
    integer :: u, ios, ncases, icase, kind, n, nb, count_checks, b
    character(len=512) :: fixture
    type(block_jackknife_results) :: scalar_fit
    type(block_jackknife_vector_results) :: vector_fit

    fixture = 'test/fixtures/block_jackknife_reference.dat'
    if (command_argument_count() > 0) call get_command_argument(1,fixture)
    open(newunit=u, file=trim(fixture), action='read', status='old', iostat=ios)
    if (ios /= 0) error stop 'Cannot open block-jackknife reference fixture'
    read(u,*) ncases
    count_checks = 0
    max_error = 0.0_dp
    do icase = 1, ncases
        read(u,*) kind,n,nb
        allocate(x(n))
        read(u,*) x
        if (kind == 4) then
            read(u,*) theta,stderr,full
            if (nb == -1) then
                vector_fit = block_jackknife(x, vector_stat)
                b = n
            else
                vector_fit = block_jackknife_vector(x, vector_stat, nb)
                b = nb
            end if
            if (vector_fit%status /= 0) then
                print *, 'Vector case ',icase,': ',trim(vector_fit%message)
                error stop 'Vector jackknife failed'
            end if
            if (vector_fit%n_blocks /= b) error stop 'Incorrect vector block count'
            if (sum(vector_fit%block_sizes) /= n) error stop 'Incorrect vector block sizes'
            error_scale = maxval(abs(vector_fit%theta_jack-theta)/(1.0_dp+abs(theta)))
            error_scale = max(error_scale,maxval(abs(vector_fit%se-stderr)/(1.0_dp+abs(stderr))))
            error_scale = max(error_scale,maxval(abs(vector_fit%theta_full-full)/(1.0_dp+abs(full))))
            count_checks = count_checks + 9
        else
            read(u,*) theta(1),stderr(1),full(1)
            if (nb == -1) then
                select case(kind)
                case(1)
                    scalar_fit = block_jackknife(x, mean_stat)
                case(2)
                    scalar_fit = block_jackknife(x, var_stat)
                case(3)
                    scalar_fit = block_jackknife(x, lag_stat)
                end select
                b = n
            else
                select case(kind)
                case(1)
                    scalar_fit = block_jackknife_scalar(x, mean_stat, nb)
                case(2)
                    scalar_fit = block_jackknife_scalar(x, var_stat, nb)
                case(3)
                    scalar_fit = block_jackknife_scalar(x, lag_stat, nb)
                end select
                b = nb
            end if
            if (scalar_fit%status /= 0) then
                print *, 'Scalar case ',icase,': ',trim(scalar_fit%message)
                error stop 'Scalar jackknife failed'
            end if
            if (scalar_fit%n_blocks /= b) error stop 'Incorrect scalar block count'
            if (sum(scalar_fit%block_sizes) /= n) error stop 'Incorrect scalar block sizes'
            error_scale = abs(scalar_fit%theta_jack-theta(1))/(1.0_dp+abs(theta(1)))
            error_scale = max(error_scale,abs(scalar_fit%se-stderr(1))/(1.0_dp+abs(stderr(1))))
            error_scale = max(error_scale,abs(scalar_fit%theta_full-full(1))/(1.0_dp+abs(full(1))))
            count_checks = count_checks + 3
        end if
        if (error_scale > tolerance) then
            print *, 'Case ',icase,' kind=',kind,' max scaled error=',error_scale
            error stop 'Block-jackknife reference mismatch'
        end if
        max_error = max(max_error,error_scale)
        deallocate(x)
    end do
    close(u)

    ! Validate uneven deletion blocks and input/error behavior.
    scalar_fit = block_jackknife([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp],mean_stat,2)
    if (any(scalar_fit%block_sizes /= [3,2])) error stop 'Uneven block partition mismatch'
    scalar_fit = block_jackknife([1.0_dp],mean_stat)
    if (scalar_fit%status /= 1) error stop 'n=1 must fail'
    scalar_fit = block_jackknife([1.0_dp,2.0_dp],mean_stat,1)
    if (scalar_fit%status /= 1) error stop 'n_blocks=1 must fail'
    scalar_fit = block_jackknife([1.0_dp,2.0_dp],mean_stat,3)
    if (scalar_fit%status /= 1) error stop 'n_blocks>n must fail'
    scalar_fit = block_jackknife([ieee_value(0.0_dp,ieee_quiet_nan),2.0_dp],mean_stat)
    if (scalar_fit%status /= 1) error stop 'Nonfinite input must fail'
    scalar_fit = block_jackknife([1.0_dp,2.0_dp,3.0_dp],nan_stat)
    if (scalar_fit%status /= 2) error stop 'Nonfinite scalar callback must fail'
    vector_fit = block_jackknife([1.0_dp,2.0_dp,3.0_dp,4.0_dp],variable_stat,2)
    if (vector_fit%status /= 3) error stop 'Varying vector result size must fail'

    print '(a,i0,a,i0,a,es12.4)', 'Block jackknife passed ',ncases, &
        ' reference datasets, ',count_checks,' numerical comparisons; max scaled error ',max_error
contains

    function mean_stat(y) result(v)
        real(dp), intent(in) :: y(:)       !! Observations
        real(dp) :: v                     !! Sample mean
        v = sum(y)/real(size(y),dp)
    end function mean_stat

    function var_stat(y) result(v)
        real(dp), intent(in) :: y(:)       !! Observations
        real(dp) :: v                     !! Sample variance (ddof 0)
        real(dp) :: m
        m = mean_stat(y)
        v = sum((y-m)**2)/real(size(y),dp)
    end function var_stat

    function lag_stat(y) result(v)
        real(dp), intent(in) :: y(:)       !! Observations
        real(dp) :: v                     !! Lag-one autocovariance (denominator n)
        real(dp) :: m
        integer :: n
        n = size(y)
        m = mean_stat(y)
        v = dot_product(y(2:n)-m,y(1:n-1)-m)/real(n,dp)
    end function lag_stat

    function vector_stat(y) result(v)
        real(dp), intent(in) :: y(:)       !! Observations
        real(dp), allocatable :: v(:)     !! Mean, mean-square, lag-one autocovariance
        allocate(v(3))
        v(1) = mean_stat(y)
        v(2) = dot_product(y,y)/real(size(y),dp)
        v(3) = lag_stat(y)
    end function vector_stat

    function nan_stat(y) result(v)
        real(dp), intent(in) :: y(:)       !! Observations (ignored)
        real(dp) :: v                     !! Deliberately invalid output
        v = ieee_value(0.0_dp,ieee_quiet_nan)
    end function nan_stat

    function variable_stat(y) result(v)
        real(dp), intent(in) :: y(:)       !! Observations
        real(dp), allocatable :: v(:)     !! Deliberately variable-length output
        allocate(v(size(y)))
        v = y
    end function variable_stat
end program test_block_jackknife
