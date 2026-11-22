! SPDX-License-Identifier: MIT
! Delete-block jackknife for scalar and vector-valued time-series statistics.
! Independently implements the published statsmodels 0.15 block-jackknife
! conventions. No Python source code has been copied.
module statsmodels_block_jackknife
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private

    integer, parameter :: dp = real64
    public :: block_jackknife, block_jackknife_scalar, block_jackknife_vector
    public :: block_jackknife_results, block_jackknife_vector_results
    public :: block_scalar_statistic, block_vector_statistic

    abstract interface
        function block_scalar_statistic(x) result(theta)
            import :: dp
            real(dp), intent(in) :: x(:)   !! Series with one contiguous block omitted
            real(dp) :: theta              !! Scalar statistic on the supplied series
        end function block_scalar_statistic

        function block_vector_statistic(x) result(theta)
            import :: dp
            real(dp), intent(in) :: x(:)   !! Series with one contiguous block omitted
            real(dp), allocatable :: theta(:) !! Vector statistic (constant length)
        end function block_vector_statistic
    end interface

    type :: block_jackknife_results
        !! Scalar delete-block jackknife fit. Status zero means success.
        real(dp) :: theta_jack = 0.0_dp    !! Bias-corrected jackknife estimate
        real(dp) :: se = 0.0_dp            !! Jackknife standard error
        real(dp) :: theta_full = 0.0_dp    !! Statistic on all observations
        real(dp) :: bias = 0.0_dp          !! theta_jack - theta_full
        integer :: nobs = 0               !! Original number of observations
        integer :: n_blocks = 0           !! Number of omitted blocks
        integer :: status = 1             !! 0 success; 1 input; 2 callback
        character(len=160) :: message = 'Not fitted'
        integer, allocatable :: block_sizes(:)  !! Contiguous block lengths
    end type block_jackknife_results

    type :: block_jackknife_vector_results
        !! Vector-valued delete-block jackknife fit. Status zero means success.
        real(dp), allocatable :: theta_jack(:) !! Bias-corrected estimate for each component
        real(dp), allocatable :: se(:)         !! Jackknife standard error for each component
        real(dp), allocatable :: theta_full(:) !! Full-sample statistic
        real(dp), allocatable :: bias(:)       !! theta_jack - theta_full
        integer :: nobs = 0                   !! Original number of observations
        integer :: n_blocks = 0               !! Number of omitted blocks
        integer :: status = 1                 !! 0 success; 1 input; 2 callback; 3 shape
        character(len=160) :: message = 'Not fitted'
        integer, allocatable :: block_sizes(:) !! Contiguous block lengths
    end type block_jackknife_vector_results

    interface block_jackknife
        module procedure block_jackknife_scalar
        module procedure block_jackknife_vector
    end interface block_jackknife

contains

    subroutine check_jackknife_input(x, n_blocks, blocks, status, message)
        !! Validate and assign the first n mod B blocks one extra observation.
        real(dp), intent(in) :: x(:)            !! Full sample, length n
        integer, intent(in), optional :: n_blocks !! Number of deletion blocks, default n
        integer, allocatable, intent(out) :: blocks(:) !! Block lengths, sum n
        integer, intent(out) :: status           !! Zero on success
        character(len=*), intent(out) :: message !! Diagnostic message
        integer :: n, b
        n = size(x)
        b = n
        if (present(n_blocks)) then
            if (n_blocks /= -1) b = n_blocks
        end if
        status = 1
        message = 'At least two observations are required'
        if (n < 2) return
        message = 'n_blocks must be greater than one'
        if (b <= 1) return
        message = 'n_blocks cannot exceed the number of observations'
        if (b > n) return
        message = 'Data must contain only finite observations'
        if (.not. all(ieee_is_finite(x))) return
        allocate(blocks(b))
        blocks = n/b
        blocks(:mod(n,b)) = blocks(:mod(n,b)) + 1
        status = 0
        message = 'OK'
    end subroutine check_jackknife_input

    function block_jackknife_scalar(x, statistic, n_blocks) result(fit)
        !! Delete-block jackknife; scalar statistic callback statistic(x) -> real(dp).
        real(dp), intent(in) :: x(:)        !! Full 1-D series, at least two observations
        procedure(block_scalar_statistic) :: statistic !! Pure or impure scalar callback; must not change x
        integer, intent(in), optional :: n_blocks !! Number of blocks, default n (delete one)
        type(block_jackknife_results) :: fit
        real(dp), allocatable :: buffer(:), pseudovalues(:)
        real(dp) :: theta_delete, center
        integer :: n, b, j, left, right, nr, code

        call check_jackknife_input(x, n_blocks, fit%block_sizes, code, fit%message)
        fit%nobs = size(x)
        if (code /= 0) return
        n = size(x)
        b = size(fit%block_sizes)
        fit%n_blocks = b
        fit%theta_full = statistic(x)
        fit%message = 'Full-sample statistic is not finite'
        if (.not. ieee_is_finite(fit%theta_full)) then
            fit%status = 2
            return
        end if
        allocate(pseudovalues(b), buffer(n-minval(fit%block_sizes)))
        left = 1
        do j = 1, b
            right = left + fit%block_sizes(j) - 1
            nr = n - fit%block_sizes(j)
            if (left > 1) buffer(1:left-1) = x(1:left-1)
            if (right < n) buffer(left:nr) = x(right+1:n)
            theta_delete = statistic(buffer(1:nr))
            fit%message = 'Delete-block statistic is not finite'
            if (.not. ieee_is_finite(theta_delete)) then
                fit%status = 2
                return
            end if
            pseudovalues(j) = real(b,dp)*fit%theta_full - real(b-1,dp)*theta_delete
            left = right + 1
        end do
        center = sum(pseudovalues)/real(b,dp)
        fit%message = 'Jackknife estimate or variance overflowed'
        if (.not. ieee_is_finite(center)) then
            fit%status = 2
            return
        end if
        fit%theta_jack = center
        fit%se = sqrt(sum((pseudovalues-center)**2) / (real(b,dp)*real(b-1,dp)))
        if (.not. ieee_is_finite(fit%se)) then
            fit%status = 2
            return
        end if
        fit%bias = fit%theta_jack - fit%theta_full
        fit%status = 0
        fit%message = 'OK'
    end function block_jackknife_scalar

    function block_jackknife_vector(x, statistic, n_blocks) result(fit)
        !! Delete-block jackknife; allocatable rank-one statistic callback.
        real(dp), intent(in) :: x(:)        !! Full 1-D series, at least two observations
        procedure(block_vector_statistic) :: statistic !! Returns allocatable real(dp) vector
        integer, intent(in), optional :: n_blocks !! Number of blocks, default n (delete one)
        type(block_jackknife_vector_results) :: fit
        real(dp), allocatable :: buffer(:), theta_delete(:), pseudovalues(:,:), center(:)
        integer :: n, b, k, j, left, right, nr, code

        call check_jackknife_input(x, n_blocks, fit%block_sizes, code, fit%message)
        fit%nobs = size(x)
        if (code /= 0) return
        n = size(x)
        b = size(fit%block_sizes)
        fit%n_blocks = b
        fit%theta_full = statistic(x)
        fit%message = 'Full-sample callback returned an empty vector'
        if (.not. allocated(fit%theta_full)) then
            fit%status = 2
            return
        end if
        k = size(fit%theta_full)
        if (k < 1) then
            fit%status = 2
            return
        end if
        fit%message = 'Full-sample statistic has nonfinite components'
        if (.not. all(ieee_is_finite(fit%theta_full))) then
            fit%status = 2
            return
        end if
        allocate(pseudovalues(k,b), buffer(n-minval(fit%block_sizes)))
        left = 1
        do j = 1, b
            right = left + fit%block_sizes(j) - 1
            nr = n - fit%block_sizes(j)
            if (left > 1) buffer(1:left-1) = x(1:left-1)
            if (right < n) buffer(left:nr) = x(right+1:n)
            theta_delete = statistic(buffer(1:nr))
            fit%message = 'Delete-block callback returned an unallocated vector'
            if (.not. allocated(theta_delete)) then
                fit%status = 2
                return
            end if
            fit%message = 'Delete-block callback changed the vector length'
            if (size(theta_delete) /= k) then
                fit%status = 3
                return
            end if
            fit%message = 'Delete-block statistic has nonfinite components'
            if (.not. all(ieee_is_finite(theta_delete))) then
                fit%status = 2
                return
            end if
            pseudovalues(:,j) = real(b,dp)*fit%theta_full - real(b-1,dp)*theta_delete
            left = right + 1
        end do
        center = sum(pseudovalues,dim=2)/real(b,dp)
        fit%message = 'Jackknife estimate or variance overflowed'
        if (.not. all(ieee_is_finite(center))) then
            fit%status = 2
            return
        end if
        fit%theta_jack = center
        fit%se = sqrt(sum((pseudovalues-spread(center,2,b))**2,dim=2) / (real(b,dp)*real(b-1,dp)))
        if (.not. all(ieee_is_finite(fit%se))) then
            fit%status = 2
            return
        end if
        fit%bias = fit%theta_jack - fit%theta_full
        fit%status = 0
        fit%message = 'OK'
    end function block_jackknife_vector

end module statsmodels_block_jackknife
