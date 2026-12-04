! SPDX-License-Identifier: MIT
! Numerical translation of statsmodels.stats.multicollinearity (development series).
! See THIRD_PARTY_NOTICES.md for provenance and CONTINUATION_0.359.0.md for differences.
module statsmodels_multicollinearity
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter, public :: multicol_success = 0, multicol_invalid = 1, multicol_numerical = 2
    public :: vif, vif_ridge, collinear_index
contains
    function vif(data, is_moment, has_constant, status) result(res)
        !! One variance inflation factor per column. Constant columns skipped as NaN.
        real(dp), intent(in) :: data(:,:)
        logical, intent(in), optional :: is_moment
        character(len=*), intent(in), optional :: has_constant
        integer, intent(out), optional :: status
        real(dp) :: res(size(data,2))
        real(dp), allocatable :: eigen(:), vec(:,:), values(:)
        integer, allocatable :: keep(:)
        integer :: info

        res = ieee_value(0.0_dp, ieee_quiet_nan)
        call decompose_data(data, is_moment, has_constant, eigen, vec, keep, info)
        if (present(status)) status = info
        if (info /= multicol_success) return
        values = inverse_diag(eigen, vec)
        res(keep) = values
    end function vif

    function vif_ridge(data, pen_factors, is_moment, has_constant, status) result(res)
        !! Rows are nonnegative standardized ridge penalties; columns are variables.
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: pen_factors(:)
        logical, intent(in), optional :: is_moment
        character(len=*), intent(in), optional :: has_constant
        integer, intent(out), optional :: status
        real(dp) :: res(size(pen_factors),size(data,2))
        real(dp), allocatable :: eigen(:), vec(:,:), vec2(:,:), values(:), factors(:)
        real(dp) :: penalty, cutoff, denom, term
        integer, allocatable :: keep(:)
        integer :: info, i, j, k

        res = ieee_value(0.0_dp, ieee_quiet_nan)
        if (present(status)) status = multicol_invalid
        if (.not. all(ieee_is_finite(pen_factors))) return
        if (any(pen_factors < 0.0_dp)) return
        call decompose_data(data, is_moment, has_constant, eigen, vec, keep, info)
        if (present(status)) status = info
        if (info /= multicol_success) return
        k = size(keep)
        if (k == 0) return
        vec2 = vec**2
        values = inverse_diag(eigen, vec)
        cutoff = maxval(eigen)*real(k,dp)*epsilon(1.0_dp)
        allocate(factors(k))
        do i = 1, size(pen_factors)
            penalty = pen_factors(i)
            if (penalty == 0.0_dp) then
                res(i,keep) = values
            else
                factors = 0.0_dp
                do j = 1,k
                    ! Treat the numerical null space as exactly zero even for tiny penalties.
                    if (eigen(j) <= cutoff) cycle
                    denom = max(eigen(j),penalty)
                    term = (sqrt(eigen(j))/denom)/(eigen(j)/denom+penalty/denom)
                    factors(j) = term*term
                end do
                res(i,keep) = matmul(vec2,factors)
            end if
        end do
    end function vif_ridge

    subroutine collinear_index(data, idx_collinear, idx_keep, tol, status)
        !! Sequential, uncentered column-space test with reorthogonalization.
        !! Returned indices are 1-based and in original column order.
        real(dp), intent(in) :: data(:,:)
        integer, allocatable, intent(out) :: idx_collinear(:)
        integer, allocatable, intent(out) :: idx_keep(:)
        real(dp), intent(in), optional :: tol
        integer, intent(out), optional :: status
        real(dp), allocatable :: basis(:,:), resid(:), coeff(:)
        logical, allocatable :: redundant(:)
        real(dp) :: threshold, mag, original_norm, remainder_norm
        integer :: n, k, j, r, pass

        allocate(idx_collinear(0),idx_keep(0))
        if (present(status)) status = multicol_invalid
        n = size(data,1)
        k = size(data,2)
        if (n == 0) return
        if (.not. all(ieee_is_finite(data))) return
        threshold = real(max(n,k),dp)*epsilon(1.0_dp)
        if (present(tol)) then
            if (.not. ieee_is_finite(tol)) return
            if (tol < 0.0_dp) return
            threshold = tol
        end if
        allocate(basis(n,min(n,k)),resid(n),coeff(min(n,k)),redundant(k))
        redundant = .false.
        r = 0
        do j = 1,k
            mag = maxval(abs(data(:,j)))
            if (mag == 0.0_dp .or. r == n) then
                redundant(j) = .true.
                cycle
            end if
            resid = data(:,j)/mag
            original_norm = norm2(resid)
            do pass = 1,2
                if (r == 0) exit
                coeff(:r) = matmul(transpose(basis(:,:r)),resid)
                resid = resid - matmul(basis(:,:r),coeff(:r))
            end do
            remainder_norm = norm2(resid)
            if (remainder_norm/original_norm <= threshold) then
                redundant(j) = .true.
            else
                r = r+1
                basis(:,r) = resid/remainder_norm
            end if
        end do
        idx_collinear = pack([(j,j=1,k)],redundant)
        idx_keep = pack([(j,j=1,k)],.not. redundant)
        if (present(status)) status = multicol_success
    end subroutine collinear_index

    subroutine decompose_data(data, is_moment, has_constant, eigen, vec, keep, info)
        real(dp), intent(in) :: data(:,:)
        logical, intent(in), optional :: is_moment
        character(len=*), intent(in), optional :: has_constant
        real(dp), allocatable, intent(out) :: eigen(:)
        real(dp), allocatable, intent(out) :: vec(:,:)
        integer, allocatable, intent(out) :: keep(:)
        integer, intent(out) :: info
        real(dp), allocatable :: corr(:,:), z(:,:), sd(:), tmp(:)
        logical, allocatable :: constant(:)
        logical :: moment, skip, ok
        real(dp) :: mag, di, dj, lo, hi, a, b, ratio
        integer :: n, k, i, j, m, c

        info = multicol_invalid
        n = size(data,1)
        k = size(data,2)
        if (n == 0 .or. k == 0) return
        if (.not. all(ieee_is_finite(data))) return
        moment = .false.
        if (present(is_moment)) moment = is_moment
        skip = .false.
        if (present(has_constant)) then
            select case (trim(has_constant))
            case ('skip')
                skip = .true.
            case ('raise')
                skip = .false.
            case default
                return
            end select
        end if
        allocate(constant(k))
        if (moment) then
            if (n /= k) return
            mag = maxval(abs(data))
            if (mag > 0.0_dp) then
                do j = 1,k
                    do i = 1,j-1
                        if (abs(data(i,j)/mag-data(j,i)/mag) > 1.0e-8_dp) return
                    end do
                end do
            end if
            do j = 1,k
                if (data(j,j) < 0.0_dp) return
                constant(j) = data(j,j) == 0.0_dp
                ! A PSD matrix with zero marginal variance has a zero row/column.
                if (constant(j)) then
                    if (any(data(j,:) /= 0.0_dp) .or. any(data(:,j) /= 0.0_dp)) return
                end if
            end do
        else
            do j = 1,k
                constant(j) = maxval(data(:,j)) == minval(data(:,j))
            end do
        end if
        if (any(constant) .and. .not. skip) return
        keep = pack([(j,j=1,k)],.not. constant)
        m = size(keep)
        allocate(eigen(m),vec(m,m),corr(m,m))
        if (m == 0) then
            info = multicol_success
            return
        end if
        if (moment) then
            allocate(sd(m))
            do j = 1,m
                sd(j) = sqrt(data(keep(j),keep(j)))
            end do
            do j = 1,m
                corr(j,j) = 1.0_dp
                do i = 1,j-1
                    di = sd(i)
                    dj = sd(j)
                    hi = max(di,dj)
                    lo = min(di,dj)
                    ! Divide by the larger scale first; reject impossible correlations
                    ! before the second division, including when scales are very unequal.
                    a = data(keep(i),keep(j))
                    b = data(keep(j),keep(i))
                    if (hi < 1.0_dp) then
                        if (abs(a) > huge(1.0_dp)*hi .or. abs(b) > huge(1.0_dp)*hi) return
                    end if
                    a = a/hi
                    b = b/hi
                    if (abs(a) > (1.0_dp+sqrt(epsilon(1.0_dp)))*lo .or. &
                        abs(b) > (1.0_dp+sqrt(epsilon(1.0_dp)))*lo) return
                    corr(i,j) = 0.5_dp*(a/lo+b/lo)
                    corr(j,i) = corr(i,j)
                end do
            end do
        else
            allocate(z(n,m),tmp(n))
            do j = 1,m
                c = keep(j)
                mag = maxval(abs(data(:,c)))
                ! Subtract a reference first to retain variation in high-offset data.
                ! Scale before subtraction if opposite extreme signs might overflow.
                if (mag <= huge(1.0_dp)/2.0_dp .or. minval(data(:,c)) >= 0.0_dp .or. &
                    maxval(data(:,c)) <= 0.0_dp) then
                    tmp = data(:,c)-data(1,c)
                    mag = maxval(abs(tmp))
                    tmp = tmp/mag
                else
                    tmp = data(:,c)/mag
                    tmp = tmp-tmp(1)
                end if
                tmp = tmp-sum(tmp)/real(n,dp)
                ratio = norm2(tmp)
                if (ratio <= 0.0_dp) then
                    info = multicol_numerical
                    return
                end if
                z(:,j) = tmp/ratio
            end do
            corr = matmul(transpose(z),z)
            ! Normalize by the actual Gram diagonal, rather than replacing it
            ! directly; this preserves exact duplicates in long data sets.
            allocate(sd(m))
            do j = 1,m
                sd(j) = sqrt(corr(j,j))
            end do
            do j = 1,m
                do i = 1,j-1
                    corr(i,j) = corr(i,j)/(sd(i)*sd(j))
                    corr(j,i) = corr(i,j)
                end do
                corr(j,j) = 1.0_dp
            end do
        end if
        call corr_eigen(corr,eigen,vec,ok)
        if (.not. ok) then
            info = multicol_numerical
            return
        end if
        if (minval(eigen) < -sqrt(epsilon(1.0_dp))) return
        info = multicol_success
    end subroutine decompose_data

    function inverse_diag(eigen, vec) result(res)
        real(dp), intent(in) :: eigen(:)
        real(dp), intent(in) :: vec(:,:)
        real(dp) :: res(size(eigen))
        logical :: singular(size(eigen))
        real(dp) :: cutoff, largest, gap, spill, threshold
        integer :: k, j

        k = size(eigen)
        res = 1.0_dp
        if (k <= 1) return
        largest = maxval(eigen)
        cutoff = largest*real(k,dp)*epsilon(1.0_dp)
        singular = eigen <= cutoff
        res = 0.0_dp
        do j = 1,k
            if (.not. singular(j)) res = res+vec(:,j)**2/eigen(j)
        end do
        if (any(singular)) then
            gap = minval(eigen,mask=.not. singular)
            spill = maxval(abs(eigen),mask=singular)
            threshold = (10.0_dp*epsilon(1.0_dp)*largest/gap)**2+spill/gap
            do j = 1,k
                if (sum(vec(j,:)**2,mask=singular) > threshold) &
                    res(j) = ieee_value(0.0_dp,ieee_positive_inf)
            end do
        end if
        res = max(res,1.0_dp)
    end function inverse_diag

    subroutine corr_eigen(corr, eigen, vec, ok)
        !! Cyclic Jacobi sweeps; O(k**3) per sweep, no external LAPACK.
        !! Eigenvalues need not be sorted for the diagonal formulas.
        real(dp), intent(in) :: corr(:,:)
        real(dp), intent(out) :: eigen(:)
        real(dp), intent(out) :: vec(:,:)
        logical, intent(out) :: ok
        real(dp), allocatable :: a(:,:)
        real(dp) :: delta, apq, t, c, s, x, y, threshold
        integer :: n, i, j, k, sweep
        logical :: rotated

        n = size(eigen)
        a = corr
        vec = 0.0_dp
        do i = 1,n
            vec(i,i) = 1.0_dp
        end do
        threshold = 0.25_dp*epsilon(1.0_dp)
        ok = .false.
        do sweep = 1,100
            rotated = .false.
            do j = 2,n
                do i = 1,j-1
                    apq = a(i,j)
                    if (abs(apq) <= threshold) cycle
                    rotated = .true.
                    delta = (a(j,j)-a(i,i))/(2.0_dp*apq)
                    t = sign(1.0_dp,delta)/(abs(delta)+sqrt(1.0_dp+delta*delta))
                    c = 1.0_dp/sqrt(1.0_dp+t*t)
                    s = t*c
                    a(i,i) = a(i,i)-t*apq
                    a(j,j) = a(j,j)+t*apq
                    a(i,j) = 0.0_dp
                    a(j,i) = 0.0_dp
                    do k = 1,n
                        if (k /= i .and. k /= j) then
                            x = a(k,i)
                            y = a(k,j)
                            a(k,i) = c*x-s*y
                            a(k,j) = s*x+c*y
                            a(i,k) = a(k,i)
                            a(j,k) = a(k,j)
                        end if
                        x = vec(k,i)
                        y = vec(k,j)
                        vec(k,i) = c*x-s*y
                        vec(k,j) = s*x+c*y
                    end do
                end do
            end do
            if (.not. rotated) then
                ok = .true.
                exit
            end if
        end do
        do i = 1,n
            eigen(i) = a(i,i)
        end do
    end subroutine corr_eigen
end module statsmodels_multicollinearity
