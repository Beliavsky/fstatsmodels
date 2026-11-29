! SPDX-License-Identifier: MIT
! Independent implementation of statsmodels.sandbox.distributions.quantize.
module statsmodels_quantize
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter, public :: quantize_success = 0, quantize_invalid = 1, &
        quantize_invalid_probability = 2, quantize_budget = 3
    integer, parameter :: default_max_points = 1000000
    public :: probability_grid_axis, probability_grid_results, prob_mv_grid, prob_quantize_cdf, prob_bv_rectangle
    public :: quantize_cdf_callback, quantize_bivariate_cdf_callback, quantize_rectangle_callback

    abstract interface
        function quantize_cdf_callback(x) result(p)
            import dp
            real(dp), intent(in) :: x(:)
            real(dp) :: p
        end function quantize_cdf_callback
        function quantize_bivariate_cdf_callback(x,y) result(p)
            import dp
            real(dp), intent(in) :: x
            real(dp), intent(in) :: y
            real(dp) :: p
        end function quantize_bivariate_cdf_callback
        function quantize_rectangle_callback(lower,upper) result(p)
            import dp
            real(dp), intent(in) :: lower(:)
            real(dp), intent(in) :: upper(:)
            real(dp) :: p
        end function quantize_rectangle_callback
    end interface

    type :: probability_grid_axis
        real(dp), allocatable :: edges(:)
    end type probability_grid_axis

    type :: probability_grid_results
        real(dp), allocatable :: probabilities(:), roundoff(:)
        integer, allocatable :: shape(:), strides(:)
        integer :: status = quantize_invalid, evaluations = 0, clipped_cells = 0, cancellation_cells = 0
        real(dp) :: total = 0.0_dp, raw_total = 0.0_dp, minimum_raw = 0.0_dp
        real(dp) :: max_roundoff = 0.0_dp
        logical :: used_rectangle = .false.
        character(len=120) :: message = 'Not computed'
    contains
        procedure :: at => grid_at
    end type probability_grid_results
contains
    pure real(dp) function grid_at(self,index) result(p)
        class(probability_grid_results), intent(in) :: self
        integer, intent(in) :: index(:)
        integer :: i
        p = ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status /= quantize_success) return
        if (.not. allocated(self%shape)) return
        if (size(index) /= size(self%shape)) return
        if (any(index < 1) .or. any(index > self%shape)) return
        i = 1+sum((index-1)*self%strides)
        p = self%probabilities(i)
    end function grid_at

    ! Fortran column-major layout: dimension 1 varies fastest.
    ! One cached CDF evaluation per vertex, followed by successive differences.
    function prob_mv_grid(bins,cdf,rectangle,max_points,negative_tol) result(out)
        type(probability_grid_axis), intent(in) :: bins(:)
        procedure(quantize_cdf_callback), optional :: cdf
        procedure(quantize_rectangle_callback), optional :: rectangle
        integer, intent(in), optional :: max_points
        real(dp), intent(in), optional :: negative_tol
        type(probability_grid_results) :: out
        out = grid_impl(bins,cdf,rectangle,max_points,negative_tol)
    end function prob_mv_grid

    function grid_impl(bins,cdf,rectangle,max_points,negative_tol,biv_cdf) result(out)
        type(probability_grid_axis), intent(in) :: bins(:)
        procedure(quantize_cdf_callback), optional :: cdf
        procedure(quantize_rectangle_callback), optional :: rectangle
        procedure(quantize_bivariate_cdf_callback), optional :: biv_cdf
        integer, intent(in), optional :: max_points
        real(dp), intent(in), optional :: negative_tol
        type(probability_grid_results) :: out
        real(dp), allocatable :: work(:), magnitude(:), lo(:), hi(:)
        integer, allocatable :: extents(:)
        integer :: d, k, j, i, n, nc, cap, ne, stride, block, b, q, old, dest, cur, alloc_status
        real(dp) :: tol, p, err, raw_comp, comp, errsum, raw, adjusted, v, t
        logical :: use_cdf
        d = size(bins)
        use_cdf = present(cdf) .or. present(biv_cdf)
        cap = default_max_points
        if (present(max_points)) cap = min(max_points,huge(cap)-1)
        tol = 0.0_dp
        if (present(negative_tol)) tol = negative_tol
        if (d < 1 .or. cap < 1 .or. .not. ieee_is_finite(tol)) return
        if (tol < 0.0_dp .or. tol >= 1.0_dp) return
        if ((use_cdf .eqv. present(rectangle)) .or. (present(cdf) .and. present(biv_cdf))) then
            out%message = 'Supply exactly one CDF or rectangle callback'
            return
        end if
        if (present(biv_cdf) .and. d /= 2) return
        out%used_rectangle = present(rectangle)
        allocate(out%shape(d),out%strides(d),extents(d),lo(d),hi(d),stat=alloc_status)
        if (alloc_status /= 0) then
            out%status = quantize_budget
            out%message = 'Allocation failed'
            return
        end if
        n = 1
        nc = 1
        do k=1,d
            if (.not. allocated(bins(k)%edges)) then
                out%message = 'Missing axis edges'
                return
            end if
            ne = size(bins(k)%edges)
            if (ne < 2) then
                out%message = 'Each axis requires at least two edges'
                return
            end if
            if (any(ieee_is_nan(bins(k)%edges))) then
                out%message = 'NaN edge'
                return
            end if
            if (any(bins(k)%edges(2:ne) <= bins(k)%edges(1:ne-1))) then
                out%message = 'Edges must be strictly increasing'
                return
            end if
            out%shape(k) = ne-1
            out%strides(k) = nc
            extents(k) = ne
            if (nc > cap/(ne-1)) then
                out%status = quantize_budget
                out%message = 'Cell count exceeds max_points'
                return
            end if
            nc = nc*(ne-1)
            if (use_cdf) then
                if (n > cap/ne) then
                    out%status = quantize_budget
                    out%message = 'CDF vertex count exceeds max_points'
                    return
                end if
                n = n*ne
            end if
        end do
        if (present(rectangle)) n = nc
        allocate(work(n),magnitude(n),stat=alloc_status)
        if (alloc_status /= 0) then
            out%status = quantize_budget
            out%message = 'Allocation failed'
            return
        end if
        ! Enumerate each vertex or cell without an explicit coordinate matrix.
        do i=1,n
            q = i-1
            do k=1,d
                ne = extents(k)
                if (present(rectangle)) ne = out%shape(k)
                j = mod(q,ne)+1
                q = q/ne
                lo(k) = bins(k)%edges(j)
                if (present(rectangle)) hi(k) = bins(k)%edges(j+1)
            end do
            if (present(cdf)) then
                p = cdf(lo)
            else if (present(biv_cdf)) then
                p = biv_cdf(lo(1),lo(2))
            else
                p = rectangle(lo,hi)
            end if
            out%evaluations = i
            if (.not. ieee_is_finite(p)) then
                out%status = quantize_invalid_probability
                out%message = 'Nonfinite callback probability'
                return
            end if
            if (use_cdf) then
                if (p < 0.0_dp .or. p > 1.0_dp) then
                    out%status = quantize_invalid_probability
                    out%message = 'CDF value outside [0,1]'
                    return
                end if
            end if
            work(i) = p
            magnitude(i) = abs(p)
        end do
        if (use_cdf) then
            ! Compact in-place after differencing one axis. Destination indices
            ! never exceed the first source index; both source reads precede write.
            cur = n
            stride = 1
            do k=1,d
                ne = extents(k)
                block = stride*ne
                do b=0,cur/block-1
                    do j=0,ne-2
                        do i=1,stride
                            old = b*block+j*stride+i
                            dest = b*(block-stride)+j*stride+i
                            work(dest) = work(old+stride)-work(old)
                            magnitude(dest) = magnitude(old+stride)+magnitude(old)
                        end do
                    end do
                end do
                cur = (cur/ne)*(ne-1)
                stride = stride*(ne-1)
            end do
        end if
        allocate(out%probabilities(nc),out%roundoff(nc),stat=alloc_status)
        if (alloc_status /= 0) then
            out%status = quantize_budget
            out%message = 'Allocation failed'
            return
        end if
        out%probabilities = work(:nc)
        out%roundoff = 0.0_dp
        out%minimum_raw = minval(work(:nc))
        raw_comp = 0.0_dp
        comp = 0.0_dp
        errsum = 0.0_dp
        do i=1,nc
            raw = work(i)
            err = 0.0_dp
            ! Conservative arithmetic-scale indicator, NOT a bound on CDF errors.
            if (use_cdf) err = (2.0_dp*real(d,dp)+8.0_dp)*epsilon(1.0_dp)*magnitude(i)
            out%roundoff(i) = err
            out%max_roundoff = max(out%max_roundoff,err)
            if (err > 0.0_dp .and. abs(raw) <= err) out%cancellation_cells = out%cancellation_cells+1
            adjusted = raw
            if (raw < -max(tol,err) .or. raw > 1.0_dp+max(tol,err)) then
                out%status = quantize_invalid_probability
                out%message = 'Cell probability outside admissible range'
                deallocate(out%probabilities,out%roundoff)
                return
            end if
            if (raw < 0.0_dp .or. raw > 1.0_dp) then
                out%clipped_cells = out%clipped_cells+1
                adjusted = max(0.0_dp,min(1.0_dp,raw))
            end if
            out%probabilities(i) = adjusted
            v = raw-raw_comp
            t = out%raw_total+v
            raw_comp = (t-out%raw_total)-v
            out%raw_total = t
            v = adjusted-comp
            t = out%total+v
            comp = (t-out%total)-v
            out%total = t
            errsum = errsum+err
        end do
        if (max(out%total,out%raw_total) > 1.0_dp+errsum+tol+8.0_dp*epsilon(1.0_dp)) then
            out%status = quantize_invalid_probability
            out%message = 'Total probability exceeds one'
            deallocate(out%probabilities,out%roundoff)
            return
        end if
        out%status = quantize_success
        out%message = 'OK'
    end function grid_impl

    function prob_quantize_cdf(binsx,binsy,cdf,diagnostics,max_points,negative_tol) result(p)
        real(dp), intent(in) :: binsx(:)
        real(dp), intent(in) :: binsy(:)
        procedure(quantize_bivariate_cdf_callback) :: cdf
        type(probability_grid_results), intent(out), optional :: diagnostics
        integer, intent(in), optional :: max_points
        real(dp), intent(in), optional :: negative_tol
        real(dp), allocatable :: p(:,:)
        type(probability_grid_axis) :: axes(2)
        type(probability_grid_results) :: grid
        axes(1)%edges = binsx
        axes(2)%edges = binsy
        grid = grid_impl(axes,biv_cdf=cdf,max_points=max_points,negative_tol=negative_tol)
        if (grid%status == quantize_success) then
            p = reshape(grid%probabilities,[grid%shape(1),grid%shape(2)])
        else
            allocate(p(0,0))
        end if
        if (present(diagnostics)) diagnostics = grid
    end function prob_quantize_cdf

    function prob_bv_rectangle(lower,upper,cdf,negative_tol) result(p)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        procedure(quantize_bivariate_cdf_callback) :: cdf
        real(dp), intent(in), optional :: negative_tol
        real(dp) :: p
        real(dp), allocatable :: cells(:,:)
        p = ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(negative_tol)) then
            if (.not. ieee_is_finite(negative_tol)) return
            if (negative_tol < 0.0_dp .or. negative_tol >= 1.0_dp) return
        end if
        if (size(lower) /= 2 .or. size(upper) /= 2) return
        if (any(ieee_is_nan(lower)) .or. any(ieee_is_nan(upper))) return
        if (any(lower > upper)) return
        if (any(lower == upper)) then
            p = 0.0_dp
            return
        end if
        cells = prob_quantize_cdf([lower(1),upper(1)],[lower(2),upper(2)],cdf,negative_tol=negative_tol)
        if (size(cells) == 1) p = cells(1,1)
    end function prob_bv_rectangle
end module statsmodels_quantize
