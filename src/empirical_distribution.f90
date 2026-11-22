! SPDX-License-Identifier: MIT
! Empirical distributions and stepwise interpolation, following
! statsmodels.distributions.empirical_distribution (statsmodels 0.14.6).
module statsmodels_empirical_distribution
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_negative_inf, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64

    public :: step_function_results, monotone_inverse_results
    public :: step_function, stepfunction, ecdf, ecdf_discrete, ecdfdiscrete
    public :: monotone_fn_inverter, monotone_inverse_grid

    ! The first knot is an initial-value sentinel at -Infinity, as in Python.
    ! Status is zero when a constructor succeeded.
    type :: step_function_results
        real(dp), allocatable :: x(:)  !! sorted knots including the -Infinity sentinel
        real(dp), allocatable :: y(:)  !! corresponding step heights including the initial value
        character(len=5) :: side = 'left' !! 'left' means value at a knot is its left limit
        integer :: status = 1           !! zero on success
        character(len=160) :: message = 'Not initialized'
    contains
        procedure :: value => step_value
        procedure :: values => step_values
        procedure :: matrix => step_matrix
        generic :: evaluate => value, values, matrix
    end type step_function_results

    ! y is the increasing grid of function values; x is the inverse image.
    ! Out-of-range evaluations return quiet NaN instead of a Python exception.
    type :: monotone_inverse_results
        real(dp), allocatable :: x(:)  !! x values ordered by increasing f(x)
        real(dp), allocatable :: y(:)  !! increasing function values
        integer :: status = 1           !! zero on success
        character(len=160) :: message = 'Not initialized'
    contains
        procedure :: value => inverse_value
        procedure :: values => inverse_values
        generic :: evaluate => value, values
    end type monotone_inverse_results

    abstract interface
        function scalar_real_function(x) result(value)
            import :: dp
            real(dp), intent(in) :: x  !! point at which the function is evaluated
            real(dp) :: value
        end function scalar_real_function
    end interface

    interface stepfunction
        module procedure step_function
    end interface stepfunction
    interface ecdfdiscrete
        module procedure ecdf_discrete
    end interface ecdfdiscrete

contains

    function step_function(x, y, ival, sorted, side) result(res)
        real(dp), intent(in) :: x(:)  !! step locations, not necessarily sorted
        real(dp), intent(in) :: y(:)  !! corresponding step heights
        real(dp), intent(in), optional :: ival !! value below the smallest location; default 0
        logical, intent(in), optional :: sorted !! true if x already sorted; default false
        character(len=*), intent(in), optional :: side !! 'left' (default) or 'right'
        type(step_function_results) :: res
        real(dp), allocatable :: sx(:), sy(:)
        real(dp) :: initial
        integer :: n
        logical :: already_sorted

        res%message = 'Step locations and heights must have equal nonzero size'
        n = size(x)
        if (n==0 .or. size(y)/=n) return
        res%message = 'Step locations and heights must be finite'
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) return
        initial = 0.0_dp
        if (present(ival)) initial=ival
        if (.not.ieee_is_finite(initial)) return
        res%side='left'
        if (present(side)) then
            select case(trim(lowercase(side)))
            case('left','right')
                res%side=trim(lowercase(side))
            case default
                res%message = 'side must be left or right'
                return
            end select
        end if
        already_sorted=.false.
        if (present(sorted)) already_sorted=sorted
        allocate(sx(n),sy(n))
        sx=x
        sy=y
        if (already_sorted) then
            res%message='sorted=.true. requires nondecreasing locations'
            if (any(sx(2:)<sx(:n-1))) return
        else
            call sort_pairs(sx,sy)
        end if
        allocate(res%x(n+1),res%y(n+1))
        res%x(1)=ieee_value(0.0_dp,ieee_negative_inf)
        res%x(2:)=sx
        res%y(1)=initial
        res%y(2:)=sy
        res%status=0
        res%message='OK'
    end function step_function

    function ecdf(x, side) result(res)
        real(dp), intent(in) :: x(:) !! observations to form the empirical CDF
        character(len=*), intent(in), optional :: side !! right (default) or left
        type(step_function_results) :: res
        real(dp), allocatable :: sx(:), heights(:)
        integer :: i, n
        character(len=:), allocatable :: location_side

        res%message='At least one finite observation is required'
        n=size(x)
        if (n==0) return
        if (.not.all(ieee_is_finite(x))) return
        allocate(sx(n),heights(n))
        sx=x
        ! The y values are assigned after sorting, so duplicates receive distinct ranks.
        call sort_vector(sx)
        do i=1,n
            heights(i)=real(i,dp)/real(n,dp)
        end do
        location_side='right'
        if (present(side)) location_side=side
        res=step_function(sx,heights,ival=0.0_dp,sorted=.true.,side=trim(location_side))
    end function ecdf

    function ecdf_discrete(x, freq_weights, side) result(res)
        real(dp), intent(in) :: x(:) !! observations or weighted support points
        real(dp), intent(in), optional :: freq_weights(:) !! nonnegative frequency masses
        character(len=*), intent(in), optional :: side !! right (default) or left
        type(step_function_results) :: res
        real(dp), allocatable :: sx(:), weight(:), locations(:), heights(:)
        real(dp) :: total, running
        integer :: n, m, i
        character(len=:), allocatable :: location_side

        res%message='At least one finite support point is required'
        n=size(x)
        if (n==0) return
        if (.not.all(ieee_is_finite(x))) return
        allocate(sx(n),weight(n))
        sx=x
        if (present(freq_weights)) then
            res%message='Frequency weights must match the number of points'
            if (size(freq_weights)/=n) return
            res%message='Frequency weights must be finite and nonnegative'
            if (.not.all(ieee_is_finite(freq_weights))) return
            if (any(freq_weights<0.0_dp)) return
            weight=freq_weights
        else
            weight=1.0_dp
        end if
        total=sum(weight)
        res%message='Total frequency weight must be positive and finite'
        if (.not.ieee_is_finite(total)) return
        if (total<=0.0_dp) return
        call sort_pairs(sx,weight)
        if (.not.present(freq_weights)) then
            ! In the unweighted case, statsmodels combines repeated observations.
            m=1
            do i=2,n
                if (sx(i)/=sx(i-1)) m=m+1
            end do
            allocate(locations(m),heights(m))
            m=1
            locations(1)=sx(1)
            heights(1)=weight(1)
            do i=2,n
                if (sx(i)/=locations(m)) then
                    m=m+1
                    locations(m)=sx(i)
                    heights(m)=0.0_dp
                end if
                heights(m)=heights(m)+weight(i)
            end do
            running=0.0_dp
            do i=1,m
                running=running+heights(i)
                heights(i)=running/total
            end do
        else
            ! With explicit weights, statsmodels keeps repeated support points.
            allocate(locations(n),heights(n))
            locations=sx
            running=0.0_dp
            do i=1,n
                running=running+weight(i)
                heights(i)=running/total
            end do
        end if
        location_side='right'
        if (present(side)) location_side=side
        res=step_function(locations,heights,ival=0.0_dp,sorted=.true.,side=trim(location_side))
    end function ecdf_discrete

    function monotone_fn_inverter(fn, x) result(res)
        procedure(scalar_real_function) :: fn !! scalar monotone function sampled at x
        real(dp), intent(in) :: x(:) !! interpolation grid (minimum two points)
        type(monotone_inverse_results) :: res
        real(dp), allocatable :: y(:)
        integer :: i

        res%message='At least two finite grid points are required'
        if (size(x)<2) return
        if (.not.all(ieee_is_finite(x))) return
        allocate(y(size(x)))
        do i=1,size(x)
            y(i)=fn(x(i))
        end do
        res=monotone_inverse_grid(x,y)
    end function monotone_fn_inverter

    function monotone_inverse_grid(x, y) result(res)
        real(dp), intent(in) :: x(:) !! grid points
        real(dp), intent(in) :: y(:) !! corresponding function values
        type(monotone_inverse_results) :: res
        integer :: n

        res%message='Inverse grid must contain at least two matching points'
        n=size(x)
        if (n<2 .or. size(y)/=n) return
        res%message='Inverse grid and values must be finite'
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) return
        allocate(res%x(n),res%y(n))
        res%x=x
        res%y=y
        call sort_pairs(res%y,res%x)
        res%message='Function values must be distinct for interpolation'
        if (any(res%y(2:)<=res%y(:n-1))) return
        res%status=0
        res%message='OK'
    end function monotone_inverse_grid

    function step_value(this, point) result(value)
        class(step_function_results), intent(in) :: this
        real(dp), intent(in) :: point !! location where the step is evaluated
        real(dp) :: value
        integer :: low, high, mid, k

        value=ieee_value(0.0_dp,ieee_quiet_nan)
        if (this%status/=0) return
        if (.not.ieee_is_finite(point)) then
            ! Allow infinities but report NaN input as NaN.
            if (ieee_is_nan(point)) return
        end if
        low=1
        high=size(this%x)+1
        do while(low<high)
            mid=low+(high-low)/2
            if (this%side=='right') then
                if (this%x(mid)<=point) then
                    low=mid+1
                else
                    high=mid
                end if
            else
                if (this%x(mid)<point) then
                    low=mid+1
                else
                    high=mid
                end if
            end if
        end do
        k=max(1,low-1)
        value=this%y(k)
    end function step_value

    function step_values(this, points) result(values)
        class(step_function_results), intent(in) :: this
        real(dp), intent(in) :: points(:) !! evaluation points
        real(dp) :: values(size(points))
        integer :: i
        do i=1,size(points)
            values(i)=this%value(points(i))
        end do
    end function step_values

    function step_matrix(this, points) result(values)
        class(step_function_results), intent(in) :: this
        real(dp), intent(in) :: points(:,:) !! matrix of evaluation points
        real(dp) :: values(size(points,1),size(points,2))
        integer :: i, j
        do j=1,size(points,2)
            do i=1,size(points,1)
                values(i,j)=this%value(points(i,j))
            end do
        end do
    end function step_matrix

    function inverse_value(this, point) result(value)
        class(monotone_inverse_results), intent(in) :: this
        real(dp), intent(in) :: point !! target value of the original function
        real(dp) :: value
        integer :: low, high, mid, n
        real(dp) :: slope

        value=ieee_value(0.0_dp,ieee_quiet_nan)
        if (this%status/=0 .or. .not.ieee_is_finite(point)) return
        n=size(this%y)
        if (point<this%y(1) .or. point>this%y(n)) return
        if (point==this%y(n)) then
            value=this%x(n)
            return
        end if
        low=1
        high=n
        do while(low<high)
            mid=low+(high-low)/2
            if (this%y(mid)<=point) then
                low=mid+1
            else
                high=mid
            end if
        end do
        low=max(1,low-1)
        slope=(point-this%y(low))/(this%y(low+1)-this%y(low))
        value=(1.0_dp-slope)*this%x(low)+slope*this%x(low+1)
    end function inverse_value

    function inverse_values(this, points) result(values)
        class(monotone_inverse_results), intent(in) :: this
        real(dp), intent(in) :: points(:) !! target function values
        real(dp) :: values(size(points))
        integer :: i
        do i=1,size(points)
            values(i)=this%value(points(i))
        end do
    end function inverse_values

    function lowercase(text) result(out)
        character(len=*), intent(in) :: text
        character(len=len(text)) :: out
        integer :: i, k
        out=text
        do i=1,len(text)
            k=iachar(text(i:i))
            if (k>=iachar('A') .and. k<=iachar('Z')) out(i:i)=achar(k+32)
        end do
    end function lowercase

    subroutine sort_vector(values)
        real(dp), intent(inout) :: values(:)
        real(dp), allocatable :: dummy(:)
        integer :: i
        allocate(dummy(size(values)))
        dummy=[(real(i,dp),i=1,size(values))]
        call sort_pairs(values,dummy)
    end subroutine sort_vector

    ! Stable bottom-up mergesort, O(n log n) comparisons and O(n) workspace.
    subroutine sort_pairs(keys, values)
        real(dp), intent(inout) :: keys(:) !! real keys to sort in nondecreasing order
        real(dp), intent(inout) :: values(:) !! associated values following the key order
        real(dp), allocatable :: work_keys(:), work_values(:)
        integer :: n, width, first, middle, last, i, j, k

        n=size(keys)
        if (n<2) return
        allocate(work_keys(n),work_values(n))
        width=1
        do while(width<n)
            first=1
            do while(first<=n)
                middle=min(n,first+width-1)
                last=min(n,first+2*width-1)
                i=first
                j=middle+1
                do k=first,last
                    if (i>middle) then
                        work_keys(k)=keys(j)
                        work_values(k)=values(j)
                        j=j+1
                    else if (j>last) then
                        work_keys(k)=keys(i)
                        work_values(k)=values(i)
                        i=i+1
                    else if (keys(i)<=keys(j)) then
                        work_keys(k)=keys(i)
                        work_values(k)=values(i)
                        i=i+1
                    else
                        work_keys(k)=keys(j)
                        work_values(k)=values(j)
                        j=j+1
                    end if
                end do
                first=last+1
            end do
            keys=work_keys
            values=work_values
            width=2*width
        end do
    end subroutine sort_pairs
end module statsmodels_empirical_distribution
