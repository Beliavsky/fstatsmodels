program test_quantize
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_quiet_nan, ieee_is_nan
    use statsmodels, only : prob_mv_grid, prob_quantize_cdf, prob_bv_rectangle, probability_grid_axis, &
        probability_grid_results, quantize_success, quantize_invalid, quantize_invalid_probability, quantize_budget, &
        copula_model, gaussian_copula, mv_rectangle_probability, mv_probability_result, mv_prob_success, mv_prob_budget
    use scifort_normal, only : normal_cdf, normal_sf
    implicit none
    type(probability_grid_axis), allocatable :: axes(:)
    type(probability_grid_axis) :: tail(2), invalid(2), big(40)
    type(probability_grid_results) :: grid, other
    type(copula_model) :: cop
    real(dp), allocatable :: ref(:), matrix(:,:)
    real(dp) :: theta, maxerr, inf, nan, lo(2), hi(2), v, expected, corr(2,2)
    integer :: unit, cases, i, j, k, d, n, kind, calls, nchecks, nrect, nvertices, nx, ny
    integer :: ncell, direct_cases, bv_cases
    character(len=512) :: path
    path = 'test/fixtures/quantize_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    read(unit,*) cases
    inf = ieee_value(0.0_dp,ieee_positive_inf)
    nan = ieee_value(0.0_dp,ieee_quiet_nan)
    maxerr = 0.0_dp
    nchecks = 0
    direct_cases = 0
    bv_cases = 0
    nrect = 0
    do i=1,cases
        read(unit,*) kind,theta,d
        allocate(axes(d))
        ncell = 1
        nvertices = 1
        do j=1,d
            read(unit,*) n
            backspace(unit)
            allocate(axes(j)%edges(n))
            read(unit,*) n,axes(j)%edges
            ncell = ncell*(n-1)
            nvertices = nvertices*n
        end do
        allocate(ref(ncell))
        read(unit,*) ref
        if (kind == 4) cop = gaussian_copula(theta)
        calls = 0
        grid = prob_mv_grid(axes,cdf=vector_cdf)
        call success(grid)
        if (calls /= nvertices .or. grid%evaluations /= nvertices) error stop 'CDF cache count'
        if (grid%used_rectangle) error stop 'CDF path'
        call compare(grid%probabilities,ref,8.0e-13_dp)
        call compare([grid%total],[sum(ref)],8.0e-13_dp)
        call compare([grid%at(grid%shape)],[ref(ncell)],8.0e-13_dp)
        if (.not. ieee_is_nan(grid%at(grid%shape+1))) error stop 'bad cell index'
        ! Differencing CDFs can give a tiny negative value for a zero-mass cell.
        ! Permit only clipping covered by the reported cancellation scale;
        ! the independent cell-probability comparisons above still apply.
        if (grid%clipped_cells > grid%cancellation_cells .or. &
            grid%minimum_raw < -grid%max_roundoff) error stop 'clipping beyond roundoff in benchmark'
        if (kind <= 2) then
            calls = 0
            other = prob_mv_grid(axes,rectangle=direct_rectangle)
            call success(other)
            if (calls /= ncell .or. other%evaluations /= ncell .or. .not. other%used_rectangle) &
                error stop 'direct evaluation count'
            call compare(other%probabilities,ref,5.0e-14_dp)
            call compare([other%total],[sum(ref)],5.0e-14_dp)
            if (any(other%roundoff /= 0.0_dp)) error stop 'callback error indicator'
            direct_cases = direct_cases+1
        end if
        if (d == 2) then
            nx = grid%shape(1)
            ny = grid%shape(2)
            calls = 0
            matrix = prob_quantize_cdf(axes(1)%edges,axes(2)%edges,biv_cdf,other)
            call success(other)
            if (calls /= nvertices .or. any(shape(matrix) /= [nx,ny])) error stop 'bivariate cache count'
            call compare(reshape(matrix,[nx*ny]),ref,8.0e-13_dp)
            bv_cases = bv_cases+1
            do k=1,ny
                do j=1,nx
                    lo = [axes(1)%edges(j),axes(2)%edges(k)]
                    hi = [axes(1)%edges(j+1),axes(2)%edges(k+1)]
                    v = prob_bv_rectangle(lo,hi,biv_cdf)
                    call compare([v],[ref(j+(k-1)*nx)],8.0e-13_dp)
                    nrect = nrect+1
                end do
            end do
        end if
        deallocate(axes,ref)
    end do
    close(unit)

    ! Upper-tail cells disappear from rounded CDFs but direct probabilities survive.
    kind = 2
    tail(1)%edges = [10.0_dp,11.0_dp,inf]
    tail(2)%edges = [9.0_dp,10.0_dp,inf]
    grid = prob_mv_grid(tail,cdf=vector_cdf)
    call success(grid)
    if (grid%cancellation_cells /= 4 .or. any(grid%probabilities /= 0.0_dp)) error stop 'tail cancellation'
    other = prob_mv_grid(tail,rectangle=direct_rectangle)
    call success(other)
    expected = normal_sf(10.0_dp)*normal_sf(9.0_dp)
    if (abs(other%total/expected-1.0_dp)>1.0e-13_dp .or. any(other%probabilities<=0.0_dp)) error stop 'tail mass'
    ! Integration callback from the existing multivariate normal routines.
    corr = reshape([1.0_dp,0.5_dp,0.5_dp,1.0_dp],[2,2])
    tail(1)%edges = [-inf,0.0_dp,inf]
    tail(2)%edges = [-inf,0.0_dp,inf]
    other = prob_mv_grid(tail,rectangle=normal_rectangle)
    call success(other)
    call compare(other%probabilities,[1.0_dp/3,1.0_dp/6,1.0_dp/6,1.0_dp/3],5.0e-14_dp)
    ! Invariance under permuting axes (Fortran first index varies fastest).
    kind = 1
    tail(1)%edges = [0.0_dp,0.1_dp,0.4_dp,1.0_dp]
    tail(2)%edges = [0.0_dp,0.7_dp,1.0_dp]
    grid = prob_mv_grid(tail,cdf=vector_cdf)
    other = prob_mv_grid(tail(2:1:-1),cdf=vector_cdf)
    call success(grid)
    call success(other)
    do j=1,grid%shape(2)
        do k=1,grid%shape(1)
            call compare([grid%at([k,j])],[other%at([j,k])],1.0e-15_dp)
        end do
    end do
    ! Malformed input and callback values.
    grid = prob_mv_grid(invalid,cdf=vector_cdf)
    if (grid%status /= quantize_invalid) error stop 'missing edges'
    invalid(1)%edges = [0.0_dp,0.0_dp,1.0_dp]
    invalid(2)%edges = [0.0_dp,1.0_dp]
    grid = prob_mv_grid(invalid,cdf=vector_cdf)
    if (grid%status /= quantize_invalid) error stop 'duplicate edges'
    invalid(1)%edges = [0.0_dp,nan,1.0_dp]
    grid = prob_mv_grid(invalid,cdf=vector_cdf)
    if (grid%status /= quantize_invalid) error stop 'NaN edge'
    invalid(1)%edges = [0.0_dp,0.5_dp,1.0_dp]
    grid = prob_mv_grid(invalid)
    if (grid%status /= quantize_invalid) error stop 'missing callback'
    grid = prob_mv_grid(invalid,cdf=vector_cdf,rectangle=direct_rectangle)
    if (grid%status /= quantize_invalid) error stop 'ambiguous callbacks'
    grid = prob_mv_grid(invalid,cdf=vector_cdf,max_points=5)
    if (grid%status /= quantize_budget .or. grid%evaluations /= 0) error stop 'vertex budget'
    grid = prob_mv_grid(invalid,rectangle=direct_rectangle,max_points=1)
    if (grid%status /= quantize_budget .or. grid%evaluations /= 0) error stop 'cell budget'
    do i=1,size(big)
        big(i)%edges = [0.0_dp,1.0_dp]
    end do
    grid = prob_mv_grid(big,cdf=vector_cdf)
    if (grid%status /= quantize_budget) error stop 'product overflow guard'
    grid = prob_mv_grid(big,rectangle=direct_rectangle,max_points=1)
    call success(grid)
    if (grid%evaluations /= 1 .or. grid%total /= 1.0_dp) error stop 'high dimensional direct grid'
    grid = prob_mv_grid(invalid,cdf=bad_cdf)
    if (grid%status /= quantize_invalid_probability) error stop 'bad CDF'
    grid = prob_mv_grid(invalid,cdf=nan_cdf)
    if (grid%status /= quantize_invalid_probability) error stop 'NaN CDF'
    grid = prob_mv_grid(invalid,cdf=decreasing_cdf)
    if (grid%status /= quantize_invalid_probability .or. allocated(grid%probabilities)) error stop 'negative cell'
    grid = prob_mv_grid(invalid,cdf=small_negative_cdf)
    call success(grid)
    if (grid%clipped_cells /= 1 .or. grid%cancellation_cells /= 1 .or. grid%minimum_raw >= 0.0_dp) &
        error stop 'roundoff clipping'
    grid = prob_mv_grid(invalid,rectangle=negative_rectangle)
    if (grid%status /= quantize_invalid_probability) error stop 'negative rectangle'
    grid = prob_mv_grid(invalid,rectangle=negative_rectangle,negative_tol=1.0e-9_dp)
    call success(grid)
    if (grid%clipped_cells /= 2 .or. grid%total /= 0.0_dp) error stop 'explicit clipping tolerance'
    grid = prob_mv_grid(invalid,rectangle=excess_rectangle)
    if (grid%status /= quantize_invalid_probability) error stop 'excess total'
    v = prob_bv_rectangle([0.0_dp,0.0_dp],[0.0_dp,1.0_dp],biv_cdf)
    if (v /= 0.0_dp) error stop 'degenerate rectangle'
    v = prob_bv_rectangle([1.0_dp,0.0_dp],[0.0_dp,1.0_dp],biv_cdf)
    if (.not. ieee_is_nan(v)) error stop 'reversed rectangle'
    matrix = prob_quantize_cdf([0.0_dp],[0.0_dp,1.0_dp],biv_cdf,grid)
    if (size(matrix) /= 0 .or. grid%status /= quantize_invalid) error stop 'invalid matrix'
    print '(a,i0,a,i0,a,i0,a,i0,a)', 'PASS: ',cases,' grids; ',direct_cases,' direct grids; ', &
        bv_cases,' bivariate grids; ',nrect,' standalone rectangles'
    print '(a,i0,a,es13.5)', 'Numerical comparisons: ',nchecks,' maximum absolute discrepancy: ',maxerr
contains
    subroutine success(g)
        type(probability_grid_results), intent(in) :: g
        if (g%status /= quantize_success) then
            print *, 'Grid failure at case ',i,': ',trim(g%message),g%minimum_raw
            error stop 'grid failure'
        end if
    end subroutine success
    subroutine compare(a,b,tol)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tol
        if (size(a) /= size(b) .or. any(ieee_is_nan(a))) error stop 'invalid result'
        if (maxval(abs(a-b))>tol) then
            print *, 'case ',i,' max absolute discrepancy ',maxval(abs(a-b))
            error stop 'reference discrepancy'
        end if
        nchecks = nchecks+size(a)
        maxerr = max(maxerr,maxval(abs(a-b)))
    end subroutine compare
    function vector_cdf(x) result(p)
        real(dp), intent(in) :: x(:)
        real(dp) :: p
        calls = calls+1
        select case(kind)
        case(1)
            p = product(max(0.0_dp,min(1.0_dp,x)))
        case(2)
            p = product(normal_cdf(x))
        case(3)
            p = 0.0_dp
            if (all(x>0.0_dp)) p = (sum(min(1.0_dp,x)**(-theta))-size(x)+1.0_dp)**(-1.0_dp/theta)
        case(4)
            p = cop%cdf(normal_cdf(x))
        end select
    end function vector_cdf
    function biv_cdf(x,y) result(p)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: y
        real(dp) :: p
        p = vector_cdf([x,y])
    end function biv_cdf
    function direct_rectangle(a,b) result(p)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp) :: p, q
        integer :: k
        calls = calls+1
        p = 1.0_dp
        do k=1,size(a)
            if (kind == 1) then
                q = min(1.0_dp,max(0.0_dp,b(k)))-min(1.0_dp,max(0.0_dp,a(k)))
            else if (a(k) >= 0.0_dp) then
                q = normal_sf(a(k))-normal_sf(b(k))
            else
                q = normal_cdf(b(k))-normal_cdf(a(k))
            end if
            p = p*q
        end do
    end function direct_rectangle
    function normal_rectangle(a,b) result(p)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        type(mv_probability_result) :: r
        real(dp) :: p
        r = mv_rectangle_probability(a,b,corr)
        p = nan
        if (r%status == mv_prob_success .or. r%status == mv_prob_budget) p = r%probability
    end function normal_rectangle
    function bad_cdf(x) result(p)
        real(dp), intent(in) :: x(:)
        real(dp) :: p
        p = 1.1_dp+0.0_dp*sum(x)
    end function bad_cdf
    function nan_cdf(x) result(p)
        real(dp), intent(in) :: x(:)
        real(dp) :: p
        p = nan+0.0_dp*sum(x)
    end function nan_cdf
    function decreasing_cdf(x) result(p)
        real(dp), intent(in) :: x(:)
        real(dp) :: p
        p = (1.0_dp-x(1))*x(2)
    end function decreasing_cdf
    function small_negative_cdf(x) result(p)
        real(dp), intent(in) :: x(:)
        real(dp) :: p
        p = x(2)*min(0.5_dp,x(1))
        if (x(1)>0.5_dp) p = p-epsilon(p)*x(2)
    end function small_negative_cdf
    function negative_rectangle(a,b) result(p)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp) :: p
        p = -1.0e-10_dp+0.0_dp*sum(b-a)
    end function negative_rectangle
    function excess_rectangle(a,b) result(p)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp) :: p
        p = 0.75_dp+0.0_dp*sum(b-a)
    end function excess_rectangle
end program test_quantize
