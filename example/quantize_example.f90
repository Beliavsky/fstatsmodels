program quantize_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_quiet_nan
    use statsmodels, only : prob_quantize_cdf, prob_mv_grid, probability_grid_axis, probability_grid_results, &
        quantize_success, copula_model, clayton_copula, mv_rectangle_probability, mv_probability_result, mv_prob_success
    implicit none
    type(copula_model) :: copula
    type(probability_grid_axis) :: axes(2)
    type(probability_grid_results) :: grid
    real(dp), allocatable :: p(:,:)
    real(dp) :: inf, corr(2,2)
    integer :: j

    copula = clayton_copula(2.0_dp)
    p = prob_quantize_cdf([0.0_dp,0.2_dp,0.5_dp,1.0_dp], &
        [0.0_dp,0.3_dp,0.7_dp,1.0_dp],joint_cdf,grid)
    if (grid%status /= quantize_success) error stop 'copula grid failed'
    print '(a,f12.8,a,i0)', 'Clayton grid mass: ',grid%total,' CDF calls: ',grid%evaluations
    do j=1,size(p,1)
        print '(*(f12.8,1x))', p(j,:)
    end do
    inf = ieee_value(0.0_dp,ieee_positive_inf)
    corr = reshape([1.0_dp,0.5_dp,0.5_dp,1.0_dp],[2,2])
    axes(1)%edges = [-inf,0.0_dp,inf]
    axes(2)%edges = [-inf,0.0_dp,inf]
    grid = prob_mv_grid(axes,rectangle=normal_rectangle)
    if (grid%status /= quantize_success) error stop 'normal grid failed'
    print '(a,f12.8,a,i0)', 'Normal grid mass: ',grid%total,' rectangle calls: ',grid%evaluations
    print '(a,f12.8)', 'Joint positive probability: ',grid%at([2,2])
contains
    function joint_cdf(x,y) result(value)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: y
        real(dp) :: value
        value = copula%cdf([x,y])
    end function joint_cdf
    function normal_rectangle(lower,upper) result(value)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        type(mv_probability_result) :: prob
        real(dp) :: value
        prob = mv_rectangle_probability(lower,upper,corr)
        value = ieee_value(0.0_dp,ieee_quiet_nan)
        if (prob%status == mv_prob_success) value = prob%probability
    end function normal_rectangle
end program quantize_example
