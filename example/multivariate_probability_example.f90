program multivariate_probability_example
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf
    use statsmodels, only : mv_rectangle_probability, mv_probability_result, mvstdnormcdf, multivariate_t_rvs
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: lower(3),upper(3),r(3,3),draws(10000,3),inf,p
    integer :: status
    type(mv_probability_result) :: result

    inf = ieee_value(0.0_dp,ieee_positive_inf)
    r = reshape([1.0_dp,0.5_dp,-0.2_dp, &
        0.5_dp,1.0_dp,0.3_dp, &
        -0.2_dp,0.3_dp,1.0_dp],[3,3])
    lower = [-inf,-0.8_dp,-0.5_dp]
    upper = [0.6_dp,1.2_dp,inf]
    p = mvstdnormcdf(lower,upper,r,maxpts=65536,info=result)
    print '(a,f12.8,a,es11.3,a,i0)', 'Normal rectangle: ',p,' estimated error: ',result%error, &
        ' status: ',result%status
    result = mv_rectangle_probability(lower,upper,r,df=5.0_dp,maxpts=65536)
    print '(a,f12.8,a,es11.3,a,i0)', 'Student-t rectangle: ',result%probability, &
        ' estimated error: ',result%error,' status: ',result%status
    call multivariate_t_rvs([0.0_dp,0.0_dp,0.0_dp],r,5.0_dp,draws,status)
    if (status /= 0) error stop 'multivariate sampling failed'
    print '(a,f12.8)', 'Simulation estimate: ',real(count(all(draws >= spread(lower,1,size(draws,1)) .and. &
        draws <= spread(upper,1,size(draws,1)),dim=2)),dp)/size(draws,1)
end program multivariate_probability_example
