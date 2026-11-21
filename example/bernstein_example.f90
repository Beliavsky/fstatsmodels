program bernstein_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : bernstein_uv_distribution, bernstein_bv_distribution, &
        bernstein_evaluation_result, bernstein_uv_from_data, bernstein_bv_from_data
    implicit none
    integer, parameter :: dp=real64
    type(bernstein_uv_distribution) :: uv
    type(bernstein_bv_distribution) :: bv
    type(bernstein_evaluation_result) :: density, cumulative
    real(dp) :: data(6,2),points(3,2)

    uv=bernstein_uv_from_data([0.10_dp,0.20_dp,0.60_dp,0.70_dp,0.90_dp],5)
    if (uv%status/=0) error stop 'Bernstein UV initialization failed'
    density=uv%pdf([0.25_dp,0.50_dp,0.75_dp])
    cumulative=uv%cdf([0.25_dp,0.50_dp,0.75_dp])
    if (density%status/=0 .or. cumulative%status/=0) error stop 'UV evaluation failed'
    print *, 'Univariate PDF:', density%values
    print *, 'Univariate CDF:', cumulative%values

    data=transpose(reshape([0.10_dp,0.20_dp,0.40_dp,0.10_dp,0.45_dp,0.65_dp, &
                  0.75_dp,0.80_dp,0.70_dp,0.25_dp,0.95_dp,0.98_dp],[2,6]))
    points=transpose(reshape([0.25_dp,0.25_dp,0.50_dp,0.50_dp,0.75_dp,0.75_dp],[2,3]))
    bv=bernstein_bv_from_data(data,[4,5])
    if (bv%status/=0) error stop 'Bernstein BV initialization failed'
    density=bv%pdf(points)
    cumulative=bv%cdf(points)
    if (density%status/=0 .or. cumulative%status/=0) error stop 'BV evaluation failed'
    print *, 'Bivariate PDF:', density%values
    print *, 'Bivariate CDF:', cumulative%values
end program bernstein_example
