program empirical_distribution_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ecdf, ecdf_discrete, step_function, &
        monotone_fn_inverter, step_function_results, monotone_inverse_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: query(4)=[0.5_dp,1.5_dp,3.0_dp,8.0_dp]
    type(step_function_results) :: f
    type(monotone_inverse_results) :: inverse

    f=ecdf([3.0_dp,3.0_dp,1.0_dp,4.0_dp])
    if (f%status/=0) error stop 'ECDF failed'
    print '(a,4f9.4)', 'Empirical CDF: ', f%evaluate(query)

    f=ecdf_discrete([1.0_dp,3.0_dp,4.0_dp], &
        freq_weights=[2.5_dp,1.25_dp,5.0_dp])
    if (f%status/=0) error stop 'Weighted ECDF failed'
    print '(a,4f9.4)', 'Weighted CDF:  ', f%evaluate(query)

    f=step_function([3.0_dp,1.0_dp],[30.0_dp,10.0_dp], &
        ival=-1.0_dp,side='left')
    if (f%status/=0) error stop 'StepFunction failed'
    print '(a,4f9.4)', 'Left steps:    ', f%evaluate(query)

    inverse=monotone_fn_inverter(cubic,[0.0_dp,1.0_dp,2.0_dp,3.0_dp])
    if (inverse%status/=0) error stop 'Monotone inverter failed'
    print '(a,f9.4)', 'Interpolated inverse at 3.0: ', inverse%value(3.0_dp)
contains
    function cubic(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y=x**3+2.0_dp*x
    end function cubic
end program empirical_distribution_example
