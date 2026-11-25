program extreme_value_copula_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : extreme_value_copula, ev_asym_logistic, ev_husler_reiss, &
        ev_asym_mixed
    implicit none
    integer, parameter :: dp=real64
    type(extreme_value_copula) :: model
    real(dp) :: u(2)
    u=[0.35_dp,0.65_dp]
    model=ev_asym_logistic(0.75_dp,0.9_dp,0.6_dp)
    if (model%status/=0) error stop 'Tawn copula initialization failed'
    print '(a,f12.8)', 'Tawn asymmetric logistic CDF: ',model%cdf(u)
    print '(a,f12.8)', 'Tawn asymmetric logistic PDF: ',model%pdf(u)
    print '(a,f12.8)', 'Tawn upper-tail dependence: ',model%upper_tail_dependence()
    model=ev_husler_reiss(0.8_dp)
    if (model%status/=0) error stop 'Husler-Reiss initialization failed'
    print '(a,f12.8)', 'Husler-Reiss CDF: ',model%cdf(u)
    print '(a,f12.8)', 'Husler-Reiss conditional CDF: ',model%conditional_2_given_1(u)
    model=ev_asym_mixed(0.6_dp,0.1_dp)
    if (model%status/=0) error stop 'Asymmetric mixed initialization failed'
    print '(a,f12.8)', 'Asymmetric mixed PDF: ',model%pdf(u)
end program extreme_value_copula_example
