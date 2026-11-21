program discrete_distributions_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : count_distribution_results, &
        genpoisson_p, truncatednegbin, zipoisson
    implicit none
    type(count_distribution_results) :: result
    integer :: i
    integer, parameter :: counts(6)=[0,1,2,3,4,5]

    result=genpoisson_p(counts,2.5_real64,0.3_real64,2.0_real64)
    if (result%status/=0) error stop 'Generalized Poisson failed'
    print '(a)', 'Generalized Poisson, alpha=0.3, p=2:'
    do i=1,size(counts)
        print '(i3,2f13.7)', counts(i),result%pmf(i),result%cdf(i)
    end do

    result=truncatednegbin(counts,2.5_real64,0.3_real64,2.0_real64,0)
    if (result%status/=0) error stop 'Truncated negative binomial failed'
    print '(a,es12.5)', 'Zero-truncated NB, P(Y=1): ',result%pmf(2)

    result=zipoisson(counts,2.5_real64,0.3_real64)
    if (result%status/=0) error stop 'Zero-inflated Poisson failed'
    print '(a,es12.5)', 'Zero-inflated Poisson, P(Y=0): ',result%pmf(1)
end program discrete_distributions_example
