program discretized_count_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : discretized_count, discretized_count_model, &
        count_distribution_results, discretized_count_quantile_results
    implicit none
    integer, parameter :: dp=real64
    type(discretized_count_model) :: model
    type(count_distribution_results) :: vals
    type(discretized_count_quantile_results) :: quants

    ! Discretize a gamma distribution with shape=2.5 and scale=1.8.
    ! P(Y=k) = P(k <= X < k+1), for nonnegative continuous X.
    model=discretized_count('gamma',shape=[2.5_dp],scale=1.8_dp)
    if (model%status/=0) error stop 'Cannot construct discretized gamma'
    vals=model%evaluate([0,1,2,3,4,5])
    if (vals%status/=0) error stop 'Cannot evaluate discretized gamma'
    print *, 'Mass function:',vals%pmf
    print *, 'Cumulative probability:',vals%cdf
    print *, 'Survival probability:',vals%sf
    quants=model%ppf([0.1_dp,0.5_dp,0.9_dp])
    if (quants%status/=0) error stop 'Could not calculate quantiles'
    print *, 'Count quantiles:',quants%values

    ! Generic interface: user-provided continuous CDF and survival functions.
    ! This example represents an exponential distribution with mean 2.
    model=discretized_count(exponential_cdf,exponential_sf,scale=2.0_dp)
    vals=model%evaluate([0,1,2,3])
    if (vals%status/=0) error stop 'Callback probability calculation failed'
    print *, 'Callback exponential mass:',vals%pmf

contains
    function exponential_cdf(x,shape,scale) result(p)
        real(dp), intent(in) :: x       !! real-valued evaluation point
        real(dp), intent(in) :: shape(:)!! unused distribution parameters
        real(dp), intent(in) :: scale   !! mean of exponential distribution
        real(dp) :: p
        p=0.0_dp
        if (x>0.0_dp) p=1.0_dp-exp(-x/scale)
    end function exponential_cdf

    function exponential_sf(x,shape,scale) result(p)
        real(dp), intent(in) :: x       !! real-valued evaluation point
        real(dp), intent(in) :: shape(:)!! unused distribution parameters
        real(dp), intent(in) :: scale   !! mean of exponential distribution
        real(dp) :: p
        p=1.0_dp
        if (x>0.0_dp) p=exp(-x/scale)
    end function exponential_sf
end program discretized_count_example
