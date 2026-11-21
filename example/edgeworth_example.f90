program edgeworth_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : expanded_normal, edgeworth_normal_distribution, &
        edgeworth_evaluation_result, cumulant_from_moments
    implicit none
    integer, parameter :: dp = real64
    type(edgeworth_normal_distribution) :: model
    type(edgeworth_evaluation_result) :: density, cumulative
    real(dp) :: points(5), kappa4
    integer :: ierr

    ! First four cumulants of chi-square with 12 degrees of freedom.
    model = expanded_normal([12.0_dp,24.0_dp,96.0_dp,576.0_dp])
    if (model%status/=0) error stop 'Could not initialize the Edgeworth expansion'
    points = [0.0_dp,6.0_dp,12.0_dp,18.0_dp,24.0_dp]
    density = model%pdf(points)
    cumulative = model%cdf(points)
    if (density%status/=0 .or. cumulative%status/=0) &
        error stop 'Failed to evaluate the Edgeworth expansion'
    print '(a)', 'chi-square(12) fourth-order Edgeworth expansion'
    print '(a)', '  x              PDF            CDF'
    block
        integer :: i
        do i=1,size(points)
            print '(3f16.7)',points(i),density%values(i),cumulative%values(i)
        end do
    end block
    kappa4 = cumulant_from_moments([0.0_dp,1.0_dp,0.0_dp,3.0_dp],4,ierr)
    if (ierr/=0 .or. abs(kappa4)>1.0e-12_dp) &
        error stop 'Normal distribution has zero fourth cumulant'
end program edgeworth_example
