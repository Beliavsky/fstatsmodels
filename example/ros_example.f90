program ros_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : impute_ros, ros_imputation_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: data(10) = [1.2_dp,0.6_dp,2.1_dp,0.8_dp,2.8_dp,0.6_dp, &
        1.6_dp,0.8_dp,3.1_dp,1.1_dp]
    logical, parameter :: is_censored(10) = [.false.,.true.,.false.,.true.,.false., &
        .true.,.false.,.true.,.false.,.false.]
    type(ros_imputation_results) :: fit
    integer :: i

    fit=impute_ros(data,is_censored)
    if (fit%status/=0) error stop 'ROS imputation failed'
    print *, 'Method: ',trim(fit%method),'; rows: ',fit%n_used
    print *, 'Regression slope, intercept: ',fit%slope,fit%intercept
    print *, 'Original row, censored, imputed value:'
    do i=1,fit%n_used
        print '(i5,2x,l1,2x,es16.8)',fit%original_index(i),fit%censorship(i),fit%final(i)
    end do
end program ros_example
