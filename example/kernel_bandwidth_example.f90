program kernel_bandwidth_example
    !! Automatic local-linear KernelReg bandwidth selection from Python statsmodels.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : kernel_regression_fit_auto, kernel_regression_bandwidth, &
        kernel_regression_results, kernel_bandwidth_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=22
    integer :: i
    real(dp) :: y(n),x(n)
    type(kernel_regression_results) :: fitted
    type(kernel_bandwidth_results) :: aic_bandwidth

    do i=1,n
        x(i)=-1.4_dp+2.8_dp*real(i-1,dp)/real(n-1,dp)
        y(i)=sin(1.5_dp*x(i))+0.08_dp*cos(17.0_dp*x(i))
    end do

    ! Select the same default criterion as KernelReg(bw='cv_ls').
    fitted=kernel_regression_fit_auto(y,x,reg_type='ll')
    if (fitted%status/=0) error stop 'CV-selected kernel regression failed'
    print '(a,f11.6)', 'CV-LS selected bandwidth: ',fitted%bandwidth(1)
    print '(a,f11.6)', 'Leave-one-out CV score:    ',fitted%bandwidth_objective
    print '(a,f11.6)', 'First fitted mean:         ',fitted%mean(1)

    ! Alternatively select the Hurvich AIC criterion.
    aic_bandwidth=kernel_regression_bandwidth(y,x,method='aic',reg_type='ll')
    if (aic_bandwidth%status/=0) error stop 'AIC-selected bandwidth failed'
    print '(a,f11.6)', 'AIC-Hurvich bandwidth:    ',aic_bandwidth%bandwidth(1)
    print '(a,f11.6)', 'AIC-Hurvich score:        ',aic_bandwidth%objective
end program kernel_bandwidth_example
