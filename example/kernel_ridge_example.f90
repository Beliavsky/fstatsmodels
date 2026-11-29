! SPDX-License-Identifier: MIT
program kernel_ridge_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : kernel_ridge_results, kernel_ridge_selection, kernel_ridge_fit, kernel_ridge_select
    implicit none
    integer, parameter :: dp=real64, n=25
    real(dp) :: x(n,1), y(n), xnew(3,1)
    real(dp), allocatable :: prediction(:)
    type(kernel_ridge_results) :: fixed
    type(kernel_ridge_selection) :: tuned
    integer :: i,status

    do i=1,n
        x(i,1)=-3.0_dp+6.0_dp*real(i-1,dp)/real(n-1,dp)
        y(i)=2.0_dp+sin(x(i,1))+0.12_dp*cos(7.0_dp*x(i,1))
    end do
    fixed=kernel_ridge_fit(y,x,scale=0.5_dp,ridge=0.05_dp,fit_intercept=.true.)
    if (fixed%status/=0) error stop 'Kernel ridge fit failed'
    print '(a,f12.6)', 'Fixed fit LOOCV MSE: ',fixed%loo_mse
    tuned=kernel_ridge_select(y,x,fit_intercept=.true.)
    if (tuned%status/=0) error stop 'Kernel ridge selection failed'
    print '(a,es14.6)', 'Selected scale: ',tuned%fit%scale
    print '(a,es14.6)', 'Selected ridge: ',tuned%fit%ridge
    print '(a,f12.6)', 'Selected LOOCV MSE: ',tuned%fit%loo_mse
    print '(a,f12.6)', 'Effective model df: ',tuned%fit%df_model
    xnew(:,1)=[-1.5_dp,0.0_dp,1.5_dp]
    call tuned%fit%predict(xnew,prediction,status)
    if (status/=0) error stop 'Kernel ridge prediction failed'
    print '(a,3f12.6)', 'Predictions: ',prediction
end program kernel_ridge_example
