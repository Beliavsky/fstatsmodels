! SPDX-License-Identifier: MIT
program kernel_bandwidth_cv
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: kernel_reg_fit, kernel_reg_results, &
        kde_multivariate_fit, kde_multivariate_results
    implicit none
    integer, parameter :: dp=real64, n=40
    real(dp) :: x(n,1), y(n)
    type(kernel_reg_results) :: regression
    type(kde_multivariate_results) :: density
    integer :: i
    do i=1,n
        x(i,1)=-2.0_dp+4.0_dp*real(mod(17*(i-1),n),dp)/real(n-1,dp)
        y(i)=sin(1.2_dp*x(i,1))+0.14_dp*cos(0.5_dp*real(i,dp))
    end do
    regression=kernel_reg_fit(y,x,reg_type='ll',bw_method='cv_ls')
    if (regression%status/=0) then
        print *, trim(regression%message)
        error stop 'KernelReg CV failed'
    end if
    density=kde_multivariate_fit(x,bw_method='cv_ml')
    if (density%status/=0) then
        print *, trim(density%message)
        error stop 'KDE CV failed'
    end if
    print *, 'Local linear CV-LS bandwidth: ', regression%bw
    print *, 'Regression CV criterion: ', regression%cv_score
    print *, 'Gaussian KDE CV-ML bandwidth: ', density%bw
    print *, 'KDE log-likelihood CV objective: ', density%cv_score
end program kernel_bandwidth_cv
