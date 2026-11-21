! SPDX-License-Identifier: MIT
program kernel_regression_multivariate
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: kernel_reg_fit, kernel_reg_results, &
        kde_multivariate_fit, kde_multivariate_results
    implicit none
    integer, parameter :: dp=real64, n=120
    integer :: i
    real(dp) :: x(n,2), y(n), points(3,2)
    real(dp), allocatable :: values(:), effects(:,:), density(:), cdf(:)
    type(kernel_reg_results) :: regression
    type(kde_multivariate_results) :: kde

    do i=1,n
        x(i,1)=-1.0_dp+0.02_dp*real(i,dp)+0.35_dp*sin(0.37_dp*real(i,dp))
        x(i,2)=0.6_dp*cos(0.23_dp*real(i,dp))+0.015_dp*real(i,dp)
        y(i)=1.0_dp+0.8_dp*sin(x(i,1))+0.3_dp*x(i,2)**2+0.06_dp*cos(real(i,dp))
    end do
    points(1,:)=[0.0_dp,-0.2_dp]
    points(2,:)=[0.9_dp,0.6_dp]
    points(3,:)=[1.8_dp,1.3_dp]

    regression=kernel_reg_fit(y,x,bw=[0.4_dp,0.5_dp],reg_type='ll')
    if (regression%status/=0) then
        print *, trim(regression%message)
        error stop 'Kernel regression failed'
    end if
    values=regression%predict(points,effects)
    print '(a)', 'Local-linear regression mean and gradients:'
    do i=1,size(values)
        print '(3f14.7)',values(i),effects(i,1),effects(i,2)
    end do

    kde=kde_multivariate_fit(x,bw_method='normal_reference')
    if (kde%status/=0) then
        print *, trim(kde%message)
        error stop 'Multivariate KDE failed'
    end if
    density=kde%pdf(points)
    cdf=kde%cdf_at(points)
    print '(a,2f11.6)', 'KDE bandwidths: ', kde%bw
    print '(a)', 'Joint density and joint cumulative probability:'
    do i=1,size(density)
        print '(2f14.7)',density(i),cdf(i)
    end do
end program kernel_regression_multivariate
