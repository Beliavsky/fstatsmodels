! Mixed continuous/unordered/ordered kernel regression and KDE.
program mixed_kernels
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: kernel_reg_fit, kernel_reg_results, &
        kde_multivariate_fit, kde_multivariate_results
    implicit none
    integer, parameter :: dp=real64, n=60
    real(dp) :: x(n,3), y(n), points(3,3)
    real(dp), allocatable :: prediction(:), density(:)
    type(kernel_reg_results) :: reg
    type(kde_multivariate_results) :: kde
    integer :: i
    do i=1,n
        x(i,1)=sin(0.21_dp*real(i,dp))+0.02_dp*real(i,dp)
        x(i,2)=real(mod(i/4,3),dp)  ! unordered labels: 0,1,2
        x(i,3)=real(mod(i/5,4),dp)  ! ordered levels:   0,1,2,3
        y(i)=0.8_dp+sin(x(i,1))+merge(0.4_dp,0.0_dp,x(i,2)==1.0_dp) &
            +0.17_dp*x(i,3)
    end do
    points(1,:)=[0.1_dp,0.0_dp,1.0_dp]
    points(2,:)=[0.8_dp,1.0_dp,2.0_dp]
    points(3,:)=[1.2_dp,2.0_dp,3.0_dp]

    reg=kernel_reg_fit(y,x,reg_type='ll',var_type='cuo', &
                       bw=[0.45_dp,0.25_dp,0.50_dp])
    if (reg%status/=0) then
        print *, trim(reg%message)
        error stop 'Mixed KernelReg failed'
    end if
    prediction=reg%predict(points)

    kde=kde_multivariate_fit(x,var_type='cuo', &
                             bw=[0.45_dp,0.25_dp,0.50_dp])
    if (kde%status/=0) then
        print *, trim(kde%message)
        error stop 'Mixed KDE failed'
    end if
    density=kde%pdf(points)
    print *, 'Local-linear conditional means:',prediction
    print *, 'Mixed joint densities/masses:',density
    print *, 'Mixed joint CDF:',kde%cdf_at(points)
end program mixed_kernels
