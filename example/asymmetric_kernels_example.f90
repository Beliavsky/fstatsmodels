program asymmetric_kernels_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : asymmetric_kernel_result, pdf_kernel_asym, cdf_kernel_asym
    implicit none
    integer, parameter :: dp = real64
    type(asymmetric_kernel_result) :: density, distribution
    real(dp), parameter :: sample(5)=[0.35_dp,0.55_dp,0.90_dp,1.30_dp,2.1_dp]
    real(dp), parameter :: grid(3)=[0.40_dp,0.80_dp,1.60_dp]

    density=pdf_kernel_asym(grid,sample,0.25_dp,'gamma')
    distribution=cdf_kernel_asym(grid,sample,0.25_dp,'gamma')
    if (density%status/=0 .or. distribution%status/=0) error stop 'Kernel evaluation failed'
    print *, 'Gamma asymmetric-kernel PDF:',density%values
    print *, 'Gamma asymmetric-kernel CDF:',distribution%values
end program asymmetric_kernels_example
