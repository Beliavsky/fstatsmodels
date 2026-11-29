! SPDX-License-Identifier: MIT
program gee_nested_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gee_nested_fit,gee_nested_results
    implicit none
    integer, parameter :: dp=real64,n=480
    integer :: hospital(n),patient(n,1),i,h,j
    real(dp) :: x(n,2),y(n),t
    type(gee_nested_results) :: fit
    ! 30 independent hospitals, 4 patients per hospital, 4 visits per patient.
    do i=1,n
        h=(i-1)/16+1
        j=mod((i-1)/4,4)+1
        hospital(i)=h
        patient(i,1)=j ! labels are local to each hospital
        t=real(i,dp)
        x(i,:)=[1.0_dp,sin(0.31_dp*t)]
        y(i)=1.0_dp+0.4_dp*x(i,2)+0.5_dp*sin(0.77_dp*real(h,dp)) &
            +0.6_dp*cos(1.17_dp*real(4*h+j,dp))+0.2_dp*sin(2.34_dp*t)
    end do
    fit=gee_nested_fit(y,x,hospital,patient,family='gaussian')
    if (fit%status/=0) error stop fit%message
    print *, 'Coefficients:',fit%params
    print *, 'Cluster-robust SE:',fit%bse
    print *, 'Variance components (hospital, patient):',fit%variance_components
    print *, 'Independent residual variance:',fit%residual_variance
    print *, 'Correlation increments:',fit%correlations
    print *, 'Pairs by deepest common level:',fit%pair_counts
end program gee_nested_example
