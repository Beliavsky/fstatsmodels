! SPDX-License-Identifier: MIT
program factor_rotation_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : rotate_factors, factor_rotation_results, target_rotation
    implicit none
    integer, parameter :: dp=real64
    type(factor_rotation_results) :: fit
    real(dp) :: loadings(6,2), target(6,2)
    logical :: success
    integer :: i
    loadings(:,1)=[0.87_dp,0.77_dp,0.64_dp,0.23_dp,0.09_dp,-0.13_dp]
    loadings(:,2)=[0.12_dp,0.24_dp,0.31_dp,0.66_dp,0.79_dp,0.86_dp]
    fit=rotate_factors(loadings,'quartimin')
    if (fit%status/=0) error stop 'Quartimin rotation did not converge'
    print *, 'Quartimin pattern:'
    do i=1,size(loadings,1)
        print '(2f11.6)',fit%loadings(i,:)
    end do
    print *, 'Factor correlation:'
    do i=1,size(fit%factor_corr,1)
        print '(2f11.6)',fit%factor_corr(i,:)
    end do
    target=0.0_dp
    target(1:3,1)=0.7_dp
    target(4:6,2)=0.7_dp
    fit=rotate_factors(loadings,'target',target=target)
    if (fit%status/=0) error stop 'Target rotation failed'
    print *, 'Orthogonal target pattern:'
    do i=1,size(loadings,1)
        print '(2f11.6)',fit%loadings(i,:)
    end do
    fit=rotate_factors(loadings,'parsimax')
    if (fit%status/=0) error stop 'Parsimax rotation failed'
    print *, 'Parsimax criterion:',fit%objective
end program factor_rotation_example
