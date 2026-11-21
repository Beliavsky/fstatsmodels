! SPDX-License-Identifier: MIT
program robust_moments_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : robust_skewness, robust_kurtosis, expected_robust_kurtosis
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: sample(11), sk(4), kr(4), expectation(4)
    real(dp) :: observations(11,2), reductions(4,2)
    integer :: status

    sample=[0.0_dp,1.0_dp,1.0_dp,2.0_dp,2.0_dp,3.0_dp,4.0_dp,6.0_dp, &
            8.0_dp,12.0_dp,25.0_dp]
    sk=robust_skewness(sample,status)
    if (status/=0) error stop 'robust skewness example failed'
    kr=robust_kurtosis(sample,status=status)
    if (status/=0) error stop 'robust kurtosis example failed'
    expectation=expected_robust_kurtosis(status=status)
    if (status/=0) error stop 'normal reference calculation failed'
    print '(a,4f11.6)', 'Skewness (SK1..SK4):',sk
    print '(a,4f11.6)', 'Kurtosis (excess): ',kr
    print '(a,4f11.6)', 'Gaussian kurtosis references:', expectation
    observations(:,1)=sample
    observations(:,2)=2.0_dp*sample+3.0_dp
    reductions=robust_skewness(observations,status=status)
    if (status/=0) error stop 'robust skewness matrix reduction failed'
    print '(a,4f11.6)', 'Column 2 skewness: ',reductions(:,2)
end program robust_moments_example
