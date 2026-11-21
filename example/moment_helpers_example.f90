! SPDX-License-Identifier: MIT
program moment_helpers_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : mvsk2mc, mc2mnc, mnc2cum, cum2mc, &
        cov2corr, corr2cov
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: central(:),raw(:),kappa(:),recovered(:)
    real(dp), allocatable :: correlation(:,:),covariance(:,:),standard_errors(:)
    integer :: status

    central=mvsk2mc([2.0_dp,4.0_dp,0.0_dp,0.0_dp],status)
    if (status/=0) error stop 'mvsk2mc failed'
    raw=mc2mnc(central,status)
    if (status/=0) error stop 'mc2mnc failed'
    kappa=mnc2cum(raw,status)
    if (status/=0) error stop 'mnc2cum failed'
    recovered=cum2mc(kappa,status)
    if (status/=0) error stop 'cum2mc failed'
    if (maxval(abs(recovered-central))>1.0e-12_dp) error stop 'moment roundtrip failed'
    if (maxval(abs(kappa-[2.0_dp,4.0_dp,0.0_dp,0.0_dp]))>1.0e-12_dp) &
        error stop 'normal distribution cumulants incorrect'

    covariance=reshape([4.0_dp,3.0_dp,3.0_dp,9.0_dp],[2,2])
    correlation=cov2corr(covariance,standard_errors,status)
    if (status/=0) error stop 'cov2corr failed'
    if (abs(correlation(1,2)-0.5_dp)>1.0e-12_dp) error stop 'incorrect correlation'
    covariance=corr2cov(correlation,standard_errors,status)
    if (status/=0) error stop 'corr2cov failed'

    print '(A,4(F10.4,1X))', 'Raw moments: ',raw
    print '(A,4(F10.4,1X))', 'Cumulants:   ',kappa
    print '(A,F10.4)', 'Correlation: ',correlation(1,2)
    print '(A)', 'MOMENT HELPERS EXAMPLE PASSED'
end program moment_helpers_example
