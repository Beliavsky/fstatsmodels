program arma_simulation_example
    !! Simulate a simple ARMA(1,1) with supplied innovations and inspect its spectrum.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : arma_generate_sample, arma_periodogram
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: generated(:), frequencies(:), spectrum(:)
    integer :: status

    generated=arma_generate_sample([1.0_dp,-0.65_dp],[1.0_dp,0.35_dp],8, &
                                   burnin=2,innovations=[1.0_dp,0.5_dp,-1.0_dp, &
                                   0.4_dp,0.3_dp,-0.2_dp,0.2_dp,0.0_dp,0.6_dp,-0.4_dp],status=status)
    if (status/=0) error stop 'ARMA simulation failed'
    call arma_periodogram([1.0_dp,-0.65_dp],[1.0_dp,0.35_dp], &
                          frequencies, spectrum,worn=8,status=status)
    if (status/=0) error stop 'ARMA periodogram failed'
    print '(a,*(f9.5,1x))', 'ARMA sample:', generated
    print '(a,*(f9.5,1x))', 'Frequencies:', frequencies
    print '(a,*(f9.5,1x))', 'Spectrum:', spectrum
end program arma_simulation_example
