! SPDX-License-Identifier: MIT
program cuc_example
    ! Estimate conditionally uncorrelated components of mixed volatility series.
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : cuc_fit, cuc_results, mdd_success
    use statsmodels_tsa, only : tsa_cuc_fit => cuc_fit
    use statsmodels_dist_dependence, only : lagged_vecvmddm_fit, vecvmddm_results
    implicit none
    integer, parameter :: n = 400
    real(dp) :: residuals(n,2), a(n,2), volatility(2), e(2), reconstructed(n,2), mixing(2,2)
    integer :: i, seed
    type(cuc_results) :: fit, other
    type(vecvmddm_results) :: vecfit
    ! A deterministic pseudo-random two-factor ARCH simulation.
    seed = 12345
    volatility = 1.0_dp
    do i=1,n
        e(1) = (2.0_dp*uniform()-1.0_dp)*sqrt(3.0_dp)
        e(2) = (2.0_dp*uniform()-1.0_dp)*sqrt(3.0_dp)
        a(i,:) = sqrt(volatility)*e
        volatility = [0.2_dp,0.6_dp]+[0.8_dp,0.4_dp]*a(i,:)**2
    end do
    mixing = reshape([1.0_dp,0.5_dp,0.7_dp,1.0_dp],[2,2])
    residuals = matmul(a,mixing)
    fit = cuc_fit(residuals,max_lag=3)
    other = tsa_cuc_fit(residuals,max_lag=3)
    if (fit%status /= mdd_success .or. other%status /= mdd_success) error stop 'CUC estimation failed'
    if (.not.fit%converged) error stop 'CUC did not converge'
    if (maxval(abs(fit%scores-other%scores)) > 1.0e-12_dp) error stop 'TSA export mismatch'
    vecfit = lagged_vecvmddm_fit(fit%whitened,max_lag=3)
    if (vecfit%status /= mdd_success) error stop 'vecVMDDM estimation failed'
    if (maxval(abs(vecfit%matrix-fit%divergence%matrix)) > 1.0e-12_dp) error stop 'distance export mismatch'
    reconstructed = matmul(fit%scores,fit%mixing)+spread(fit%location,1,n)
    if (maxval(abs(residuals-reconstructed)) > 1.0e-10_dp) error stop 'reconstruction failed'
    print *, 'CUC objective before rotation:',fit%initial_objective
    print *, 'CUC objective after rotation: ',fit%objective
    print *, 'Fraction of remaining off-diagonal divergence:',fit%offdiag_fraction
    print *, 'Unmixing matrix (columns define components):'
    print *, fit%unmixing(1,:)
    print *, fit%unmixing(2,:)
    print *, 'Reconstruction error:',maxval(abs(residuals-reconstructed))
contains
    real(dp) function uniform() result(u)
        ! Park-Miller generator with Schrage's overflow-safe update.
        integer :: k
        k = seed/127773
        seed = 16807*(seed-k*127773)-2836*k
        if (seed <= 0) seed = seed+2147483647
        u = real(seed,dp)/2147483647.0_dp
    end function uniform
end program cuc_example
