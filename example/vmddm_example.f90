! SPDX-License-Identifier: MIT
program vmddm_example
    ! Both marginal conditional variances are constant, but the conditional
    ! covariance changes sign. VMDDM detects this cross-covariance dependence.
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : vmddm_fit, vmddm_results, mdd_success
    use statsmodels_tsa, only : tsa_vmddm_fit => vmddm_fit
    use statsmodels_dist_dependence, only : dist_vmddm_fit => vmddm_fit
    implicit none
    real(dp) :: x(8), y(8,2)
    type(vmddm_results) :: fit, other
    x = [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp]
    y(:,1) = [1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp]
    y(:,2) = y(:,1)
    y(5:,2) = -y(5:,2)
    fit = vmddm_fit(x, y, n_components=2)
    if (fit%status /= mdd_success) error stop 'VMDDM estimation failed'
    other = tsa_vmddm_fit(x, y)
    if (other%status /= mdd_success) error stop 'TSA VMDDM export failed'
    if (maxval(abs(fit%matrix-other%matrix)) > 1.0e-12_dp) error stop 'TSA export mismatch'
    other = dist_vmddm_fit(x, y)
    if (other%status /= mdd_success) error stop 'Distance dependence VMDDM export failed'
    if (maxval(abs(fit%matrix-other%matrix)) > 1.0e-12_dp) error stop 'Distance export mismatch'
    print '(a)', 'Volatility martingale difference divergence matrix:'
    print '(2f12.6)', transpose(fit%matrix)
    print '(a,2f12.6)', 'Eigenvalues: ', fit%eigenvalues
    print '(a,i0)', 'Numerical rank: ', fit%rank
end program vmddm_example
