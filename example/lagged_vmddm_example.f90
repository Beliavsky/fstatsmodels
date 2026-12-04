! SPDX-License-Identifier: MIT
program lagged_vmddm_example
    ! A multivariate zero-mean residual series with a single volatility direction.
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : lagged_vmddm_fit, lagged_vmddm_results, mdd_success
    use statsmodels_tsa, only : tsa_lagged_vmddm_fit => lagged_vmddm_fit
    use statsmodels_dist_dependence, only : dist_lagged_vmddm_fit => lagged_vmddm_fit
    implicit none
    integer, parameter :: n = 120
    real(dp) :: y(n,3), t
    integer :: i
    type(lagged_vmddm_results) :: fit, joint_fit, other
    do i=1,n
        t = sin(real(i,dp)*0.17_dp)*(1.0_dp+abs(cos(real(i,dp)*0.1_dp)))
        y(i,:) = [t,2.0_dp*t,-t]
    end do
    fit = lagged_vmddm_fit(y,4,rank_method='ratio',center=.true.)
    joint_fit = tsa_lagged_vmddm_fit(y,4,rank_method='regularized',joint=.true.,center=.true.)
    other = dist_lagged_vmddm_fit(y,4,n_components=1,center=.true.)
    if (fit%status /= mdd_success .or. joint_fit%status /= mdd_success .or. &
        other%status /= mdd_success) error stop 'lagged VMDDM estimation failed'
    if (fit%n_components /= 1 .or. joint_fit%n_components /= 1) error stop 'unexpected volatility rank'
    if (maxval(abs(fit%matrix-other%matrix)) > 1.0e-12_dp) error stop 'distance module export mismatch'
    if (maxval(abs(fit%remainder_scores)) > 1.0e-10_dp) error stop 'unexpected remainder'
    print *, 'Pairwise cumulative eigenvalues:',fit%eigenvalues
    print *, 'Joint-lag eigenvalues:',joint_fit%eigenvalues
    print *, 'Selected volatility rank:',fit%n_components
    print *, 'Leading loading:',fit%loadings(:,1)
    print *, 'Largest complementary score:',maxval(abs(fit%remainder_scores))
end program lagged_vmddm_example
