program mddm_rank_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : lagged_mddm_rank_fit, mddm_rank_results, mdd_success, mddm_select_rank, mddm_rank_selection
    use statsmodels_tsa, only : tsa_rank_fit => lagged_mddm_rank_fit
    use statsmodels_dist_dependence, only : distance_select => mddm_select_rank
    implicit none
    integer, parameter :: dp = real64, n = 80
    real(dp) :: y(n,3), signal
    integer :: i
    type(mddm_rank_results) :: f, g
    type(mddm_rank_selection) :: s
    do i = 1,n
        signal = sin(0.13_dp*real(i,dp)) + 0.3_dp*cos(0.37_dp*real(i,dp))
        y(i,:) = signal*[1.0_dp,2.0_dp,-1.0_dp]
    end do
    f = lagged_mddm_rank_fit(y, max_lag=3, max_rank=2, method='regularized', &
                            ridge=0.01_dp, nboot=99, block_length=12, seed=12345)
    if (f%status /= mdd_success) error stop 'Rank estimation failed'
    print *, 'Relative eigenvalues:', f%selection%relative_eigenvalues
    print *, 'Point rank:', f%point_rank
    print *, 'Bootstrap mode:', f%bootstrap_mode
    print *, 'Rank frequencies (0 to 3):', f%bootstrap_frequency
    print *, 'Selected loadings:', f%fit%loadings
    print *, 'Maximum complementary score:', maxval(abs(f%fit%remainder_scores))
    if (f%selected_rank /= 1 .or. f%bootstrap_mode /= 1) error stop 'Unexpected rank'
    ! Check both other public module paths and the standalone rank selection API.
    g = tsa_rank_fit(y,3,method='regularized',ridge=0.01_dp)
    s = distance_select(g%fit%scaled_eigenvalues,method='regularized',ridge=0.01_dp)
    if (g%status /= mdd_success .or. s%status /= mdd_success) error stop 'Reexport failed'
    if (g%point_rank /= f%point_rank .or. s%rank /= f%point_rank) error stop 'Reexport discrepancy'
    s = mddm_select_rank(f%fit%scaled_eigenvalues)
    if (s%status /= mdd_success .or. s%rank /= 1) error stop 'Standalone ratio selection failed'
end program mddm_rank_example
