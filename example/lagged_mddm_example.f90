program lagged_mddm_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : lagged_mddm_fit, lagged_mddm_results, mdd_success
    use statsmodels_tsa, only : tsa_lagged_mddm_fit => lagged_mddm_fit
    implicit none
    integer, parameter :: dp = real64, n = 160
    real(dp) :: y(n,3), t
    integer :: i
    type(lagged_mddm_results) :: fit, joint_fit
    do i = 1,n
        t = sin(real(i,dp)*0.17_dp)+0.2_dp*cos(real(i,dp)*0.31_dp)
        y(i,:) = [t,2.0_dp*t,-t]
    end do
    fit = lagged_mddm_fit(y,max_lag=4,n_components=1)
    joint_fit = tsa_lagged_mddm_fit(y,max_lag=4,n_components=1,joint=.true.)
    if (fit%status /= mdd_success .or. joint_fit%status /= mdd_success) error stop 'MDDM fit failed'
    print *, 'Pairwise eigenvalues:', fit%eigenvalues
    print *, 'Joint eigenvalues:', joint_fit%eigenvalues
    print *, 'Leading direction:', fit%loadings(:,1)
    print *, 'First retained score:', fit%scores(1,1)
    print *, 'Largest complementary score:', maxval(abs(fit%remainder_scores))
    if (fit%rank /= 1 .or. joint_fit%rank /= 1) error stop 'unexpected rank'
    if (maxval(abs(fit%remainder_scores)) > 1.0e-10_dp) error stop 'unexpected remainder'
end program lagged_mddm_example
