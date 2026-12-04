! SPDX-License-Identifier: MIT
program lagged_mddm_test_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : lagged_mddm_test, lagged_mddm_test_results, mdd_success
    use statsmodels_tsa, only : tsa_test => lagged_mddm_test
    use statsmodels_dist_dependence, only : dist_test => lagged_mddm_test
    implicit none
    integer, parameter :: n = 160
    real(dp) :: y(n,2), e(n,2), fitted(n,2)
    integer :: i
    type(lagged_mddm_test_results) :: diagnostic, test, duplicate

    ! A deterministic series for illustrating the API. In practice supply
    ! fitted residuals from a time-series model, or errors from a known mean.
    do i = 1,n
        y(i,1) = sin(0.25_dp*i) + 0.4_dp*cos(1.97_dp*i)
        y(i,2) = cos(0.37_dp*i) + 0.2_dp*sin(2.31_dp*i)
    end do
    fitted = 0.0_dp
    fitted(2:,:) = 0.3_dp*y(:n-1,:)
    e = y-fitted

    ! Diagnostic statistics for externally estimated models; no uncorrected
    ! p-values are reported. Here fitted simply represents supplied means.
    diagnostic = lagged_mddm_test(y,e(2:,:),max_lag=3)
    if (diagnostic%status /= mdd_success) error stop 'diagnostic failed'
    print '(a,4f12.5)', 'Residual diagnostic (pair F/S, joint F/S): ', diagnostic%statistic

    ! Illustrative bootstrap under a *known* zero-mean null model. These
    ! deliberately predictable observations are not simulated under the null.
    test = tsa_test(y,y,max_lag=3,nresamples=199,seed=12345,known_mean=.true.)
    if (test%status /= mdd_success) error stop 'bootstrap failed'
    duplicate = dist_test(y,y,max_lag=3,nresamples=199,seed=12345,known_mean=.true.)
    if (duplicate%status /= mdd_success) error stop 'distance export failed'
    if (any(test%pvalue /= duplicate%pvalue)) error stop 'module export mismatch'
    print '(a,4f12.5)', 'Known-mean bootstrap p-values:            ',test%pvalue
end program lagged_mddm_test_example
