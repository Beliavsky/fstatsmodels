program mddm_lag_selection_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : var_mddm_test, mddm_refit_results, mddm_select_lag, mddm_lag_selection, mdd_success
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: y(100,2)
    integer :: t
    type(mddm_refit_results) :: fit
    type(mddm_lag_selection) :: selected
    do t = 1,size(y,1)
        y(t,1) = sin(real(t,dp)*1.73_dp) + 0.4_dp*cos(real(t,dp)*0.42_dp)
        y(t,2) = cos(real(t,dp)*1.12_dp) + 0.2_dp*sin(real(t,dp)*0.77_dp)
    end do
    fit = var_mddm_test(y,lags=1,max_lag=8,joint=.false.,nresamples=199,seed=12345)
    selected = mddm_select_lag(fit,candidates=[1,2,4,8])
    if (selected%status /= mdd_success) error stop 'MDDM lag selection failed'
    print *, 'Selected lag and norm:', selected%selected_lag, selected%selected_norm
    print *, 'Global adjusted p-value:', selected%global_pvalue
    print *, 'Marginal p-values:', selected%pvalue
    print *, 'Simultaneously adjusted p-values:', selected%adjusted_pvalue
end program mddm_lag_selection_example
