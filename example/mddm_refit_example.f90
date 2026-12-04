! SPDX-License-Identifier: MIT
program mddm_refit_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : var_fit, var_results, var_mddm_test, mddm_refit_results, mdd_success
    use statsmodels_tsa, only : tsa_refit => mddm_refit_test
    use statsmodels_dist_dependence, only : dist_test => var_mddm_test
    implicit none
    integer, parameter :: n=120
    real(dp) :: y(n,2)
    type(var_results) :: model
    type(mddm_refit_results) :: fit, duplicate
    integer :: i
    ! Deterministic illustration with nonlinear dependence; not a null sample.
    y(1,:)=[0.1_dp,-0.3_dp]
    do i=2,n
        y(i,1)=0.2_dp*y(i-1,1)+0.4_dp*y(i-1,2)**2+sin(1.71_dp*i)
        y(i,2)=0.3_dp*y(i-1,2)+0.2_dp*y(i-1,1)+cos(2.41_dp*i)
    end do
    model=var_fit(y,1)
    if (model%status/=0) error stop 'VAR fit failed'
    fit=var_mddm_test(y,lags=1,max_lag=3,nresamples=199,seed=12345,wild='mammen')
    if (fit%status/=mdd_success) error stop 'MDH bootstrap failed'
    if (maxval(abs(model%resid-fit%residuals))>1.0e-10_dp) error stop 'VAR residual mismatch'
    duplicate=tsa_refit(y,model%design,max_lag=3,nresamples=199,seed=12345,wild='mammen')
    if (duplicate%status/=mdd_success) error stop 'TSA export failed'
    if (any(fit%scaled_draws/=duplicate%scaled_draws)) error stop 'fixed design mismatch'
    duplicate=dist_test(y,1,3,nresamples=199,seed=12345,wild='mammen')
    if (duplicate%status/=mdd_success) error stop 'distance export failed'
    if (any(fit%pvalue/=duplicate%pvalue)) error stop 'public export mismatch'
    print '(a,4f12.5)', 'Statistics (pair F/S, joint F/S): ',fit%statistic
    print '(a,4f12.5)', 'Refitted bootstrap p-values:      ',fit%pvalue
    print '(a,i0,a,i0)', 'Design rank: ',fit%design_rank,', completed refits: ',fit%completed_refits
end program mddm_refit_example
