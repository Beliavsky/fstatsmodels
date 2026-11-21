! SPDX-License-Identifier: MIT
program breakvar_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : breakvar_heteroskedasticity_test, breakvar_results, breakvar_matrix_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: residuals(12), matrix(12,2)
    integer :: i
    type(breakvar_results) :: result
    type(breakvar_matrix_results) :: multivariate
    do i=1,12
        residuals(i)=sin(0.8_dp*real(i,dp))
    end do
    residuals(7:12)=2.0_dp*residuals(7:12)
    result=breakvar_heteroskedasticity_test(residuals,subset_length=0.3333333333333333_dp, &
        alternative='increasing',use_f=.true.)
    if (result%status/=0) error stop trim(result%message)
    print '(a,f12.6,a,f12.6)', 'Variance break F H = ',result%statistic, &
        ', p-value = ',result%pvalue
    matrix(:,1)=residuals
    matrix(:,2)=residuals(12:1:-1)
    multivariate=breakvar_heteroskedasticity_test(matrix,subset_length=4, &
        alternative='two-sided',use_f=.false.)
    if (multivariate%status/=0) error stop trim(multivariate%message)
    print '(a,2f12.6)', 'Two chi-square approximation statistics:',multivariate%statistic
    print '(a,2f12.6)', 'P-values:',multivariate%pvalue
end program breakvar_example
