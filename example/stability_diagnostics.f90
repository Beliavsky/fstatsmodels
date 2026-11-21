! SPDX-License-Identifier: MIT
program stability_diagnostics
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results, cusum_results, hansen_results, &
        hypothesis_results, breaks_cusumolsresid, breaks_hansen, linear_reset
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: y(100),x(100,2),t
    type(regression_results) :: fit
    type(cusum_results) :: c
    type(hansen_results) :: h
    type(hypothesis_results) :: r
    integer :: i
    do i=1,100
        t=real(i,dp)/100.0_dp
        x(i,:)=[1.0_dp,t]
        y(i)=0.3_dp+2.0_dp*t+0.12_dp*sin(real(i,dp)*1.7_dp)+0.6_dp*t**2
    end do
    fit=ols(y,x)
    if (fit%status/=0) error stop 'OLS fit failed'
    c=breaks_cusumolsresid(fit%resid,fit%rank)
    h=breaks_hansen(fit)
    r=linear_reset(fit,power=3,test_type='fitted',use_f=.true.)
    if (c%status/=0 .or. h%status/=0 .or. r%status/=0) error stop 'Diagnostic failed'
    print '(a,f12.6,a,f12.6)', 'CUSUM statistic: ',c%statistic,', p: ',c%pvalue
    print '(a,f12.6)', 'Hansen statistic: ',h%statistic
    print '(a,f12.6,a,f12.6)', 'RESET F: ',r%statistic,', p: ',r%pvalue
end program stability_diagnostics
