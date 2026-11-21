! SPDX-License-Identifier: MIT
program acorr_lm_example
    !! Serial-correlation LM test using the umbrella statsmodels module.
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : acorr_lm, diagnostic_results, regression_results
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n = 120
    integer :: i
    real(dp) :: innovations(n), series(n)
    type(diagnostic_results) :: result
    type(regression_results) :: auxiliary

    do i=1,n
        innovations(i)=sin(0.17_dp*real(i*i,dp)) + 0.3_dp*cos(0.31_dp*real(i*i,dp))
        series(i)=innovations(i)
        if (i>1) series(i)=series(i)+0.45_dp*series(i-1)
    end do
    result=acorr_lm(series,nlags=4,auxiliary=auxiliary)
    if (result%status/=0) error stop 'acorr_lm failed: '//trim(result%message)
    print '(a,i0)', 'Lags tested: ',result%df
    print '(a,f12.6)', 'LM statistic: ',result%lm
    print '(a,es12.4)', 'LM p-value: ',result%lm_pvalue
    print '(a,es14.6)', 'F statistic: ',result%fvalue
    print '(a,es12.4)', 'F p-value: ',result%f_pvalue
    print '(a,i0)', 'Auxiliary regression observations: ',auxiliary%nobs
    result=acorr_lm(series,period=4,cov_type='HC3')
    if (result%status/=0) error stop 'Robust acorr_lm failed: '//trim(result%message)
    print '(a,f12.6)', 'HC3 Wald statistic: ',result%lm
end program acorr_lm_example
