! SPDX-License-Identifier: MIT
! Demonstrate diagnostics, linear restrictions and two canonical GLM families.
program diagnostics_glm
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results, hypothesis_results, diagnostic_results, &
        het_breuschpagan, acorr_breusch_godfrey, glm_binomial, glm_poisson, glm_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=72
    real(dp) :: x(n,1), y(n), binary(n), counts(n), t
    integer :: i
    type(regression_results) :: fit
    type(hypothesis_results) :: ttest
    type(diagnostic_results) :: bp, bg
    type(glm_results) :: model

    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(t/10.0_dp)+t/50.0_dp
        y(i)=1.3_dp+0.4_dp*x(i,1)+0.08_dp*sin(2.3_dp*t)
        binary(i)=merge(1.0_dp,0.0_dp,sin(2.1_dp*t)+0.3_dp*cos(0.17_dp*t) &
                     < 0.12_dp+0.2_dp*x(i,1))
        counts(i)=real(mod(i*7,4),dp)
        if (x(i,1)>1.0_dp) counts(i)=counts(i)+1.0_dp
    end do

    fit=ols(y,x,add_intercept=.true.,cov_type='HC3')
    if (fit%status/=0) error stop 'OLS failed'
    ttest=fit%t_test([0.0_dp,1.0_dp],q=0.4_dp)
    print '(a,f9.5,a,es12.4)', 'OLS slope = ',fit%params(2),', H0(slope=0.4), p = ',ttest%pvalue
    bp=het_breuschpagan(fit%resid,fit%exog)
    bg=acorr_breusch_godfrey(fit,2)
    if (bp%status/=0 .or. bg%status/=0) error stop 'Diagnostics failed'
    print '(a,es12.4)', 'Breusch-Pagan p = ',bp%lm_pvalue
    print '(a,es12.4)', 'Breusch-Godfrey p = ',bg%lm_pvalue

    model=glm_binomial(binary,x,add_intercept=.true.)
    if (model%status/=0) error stop 'Logit failed'
    print '(a,2f10.5)', 'Binomial-logit coefficients:',model%params
    model=glm_poisson(counts,x,add_intercept=.true.)
    if (model%status/=0) error stop 'Poisson failed'
    print '(a,2f10.5)', 'Poisson-log coefficients:  ',model%params
end program diagnostics_glm
