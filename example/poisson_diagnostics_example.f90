program poisson_diagnostics_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_poisson, glm_results, test_poisson_dispersion, test_poisson_zeros, &
        test_poisson_zeroinflation_broek, test_poisson_zeroinflation_jh, &
        poisson_dispersion_results, poisson_zero_test_result, poisson_inflation_test_result
    implicit none
    real(dp) :: y(20),x(20,2)
    type(glm_results) :: fit
    type(poisson_dispersion_results) :: dispersion
    type(poisson_zero_test_result) :: zeros,broek
    type(poisson_inflation_test_result) :: jh
    integer :: i
    y=[0,0,1,0,2,3,0,1,2,5,0,0,3,1,0,4,2,0,6,4]
    x(:,1)=1.0_dp
    do i=1,size(y)
        x(i,2)=real(i-1,dp)/real(size(y)-1,dp)
    end do
    fit=glm_poisson(y,x)
    if (fit%status/=0) error stop 'Poisson fit failed'
    dispersion=test_poisson_dispersion(y,fit%fittedvalues)
    zeros=test_poisson_zeros(y,fit%fittedvalues,x)
    broek=test_poisson_zeroinflation_broek(y,fit%fittedvalues)
    jh=test_poisson_zeroinflation_jh(y,fit%fittedvalues,x,exog_infl=x)
    if (dispersion%status/=0.or.zeros%status/=0.or.broek%status/=0.or.jh%status/=0) error stop 'Diagnostics failed'
    print '(a12,2a14)', 'Method','Statistic','P-value'
    do i=1,7
        print '(a12,2f14.6)',dispersion%method(i),dispersion%statistic(i),dispersion%pvalue(i)
    end do
    print '(a12,2f14.6)','Zero count',zeros%statistic,zeros%pvalue
    print '(a12,2f14.6)','van den Broek',broek%statistic,broek%pvalue
    print '(a12,2f14.6)','JH chi-square',jh%statistic,jh%pvalue
end program
