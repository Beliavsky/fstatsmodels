! SPDX-License-Identifier: MIT
program kernel_regression_significance_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : test_regcoef, test_regcoef_c, test_regcoef_d, regcoef_results
    implicit none
    integer, parameter :: n=90
    real(dp) :: x(n,3),y(n),h(3)
    integer :: i,j
    type(regcoef_results) :: a,b,c
    ! Nonlinear response, relevant continuous and unordered predictors, irrelevant ordered predictor.
    do i=1,n
        x(i,1)=2.0_dp*real(mod(37*i,91),dp)/90.0_dp-1.0_dp
        x(i,2)=10.0_dp+5.0_dp*real(mod(7*i,3),dp)
        x(i,3)=real(mod(11*i+i/3,4),dp)
        y(i)=2.0_dp*sin(2.0_dp*x(i,1))+0.25_dp*(x(i,2)-10.0_dp)+0.25_dp*sin(real(23*i,dp))
    end do
    h=[0.35_dp,0.15_dp,0.45_dp]
    a=test_regcoef_c(y,x,[1],h,'cuo',nboot=199,seed=23)
    b=test_regcoef_d(y,x,2,h,'cuo',nboot=199,seed=23)
    c=test_regcoef(y,x,[1,2],h,'cuo',nboot=199,seed=23,pivot=.true.)
    if (a%status/=0 .or. b%status/=0 .or. c%status/=0) error stop 'kernel significance fit failed'
    print '(a,f12.6,a,f8.4)', 'Continuous: ',a%statistic,' p = ',a%pvalue
    print '(a,f12.6,a,f8.4)', 'Categorical: ',b%statistic,' p = ',b%pvalue
    print '(a,f12.6,a,f8.4)', 'Joint studentized: ',c%statistic,' p = ',c%pvalue
    print '(a)', 'Category contrasts against the smallest observed level:'
    do j=1,b%ncontrasts
        print '(f7.1,a,f7.1,a,f12.6)',b%component_level(j),' vs ',b%reference_level(j), &
            ' mean squared difference = ',b%component_statistics(j)
    end do
end program kernel_regression_significance_example
