! SPDX-License-Identifier: MIT
program outliers_influence_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results, ols_influence_results, &
        outlier_test_results, ols_influence, outlier_test
    implicit none
    integer, parameter :: dp=real64
    integer :: i,at
    real(dp) :: x(45,2),y(45)
    type(regression_results) :: fit
    type(ols_influence_results) :: infl
    type(outlier_test_results) :: tests
    do i=1,45
        x(i,:)=[1.0_dp,real(i,dp)/45.0_dp]
        y(i)=0.7_dp+1.9_dp*x(i,2)+0.12_dp*sin(4.0_dp*real(i,dp))
    end do
    y(32)=y(32)+1.8_dp
    fit=ols(y,x)
    if(fit%status/=0) error stop 'OLS fit failed'
    infl=ols_influence(fit)
    if(infl%status/=0) error stop 'Influence failed'
    tests=outlier_test(fit,method='bonf')
    if(tests%status/=0) error stop 'Outlier test failed'
    at=maxloc(infl%cooks_distance,dim=1)
    print '(a,i0,a,f10.5)', 'Largest Cook distance: row ',at,', D=',infl%cooks_distance(at)
    print '(a,f10.6)', 'Externally studentized residual: ',infl%resid_studentized_external(at)
    print '(a,es12.4)', 'Adjusted outlier p-value: ',tests%adjusted_pvalue(at)
    print '(a,f10.5)', 'PRESS sum of squares: ',infl%ess_press
end program outliers_influence_example
