program glm_score_methods_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_power_results, glm_general_constrained_results, glm_score_test_result, &
        glm_gamma, glm_fit_constrained_general
    implicit none
    real(dp) :: x(12,2), extra(12,1), y(12), r(1,2), q(1)
    type(glm_power_results) :: fit
    type(glm_general_constrained_results) :: restricted
    type(glm_score_test_result) :: test
    integer :: i
    x(:,1)=1.0_dp
    do i=1,12
        x(i,2)=real(i-6,dp)/6.0_dp
        extra(i,1)=x(i,2)**2
    end do
    y=exp(0.4_dp+0.2_dp*x(:,2)+0.08_dp*extra(:,1)) * &
        [1.01_dp,0.97_dp,1.04_dp,0.93_dp,1.03_dp,0.96_dp,1.02_dp,0.98_dp,1.05_dp,0.95_dp,1.02_dp,1.01_dp]
    fit=glm_gamma(y,x,link='log')
    if(fit%status/=0) error stop 'Gamma GLM failed'
    test=fit%score_test(extra,observed=.false.,hypothesis='separate')
    if(test%status/=0) error stop 'Separate score test failed'
    print *, 'Component score z values:',test%separate_statistic
    test=fit%score_test(extra,cov_type='HC0')
    if(test%status/=0) error stop 'Joint HC0 test failed'
    print *, 'Joint added-regressor chi-square, p:',test%statistic,test%pvalue
    r(1,:)=[0.0_dp,1.0_dp]; q=[0.15_dp]
    restricted=glm_fit_constrained_general(y,x,r,q,family='gamma',link='log',lr_test=.false.)
    if(restricted%status/=0) error stop 'Restricted fit failed'
    test=restricted%score_test(observed=.false.)
    if(test%status/=0) error stop 'Restricted score test failed'
    print *, 'Restriction chi-square, p:',test%statistic,test%pvalue
end program
