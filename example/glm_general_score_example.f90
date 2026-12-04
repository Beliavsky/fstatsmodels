! SPDX-License-Identifier: MIT
program glm_general_score_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_score_test_result, glm_score_test_general
    implicit none
    real(dp) :: y(10), x(10,1), extra(10,1), freq(10)
    type(glm_score_test_result) :: test
    y=[1.1_dp,1.4_dp,1.3_dp,1.7_dp,1.5_dp,2.0_dp,2.1_dp,2.3_dp,2.0_dp,2.7_dp]
    x(:,1)=[-0.9_dp,-0.7_dp,-0.5_dp,-0.3_dp,-0.1_dp,0.1_dp,0.3_dp,0.5_dp,0.7_dp,0.9_dp]
    extra(:,1)=x(:,1)**2
    freq=[1.0_dp,2.0_dp,1.0_dp,1.0_dp,0.5_dp,1.0_dp,1.0_dp,1.5_dp,1.0_dp,2.0_dp]
    test=glm_score_test_general(y,x,extra,'gamma','log',add_intercept=.true., &
        freq_weights=freq,cov_type='HC0',observed=.true.)
    if (test%status/=0) then
        print *, trim(test%message)
        error stop 'GLM score test failed'
    end if
    print '(a,f12.6)', 'Score statistic: ',test%statistic
    print '(a,i0)', 'Degrees of freedom: ',test%df
    print '(a,f12.6)', 'P-value: ',test%pvalue
end program glm_general_score_example
