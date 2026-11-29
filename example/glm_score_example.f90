! SPDX-License-Identifier: MIT
program glm_score_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: glm_score_test, glm_score_test_constrained, glm_score_test_result
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: y(12),x(12,2),z(12,1),r(1,2),q(1)
    type(glm_score_test_result) :: test
    integer :: i
    x(:,1)=1.0_dp
    x(:,2)=[(real(i-6,dp)/4.0_dp,i=1,12)]
    z(:,1)=x(:,2)**2
    y=[1.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp,1.0_dp,4.0_dp,2.0_dp,5.0_dp,3.0_dp,6.0_dp,7.0_dp]
    test=glm_score_test(y,x,z,'poisson',cov_type='HC0')
    if (test%status/=0) error stop test%message
    print *, 'Omitted quadratic predictor:',test%statistic,test%df,test%pvalue
    r(1,:)=[0.0_dp,1.0_dp];q=0.0_dp
    test=glm_score_test_constrained(y,x,r,q,'poisson')
    if (test%status/=0) error stop test%message
    print *, 'Zero slope:',test%statistic,test%df,test%pvalue
end program
