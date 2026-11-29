! SPDX-License-Identifier: MIT
program emplike_aft_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: el_aft_fit, el_aft_test, empirical_likelihood_aft_result, &
        empirical_likelihood_aft_test_result
    implicit none
    real(dp) :: y(12),x(12,2)
    integer :: event(12)
    type(empirical_likelihood_aft_result) :: fit
    type(empirical_likelihood_aft_test_result) :: test
    ! The response could be log survival time. Include the intercept explicitly.
    y=[1.1_dp,0.8_dp,1.6_dp,1.2_dp,1.5_dp,0.9_dp,2.0_dp,1.4_dp,1.1_dp,2.2_dp,1.7_dp,1.9_dp]
    x(:,1)=1.0_dp
    x(:,2)=[0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp,0.0_dp,0.0_dp]
    event=[1,0,1,1,1,1,0,1,1,1,0,1]
    fit=el_aft_fit(y,x,event)
    if (fit%status/=0) error stop 'AFT fit failed'
    test=el_aft_test(y,x,event,[0.0_dp],param_nums=[2])
    if (test%status/=0) error stop 'AFT coefficient test failed'
    print *, 'KM-weighted regression coefficients: ',fit%params
    print *, 'Effective failures: ',fit%n_events
    print *, 'Forced event (0 means none): ',fit%forced_event
    print *, 'Profile LR test of zero slope: ',test%statistic,test%pvalue
    print *, 'Restricted regression coefficients: ',test%params
end program emplike_aft_example
