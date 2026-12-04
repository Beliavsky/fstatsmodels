! SPDX-License-Identifier: MIT
program linmdd_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : linmdd_test, linmdd_test_results, mdd_success
    use statsmodels_tsa, only : tsa_test => linmdd_test
    use statsmodels_dist_dependence, only : dist_test => linmdd_test
    implicit none
    integer, parameter :: n=121
    real(dp) :: x(n), y(n,2), z(n,2)
    type(linmdd_test_results) :: fit, other, perm
    integer :: i
    ! Deterministic illustrative data, not a Monte Carlo size experiment.
    do i=1,n
        x(i)=real(i-61,dp)/60.0_dp
    end do
    z(:,1)=sin(13.0_dp*x)+0.3_dp*x
    z(:,2)=cos(11.0_dp*x)
    y(:,1)=2.0_dp*z(:,1)-z(:,2)+x*x+0.05_dp*sin(29.0_dp*x)
    y(:,2)=-z(:,1)+0.5_dp*sin(6.0_dp*x)+0.05_dp*cos(31.0_dp*x)
    fit=linmdd_test(x,y,z,nresamples=199,seed=12345,wild='mammen')
    if (fit%status/=mdd_success) error stop 'LinMDD failed'
    print *, 'Control design rank, residual df:',fit%control_rank,fit%residual_df
    print *, 'n MDD^2:',fit%statistic
    print *, 'Refitted wild-bootstrap p-value:',fit%pvalue
    if (fit%pvalue>=0.05_dp) error stop 'Expected detectable nonlinear dependence'
    ! Paper-style permutation; valid calibration needs suitable exchangeability.
    perm=linmdd_test(x,y,z,nresamples=199,seed=12345,method='permutation')
    if (perm%status/=mdd_success) error stop 'LinMDD permutation failed'
    print *, 'X-only permutation p-value (illustrative):',perm%pvalue
    other=tsa_test(x,y,z,nresamples=199,seed=12345,wild='mammen')
    if (other%status/=mdd_success) error stop 'TSA export failed'
    if (other%pvalue/=fit%pvalue) error stop 'TSA export mismatch'
    other=dist_test(x,y,z,nresamples=199,seed=12345,wild='mammen')
    if (other%status/=mdd_success) error stop 'Distance export failed'
    if (other%pvalue/=fit%pvalue) error stop 'Distance export mismatch'
end program linmdd_example
