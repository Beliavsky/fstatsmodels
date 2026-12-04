! SPDX-License-Identifier: MIT
program mddm_test_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : mddm_test, mddm_test_results, mdd_success
    use statsmodels_tsa, only : tsa_test => mddm_test
    use statsmodels_dist_dependence, only : dist_test => mddm_test
    implicit none
    integer, parameter :: n=121
    real(dp) :: x(n), y(n,2)
    type(mddm_test_results) :: fit, other
    integer :: i
    do i=1,n
        x(i)=real(i-61,dp)/60.0_dp
    end do
    y(:,1)=x*x+0.05_dp*sin(29.0_dp*x)
    y(:,2)=0.2_dp*cos(31.0_dp*x)
    fit=mddm_test(x,y,nresamples=199,seed=12345,wild='mammen')
    if (fit%status/=mdd_success) error stop 'MDDM test failed'
    print *, 'Trace, Frobenius, spectral statistics:',fit%statistic
    print *, 'Bootstrap p-values:',fit%pvalue
    if (any(fit%pvalue>=0.05_dp)) error stop 'Expected detectable nonlinear dependence'
    other=tsa_test(x,y,nresamples=199,seed=12345,wild='mammen')
    if (other%status/=mdd_success) error stop 'TSA export failed'
    if (any(other%pvalue/=fit%pvalue)) error stop 'TSA export mismatch'
    other=dist_test(x,y,nresamples=199,seed=12345,wild='mammen')
    if (other%status/=mdd_success) error stop 'Distance export failed'
    if (any(other%pvalue/=fit%pvalue)) error stop 'Distance export mismatch'
end program mddm_test_example
