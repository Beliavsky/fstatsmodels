! SPDX-License-Identifier: MIT
program dominguez_lobato_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : dominguez_lobato_test, dominguez_lobato_results
    use statsmodels_tsa, only : dl_test => dominguez_lobato_test, lmd_success
    implicit none
    integer, parameter :: n=240
    real(dp) :: x(n), z(n)
    type(dominguez_lobato_results) :: one, two
    integer :: i
    ! Deterministic series with nonlinear joint-lag predictability.
    do i=1,n
        z(i)=0.4_dp*sin(2.13_dp*real(i,dp))+0.25_dp*cos(0.97_dp*real(i,dp))
    end do
    x(:2)=z(:2)
    do i=3,n
        x(i)=z(i)+0.7_dp*sign(1.0_dp,x(i-1))*sign(1.0_dp,x(i-2))
    end do
    one=dominguez_lobato_test(x,lags=1,nboot=999,seed=12345)
    two=dl_test(x,lags=2,nboot=999,seed=12345)
    if (one%status/=lmd_success.or.two%status/=lmd_success) error stop 'Integrated conditional mean test failed'
    print '(a)', 'Lag count   CvM statistic    CvM p-value     KS statistic     KS p-value'
    print '(i9,4f16.6)', one%lags,one%cvm,one%cvm_pvalue,one%ks,one%ks_pvalue
    print '(i9,4f16.6)', two%lags,two%cvm,two%cvm_pvalue,two%ks,two%ks_pvalue
end program dominguez_lobato_example
