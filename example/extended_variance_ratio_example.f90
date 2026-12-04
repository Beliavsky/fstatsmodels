! SPDX-License-Identifier: MIT
program extended_variance_ratio_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : wright_variance_ratio_test, wright_vr_results, lmd_success
    use statsmodels_tsa, only : automatic_variance_ratio_test, automatic_vr_results
    implicit none
    real(dp) :: x(150)
    type(wright_vr_results) :: r
    type(automatic_vr_results) :: a
    integer :: i
    ! Deterministic illustrative increments with some serial dependence.
    do i=1,size(x)
        x(i)=sin(real(i,dp)*1.721_dp)+0.4_dp*cos(real(i,dp)*0.131_dp)
    end do
    r=wright_variance_ratio_test(x,[2,4,8],method='r2',nsim=999,seed=327)
    if (r%status/=lmd_success) error stop 'Wright test failed'
    print '(a,3f10.4)', 'Wright R2 statistics: ',r%zstat
    print '(a,f10.4)', 'Joint simulated p-value: ',r%pvalue
    a=automatic_variance_ratio_test(x,nboot=399,seed=327)
    if (a%status/=lmd_success) error stop 'Automatic VR failed'
    print '(a,f10.4)', 'Automatic bandwidth: ',a%bandwidth
    print '(a,f10.4)', 'AVR statistic: ',a%statistic
    print '(a,f10.4)', 'Wild-bootstrap p-value: ',a%bootstrap_pvalue
end program extended_variance_ratio_example
