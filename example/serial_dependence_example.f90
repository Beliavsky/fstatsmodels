! SPDX-License-Identifier: MIT
program serial_dependence_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : automatic_portmanteau_test, automatic_portmanteau_results
    use statsmodels_tsa, only : generalized_spectral_test, generalized_spectral_results, lmd_success
    implicit none
    type(automatic_portmanteau_results) :: aq
    type(generalized_spectral_results) :: gs
    integer, parameter :: n=120
    real(dp) :: x(n), z(n)
    integer :: i
    ! Deterministic example with serially predictable observations.
    do i=1,n
        z(i)=sin(2.13_dp*real(i,dp))+0.35_dp*cos(0.97_dp*real(i,dp))
    end do
    x(1)=z(1)
    do i=2,n
        x(i)=0.7_dp*x(i-1)+z(i)
    end do
    aq=automatic_portmanteau_test(x,max_lag=10)
    if (aq%status/=lmd_success) error stop 'Automatic portmanteau test failed'
    gs=generalized_spectral_test(x,nboot=199,seed=12345)
    if (gs%status/=lmd_success) error stop 'Generalized spectral test failed'
    print '(a,i0)', 'Selected lag: ',aq%lag
    print '(a,f12.6,a,f12.6)', 'AQ = ',aq%statistic,', p = ',aq%pvalue
    print '(a,f12.6,a,f12.6)', 'GS = ',gs%statistic,', bootstrap p = ',gs%pvalue
end program serial_dependence_example
