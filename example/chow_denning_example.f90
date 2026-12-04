! SPDX-License-Identifier: MIT
program chow_denning_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: chow_denning_test, chow_denning_results, lmd_success
    use statsmodels_tsa, only: tsa_chow_denning_test=>chow_denning_test
    implicit none
    integer, parameter :: n=180, horizons(*)=[2,4,8,16]
    real(dp) :: returns(n)
    type(chow_denning_results) :: fit, plain
    integer :: i
    ! Deterministic autocorrelated example data, not actual stock returns.
    returns(1)=0.0_dp
    do i=2,n
        returns(i)=0.6_dp*returns(i-1)+sin(real(i*i,dp))+0.2_dp*cos(0.71_dp*real(i,dp))
    end do
    fit=chow_denning_test(returns,horizons,nboot=999,seed=2026,wild='rademacher')
    if (fit%status/=lmd_success) error stop 'Chow-Denning test failed'
    plain=tsa_chow_denning_test(returns,horizons)
    if (plain%status/=lmd_success) error stop 'TSA joint test failed'
    if (abs(plain%statistic-fit%statistic)>1.0e-12_dp) error stop 'inconsistent umbrella results'
    print '(a,f12.6,a,es12.4)', 'Joint statistic: ',fit%statistic,' asymptotic p: ',fit%pvalue
    print '(a,f10.6,a,i0)', 'Bootstrap p: ',fit%bootstrap_pvalue,' valid draws: ',fit%nvalid
    print '(a)', ' Horizon     VR       Z       raw p       adjusted p    bootstrap adjusted p'
    do i=1,size(horizons)
        print '(i6,2f10.4,3es16.6)',fit%lags(i),fit%ratio(i),fit%zstat(i),fit%individual_pvalue(i), &
            fit%adjusted_pvalue(i),fit%bootstrap_adjusted_pvalue(i)
    end do
end program chow_denning_example
