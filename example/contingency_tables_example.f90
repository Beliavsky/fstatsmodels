! SPDX-License-Identifier: MIT
! Independent and stratified categorical associations with the public API.
program contingency_tables_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : table2x2, stratified_table, mcnemar, cochrans_q, &
        table2x2_results, stratified_table_results, contingency_test_results
    implicit none
    integer, parameter :: dp=real64
    type(table2x2_results) :: single
    type(stratified_table_results) :: pooled
    type(contingency_test_results) :: matched, repeated
    real(dp) :: groups(2,2,3)
    real(dp) :: observations(6,3)
    single=table2x2(reshape([35.0_dp,25.0_dp,21.0_dp,58.0_dp],[2,2]))
    if (single%status/=0) error stop 'Table2x2 failed'
    print '(A,F10.5,A,2F10.5)', 'Single OR: ', single%oddsratio, ' 95% CI:',single%oddsratio_confint
    groups(:,:,1)=reshape([10.0_dp,17.0_dp,11.0_dp,28.0_dp],[2,2])
    groups(:,:,2)=reshape([20.0_dp,10.0_dp,14.0_dp,22.0_dp],[2,2])
    groups(:,:,3)=reshape([8.0_dp,19.0_dp,22.0_dp,32.0_dp],[2,2])
    pooled=stratified_table(groups)
    if (pooled%status/=0) error stop 'StratifiedTable failed'
    print '(A,F10.5,A,F10.5)', 'MH pooled OR: ',pooled%oddsratio_pooled, &
        '  p(OR=1): ',pooled%null_odds_pvalue
    print '(A,F10.5,A,F10.5)', 'Breslow-Day p: ',pooled%equal_odds_pvalue, &
        '  Tarone p: ',pooled%tarone_pvalue
    matched=mcnemar(reshape([12.0_dp,3.0_dp,11.0_dp,22.0_dp],[2,2]))
    if (matched%status/=0) error stop 'McNemar failed'
    print '(A,F10.5)', 'Exact McNemar p: ',matched%pvalue
    observations=reshape([1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp, &
        1.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp,1.0_dp, &
        1.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp],[6,3])
    repeated=cochrans_q(observations)
    if (repeated%status/=0) error stop 'Cochran Q failed'
    print '(A,F10.5,A,F10.5)', 'Cochran Q: ',repeated%statistic,'  p: ',repeated%pvalue
end program contingency_tables_example
