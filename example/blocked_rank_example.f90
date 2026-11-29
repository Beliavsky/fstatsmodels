! SPDX-License-Identifier: MIT
program blocked_rank_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : friedman_test, quade_test, skillings_mack, blocked_rank_posthoc, &
        blocked_rank_results, blocked_posthoc_results, blocked_rank_success
    implicit none
    real(dp) :: x(8,3)
    type(blocked_rank_results) :: f,q,s
    type(blocked_posthoc_results) :: p
    integer :: i
    ! Rows are subjects/blocks, columns are three treatment measurements.
    x(:,1)=[2.0_dp,4.0_dp,1.0_dp,5.0_dp,3.0_dp,6.0_dp,2.0_dp,4.0_dp]
    x(:,2)=[3.0_dp,4.0_dp,2.0_dp,4.0_dp,4.0_dp,8.0_dp,4.0_dp,7.0_dp]
    x(:,3)=[5.0_dp,7.0_dp,4.0_dp,6.0_dp,7.0_dp,9.0_dp,6.0_dp,8.0_dp]
    f=friedman_test(x)
    q=quade_test(x)
    if (f%status/=blocked_rank_success.or.q%status/=blocked_rank_success) error stop 'Complete block fit failed'
    print '(a,f10.5,a,f10.6)', 'Friedman Q=',f%statistic,' p=',f%pvalue
    print '(a,f10.5,a,f10.6)', 'Iman-Davenport F=',f%f_statistic,' p=',f%f_pvalue
    print '(a,f10.5)', 'Kendall W=',f%concordance
    print '(a,f10.5,a,f10.6)', 'Quade F=',q%statistic,' p=',q%pvalue
    ! Incomplete blocks: omit NaN cells, never impute their outcomes.
    x(1,2)=ieee_value(0.0_dp,ieee_quiet_nan)
    x(3,3)=ieee_value(0.0_dp,ieee_quiet_nan)
    s=skillings_mack(x)
    p=blocked_rank_posthoc(x,method='sign',p_adjust='holm')
    if (s%status/=blocked_rank_success.or.p%status/=blocked_rank_success) error stop 'Incomplete block fit failed'
    print '(a,f10.5,a,i3,a,f10.6)', 'Skillings-Mack Q=',s%statistic,' df=',s%df,' p=',s%pvalue
    print *, 'Treatment pair, matched observations, exact sign p, Holm p'
    do i=1,size(p%pvalues)
        print '(3i6,2f13.6)',p%pair_i(i),p%pair_j(i),p%n_pairs(i),p%pvalues_raw(i),p%pvalues(i)
    end do
end program blocked_rank_example
