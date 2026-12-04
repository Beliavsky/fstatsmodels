! SPDX-License-Identifier: MIT
program dunnett_t3_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: tukey_hsd_results, dunnett_t3, pairwise_dunnett_t3
    implicit none
    type(tukey_hsd_results) :: fit, raw
    real(dp), parameter :: y(15)=[1.0_dp,2.0_dp,2.0_dp,3.0_dp,2.0_dp, &
        3.0_dp,4.0_dp,6.0_dp,8.0_dp,9.0_dp,8.0_dp,9.0_dp,10.0_dp,9.0_dp,10.0_dp]
    integer, parameter :: groups(15)=[1,1,1,1,1,2,2,2,2,2,3,3,3,3,3]
    integer :: i
    fit=pairwise_dunnett_t3(y,groups)
    if (fit%status/=0) error stop 'Dunnett T3 failed'
    raw=dunnett_t3(fit%group_means,fit%group_counts,fit%group_variances)
    if (raw%status/=0) error stop 'Dunnett T3 summary failed'
    if (maxval(abs(raw%pvalues-fit%pvalues))>1.0e-12_dp) error stop 'Summary mismatch'
    print '(a)', 'Group pair   Difference     Welch df        Adjusted p        95% CI'
    do i=1,size(fit%pvalues)
        print '(2i4,2f14.6,es18.8,2f14.6)',fit%group1(i),fit%group2(i),fit%meandiffs(i), &
            fit%df_pairs(i),fit%pvalues(i),fit%conf_low(i),fit%conf_high(i)
    end do
end program
