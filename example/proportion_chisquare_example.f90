! SPDX-License-Identifier: MIT
program proportion_chisquare_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : proportion_chisquare_result, proportion_pairwise_result, &
        proportions_chisquare, proportions_chisquare_allpairs, proportions_chisquare_pairscontrol, multitest_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: count(4)=[28,43,33,59], nobs(4)=[100,110,95,120]
    type(proportion_chisquare_result) :: fit
    type(proportion_pairwise_result) :: pairs
    type(multitest_results) :: adj
    integer :: i

    fit=proportions_chisquare(count,nobs)
    if (fit%status/=0) error stop 'Omnibus test failed'
    print '(a,f10.4,a,i0,a,f10.6)', 'Pearson statistic: ',fit%statistic,', df: ',fit%df,', p: ',fit%pvalue
    fit=proportions_chisquare(count,nobs,value=0.4_dp)
    if (fit%status/=0) error stop 'Specified-null test failed'
    print '(a,f10.4,a,i0,a,f10.6)', 'Against 40%: ',fit%statistic,', df: ',fit%df,', p: ',fit%pvalue

    pairs=proportions_chisquare_allpairs(count,nobs,multitest_method='holm')
    if (pairs%status/=0) error stop 'Pairwise test failed'
    print *, 'All pairs: groups, difference, raw p, adjusted p, reject'
    do i=1,size(pairs%pvalues_raw)
        print '(2i4,3f12.6,l4)', pairs%pairs(i,:),pairs%difference(i), &
            pairs%pvalues_raw(i),pairs%pvalues_corrected(i),pairs%reject(i)
    end do
    pairs=proportions_chisquare_pairscontrol(count,nobs,alternative='larger')
    if (pairs%status/=0) error stop 'Control comparisons failed'
    adj=pairs%adjust(method='holm',alpha=0.01_dp)
    if (adj%status/=0) error stop 'Re-adjustment failed'
    print *, 'One-sided treatment-vs-control comparisons, Holm-adjusted:'
    print '(3f12.6)', adj%pvalues_corrected
end program proportion_chisquare_example
