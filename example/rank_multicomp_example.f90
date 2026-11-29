! SPDX-License-Identifier: MIT
program rank_multicomp_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : rank_multicomp_results, dunn_test, conover_test, nemenyi_test
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: y(15)=[2.0_dp,3.0_dp,3.0_dp,4.0_dp,4.0_dp, &
        4.0_dp,4.0_dp,5.0_dp,6.0_dp,7.0_dp,8.0_dp,9.0_dp,9.0_dp,10.0_dp,12.0_dp]
    integer :: groups(15)=[10,10,10,10,10,20,20,20,20,20,30,30,30,30,30]
    type(rank_multicomp_results) :: fit,conover,nemenyi
    integer :: i,j,k
    fit=dunn_test(y,groups,p_adjust='holm')
    conover=conover_test(y,groups,p_adjust='holm')
    nemenyi=nemenyi_test(y,groups)
    if (fit%status/=0.or.conover%status/=0.or.nemenyi%status/=0) error stop 'Rank test failed'
    print '(a,f12.6,a,f12.6)', 'Kruskal-Wallis H: ',fit%omnibus%statistic,', p: ',fit%omnibus%pvalue
    print '(a)', 'Group    Mean rank     Dunn-Holm labels'
    do i=1,fit%omnibus%ngroups
        print '(i5,2x,f11.4,3x,a)',fit%omnibus%groups(i),fit%omnibus%mean_ranks(i),trim(fit%labels%labels(i))
    end do
    print '(a)', ' Pair       Dunn-Holm     Conover-Holm     Nemenyi'
    do k=1,size(fit%pair_i)
        i=fit%pair_i(k);j=fit%pair_j(k)
        print '(2i5,3es16.6)',fit%omnibus%groups(i),fit%omnibus%groups(j), &
            fit%pvalues(k),conover%pvalues(k),nemenyi%pvalues(k)
    end do
end program
