! SPDX-License-Identifier: MIT
program multicomp_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : tukey_hsd_results, pairwise_tukeyhsd
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: y(12)
    integer :: grp(12), i
    type(tukey_hsd_results) :: fit, gh
    y=[1.0_dp,2.0_dp,3.1_dp,2.5_dp,4.2_dp,2.9_dp, &
       3.5_dp,3.2_dp,4.6_dp,6.4_dp,5.9_dp,7.1_dp]
    grp=[1,1,1,2,2,2,3,3,3,4,4,4]
    fit=pairwise_tukeyhsd(y,grp,alpha=0.05_dp)
    if (fit%status /= 0) error stop 'Tukey HSD example failed'
    gh=pairwise_tukeyhsd(y,grp,alpha=0.05_dp,use_var='unequal')
    if (gh%status /= 0) error stop 'Games-Howell example failed'
    print '(a,i0,a,es12.4)', 'Tukey HSD comparisons: ',size(fit%pvalues), &
        ', minimum adjusted p-value: ',minval(fit%pvalues)
    print '(a,i0,a,es12.4)', 'Games-Howell comparisons: ',size(gh%pvalues), &
        ', minimum adjusted p-value: ',minval(gh%pvalues)
    do i=1,size(fit%pvalues)
        print '(2i3,2f13.5,f12.6)',fit%group1(i),fit%group2(i), &
            fit%conf_low(i),fit%conf_high(i),fit%pvalues(i)
    end do
end program multicomp_example
