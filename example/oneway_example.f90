! SPDX-License-Identifier: MIT
program oneway_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : anova_oneway, anova_oneway_matrix, &
        equivalence_oneway, test_scale_oneway, power_equivalence_oneway, &
        oneway_anova_results, oneway_equivalence_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: data(15) = [1.7_dp,2.3_dp,2.9_dp,3.0_dp,2.2_dp, &
        3.0_dp,3.7_dp,4.1_dp,4.8_dp,3.2_dp, &
        3.1_dp,3.9_dp,4.5_dp,5.4_dp,3.7_dp]
    integer, parameter :: grp(15) = [1,1,1,1,1,2,2,2,2,2,3,3,3,3,3]
    real(dp) :: matrix(5,3)
    type(oneway_anova_results) :: a,s,b
    type(oneway_equivalence_results) :: e
    matrix(:,1)=data(1:5)
    matrix(:,2)=data(6:10)
    matrix(:,3)=data(11:15)
    a=anova_oneway(data,grp,'unequal')
    s=test_scale_oneway(data,grp,'bf',center='median',transform='abs')
    b=anova_oneway_matrix(matrix,[5,5,5],'equal')
    e=equivalence_oneway(data,grp,0.2_dp,'unequal')
    if (a%status/=0 .or. s%status/=0 .or. b%status/=0 .or. e%status/=0) &
        error stop 'One-way example failed'
    print '(a,f10.5,a,f10.7)', 'Welch F=',a%statistic,' p=',a%pvalue
    print '(a,f10.5,a,f10.7)', 'Brown-Forsythe scale F=',s%statistic,' p=',s%pvalue
    print '(a,f10.5,a,f10.7)', 'Equal variance F=',b%statistic,' p=',b%pvalue
    print '(a,f10.7,a,l1)', 'Equivalence p=',e%pvalue,' reject=',e%reject
    print '(a,f10.7)', 'Equivalence design power=', &
        power_equivalence_oneway(0.025_dp,0.2_dp,90.0_dp,3)
end program oneway_example
