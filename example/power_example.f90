! SPDX-License-Identifier: MIT
program power_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ttest_power, tt_ind_solve_power, normal_ind_power, &
        ftest_anova_power, gof_chisquare_power, power_result
    implicit none
    integer, parameter :: dp=real64
    type(power_result) :: estimate
    estimate=tt_ind_solve_power(effect_size=0.5_dp,target_power=0.8_dp,alpha=0.05_dp,ratio=1.0_dp)
    if (estimate%status/=0) error stop 'Sample size calculation failed'
    print '(A,F10.4)', 'Two-sample t required n per group: ',estimate%value
    print '(A,F10.6)', 'Achieved target power: ',estimate%achieved_power
    print '(A,F10.6)', 'One-sample t power, d=0.5, n=40: ',ttest_power(0.5_dp,40.0_dp,0.05_dp)
    print '(A,F10.6)', 'Independent z power, d=0.5, n1=40, n2=60: ', &
        normal_ind_power(0.5_dp,40.0_dp,0.05_dp,ratio=1.5_dp)
    print '(A,F10.6)', 'ANOVA power, f=0.3, n=120, k=3: ', &
        ftest_anova_power(0.3_dp,120.0_dp,0.05_dp,k_groups=3)
    print '(A,F10.6)', 'Chi-square GOF power, w=0.3, n=100, k=4: ', &
        gof_chisquare_power(0.3_dp,100.0_dp,0.05_dp,4)
end program power_example
