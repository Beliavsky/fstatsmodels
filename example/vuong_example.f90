! SPDX-License-Identifier: MIT
program vuong_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : compare_vuong, vuong_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: ll_logit(12), ll_probit(12)
    integer :: i
    type(vuong_results) :: test
    ! Illustrative per-observation log probabilities for the SAME 12 outcomes.
    do i=1,12
        ll_logit(i)=-0.4_dp-0.04_dp*real(i,dp)-0.03_dp*sin(real(i,dp))
        ll_probit(i)=-0.5_dp-0.02_dp*real(i,dp)-0.06_dp*cos(real(i,dp))
    end do
    test=compare_vuong(ll_logit,ll_probit,nparams1=3,nparams2=3, &
                       correction='aic',alternative='two-sided')
    if (test%status/=0) error stop 'Vuong calculation failed'
    print '(a,f12.6)', 'Vuong z statistic: ',test%statistic
    print '(a,f12.6)', 'Two-sided p-value: ',test%pvalue
    print '(a,f12.6)', 'Sample SD of log-likelihood contrast: ',test%sd_log_ratio
end program vuong_example
