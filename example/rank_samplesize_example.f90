! SPDX-License-Identifier: MIT
program rank_samplesize_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : samplesize_rank_compare_onetail, &
        power_rank_compare_onetail, rank_samplesize_results, rank_power_results
    implicit none
    integer, parameter :: dp = real64
    real(dp), parameter :: reference(28) = real([3,3,5,4,21,7,2,12,5,0,22,4,2,12, &
        9,5,3,29,5,7,4,4,5,8,25,1,2,12],dp)
    real(dp) :: treatment(28)
    type(rank_samplesize_results) :: plan
    type(rank_power_results) :: achieved
    integer :: n_treat, n_ref

    treatment = floor(reference/2.0_dp)*1.0_dp
    plan = samplesize_rank_compare_onetail(treatment,reference, &
        alpha=0.05_dp,power=0.8_dp,nobs_ratio=1.0_dp,alternative='smaller')
    if (plan%status /= 0) then
        print *, trim(plan%message)
        error stop 'Sample-size calculation failed'
    end if
    print '(a,f12.4)', 'Planned total size (fractional): ',plan%nobs_total
    print '(a,f12.4)', 'Planned treatment allocation: ',plan%nobs_treat
    print '(a,f12.4)', 'Planned reference allocation: ',plan%nobs_ref
    print '(a,f12.4)', 'Estimated relative effect: ',plan%relative_effect

    ! Round each planned arm upward; this preserves both integer allocations.
    n_treat = ceiling(plan%nobs_treat)
    n_ref = ceiling(plan%nobs_ref)
    print '(a,i0,a,i0)', 'Whole-number allocation: ',n_treat,' + ',n_ref
    achieved = power_rank_compare_onetail(treatment,reference, &
        nobs_total=real(n_treat+n_ref,dp),alpha=0.05_dp, &
        nobs_ratio=real(n_ref,dp)/real(n_treat,dp),alternative='smaller')
    if (achieved%status /= 0) error stop 'Power calculation failed'
    print '(a,f12.6)', 'Approximate power for integer allocation: ',achieved%power
end program rank_samplesize_example
