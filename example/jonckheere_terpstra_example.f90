! SPDX-License-Identifier: MIT
program jonckheere_terpstra_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : jonckheere_terpstra, jonckheere_terpstra_samples, &
        jonckheere_terpstra_results, ordered_sample
    implicit none
    integer, parameter :: dp = real64
    type(jonckheere_terpstra_results) :: fit, grouped
    type(ordered_sample) :: samples(3)
    real(dp) :: y(10)
    integer :: groups(10)

    samples(1)%values = [1.0_dp, 2.0_dp, 3.0_dp]
    samples(2)%values = [2.0_dp, 3.0_dp, 4.0_dp]
    samples(3)%values = [3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp]
    y = [samples(1)%values, samples(2)%values, samples(3)%values]
    groups = [1,1,1,2,2,2,3,3,3,3]
    fit = jonckheere_terpstra(y,groups,alternative='larger')
    grouped = jonckheere_terpstra_samples(samples)
    if (fit%status /= 0 .or. grouped%status /= 0) error stop 'Ordered trend test failed'
    if (abs(fit%statistic-grouped%statistic)>1.0e-12_dp) error stop 'Different interfaces disagree'
    if (abs(fit%pvalue-grouped%pvalue)>1.0e-12_dp) error stop 'P-values disagree'
    if (fit%pvalue >= 0.5_dp) error stop 'Ordered positive trend not detected'
    print '(a,f10.4,a,f10.6,a,f10.6)', 'Jonckheere-Terpstra J=', fit%statistic, &
        ' p=',fit%pvalue,' Kendall tau-b=',fit%tau
end program jonckheere_terpstra_example
