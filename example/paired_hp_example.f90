! SPDX-License-Identifier: MIT
program paired_hp_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : confint_proportions_paired, proportion_interval_result, hpfilter, filter_results
    implicit none
    integer :: table(2,2), i
    real(dp) :: x(12)
    type(proportion_interval_result) :: ci
    type(filter_results) :: fit

    ! First classification in rows, second in columns; success first.
    table=reshape([10,2,5,20],[2,2])
    ci=confint_proportions_paired(table)
    if (ci%status/=0) error stop 'Newcombe confidence interval failed'
    print '(a,2f14.8)', 'Paired Newcombe interval: ',ci%lower,ci%upper
    ci=confint_proportions_paired(table,method='wald')
    if (ci%status/=0) error stop 'Wald confidence interval failed'
    print '(a,2f14.8)', 'Paired Wald interval:     ',ci%lower,ci%upper

    do i=1,size(x)
        x(i)=10.0_dp+0.3_dp*real(i,dp)+sin(real(i,dp))
    end do
    fit=hpfilter(x,lamb=1600.0_dp,one_sided=.true.)
    if (fit%status/=0) error stop 'One-sided HP filter failed'
    print '(a)', '      x        trend         cycle'
    do i=1,size(x)
        print '(3f13.6)', x(i),fit%trend(i),fit%cycle(i)
    end do
end program paired_hp_example
