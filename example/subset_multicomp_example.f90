! SPDX-License-Identifier: MIT
program subset_multicomp_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : subset_comparison_results, compact_group_results, subset_partition_results, &
        homogeneous_subsets, range_stepdown, compact_group_labels, set_partition, subset_success
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: means(*)=[0.0_dp,0.9_dp,1.8_dp,3.5_dp,4.0_dp]
    type(subset_comparison_results) :: fit
    type(compact_group_results) :: groups
    type(subset_partition_results) :: partition
    integer :: i
    fit=range_stepdown(means,[10,10,10,10,10],1.0_dp,method='tukey')
    if(fit%status/=subset_success) error stop 'Tukey step-down failed'
    groups=compact_group_labels(fit%rejected)
    if(groups%status/=subset_success) error stop 'Label calculation failed'
    print '(a,f10.6)', 'Tukey critical range: ',fit%critical(size(means))
    print '(a,i0)', 'Distinct tested subsets: ',fit%tested_subsets
    print '(a)', ' Group     Mean       Nonrejection labels'
    do i=1,size(means)
        print '(i6,f10.3,3x,a)',i,means(i),trim(groups%labels(i))
    end do
    fit=homogeneous_subsets(means,1.0_dp)
    partition=set_partition(fit%accepted)
    if(partition%status/=subset_success) error stop 'Partition failed'
    print '(a,*(i3))', 'Greedy partition assignments (0 = unassigned): ',partition%group
end program subset_multicomp_example
