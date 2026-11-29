! SPDX-License-Identifier: MIT
program contrast_tools_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : two_way_fit, two_way_results, hypothesis_results, contrast_product, contrast_labels
    implicit none
    integer, parameter :: dp=real64
    integer :: a(12),b(12),i
    real(dp) :: y(12)
    real(dp), allocatable :: c1(:,:),c2(:,:)
    character(len=:), allocatable :: names(:)
    type(two_way_results) :: fit
    type(hypothesis_results) :: test
    type(hypothesis_results), allocatable :: tests(:)
    ! 2 x 2 experiment, three observations per cell. Labels need not be consecutive.
    a=[10,10,10,10,10,10,20,20,20,20,20,20]
    b=[1,1,1,3,3,3,1,1,1,3,3,3]
    y=[4.9_dp,5.1_dp,5.3_dp,6.1_dp,6.2_dp,5.9_dp, &
        5.9_dp,6.2_dp,6.1_dp,9.0_dp,9.3_dp,8.9_dp]
    fit=two_way_fit(y,a,b)
    if (fit%status/=0) error stop 'Factorial model failed'
    print '(a,4f10.3)', 'Cell means (A1B1,A1B2,A2B1,A2B2): ',fit%params
    test=fit%ftest_interaction()
    if (test%status/=0) error stop 'Interaction test failed'
    print '(a,f12.4,a,es12.4)', 'Interaction F = ',test%statistic,', p = ',test%pvalue
    test=fit%ftest_marginal(1)
    print '(a,f12.4,a,es12.4)', 'Marginal A F = ',test%statistic,', p = ',test%pvalue
    call contrast_product(2,2,c1,c2)
    names=contrast_labels(c1,['A1B1','A1B2','A2B1','A2B2'],reverse=.true.)
    tests=fit%ttest_conditional_effect(1)
    do i=1,size(tests)
        print '(a,a,f10.3,a,es12.4)',trim(names(i)),': effect = ',tests(i)%effect,', p = ',tests(i)%pvalue
    end do
end program contrast_tools_example
