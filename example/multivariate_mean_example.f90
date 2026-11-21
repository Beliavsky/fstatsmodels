! SPDX-License-Identifier: MIT
program multivariate_mean_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : hotelling_t2_results, mvmean_confint_results, &
        test_mvmean, test_mvmean_2indep, confint_mvmean, &
        hotelling_region_contains
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(32,3),y(29,3),one(3),v
    integer :: i
    type(hotelling_t2_results) :: one_sample,two_sample
    type(mvmean_confint_results) :: ci
    do i=1,size(x,1)
        v=real(i,dp)
        x(i,:)=[0.2_dp+sin(0.23_dp*v),0.7_dp+cos(0.39_dp*v), &
                0.4_dp+sin(0.81_dp*v)+0.12_dp*cos(v)]
    end do
    do i=1,size(y,1)
        v=real(i,dp)
        y(i,:)=[0.1_dp+sin(0.25_dp*v),0.3_dp+cos(0.35_dp*v), &
                0.15_dp+sin(0.74_dp*v)+0.16_dp*cos(v)]
    end do
    one=[0.0_dp,0.0_dp,0.0_dp]
    one_sample=test_mvmean(x,mean_null=one)
    if (one_sample%status/=0) error stop 'One-sample T2 failed'
    two_sample=test_mvmean_2indep(x,y)
    if (two_sample%status/=0) error stop 'Two-sample T2 failed'
    ci=confint_mvmean(x,alpha=0.05_dp,simult=.true.)
    if (ci%status/=0) error stop 'Multivariate mean CI failed'
    if (.not. hotelling_region_contains(one_sample,one_sample%mean)) &
        error stop 'Estimated mean not in its own confidence region'
    print '(a,es18.10,a,es18.10)', 'One-sample T2=',one_sample%t2, &
          '  p=',one_sample%pvalue
    print '(a,es18.10,a,es18.10)', 'Two-sample T2=',two_sample%t2, &
          '  p=',two_sample%pvalue
    print '(a,3f13.7)', 'Simultaneous CI for first mean:', &
        ci%lower(1),ci%values(1),ci%upper(1)
end program multivariate_mean_example
