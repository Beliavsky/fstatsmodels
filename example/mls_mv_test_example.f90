! SPDX-License-Identifier: MIT
program mls_mv_test_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: multivariate_ls_fit, multivariate_ls_results, manova_results
    implicit none
    real(dp) :: x(100,3),y(100,2),l(2,3),m(2,1),c(2,1)
    type(multivariate_ls_results) :: fit
    type(manova_results) :: test
    type(manova_results), allocatable :: terms(:)
    integer :: i
    do i=1,100
        x(i,:)=[1.0_dp,sin(0.1_dp*i),cos(0.3_dp*i)]
        y(i,:)=[1.0_dp+2*x(i,2)+sin(1.7_dp*i),2.0_dp+2*x(i,2)-x(i,3)+cos(1.4_dp*i)]
    end do
    fit=multivariate_ls_fit(y,x)
    if(fit%status/=0) error stop 'fit failed'
    l=0.0_dp; l(1,2)=1.0_dp; l(2,3)=1.0_dp
    test=fit%mv_test(l)
    if(test%status/=0) error stop 'joint test failed'
    print *, 'Joint slope hypothesis, Wilks/Pillai/Hotelling-Lawley/Roy:'
    print *, test%statistic
    print *, 'p-values:',test%pvalue
    m(:,1)=[1.0_dp,-1.0_dp]; c(:,1)=[0.0_dp,1.0_dp]
    test=fit%mv_test(l,m,c)
    if(test%status/=0) error stop 'affine response contrast failed'
    print *, 'Affine response contrast p-values:',test%pvalue
    terms=fit%mv_test(skip_intercept_test=.true.)
    do i=1,size(terms)
        if(terms(i)%status/=0) error stop 'term test failed'
        print *, 'Column',terms(i)%coefficient_index,'p-values:',terms(i)%pvalue
    end do
end program mls_mv_test_example
