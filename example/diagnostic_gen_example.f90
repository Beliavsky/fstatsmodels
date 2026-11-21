! SPDX-License-Identifier: MIT
program diagnostic_gen_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : binned_chisquare_results, ordinal_comparison_results, &
        test_chisquare_binning, prob_larger_2ordinal, cov_multinomial
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: actual(12,2), expected(12,2), groups(12), p1(3), p2(3)
    real(dp), allocatable :: covariance(:,:)
    type(binned_chisquare_results) :: fit
    type(ordinal_comparison_results) :: superiority
    integer :: i
    do i=1,12
        groups(i)=real(i,dp)
        expected(i,1)=0.1_dp+0.8_dp*real(i,dp)/13.0_dp
        expected(i,2)=1.0_dp-expected(i,1)
        actual(i,1)=0.0_dp
        if (mod(i,3)==0 .or. i>=8) actual(i,1)=1.0_dp
        actual(i,2)=1.0_dp-actual(i,1)
    end do
    fit=test_chisquare_binning(actual,expected,groups,bins=4)
    if (fit%status/=0) error stop 'Binned chi-square example failed'
    print '(A,F10.5,A,F10.5,A,I0)', 'Binned chi-square statistic=',fit%statistic, &
        ' p=',fit%pvalue,' df=',fit%df
    p1=[0.10_dp,0.30_dp,0.60_dp]
    p2=[0.50_dp,0.30_dp,0.20_dp]
    superiority=prob_larger_2ordinal(p1,p2)
    if (superiority%status/=0) error stop 'Ordinal example failed'
    print '(A,F9.6)', 'P(X1>X2) + 0.5 P(X1=X2) = ',superiority%prob1
    covariance=cov_multinomial(p1)
    print '(A,F9.6)', 'Multinomial first-category variance = ',covariance(1,1)
end program diagnostic_gen_example
