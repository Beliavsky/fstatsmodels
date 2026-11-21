! SPDX-License-Identifier: MIT
program example_bayes_gauss
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : bayes_gauss_mi, bayes_gauss_initialize, &
        bayes_gauss_fit, mice_pooled_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=150
    type(bayes_gauss_mi) :: imp
    type(mice_pooled_results) :: pooled
    real(dp) :: x(n,3), na
    integer :: i

    na=ieee_value(0.0_dp,ieee_quiet_nan)
    do i=1,n
        x(i,1)=0.9_dp*sin(0.1_dp*i)+0.012_dp*i
        x(i,2)=0.5_dp*x(i,1)+0.8_dp*cos(0.15_dp*i)
        x(i,3)=1.1_dp+0.6_dp*x(i,1)-0.4_dp*x(i,2)+0.14_dp*sin(0.4_dp*i)
        if (mod(i,8)==0) x(i,1)=na
        if (mod(i,9)==1) x(i,2)=na
        if (mod(i,13)==2) x(i,3)=na
    end do
    imp=bayes_gauss_initialize(x,seed=20261116)
    if (imp%status/=0) error stop 'BayesGaussMI initialization failed'
    pooled=bayes_gauss_fit(imp,response=3,predictors=[1,2], &
        n_burnin=20,n_imputations=12,n_skip=3)
    if (pooled%status/=0) then
        print '(a)', trim(pooled%message)
        error stop 'BayesGaussMI pooled fit failed'
    end if
    print '(a,i0)', 'Bayesian Gaussian completed datasets: ',pooled%n_imputations
    print '(a,i0)', 'Total Gibbs sweeps: ',imp%sweeps
    print '(a)', 'Coefficient  Estimate    Std. error   Missing-information fraction'
    do i=1,size(pooled%params)
        print '(i7,3f15.5)',i,pooled%params(i),pooled%std_errors(i),pooled%fraction_missing(i)
    end do
end program example_bayes_gauss
