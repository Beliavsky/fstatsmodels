! SPDX-License-Identifier: MIT
program example_mice
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : mice_data, mice_initialize, mice_fit, mice_pooled_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=120
    integer :: i
    real(dp) :: x(n,4), na
    type(mice_data) :: imp
    type(mice_pooled_results) :: fit

    na=ieee_value(0.0_dp,ieee_quiet_nan)
    do i=1,n
        x(i,1)=2.0_dp+0.08_dp*real(i,dp)+0.3_dp*sin(0.18_dp*real(i,dp))
        x(i,2)=cos(0.16_dp*real(i,dp)) + 0.02_dp*real(i,dp)
        x(i,3)=sin(0.29_dp*real(i,dp))
        x(i,4)=1.5_dp+1.2_dp*x(i,1)-0.8_dp*x(i,2)+0.5_dp*x(i,3) &
               +0.25_dp*cos(0.93_dp*real(i,dp))
        if (mod(i,7)==0) x(i,1)=na
        if (mod(i,9)==1) x(i,2)=na
        if (mod(i,10)==2) x(i,3)=na
        if (mod(i,8)==3) x(i,4)=na
    end do

    imp=mice_initialize(x,seed=20261116,k_pmm=5,perturbation='gaussian')
    if (imp%status/=0) error stop 'MICE initialization failed'
    ! Model variable 2 using variables 1 and 3; other conditional models
    ! use an intercept and all the remaining columns by default.
    call imp%set_predictors(2,[1,3])
    fit=mice_fit(imp,response=4,predictors=[1,2,3], &
                 n_burnin=5,n_imputations=10,n_skip=2)
    if (fit%status/=0) then
        print '(a)',trim(fit%message)
        error stop 'MICE pooled inference failed'
    end if
    if (size(fit%params)/=4) error stop 'MICE unexpected coefficient count'
    print '(a,i0)', 'MICE pooled completed datasets: ',fit%n_imputations
    print '(a)', 'Coefficient   Estimate      Std. error      FMI       p-value'
    do i=1,size(fit%params)
        print '(i5,4f14.5)',i,fit%params(i),fit%std_errors(i), &
             fit%fraction_missing(i),fit%pvalues(i)
    end do
end program example_mice
