! SPDX-License-Identifier: MIT
! Demonstration of seasonal VECM lag selection and general Wald restrictions.
program vecm_seasonal_selection
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_results, vecm_order_results, vecm_wald_results, &
        vecm_fit, vecm_select_order
    implicit none
    integer, parameter :: dp=real64, n=160, k=2
    real(dp) :: y(n,k),t,z,e1,e2,r(2,k),q(2)
    integer :: i
    type(vecm_results) :: fit
    type(vecm_order_results) :: orders
    type(vecm_wald_results) :: test

    y=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=.24_dp*cos(.57_dp*t)+.17_dp*sin(.061_dp*t*t)
        e2=.18_dp*sin(.78_dp*t)+.16_dp*cos(.045_dp*t*t)
        z=.52_dp*z+e2
        if (i>1) y(i,1)=y(i-1,1)
        y(i,1)=y(i,1)+.06_dp+e1
        y(i,2)=.81_dp*y(i,1)+z+.13_dp*cos(2.0_dp*acos(-1.0_dp)*t/4.0_dp)
    end do

    orders=vecm_select_order(y,maxlags=3,ic='bic', &
        deterministic='co',seasons=4)
    if (orders%status/=0) then
        print *, trim(orders%message)
        error stop 'Lag selection failed'
    end if
    fit=vecm_fit(y,k_ar_diff=orders%selected_lag,coint_rank=1, &
        deterministic='co',seasons=4,first_season=0)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'VECM fitting failed'
    end if
    print *, 'Selected lag of differences:',orders%selected_lag
    print *, 'Seasonal effects (response, season):'
    print *, fit%seasonal
    print *, 'Four-period levels forecast:'
    print *, fit%forecast(4)
    r=0.0_dp
    r(1,1)=1.0_dp
    r(2,2)=1.0_dp
    q=0.0_dp
    test=fit%wald_alpha_joint(r,q)
    if (test%status/=0) error stop 'Joint Wald test failed'
    print *, 'Joint adjustment Wald chi-square:',test%statistic
    print *, 'Wald p-value:',test%pvalue
end program vecm_seasonal_selection
