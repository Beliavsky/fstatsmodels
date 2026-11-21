! SPDX-License-Identifier: MIT
! Scale-stable multivariate residual diagnostics for a fitted VECM.
program vecm_projection_stability
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_residual_test_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: y(n,3), z,t,e1,e2,e3
    integer :: i
    type(vecm_results) :: fit
    type(vecm_residual_test_results) :: white,normality
    y=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=.31_dp*sin(.39_dp*t*t)+.27_dp*cos(1.21_dp*t)+.12_dp*sin(.19_dp*t)
        e2=.19_dp*sin(.71_dp*t*t)+.31_dp*cos(.71_dp*t)+.16_dp*sin(1.1_dp*t)
        e3=.29_dp*cos(.57_dp*t*t)+.27_dp*sin(.99_dp*t)+.11_dp*cos(1.23_dp*t*t)
        z=.65_dp*z+e2
        if (i>1) then
            y(i,1)=y(i-1,1)
            y(i,3)=y(i-1,3)
        end if
        y(i,1)=y(i,1)+.035_dp+e1
        y(i,2)=.75_dp*y(i,1)+z
        y(i,3)=y(i,3)+.022_dp+e3+.13_dp*e1
    end do
    fit=vecm_fit(y,1,1,deterministic='co')
    if (fit%status/=0) then
        print '(a)',trim(fit%message)
        error stop 'VECM estimation failed'
    end if
    white=fit%test_whiteness(8,adjusted=.true.)
    normality=fit%test_normality()
    if (white%status/=0 .or. normality%status/=0) &
        error stop 'VECM diagnostics failed'
    print '(a,f12.5,a,es12.4)', 'Adjusted whiteness: ',white%statistic, &
        ' p = ',white%pvalue
    print '(a,f12.5,a,es12.4)', 'Residual normality: ',normality%statistic, &
        ' p = ',normality%pvalue
end program vecm_projection_stability
