! SPDX-License-Identifier: MIT
program quantile_regression
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: quantreg_fit, quantreg_results
    implicit none
    integer, parameter :: dp = real64, n = 180
    real(dp) :: y(n), x(n,2), t, levels(3)
    real(dp), allocatable :: ci(:,:)
    integer :: i, j
    type(quantreg_results) :: fit
    levels = [0.2_dp,0.5_dp,0.8_dp]
    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(t/13.0_dp)+0.004_dp*t
        x(i,2)=cos(t/17.0_dp)+0.002_dp*t
        y(i)=0.85_dp+1.35_dp*x(i,1)-0.6_dp*x(i,2) &
             +0.25_dp*sin(t*0.71_dp)+0.32_dp*cos(t*0.29_dp) &
             +0.15_dp*sin(t*0.077_dp)**2+0.18_dp*cos(t*0.91_dp)
    end do
    do j=1,size(levels)
        fit=quantreg_fit(y,x,q=levels(j),add_intercept=.true.,max_iter=2000)
        if (fit%status/=0) then
            print *, trim(fit%message)
            error stop 'Quantile regression failed'
        end if
        ci=fit%conf_int()
        print '(a,f4.2,a,3f12.6)', 'Quantile ',levels(j),': coefficients = ',fit%params
        print '(a,3f12.6)', 'Standard errors: ',fit%bse
        print '(a,2f12.6)', 'Intercept 95% CI: ',ci(1,:)
        print '(a,f10.6,a,i0)', 'Pseudo R squared: ',fit%prsquared, &
            '; IRLS iterations: ',fit%iterations
    end do
end program quantile_regression
