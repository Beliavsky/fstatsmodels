! SPDX-License-Identifier: MIT
program recursive_ols_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results, recursive_ols_results, &
        recursive_olsresiduals
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=45
    real(dp) :: y(n), x(n,2), t
    integer :: i
    type(regression_results) :: fit
    type(recursive_ols_results) :: rec

    do i=1,n
        t=real(i,dp)
        x(i,:)=[1.0_dp,t/real(n,dp)]
        y(i)=2.0_dp+0.6_dp*x(i,2)+0.07_dp*sin(t*1.9_dp)
        if (i>n/2) y(i)=y(i)+0.45_dp*x(i,2)
    end do
    fit=ols(y,x)
    if (fit%status/=0) error stop 'OLS fit failed'
    rec=recursive_olsresiduals(fit,skip=7,alpha=0.95_dp)
    if (rec%status/=0) then
        print *, 'Recursive OLS failed: ',trim(rec%message)
        error stop 1
    end if
    print '(a,2f12.6)', 'Final recursive coefficients: ',rec%rparams(n,:)
    print '(a,es13.5)', 'Post-initial residual variance: ',rec%sigma2
    print '(a,es13.5)', 'Final recursive CUSUM: ',rec%rcusum(size(rec%rcusum))
    print '(a,2f12.6)', 'Final lower/upper CUSUM bands: ',rec%rcusumci(:,size(rec%rcusumci,2))
end program recursive_ols_example
