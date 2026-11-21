! SPDX-License-Identifier: MIT
program coint_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : coint, coint_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=180
    real(dp) :: y0(n),y1(n),innovation,eps,u
    integer :: i,seed_size
    integer, allocatable :: seed(:)
    type(coint_results) :: fit

    call random_seed(size=seed_size)
    allocate(seed(seed_size))
    seed=20261118
    call random_seed(put=seed)
    y1(1)=0.0_dp
    eps=0.0_dp
    do i=1,n
        call random_number(u)
        innovation=2.0_dp*u-1.0_dp
        if (i>1) y1(i)=y1(i-1)+innovation
        call random_number(u)
        eps=0.4_dp*eps+(2.0_dp*u-1.0_dp)
        y0(i)=1.0_dp+1.5_dp*y1(i)+0.6_dp*eps
    end do
    fit=coint(y0,y1,trend='c',maxlag=4,autolag='aic')
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Engle-Granger estimation failed'
    end if
    print '(a,f12.6)', 'Engle-Granger t-statistic: ',fit%statistic
    print '(a,es12.4)', 'MacKinnon p-value: ',fit%pvalue
    print '(a,3f12.6)', 'Critical values (1%, 5%, 10%): ',fit%critical_values
    print '(a,i0)', 'Selected residual ADF lags: ',fit%usedlag
    print '(a,*(f12.6,1x))', 'First-stage OLS coefficients: ',fit%coefficients
end program coint_example
