! SPDX-License-Identifier: MIT
program leybourne_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : leybourne, leybourne_results
    implicit none
    integer, parameter :: dp=real64
    integer :: i
    real(dp) :: x(100)
    type(leybourne_results) :: result
    do i=1,size(x)
        x(i)=2.0_dp+0.5_dp*sin(0.6_dp*real(i,dp))+cos(0.13_dp*real(i,dp))+ &
            0.19_dp*sin(0.091_dp*real(i*i,dp))
    end do
    result=leybourne(x,arlags=-1,regression='c',method='ols',varest='var94')
    if (result%status/=0) error stop trim(result%message)
    print '(a,i0)', 'Leybourne-McCabe estimated AR order: ',result%arlags
    print '(a,es14.6)', 'LM statistic: ',result%statistic
    print '(a,f12.6)', 'p-value (stationary H0): ',result%pvalue
    print '(a,3f12.6)', 'Critical values (1%, 5%, 10%): ',result%critical_values
end program leybourne_example
