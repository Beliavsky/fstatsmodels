! SPDX-License-Identifier: MIT
program goldfeldquandt_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : het_goldfeldquandt, goldfeldquandt_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=64
    real(dp) :: y(n), x(n,2), t
    integer :: i
    type(goldfeldquandt_results) :: result
    do i=1,n
        t=real(i,dp)/real(n,dp)
        x(i,1)=1.0_dp
        x(i,2)=t
        y(i)=2.0_dp+3.0_dp*t+(0.05_dp+0.5_dp*t)*sin(17.0_dp*real(i,dp))
    end do
    result=het_goldfeldquandt(y,x,idx=2,split_fraction=0.45_dp, &
        drop_fraction=0.10_dp,alternative='increasing')
    if (result%status/=0) then
        print *, trim(result%message)
        error stop 'Goldfeld-Quandt failed'
    end if
    print '(a,es16.8)', 'Goldfeld-Quandt F ratio: ', result%fvalue
    print '(a,es16.8)', 'Goldfeld-Quandt p-value: ', result%pvalue
    print '(a,2(i0,1x))', 'Residual degrees of freedom: ',result%df_first,result%df_second
end program goldfeldquandt_example
