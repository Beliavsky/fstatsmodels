! SPDX-License-Identifier: MIT
program medcouple_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : medcouple
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(9)
    real(dp) :: samples(9,2), m(2)
    integer :: status

    x=[0.0_dp,1.0_dp,1.0_dp,2.0_dp,2.0_dp,3.0_dp,4.0_dp,6.0_dp,12.0_dp]
    print '(a,f9.6)', 'Medcouple of right-skewed sample: ',medcouple(x,status)
    if (status/=0) error stop 'Unexpected medcouple failure'
    samples(:,1)=x
    samples(:,2)=-x
    m=medcouple(samples,status=status)
    if (status/=0) error stop 'Unexpected matrix medcouple failure'
    print '(a,f9.6,2x,f9.6)', 'Column medcouples: ',m
end program medcouple_example
