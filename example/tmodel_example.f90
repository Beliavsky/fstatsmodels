! SPDX-License-Identifier: MIT
program tmodel_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : student_t_regression_fit, student_t_regression_results
    implicit none
    integer, parameter :: dp=real64
    integer :: i
    real(dp) :: y(15),x(15,2)
    type(student_t_regression_results) :: fit, fixed
    do i=1,size(y)
        x(i,1)=1.0_dp
        x(i,2)=(real(i,dp)-8.0_dp)/7.0_dp
        y(i)=0.75_dp+1.5_dp*x(i,2)+0.2_dp*sin(real(i*3,dp))
    end do
    y(3)=y(3)+3.0_dp
    fit=student_t_regression_fit(y,x)
    if (fit%status/=0) error stop 'Student-t model did not converge'
    print '(a,2f13.6)', 'Student-t coefficients: ',fit%params(1:2)
    print '(a,f12.6,a,f12.6)', 'Estimated degrees of freedom:',fit%df,' scale:',fit%scale
    print '(a,f12.6)', 'Student-t log likelihood: ',fit%llf
    print '(a,3f12.6)', 'New predictions: ',fit%predict(x(1:3,:))
    fixed=student_t_regression_fit(y,x,fixed_df=4.0_dp)
    if (fixed%status/=0) error stop 'Fixed-df Student-t regression did not converge'
    print '(a,2f13.6)', 'Fixed-df coefficients: ',fixed%params(1:2)
end program tmodel_example
