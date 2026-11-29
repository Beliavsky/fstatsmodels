! SPDX-License-Identifier: MIT
program functional_form_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : test_fform, fform_results, ols, regression_results
    implicit none
    integer, parameter :: n=100
    real(dp) :: x(n,1),y(n),noise(n)
    type(fform_results) :: linear,quadratic
    integer :: i
    do i=1,n
        x(i,1)=-2.0_dp+4.0_dp*real(i-1,dp)/real(n-1,dp)
        noise(i)=0.3_dp*sin(real(i*17,dp))*(1.0_dp+abs(x(i,1)))
    end do
    y=1.0_dp+0.5_dp*x(:,1)+1.2_dp*x(:,1)**2+noise
    linear=test_fform(y,x,bw_method='cv_ml',nboot=199,seed=42)
    if (linear%status/=0) error stop trim(linear%message)
    quadratic=test_fform(y,x,linear%bandwidth,nboot=199,seed=42,estimator=estimate,predict=predict)
    if (quadratic%status/=0) error stop trim(quadratic%message)
    print '(a,f10.5)', 'Bandwidth: ',linear%bandwidth(1)
    print '(a,f10.5,a,f8.5)', 'Linear null:    statistic=',linear%statistic,'  bootstrap p=',linear%pvalue
    print '(a,f10.5,a,f8.5)', 'Quadratic null: statistic=',quadratic%statistic,'  bootstrap p=',quadratic%pvalue
contains
    subroutine estimate(y,x,params,status)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable, intent(out) :: params(:)
        integer, intent(out) :: status
        real(dp) :: z(size(y),2)
        type(regression_results) :: fit
        z(:,1)=x(:,1); z(:,2)=x(:,1)**2
        fit=ols(y,z,add_intercept=.true.)
        status=fit%status
        if (status==0) params=fit%params
    end subroutine
    subroutine predict(x,params,fitted,status)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: params(:)
        real(dp), intent(out) :: fitted(:)
        integer, intent(out) :: status
        fitted=params(1)+params(2)*x(:,1)+params(3)*x(:,1)**2
        status=0
    end subroutine
end program functional_form_example
