program kernel_regression_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : kernel_regression_fit, kernel_regression_cv, &
        kernel_regression_results, kernel_cv_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(50,2), y(50), bw(2), pred(4,2)
    integer :: i
    type(kernel_regression_results) :: fitted
    type(kernel_cv_results) :: cross
    do i=1,50
        x(i,1)=3.0_dp*real(i-1,dp)/49.0_dp
        x(i,2)=real(mod(i,3),dp)
        y(i)=sin(x(i,1))+0.3_dp*x(i,2)+0.03_dp*cos(real(i,dp))
    end do
    bw=[0.55_dp,0.36_dp]
    pred(1,:)=[0.25_dp,0.0_dp]
    pred(2,:)=[1.25_dp,1.0_dp]
    pred(3,:)=[2.25_dp,2.0_dp]
    pred(4,:)=[3.25_dp,0.0_dp]
    fitted=kernel_regression_fit(y,x,bw,reg_type='ll',xvals=pred,var_type='cu')
    if (fitted%status/=0) error stop 'Kernel regression failed'
    print '(a)', 'Local-linear Gaussian/Aitchison-Aitken kernel regression:'
    print '(a)', '    x1    category    estimate    d/dx1    d/dcategory'
    do i=1,4
        print '(2f10.3,3f12.6)',pred(i,:),fitted%mean(i),fitted%marginal_effects(i,:)
    end do
    cross=kernel_regression_cv(y,x,bw,reg_type='ll',var_type='cu')
    if (cross%status/=0) error stop 'Kernel regression CV failed'
    print '(a,f12.6)', 'Leave-one-out CV-LS = ',cross%cv_ls
end program kernel_regression_example
