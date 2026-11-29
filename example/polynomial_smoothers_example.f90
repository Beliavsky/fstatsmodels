program polynomial_smoothers_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : poly_smoother_fit, kernel_smoother_fit, poly_smoother_results, &
        kernel_smoother_results, smoother_prediction, smoother_success
    implicit none
    type(poly_smoother_results) :: global
    type(kernel_smoother_results) :: local
    type(smoother_prediction) :: pred
    real(dp) :: x(41), y(41), q(5)
    integer :: i
    x=[(real(i-21,dp)/10.0_dp,i=1,41)]
    y=sin(2.0_dp*x)+0.1_dp*cos(19.0_dp*x)
    q=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp]
    global=poly_smoother_fit(x,y,degree=5)
    if (global%status/=smoother_success) error stop 'Global fit failed'
    local=kernel_smoother_fit(x,y,degree=2,bandwidths=[0.2_dp,0.35_dp,0.5_dp,0.8_dp,1.2_dp])
    if (local%status/=smoother_success) error stop 'Local fit failed'
    print '(a,f8.4)', 'Selected bandwidth: ',local%bandwidth
    pred=local%predict(q)
    if (pred%status/=smoother_success) error stop 'Prediction failed'
    print '(a)', '       x      local fit    derivative      lower         upper'
    do i=1,size(q)
        print '(5f14.6)', q(i),pred%mean(i),pred%derivative(i),pred%lower(i),pred%upper(i)
    end do
end program
