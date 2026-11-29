program smoothing_spline_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64, int64
    use statsmodels, only : smoothing_spline_fit, smoothing_spline_results, &
        smoothing_spline_prediction, spline_success
    implicit none
    type(smoothing_spline_results) :: fit, fixed_df
    type(smoothing_spline_prediction) :: pred
    real(dp) :: x(81), y(81), w(81), q(5)
    integer :: i
    integer(int64) :: state=12345_int64
    x=[(real(i-1,dp)/80.0_dp,i=1,81)]
    do i=1,size(x)
        state=mod(16807_int64*state,2147483647_int64)
        y(i)=sin(6.0_dp*x(i))+0.3_dp*(2.0_dp*real(state,dp)/2147483647.0_dp-1.0_dp)
    end do
    w=1.0_dp/(1.0_dp+0.5_dp*x)
    fit=smoothing_spline_fit(x,y,weights=w)
    if (fit%status/=spline_success) error stop 'GCV spline failed'
    fixed_df=smoothing_spline_fit(x,y,weights=w,target_df=6.0_dp)
    if (fixed_df%status/=spline_success) error stop 'Target-df spline failed'
    print '(a,es13.5,a,f10.4)', 'GCV penalty: ',fit%penalty,' effective df: ',fit%effective_df
    print '(a,es13.5,a,f10.4)', 'Target-df penalty: ',fixed_df%penalty,' effective df: ',fixed_df%effective_df
    q=[-0.1_dp,0.0_dp,0.5_dp,1.0_dp,1.1_dp]
    pred=fixed_df%predict(q)
    if (pred%status/=spline_success) error stop 'Spline prediction failed'
    print '(a)', '       x            fit        derivative       lower         upper'
    do i=1,size(q)
        print '(5f14.6)', q(i),pred%mean(i),pred%derivative(i),pred%lower(i),pred%upper(i)
    end do
end program
