program gee_nested_extended_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_nested_results, gee_nested_fit
    implicit none
    integer, parameter :: dp=real64,n=120
    real(dp) :: x(n,2),y(n)
    integer :: groups(n),labels(n,1),i
    type(gee_nested_results) :: fit
    do i=1,n
        groups(i)=(i-1)/6
        labels(i,1)=mod((i-1)/3,2)
        x(i,:)=[1.0_dp,sin(real(i,dp))]
        y(i)=exp(0.4_dp+0.2_dp*x(i,2)+0.2_dp*sin(real(groups(i),dp)) &
            +0.15_dp*cos(real(i,dp)*1.3_dp))
    end do
    fit=gee_nested_fit(y,x,groups,labels,family='gamma',cov_type='bias_reduced')
    if (fit%status/=0) error stop 'Gamma nested GEE failed'
    print *, 'Gamma coefficients:',fit%params
    print *, 'Nested variance components:',fit%variance_components
    print *, 'Bias-reduced standard errors:',fit%bse
    fit=gee_nested_fit(y,x,groups,labels,family='tweedie',var_power=1.5_dp)
    if (fit%status/=0) error stop 'Tweedie nested GEE failed'
    print *, 'Tweedie coefficients:',fit%params
end program gee_nested_extended_example
