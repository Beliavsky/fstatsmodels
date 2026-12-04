program gee_unstructured_extended_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_unstructured_results, gee_unstructured_fit
    implicit none
    integer, parameter :: dp=real64,n=120
    real(dp) :: x(n,2),y(n)
    integer :: groups(n),time(n),i
    type(gee_unstructured_results) :: fit
    do i=1,n
        groups(i)=(i-1)/6
        time(i)=mod(i-1,6)
        x(i,:)=[1.0_dp,sin(real(i,dp))]
        y(i)=exp(0.4_dp+0.2_dp*x(i,2)+0.2_dp*sin(real(groups(i),dp)) &
            +0.15_dp*cos(real(i,dp)*1.3_dp))
    end do
    fit=gee_unstructured_fit(y,x,groups,time,family='gamma',cov_type='bias_reduced')
    if (fit%status/=0) error stop 'Gamma unstructured GEE failed'
    print *, 'Gamma coefficients:',fit%params
    print *, 'Unstructured correlations:',fit%correlation
    print *, 'Bias-reduced standard errors:',fit%bse
    fit=gee_unstructured_fit(y,x,groups,time,family='tweedie',var_power=1.5_dp)
    if (fit%status/=0) error stop 'Tweedie unstructured GEE failed'
    print *, 'Tweedie coefficients:',fit%params
end program gee_unstructured_extended_example
