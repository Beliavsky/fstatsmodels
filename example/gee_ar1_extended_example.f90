program gee_ar1_extended_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: gee_ar1_fit, gee_results
    implicit none
    integer, parameter :: dp=real64,n=24
    type(gee_results) :: fit
    real(dp) :: x(n,2),y(n)
    integer :: groups(n),i
    do i=1,n
        groups(i)=1+(i-1)/4
        x(i,:)=[1.0_dp,real(mod(i-1,4),dp)/3.0_dp]
    end do
    y=[1.1_dp,1.7_dp,1.9_dp,2.4_dp, 0.8_dp,1.2_dp,1.3_dp,1.9_dp, &
       1.4_dp,1.5_dp,2.3_dp,2.5_dp, 0.9_dp,1.3_dp,1.8_dp,1.6_dp, &
       1.8_dp,1.4_dp,1.9_dp,2.2_dp, 1.0_dp,1.1_dp,1.7_dp,2.0_dp]
    fit=gee_ar1_fit(y,x,groups,family='gamma',cov_type='bias_reduced')
    if (fit%status/=0) error stop trim(fit%message)
    print *, 'Gamma AR(1) GEE coefficients:',fit%params
    print *, 'Standard errors:',fit%bse
    print *, 'Working correlation and dispersion:',fit%dep_params,fit%scale
    fit=gee_ar1_fit(real(nint(y),dp),x,groups,family='negative_binomial',alpha=0.4_dp)
    if (fit%status/=0) error stop trim(fit%message)
    print *, 'NB2 AR(1) GEE coefficients:',fit%params
    print *, 'Working correlation and dispersion:',fit%dep_params,fit%scale
end program gee_ar1_extended_example
