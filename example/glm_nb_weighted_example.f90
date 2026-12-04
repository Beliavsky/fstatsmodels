program glm_nb_weighted_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_negative_binomial_log, glm_negative_binomial_results
    implicit none
    integer, parameter :: n=12
    real(dp) :: x(n,1), y(n), exposure(n), freq(n), prec(n)
    integer :: group(n), i
    type(glm_negative_binomial_results) :: fit
    do i=1,n
        x(i,1)=real(i-6,dp)/6.0_dp
        exposure(i)=1.0_dp+0.05_dp*real(i-1,dp)
        prec(i)=1.0_dp+0.1_dp*real(mod(i,3),dp)
        group(i)=mod(i-1,4)+1
    end do
    y=[0.0_dp,2.0_dp,0.0_dp,1.0_dp,1.0_dp,0.0_dp,3.0_dp,1.0_dp, &
       2.0_dp,4.0_dp,1.0_dp,5.0_dp]
    freq=1.5_dp
    freq(3)=0.0_dp
    fit=glm_negative_binomial_log(y,x,alpha=0.8_dp,add_intercept=.true., &
        exposure=exposure,freq_weights=freq,var_weights=prec,cov_type='cluster',groups=group)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Weighted NB2 GLM fit failed'
    end if
    print '(a,2f12.6)', 'Coefficients:             ',fit%params
    print '(a,2f12.6)', 'Cluster standard errors:  ',fit%bse
    print '(a,f12.6)', 'Effective sample size:     ',fit%nobs_effective
    print '(a,f12.6)', 'Effective residual df:     ',fit%df_resid
    print '(a,f12.6)', 'Log likelihood:            ',fit%llf
end program glm_nb_weighted_example
