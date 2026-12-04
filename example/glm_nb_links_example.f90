program glm_nb_links_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_negative_binomial, glm_negative_binomial_results
    implicit none
    integer, parameter :: n=12
    real(dp) :: x(n,1),y(n),freq(n),prec(n)
    type(glm_negative_binomial_results) :: fit
    integer :: i
    x(:,1)=[(real(i-6,dp)/6.0_dp,i=1,n)]
    y=[1.0_dp,2.0_dp,0.0_dp,1.0_dp,3.0_dp,1.0_dp,2.0_dp,3.0_dp,1.0_dp,4.0_dp,2.0_dp,3.0_dp]
    freq=1.0_dp; freq(2)=0.5_dp; freq(5)=2.0_dp
    prec=1.0_dp
    fit=glm_negative_binomial(y,x,alpha=0.6_dp,add_intercept=.true., &
        link='negative_binomial',freq_weights=freq,var_weights=prec,cov_type='HC0')
    if (fit%status/=0) error stop trim(fit%message)
    print *, 'Canonical link coefficients:', fit%params
    print *, 'HC0 standard errors:', fit%bse
    fit=glm_negative_binomial(y,x,alpha=0.6_dp,add_intercept=.true., &
        link='power',link_power=0.5_dp,freq_weights=freq)
    if (fit%status/=0) error stop trim(fit%message)
    print *, 'Square root power link coefficients:', fit%params
end program glm_nb_links_example
