! v0.37.0: Probabilities with Probit and overdispersed counts with NB2.
program discrete_models
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: probit_fit, negative_binomial_fit, discrete_results
    implicit none
    integer, parameter :: dp=real64, n=100
    real(dp) :: x(n,2), ybinary(n), counts(n), t, new_x(2,2)
    integer :: i
    type(discrete_results) :: fitted

    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(t/12.0_dp)+t/120.0_dp
        x(i,2)=cos(t/9.0_dp)+t/150.0_dp
        ybinary(i)=0.0_dp
        if (sin(1.72_dp*t) + 0.5_dp*x(i,1)-0.35_dp*x(i,2)>0.13_dp) ybinary(i)=1.0_dp
        counts(i)=real(modulo(7*i+i*i,11),dp)
    end do
    new_x(1,:)=[0.4_dp,-0.2_dp]
    new_x(2,:)=[-0.5_dp,0.7_dp]

    fitted=probit_fit(ybinary,x,add_intercept=.true.)
    if (fitted%status/=0) then
        print *, trim(fitted%message)
        error stop 'Probit fit failed'
    end if
    print *, 'Probit coefficients:', fitted%params
    print *, 'Predicted probabilities:',fitted%predict(new_x)

    fitted=negative_binomial_fit(counts,x,add_intercept=.true.)
    if (fitted%status/=0) then
        print *, trim(fitted%message)
        error stop 'Negative binomial fit failed'
    end if
    print *, 'NB2 coefficients and dispersion:', fitted%params
    print *, 'NB2 coefficient standard errors:', fitted%bse
    print *, 'Predicted counts:',fitted%predict(new_x)
    print *, 'Predicted count variances:',fitted%variance(new_x)
end program discrete_models
