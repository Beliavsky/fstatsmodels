program generalized_poisson_example
    !! Simple GP-2 regression, through the public statsmodels umbrella module.
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : generalized_poisson_fit, generalized_poisson_results
    implicit none
    integer, parameter :: n=96
    integer :: y(n),i
    real(dp) :: x(n,2),exposure(n),mu(1),vr(1)
    type(generalized_poisson_results) :: fit
    logical :: ok
    do i=1,n
        x(i,1)=1.0_dp
        x(i,2)=sin(0.13_dp*real(i,dp))
        exposure(i)=0.9_dp+0.2_dp*real(mod(i,7),dp)
        y(i)=mod(i*19+i*i/13,7)
    end do
    fit=generalized_poisson_fit(y,x,p=2,exposure=exposure)
    if (fit%status/=0) error stop trim(fit%message)
    print '(a,*(1x,f11.5))', 'GP-2 coefficients and dispersion:',fit%params
    print '(a,f12.5)', 'Log likelihood: ',fit%llf
    mu=fit%predict(x(1:1,:),exposure=exposure(1:1),valid=ok)
    if (.not.ok) error stop 'Prediction failed'
    vr=fit%variance(x(1:1,:),exposure=exposure(1:1),valid=ok)
    if (.not.ok) error stop 'Variance failed'
    print '(a,2f12.5)', 'First observation: mean, variance:',mu(1),vr(1)
end program generalized_poisson_example
