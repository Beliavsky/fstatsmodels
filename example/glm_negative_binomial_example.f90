program glm_negative_binomial_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_negative_binomial_log, glm_negative_binomial_results
    implicit none
    integer, parameter :: n=12
    real(dp) :: x(n,2),y(n),exposure(n),newx(1,2)
    type(glm_negative_binomial_results) :: fit
    integer :: i
    do i=1,n
        x(i,1)=1.0_dp
        x(i,2)=real(i-6,dp)/6.0_dp
        exposure(i)=1.0_dp+0.05_dp*real(i-1,dp)
    end do
    y=[0.0_dp,2.0_dp,0.0_dp,1.0_dp,1.0_dp,0.0_dp,3.0_dp,1.0_dp,&
       2.0_dp,4.0_dp,1.0_dp,5.0_dp]
    fit=glm_negative_binomial_log(y,x,alpha=0.8_dp,exposure=exposure)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'NB2 GLM fit failed'
    end if
    print '(a,2f12.6)', 'Log-link NB2 regression coefficients: ',fit%params
    print '(a,2f12.6)', 'Coefficient standard errors:        ',fit%bse
    print '(a,f12.6)', 'Fixed dispersion alpha:            ',fit%alpha
    print '(a,f12.6)', 'Log likelihood:                    ',fit%llf
    newx(1,:)=[1.0_dp,0.0_dp]
    print '(a,f12.6)', 'Predicted mean (X=[1,0]):          ',fit%predict(newx)
end program glm_negative_binomial_example
