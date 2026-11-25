! SPDX-License-Identifier: MIT
! Illustration of average treatment effects under conditional ignorability.
program treatment_effects_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : teffects_fit, treatment_effects_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=80
    real(dp) :: y(n),x(n,2),z(n,2),r,p(n)
    integer :: treatment(n),i
    type(treatment_effects_results) :: fit
    do i=1,n
        r=real(mod(i*37,79),dp)/79.0_dp
        x(i,:)=[1.0_dp,real(i-40,dp)/30.0_dp]
        z(i,:)=x(i,:)
        p(i)=1.0_dp/(1.0_dp+exp(-(-0.15_dp+0.45_dp*x(i,2))))
        treatment(i)=merge(1,0,r<p(i))
        y(i)=1.4_dp+0.6_dp*x(i,2)+1.8_dp*real(treatment(i),dp)+0.25_dp*sin(real(i*13,dp))
    end do
    fit=teffects_fit(y,x,treatment,'aipw',propensity=p)
    if (fit%status/=0) error stop 'AIPW example failed'
    print '(a,f12.6)', 'AIPW average treatment effect: ',fit%ate
    print '(a,2f12.6)', 'Potential-outcome means: ',fit%pom0,fit%pom1
end program treatment_effects_example
