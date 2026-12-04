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
    if (.not.fit%inference_valid) error stop trim(fit%inference_message)
    print '(a,3f12.6)', 'Known-propensity standard errors: ',fit%bse
    fit=teffects_fit(y,x,treatment,'aipw',propensity_exog=z)
    if (fit%status/=0.or..not.fit%inference_valid) error stop 'Fitted-propensity AIPW failed'
    print '(a,3f12.6)', 'Joint GMM standard errors: ',fit%bse
    print '(a,3f12.6)', 'P-values: ',fit%pvalues
    print '(a,6f12.6)', '95% interval lower, upper: ',fit%conf_int()
    ! Treated population with explicitly chosen clipping bounds.
    fit=teffects_fit(y,x,treatment,'aipw_wls',propensity_exog=z, &
        effect_group=1,ps_bounds=[0.4_dp,0.6_dp])
    if (fit%status/=0.or..not.fit%inference_valid) error stop 'Clipped ATT example failed'
    print '(a,f12.6)', 'AIPW-WLS ATT: ',fit%ate
    print '(a,3f12.6)', 'ATT and POM standard errors: ',fit%bse
    print '(a,2i6)', 'Clipped lower and upper counts: ',fit%n_clipped_lower,fit%n_clipped_upper
end program treatment_effects_example
