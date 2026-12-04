! SPDX-License-Identifier: MIT
program teffects_probit_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: teffects_fit, treatment_effects_results, te_overlap_results
    implicit none
    integer, parameter :: n=240
    real(dp) :: y(n), x(n,2), z(n,2), u
    integer :: t(n), i
    type(treatment_effects_results) :: fit
    type(te_overlap_results) :: ov
    do i=1,n
        z(i,1)=1.0_dp
        z(i,2)=sin(real(i,dp)*0.53_dp)
        u=real(mod(71*i,241),dp)/241.0_dp
        t(i)=merge(1,0,u<0.5_dp*erfc(-(0.1_dp+0.7_dp*z(i,2))/sqrt(2.0_dp)))
        y(i)=1.0_dp+z(i,2)+2.0_dp*real(t(i),dp)+0.3_dp*cos(real(i,dp)*0.31_dp)
    end do
    x=z
    fit=teffects_fit(y,x,t,'aipw',propensity_exog=z,selection_model='probit', &
        ps_bounds=[0.001_dp,0.999_dp])
    if (fit%status/=0.or..not.fit%inference_valid) error stop 'Probit treatment effect fit failed'
    ov=fit%overlap_summary()
    if (ov%status/=0) error stop 'Probit overlap failed'
    print '(a,a)', 'Selection model: ',trim(fit%selection_model)
    print '(a,2f12.6)', 'Probit coefficients: ',fit%propensity_params
    print '(a,3f12.6)', 'ATE and potential outcome means: ',fit%ate,fit%pom0,fit%pom1
    print '(a,3f12.6)', 'HC0 standard errors: ',fit%bse
    print '(a,2f12.6)', 'Raw propensity medians: ',ov%median
end program teffects_probit_example
