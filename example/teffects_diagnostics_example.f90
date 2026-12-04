program teffects_diagnostics_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: teffects_fit, treatment_effects_results, te_overlap_results, te_balance_results
    implicit none
    integer, parameter :: n=60
    integer :: t(n),i
    real(dp) :: x(n,2),y(n)
    type(treatment_effects_results) :: fit
    type(te_overlap_results) :: overlap
    type(te_balance_results) :: balance
    do i=1,n
        t(i)=mod(i,3)/2
        x(i,:)=[1.0_dp, sin(real(i,dp))+0.3_dp*t(i)]
        y(i)=2.0_dp+x(i,2)+real(t(i),dp)+0.1_dp*cos(real(i,dp))
    end do
    fit=teffects_fit(y,x,t,'aipw',propensity_exog=x,ps_bounds=[0.001_dp,0.999_dp])
    if (fit%status/=0) error stop trim(fit%message)
    overlap=fit%overlap_summary()
    balance=fit%balance_table(effect_group=1)
    if (overlap%status/=0.or.balance%status/=0) error stop 'diagnostics failed'
    print *, 'Control/treated nobs:',overlap%nobs
    print *, 'Raw median propensities:',overlap%median
    print *, 'SMD before and after weighting:',balance%smd(2),balance%smd_weighted(2)
end program teffects_diagnostics_example
