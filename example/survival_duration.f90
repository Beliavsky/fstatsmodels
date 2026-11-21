! SPDX-License-Identifier: MIT
! New statsmodels.duration algorithms: KM survival, log-rank, and Cox PH.
program survival_duration
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : survfunc_right, survfunc_results, survdiff, survdiff_results, &
        phreg_fit, phreg_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: duration(n), x(n,2), time, u, v, event_time, censor_time
    integer :: status(n), groups(n), i
    type(survfunc_results) :: km
    type(survdiff_results) :: comparison
    type(phreg_results) :: model

    do i=1,n
        time=real(i,dp)
        x(i,1)=0.7_dp*sin(0.137_dp*time)+0.35_dp*cos(0.21_dp*time)
        x(i,2)=cos(0.087_dp*time)+0.2_dp*sin(0.27_dp*time)
        groups(i)=mod(i,2)
        u=modulo(0.6180339887498949_dp*time+0.171_dp,1.0_dp)
        v=modulo(0.4142135623730951_dp*time+0.293_dp,1.0_dp)
        event_time=-log(u)/exp(0.65_dp*x(i,1)-0.4_dp*x(i,2)+0.15_dp*real(groups(i),dp))
        censor_time=-log(v)/0.48_dp
        status(i)=0
        if (event_time<=censor_time) status(i)=1
        duration(i)=0.2_dp+0.1_dp*real(nint(10.0_dp*min(event_time,censor_time)),dp)
    end do

    km=survfunc_right(duration,status)
    comparison=survdiff(duration,status,groups)
    model=phreg_fit(duration,status,x,ties='efron')
    if (km%status/=0) error stop 'Kaplan-Meier estimation failed'
    if (comparison%status/=0) error stop 'Log-rank test failed'
    if (model%status/=0) error stop 'Cox PH estimation failed'

    print '(a,i0,a,i0)', 'Subjects: ',n,'; events: ',sum(status)
    print '(a,f10.6)', 'Kaplan-Meier survival at first event: ', km%surv_prob(1)
    print '(a,f10.6)', 'Log-rank chi-square: ',comparison%chisq
    print '(a,f10.6)', 'Log-rank p-value: ',comparison%pvalue
    print '(a,2f13.7)', 'Cox coefficients (Efron): ',model%params
    print '(a,2f13.7)', 'Cox standard errors: ',model%bse
    print '(a,2f13.7)', 'Cox hazard ratios: ',model%hazard_ratios
    print '(a,f13.7)', 'Cox log partial likelihood: ',model%llf
end program survival_duration
