program survival_inference_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : survfunc_right, survfunc_results, surv_quantile_ci_results, surv_band_results
    implicit none
    real(dp), parameter :: time(12)=[1.0_dp,2.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp, &
        5.0_dp,6.0_dp,7.0_dp,8.0_dp,9.0_dp,10.0_dp]
    integer, parameter :: event(12)=[1,0,1,1,1,0,1,1,0,1,0,0]
    type(survfunc_results) :: fit
    type(surv_quantile_ci_results) :: ci
    type(surv_band_results) :: band
    integer :: i
    fit=survfunc_right(time,event)
    if (fit%status/=0) error stop 'KM fit failed'
    ci=fit%quantile_ci(0.5_dp,alpha=0.05_dp,method='cloglog')
    band=fit%simultaneous_cb(transform='log')
    if (ci%status/=0 .or. band%status/=0) error stop 'Survival inference failed'
    print *, 'Median survival: ',fit%quantile(0.5_dp)
    if (ci%estimable) print *, '95% median CI: ',ci%lower,ci%upper
    print *, 'Time, survival, simultaneous lower and upper limits'
    do i=1,size(fit%surv_times)
        print '(4f12.5)',fit%surv_times(i),fit%surv_prob(i),band%lower(i),band%upper(i)
    end do
end program survival_inference_example
