program kernel_survival_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : kernel_survfunc_right, kernel_survival_results
    implicit none
    type(kernel_survival_results) :: fit
    real(dp) :: t(12), x(12,1)
    integer :: event(12), i
    t = [0.8_dp,1.2_dp,1.5_dp,2.0_dp,2.4_dp,2.9_dp,3.2_dp,3.5_dp,4.0_dp,4.5_dp,5.0_dp,6.0_dp]
    event = [1,0,1,0,0,1,1,0,1,0,0,1]
    x(:,1) = [1.0_dp,0.2_dp,-0.6_dp,0.7_dp,1.3_dp,-0.9_dp,0.4_dp,-0.3_dp,0.5_dp, &
        -1.1_dp,0.0_dp,-0.2_dp]
    fit = kernel_survfunc_right(t,event,x,bw_factor=1.0_dp)
    if (fit%status /= 0) then
        print *, trim(fit%message)
        error stop 'Kernel survival failed'
    end if
    print '(a,f10.5)', 'Bandwidth: ',fit%bandwidth
    print '(a)', 'Event time    Marginal survival'
    do i = 1, size(fit%surv_times)
        print '(f10.3,5x,f12.6)', fit%surv_times(i),fit%surv_prob(i)
    end do
end program kernel_survival_example
