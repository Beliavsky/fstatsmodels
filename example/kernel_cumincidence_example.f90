program kernel_cumincidence_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : kernel_cumincidence_right, kernel_cumincidence_results
    implicit none
    type(kernel_cumincidence_results) :: fit
    real(dp) :: t(12), x(12,1)
    integer :: event(12), i
    t = [0.8_dp,1.2_dp,1.5_dp,2.0_dp,2.4_dp,2.9_dp,3.2_dp,3.5_dp,4.0_dp,4.5_dp,5.0_dp,6.0_dp]
    event = [1,0,2,0,0,1,2,0,1,0,0,2]
    x(:,1) = [1.0_dp,0.2_dp,-0.6_dp,0.7_dp,1.3_dp,-0.9_dp,0.4_dp,-0.3_dp,0.5_dp,-1.1_dp,0.0_dp,-0.2_dp]
    fit = kernel_cumincidence_right(t,event,x,bw_factor=1.0_dp)
    if (fit%status /= 0) then
        print *, trim(fit%message)
        error stop 'Kernel cumulative incidence failed'
    end if
    print '(a,f10.5)', 'Bandwidth: ',fit%bandwidth
    print '(a)', '      Time       Cause 1       Cause 2       Event-free survival'
    do i = 1, size(fit%times)
        print '(f10.3,3f14.6)', fit%times(i),fit%cinc(i,:),fit%survival(i)
    end do
end program kernel_cumincidence_example
