! SPDX-License-Identifier: MIT
! Two mutually exclusive event causes plus right censoring.
program competing_risks
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : cumincidence_right, cumincidence_results
    implicit none
    integer, parameter :: dp=real64, n=240
    real(dp) :: time(n), x1, x2, t, u, v, te, tc
    integer :: cause(n), group, i
    type(cumincidence_results) :: fit
    do i=1,n
        t=real(i,dp)
        x1=0.7_dp*sin(0.137_dp*t)+0.35_dp*cos(0.21_dp*t)
        x2=cos(0.087_dp*t)+0.2_dp*sin(0.27_dp*t)
        group=mod(i,2)
        u=modulo(0.6180339887498949_dp*t+0.171_dp,1.0_dp)
        v=modulo(0.4142135623730951_dp*t+0.293_dp,1.0_dp)
        te=-log(u)/exp(0.65_dp*x1-0.4_dp*x2+0.15_dp*real(group,dp))
        tc=-log(v)/0.48_dp
        cause(i)=0
        if (te<=tc) cause(i)=group+1
        time(i)=0.2_dp+0.1_dp*real(nint(10.0_dp*min(te,tc)),dp)
    end do
    fit=cumincidence_right(time,cause)
    if (fit%status/=0) error stop 'Competing-risks estimate failed'
    print '(a,i0)', 'Observed subjects: ',fit%nobs
    print '(a,i0)', 'Distinct causes: ',fit%n_causes
    print '(a,2f12.8)', 'Cause incidences at first time: ',fit%cinc(1,:)
    print '(a,2f12.8)', 'Cause SE at first time:         ',fit%cinc_se(1,:)
    print '(a,2f12.8)', 'Final cumulative incidence:    ',fit%cinc(size(fit%times),:)
    print '(a,f12.8)', 'Final event-free survival:     ',fit%survival(size(fit%times))
end program competing_risks
