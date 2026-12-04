! SPDX-License-Identifier: MIT
program multiple_breaks_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels_tsa, only : bai_perron_fit, multiple_break_results, bp_success
    implicit none
    integer, parameter :: n=120
    real(dp) :: y(n), x(n,2), t
    integer :: i,k
    type(multiple_break_results) :: fit
    do i=1,n
        t=real(i,dp)/real(n,dp)
        x(i,:)=[1.0_dp,t]
        if (i<=40) then
            y(i)=1.0_dp+2.0_dp*t
        else if (i<=80) then
            y(i)=5.0_dp-t
        else
            y(i)=-2.0_dp+3.0_dp*t
        end if
        y(i)=y(i)+0.15_dp*sin(2.7_dp*real(i,dp))
    end do
    fit=bai_perron_fit(y,x,max_breaks=4,min_size=15)
    if (fit%status/=bp_success) error stop 'Multiple-break fit failed'
    print *, 'BIC-selected break count:',fit%nbreaks
    print *, 'Breaks after observation:',fit%breaks
    print *, 'Regime intercepts and slopes:'
    do k=1,fit%nbreaks+1
        print *, k,fit%params(:,k)
    end do
    print *, 'Break count, SSR, AIC, BIC'
    do k=0,fit%max_breaks
        if (fit%feasible(k)) print *, k,fit%ssr_path(k),fit%aic(k),fit%bic(k)
    end do
    if (fit%nbreaks/=2) error stop 'Unexpected break count'
    if (any(fit%breaks/=[40,80])) error stop 'Unexpected break dates'
end program multiple_breaks_example
