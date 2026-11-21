! SPDX-License-Identifier: MIT
program mediation_example
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use statsmodels, only : mediation_fit, mediation_results, mediation_effect_names
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=96
    real(dp) :: y(n),med(n),xo(n,5),xm(n,3),t,c,noise
    integer :: i
    type(mediation_results) :: fit
    do i=1,n
        t=real(mod(i,2),dp)
        c=sin(real(i,dp)*0.31_dp)
        noise=cos(real(i,dp)*1.43_dp)
        med(i)=0.4_dp+0.9_dp*t+0.35_dp*c+0.25_dp*noise
        y(i)=0.8_dp+0.35_dp*t+0.95_dp*med(i)-0.2_dp*c+0.24_dp*sin(real(i,dp)*2.05_dp)
        xm(i,:)=[1.0_dp,t,c]
        xo(i,:)=[1.0_dp,t,med(i),c,t*med(i)]
    end do
    fit=mediation_fit(y,med,xo,xm,2,2,3,interaction_col=5, &
        n_rep=900,seed=601_int64)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'Mediation fit failed'
    end if
    print '(a)', 'Effect                        Estimate        95% lower        95% upper'
    do i=1,10
        print '(a24,3f17.5)', mediation_effect_names(i),fit%estimate(i),fit%ci_lower(i),fit%ci_upper(i)
    end do
end program mediation_example
