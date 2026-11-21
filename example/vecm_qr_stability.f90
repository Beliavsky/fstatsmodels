! SPDX-License-Identifier: MIT
! Demonstrate stable VECM nuisance regressions with column-equilibrated QR.
program vecm_qr_stability
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results
    implicit none
    integer, parameter :: dp=real64, n=280
    real(dp) :: y(n,3), x(n,2), u,v,z,t,s1
    type(vecm_results) :: fit, rescaled
    integer :: i
    u=0.0_dp
    v=0.0_dp
    z=0.0_dp
    do i=1,n
        t=real(i,dp)
        s1=sin(0.23_dp*t)+0.4_dp*cos(0.33_dp*t*t)
        x(i,:)=[s1,s1+1.0e-7_dp*cos(0.31_dp*t*t)]
        u=u+0.032_dp+0.24_dp*sin(0.47_dp*t*t)+0.18_dp*cos(1.12_dp*t)+0.03_dp*s1
        v=v+0.018_dp+0.19_dp*cos(0.51_dp*t*t)+0.13_dp*sin(0.78_dp*t)
        z=0.48_dp*z+0.23_dp*sin(0.39_dp*t*t)+0.1_dp*cos(0.15_dp*t)
        y(i,:)=[u,v,0.8_dp*u-0.25_dp*v+z]
    end do
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=1,deterministic='co',exog=x)
    if (fit%status/=0) then
        print *,trim(fit%message)
        error stop 'VECM QR fitting failed'
    end if
    x(:,1)=x(:,1)*1.0e6_dp
    x(:,2)=x(:,2)*1.0e-3_dp
    rescaled=vecm_fit(y,1,1,deterministic='co',exog=x)
    if (rescaled%status/=0) error stop 'VECM rescaled fit failed'
    print *, 'Log likelihood:',fit%llf
    print *, 'Alpha:',fit%alpha
    print *, 'Beta:',fit%beta
    print *, 'Maximum fitted-value difference after unit rescaling:', &
        maxval(abs(fit%fittedvalues-rescaled%fittedvalues))
end program vecm_qr_stability
