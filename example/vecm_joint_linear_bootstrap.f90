! SPDX-License-Identifier: MIT
! Demonstrate residual-bootstrap LR inference under a fully coupled VECM null.
program example_vecm_joint_linear_bootstrap
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_bootstrap_results
    implicit none
    integer, parameter :: dp=real64, n=260
    integer :: i
    real(dp) :: y(n,4), coupled(2,12), targets(2), t, u, v, z3, z4
    real(dp) :: e1, e2, e3, e4
    type(vecm_results) :: fit
    type(vecm_lr_bootstrap_results) :: boot
    u=0.0_dp
    v=0.0_dp
    z3=0.0_dp
    z4=0.0_dp
    do i=1,n
        t=real(i,dp)
        e1=0.29_dp*sin(0.33_dp*t*t)+0.20_dp*cos(0.91_dp*t)+0.12_dp*sin(0.07_dp*t)
        e2=0.29_dp*cos(0.38_dp*t*t)+0.25_dp*sin(0.72_dp*t)+0.07_dp*cos(0.081_dp*t)
        e3=0.20_dp*sin(0.69_dp*t*t)+0.27_dp*cos(1.07_dp*t)+0.13_dp*cos(0.12_dp*t)
        e4=0.22_dp*cos(0.55_dp*t*t)+0.18_dp*sin(0.93_dp*t)+0.16_dp*sin(0.16_dp*t)
        u=u+0.02_dp+e1
        v=v+0.015_dp+e2
        z3=0.48_dp*z3+e3
        z4=0.65_dp*z4+e4
        y(i,:)=[u,v,0.9_dp*u+0.1_dp*v+z3,-0.25_dp*u+0.7_dp*v+z4]
    end do
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=2,deterministic='co')
    if (fit%status/=0) error stop 'VECM fitting failed'
    ! Fortran column-major parameter vector: [vec(alpha); vec(beta_free)].
    ! Two coupled restrictions, each containing alpha and beta terms.
    coupled=0.0_dp
    coupled(1,4)=1.0_dp
    coupled(1,12)=1.0_dp
    coupled(2,2)=1.0_dp
    coupled(2,8)=1.0_dp
    coupled(2,9)=0.1_dp
    targets=[-1.1_dp,-0.2_dp]
    ! Use at least 999 replications for applied inference; 12 here for speed.
    boot=fit%lr_joint_linear_bootstrap(coupled,targets,12,seed=429)
    if (boot%status/=0) then
        print *, trim(boot%message)
        error stop 'Coupled null bootstrap failed'
    end if
    print '(a,f12.6)', 'Observed LR: ',boot%observed%statistic
    print '(a,f12.6)', 'Asymptotic p-value: ',boot%observed%pvalue
    print '(a,f12.6)', 'Bootstrap p-value: ',boot%pvalue
    print '(a,f12.6)', 'Bootstrap 95% critical value: ',boot%critical_value
    print '(a,i0,a,i0)', 'Successful replications: ',boot%successful,'/',boot%replications
end program example_vecm_joint_linear_bootstrap
