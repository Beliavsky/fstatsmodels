! SPDX-License-Identifier: MIT
! Example: deterministic multistart Gaussian VECM LR restrictions with diagnostics.
program example_vecm_multistart
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: vecm_fit, vecm_results, vecm_lr_results
    implicit none
    integer, parameter :: dp=real64, n=220
    integer :: i
    real(dp) :: y(n,4), rmat(1,12), q(1), u, v, z3, z4, t
    type(vecm_results) :: fit
    type(vecm_lr_results) :: lr

    u=0.0_dp
    v=0.0_dp
    z3=0.0_dp
    z4=0.0_dp
    do i=1,n
        t=real(i,dp)
        u=u+0.03_dp+0.19_dp*sin(0.37_dp*t*t)+0.06_dp*cos(0.13_dp*t)
        v=v+0.02_dp+0.21_dp*cos(0.41_dp*t*t)+0.07_dp*sin(0.17_dp*t)
        z3=0.4_dp*z3+0.17_dp*sin(0.73_dp*t*t)
        z4=0.5_dp*z4+0.15_dp*cos(0.61_dp*t*t)
        y(i,:)=[u,v,0.9_dp*u+0.1_dp*v+z3,-0.25_dp*u+0.7_dp*v+z4]
    end do
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=2,deterministic='co')
    if (fit%status/=0) error stop 'VECM fit failed'

    ! theta = [vec(alpha); vec(beta_free)], Fortran column-major order.
    ! Test alpha(4,1) + beta(4,2) = -1.1.
    rmat=0.0_dp
    rmat(1,4)=1.0_dp
    rmat(1,12)=1.0_dp
    q=[-1.1_dp]
    lr=fit%lr_joint_linear(rmat,q,nstarts=5)
    if (lr%status/=0) then
        print *, trim(lr%message)
        error stop 'Constrained likelihood optimization failed'
    end if
    print '(a,f13.7)', 'Likelihood-ratio statistic: ',lr%statistic
    print '(a,f13.7)', 'Asymptotic p-value: ',lr%pvalue
    print '(a,i0,a,i0)', 'Converged starts: ',lr%starts_converged,'/',lr%starts_attempted
    print '(a,i0)', 'Best start: ',lr%best_start
    print '(a,es12.4)', 'Projected gradient infinity norm: ',lr%gradient_inf_norm
    print '(a,i0)', 'Selected run iterations: ',lr%iterations
    print '(a,i0)', 'All restarts total iterations: ',lr%total_iterations
end program example_vecm_multistart
