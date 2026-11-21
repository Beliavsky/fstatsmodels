! SPDX-License-Identifier: MIT
! Quadratic Inference Function example; no external BLAS/LAPACK required.
program qif_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : qif_fit, qif_objective, qif_results, qif_objective_results
    implicit none
    integer, parameter :: n_group=36, n_per=4, n=n_group*n_per
    real(dp) :: x(n,3),y(n),time,cluster_term
    integer :: groups(n),g,t,i
    type(qif_results) :: fit
    type(qif_objective_results) :: check

    i=0
    do g=1,n_group
        cluster_term=0.15_dp*sin(real(g,dp)*1.7_dp)
        do t=1,3+mod(g,3)
            i=i+1
            time=real(i,dp)*0.15_dp
            groups(i)=100+5*g
            x(i,1)=1.0_dp
            x(i,2)=sin(time)+0.1_dp*real(t,dp)
            x(i,3)=cos(time*0.73_dp)+0.03_dp*real(g,dp)
            y(i)=0.7_dp+0.55_dp*x(i,2)-0.3_dp*x(i,3)+cluster_term+ &
                0.12_dp*sin(real(i,dp)*2.67_dp)
        end do
    end do
    fit=qif_fit(y,x,groups,family='gaussian',cov_struct='exchangeable', &
                maxiter=100,gtol=1.0e-7_dp)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'QIF example failed'
    end if
    check=qif_objective(y,x,groups,fit%params,'gaussian','exchangeable')
    if (check%status/=0) error stop 'QIF objective example failed'
    if (maxval(abs(check%gradient-fit%gradient))>1.0e-9_dp) &
        error stop 'Inconsistent QIF objective gradients'
    print '(a,3f12.6)', 'QIF coefficients: ',fit%params
    print '(a,f12.6,a,i0,a,l1)', 'QIF objective: ',fit%qif, &
        ', iterations: ',fit%iterations,', converged: ',fit%converged
    print '(a,3f12.6)', 'Standard errors: ',fit%bse
end program qif_example
