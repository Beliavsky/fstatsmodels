! SPDX-License-Identifier: MIT
program conditional_regularized_example
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels, only: conditional_logit_fit_regularized, conditional_poisson_fit_regularized, &
        conditional_mnlogit_fit_regularized, conditional_results, conditional_mnlogit_results
    implicit none
    integer, parameter :: dp=real64, n=120, p=3
    integer :: i, g, y(n), counts(n), cat(n), groups(n)
    real(dp) :: x(n,p)
    type(conditional_results) :: fit
    type(conditional_mnlogit_results) :: mn

    ! Deterministic grouped data. Do not add a group intercept.
    do i=1,n
        g=(i-1)/4+1
        groups(i)=g
        x(i,1)=sin(0.37_dp*real(i,dp))
        x(i,2)=cos(0.19_dp*real(i,dp))
        x(i,3)=sin(1.71_dp*real(i,dp))
        y(i)=merge(1,0,x(i,1)+0.7_dp*sin(1.3_dp*real(i,dp))>0.0_dp)
        counts(i)=max(0,nint(exp(0.7_dp*x(i,1))+0.8_dp*cos(1.43_dp*real(i,dp))))
        cat(i)=mod(i+g,3)
    end do
    fit=conditional_logit_fit_regularized(y,x,groups,alpha=0.025_dp,l1_wt=0.8_dp)
    if (fit%status/=0) error stop fit%message
    print '(a,*(f13.6))', 'Elastic-net conditional logit coefficients: ',fit%params
    print '(a,es13.5)', 'KKT residual: ',fit%regularization%kkt_inf_norm

    fit=conditional_poisson_fit_regularized(counts,x,groups,alpha_vector=[0.01_dp,0.03_dp,0.05_dp], &
        l1_wt=0.5_dp,refit=.true.)
    if (fit%status/=0) error stop fit%message
    print '(a,*(f13.6))', 'Penalized conditional Poisson coefficients: ',fit%regularization%penalized_params
    print '(a,*(f13.6))', 'Refitted coefficients: ',fit%params
    print '(a,*(i4))', 'Selected indices: ',fit%regularization%selected

    mn=conditional_mnlogit_fit_regularized(cat,x,groups,alpha=0.03_dp,l1_wt=0.0_dp)
    if (mn%status/=0) error stop mn%message
    print *, 'Ridge conditional multinomial logit slopes by category:'
    do i=1,p
        print '(2f13.6)', mn%params(i,:)
    end do
end program conditional_regularized_example
