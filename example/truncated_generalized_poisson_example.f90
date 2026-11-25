! SPDX-License-Identifier: MIT
program truncated_generalized_poisson_example
    !! GP-1 and GP-2 regression conditional on observing counts > 0.
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : truncated_generalized_poisson_fit, truncated_generalized_poisson_results
    implicit none
    integer, parameter :: n=150
    integer :: y(n),i,p
    real(dp) :: x(n,2)
    real(dp), allocatable :: mean(:),probs(:,:)
    type(truncated_generalized_poisson_results) :: fit
    logical :: valid

    x(:,1)=1.0_dp
    do i=1,n
        x(i,2)=real(i-75,dp)/75.0_dp
        y(i)=1+mod(7*i+int(2*x(i,2)),9)
    end do
    do p=1,2
        fit=truncated_generalized_poisson_fit(y,x,p=p,truncation=0)
        if (fit%status/=0) error stop trim(fit%message)
        mean=fit%predict(x(1:3,:),valid=valid)
        if (.not.valid) error stop 'GP conditional prediction failed'
        probs=fit%predict_prob(x(1:3,:),[0,1,2,3],valid=valid)
        if (.not.valid) error stop 'GP probability prediction failed'
        print '(a,i0)', 'GP power: ',p
        print '(a,3f12.6)', 'Parameters (constant, slope, alpha): ',fit%params
        print '(a,f12.6)', 'Conditional log likelihood: ',fit%llf
        print '(a,3f12.6)', 'First three truncated means: ',mean
        print '(a,4f12.6)', 'First row P(Y=0,1,2,3 | Y>0): ',probs(1,:)
    end do
end program truncated_generalized_poisson_example
