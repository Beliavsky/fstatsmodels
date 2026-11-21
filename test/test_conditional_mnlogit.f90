! SPDX-License-Identifier: MIT
program test_conditional_mnlogit
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use statsmodels_conditional_mnlogit, only: conditional_mnlogit_fit, conditional_mnlogit_results
    implicit none
    integer, parameter :: dp=real64
    type(conditional_mnlogit_results) :: fit,fail
    integer :: n,p,k,i,ios,j,unit
    integer, allocatable :: y(:),grp(:)
    real(dp), allocatable :: x(:,:),ref(:,:),ref_bse(:,:)
    real(dp) :: expected_ll, total(3)
    open(newunit=unit,file='test/data/conditional_mnlogit_reference.dat',status='old',iostat=ios)
    if (ios/=0) error stop 'Missing ConditionalMNLogit reference data'
    read(unit,*) n,p,k
    allocate(y(n),grp(n),x(n,p),ref(p,k-1),ref_bse(p,k-1))
    do i=1,n
        read(unit,*) grp(i),y(i),x(i,:)
    end do
    do j=1,p
        read(unit,*) ref(j,:)
    end do
    do j=1,p
        read(unit,*) ref_bse(j,:)
    end do
    read(unit,*) expected_ll
    close(unit)
    fit=conditional_mnlogit_fit(y,x,grp)
    print *, 'ConditionalMNLogit status',fit%status,trim(fit%message)
    if (fit%status/=0 .or. .not.fit%converged) error stop 'ConditionalMNLogit did not converge'
    print *, 'Fortran coefficients', fit%params
    print *, 'Python coefficients', ref
    print *, 'log likelihood',fit%llf,expected_ll
    print *, 'Standard errors',fit%bse
    if (maxval(abs(fit%params-ref))>3.0e-4_dp) error stop 'ConditionalMNLogit coefficient mismatch'
    if (abs(fit%llf-expected_ll)>3.0e-5_dp) error stop 'ConditionalMNLogit llf mismatch'
    if (maxval(abs(fit%bse-ref_bse))>6.0e-4_dp) error stop 'ConditionalMNLogit BSE mismatch'
    if (fit%n_groups_used/=36 .or. fit%nobs_used/=146) error stop 'Informative group filtering wrong'
    if (size(fit%fitted_probabilities,1)/=n .or. size(fit%fitted_probabilities,2)/=3) &
        error stop 'Probability matrix has incorrect shape'
    do i=1,n
        if (ieee_is_nan(fit%fitted_probabilities(i,1))) cycle
        if (abs(sum(fit%fitted_probabilities(i,:))-1.0_dp)>2.0e-10_dp) &
            error stop 'Conditional categorical probabilities do not sum to one'
    end do
    do j=1,40
        total=0.0_dp
        do i=1,n
            if (grp(i)/=100000-101*(j-1)) cycle
            if (ieee_is_nan(fit%fitted_probabilities(i,1))) cycle
            total=total+fit%fitted_probabilities(i,:)
        end do
        if (sum(total)==0.0_dp) cycle
        do k=1,3
            if (abs(total(k)-real(count(grp==100000-101*(j-1) .and. y==k-1),dp))>1.0e-8_dp) &
                error stop 'Group conditional fitted totals differ from observed totals'
        end do
    end do
    fail=conditional_mnlogit_fit(y(:5),x(:5,:),grp(:4))
    if (fail%status==0) error stop 'Input shape check failed'
    print *, 'ConditionalMNLogit frozen reference PASSED'
end program test_conditional_mnlogit
