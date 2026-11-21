! SPDX-License-Identifier: MIT
program test_conditional_mnlogit_four
    use, intrinsic :: iso_fortran_env, only: real64
    use statsmodels_conditional_mnlogit, only: conditional_mnlogit_fit, conditional_mnlogit_results
    implicit none
    integer, parameter :: dp=real64
    integer :: n,p,k,i,j,unit
    integer, allocatable :: y(:),groups(:)
    real(dp), allocatable :: x(:,:),ref(:,:),ref_bse(:,:)
    real(dp) :: ref_ll
    type(conditional_mnlogit_results) :: fit
    open(newunit=unit,file='test/data/conditional_mnlogit_four_reference.dat',status='old')
    read(unit,*) n,p,k
    allocate(y(n),groups(n),x(n,p),ref(p,k-1),ref_bse(p,k-1))
    do i=1,n
        read(unit,*) groups(i),y(i),x(i,:)
    end do
    do i=1,p
        read(unit,*) ref(i,:)
    end do
    do i=1,p
        read(unit,*) ref_bse(i,:)
    end do
    read(unit,*) ref_ll
    close(unit)
    fit=conditional_mnlogit_fit(y,x,groups)
    print *, 'Four-class ConditionalMNLogit status',fit%status
    if (fit%status/=0) error stop 'Four-class ConditionalMNLogit fit failed'
    if (maxval(abs(fit%params-ref))>4.0e-4_dp) error stop 'Four-class parameters differ from statsmodels'
    if (abs(fit%llf-ref_ll)>1.0e-4_dp) error stop 'Four-class log likelihood differs from statsmodels'
    if (maxval(abs(fit%bse-ref_bse))>7.0e-4_dp) error stop 'Four-class standard errors differ'
    do j=1,4
        print *, 'Four-class category count',j-1,count(y==j-1)
    end do
    print *, 'Four-class ConditionalMNLogit reference PASSED'
end program test_conditional_mnlogit_four
