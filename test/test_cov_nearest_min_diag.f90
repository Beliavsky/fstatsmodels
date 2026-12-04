! SPDX-License-Identifier: MIT
program test_cov_nearest_min_diag
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels, only: cov_nearest, correlation_repair_results
    implicit none
    type(correlation_repair_results) :: fit,old
    real(dp), allocatable :: x(:,:),want(:,:),corr(:,:),sd(:),original(:,:)
    real(dp) :: t,floor_value,scale,err,worst,nan,inf,a(2,2)
    integer :: u,ncase,ic,n,method,raised,i,checks
    checks=0; worst=0.0_dp
    open(newunit=u,file='test/fixtures/cov_nearest_min_diag_reference.dat',status='old')
    read(u,*) ncase
    do ic=1,ncase
        read(u,*) n,method,t,floor_value,scale,raised
        allocate(x(n,n),want(n,n),corr(n,n),sd(n))
        do i=1,n
            read(u,*) x(i,:)
        end do
        original=x
        do i=1,n
            read(u,*) want(i,:)
        end do
        do i=1,n
            read(u,*) corr(i,:)
        end do
        read(u,*) sd
        if (method==1) then
            fit=cov_nearest(x,'clipped',t,min_diag=floor_value)
        else
            fit=cov_nearest(x,'nearest',t,min_diag=floor_value)
        end if
        if (fit%status/=0.and.fit%status/=2) then
            print *,ic,fit%message
            error stop 'repair status'
        end if
        err=maxval(abs(fit%matrix/scale-want/scale));call check(err,2.0e-8_dp,'covariance')
        err=maxval(abs(fit%correlation-corr));call check(err,2.0e-8_dp,'correlation')
        err=maxval(abs(fit%standard_deviation/sqrt(scale)-sd/sqrt(scale)))
        call check(err,2.0e-12_dp,'standard deviations')
        err=abs(fit%frobenius_change/scale-norm2(reshape(want/scale-x/scale,[n*n])))
        call check(err,2.0e-8_dp,'change norm')
        if (fit%n_diagonal_raised/=raised) error stop 'raised count'
        if (any(x/=original)) error stop 'input modified'
        do i=1,n
            if (fit%matrix(i,i)/=max(floor_value,x(i,i))) error stop 'exact diagonal'
        end do
        checks=checks+3+n
        if (raised==0) then
            if (method==1) then
                old=cov_nearest(x,'clipped',t)
            else
                old=cov_nearest(x,'nearest',t)
            end if
            call check(maxval(abs(old%matrix/scale-fit%matrix/scale)),2.0e-8_dp,'legacy parity')
        end if
        deallocate(x,want,corr,sd,original)
    end do
    close(u)
    a=reshape([0.0_dp,0.1_dp,0.1_dp,-2.0_dp],[2,2]);nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    fit=cov_nearest(a);call invalid()
    fit=cov_nearest(a,min_diag=0.0_dp);call invalid()
    fit=cov_nearest(a,min_diag=-1.0_dp);call invalid()
    fit=cov_nearest(a,min_diag=nan);call invalid()
    fit=cov_nearest(a,min_diag=inf);call invalid()
    fit=cov_nearest(a,method='unknown',min_diag=1.0_dp);call invalid()
    fit=cov_nearest(a,threshold=nan,min_diag=1.0_dp);call invalid()
    fit=cov_nearest(a,method='nearest',n_fact=0,min_diag=1.0_dp);call invalid()
    fit=cov_nearest(a,method='nearest',n_fact=huge(1),min_diag=1.0_dp);call invalid()
    fit=cov_nearest(a(:1,:),min_diag=1.0_dp);call invalid()
    a(1,2)=0.5_dp
    fit=cov_nearest(a,min_diag=1.0_dp);call invalid()
    print *, 'cov_nearest min_diag cases:',ncase,' checks:',checks,' max error:',worst
contains
    subroutine check(error,tolerance,label)
        real(dp), intent(in) :: error,tolerance
        character(len=*), intent(in) :: label
        if (.not.(error<=tolerance)) then
            print *,ic,label,error,tolerance
            error stop 'covariance reference mismatch'
        end if
        checks=checks+1;worst=max(worst,error)
    end subroutine
    subroutine invalid()
        if (fit%status/=1.or.allocated(fit%matrix)) error stop 'invalid input accepted'
        checks=checks+1
    end subroutine
end program
