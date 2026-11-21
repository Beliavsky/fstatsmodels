! SPDX-License-Identifier: MIT
! Independent Python statsmodels reference comparisons for recursive OLS.
program test_recursive_olsresiduals
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : ols, regression_results, recursive_ols_results, &
        recursive_olsresiduals, recursive_olsresiduals_from_data
    implicit none
    integer, parameter :: dp=real64
    type(recursive_ols_results) :: out, from_fit
    type(regression_results) :: fit
    integer :: u, nc, c, n, k, m, i, j, checks
    integer, allocatable :: order(:)
    real(dp), allocatable :: y(:), x(:,:), er(:), ep(:), es(:), ez(:), &
        eb(:,:), ec(:), elo(:), ehi(:)
    real(dp) :: lamda, alpha, sigma2, worst, delta
    character(len=240) :: path

    checks=0
    worst=0.0_dp
    path='test/fixtures/recursive_ols_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nc
    if (nc/=240) error stop 'incorrect recursive fixture count'
    do c=1,nc
        read(u,*) n,k,m,lamda,alpha
        allocate(y(n),x(n,k),order(n),er(n),ep(n),es(n),ez(n),eb(n,k), &
            ec(n-m+1),elo(n-m),ehi(n-m))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) order
        read(u,*) er
        read(u,*) ep
        read(u,*) es
        read(u,*) ez
        do i=1,n
            read(u,*) eb(i,:)
        end do
        read(u,*) ec
        read(u,*) elo
        read(u,*) ehi
        read(u,*) sigma2
        out=recursive_olsresiduals_from_data(y,x,skip=m,lamda=lamda,alpha=alpha,order_by=order)
        if (out%status/=0) then
            print *, 'Unexpected recursive OLS error in case ',c, ': ',trim(out%message)
            error stop 1
        end if
        if (out%skip/=m .or. out%nobs/=n .or. out%nvars/=k) error stop 'Metadata mismatch'
        if (size(out%rparams,1)/=n .or. size(out%rparams,2)/=k) error stop 'Beta shape mismatch'
        if (size(out%rcusum)/=n-m+1) error stop 'CUSUM shape mismatch'
        if (any(shape(out%rcusumci)/=[2,n-m])) error stop 'CUSUM band shape mismatch'
        call check(out%sigma2,sigma2,c,'sigma2')
        do i=1,m-1
            if (.not.ieee_is_nan(out%rresid(i))) error stop 'Warm-up residual must be NaN'
            if (.not.ieee_is_nan(out%rresid_standardized(i))) error stop 'Warm-up std must be NaN'
            if (.not.ieee_is_nan(out%rresid_scaled(i))) error stop 'Warm-up scaled must be NaN'
            if (.not.ieee_is_nan(out%rypred(i))) error stop 'Warm-up prediction must be NaN'
            if (.not.all(ieee_is_nan(out%rparams(i,:)))) error stop 'Warm-up beta must be NaN'
        end do
        do i=m,n
            call check(out%rresid(i),er(i),c,'rresid')
            call check(out%rypred(i),ep(i),c,'rypred')
            call check(out%rresid_scaled(i),es(i),c,'rresid_scaled')
            call check(out%rresid_standardized(i),ez(i),c,'rresid_standardized')
            do j=1,k
                call check(out%rparams(i,j),eb(i,j),c,'rparams')
            end do
        end do
        do i=1,n-m+1
            call check(out%rcusum(i),ec(i),c,'rcusum')
        end do
        do i=1,n-m
            call check(out%rcusumci(1,i),elo(i),c,'lower CI')
            call check(out%rcusumci(2,i),ehi(i),c,'upper CI')
        end do
        ! Check the statsmodels-like interface accepting a fitted OLS object.
        if (mod(c,7)==0) then
            fit=ols(y,x)
            if (fit%status/=0) error stop 'Reference data OLS fit failed'
            from_fit=recursive_olsresiduals(fit,skip=m,lamda=lamda,alpha=alpha,order_by=order)
            if (from_fit%status/=0) error stop 'OLS result wrapper failed'
            call check(from_fit%sigma2,sigma2,c,'fit sigma2')
            do i=m,n
                call check(from_fit%rresid(i),er(i),c,'fit rresid')
            end do
        end if
        deallocate(y,x,order,er,ep,es,ez,eb,ec,elo,ehi)
    end do
    close(u)
    call test_invalid()
    print '(a,i0,a,i0,a,es12.4)', 'RECURSIVE OLS PASS: reference datasets=',nc, &
        ', checks=',checks,', maximum scaled discrepancy=',worst
contains
    subroutine check(value,expected,case_id,label)
        real(dp), intent(in) :: value        !! observed value
        real(dp), intent(in) :: expected     !! reference value
        integer, intent(in) :: case_id       !! reference case ID
        character(len=*), intent(in) :: label !! value name
        if (.not.ieee_is_finite(value)) then
            print *, 'Nonfinite result:',case_id,label
            error stop 1
        end if
        delta=abs(value-expected)/(1.0_dp+abs(expected))
        worst=max(worst,delta)
        checks=checks+1
        if (delta>2.0e-9_dp) then
            print '(a,i0,1x,a,3(1x,es18.9))', 'Mismatch case=',case_id,label,value,expected,delta
            error stop 1
        end if
    end subroutine check

    subroutine test_invalid()
        real(dp) :: xx(10,2), yy(10)
        integer :: ord(10), t
        do t=1,10
            xx(t,:)=[1.0_dp,real(t,dp)]
            yy(t)=2.0_dp+real(t*t,dp)/11.0_dp
            ord(t)=t
        end do
        out=recursive_olsresiduals_from_data(yy,xx,skip=1)
        if(out%status==0) error stop 'Invalid skip unexpectedly passed'
        out=recursive_olsresiduals_from_data(yy,xx,skip=9)
        if(out%status==0) error stop 'Insufficient residual variance sample accepted'
        out=recursive_olsresiduals_from_data(yy,xx,lamda=-0.1_dp)
        if(out%status==0) error stop 'Negative ridge penalty accepted'
        out=recursive_olsresiduals_from_data(yy,xx,alpha=0.8_dp)
        if(out%status==0) error stop 'Invalid CUSUM confidence level accepted'
        ord(2)=ord(1)
        out=recursive_olsresiduals_from_data(yy,xx,order_by=ord)
        if(out%status==0) error stop 'Duplicate order_by entry accepted'
        out=recursive_olsresiduals_from_data(yy,xx(:,1:1),order_by=ord(:9))
        if(out%status==0) error stop 'Short order_by accepted'
        xx(:,2)=1.0_dp
        out=recursive_olsresiduals_from_data(yy,xx)
        if(out%status/=2) error stop 'Singular initial design accepted'
        xx(:,2)=0.0_dp
        out=recursive_olsresiduals_from_data(yy,xx,lamda=0.1_dp)
        if(out%status/=2) error stop 'Singular initial design allowed through ridge'
        checks=checks+8
    end subroutine test_invalid
end program test_recursive_olsresiduals
