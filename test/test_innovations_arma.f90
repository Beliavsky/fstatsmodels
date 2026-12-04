! SPDX-License-Identifier: MIT
program test_innovations_arma
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : innovations, innovations_estimation_results, armax_gls_fit, armax_gls_results
    use statsmodels_tsa, only : tsa_innovations => innovations
    implicit none
    integer, parameter :: dp=real64
    type(innovations_estimation_results) :: fit, other
    type(armax_gls_results) :: gls
    integer :: u, cases, glscases, c, n, p, q, m, level, dm, i, j, k, checks, failures
    real(dp), allocatable :: y(:), ac(:), ar(:), ma(:), x(:,:)
    real(dp) :: variance, beta(3), maxerr, nan
    checks=0; failures=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/innovations_arma_reference.dat',status='old',action='read')
    read(u,*) cases
    do c=1,cases
        read(u,*) n,p,q,m,dm,level
        allocate(y(n),ac(level+1),ar(p),ma(q))
        read(u,*) y
        read(u,*) ac
        read(u,*) variance
        if (m == -1) then
            fit=innovations(y,ma_order=q,demean=dm==1,ar_order=p)
        else
            fit=innovations(y,ma_order=q,demean=dm==1,ar_order=p,m=m)
        end if
        if (fit%status /= 0) then
            print *, 'Case',c,trim(fit%message)
            error stop 'ARMA innovations fit failed'
        end if
        call require(fit%recursion_level==level .and. fit%ar_order==p .and. fit%ma_order==q)
        call require(all(shape(fit%ar)==[q+1,p]) .and. all(shape(fit%ma)==[q+1,q]))
        call require(size(fit%acov)==level+1 .and. size(fit%sigma2)==q+1)
        do i=1,level+1
            call near(fit%acov(i)/ac(1),ac(i)/ac(1))
        end do
        do i=1,q+1
            call near(fit%sigma2(i)/ac(1),variance/ac(1))
            if (p>0) read(u,*) ar
            if (q>0) read(u,*) ma
            do j=1,p
                call near(fit%ar(i,j),ar(j))
            end do
            do j=1,q
                call near(fit%ma(i,j),ma(j))
            end do
            call require(size(fit%ar_coefficients(i-1))==p .and. size(fit%coefficients(i-1))==i-1)
        end do
        if (dm==1) then
            call near(fit%mean/maxval(abs(y)),sum(y/maxval(abs(y)))/real(n,dp))
        else
            call require(fit%mean==0.0_dp)
        end if
        deallocate(y,ac,ar,ma)
    end do
    close(u)
    open(newunit=u,file='test/fixtures/innovations_arma_gls_reference.dat',status='old',action='read')
    read(u,*) glscases
    do c=1,glscases
        read(u,*) n,p,q,m
        allocate(y(n),x(n,3),ar(p),ma(q))
        read(u,*) y
        do i=1,n
            read(u,*) x(i,:)
        end do
        if (m==-1) then
            gls=armax_gls_fit(y,x,p,q,arma_estimator='innovations',n_iter=3,add_intercept=.false.)
        else
            gls=armax_gls_fit(y,x,p,q,arma_estimator='innovations',n_iter=3,add_intercept=.false.,m=m)
        end if
        if (gls%status/=0) then
            print *, 'GLS case',c,trim(gls%message)
            error stop 'Innovations GLS failed'
        end if
        call require(gls%iterations==3)
        read(u,*) beta
        do k=1,3
            call near(gls%params_history(k,0),beta(k))
        end do
        do j=1,3
            read(u,*) beta
            if (p>0) read(u,*) ar
            if (q>0) read(u,*) ma
            read(u,*) variance
            do k=1,3
                call near(gls%params_history(k,j),beta(k))
            end do
            do k=1,p
                call near(gls%ar_history(k,j),ar(k))
            end do
            do k=1,q
                call near(gls%ma_history(k,j),ma(k))
            end do
            call near(gls%sigma2_history(j),variance)
        end do
        deallocate(y,x,ar,ma)
    end do
    close(u)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=innovations([1.0_dp,2.0_dp,3.0_dp],ar_order=1,ma_order=1,m=1)
    call require(fit%status==2)
    fit=innovations([1.0_dp,2.0_dp,3.0_dp],ar_order=1,ma_order=1,m=3)
    call require(fit%status==2)
    fit=innovations([1.0_dp,2.0_dp,3.0_dp],ar_order=-1)
    call require(fit%status==2)
    fit=innovations([1.0_dp,nan,3.0_dp],ar_order=1)
    call require(fit%status==1)
    fit=innovations([1.0_dp,1.0_dp,1.0_dp],ar_order=1)
    call require(fit%status/=0)
    fit=innovations([1.0_dp,0.0_dp,0.0_dp,-1.0_dp,0.0_dp,0.0_dp],ar_order=1,ma_order=1,m=2)
    call require(fit%status==3)
    call require(size(fit%ar_coefficients(0))==0)
    ! Legacy pure-MA path with exact zero autocovariances must zero-pad.
    fit=innovations([1.0_dp,0.0_dp,0.0_dp,-1.0_dp,0.0_dp,0.0_dp],ma_order=2)
    call require(fit%status==0)
    if (fit%status==0) call require(all(fit%ma==0.0_dp))
    allocate(y(100000))
    do i=1,size(y)
        y(i)=sin(0.123_dp*real(i,dp))+0.3_dp*cos(0.333_dp*real(i,dp))
    end do
    fit=innovations(y,ar_order=1,ma_order=1)
    other=tsa_innovations(y*1.0e140_dp,ar_order=1,ma_order=1)
    call require(fit%status==0 .and. other%status==0)
    if (fit%status==0 .and. other%status==0) then
        call near(fit%ar(2,1),other%ar(2,1))
        call near(fit%ma(2,1),other%ma(2,1))
        call near(fit%sigma2(2),other%sigma2(2)/1.0e280_dp)
    end if
    fit=innovations(y,ar_order=1,m=1025)
    call require(fit%status==2)
    print '(A,I0,A,I0,A,I0,A,ES14.6,A,I0)', 'ARMA cases ',cases,', GLS cases ',glscases, &
        ', checks ',checks,', maximum scaled difference ',maxerr,', failures ',failures
    if (failures/=0) error stop 'ARMA innovations tests failed'
contains
    subroutine require(ok)
        logical, intent(in) :: ok
        checks=checks+1
        if (.not.ok) then
            failures=failures+1
            print *, 'Validation failure at check',checks
        end if
    end subroutine require
    subroutine near(a,b)
        real(dp), intent(in) :: a,b
        real(dp) :: err
        checks=checks+1
        err=abs(a-b)/(1.0_dp+abs(b))
        if (.not.ieee_is_finite(err) .or. err>2.0e-8_dp) then
            failures=failures+1
            if (failures<=10) print *, 'Numerical failure at check',checks,a,b,err
        end if
        maxerr=max(maxerr,err)
    end subroutine near
end program test_innovations_arma
