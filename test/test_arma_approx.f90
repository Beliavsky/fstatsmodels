! SPDX-License-Identifier: MIT
! Regression tests against Python statsmodels deconvolve/ar2arma.
program test_arma_approx
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
    use statsmodels, only : deconvolve, deconvolve_result, deconvolve_values, &
        deconvolution_results, ar2arma, ar2arma_values, ar2arma_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,io,ncase,c,na,nb,nflag,nq,nr,p,q,n,checks,failures,status,j
    real(dp) :: maxerr,err,obj
    real(dp), allocatable :: a(:),b(:),expected_q(:),expected_r(:),quot(:),rem(:), &
        target(:),exp_ar(:),exp_ma(:),ar_fit(:),ma_fit(:)
    type(deconvolution_results) :: dec
    type(ar2arma_results) :: fit

    checks=0
    failures=0
    maxerr=0.0_dp
    open(newunit=unit,file='test/fixtures/arma_deconvolve_reference.dat',status='old',iostat=io)
    if (io/=0) error stop 'Cannot open deconvolution reference fixture'
    read(unit,*) ncase
    do c=1,ncase
        read(unit,*) na,nb,nflag,nq,nr
        allocate(a(na),b(nb),expected_q(nq),expected_r(nr))
        if (na>0) read(unit,*) a
        if (nb>0) read(unit,*) b
        if (nq>0) read(unit,*) expected_q
        if (nr>0) read(unit,*) expected_r
        if (nflag<0) then
            dec=deconvolve_result(a,b)
        else
            dec=deconvolve_result(a,b,nflag)
        end if
        call check(dec%status==0,'deconvolve status',c)
        if (dec%status==0) then
            call check(size(dec%quotient)==nq .and. size(dec%remainder)==nr,'deconvolve shape',c)
            if (size(dec%quotient)==nq) then
                do j=1,nq
                    call compare(dec%quotient(j),expected_q(j),3.0e-11_dp,'quotient',c)
                end do
            end if
            if (size(dec%remainder)==nr) then
                do j=1,nr
                    call compare(dec%remainder(j),expected_r(j),3.0e-11_dp,'remainder',c)
                end do
            end if
        end if
        if (mod(c,21)==0) then
            if (nflag<0) then
                quot=deconvolve(a,b,status=status)
                call deconvolve_values(a,b,ar_fit,ma_fit,status=status)
            else
                quot=deconvolve(a,b,n=nflag,status=status)
                call deconvolve_values(a,b,ar_fit,ma_fit,n=nflag,status=status)
            end if
            call check(status==0,'deconvolve array status',c)
            if (size(quot)==nq) then
                call check(all(abs(quot-expected_q)<3.0e-11_dp),'array quotient',c)
            else
                call check(.false.,'array quotient size',c)
            end if
            if (size(ar_fit)==nq .and. size(ma_fit)==nr) then
                call check(all(abs(ar_fit-expected_q)<3.0e-11_dp),'subroutine quotient',c)
                call check(all(abs(ma_fit-expected_r)<3.0e-11_dp),'subroutine remainder',c)
            else
                call check(.false.,'subroutine quotient/remainder size',c)
            end if
        end if
        deallocate(a,b,expected_q,expected_r)
    end do
    close(unit)

    open(newunit=unit,file='test/fixtures/arma_ar2arma_reference.dat',status='old',iostat=io)
    if (io/=0) error stop 'Cannot open ar2arma reference fixture'
    read(unit,*) ncase
    do c=1,ncase
        read(unit,*) p,q,n
        allocate(target(n),exp_ar(p),exp_ma(q))
        read(unit,*) target
        read(unit,*) exp_ar
        read(unit,*) exp_ma
        read(unit,*) obj
        fit=ar2arma(target,p,q,n=n)
        call check(fit%status==0,'ARMA fit convergence',c)
        if (allocated(fit%ar) .and. allocated(fit%ma)) then
            call check(size(fit%ar)==p .and. size(fit%ma)==q,'ARMA fit shapes',c)
            if (size(fit%ar)==p .and. size(fit%ma)==q) then
                do j=1,p
                    call compare(fit%ar(j),exp_ar(j),2.0e-4_dp,'AR coefficient',c)
                end do
                do j=1,q
                    call compare(fit%ma(j),exp_ma(j),2.0e-4_dp,'MA coefficient',c)
                end do
            end if
            call compare(fit%objective,obj,1.0e-7_dp,'ARMA fit objective',c)
            call check(fit%p==p .and. fit%q==q .and. fit%n==n,'ARMA fit metadata',c)
            call check(size(fit%residuals)==n,'ARMA fit residuals',c)
        else
            call check(.false.,'ARMA fit result allocation',c)
        end if
        if (mod(c,18)==0) then
            call ar2arma_values(target,p,q,ar_fit,ma_fit,n=n,status=status)
            call check(status==0,'ARMA array subroutine status',c)
            if (status==0) then
                call check(size(ar_fit)==p .and. size(ma_fit)==q,'ARMA array subroutine shape',c)
                if (size(ar_fit)==p .and. size(ma_fit)==q) then
                    call check(all(abs(ar_fit-fit%ar)<2.0e-8_dp),'ARMA subroutine AR',c)
                    call check(all(abs(ma_fit-fit%ma)<2.0e-8_dp),'ARMA subroutine MA',c)
                end if
            end if
        end if
        deallocate(target,exp_ar,exp_ma)
    end do
    close(unit)

    dec=deconvolve_result([1.0_dp],[1.0_dp,2.0_dp])
    call check(dec%status==0 .and. size(dec%quotient)==0,'short numerator',0)
    call check(size(dec%remainder)==1,'short numerator remainder',0)
    dec=deconvolve_result([1.0_dp],[1.0_dp,2.0_dp],n=4)
    call check(dec%status==0 .and. size(dec%quotient)==4,'extended polynomial division',0)
    if (dec%status==0) then
        call compare(dec%quotient(4),-8.0_dp,1.0e-13_dp,'extended quotient',0)
        call compare(dec%remainder(5),16.0_dp,1.0e-13_dp,'extended remainder',0)
    end if
    dec=deconvolve_result([1.0_dp,2.0_dp],[1.0_dp],n=0)
    call check(dec%status==0 .and. size(dec%quotient)==0,'zero-length quotient',0)
    dec=deconvolve_result([1.0_dp],[0.0_dp])
    call check(dec%status==1,'zero divisor',0)
    dec=deconvolve_result([1.0_dp],[1.0_dp],n=-1)
    call check(dec%status==1,'negative quotient length',0)
    dec=deconvolve_result([ieee_value(0.0_dp,ieee_quiet_nan)],[1.0_dp])
    call check(dec%status==1,'nonfinite numerator',0)
    fit=ar2arma([1.0_dp,0.0_dp,0.0_dp],1,1,n=3)
    call check(fit%status==0 .and. fit%objective==0.0_dp,'constant polynomial',0)
    fit=ar2arma([1.0_dp,0.0_dp,0.0_dp],0,2,n=3)
    call check(fit%status==1,'invalid p',0)
    fit=ar2arma([1.0_dp,0.0_dp,0.0_dp],2,0,n=3)
    call check(fit%status==1,'invalid q',0)
    fit=ar2arma([1.0_dp,0.0_dp,0.0_dp],3,3,n=3)
    call check(fit%status==1,'underdetermined model',0)
    fit=ar2arma([1.0_dp,0.0_dp,0.0_dp],2,2,n=4)
    call check(fit%status==1,'mismatched target length',0)
    fit=ar2arma([1.0_dp,0.0_dp,0.0_dp],2,2,n=3,start=[0.0_dp])
    call check(fit%status==1,'invalid starting vector',0)
    print '(a,i0,a,es13.5)', 'ARMA approximation and deconvolution checks ',checks, &
        ', maximum scaled numerical discrepancy ',maxerr
    if (failures/=0) then
        print *, failures, ' reference checks failed'
        error stop 'ARMA approximation suite failed'
    end if
    print *, 'ARMA deconvolution and approximation suite passed'
contains
    subroutine check(ok,label,case_number)
        logical, intent(in) :: ok            !! true for successful check
        character(len=*), intent(in) :: label !! test description
        integer, intent(in) :: case_number   !! fixture index
        checks=checks+1
        if (.not.ok) then
            if (failures<40) print *, 'FAIL ',trim(label),' case ',case_number
            failures=failures+1
        end if
    end subroutine check

    subroutine compare(actual,expected,tolerance,label,case_number)
        real(dp), intent(in) :: actual       !! calculated value
        real(dp), intent(in) :: expected     !! Python reference value
        real(dp), intent(in) :: tolerance    !! scaled comparison tolerance
        character(len=*), intent(in) :: label !! statistic label
        integer, intent(in) :: case_number  !! fixture index
        err=abs(actual-expected)/max(1.0_dp,abs(expected))
        maxerr=max(maxerr,err)
        call check(err<=tolerance,label,case_number)
    end subroutine compare
end program test_arma_approx
