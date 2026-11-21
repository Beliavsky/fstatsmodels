! SPDX-License-Identifier: MIT
program test_ardl_selection
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_ardl, only : ardl_order_selection_results, ardl_select_order
    implicit none
    integer, parameter :: dp=real64
    integer :: un, ncase, icase, n, k, nf, maxlag, maxorder, causal, p, nparams
    integer :: passed, failed, j
    integer, allocatable :: orders(:)
    real(dp), allocatable :: y(:), x(:,:), fixed(:,:), ref(:)
    real(dp) :: maxerr, err
    character(len=3) :: tr
    character(len=4) :: criterion
    type(ardl_order_selection_results) :: res
    open(newunit=un,file='test/fixtures/ardl_selection.dat',status='old',action='read')
    read(un,*) ncase
    failed=0
    passed=0
    maxerr=0.0_dp
    do icase=1,ncase
        read(un,*) n, k, nf, maxlag, maxorder, causal, tr, criterion
        allocate(y(n),x(n,k),fixed(n,nf),orders(k))
        read(un,*) y
        read(un,*) x
        if (nf>0) read(un,*) fixed
        read(un,*) p
        read(un,*) orders
        read(un,*) nparams
        allocate(ref(nparams))
        read(un,*) ref
        res=ardl_select_order(y,maxlag,x,maxorder,ic=criterion,trend=tr, &
                              causal=causal==1,fixed=fixed)
        if (res%status /= 0) then
            print '(a,i0,1x,a)', 'FAILED selection case ',icase,trim(res%message)
            failed=failed+1
        else if (res%lags /= p .or. any(res%order /= orders)) then
            print '(a,i0,a,i0,a,i0)', 'Mismatch selection case ',icase,' p=',res%lags,' expected ',p
            print *, 'order actual ',res%order,' expected ',orders
            failed=failed+1
        else if (size(res%model%regression%params)/=nparams) then
            print *, 'Wrong number of parameters ',icase
            failed=failed+1
        else
            do j=1,nparams
                err=abs(res%model%regression%params(j)-ref(j)) / &
                    max(1.0_dp,abs(res%model%regression%params(j)),abs(ref(j)))
                maxerr=max(maxerr,err)
                if (err>1.0e-8_dp) then
                    failed=failed+1
                    print *, 'Wrong selected parameter ',icase,j,err
                end if
            end do
            passed=passed+1
        end if
        deallocate(y,x,fixed,orders,ref)
    end do
    print '(a,i0,a,i0,a,es12.4)', 'ARDL order-selection matches ',passed, &
        '; failures ',failed,'; max scaled coefficient error ',maxerr
    if (passed /= ncase .or. failed /= 0) error stop 'ARDL model selection mismatch'
end program test_ardl_selection
