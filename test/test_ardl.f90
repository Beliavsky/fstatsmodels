! SPDX-License-Identifier: MIT
program test_ardl
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_ardl, only: ardl_results, uecm_results, bounds_test_results, ardl_fit, uecm_fit
    implicit none
    integer, parameter :: dp=real64
    integer :: un, ncase, n, k, nf, p, causal, hb, steps, ic, mode, nn, z, j, b
    integer, allocatable :: q(:)
    real(dp), allocatable :: y(:), x(:,:), fx(:,:), xf(:,:), ff(:,:), ref(:), ref_fc(:), ref_lr(:)
    real(dp), allocatable :: fcast(:)
    real(dp) :: vals(4), bvalues(3), cv(4,2), adj, maxerr, nan
    character(len=3) :: trend
    integer :: failures, comparisons, passed
    type(ardl_results) :: a
    type(uecm_results) :: u
    type(bounds_test_results) :: bt
    failures=0
    comparisons=0
    passed=0
    maxerr=0.0_dp
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    open(newunit=un,file='test/fixtures/ardl_reference.dat',status='old',action='read')
    read(un,*) ncase
    do ic=1,ncase
        read(un,*) mode, n, k, nf, p, causal, hb, trend, steps
        allocate(q(k),y(n),x(n,k),fx(n,nf),xf(steps,k),ff(steps,nf))
        if (k > 0) read(un,*) q
        read(un,*) y
        if (k > 0) read(un,*) x
        if (nf > 0) read(un,*) fx
        if (mode == 1) then
            if (k > 0) read(un,*) xf
            if (nf > 0) read(un,*) ff
        end if
        read(un,*) nn
        allocate(ref(nn))
        read(un,*) ref
        read(un,*) vals
        if (mode == 1) then
            allocate(ref_fc(steps))
            read(un,*) ref_fc
            a=ardl_fit(y,p,x,order=q,trend=trim(trend),causal=causal==1,hold_back=hb,fixed=fx)
            if (a%status /= 0) then
                print '(a,i0,1x,a)', 'ARDL failure case ',ic,trim(a%message)
                failures=failures+1
            else
                call compare_vec('ARDL parameters', a%regression%params,ref,ic)
                call compare('ARDL LLF',a%llf,vals(1),ic)
                call compare('ARDL AIC',a%aic,vals(2),ic)
                call compare('ARDL BIC',a%bic,vals(3),ic)
                call compare('ARDL SSR',a%regression%ssr,vals(4),ic)
                if (size(a%regression%params) /= nn) failures=failures+1
                fcast=a%forecast(steps,xf,ff)
                call compare_vec('ARDL forecast',fcast,ref_fc,ic)
                passed=passed+1
            end if
            deallocate(ref_fc)
        else
            read(un,*) adj
            allocate(ref_lr(k))
            read(un,*) ref_lr
            u=uecm_fit(y,p,x,order=q,trend=trim(trend),causal=causal==1,hold_back=hb,fixed=fx)
            if (u%status /= 0) then
                print '(a,i0,1x,a)', 'UECM failure case ',ic,trim(u%message)
                failures=failures+1
            else
                call compare_vec('UECM parameters',u%regression%params,ref,ic)
                call compare('UECM LLF',u%llf,vals(1),ic)
                call compare('UECM AIC',u%aic,vals(2),ic)
                call compare('UECM BIC',u%bic,vals(3),ic)
                call compare('UECM SSR',u%regression%ssr,vals(4),ic)
                call compare('UECM adjustment',u%adjustment,adj,ic)
                do j=1,k
                    if (q(j)>=1) call compare('UECM long run',u%long_run(j),ref_lr(j),ic)
                    if (q(j)<1 .and. ieee_is_finite(u%long_run(j))) failures=failures+1
                end do
                passed=passed+1
            end if
            do b=1,5
                read(un,*) bvalues,cv
                if (u%status /= 0) cycle
                bt=u%bounds_test(b)
                if (bt%status /= 0) then
                    print '(a,i0,a,i0,1x,a)','BND failure case ',ic,' type ',b,trim(bt%message)
                    failures=failures+1
                else
                    call compare('PSS statistic',bt%statistic,bvalues(1),ic)
                    call compare_vec('PSS pvalues',bt%p_values,bvalues(2:3),ic)
                    call compare_vec('PSS critical',reshape(bt%critical_values,[8]),reshape(cv,[8]),ic)
                end if
            end do
            deallocate(ref_lr)
        end if
        deallocate(q,y,x,fx,xf,ff,ref)
    end do
    close(un)
    ! Input error tests do not abort the process.
    a=ardl_fit([1.0_dp,2.0_dp,3.0_dp],1)
    call check(a%status/=0,'short response')
    a=ardl_fit([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp],1,trend='bad')
    call check(a%status/=0,'bad trend')
    a=ardl_fit([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp],4)
    call check(a%status/=0,'insufficient degrees of freedom')
    a=ardl_fit([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp],2,hold_back=1)
    call check(a%status/=0,'holdback below maxlag')
    a=ardl_fit([1.0_dp,2.0_dp,3.0_dp,nan,5.0_dp],1)
    call check(a%status/=0,'nonfinite response')
    u=uecm_fit([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp],0, &
               reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp],[5,1]),order=[1])
    call check(u%status/=0,'UECM p=0 invalid')
    u=uecm_fit([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp],1, &
               reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp],[5,1]),order=[0])
    call check(u%status/=0,'UECM q=0 invalid')
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'ARDL+UECM cases ',passed, &
        '; comparisons ',comparisons, '; failures ',failures,'; maximum scaled error ',maxerr
    if (passed/=ncase .or. failures/=0) error stop 'ARDL/UECM reference check failed'
contains
    subroutine check(ok,description)
        logical, intent(in) :: ok            !! assertion condition
        character(len=*), intent(in) :: description !! diagnostic description
        if (.not. ok) then
            print '(a,a)', 'FAIL: ',description
            failures=failures+1
        end if
    end subroutine check
    subroutine compare(description,actual,expected,case_index)
        character(len=*), intent(in) :: description !! item
        real(dp), intent(in) :: actual           !! Fortran numerical result
        real(dp), intent(in) :: expected         !! Python numerical reference
        integer, intent(in) :: case_index       !! test case number
        real(dp) :: err
        comparisons=comparisons+1
        if (.not. ieee_is_finite(actual)) then
            failures=failures+1
            print '(a,i0,a,a)', 'Nonfinite case ',case_index,': ', description
            return
        end if
        err=abs(actual-expected)/max(1.0_dp,abs(expected),abs(actual))
        maxerr=max(maxerr,err)
        if (err>3.0e-8_dp) then
            failures=failures+1
            if (failures < 18) print '(a,i0,1x,a,3es15.5)', 'Mismatch case ',case_index,description, &
                actual, expected,err
        end if
    end subroutine compare
    subroutine compare_vec(description,actual,expected,case_index)
        character(len=*), intent(in) :: description !! array name
        real(dp), intent(in) :: actual(:)        !! Fortran values
        real(dp), intent(in) :: expected(:)      !! Python values
        integer, intent(in) :: case_index       !! test case number
        integer :: j
        if (size(actual)/=size(expected)) then
            failures=failures+1
            print '(a,i0,1x,a)', 'Size mismatch case ',case_index,description
            return
        end if
        do j=1,size(actual)
            call compare(description,actual(j),expected(j),case_index)
        end do
    end subroutine compare_vec
end program test_ardl
