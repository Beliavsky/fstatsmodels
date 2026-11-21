! SPDX-License-Identifier: MIT
! Regression tests against independently generated Python statsmodels 0.14.6.
program test_stability
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_stability
    use statsmodels_regression, only : regression_results, hypothesis_results, ols
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: mode(3)=[character(len=16) :: 'fitted','exog','princomp']
    character(len=16), parameter :: ct(5)=[character(len=16) :: 'nonrobust','HC0','HC1','HC2','HC3']
    integer :: checked=0
    real(dp) :: worst=0.0_dp
    call test_cusum()
    call test_hansen()
    call test_reset()
    call test_invalid()
    print '(a,i0,a,es12.4)', 'STABILITY PASS: ',checked, &
        ' independent reference cases, largest scaled discrepancy ',worst
contains
    subroutine check(got,ref,which,i,field)
        real(dp), intent(in) :: got           !! computed quantity
        real(dp), intent(in) :: ref           !! independently obtained reference
        character(len=*), intent(in) :: which !! test family
        integer, intent(in) :: i            !! case number
        character(len=*), intent(in) :: field !! compared field
        real(dp) :: delta
        if (.not.ieee_is_finite(got) .or. .not.ieee_is_finite(ref)) then
            print *, 'Nonfinite value:',which,i,field,got,ref
            error stop 1
        end if
        delta=abs(got-ref)/(1.0_dp+abs(ref))
        worst=max(worst,delta)
        if (delta>merge(2.0e-5_dp,8.0e-8_dp,which=='RESET-PC')) then
            print '(a,1x,a,1x,i0,1x,a,4es19.9)', &
                'Mismatch:',which,i,field,got,ref,delta,worst
            error stop 1
        end if
    end subroutine check

    subroutine test_cusum()
        type(cusum_results) :: z
        integer :: u,nc,i,n,ddof
        real(dp), allocatable :: r(:)
        real(dp) :: expected(2)
        open(newunit=u,file='test/fixtures/stability_cusum.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,ddof
            allocate(r(n))
            read(u,*) r
            read(u,*) expected
            z=breaks_cusumolsresid(r,ddof)
            if (z%status/=0) then
                print *, 'CUSUM status failure:',i,trim(z%message)
                error stop 1
            end if
            call check(z%statistic,expected(1),'CUSUM',i,'stat')
            call check(z%pvalue,expected(2),'CUSUM',i,'pvalue')
            call check(z%critical_values(1),1.63_dp,'CUSUM',i,'1pct')
            checked=checked+1
            deallocate(r)
        end do
        close(u)
    end subroutine test_cusum

    subroutine test_hansen()
        type(hansen_results) :: z
        type(regression_results) :: fit
        integer :: u,nc,i,n,k
        real(dp), allocatable :: x(:,:),y(:)
        real(dp) :: expected
        open(newunit=u,file='test/fixtures/stability_hansen.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,k
            allocate(x(n,k),y(n))
            read(u,*) x
            read(u,*) y
            read(u,*) expected
            fit=ols(y,x)
            if(fit%status/=0) error stop 'OLS fit for Hansen failed'
            z=breaks_hansen(fit)
            if (z%status/=0) then
                print *, 'Hansen status failure:',i,trim(z%message)
                error stop 1
            end if
            call check(z%statistic,expected,'Hansen',i,'stat')
            call check(z%critical_values(4),4.52_dp,'Hansen',i,'crit')
            checked=checked+1
            deallocate(x,y)
        end do
        close(u)
    end subroutine test_hansen

    subroutine test_reset()
        type(hypothesis_results) :: z
        type(regression_results) :: fit
        integer :: u,nc,i,n,k,m,c,f,np
        integer, allocatable :: powers(:)
        real(dp), allocatable :: x(:,:),y(:)
        real(dp) :: expected(4)
        open(newunit=u,file='test/fixtures/stability_reset.txt',status='old')
        read(u,*) nc
        do i=1,nc
            read(u,*) n,k,m,c,f,np
            allocate(x(n,k),y(n),powers(np))
            read(u,*) powers
            read(u,*) x
            read(u,*) y
            read(u,*) expected
            fit=ols(y,x)
            if (fit%status/=0) error stop 'OLS fit for RESET failed'
            z=linear_reset(fit,test_type=mode(m),cov_type=ct(c),use_f=f==1,powers=powers)
            if (z%status/=0) then
                print *, 'RESET status failure:',i,m,c,trim(z%message)
                error stop 1
            end if
            if (m==3) then
                call check(z%statistic,expected(1),'RESET-PC',i,'stat')
            else
                call check(z%statistic,expected(1),'RESET',i,'stat')
            end if
            if (m==3) then
                call check(z%pvalue,expected(2),'RESET-PC',i,'pvalue')
            else
                call check(z%pvalue,expected(2),'RESET',i,'pvalue')
            end if
            call check(real(z%df_num,dp),expected(3),'RESET',i,'df_num')
            if(f==1) call check(real(z%df_denom,dp),expected(4),'RESET',i,'df_denom')
            checked=checked+1
            deallocate(x,y,powers)
        end do
        close(u)
    end subroutine test_reset

    subroutine test_invalid()
        type(cusum_results) :: c
        type(hansen_results) :: h
        type(hypothesis_results) :: w
        type(regression_results) :: fit
        real(dp) :: y(6),x(6,2)
        integer :: i
        c=breaks_cusumolsresid([0.0_dp,0.0_dp,0.0_dp])
        if(c%status==0) error stop 'CUSUM accepted zero residual variance'
        c=breaks_cusumolsresid([1.0_dp,-1.0_dp],2)
        if(c%status==0) error stop 'CUSUM accepted ddof==n'
        do i=1,6
            x(i,1)=1.0_dp
            x(i,2)=real(i,dp)
            y(i)=real(i,dp)**2
        end do
        fit=ols(y,x)
        h=breaks_hansen(fit)
        if(h%status/=0) error stop 'Hansen rejected a valid model'
        w=linear_reset(fit,power=1)
        if(w%status==0) error stop 'RESET accepted power=1'
        w=linear_reset(fit,test_type='nonesuch')
        if(w%status==0) error stop 'RESET accepted invalid mode'
        w=linear_reset(fit,powers=[2,2])
        if(w%status==0) error stop 'RESET accepted duplicate powers'
        w=linear_reset(fit,powers=[2],test_type='fitted')
        if(w%status/=0) error stop 'RESET rejected a valid small model'
    end subroutine test_invalid
end program test_stability
