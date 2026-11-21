! SPDX-License-Identifier: MIT
! Reference comparisons against Python statsmodels.stats.diagnostic J and Cox.
program test_nonnested
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : compare_j, compare_cox, nonnested_results, ols, regression_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: y(:),x(:,:),z(:,:)
    real(dp) :: tj,pj,qc,pc,c01,v01,s2x,s2z,s2zx,max_error,error
    integer :: nc,idx,n,kx,kz,jdf,i,unit,ios,checks
    character(len=512) :: filename
    type(nonnested_results) :: jtest,ctest,jfit,cfit
    type(regression_results) :: rx,rz
    filename='test/fixtures/nonnested_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),action='read',status='old',iostat=ios)
    if (ios/=0) error stop 'Failed to open non-nested reference fixture'
    read(unit,*,iostat=ios) nc
    if (ios/=0 .or. nc<=0) error stop 'Bad non-nested reference header'
    max_error=0.0_dp
    checks=0
    do idx=1,nc
        read(unit,*,iostat=ios) n,kx,kz,tj,pj,jdf,qc,pc,c01,v01,s2x,s2z,s2zx
        if (ios/=0) error stop 'Failed to read non-nested reference case'
        allocate(y(n),x(n,kx),z(n,kz))
        do i=1,n
            read(unit,*,iostat=ios) y(i),x(i,:),z(i,:)
            if (ios/=0) error stop 'Failed to read non-nested reference sample'
        end do
        jtest=compare_j(y,x,z)
        ctest=compare_cox(y,x,z)
        if (jtest%status/=0 .or. ctest%status/=0) then
            print *, 'Case',idx,'J:',jtest%status,trim(jtest%message)
            print *, 'Case',idx,'Cox:',ctest%status,trim(ctest%message)
            error stop 'Non-nested reference comparison failed'
        end if
        call close_value('J t',jtest%statistic,tj)
        call close_value('J p',jtest%pvalue,pj)
        call close_value('Cox z',ctest%statistic,qc)
        call close_value('Cox p',ctest%pvalue,pc)
        call close_value('Cox c01',ctest%c01,c01)
        call close_value('Cox v01',ctest%v01,v01)
        call close_value('Cox sigma2_x',ctest%sigma2_x,s2x)
        call close_value('Cox sigma2_z',ctest%sigma2_z,s2z)
        call close_value('Cox sigma2_zx',ctest%sigma2_zx,s2zx)
        if (jtest%df_resid/=jdf) then
            print *, 'Case',idx,'J DF actual, expected',jtest%df_resid,jdf
            error stop 'Non-nested J residual degrees of freedom differ'
        end if
        checks=checks+1
        if (mod(idx,13)==0) then
            rx=ols(y,x)
            rz=ols(y,z)
            jfit=compare_j(rx,rz)
            cfit=compare_cox(rx,rz)
            if (jfit%status/=0 .or. cfit%status/=0) error stop 'Fitted-object overload failed'
            call close_value('fitted J t',jfit%statistic,tj)
            call close_value('fitted Cox z',cfit%statistic,qc)
        end if
        deallocate(y,x,z)
    end do
    close(unit)
    call check_invalid()
    print '(a,i0,a,i0,a,es12.4)', 'Non-nested tests PASS: ',nc, &
        ' reference pairs, ',checks,' checks, max scaled discrepancy ',max_error
contains
    subroutine close_value(name,actual,expected)
        character(len=*), intent(in) :: name         !! quantity under comparison
        real(dp), intent(in) :: actual               !! Fortran calculated statistic
        real(dp), intent(in) :: expected             !! statsmodels Python reference
        if (abs(actual)>huge(actual)) error stop 'Nonfinite non-nested statistic'
        error=abs(actual-expected)/max(1.0e-9_dp,abs(expected))
        max_error=max(max_error,error)
        if (error>2.0e-6_dp .and. abs(actual-expected)>2.0e-8_dp) then
            print *, 'Case',idx,trim(name),' actual=',actual,' expected=',expected,' error=',error
            error stop 'Non-nested mismatch against Python statsmodels'
        end if
        checks=checks+1
    end subroutine close_value
    subroutine check_invalid()
        real(dp) :: y0(30),x0(30,2),z0(30,2),z1(30,2)
        integer :: ii
        type(nonnested_results) :: a,b
        type(regression_results) :: rx0,rz0
        do ii=1,30
            y0(ii)=1.0_dp+0.2_dp*ii+cos(real(ii,dp)*0.45_dp)
            x0(ii,:)=[1.0_dp,real(ii,dp)]
            z0(ii,:)=[1.0_dp,real(ii,dp)**2]
        end do
        a=compare_j(y0,x0,x0)
        b=compare_cox(y0,x0,x0)
        if (a%status/=3 .or. b%status/=3) error stop 'Identical models should be nested'
        z1(:,1)=x0(:,1)
        z1(:,2)=x0(:,2)*3.0_dp
        a=compare_j(y0,x0,z1)
        if (a%status/=3) error stop 'Span-equivalent models should be nested'
        a=compare_j(y0(:29),x0,z0)
        if (a%status==0) error stop 'Mismatched observation counts accepted'
        a=compare_cox(y0(:29),x0,z0)
        if (a%status==0) error stop 'Mismatched Cox sizes accepted'
        rx0=ols(y0,x0)
        rz0=ols(y0+3.0_dp,z0)
        a=compare_j(rx0,rz0)
        b=compare_cox(rx0,rz0)
        if (a%status/=2 .or. b%status/=2) error stop 'Different dependent vectors accepted'
        a=compare_j(y0,x0,z0)
        b=compare_cox(y0,x0,z0)
        if (a%status/=0 .or. b%status/=0) error stop 'Valid non-nested example rejected'
    end subroutine check_invalid
end program test_nonnested
