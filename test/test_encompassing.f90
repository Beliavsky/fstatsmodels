! SPDX-License-Identifier: MIT
program test_encompassing
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : compare_encompassing, encompassing_results, ols, regression_results
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: cov_names(0:5)=[character(len=12) :: &
        'nonrobust','HC0','HC1','HC2','HC3','HAC']
    real(dp), allocatable :: y(:),x(:,:),z(:,:)
    real(dp) :: fx,px,fz,pz,max_error
    integer :: nc,id,n,kx,kz,ci,bw,corr,dfnx,dfdx,dfnz,dfdz,i,unit,ios,checks
    character(len=512) :: filename
    type(encompassing_results) :: test,fit_test
    type(regression_results) :: rx,rz

    filename='test/fixtures/encompassing_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Could not open encompassing reference file'
    read(unit,*,iostat=ios) nc
    if (ios/=0 .or. nc<1) error stop 'Invalid encompassing reference count'
    checks=0
    max_error=0.0_dp
    do id=1,nc
        read(unit,*,iostat=ios) n,kx,kz,ci,bw,corr,fx,px,dfnx,dfdx,fz,pz,dfnz,dfdz
        if (ios/=0) error stop 'Invalid encompassing reference header'
        allocate(y(n),x(n,kx),z(n,kz))
        do i=1,n
            read(unit,*,iostat=ios) y(i),x(i,:),z(i,:)
            if (ios/=0) error stop 'Invalid encompassing reference rows'
        end do
        test=compare_encompassing(y,x,z,cov_type=trim(cov_names(ci)), &
                                  hac_lags=bw,hac_correction=corr/=0)
        if (test%status/=0) then
            print *, 'Failure at case',id,trim(test%message)
            error stop 'Encompassing test failed on reference input'
        end if
        call close_val('X F',test%x%statistic,fx)
        call close_val('X p',test%x%pvalue,px)
        call close_val('Z F',test%z%statistic,fz)
        call close_val('Z p',test%z%pvalue,pz)
        if (test%x%df_num/=dfnx .or. test%x%df_denom/=dfdx .or. &
            test%z%df_num/=dfnz .or. test%z%df_denom/=dfdz) then
            print *, 'Mismatch at case',id,'dfs:', test%x%df_num, test%x%df_denom, &
                     test%z%df_num, test%z%df_denom, 'expected:',dfnx,dfdx,dfnz,dfdz
            error stop 'Incorrect encompassing degrees of freedom'
        end if
        checks=checks+4
        if (mod(id,9)==0) then
            rx=ols(y,x)
            rz=ols(y,z)
            fit_test=compare_encompassing(rx,rz,cov_type=trim(cov_names(ci)), &
                                         hac_lags=bw,hac_correction=corr/=0)
            if (fit_test%status/=0) error stop 'Fitted model encompassing call failed'
            call close_val('fitted X F',fit_test%x%statistic,fx)
            call close_val('fitted Z F',fit_test%z%statistic,fz)
            checks=checks+4
        end if
        deallocate(y,x,z)
    end do
    close(unit)
    call invalid_tests()
    print '(a,i0,a,i0,a,es12.4)', 'Encompassing PASS: ',nc, &
        ' reference comparisons, ',checks,' checks; max scaled discrepancy ',max_error
contains
    subroutine close_val(name,actual,expected)
        character(len=*), intent(in) :: name    !! field being checked
        real(dp), intent(in) :: actual          !! computed Fortran result
        real(dp), intent(in) :: expected        !! Python statsmodels reference
        real(dp) :: difference,scale
        difference=abs(actual-expected)
        scale=max(1.0e-9_dp,abs(expected))
        max_error=max(max_error,difference/scale)
        if (difference>1.0e-8_dp .and. difference/scale>2.0e-6_dp) then
            print *, 'Mismatch case',id,trim(name),actual,expected,difference
            error stop 'Python comparison failed'
        end if
        checks=checks+1
    end subroutine close_val
    subroutine invalid_tests()
        real(dp) :: values(50), a(50,2), b(50,2), shifted(50),nan
        integer :: j
        type(encompassing_results) :: res
        type(regression_results) :: ra,rb
        do j=1,50
            values(j)=1.0_dp+sin(real(j,dp)*0.3_dp)
            a(j,:)=[1.0_dp,real(j,dp)/50.0_dp]
            b(j,:)=[1.0_dp,cos(real(j,dp)*0.2_dp)]
        end do
        res=compare_encompassing(values,a,a)
        if (res%status/=3) error stop 'Identical models should be rejected'
        res=compare_encompassing(values(:49),a,b)
        if (res%status/=1) error stop 'Mismatched number of rows accepted'
        res=compare_encompassing(values,a,b,cov_type='invalid')
        if (res%status/=5) error stop 'Unsupported covariance type accepted'
        res=compare_encompassing(values,a,b,cov_type='HAC',hac_lags=-1)
        if (res%status/=5) error stop 'Invalid negative HAC lags accepted'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        b(3,2)=nan
        res=compare_encompassing(values,a,b)
        if (res%status/=2) error stop 'Nonfinite regression data accepted'
        b(3,2)=cos(0.6_dp)
        shifted=values+1.0_dp
        ra=ols(values,a)
        rb=ols(shifted,b)
        res=compare_encompassing(ra,rb)
        if (res%status/=2) error stop 'Models with different responses accepted'
    end subroutine invalid_tests
end program test_encompassing
