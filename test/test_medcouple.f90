! SPDX-License-Identifier: MIT
program test_medcouple
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : medcouple
    implicit none
    integer, parameter :: dp=real64
    integer :: status, unit, ios, n, k, ncases, nchecks
    real(dp) :: expected, actual, scaled, maximum_error
    real(dp), allocatable :: x(:), z(:)
    real(dp) :: columns(5,3), rows(3,5), expected_values(3)
    real(dp), allocatable :: mc(:)
    character(len=1024) :: filename

    nchecks=0
    ncases=0
    maximum_error=0.0_dp
    call get_command_argument(1,filename,status=ios)
    if (ios==0 .and. len_trim(filename)>0) then
        open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
        if (ios/=0) error stop 'Cannot open medcouple fixture file'
        do
            read(unit,*,iostat=ios) n,expected
            if (ios<0) exit
            if (ios/=0) error stop 'Bad fixture header'
            allocate(x(n))
            read(unit,*,iostat=ios) x
            if (ios/=0) error stop 'Bad medcouple fixture vector'
            actual=medcouple(x,status)
            if (status/=0) then
                print *, 'Failed fixture ',ncases+1, ' status=',status
                error stop 'Unexpected medcouple diagnostic'
            end if
            scaled=abs(expected-actual)/(1.0_dp+abs(expected))
            maximum_error=max(maximum_error,scaled)
            if (scaled>2.0e-12_dp) then
                print *, 'MISMATCH fixture ',ncases+1,n,' expected=',expected,' actual=',actual, 'diff=',scaled
                error stop 'medcouple numeric reference mismatch'
            end if
            ncases=ncases+1
            nchecks=nchecks+1
            deallocate(x)
        end do
        close(unit)
    end if

    call check_close(medcouple([0.0_dp,0.0_dp,0.0_dp],status),0.0_dp,'all equal')
    if (status/=0) error stop 'equal observations failed'
    call check_close(medcouple([-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp]),0.0_dp,'symmetric')
    call check_close(medcouple([0.0_dp,1.0_dp,2.0_dp,3.0_dp,100.0_dp]),&
        -medcouple([0.0_dp,-1.0_dp,-2.0_dp,-3.0_dp,-100.0_dp]),'reflect')

    columns(:,1)=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp]
    columns(:,2)=[0.0_dp,0.0_dp,0.0_dp,1.0_dp,7.0_dp]
    columns(:,3)=[-5.0_dp,-4.0_dp,-3.0_dp,0.0_dp,0.0_dp]
    do k=1,3
        expected_values(k)=medcouple(columns(:,k))
    end do
    mc=medcouple(columns,status=status)
    if (status/=0 .or. size(mc)/=3) error stop 'matrix columns invalid'
    do k=1,3
        call check_close(mc(k),expected_values(k),'matrix column')
    end do
    rows=transpose(columns)
    mc=medcouple(rows,axis=2,status=status)
    if (status/=0 .or. size(mc)/=3) error stop 'matrix rows invalid'
    do k=1,3
        call check_close(mc(k),expected_values(k),'matrix row')
    end do
    mc=medcouple(columns(:,1:0),status=status)
    if (status/=1 .or. size(mc)/=0) error stop 'empty columns not rejected'
    mc=medcouple(rows,axis=0,status=status)
    if (status/=3 .or. size(mc)/=0) error stop 'bad axis not rejected'
    actual=medcouple([1.0_dp,2.0_dp],status)
    if (status/=1 .or. .not.ieee_is_nan(actual)) error stop 'small n not rejected'
    actual=medcouple([1.0_dp,ieee_value(0.0_dp,ieee_quiet_nan),3.0_dp],status)
    if (status/=2 .or. .not.ieee_is_nan(actual)) error stop 'non-finite not rejected'
    allocate(z(9000))
    z=[(real(k,dp),k=1,9000)]
    actual=medcouple(z,status)
    if (status/=3 .or. .not.ieee_is_nan(actual)) error stop 'kernel memory safety cap not enforced'
    deallocate(z)

    print '(a,i0,a,i0,a,es12.4)', 'medcouple PASS: ',ncases, &
        ' reference datasets, ',nchecks,' checks, max scaled error ',maximum_error
contains
    subroutine check_close(found,required,label)
        real(dp), intent(in) :: found        !! Observed statistic
        real(dp), intent(in) :: required     !! Expected statistic
        character(len=*), intent(in) :: label !! Assertion description
        if (abs(found-required)>1.0e-12_dp) then
            print *, trim(label),':',found,' versus ',required
            error stop 'medcouple test failure'
        end if
    end subroutine check_close
end program test_medcouple
