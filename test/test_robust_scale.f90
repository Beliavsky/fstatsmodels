! SPDX-License-Identifier: MIT
program test_robust_scale
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : robust_mad, robust_iqr, qn_scale, &
        huber_proposal2, huber_scale_fit, robust_scale_results
    implicit none
    integer :: unit, io, cases, idx, n, df, fixed, checks, i
    character(len=512) :: file
    real(dp) :: c, d, center, errmax, obs(8), calc(8)
    real(dp), allocatable :: a(:)
    type(robust_scale_results) :: fit, scale_fit

    file='test/fixtures/robust_scale_reference.dat'
    call get_command_argument(1,file,status=io)
    if (len_trim(file)==0 .or. io/=0) file='test/fixtures/robust_scale_reference.dat'
    open(newunit=unit,file=trim(file),action='read',status='old',iostat=io)
    if (io/=0) error stop 'Missing robust scale reference file'
    read(unit,*) cases
    checks=0
    errmax=0.0_dp
    do idx=1,cases
        read(unit,*) n,c,d,df,fixed,center
        allocate(a(n))
        read(unit,*) a
        read(unit,*) obs
        calc(1)=robust_mad(a)
        calc(2)=robust_mad(a,center=center)
        calc(3)=robust_iqr(a)
        calc(4)=qn_scale(a)
        calc(5)=qn_scale(a,c=1.0_dp)
        if (fixed==1) then
            fit=huber_proposal2(a,c=c,tol=1.0e-11_dp,max_iterations=200,location=center)
        else
            fit=huber_proposal2(a,c=c,tol=1.0e-11_dp,max_iterations=200)
        end if
        if (fit%status/=0) then
            print *, idx,'HUBER ERROR ',trim(fit%message)
            error stop 'Huber Proposal 2 did not converge'
        end if
        calc(6)=fit%location
        calc(7)=fit%scale
        scale_fit=huber_scale_fit(a,df,d=d,tol=1.0e-12_dp,max_iterations=100)
        if (scale_fit%status/=0) then
            print *, idx,'SCALE ERROR ',trim(scale_fit%message)
            error stop 'HuberScale did not converge'
        end if
        calc(8)=scale_fit%scale
        do i=1,8
            call compare(calc(i),obs(i),idx,i)
        end do
        deallocate(a)
    end do
    close(unit)
    if (ieee_is_finite(robust_mad([real(dp)::]))) error stop 'Empty sample MAD should be NaN'
    if (ieee_is_finite(robust_iqr([1.0_dp,2.0_dp],c=0.0_dp))) error stop 'Invalid IQR constant'
    if (ieee_is_finite(qn_scale([1.0_dp]))) error stop 'Qn requires two observations'
    call compare(qn_scale([1.0_dp,2.0_dp],c=1.0_dp),1.0_dp,0,1)
    fit=huber_proposal2([1.0_dp,2.0_dp])
    if (fit%status==0) error stop 'Huber accepted too few observations'
    scale_fit=huber_scale_fit([1.0_dp,2.0_dp,3.0_dp],5)
    if (scale_fit%status==0) error stop 'HuberScale accepted invalid df'
    print '(a,i0,a,i0,a,es12.4)', 'PASS robust scale: ',cases, &
        ' datasets, ',checks,' scalar comparisons, max scaled error ',errmax
contains
    subroutine compare(actual,expected,case_num,metric)
        real(dp), intent(in) :: actual  !! Fortran result
        real(dp), intent(in) :: expected !! Python reference
        integer, intent(in) :: case_num  !! test case
        integer, intent(in) :: metric    !! metric number
        real(dp) :: diff
        if (.not.ieee_is_finite(actual)) then
            print *, 'Nonfinite case/metric',case_num,metric
            error stop 'Nonfinite robust estimate'
        end if
        diff=abs(actual-expected)/(1.0_dp+abs(expected))
        errmax=max(errmax,diff)
        checks=checks+1
        if (diff>1.0e-8_dp) then
            print *, 'Case ',case_num,' metric ',metric,': expected',expected,' got',actual,' error',diff
            error stop 'Robust scale differs from statsmodels reference'
        end if
    end subroutine compare
end program test_robust_scale
