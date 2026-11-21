! SPDX-License-Identifier: MIT
! Goldfeld-Quandt regression comparisons with Python statsmodels 0.14.6.
program test_goldfeldquandt
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : het_goldfeldquandt, goldfeldquandt_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: y(:), x(:,:)
    real(dp) :: sf, df, fv, pv, mse1, mse2, max_scaled_error, err
    real(dp) :: split_value,drop_value
    integer :: n,k,idx,split_mode,drop_mode,alternative_index,df1,df2
    integer :: nc, case_num, row, iunit, ios, checks
    character(len=512) :: fixture_path
    character(len=12) :: alternative
    type(goldfeldquandt_results) :: result

    fixture_path='test/fixtures/goldfeldquandt_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,fixture_path)
    open(newunit=iunit,file=trim(fixture_path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open Goldfeld-Quandt reference fixture'
    read(iunit,*,iostat=ios) nc
    if (ios/=0 .or. nc<1) error stop 'Bad Goldfeld-Quandt fixture header'
    checks=0
    max_scaled_error=0.0_dp
    do case_num=1,nc
        read(iunit,*,iostat=ios) n,k,idx,split_mode,split_value,drop_mode,drop_value, &
            alternative_index,fv,pv,mse1,mse2,df1,df2
        if (ios/=0) error stop 'Cannot read GQ case header'
        allocate(y(n),x(n,k))
        do row=1,n
            read(iunit,*,iostat=ios) y(row),x(row,:)
            if (ios/=0) error stop 'Cannot read GQ case data'
        end do
        select case(alternative_index)
        case(1)
            alternative='increasing'
        case(2)
            alternative='decreasing'
        case(3)
            alternative='two-sided'
        case default
            error stop 'Bad GQ fixture alternative'
        end select
        result=calculate_case(y,x,idx,split_mode,split_value,drop_mode,drop_value,alternative)
        if (result%status/=0) then
            print *, 'Case ',case_num,' error ',result%status, trim(result%message)
            error stop 'GQ test failed'
        end if
        call check_close('F value',result%fvalue,fv)
        call check_close('p-value',result%pvalue,pv)
        call check_close('MSE first',result%mse_first,mse1)
        call check_close('MSE second',result%mse_second,mse2)
        if (result%df_first/=df1 .or. result%df_second/=df2) then
            print *, 'case',case_num,' actual DF',result%df_first,result%df_second, &
                ' expected',df1,df2
            error stop 'GQ degrees of freedom differ'
        end if
        checks=checks+2
        deallocate(y,x)
    end do
    close(iunit)
    call check_errors()
    print '(a,i0,a,i0,a,es12.4)', 'Goldfeld-Quandt PASS: ',nc, &
        ' reference cases, ',checks,' checks, max scaled discrepancy ',max_scaled_error
contains
    function calculate_case(y,x,idx,smode,sval,dmode,dval,alt) result(r)
        real(dp), intent(in) :: y(:)        !! dependent observations
        real(dp), intent(in) :: x(:,:)      !! design matrix
        integer, intent(in) :: idx         !! 1-based sort column, 0 means no ordering
        integer, intent(in) :: smode       !! 0 default, 1 integer split, 2 fractional split
        real(dp), intent(in) :: sval       !! split count or fraction
        integer, intent(in) :: dmode       !! 0 none, 1 count, 2 fraction
        real(dp), intent(in) :: dval       !! drop count or fraction
        character(len=*), intent(in) :: alt !! alternative
        type(goldfeldquandt_results) :: r
        select case(smode*3+dmode)
        case(0)
            r=het_goldfeldquandt(y,x,idx=idx,alternative=alt)
        case(1)
            r=het_goldfeldquandt(y,x,idx=idx,drop=int(dval),alternative=alt)
        case(2)
            r=het_goldfeldquandt(y,x,idx=idx,drop_fraction=dval,alternative=alt)
        case(3)
            r=het_goldfeldquandt(y,x,idx=idx,split=int(sval),alternative=alt)
        case(4)
            r=het_goldfeldquandt(y,x,idx=idx,split=int(sval),drop=int(dval),alternative=alt)
        case(5)
            r=het_goldfeldquandt(y,x,idx=idx,split=int(sval),drop_fraction=dval,alternative=alt)
        case(6)
            r=het_goldfeldquandt(y,x,idx=idx,split_fraction=sval,alternative=alt)
        case(7)
            r=het_goldfeldquandt(y,x,idx=idx,split_fraction=sval,drop=int(dval),alternative=alt)
        case(8)
            r=het_goldfeldquandt(y,x,idx=idx,split_fraction=sval,drop_fraction=dval,alternative=alt)
        case default
            error stop 'Invalid fixture split/drop modes'
        end select
    end function calculate_case

    subroutine check_close(name, actual, expected)
        character(len=*), intent(in) :: name !! quantity name
        real(dp), intent(in) :: actual       !! Fortran calculation
        real(dp), intent(in) :: expected     !! Python reference
        if (.not. (abs(actual) <= huge(actual))) then
            print *, 'Nonfinite ',name,' case ',case_num
            error stop 'Goldfeld-Quandt nonfinite result'
        end if
        err=abs(actual-expected)/max(abs(expected),1.0e-10_dp)
        max_scaled_error=max(max_scaled_error,err)
        checks=checks+1
        if (err>1.0e-7_dp) then
            print *, 'Mismatch ',name,' case ',case_num,' actual ',actual,' expected ',expected, ' err ',err
            error stop 'Goldfeld-Quandt reference mismatch'
        end if
    end subroutine check_close

    subroutine check_errors()
        real(dp) :: yy(12), xx(12,2), nan
        integer :: j
        yy=[(real(j,dp)+sin(real(j,dp)),j=1,12)]
        xx(:,1)=1.0_dp
        xx(:,2)=[(real(j,dp),j=1,12)]
        result=het_goldfeldquandt(yy,xx)
        if (result%status/=0) error stop 'default GQ failed'
        if (result%split/=6 .or. result%drop/=0) error stop 'default split wrong'
        result=het_goldfeldquandt(yy(1:10),xx)
        if (result%status==0) error stop 'unequal length must fail'
        result=het_goldfeldquandt(yy,xx,idx=3)
        if (result%status==0) error stop 'invalid idx must fail'
        result=het_goldfeldquandt(yy,xx,split=1)
        if (result%status==0) error stop 'too-small first subsample must fail'
        result=het_goldfeldquandt(yy,xx,drop=100)
        if (result%status==0) error stop 'invalid drop must fail'
        result=het_goldfeldquandt(yy,xx,alternative='two-sidedness')
        if (result%status==0) error stop 'unknown alternative must fail'
        result=het_goldfeldquandt(yy,xx,split=4,split_fraction=.5_dp)
        if (result%status==0) error stop 'mixed split modes must fail'
        result=het_goldfeldquandt(yy,xx,drop=2,drop_fraction=.1_dp)
        if (result%status==0) error stop 'mixed drop modes must fail'
        result=het_goldfeldquandt(yy,xx,split_fraction=1.0_dp)
        if (result%status==0) error stop 'invalid split fraction must fail'
        result=het_goldfeldquandt(yy,xx,drop_fraction=-.25_dp)
        if (result%status==0) error stop 'negative dropped fraction must fail'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        xx(4,2)=nan
        result=het_goldfeldquandt(yy,xx)
        if (result%status==0) error stop 'nonfinite exog must fail'
        xx(4,2)=4.0_dp
        ! A saturated design has no residual degrees of freedom.
        result=het_goldfeldquandt(yy(1:4),xx(1:4,:))
        if (result%status==0) error stop 'insufficient residual DF must fail'
    end subroutine check_errors
end program test_goldfeldquandt
