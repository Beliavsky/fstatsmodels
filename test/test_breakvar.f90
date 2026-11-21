! SPDX-License-Identifier: MIT
program test_breakvar
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_nan
    use statsmodels, only : breakvar_heteroskedasticity_test, breakvar_results, breakvar_matrix_results
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: alternatives(0:2)= &
        [character(len=12)::'two-sided','increasing','decreasing']
    integer :: nc,id,n,p,kind,h,aid,uf,i,j,unit,ios,checks
    integer, allocatable :: expected_dfn(:),expected_dfd(:)
    real(dp) :: spec,max_error
    real(dp), allocatable :: x(:,:),expected_stat(:),expected_p(:)
    type(breakvar_results) :: t1
    type(breakvar_matrix_results) :: tm
    character(len=512) :: filename

    filename='test/fixtures/breakvar_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open breakvar reference fixture'
    read(unit,*,iostat=ios) nc
    if (ios/=0 .or. nc<1000) error stop 'Bad breakvar dataset count'
    checks=0
    max_error=0.0_dp
    do id=1,nc
        read(unit,*,iostat=ios) n,p,kind,spec,h,aid,uf
        if (ios/=0) error stop 'Bad breakvar case header'
        allocate(x(n,p),expected_stat(p),expected_p(p),expected_dfn(p),expected_dfd(p))
        do j=1,p
            read(unit,*,iostat=ios) expected_stat(j),expected_p(j),expected_dfn(j),expected_dfd(j)
            if (ios/=0) error stop 'Bad breakvar expected results'
        end do
        do i=1,n
            read(unit,*,iostat=ios) x(i,:)
            if (ios/=0) error stop 'Bad breakvar observation'
        end do
        if (kind==0) then
            tm=breakvar_heteroskedasticity_test(x,subset_length=h, &
                alternative=trim(alternatives(aid)),use_f=(uf==1))
        else
            tm=breakvar_heteroskedasticity_test(x,subset_length=spec, &
                alternative=trim(alternatives(aid)),use_f=(uf==1))
        end if
        if (tm%status/=0 .or. any(tm%column_status/=0)) then
            print *, 'Failed case:', id,' status ',tm%status,' columns ',tm%column_status
            error stop 'breakvar reference returned an error'
        end if
        if (tm%subset_length/=h) error stop 'wrong subset length'
        checks=checks+1
        do j=1,p
            call near('statistic',tm%statistic(j),expected_stat(j))
            call near('pvalue',tm%pvalue(j),expected_p(j))
            if (tm%df_numerator(j)/=expected_dfn(j) .or. tm%df_denominator(j)/=expected_dfd(j)) then
                print *, 'wrong dof at case',id,'col',j,tm%df_numerator(j),tm%df_denominator(j), &
                    expected_dfn(j),expected_dfd(j)
                error stop 'wrong breakvar degrees of freedom'
            end if
            checks=checks+2
            if (mod(id,7)==0) then
                if (kind==0) then
                    t1=breakvar_heteroskedasticity_test(x(:,j),subset_length=h, &
                        alternative=trim(alternatives(aid)),use_f=(uf==1))
                else
                    t1=breakvar_heteroskedasticity_test(x(:,j),subset_length=spec, &
                        alternative=trim(alternatives(aid)),use_f=(uf==1))
                end if
                if (t1%status/=0 .or. t1%subset_length/=h) error stop 'scalar breakvar failed'
                if (t1%df_numerator/=expected_dfn(j) .or. t1%df_denominator/=expected_dfd(j)) &
                    error stop 'scalar breakvar df mismatch'
                call near('scalar statistic',t1%statistic,expected_stat(j))
                call near('scalar pvalue',t1%pvalue,expected_p(j))
                checks=checks+3
            end if
        end do
        deallocate(x,expected_stat,expected_p,expected_dfn,expected_dfd)
    end do
    close(unit)
    call edge_cases()
    print '(a,i0,a,i0,a,es12.4)', 'Breakvar PASS: ',nc,' datasets, ',checks, &
        ' numerical/metadata checks, maximum scaled discrepancy ',max_error
contains
    subroutine near(label,value,target)
        character(len=*), intent(in) :: label       !! diagnostic field
        real(dp), intent(in) :: value               !! Fortran value
        real(dp), intent(in) :: target              !! independent SciPy reference
        real(dp) :: error,relative
        error=abs(value-target)
        relative=error/max(1.0_dp,abs(target))
        max_error=max(max_error,relative)
        if (.not.(error<=5.0e-11_dp .or. relative<=1.0e-9_dp)) then
            print *, 'Mismatch at dataset',id,trim(label),value,target,error,relative
            error stop 'breakvar numerical mismatch'
        end if
        checks=checks+1
    end subroutine near
    subroutine edge_cases()
        real(dp) :: z(10),m(10,2),miss,big
        integer :: k
        type(breakvar_results) :: a,b,c
        type(breakvar_matrix_results) :: both
        do k=1,10
            z(k)=real(k,dp)
        end do
        miss=ieee_value(0.0_dp,ieee_quiet_nan)
        big=ieee_value(0.0_dp,ieee_positive_inf)
        a=breakvar_heteroskedasticity_test(z)
        if (a%status/=0 .or. a%subset_length/=3) error stop 'default fraction broken'
        a=breakvar_heteroskedasticity_test(z,subset_length=0.25_dp)
        if (a%status/=0 .or. a%subset_length/=2) error stop 'tie-even rounding broken'
        a=breakvar_heteroskedasticity_test(z,subset_length=0.0_dp)
        if (a%status/=1) error stop 'must reject zero fraction'
        a=breakvar_heteroskedasticity_test(z,subset_length=1.0_dp)
        if (a%status/=1) error stop 'must reject fraction >= 1'
        a=breakvar_heteroskedasticity_test(z,subset_length=1)
        if (a%status/=1) error stop 'must reject integer subset < 2'
        a=breakvar_heteroskedasticity_test(z,subset_length=11)
        if (a%status/=1) error stop 'must reject subset > n'
        a=breakvar_heteroskedasticity_test(z,alternative='greater')
        if (a%status/=2) error stop 'must reject invalid alternative'
        a=breakvar_heteroskedasticity_test(z,alternative='INCREASING')
        if (a%status/=0) error stop 'must accept case-insensitive alternative'
        a=breakvar_heteroskedasticity_test(z(:3),subset_length=2)
        if (a%status/=1) error stop 'must reject n < 4'
        z(1:2)=miss
        a=breakvar_heteroskedasticity_test(z,subset_length=3)
        if (a%status/=3 .or. .not.ieee_is_nan(a%pvalue)) &
            error stop 'must reject insufficient non-missing observations'
        z(1:2)=0.0_dp
        a=breakvar_heteroskedasticity_test(z,subset_length=2)
        if (a%status/=4) error stop 'must reject zero subset square sum'
        z(1)=big
        a=breakvar_heteroskedasticity_test(z,subset_length=2)
        if (a%status/=5) error stop 'must reject infinite residual'
        do k=1,10
            z(k)=real(k,dp)
        end do
        z(1)=miss
        a=breakvar_heteroskedasticity_test(z,subset_length=3,alternative='increasing')
        b=breakvar_heteroskedasticity_test(z,subset_length=3,alternative='decreasing')
        c=breakvar_heteroskedasticity_test(z,subset_length=3,alternative='two-sided')
        if (a%status/=0 .or. b%status/=0 .or. c%status/=0) error stop 'unbalanced sample broken'
        if (abs(a%pvalue+b%pvalue-1.0_dp)>1.0e-12_dp) error stop 'F tails not complementary'
        if (abs(a%statistic*b%statistic-1.0_dp)>1.0e-12_dp) error stop 'inverted statistics not reciprocal'
        if (c%df_numerator/=3 .or. c%df_denominator/=2) error stop 'wrong NaN counts'
        m(:,1)=z
        m(:,2)=z
        m(1:3,2)=miss
        both=breakvar_heteroskedasticity_test(m)
        if (both%status==0 .or. both%column_status(1)/=0 .or. both%column_status(2)/=3) &
            error stop 'must report per-column status on partial failure'
        both=breakvar_heteroskedasticity_test(m(:,:0))
        if (both%status/=1) error stop 'must reject zero-column matrix'
        checks=checks+17
    end subroutine edge_cases
end program test_breakvar
