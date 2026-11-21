! SPDX-License-Identifier: MIT
program test_power
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_power, only : ttest_power, ttest_ind_power, normal_power, normal_ind_power, &
        ftest_power, ftest_anova_power, gof_chisquare_power, tt_solve_power, &
        tt_ind_solve_power, zt_ind_solve_power, ftest_anova_solve_power, &
        ftest_solve_df2, gof_chisquare_solve_power, power_result
    implicit none
    integer, parameter :: dp=real64
    character(len=12) :: name
    character(len=12) :: alternative
    real(dp) :: x(9),got,expected,tolerance,max_err,scale
    integer :: u,ios,ncase,nfail,k,ncc,a,i
    type(power_result) :: fit

    ncase=0; nfail=0; max_err=0.0_dp
    open(newunit=u,file='test/fixtures/power_reference.txt',status='old',action='read')
    do
        read(u,*,iostat=ios) name,(x(i),i=1,9)
        if (ios<0) exit
        if (ios/=0) error stop 'Bad reference fixture'
        ncase=ncase+1
        expected=x(9)
        k=nint(x(6)); ncc=nint(x(7)); a=nint(x(8))
        select case(a)
        case(0)
            alternative='two-sided'
        case(1)
            alternative='larger'
        case(-1)
            alternative='smaller'
        case default
            error stop 'Invalid alternative fixture'
        end select
        select case(trim(name))
        case('TP')
            got=ttest_power(x(1),x(2),x(3),alternative=trim(alternative))
        case('DT')
            got=ttest_power(x(1),x(2),x(3),df=x(5),alternative=trim(alternative))
        case('IT')
            got=ttest_ind_power(x(1),x(2),x(3),ratio=x(4),df=x(5),alternative=trim(alternative))
        case('TI')
            got=ttest_ind_power(x(1),x(2),x(3),ratio=x(4),alternative=trim(alternative))
        case('NP')
            got=normal_power(x(1),x(2),x(3),alternative=trim(alternative))
        case('NS')
            got=normal_power(x(1),x(2),x(3),alternative=trim(alternative),sigma=x(4))
        case('DN')
            got=normal_ind_power(x(1),x(2),x(3),ratio=x(4),alternative=trim(alternative),ddof=x(5))
        case('N0')
            got=normal_ind_power(x(1),x(2),x(3),ratio=0.0_dp,alternative=trim(alternative))
        case('NI')
            got=normal_ind_power(x(1),x(2),x(3),ratio=x(4),alternative=trim(alternative))
        case('FP')
            got=ftest_power(x(1),x(2),x(5),x(3),ncc=ncc)
        case('FA')
            got=ftest_anova_power(x(1),x(2),x(3),k_groups=k)
        case('GC')
            got=gof_chisquare_power(x(1),x(2),x(3),n_bins=k,ddof=ncc)
        case('GO')
            got=gof_chisquare_power(x(1),x(2),x(3),n_bins=k)
        case('ST')
            fit=tt_solve_power(x(1),x(2),x(3),alternative=trim(alternative))
            got=fit%value
        case('SI')
            fit=tt_ind_solve_power(x(1),x(2),x(3),ratio=x(4),alternative=trim(alternative))
            got=fit%value
        case('SZ')
            fit=zt_ind_solve_power(x(1),x(2),x(3),ratio=x(4),alternative=trim(alternative))
            got=fit%value
        case('S0')
            fit=zt_ind_solve_power(x(1),x(2),x(3),ratio=0.0_dp,alternative=trim(alternative))
            got=fit%value
        case('SA')
            fit=ftest_anova_solve_power(x(1),x(2),x(3),k_groups=k)
            got=fit%value
        case('SF')
            fit=ftest_solve_df2(x(1),x(2),x(3),df1=x(5),ncc=ncc)
            got=fit%value
        case('SG')
            fit=gof_chisquare_solve_power(x(1),x(2),x(3),n_bins=k)
            got=fit%value
        case default
            error stop 'Unknown reference fixture family'
        end select
        tolerance=4.0e-9_dp
        if (name(1:1)=='S') then
            tolerance=2.0e-5_dp
            if (fit%status/=0) then
                print '(A,I0,2A)', 'Solver status failure case ',ncase,': ',trim(fit%message)
                nfail=nfail+1
                cycle
            end if
        end if
        scale=max(1.0_dp,abs(expected))
        if (.not.ieee_is_finite(got)) then
            print '(A,I0,A,A)', 'Nonfinite case ',ncase,' ',trim(name)
            nfail=nfail+1
            cycle
        end if
        max_err=max(max_err,abs(got-expected)/scale)
        if (abs(got-expected)>tolerance*scale) then
            if (nfail<30) then
                print '(A,I0,2A,ES21.12,A,ES21.12,A,ES14.5)', &
                    'FAILED case ',ncase,' ',trim(name),got,' expected ',expected,' diff ',got-expected
                print '(A,9(ES14.5,1X))', 'input: ',x
            end if
            nfail=nfail+1
        end if
    end do
    close(u)
    print '(A,I0,A,I0,A,ES12.4)', 'Power numerical reference cases: ',ncase, &
        ' failures: ',nfail,' max normalized difference: ',max_err
    if (nfail/=0) error stop 'Power reference tests failed'
    call check_validation()
    print '(A)', 'POWER verification PASSED'
contains
    subroutine check_validation()
        type(power_result) :: z
        if (ieee_is_finite(ttest_power(0.5_dp,1.0_dp,0.05_dp))) error stop 'Invalid t nobs not rejected'
        if (ieee_is_finite(ftest_power(0.3_dp,-2.0_dp,2.0_dp,0.05_dp))) error stop 'Invalid df not rejected'
        if (ieee_is_finite(normal_power(0.3_dp,20.0_dp,2.0_dp))) error stop 'Invalid alpha not rejected'
        if (ieee_is_finite(ttest_power(0.5_dp,20.0_dp,0.05_dp,alternative='nonsense'))) &
            error stop 'Invalid alternative not rejected'
        if (ieee_is_finite(gof_chisquare_power(0.5_dp,20.0_dp,0.05_dp,1))) &
            error stop 'Invalid number of bins not rejected'
        z=tt_solve_power(0.3_dp,0.8_dp,0.05_dp,alternative='smaller')
        if (z%status==0) error stop 'Wrong-side signal did not fail'
        z=ftest_anova_solve_power(0.3_dp,0.8_dp,0.05_dp,k_groups=1)
        if (z%status==0) error stop 'Invalid number of ANOVA groups did not fail'
        z=gof_chisquare_solve_power(0.3_dp,0.8_dp,0.05_dp,n_bins=1)
        if (z%status==0) error stop 'Invalid GOF bins did not fail'
    end subroutine check_validation
end program test_power
