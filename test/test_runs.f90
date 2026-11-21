! SPDX-License-Identifier: MIT
! Numerical regression tests for four nonparametric statsmodels algorithms.
program test_runs
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_nonparametric, only : runstest_1samp, runstest_2samp, &
        median_test_ksample, sign_test, runs_test_results, median_test_results, sign_test_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ios, n, nx, ny, k, i, typ, corr, nr, np, nn, tied
    integer :: ncases, nchecks, grp, ndf, small, signpos, signneg, signties
    integer, allocatable :: groups(:), expected_counts(:,:)
    real(dp), allocatable :: x(:), y(:), expected_table(:,:)
    real(dp) :: cutoff, expected_z, expected_p, expected_stat, expected_median
    real(dp) :: max_error, mu
    logical :: correct
    character(len=512) :: header, arg
    character(len=16) :: tag
    type(runs_test_results) :: r
    type(median_test_results) :: m
    type(sign_test_results) :: s

    ncases=0
    nchecks=0
    max_error=0.0_dp
    call get_command_argument(1,arg,status=ios)
    if (len_trim(arg)==0 .or. ios/=0) then
        print *, 'PASS nonparametric edge-case tests (no fixture argument)'
        call check_invalid()
        stop
    end if
    open(newunit=unit,file=trim(arg),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open runs reference fixture'
    do
        read(unit,'(a)',iostat=ios) header
        if (ios<0) exit
        if (ios/=0) error stop 'Reading runs fixture header failed'
        read(header,*,iostat=ios) tag
        if (ios/=0) error stop 'Malformed fixture tag'
        select case(trim(tag))
        case('ONE')
            read(header,*) tag,n,typ,corr,cutoff,expected_z,expected_p,nr,np,nn
            allocate(x(n))
            read(unit,*) x
            correct=(corr/=0)
            select case(typ)
            case(0)
                r=runstest_1samp(x,correction=correct)
            case(1)
                r=runstest_1samp(x,cutoff='median',correction=correct)
            case(2)
                r=runstest_1samp(x,cutoff=cutoff,correction=correct)
            case default
                error stop 'Bad cutoff method'
            end select
            if (r%status/=0) then
                print *, 'ONE failed: ',trim(r%message),' test ',ncases
                error stop 'runstest_1samp failed'
            end if
            call compare(r%statistic,expected_z)
            call compare(r%pvalue,expected_p)
            call compare(r%cutoff,cutoff)
            call equals(r%n_runs,nr)
            call equals(r%n_positive,np)
            call equals(r%n_negative,nn)
            call equals(r%nobs,n)
            deallocate(x)
        case('TWO')
            read(header,*) tag,nx,ny,corr,expected_z,expected_p,tied
            allocate(x(nx),y(ny))
            read(unit,*) x
            read(unit,*) y
            correct=(corr/=0)
            r=runstest_2samp(x,y,correction=correct)
            if (r%status/=0) then
                print *, 'TWO failed: ',trim(r%message),' test ',ncases
                error stop 'runstest_2samp failed'
            end if
            call compare(r%statistic,expected_z)
            call compare(r%pvalue,expected_p)
            call equals(merge(1,0,r%ties),tied)
            call equals(r%n_positive,ny)
            call equals(r%n_negative,nx)
            call equals(r%nobs,nx+ny)
            deallocate(x,y)
        case('GROUPS')
            read(header,*) tag,n,corr,expected_z,expected_p,tied
            allocate(x(n),groups(n))
            read(unit,*) x
            read(unit,*) groups
            correct=(corr/=0)
            r=runstest_2samp(x,groups=groups,correction=correct)
            if (r%status/=0) then
                print *, 'GROUPS failed: ',trim(r%message),' test ',ncases
                error stop 'runstest_2samp(groups) failed'
            end if
            call compare(r%statistic,expected_z)
            call compare(r%pvalue,expected_p)
            call equals(merge(1,0,r%ties),tied)
            call equals(r%nobs,n)
            deallocate(x,groups)
        case('MEDIAN')
            read(header,*) tag,n,k,expected_stat,expected_p,ndf,expected_median,small
            allocate(x(n),groups(n),expected_counts(2,k),expected_table(2,k))
            read(unit,*) x
            read(unit,*) groups
            read(unit,*) expected_counts
            read(unit,*) expected_table
            m=median_test_ksample(x,groups)
            if (m%status/=0) then
                print *, 'MEDIAN failed: ',trim(m%message),' test ',ncases
                error stop 'median_test_ksample failed'
            end if
            call compare(m%statistic,expected_stat)
            call compare(m%pvalue,expected_p)
            call compare(m%median,expected_median)
            call equals(m%df,ndf)
            call equals(merge(1,0,m%small_expected),small)
            call equals(size(m%table,2),k)
            if (any(m%table/=expected_counts)) error stop 'Median observed table mismatch'
            nchecks=nchecks+2*k
            do grp=1,k
                do i=1,2
                    call compare(m%expected(i,grp),expected_table(i,grp))
                end do
            end do
            deallocate(x,groups,expected_counts,expected_table)
        case('SIGN')
            read(header,*) tag,n,mu,expected_stat,expected_p,signpos,signneg,signties
            allocate(x(n))
            read(unit,*) x
            s=sign_test(x,mu0=mu)
            if (s%status/=0) then
                print *, 'SIGN failed: ',trim(s%message),' test ',ncases
                error stop 'sign_test failed'
            end if
            call compare(s%statistic,expected_stat)
            call compare(s%pvalue,expected_p)
            call equals(s%n_positive,signpos)
            call equals(s%n_negative,signneg)
            call equals(s%n_ties,signties)
            deallocate(x)
        case default
            print *, 'Unrecognized type: ',trim(header)
            error stop 'Bad fixture'
        end select
        ncases=ncases+1
    end do
    close(unit)
    call check_invalid()
    print '(a,i0,a,i0,a,es12.4)', 'PASS runs/sign/median fixtures: ', &
         ncases,' datasets, ',nchecks,' checks; max scaled error ',max_error

contains

    subroutine compare(actual,expected)
        real(dp), intent(in) :: actual      !! Obtained result
        real(dp), intent(in) :: expected    !! Python statsmodels reference
        real(dp) :: delta
        nchecks=nchecks+1
        if (.not. ieee_is_finite(actual)) error stop 'Non-finite result'
        delta=abs(actual-expected)/(1.0_dp+abs(expected))
        max_error=max(max_error,delta)
        if (delta>1.0e-10_dp) then
            print *, 'Dataset ',ncases,' case ',trim(tag),' actual ',actual,' reference ',expected
            print *, 'Scaled error: ',delta
            error stop 'Numerical mismatch'
        end if
    end subroutine compare

    subroutine equals(actual,expected)
        integer, intent(in) :: actual      !! Obtained integer
        integer, intent(in) :: expected    !! Reference integer
        nchecks=nchecks+1
        if (actual/=expected) then
            print *, 'Dataset ',ncases,' case ',trim(tag),' integer ',actual,' expected ',expected
            error stop 'Integer mismatch'
        end if
    end subroutine equals

    subroutine check_invalid()
        type(runs_test_results) :: ra
        type(median_test_results) :: ma
        type(sign_test_results) :: sa
        ra=runstest_1samp([1.0_dp,1.0_dp,1.0_dp])
        if (ra%status==0) error stop 'Identical one-sample values should fail'
        ra=runstest_1samp([1.0_dp,2.0_dp],cutoff='other')
        if (ra%status==0) error stop 'Bad cutoff should fail'
        ra=runstest_1samp([1.0_dp,2.0_dp],cutoff=0.0_dp)
        if (ra%status==0) error stop 'One category should fail'
        ra=runstest_2samp([1.0_dp],[2.0_dp])
        if (ra%status==0) error stop 'Two observations have zero variance'
        ra=runstest_2samp([1.0_dp,1.0_dp],[1.0_dp,1.0_dp])
        if (ra%status==0) error stop 'All-tied pooled sample should fail'
        ra=runstest_2samp([1.0_dp,2.0_dp,3.0_dp],groups=[1,2,3])
        if (ra%status==0) error stop 'Three groups should fail'
        ma=median_test_ksample([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[1,1,2,2])
        if (ma%status==0) error stop 'All-tied median cannot form contingency table'
        ma=median_test_ksample([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1,1,1,1])
        if (ma%status==0) error stop 'Single group should fail'
        sa=sign_test([0.0_dp,0.0_dp,0.0_dp])
        if (sa%status==0) error stop 'All-tied sign test should fail'
        sa=sign_test([1.0_dp,2.0_dp,0.0_dp])
        if (sa%status/=0) error stop 'Sign test with nonzero valid cases should succeed'
    end subroutine check_invalid
end program test_runs
