! SPDX-License-Identifier: MIT
program test_granger
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : grangercausalitytests, granger_tests_results, granger_lag_results
    implicit none
    integer, parameter :: dp=real64
    type(granger_tests_results) :: actual, subset, invalid
    real(dp), allocatable :: x(:,:)
    real(dp) :: expected(12), observed(12), max_error
    integer :: u, cases, count, i,j, lag, n, nmax, expected_lag, nexp, pexp, dfexp, fails, checks
    character(len=512) :: filename
    character(len=80) :: msg

    fails=0
    checks=0
    max_error=0.0_dp
    call get_command_argument(1,filename)
    if (len_trim(filename)==0) filename='test/fixtures/granger_reference.dat'
    open(newunit=u,file=trim(filename),action='read',status='old')
    read(u,*) cases
    do count=1,cases
        read(u,*) n,nmax
        allocate(x(n,2))
        do i=1,n
            read(u,*) x(i,1),x(i,2)
        end do
        actual=grangercausalitytests(x,nmax)
        if (actual%status/=0) then
            print *, 'Granger case failed: ',count,trim(actual%message)
            fails=fails+1
        else
            checks=checks+1
        end if
        do lag=1,nmax
            read(u,*) expected_lag,expected,nexp,pexp,dfexp
            if (expected_lag/=lag) error stop 'Bad fixture lag'
            if (actual%tests(lag)%status/=0) then
                print *, 'Lag failed: case ',count,' lag ',lag,trim(actual%tests(lag)%message)
                fails=fails+1
                cycle
            end if
            observed=values(actual%tests(lag))
            do j=1,size(expected)
                checks=checks+1
                max_error=max(max_error,scaled_error(observed(j),expected(j)))
                if (scaled_error(observed(j),expected(j))>5.0e-8_dp) then
                    if (fails<15) print *, 'Mismatch case,lag,j=',count,lag,j,observed(j),expected(j)
                    fails=fails+1
                end if
            end do
            call check_int(actual%tests(lag)%nobs,nexp,'nobs')
            call check_int(actual%tests(lag)%df_num,pexp,'df_num')
            call check_int(actual%tests(lag)%df_denom,dfexp,'df_denom')
            checks=checks+1
            if (abs(actual%tests(lag)%params_ftest-actual%tests(lag)%ssr_ftest)> &
                5.0e-8_dp*max(1.0_dp,abs(actual%tests(lag)%ssr_ftest))) fails=fails+1
        end do
        if (nmax>=2 .and. mod(count,7)==0) then
            subset=grangercausalitytests(x,maxlag=[nmax,1])
            checks=checks+3
            if (subset%status/=0) fails=fails+1
            if (subset%tests(1)%status/=0 .or. subset%tests(nmax)%status/=0) fails=fails+1
            if (any(subset%tests(2:nmax-1)%status/=3)) fails=fails+1
            if (abs(subset%tests(nmax)%ssr_ftest-actual%tests(nmax)%ssr_ftest)>1.0e-10_dp) fails=fails+1
        end if
        deallocate(x)
    end do
    close(u)

    allocate(x(40,2))
    do i=1,40
        x(i,1)=sin(0.17_dp*real(i,dp))+cos(0.33_dp*real(i,dp))
        x(i,2)=cos(0.29_dp*real(i,dp))+sin(0.51_dp*real(i,dp))
    end do
    invalid=grangercausalitytests(x,0)
    call expect_invalid(invalid,'zero maxlag')
    invalid=grangercausalitytests(x,[integer::])
    call expect_invalid(invalid,'empty selected lags')
    invalid=grangercausalitytests(x,[-1,2])
    call expect_invalid(invalid,'negative lag')
    invalid=grangercausalitytests(x,14)
    call expect_invalid(invalid,'too many lags for data')
    invalid=grangercausalitytests(x(:,1:1),2)
    call expect_invalid(invalid,'invalid number of columns')
    x(4,2)=ieee_value(0.0_dp,ieee_quiet_nan)
    invalid=grangercausalitytests(x,2)
    call expect_invalid(invalid,'nonfinite observation')
    x(:,2)=1.0_dp
    invalid=grangercausalitytests(x,2)
    checks=checks+1
    if (invalid%status/=2) fails=fails+1
    x(:,2)=[(sin(0.113_dp*real(i,dp))+0.11_dp*cos(0.037_dp*real(i*i,dp)),i=1,40)]
    invalid=grangercausalitytests(x,2,addconst=.false.)
    checks=checks+1
    if (invalid%status/=0) then
        print *, 'No-intercept extension failed:',trim(invalid%message)
        fails=fails+1
    end if

    print '(a,i0,a,i0,a,es14.5)', 'Granger cases ',cases,', checks ',checks, &
        ', max scaled error ',max_error
    if (fails/=0) then
        print *, 'FAILURES:',fails
        error stop 'Granger reference suite failed'
    end if
    print *, 'Granger reference suite passed'
contains
    subroutine expect_invalid(result,description)
        type(granger_tests_results), intent(in) :: result !! invalid test result
        character(len=*), intent(in) :: description       !! case label
        checks=checks+1
        if (result%status==0) then
            print *, 'Accepted invalid input: ',description
            fails=fails+1
        end if
    end subroutine expect_invalid

    subroutine check_int(got,expected_value,description)
        integer, intent(in) :: got            !! actual metadata
        integer, intent(in) :: expected_value !! expected metadata
        character(len=*), intent(in) :: description !! metadata field
        checks=checks+1
        if (got/=expected_value) then
            print *, 'Wrong ',description,got,expected_value
            fails=fails+1
        end if
    end subroutine check_int

    pure real(dp) function scaled_error(a,b) result(error)
        real(dp), intent(in) :: a !! computed value
        real(dp), intent(in) :: b !! reference value
        error=abs(a-b)/max(1.0_dp,abs(a),abs(b))
    end function scaled_error

    pure function values(r) result(v)
        type(granger_lag_results), intent(in) :: r !! test result
        real(dp) :: v(12)                            !! all real-valued results
        v=[r%ssr_ftest,r%ssr_ftest_pvalue,r%ssr_chi2test,r%ssr_chi2test_pvalue, &
            r%lrtest,r%lrtest_pvalue,r%params_ftest,r%params_ftest_pvalue, &
            r%ssr_restricted,r%ssr_unrestricted,r%llf_restricted,r%llf_unrestricted]
    end function values
end program test_granger
