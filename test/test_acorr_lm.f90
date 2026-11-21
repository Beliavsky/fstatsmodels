! SPDX-License-Identifier: MIT
program test_acorr_lm
    !! Regression comparisons against Python statsmodels.stats.diagnostic.acorr_lm.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : acorr_lm, diagnostic_results, regression_results
    implicit none
    integer, parameter :: dp = real64
    character(len=40), parameter :: covs(8) = [ character(len=40) :: &
        'nonrobust', 'HC0', 'HC1', 'HC2', 'HC3', 'HAC', 'nonrobust', 'HAC' ]
    character(len=1024) :: path
    type(diagnostic_results) :: test
    type(regression_results) :: aux
    real(dp), allocatable :: series(:)
    real(dp) :: expected(4), observed(4), maxdiff, nan
    integer :: nc, case_idx, mode, n, lags, period, ddof, bandwidth, usedlag, dfresid
    integer :: j, total, u, ios

    path='test/fixtures/acorr_lm_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,path)
    if (len_trim(path)==0) error stop 'Supply reference data file'
    open(newunit=u,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Could not open Python reference data'
    read(u,*,iostat=ios) nc
    if (ios/=0 .or. nc<1) error stop 'Invalid reference header'
    maxdiff=0.0_dp
    total=0
    do case_idx=1,nc
        read(u,*,iostat=ios) mode,n,lags,period,ddof,bandwidth,usedlag,dfresid,expected
        if (ios/=0 .or. mode<0 .or. mode>7 .or. n<5) error stop 'Invalid reference case'
        allocate(series(n))
        do j=1,n
            read(u,*,iostat=ios) series(j)
            if (ios/=0) error stop 'Invalid reference observations'
        end do
        if (lags>0) then
            if (period>0) then
                test=acorr_lm(series,nlags=lags,period=period,ddof=ddof, &
                    cov_type=trim(covs(mode+1)),hac_lags=bandwidth,auxiliary=aux)
            else
                test=acorr_lm(series,nlags=lags,ddof=ddof, &
                    cov_type=trim(covs(mode+1)),hac_lags=bandwidth,auxiliary=aux)
            end if
        else
            if (period>0) then
                test=acorr_lm(series,period=period,ddof=ddof, &
                    cov_type=trim(covs(mode+1)),hac_lags=bandwidth,auxiliary=aux)
            else
                test=acorr_lm(series,ddof=ddof,cov_type=trim(covs(mode+1)), &
                    hac_lags=bandwidth,auxiliary=aux)
            end if
        end if
        if (test%status/=0 .or. aux%status/=0) then
            print *, 'case',case_idx,' mode',mode,' status',test%status, trim(test%message)
            error stop 'acorr_lm failed Python reference case'
        end if
        if (test%df /= usedlag .or. test%df_resid /= dfresid .or. aux%df_resid /= dfresid) then
            print *, 'case',case_idx,' actual/expected dof',test%df,test%df_resid,usedlag,dfresid
            error stop 'Wrong lag or denominator df'
        end if
        if (size(aux%exog,1)/=n-usedlag .or. size(aux%exog,2)/=usedlag+1) then
            error stop 'Wrong auxiliary regression design dimensions'
        end if
        if (aux%k_constant /=1 .or. aux%rank/=usedlag+1) error stop 'No auxiliary constant or wrong rank'
        observed=[test%lm,test%lm_pvalue,test%fvalue,test%f_pvalue]
        do j=1,4
            if (.not. ieee_is_finite(observed(j))) error stop 'Nonfinite computed result'
            maxdiff=max(maxdiff, abs(observed(j)-expected(j))/max(1.0e-12_dp,abs(expected(j))))
            if (abs(observed(j)-expected(j)) > 4.0e-6_dp*max(1.0e-9_dp,abs(expected(j)))) then
                print *, 'case ',case_idx, ' mode ',mode,' component ',j
                print *, 'actual, expected',observed(j),expected(j)
                error stop 'Numerical reference mismatch'
            end if
        end do
        total=total+4
        deallocate(series)
    end do
    close(u)

    ! Explicit validation and error-handling paths.
    allocate(series(45))
    series=[(sin(0.23_dp*real(j,dp)) + 0.08_dp*real(j,dp), j=1,45)]
    test=acorr_lm(series,nlags=0)
    if (test%status==0) error stop 'Zero nlags accepted'
    test=acorr_lm(series,nlags=24)
    if (test%status==0) error stop 'Too many lags accepted'
    test=acorr_lm(series,period=1)
    if (test%status==0) error stop 'Invalid seasonal period accepted'
    test=acorr_lm(series,nlags=3,ddof=-1)
    if (test%status==0) error stop 'Negative ddof accepted'
    test=acorr_lm(series,nlags=3,ddof=42)
    if (test%status==0) error stop 'Invalid ddof accepted'
    test=acorr_lm(series,nlags=3,cov_type='invalid')
    if (test%status==0) error stop 'Invalid cov_type accepted'
    test=acorr_lm(series,nlags=3,cov_type='HAC',hac_lags=-1)
    if (test%status==0) error stop 'Invalid HAC bandwidth accepted'
    test=acorr_lm(series,nlags=3,cov_type='HAC',hac_lags=42)
    if (test%status==0) error stop 'Oversized HAC bandwidth accepted'
    test=acorr_lm([1.0_dp,1.0_dp,1.0_dp,1.0_dp])
    if (test%status==0) error stop 'Too few observations accepted'
    test=acorr_lm(spread(1.0_dp,1,45),nlags=3)
    if (test%status==0) error stop 'Constant sample accepted'
    test=acorr_lm([(1.0_dp, j=1,44), ieee_value(0.0_dp,ieee_quiet_nan)],nlags=3)
    if (test%status==0) error stop 'NaN sample accepted'
    print '(a,i0,a,i0,a,es12.4)', 'test_acorr_lm: PASS ',nc,' reference datasets and ', &
        total,' numerical checks; max scaled diff ',maxdiff
end program test_acorr_lm
