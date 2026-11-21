! SPDX-License-Identifier: MIT
! Harvey (1990) early/late residual-square variance-break test.
! Mirrors statsmodels.tsa.stattools.breakvar_heteroskedasticity_test,
! including corrected statsmodels >= 0.15.0 missing-subset degrees of freedom.
module statsmodels_breakvar
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_incomplete_beta, only : betainc
    use scifort_incomplete_gamma, only : gammaincc
    implicit none
    private
    integer, parameter :: dp = real64
    public :: breakvar_heteroskedasticity_test, breakvar_results, breakvar_matrix_results

    type :: breakvar_results
        !! One-series result; status 0=success, 1=bad sample/subset,
        !! 2=invalid alternative, 3=insufficient usable residuals,
        !! 4=undefined sums of squares, 5=infinite input residuals.
        real(dp) :: statistic = 0.0_dp         !! late/early sum-of-squares ratio (inverted for decreasing)
        real(dp) :: pvalue = 0.0_dp            !! upper-tail or two-sided p-value
        integer :: subset_length = 0          !! count h selected from each end
        integer :: df_numerator = 0           !! usable later count (earlier for decreasing)
        integer :: df_denominator = 0         !! usable earlier count (later for decreasing)
        integer :: status = 1                 !! status of calculation, zero indicates success
        character(len=128) :: message = 'invalid input' !! description of success/failure
    end type breakvar_results

    type :: breakvar_matrix_results
        !! Column-wise test results; arrays have length size(resid,2).
        real(dp), allocatable :: statistic(:)       !! per-column test statistics
        real(dp), allocatable :: pvalue(:)          !! per-column p-values
        integer, allocatable :: df_numerator(:)     !! effective numerator degrees of freedom
        integer, allocatable :: df_denominator(:)   !! effective denominator degrees of freedom
        integer, allocatable :: column_status(:)    !! per-column error codes
        integer :: subset_length = 0                !! common first/last subset length
        integer :: status = 1                       !! 0 all columns passed; 3 partial failures
        character(len=128) :: message = 'invalid input' !! overall diagnostic
    end type breakvar_matrix_results

    interface breakvar_heteroskedasticity_test
        module procedure breakvar_1d_fraction
        module procedure breakvar_1d_count
        module procedure breakvar_2d_fraction
        module procedure breakvar_2d_count
    end interface
contains
    function breakvar_1d_fraction(resid, subset_length, alternative, use_f) result(test)
        !! Default sample fraction is 1/3, rounded to the nearest even integer at ties.
        real(dp), intent(in) :: resid(:)                     !! residual time series, nobs
        real(dp), intent(in), optional :: subset_length      !! proportion of nobs in (0,1), default 1/3
        character(len=*), intent(in), optional :: alternative !! increasing/decreasing/two-sided
        logical, intent(in), optional :: use_f               !! F approximation (default true), else chi-square
        type(breakvar_results) :: test
        integer :: h
        h = fraction_to_count(size(resid), subset_length)
        test = breakvar_one(resid,h,alternative,use_f)
    end function breakvar_1d_fraction

    function breakvar_1d_count(resid, subset_length, alternative, use_f) result(test)
        !! Integer subset_length selects exactly that many observations per end.
        real(dp), intent(in) :: resid(:)                     !! residual time series, nobs
        integer, intent(in) :: subset_length                 !! number of observations per subset, >=2
        character(len=*), intent(in), optional :: alternative !! increasing/decreasing/two-sided
        logical, intent(in), optional :: use_f               !! F approximation (default true), else chi-square
        type(breakvar_results) :: test
        test = breakvar_one(resid,subset_length,alternative,use_f)
    end function breakvar_1d_count

    function breakvar_2d_fraction(resid, subset_length, alternative, use_f) result(test)
        !! Columns are tested independently, including their missing-value counts.
        real(dp), intent(in) :: resid(:,:)                   !! matrix (nobs,nseries), time along dimension 1
        real(dp), intent(in), optional :: subset_length      !! fraction of nobs, default 1/3
        character(len=*), intent(in), optional :: alternative !! increasing/decreasing/two-sided
        logical, intent(in), optional :: use_f               !! F approximation (default true), else chi-square
        type(breakvar_matrix_results) :: test
        integer :: h
        h = fraction_to_count(size(resid,1),subset_length)
        test = breakvar_many(resid,h,alternative,use_f)
    end function breakvar_2d_fraction

    function breakvar_2d_count(resid, subset_length, alternative, use_f) result(test)
        !! Column-wise analogue with integer h.
        real(dp), intent(in) :: resid(:,:)                   !! matrix (nobs,nseries), time along dimension 1
        integer, intent(in) :: subset_length                 !! number of observations per subset
        character(len=*), intent(in), optional :: alternative !! increasing/decreasing/two-sided
        logical, intent(in), optional :: use_f               !! F approximation (default true), else chi-square
        type(breakvar_matrix_results) :: test
        test = breakvar_many(resid,subset_length,alternative,use_f)
    end function breakvar_2d_count

    function breakvar_many(resid,h,alternative,use_f) result(test)
        real(dp), intent(in) :: resid(:,:)                 !! time-by-series matrix
        integer, intent(in) :: h                          !! number in each end subset
        character(len=*), intent(in), optional :: alternative !! hypothesis to test
        logical, intent(in), optional :: use_f             !! use F instead of chi-square
        type(breakvar_matrix_results) :: test
        type(breakvar_results) :: one
        integer :: j,p
        p=size(resid,2)
        allocate(test%statistic(p),test%pvalue(p),test%df_numerator(p), &
                 test%df_denominator(p),test%column_status(p))
        test%statistic=ieee_value(0.0_dp,ieee_quiet_nan)
        test%pvalue=ieee_value(0.0_dp,ieee_quiet_nan)
        test%df_numerator=0
        test%df_denominator=0
        test%column_status=1
        test%subset_length=h
        if (p==0) then
            test%status=1
            test%message='no series columns'
            return
        end if
        test%status=0
        test%message='ok'
        do j=1,p
            one=breakvar_one(resid(:,j),h,alternative,use_f)
            test%statistic(j)=one%statistic
            test%pvalue(j)=one%pvalue
            test%df_numerator(j)=one%df_numerator
            test%df_denominator(j)=one%df_denominator
            test%column_status(j)=one%status
            if (one%status/=0) then
                test%status=one%status
                test%message='one or more columns invalid; inspect column_status'
            end if
        end do
    end function breakvar_many

    function breakvar_one(resid,h,alternative,use_f) result(test)
        !! Use corrected F scaling and chi-square degrees for unequal valid counts.
        real(dp), intent(in) :: resid(:)                    !! residuals, NaN indicates a missing observation
        integer, intent(in) :: h                           !! observations in each end subset
        character(len=*), intent(in), optional :: alternative !! increasing/decreasing/two-sided
        logical, intent(in), optional :: use_f              !! F true; chi-square false
        type(breakvar_results) :: test
        character(len=:), allocatable :: alt
        real(dp) :: s_first,s_last,fval,cdf,sf,ratio,chi,missing
        real(dp) :: x
        integer :: n,j,df_first,df_last,df_num,df_den
        logical :: use_f_dist
        n=size(resid)
        missing=ieee_value(0.0_dp,ieee_quiet_nan)
        test%statistic=missing
        test%pvalue=missing
        test%subset_length=h
        if (n<4 .or. h<2 .or. h>n) then
            test%status=1
            test%message='require at least four observations and 2 <= subset_length <= nobs'
            return
        end if
        alt='two-sided'
        if (present(alternative)) alt=trim(adjustl(to_lower(alternative)))
        if (alt/='two-sided' .and. alt/='increasing' .and. alt/='decreasing') then
            test%status=2
            test%message='alternative must be two-sided, increasing, or decreasing'
            return
        end if
        use_f_dist=.true.
        if (present(use_f)) use_f_dist=use_f
        s_first=0.0_dp
        s_last=0.0_dp
        df_first=0
        df_last=0
        do j=1,h
            x=resid(j)
            if (.not.ieee_is_nan(x)) then
                if (.not.ieee_is_finite(x)) then
                    test%status=5
                    test%message='infinite early residual'
                    return
                end if
                s_first=s_first+x*x
                df_first=df_first+1
            end if
            x=resid(n-h+j)
            if (.not.ieee_is_nan(x)) then
                if (.not.ieee_is_finite(x)) then
                    test%status=5
                    test%message='infinite late residual'
                    return
                end if
                s_last=s_last+x*x
                df_last=df_last+1
            end if
        end do
        test%df_numerator=df_last
        test%df_denominator=df_first
        if (alt=='decreasing') then
            test%df_numerator=df_first
            test%df_denominator=df_last
        end if
        if (df_first<2 .or. df_last<2) then
            test%status=3
            test%message='each subset needs at least two non-missing residuals'
            return
        end if
        if (.not.ieee_is_finite(s_first) .or. .not.ieee_is_finite(s_last) .or. &
            s_first<=0.0_dp .or. s_last<=0.0_dp) then
            test%status=4
            test%message='zero or overflowing subset sum of squares'
            return
        end if
        if (alt=='decreasing') then
            ratio=s_first/s_last
        else
            ratio=s_last/s_first
        end if
        df_num=test%df_numerator
        df_den=test%df_denominator
        test%statistic=ratio
        if (use_f_dist) then
            ! Corrected 0.15.0: H itself is a ratio of sums, not of mean squares.
            ! F = H * df_denominator / df_numerator.
            fval=ratio*(real(df_den,dp)/real(df_num,dp))
            call f_tails(fval,df_num,df_den,cdf,sf)
        else
            ! The chi-square pivot under the null is df_denominator*H,
            ! distributed as chi2(df_numerator), with swapped roles for decreasing.
            chi=ratio*real(df_den,dp)
            sf=gammaincc(0.5_dp*real(df_num,dp),0.5_dp*chi)
            cdf=1.0_dp-sf
        end if
        if (alt=='two-sided') then
            test%pvalue=min(1.0_dp,2.0_dp*min(cdf,sf))
        else
            test%pvalue=min(1.0_dp,max(0.0_dp,sf))
        end if
        if (.not.ieee_is_finite(test%statistic) .or. .not.ieee_is_finite(test%pvalue)) then
            test%status=4
            test%message='overflow or undefined probability'
            return
        end if
        test%status=0
        test%message='ok'
    end function breakvar_one

    subroutine f_tails(fval,df_num,df_den,cdf,sf)
        !! Central F probabilities via regularized incomplete beta, cancellation-safe.
        real(dp), intent(in) :: fval                  !! F statistic
        integer, intent(in) :: df_num                 !! numerator degrees of freedom
        integer, intent(in) :: df_den                 !! denominator degrees of freedom
        real(dp), intent(out) :: cdf                   !! Pr(F <= fval)
        real(dp), intent(out) :: sf                    !! Pr(F > fval)
        real(dp) :: a,b,lower_x,upper_x
        a=real(df_num,dp)
        b=real(df_den,dp)
        if (fval<=0.0_dp) then
            cdf=0.0_dp
            sf=1.0_dp
        else
            lower_x=1.0_dp/(1.0_dp+(b/a)/fval)
            upper_x=1.0_dp/(1.0_dp+(a/b)*fval)
            cdf=betainc(0.5_dp*a,0.5_dp*b,lower_x)
            sf=betainc(0.5_dp*b,0.5_dp*a,upper_x)
        end if
    end subroutine f_tails

    integer function fraction_to_count(n,subset_length) result(h)
        !! np.round-style ties-to-even for 0 < fraction < 1.
        integer, intent(in) :: n                         !! time-series length
        real(dp), intent(in), optional :: subset_length  !! fraction of nobs, default 1/3
        real(dp) :: frac,x,part
        integer :: lo
        h=0
        frac=1.0_dp/3.0_dp
        if (present(subset_length)) frac=subset_length
        if (.not.ieee_is_finite(frac)) return
        if (frac<=0.0_dp .or. frac>=1.0_dp) return
        x=real(n,dp)*frac
        lo=floor(x)
        part=x-real(lo,dp)
        if (part>0.5_dp) then
            h=lo+1
        else if (part<0.5_dp) then
            h=lo
        else
            h=lo
            if (mod(lo,2)/=0) h=lo+1
        end if
    end function fraction_to_count

    pure function to_lower(source) result(lower)
        character(len=*), intent(in) :: source          !! string containing ASCII letters
        character(len=len(source)) :: lower              !! lowercase result
        integer :: i,code
        lower=source
        do i=1,len(source)
            code=iachar(lower(i:i))
            if (code>=iachar('A') .and. code<=iachar('Z')) lower(i:i)=achar(code+32)
        end do
    end function to_lower
end module statsmodels_breakvar
