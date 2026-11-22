! SPDX-License-Identifier: MIT
! Numeric portion of statsmodels.stats.descriptivestats.Description / describe.
! Independent Fortran implementation; for rows=observations and columns=variables.
module statsmodels_descriptivestats
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use scifort_normal, only : normal_ppf
    use scifort_student_t, only : t_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: default_percentiles(9) = &
        [1.0_dp, 5.0_dp, 10.0_dp, 25.0_dp, 50.0_dp, 75.0_dp, 90.0_dp, 95.0_dp, 99.0_dp]
    public :: describe, describe_numeric, descriptive_stats_results

    type :: descriptive_stats_results
        integer :: status = 1                 !! 0=success; 1=invalid dimensions/options; 2=infinite observation
        character(len=160) :: message = 'Not calculated'
        integer :: nrows = 0                !! Number of input observations, including missing
        integer :: ncols = 0                !! Number of numeric columns
        integer, allocatable :: nobs(:)     !! Total rows, identical for all columns
        integer, allocatable :: missing(:)  !! NaN observations per column
        integer, allocatable :: count(:)    !! Nonmissing observations per column
        integer, allocatable :: mode_count(:) !! Number of observations equal to mode
        real(dp) :: alpha = 0.05_dp         !! Two-sided CI tail probability
        logical :: use_t = .false.         !! Student's t rather than normal CI
        real(dp), allocatable :: mean(:), std(:), std_err(:)
        real(dp), allocatable :: lower_ci(:), upper_ci(:)
        real(dp), allocatable :: iqr(:), iqr_normal(:)
        real(dp), allocatable :: mad(:), mad_normal(:), coef_var(:)
        real(dp), allocatable :: range(:), minimum(:), maximum(:)
        real(dp), allocatable :: skew(:), kurtosis(:)
        real(dp), allocatable :: jarque_bera(:), jarque_bera_pval(:)
        real(dp), allocatable :: mode(:), mode_freq(:), median(:)
        real(dp), allocatable :: percentile_levels(:) !! Percent levels, from 0 to 100
        real(dp), allocatable :: percentile_values(:,:) !! (npercentiles, ncols)
    end type descriptive_stats_results

    interface describe
        module procedure describe_vector
        module procedure describe_matrix
    end interface describe
    interface describe_numeric
        module procedure describe_vector
        module procedure describe_matrix
    end interface describe_numeric

contains

    function describe_vector(y, alpha, use_t, percentiles) result(res)
        real(dp), intent(in) :: y(:)                 !! Numeric column, NaN means missing
        real(dp), optional, intent(in) :: alpha      !! CI significance level, default 0.05
        logical, optional, intent(in) :: use_t       !! Use Student's t intervals, default false
        real(dp), optional, intent(in) :: percentiles(:) !! Requested percentile levels (0,100)
        type(descriptive_stats_results) :: res
        res = describe_matrix(reshape(y, [size(y), 1]), alpha, use_t, percentiles)
    end function describe_vector

    function describe_matrix(y, alpha, use_t, percentiles) result(res)
        real(dp), intent(in) :: y(:,:)               !! Observations by numeric variables
        real(dp), optional, intent(in) :: alpha      !! CI significance level in (0,1)
        logical, optional, intent(in) :: use_t       !! Use Student's t CI rather than normal
        real(dp), optional, intent(in) :: percentiles(:) !! Requested percentages, all distinct
        type(descriptive_stats_results) :: res
        real(dp), allocatable :: available(:), scratch(:), probs(:)
        real(dp) :: nan, mu, m2, m3, m4, scale, critical, mad, q25, q75, total
        integer :: n, p, j, i, k, m, nmode, lastcount, maxcount

        n = size(y, 1)
        p = size(y, 2)
        if (n==0 .or. p==0) then
            res%message = 'At least one observation and one column are required'
            return
        end if
        res%alpha = 0.05_dp
        if (present(alpha)) res%alpha = alpha
        if (.not. ieee_is_finite(res%alpha)) then
            res%message = 'Invalid confidence level'
            return
        end if
        if (res%alpha<=0.0_dp .or. res%alpha>=1.0_dp) then
            res%message = 'Confidence significance level must lie in (0,1)'
            return
        end if
        if (present(use_t)) res%use_t = use_t
        probs=default_percentiles
        if (present(percentiles)) probs=percentiles
        if (size(probs)==0) then
            res%message = 'At least one percentile is required'
            return
        end if
        if (.not. all(ieee_is_finite(probs))) then
            res%message = 'Nonfinite percentile'
            return
        end if
        if (any(probs<=0.0_dp) .or. any(probs>=100.0_dp)) then
            res%message = 'Percentiles must lie strictly between 0 and 100'
            return
        end if
        call sort_values(probs)
        do i=2,size(probs)
            if (probs(i)==probs(i-1)) then
                res%message = 'Percentiles must be distinct'
                return
            end if
        end do
        if (any(.not.ieee_is_finite(y) .and. .not.ieee_is_nan(y))) then
            res%status = 2
            res%message = 'Infinity in numeric observations'
            return
        end if
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        res%nrows = n
        res%ncols = p
        res%percentile_levels = probs
        allocate(res%nobs(p), res%missing(p), res%count(p), res%mode_count(p))
        allocate(res%mean(p), res%std(p), res%std_err(p))
        allocate(res%lower_ci(p),res%upper_ci(p))
        allocate(res%iqr(p),res%iqr_normal(p),res%mad(p),res%mad_normal(p))
        allocate(res%coef_var(p),res%range(p),res%minimum(p),res%maximum(p))
        allocate(res%skew(p),res%kurtosis(p),res%jarque_bera(p),res%jarque_bera_pval(p))
        allocate(res%mode(p),res%mode_freq(p),res%median(p))
        allocate(res%percentile_values(size(probs),p))
        res%nobs=n
        res%missing=n
        res%count=0
        res%mode_count=0
        res%mean=nan
        res%std=nan
        res%std_err=nan
        res%lower_ci=nan
        res%upper_ci=nan
        res%iqr=nan
        res%iqr_normal=nan
        res%mad=nan
        res%mad_normal=nan
        res%coef_var=nan
        res%range=nan
        res%minimum=nan
        res%maximum=nan
        res%skew=nan
        res%kurtosis=nan
        res%jarque_bera=nan
        res%jarque_bera_pval=nan
        res%mode=nan
        res%mode_freq=nan
        res%median=nan
        res%percentile_values=nan
        allocate(available(n))
        do j=1,p
            k=0
            do i=1,n
                if (.not.ieee_is_nan(y(i,j))) then
                    k=k+1
                    available(k)=y(i,j)
                end if
            end do
            res%missing(j)=n-k
            res%count(j)=k
            if (k==0) cycle
            call sort_values(available(:k))
            mu = sum(available(:k))/real(k,dp)
            res%mean(j)=mu
            res%minimum(j)=available(1)
            res%maximum(j)=available(k)
            res%range(j)=available(k)-available(1)
            res%median(j)=linear_quantile(available(:k),0.5_dp)
            q25=linear_quantile(available(:k),0.25_dp)
            q75=linear_quantile(available(:k),0.75_dp)
            res%iqr(j)=q75-q25
            res%iqr_normal(j)=res%iqr(j)/(normal_ppf(0.75_dp)-normal_ppf(0.25_dp))
            res%mad(j)=sum(abs(available(:k)-mu))/real(k,dp)
            res%mad_normal(j)=res%mad(j)/sqrt(2.0_dp/pi)
            do i=1,size(probs)
                res%percentile_values(i,j)=linear_quantile(available(:k),probs(i)/100.0_dp)
            end do
            maxcount=0
            nmode=1
            i=1
            do while (i<=k)
                lastcount=1
                do while (i+lastcount<=k)
                    if (available(i+lastcount)/=available(i)) exit
                    lastcount=lastcount+1
                end do
                if (lastcount>maxcount) then
                    maxcount=lastcount
                    nmode=i
                end if
                i=i+lastcount
            end do
            res%mode(j)=available(nmode)
            res%mode_count(j)=maxcount
            res%mode_freq(j)=real(maxcount,dp)/real(k,dp)
            if (k<2) cycle
            scratch=available(:k)-mu
            m2=sum(scratch*scratch)/real(k,dp)
            res%std(j)=sqrt(m2*real(k,dp)/real(k-1,dp))
            res%std_err(j)=res%std(j)/sqrt(real(k,dp))
            critical=normal_ppf(1.0_dp-res%alpha/2.0_dp)
            if (res%use_t) critical=t_ppf(1.0_dp-res%alpha/2.0_dp,real(k-1,dp))
            res%lower_ci(j)=mu-critical*res%std_err(j)
            res%upper_ci(j)=mu+critical*res%std_err(j)
            if (mu/=0.0_dp) res%coef_var(j)=res%std(j)/mu
            if (m2<=0.0_dp) cycle
            m3=sum(scratch**3)/real(k,dp)
            m4=sum(scratch**4)/real(k,dp)
            res%skew(j)=m3/(m2**1.5_dp)
            res%kurtosis(j)=m4/(m2*m2)
            res%jarque_bera(j)=real(k,dp)/6.0_dp*(res%skew(j)**2 + &
                0.25_dp*(res%kurtosis(j)-3.0_dp)**2)
            res%jarque_bera_pval(j)=exp(-0.5_dp*res%jarque_bera(j))
        end do
        res%status=0
        res%message='Success'
    end function describe_matrix

    pure function linear_quantile(sorted, q) result(x)
        real(dp), intent(in) :: sorted(:)    !! Finite data sorted in ascending order
        real(dp), intent(in) :: q            !! Fraction from 0 to 1, inclusive
        real(dp) :: x
        real(dp) :: position, frac
        integer :: left, right
        position=q*real(size(sorted)-1,dp)
        left=int(floor(position))+1
        right=min(left+1,size(sorted))
        frac=position-real(left-1,dp)
        x=(1.0_dp-frac)*sorted(left)+frac*sorted(right)
    end function linear_quantile

    recursive subroutine sort_values(x)
        real(dp), intent(inout) :: x(:)    !! In-place ascending sort
        real(dp) :: pivot, temporary
        integer :: left, right, n
        n=size(x)
        if (n<=1) return
        pivot=x((n+1)/2)
        left=1
        right=n
        do
            do while (x(left)<pivot)
                left=left+1
            end do
            do while (x(right)>pivot)
                right=right-1
            end do
            if (left<=right) then
                temporary=x(left)
                x(left)=x(right)
                x(right)=temporary
                left=left+1
                right=right-1
                if (left>right) exit
            else
                exit
            end if
        end do
        if (right>1) call sort_values(x(:right))
        if (left<n) call sort_values(x(left:))
    end subroutine sort_values

end module statsmodels_descriptivestats
