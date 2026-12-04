! SPDX-License-Identifier: MIT
! Independent Fortran implementation of selected statsmodels.stats._lilliefors
! and statsmodels.stats._adnorm tests; statsmodels 0.14.6 numerical conventions.
! The calibration tables in statsmodels_gof_tables carry their own BSD license.
module statsmodels_gof
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_gof_tables, only : lilliefors_table_pvalue
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.414213562373095048801688724209698_dp

    public :: gof_test_results, lilliefors, kstest_fit, kstest_normal, kstest_exponential
    public :: normal_ad, anderson_statistic_normal, chisquare_effectsize
    interface chisquare_effectsize
        module procedure chisquare_effectsize_vector, chisquare_effectsize_matrix
    end interface

    type :: gof_test_results
        !! A one-sample goodness-of-fit statistic and calibrated p-value.
        real(dp) :: statistic = 0.0_dp         !! Lilliefors KS D or normal AD A^2
        real(dp) :: pvalue = 0.0_dp            !! calibrated right-tail probability
        real(dp) :: d_plus = 0.0_dp            !! Lilliefors positive signed discrepancy
        real(dp) :: d_minus = 0.0_dp           !! Lilliefors negative signed discrepancy
        integer :: nobs = 0                   !! number of observations
        integer :: status = 1                 !! 0=success, 1=invalid input, 2=degenerate
        character(len=12) :: distribution = '' !! 'norm' or 'exp'
        character(len=12) :: pvalue_method = ''!! 'table', 'approx', or 'AD'
        character(len=160) :: message = 'Not calculated'
    end type gof_test_results

contains

    pure real(dp) function chisquare_effectsize_vector(probs0,probs1,correction,cohen) result(e)
        !! Cohen's goodness-of-fit effect size; optional Pederson-Johnson correction.
        real(dp), intent(in) :: probs0(:)
        real(dp), intent(in) :: probs1(:)
        real(dp), intent(in), optional :: correction(2) ! nobs, df
        logical, intent(in), optional :: cohen
        real(dp), allocatable :: p(:), q(:), d(:)
        real(dp) :: m0, m1, n, df, d2
        logical :: root
        e=ieee_value(0.0_dp,ieee_quiet_nan)
        if (size(probs0)==0 .or. size(probs0)/=size(probs1)) return
        if (.not.all(ieee_is_finite(probs0)) .or. .not.all(ieee_is_finite(probs1))) return
        if (any(probs0<0.0_dp) .or. any(probs1<0.0_dp)) return
        if (present(correction)) then
            if (.not.all(ieee_is_finite(correction))) return
            if (correction(1)<=1.0_dp .or. correction(2)<0.0_dp) return
        end if
        m0=maxval(probs0); m1=maxval(probs1)
        if (min(m0,m1)<=0.0_dp) return
        p=probs0/m0; p=p/sum(p)
        q=probs1/m1; q=q/sum(q)
        ! A zero null cell produces an undefined correction, or an infinite
        ! uncorrected effect if the alternative assigns positive mass there.
        if (any(p==0.0_dp)) then
            if (present(correction) .or. any(p==0.0_dp .and. q==0.0_dp)) return
            e=ieee_value(0.0_dp,ieee_positive_inf); return
        end if
        d=q-p
        d2=sum((d/sqrt(p))**2)
        if (present(correction)) then
            n=correction(1); df=correction(2)
            d2=max(0.0_dp,d2*(n/(n-1.0_dp))-(sum(d/p)+df)/(n-1.0_dp))
        end if
        root=.true.
        if (present(cohen)) root=cohen
        e=d2
        if (root) e=sqrt(d2)
    end function chisquare_effectsize_vector

    pure function chisquare_effectsize_matrix(probs0,probs1,correction,cohen,axis) result(e)
        !! Native Fortran axis numbering: 1 for columns (default), 2 for rows.
        real(dp), intent(in) :: probs0(:,:)
        real(dp), intent(in) :: probs1(:,:)
        real(dp), intent(in), optional :: correction(2)
        logical, intent(in), optional :: cohen
        integer, intent(in), optional :: axis
        real(dp), allocatable :: e(:)
        integer :: ax, i, n, i0, i1
        ax=1
        if (present(axis)) ax=axis
        allocate(e(0))
        select case(ax)
        case(1)
            if (size(probs0,1)/=size(probs1,1)) return
            n=max(size(probs0,2),size(probs1,2))
            if (min(size(probs0,2),size(probs1,2))==0) return
            if (size(probs0,2)/=n .and. size(probs0,2)/=1) return
            if (size(probs1,2)/=n .and. size(probs1,2)/=1) return
            deallocate(e); allocate(e(n))
            do i=1,n
                i0=min(i,size(probs0,2)); i1=min(i,size(probs1,2))
                e(i)=chisquare_effectsize_vector(probs0(:,i0),probs1(:,i1),correction,cohen)
            end do
        case(2)
            if (size(probs0,2)/=size(probs1,2)) return
            n=max(size(probs0,1),size(probs1,1))
            if (min(size(probs0,1),size(probs1,1))==0) return
            if (size(probs0,1)/=n .and. size(probs0,1)/=1) return
            if (size(probs1,1)/=n .and. size(probs1,1)/=1) return
            deallocate(e); allocate(e(n))
            do i=1,n
                i0=min(i,size(probs0,1)); i1=min(i,size(probs1,1))
                e(i)=chisquare_effectsize_vector(probs0(i0,:),probs1(i1,:),correction,cohen)
            end do
        end select
    end function chisquare_effectsize_matrix

    function lilliefors(x, dist, pvalmethod) result(out)
        !! Lilliefors two-sided KS test with fitted normal/exponential parameters.
        !! Python statsmodels kstest_fit reference: ddof=1 for normal, mean for exp.
        real(dp), intent(in) :: x(:)                    !! univariate observations
        character(len=*), intent(in), optional :: dist !! 'norm' (default) or 'exp'
        character(len=*), intent(in), optional :: pvalmethod !! 'table' (default) or 'approx'
        type(gof_test_results) :: out                   !! test statistic, p-value, status
        character(len=:), allocatable :: which, method
        real(dp), allocatable :: sorted(:)
        real(dp) :: avg, sd, mean_square, cdf, z, nreal, ncalc, dcalc
        integer :: n, i
        logical :: exponential

        which='norm'
        if (present(dist)) which=trim(adjustl(dist))
        method='table'
        if (present(pvalmethod)) method=trim(adjustl(pvalmethod))
        out%nobs=size(x)
        if (which /= 'norm' .and. which /= 'exp') then
            out%message='Distribution must be norm or exp'
            return
        end if
        if (method /= 'table' .and. method /= 'approx') then
            out%message='pvalmethod must be table or approx'
            return
        end if
        exponential=(which=='exp')
        n=size(x)
        if ((.not. exponential .and. n<4) .or. (exponential .and. n<3)) then
            out%message='Normal requires n>=4; exponential requires n>=3'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            out%message='All observations must be finite'
            return
        end if
        out%distribution=which
        if (exponential) method='table' ! statsmodels overrides approx for exp.
        out%pvalue_method=method
        nreal=real(n,dp)
        avg=sum(x)/nreal
        if (.not. ieee_is_finite(avg)) then
            out%status=2
            out%message='Sample mean overflowed'
            return
        end if
        if (exponential) then
            if (avg<=0.0_dp) then
                out%status=2
                out%message='Exponential mean must be positive'
                return
            end if
            sd=avg
        else
            mean_square=sum((x-avg)**2)
            sd=sqrt(mean_square/real(n-1,dp))
            if (.not. ieee_is_finite(sd) .or. sd<=0.0_dp) then
                out%status=2
                out%message='Normal sample standard deviation must be positive and finite'
                return
            end if
        end if
        sorted=x
        call sort_real(sorted)
        do i=1,n
            z=(sorted(i)-merge(0.0_dp,avg,exponential))/sd
            if (exponential) then
                cdf=exponential_cdf(z)
            else
                cdf=normal_cdf(z)
            end if
            out%d_plus=max(out%d_plus,real(i,dp)/nreal-cdf)
            out%d_minus=max(out%d_minus,cdf-real(i-1,dp)/nreal)
        end do
        out%statistic=max(out%d_plus,out%d_minus)
        if (method=='approx') then
            ncalc=nreal
            dcalc=out%statistic
            if (n>100) then
                dcalc=dcalc*(nreal/100.0_dp)**0.49_dp
                ncalc=100.0_dp
            end if
            out%pvalue=exp(-7.01256_dp*dcalc**2*(ncalc+2.78019_dp) &
                +2.99587_dp*dcalc*sqrt(ncalc+2.78019_dp) -0.122119_dp &
                +0.974598_dp/sqrt(ncalc)+1.67997_dp/ncalc)
            if (out%pvalue>0.1_dp) out%pvalue=lilliefors_table_pvalue(out%statistic,n,.false.)
        else
            out%pvalue=lilliefors_table_pvalue(out%statistic,n,exponential)
        end if
        out%status=0
        out%message='OK'
    end function lilliefors

    function kstest_fit(x, dist, pvalmethod) result(out)
        !! Alias for statsmodels.stats._lilliefors.kstest_fit.
        real(dp), intent(in) :: x(:)                    !! univariate observations
        character(len=*), intent(in), optional :: dist !! 'norm' or 'exp'
        character(len=*), intent(in), optional :: pvalmethod !! 'table' or 'approx'
        type(gof_test_results) :: out
        out=lilliefors(x,dist,pvalmethod)
    end function kstest_fit

    function kstest_normal(x, pvalmethod) result(out)
        !! Normal-specific Lilliefors alias.
        real(dp), intent(in) :: x(:)                       !! observations
        character(len=*), intent(in), optional :: pvalmethod !! 'table' or 'approx'
        type(gof_test_results) :: out
        out=lilliefors(x,'norm',pvalmethod)
    end function kstest_normal

    function kstest_exponential(x, pvalmethod) result(out)
        !! Exponential-specific alias; approx is automatically replaced by table.
        real(dp), intent(in) :: x(:)                       !! observations
        character(len=*), intent(in), optional :: pvalmethod !! ignored when 'approx'
        type(gof_test_results) :: out
        out=lilliefors(x,'exp',pvalmethod)
    end function kstest_exponential

    function normal_ad(x) result(out)
        !! Anderson-Darling normality test with estimated mean and ddof=1 SD.
        !! p-value uses Stephens' sample-size correction as in statsmodels 0.14.6.
        real(dp), intent(in) :: x(:)       !! univariate sample
        type(gof_test_results) :: out     !! A^2, p-value, and status
        real(dp) :: ad2a, nreal
        integer :: st, n
        n=size(x)
        out%nobs=n
        out%distribution='norm'
        out%pvalue_method='AD'
        out%statistic=anderson_statistic_normal(x,status=st)
        if (st/=0) then
            out%status=st
            out%message='Need at least 3 finite observations with positive sample variance'
            return
        end if
        nreal=real(n,dp)
        ad2a=out%statistic*(1.0_dp+0.75_dp/nreal+2.25_dp/nreal**2)
        if (ad2a<0.2_dp) then
            out%pvalue=1.0_dp-exp(-13.436_dp+101.14_dp*ad2a-223.73_dp*ad2a**2)
        else if (ad2a<0.34_dp) then
            out%pvalue=1.0_dp-exp(-8.318_dp+42.796_dp*ad2a-59.938_dp*ad2a**2)
        else if (ad2a<0.6_dp) then
            out%pvalue=exp(0.9177_dp-4.279_dp*ad2a-1.38_dp*ad2a**2)
        else if (ad2a<=13.0_dp) then
            out%pvalue=exp(1.2937_dp-5.709_dp*ad2a+0.0186_dp*ad2a**2)
        else
            out%pvalue=0.0_dp
        end if
        out%status=0
        out%message='OK'
    end function normal_ad

    function anderson_statistic_normal(x, mean_value, std_value, status) result(statistic)
        !! Anderson-Darling A^2 against the fitted or a known normal CDF.
        !! Providing both mean_value and std_value tests the specified CDF.
        real(dp), intent(in) :: x(:)                        !! observations
        real(dp), intent(in), optional :: mean_value       !! known population mean
        real(dp), intent(in), optional :: std_value        !! known population SD >0
        integer, intent(out), optional :: status            !! 0 success, 1 invalid, 2 degenerate
        real(dp) :: statistic                               !! A^2; NaN on invalid input
        real(dp), allocatable :: sorted(:)
        real(dp) :: avg, sd, term_low, term_high, s, nreal
        integer :: n, i, st

        st=1
        statistic=ieee_value(0.0_dp,ieee_quiet_nan)
        n=size(x)
        if (present(status)) status=st
        if (n<3 .or. .not. all(ieee_is_finite(x))) return
        if (present(mean_value) .neqv. present(std_value)) return
        nreal=real(n,dp)
        if (present(mean_value)) then
            avg=mean_value
            sd=std_value
            if (.not. ieee_is_finite(avg) .or. .not. ieee_is_finite(sd)) return
            if (sd<=0.0_dp) return
        else
            avg=sum(x)/nreal
            if (.not. ieee_is_finite(avg)) return
            sd=sqrt(sum((x-avg)**2)/real(n-1,dp))
            if (.not. ieee_is_finite(sd) .or. sd<=0.0_dp) then
                st=2
                if (present(status)) status=st
                return
            end if
        end if
        sorted=x
        call sort_real(sorted)
        s=0.0_dp
        do i=1,n
            ! Evaluate the two normal tails directly, avoiding cancellation
            ! of 1-CDF(z) for z near 8 or larger.
            term_low=normal_cdf((sorted(i)-avg)/sd)
            term_high=1.0_dp-normal_cdf((sorted(n+1-i)-avg)/sd)
            if (term_high<=0.0_dp) then
                ! Keep a meaningful finite tail after the CDF rounds to one.
                term_high=0.5_dp*erfc((sorted(n+1-i)-avg)/(sd*sqrt_two))
            end if
            if (term_low<=0.0_dp .or. term_high<=0.0_dp) then
                statistic=huge(0.0_dp) ! theoretical limit when either tail underflows
                st=0
                if (present(status)) status=st
                return
            end if
            s=s+real(2*i-1,dp)*(log(term_low)+log(term_high))/nreal
        end do
        statistic=max(0.0_dp,-nreal-s)
        st=0
        if (present(status)) status=st
    end function anderson_statistic_normal

    pure real(dp) function normal_cdf(z) result(v)
        real(dp), intent(in) :: z     !! normalized quantile
        if (z>0.0_dp) then
            v=1.0_dp-0.5_dp*erfc(z/sqrt_two)
        else
            v=0.5_dp*erfc(-z/sqrt_two)
        end if
    end function normal_cdf

    pure real(dp) function exponential_cdf(z) result(v)
        real(dp), intent(in) :: z     !! x divided by positive fitted mean
        real(dp) :: q
        if (z<=0.0_dp) then
            v=0.0_dp
        else if (z<0.001_dp) then
            ! Fifth-order expansion avoids 1-exp(-z) cancellation near 0.
            q=z
            v=q*(1.0_dp-q*(0.5_dp-q*(1.0_dp/6.0_dp-q*(1.0_dp/24.0_dp &
                -q*(1.0_dp/120.0_dp-q/720.0_dp)))))
        else
            v=1.0_dp-exp(-z)
        end if
    end function exponential_cdf

    subroutine sort_real(values)
        !! Ascending in-place heapsort: O(n log n), including repeated values.
        real(dp), intent(inout) :: values(:) !! finite unsorted observations
        integer :: n, left, right, i, j
        real(dp) :: temp
        n=size(values)
        if (n<2) return
        left=n/2+1
        right=n
        do
            if (left>1) then
                left=left-1
                temp=values(left)
            else
                temp=values(right)
                values(right)=values(1)
                right=right-1
                if (right==1) then
                    values(1)=temp
                    exit
                end if
            end if
            i=left
            j=left*2
            do while(j<=right)
                if (j<right) then
                    if (values(j)<values(j+1)) j=j+1
                end if
                if (temp>=values(j)) exit
                values(i)=values(j)
                i=j
                j=2*j
            end do
            values(i)=temp
        end do
    end subroutine sort_real
end module statsmodels_gof
