! SPDX-License-Identifier: MIT
! Robust medcouple skewness from statsmodels.stats.stattools.
!
! The implementation calculates the exact median of the medcouple kernel,
! including the anti-diagonal tie convention used by statsmodels' legacy
! algorithm.  Work and memory are quadratic in sample size; this is not a
! translation of the approximate O(n log n) fast algorithm.
module statsmodels_stattools
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    integer(int64), parameter :: maximum_kernel_pairs = 20000000_int64
    public :: medcouple, robust_skewness, robust_kurtosis, expected_robust_kurtosis
    public :: omni_normtest, omni_normtest_results

    interface robust_skewness
        module procedure robust_skewness_vector
        module procedure robust_skewness_matrix
    end interface robust_skewness

    interface robust_kurtosis
        module procedure robust_kurtosis_vector
        module procedure robust_kurtosis_matrix
    end interface robust_kurtosis

    interface medcouple
        module procedure medcouple_vector
        module procedure medcouple_matrix
    end interface medcouple


    ! Diagnostic result for the D'Agostino--Pearson omnibus normality test.
    type :: omni_normtest_results
        real(dp) :: statistic = 0.0_dp       !! Sum of squared skewness/kurtosis z scores
        real(dp) :: pvalue = 0.0_dp          !! Upper chi-square(2) tail probability
        real(dp) :: skew_z = 0.0_dp          !! Transformed normality skewness statistic
        real(dp) :: kurtosis_z = 0.0_dp      !! Transformed normality kurtosis statistic
        integer :: status = 1              !! 0=valid; 1=n<8; 2=nonfinite; 3=axis; 4=undefined
    end type omni_normtest_results

    interface omni_normtest
        module procedure omni_normtest_vector
        module procedure omni_normtest_matrix
    end interface omni_normtest

contains

    function medcouple_vector(y, status) result(mc)
        !! Exact medcouple, using statsmodels's zero/zero tie ordering.
        !! 0=success; 1=sample too small; 2=nonfinite; 3=resource limit.
        real(dp), intent(in) :: y(:)        !! Univariate observations, n >= 3
        integer, optional, intent(out) :: status !! Diagnostic status code
        real(dp) :: mc                   !! Robust skewness in [-1, 1]
        real(dp), allocatable :: sorted(:), scratch(:), kernel(:)
        real(dp) :: location, maximum, lower, upper, denominator, a, b
        integer :: n, nlow, first_upper, nupper, nties, i, j, pos, tie_j, allocation_status
        integer(int64) :: npairs

        mc = ieee_value(0.0_dp, ieee_quiet_nan)
        if (present(status)) status=1
        n=size(y)
        if (n<3) return
        if (present(status)) status=2
        if (.not. all(ieee_is_finite(y))) return

        sorted=y
        allocate(scratch(n))
        call merge_sort(sorted, scratch, 1, n)
        deallocate(scratch)

        ! Affine normalization is needed only when differences could overflow.
        maximum=maxval(abs(sorted))
        if (maximum>huge(1.0_dp)/4.0_dp) sorted=sorted/maximum
        if (mod(n,2)==1) then
            location=sorted((n+1)/2)
        else
            location=0.5_dp*sorted(n/2)+0.5_dp*sorted(n/2+1)
        end if
        sorted=sorted-location
        ! All equal input is a valid, symmetric medcouple.
        if (all(sorted==0.0_dp)) then
            mc=0.0_dp
            if (present(status)) status=0
            return
        end if

        nlow=count(sorted<=0.0_dp)
        first_upper=findloc(sorted>=0.0_dp, .true., dim=1)
        ! FINDLOC on a logical expression returns the first nonzero index.
        nupper=n-first_upper+1
        nties=count(sorted==0.0_dp)
        npairs=int(nlow,int64)*int(nupper,int64)
        if (present(status)) status=3
        if (npairs>maximum_kernel_pairs) return
        allocate(kernel(int(npairs)),stat=allocation_status)
        if (allocation_status/=0) return
        pos=0
        do i=1,nupper
            upper=sorted(first_upper+i-1)
            do j=1,nlow
                lower=sorted(j)
                pos=pos+1
                if (upper==0.0_dp .and. lower==0.0_dp) then
                    tie_j=j-(nlow-nties)
                    if (i+tie_j<nties+1) then
                        kernel(pos)=-1.0_dp
                    else if (i+tie_j>nties+1) then
                        kernel(pos)=1.0_dp
                    else
                        kernel(pos)=0.0_dp
                    end if
                else
                    denominator=upper-lower
                    kernel(pos)=(upper+lower)/denominator
                end if
            end do
        end do

        call select_order_statistic(kernel, (pos+1)/2, a)
        if (mod(pos,2)==1) then
            mc=a
        else
            call select_order_statistic(kernel, (pos+2)/2, b)
            mc=0.5_dp*a+0.5_dp*b
        end if
        ! Prevent roundoff from producing values outside mathematical bounds.
        mc=max(-1.0_dp,min(1.0_dp,mc))
        if (present(status)) status=0
    end function medcouple_vector

    function medcouple_matrix(y, axis, status) result(mc)
        !! Calculate medcouples across a 2-D input with Fortran 1-based axis.
        !! The default axis=1 processes each column (Python axis=0).
        real(dp), intent(in) :: y(:,:)    !! Input observations (rows, columns)
        integer, optional, intent(in) :: axis !! 1=down columns, 2=across rows
        integer, optional, intent(out) :: status !! 0 only if every slice succeeds
        real(dp), allocatable :: mc(:)    !! One medcouple per column or row
        integer :: direction, i, local_status, overall_status

        direction=1
        if (present(axis)) direction=axis
        if (present(status)) status=3
        if (direction/=1 .and. direction/=2) then
            allocate(mc(0))
            return
        end if
        overall_status=0
        if (direction==1) then
            allocate(mc(size(y,2)))
            if (size(mc)==0) overall_status=1
            do i=1,size(y,2)
                mc(i)=medcouple_vector(y(:,i),local_status)
                if (overall_status==0 .and. local_status/=0) overall_status=local_status
            end do
        else
            allocate(mc(size(y,1)))
            if (size(mc)==0) overall_status=1
            do i=1,size(y,1)
                mc(i)=medcouple_vector(y(i,:),local_status)
                if (overall_status==0 .and. local_status/=0) overall_status=local_status
            end do
        end if
        if (present(status)) status=overall_status
    end function medcouple_matrix

    recursive subroutine merge_sort(x,work,lo,hi)
        real(dp), intent(inout) :: x(:)   !! Array to sort in ascending order
        real(dp), intent(inout) :: work(:) !! Scratch array of same length
        integer, intent(in) :: lo         !! First position, inclusive
        integer, intent(in) :: hi         !! Final position, inclusive
        integer :: mid, i, j, k

        if (hi<=lo) return
        mid=lo+(hi-lo)/2
        call merge_sort(x,work,lo,mid)
        call merge_sort(x,work,mid+1,hi)
        i=lo
        j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=x(j)
                j=j+1
            else if (j>hi) then
                work(k)=x(i)
                i=i+1
            else if (x(i)<=x(j)) then
                work(k)=x(i)
                i=i+1
            else
                work(k)=x(j)
                j=j+1
            end if
        end do
        x(lo:hi)=work(lo:hi)
    end subroutine merge_sort

    subroutine select_order_statistic(x,k,value)
        !! Three-way quickselect; ties do not cause quadratic partitioning.
        real(dp), intent(inout) :: x(:)   !! Selection work array
        integer, intent(in) :: k          !! 1-based requested order statistic
        real(dp), intent(out) :: value    !! Element with sorted index k
        real(dp) :: pivot, work
        integer :: lo, hi, mid, lt, gt, i

        lo=1
        hi=size(x)
        do while (lo<hi)
            mid=lo+(hi-lo)/2
            pivot=median_three(x(lo),x(mid),x(hi))
            i=lo
            lt=lo
            gt=hi
            do while(i<=gt)
                if (x(i)<pivot) then
                    work=x(lt)
                    x(lt)=x(i)
                    x(i)=work
                    lt=lt+1
                    i=i+1
                else if (x(i)>pivot) then
                    work=x(gt)
                    x(gt)=x(i)
                    x(i)=work
                    gt=gt-1
                else
                    i=i+1
                end if
            end do
            if (k<lt) then
                hi=lt-1
            else if (k>gt) then
                lo=gt+1
            else
                value=pivot
                return
            end if
        end do
        value=x(lo)
    end subroutine select_order_statistic

    pure function median_three(a,b,c) result(m)
        real(dp), intent(in) :: a       !! First real value
        real(dp), intent(in) :: b       !! Second real value
        real(dp), intent(in) :: c       !! Third real value
        real(dp) :: m                  !! Median of three

        if (a<b) then
            if (b<c) then
                m=b
            else if (a<c) then
                m=c
            else
                m=a
            end if
        else
            if (a<c) then
                m=a
            else if (b<c) then
                m=c
            else
                m=b
            end if
        end if
    end function median_three

    ! Kim and White's robust skewness and kurtosis measures, with the default
    ! linear-interpolation (Hyndman--Fan type 7) NumPy percentile convention.
    ! Public reductions are Fortran-column-major: axis=1 is down columns.
    ! Status: 0=success, 1=n<2/empty reduction, 2=nonfinite input,
    !         3=invalid percentile arguments or axis, 4=undefined statistic.

    function robust_skewness_vector(y, status) result(sk)
        !! Four skewness measures SK1-SK4 as in statsmodels.stats.stattools.
        real(dp), intent(in) :: y(:)              !! Sample of at least two finite values
        integer, optional, intent(out) :: status  !! 0=success; see module status legend
        real(dp) :: sk(4)                         !! Moment, quartile, MAD-median, SD measures
        real(dp), allocatable :: s(:), work(:)
        real(dp) :: mu, median, quartile1, quartile3, deviation, scale, m2
        real(dp) :: sigma, m3, mad, nan_value, sample_size
        integer :: n

        nan_value=ieee_value(0.0_dp, ieee_quiet_nan)
        sk=nan_value
        if (present(status)) status=1
        n=size(y)
        if (n<2) return
        if (present(status)) status=2
        if (.not.all(ieee_is_finite(y))) return

        allocate(s(n),work(n))
        s=y
        call merge_sort(s,work,1,n)
        sample_size=real(n,dp)
        quartile1=linear_quantile(s,25.0_dp)
        median=linear_quantile(s,50.0_dp)
        quartile3=linear_quantile(s,75.0_dp)
        mu=sum(s/sample_size)

        deviation=maxval(abs(s-mu))
        if (deviation>0.0_dp) then
            scale=deviation
            m2=sum(((s-mu)/scale)**2)/sample_size
            sigma=scale*sqrt(m2)
            if (m2>0.0_dp) then
                m3=sum(((s-mu)/scale)**3)/sample_size
                sk(1)=m3/(m2*sqrt(m2))
            end if
            if (sigma>0.0_dp) sk(4)=(mu-median)/sigma
        end if
        if (quartile3>quartile1) sk(2)=(quartile1+quartile3-2.0_dp*median)/(quartile3-quartile1)
        mad=sum(abs(s-median)/sample_size)
        if (mad>0.0_dp) sk(3)=(mu-median)/mad

        if (present(status)) then
            status=0
            if (.not.all(ieee_is_finite(sk))) status=4
        end if
    end function robust_skewness_vector

    function robust_skewness_matrix(y, axis, status) result(sk)
        !! Four skewness estimators for each column (axis=1) or row (axis=2).
        real(dp), intent(in) :: y(:,:)            !! Rows are observations for axis=1
        integer, optional, intent(in) :: axis     !! 1=columns (default); 2=rows
        integer, optional, intent(out) :: status  !! First nonzero slice status
        real(dp), allocatable :: sk(:,:)          !! (4, number of columns or rows)
        integer :: direction, i, local_status, overall_status

        direction=1
        if (present(axis)) direction=axis
        if (present(status)) status=3
        if (direction/=1 .and. direction/=2) then
            allocate(sk(0,0))
            return
        end if
        overall_status=0
        if (direction==1) then
            allocate(sk(4,size(y,2)))
            if (size(sk,2)==0) overall_status=1
            do i=1,size(y,2)
                sk(:,i)=robust_skewness_vector(y(:,i),local_status)
                if (overall_status==0 .and. local_status/=0) overall_status=local_status
            end do
        else
            allocate(sk(4,size(y,1)))
            if (size(sk,2)==0) overall_status=1
            do i=1,size(y,1)
                sk(:,i)=robust_skewness_vector(y(i,:),local_status)
                if (overall_status==0 .and. local_status/=0) overall_status=local_status
            end do
        end if
        if (present(status)) status=overall_status
    end function robust_skewness_matrix

    function expected_robust_kurtosis(ab, dg, status) result(expected)
        !! Gaussian population baselines for the four Kim--White kurtosis measures.
        real(dp), optional, intent(in) :: ab(2)   !! KR3 tail/center percent, default [5,50]
        real(dp), optional, intent(in) :: dg(2)   !! KR4 tail/center percent, default [2.5,25]
        integer, optional, intent(out) :: status  !! 0, 3=bad bands, 4=undefined reference
        real(dp) :: expected(4)                   !! Gaussian benchmarks, first is 3
        real(dp) :: a(2), d(2), q1, q2, q3, q5, q6, q7
        real(dp) :: q_alpha, q_beta, q_delta, q_gamma, nan_value

        nan_value=ieee_value(0.0_dp, ieee_quiet_nan)
        expected=nan_value
        if (present(status)) status=3
        a=[5.0_dp,50.0_dp]
        d=[2.5_dp,25.0_dp]
        if (present(ab)) a=ab
        if (present(dg)) d=dg
        if (.not.valid_percentile_bands(a,d)) return

        q1=standard_normal_quantile(0.125_dp)
        q2=standard_normal_quantile(0.25_dp)
        q3=standard_normal_quantile(0.375_dp)
        q5=standard_normal_quantile(0.625_dp)
        q6=standard_normal_quantile(0.75_dp)
        q7=standard_normal_quantile(0.875_dp)
        q_alpha=standard_normal_quantile(a(1)/100.0_dp)
        q_beta=standard_normal_quantile(a(2)/100.0_dp)
        q_delta=standard_normal_quantile(d(1)/100.0_dp)
        q_gamma=standard_normal_quantile(d(2)/100.0_dp)

        expected(1)=3.0_dp
        expected(2)=((q7-q5)+(q3-q1))/(q6-q2)
        expected(3)=exp(log(a(2))-log(a(1))-0.5_dp*(q_alpha*q_alpha-q_beta*q_beta))
        if (abs(q_gamma)>tiny(1.0_dp)) expected(4)=q_delta/q_gamma
        if (present(status)) then
            status=0
            if (.not.all(ieee_is_finite(expected))) status=4
        end if
    end function expected_robust_kurtosis

    function robust_kurtosis_vector(y, ab, dg, excess, status) result(kr)
        !! Four Kim--White kurtosis measures; excess of Gaussian expectation by default.
        real(dp), intent(in) :: y(:)              !! Sample of at least two finite values
        real(dp), optional, intent(in) :: ab(2)   !! KR3 alpha/beta, default [5,50] percent
        real(dp), optional, intent(in) :: dg(2)   !! KR4 delta/gamma, default [2.5,25] percent
        logical, optional, intent(in) :: excess   !! Subtract Gaussian reference (default true)
        integer, optional, intent(out) :: status  !! 0=success; see module status legend
        real(dp) :: kr(4)                         !! Moment, octiles, tail means, percentile ratio
        real(dp), allocatable :: s(:), work(:)
        real(dp) :: a(2), d(2), baseline(4), sample_size, mu, deviation, m2, m4
        real(dp) :: q125, q25, q375, q625, q75, q875, lower_a, upper_a, lower_b, upper_b
        real(dp) :: q_delta, q_1mdelta, q_gamma, q_1mgamma, ls_a, us_a, ls_b, us_b
        real(dp) :: nan_value
        integer :: n, i, count_la, count_ua, count_lb, count_ub, reference_status
        logical :: subtract_gaussian

        nan_value=ieee_value(0.0_dp,ieee_quiet_nan)
        kr=nan_value
        if (present(status)) status=1
        n=size(y)
        if (n<2) return
        if (present(status)) status=2
        if (.not.all(ieee_is_finite(y))) return

        a=[5.0_dp,50.0_dp]
        d=[2.5_dp,25.0_dp]
        if (present(ab)) a=ab
        if (present(dg)) d=dg
        if (present(status)) status=3
        if (.not.valid_percentile_bands(a,d)) return

        subtract_gaussian=.true.
        if (present(excess)) subtract_gaussian=excess
        baseline=0.0_dp
        if (subtract_gaussian) then
            baseline=expected_robust_kurtosis(a,d,reference_status)
            if (reference_status/=0) then
                if (present(status)) status=reference_status
                return
            end if
        end if

        allocate(s(n),work(n))
        s=y
        call merge_sort(s,work,1,n)
        sample_size=real(n,dp)
        q125=linear_quantile(s,12.5_dp)
        q25=linear_quantile(s,25.0_dp)
        q375=linear_quantile(s,37.5_dp)
        q625=linear_quantile(s,62.5_dp)
        q75=linear_quantile(s,75.0_dp)
        q875=linear_quantile(s,87.5_dp)
        q_delta=linear_quantile(s,d(1))
        q_1mdelta=linear_quantile(s,100.0_dp-d(1))
        q_gamma=linear_quantile(s,d(2))
        q_1mgamma=linear_quantile(s,100.0_dp-d(2))
        lower_a=linear_quantile(s,a(1))
        upper_a=linear_quantile(s,100.0_dp-a(1))
        lower_b=linear_quantile(s,a(2))
        upper_b=linear_quantile(s,100.0_dp-a(2))

        mu=sum(s/sample_size)
        deviation=maxval(abs(s-mu))
        if (deviation>0.0_dp) then
            m2=sum(((s-mu)/deviation)**2)/sample_size
            if (m2>0.0_dp) then
                m4=sum(((s-mu)/deviation)**4)/sample_size
                kr(1)=m4/(m2*m2)-baseline(1)
            end if
        end if
        if (q75>q25) kr(2)=((q875-q625)+(q375-q125))/(q75-q25)-baseline(2)
        if (q_1mgamma/=q_gamma) kr(4)=(q_1mdelta-q_delta)/(q_1mgamma-q_gamma)-baseline(4)

        ! The strict inequalities are intentional: statsmodels' _kr3 uses
        ! y[y < quantile] and y[y > quantile], excluding observations on ties.
        ls_a=0.0_dp
        us_a=0.0_dp
        ls_b=0.0_dp
        us_b=0.0_dp
        count_la=0
        count_ua=0
        count_lb=0
        count_ub=0
        do i=1,n
            if (s(i)<lower_a) then
                ls_a=ls_a+s(i)
                count_la=count_la+1
            end if
            if (s(i)>upper_a) then
                us_a=us_a+s(i)
                count_ua=count_ua+1
            end if
            if (s(i)<lower_b) then
                ls_b=ls_b+s(i)
                count_lb=count_lb+1
            end if
            if (s(i)>upper_b) then
                us_b=us_b+s(i)
                count_ub=count_ub+1
            end if
        end do
        if (min(count_la,count_ua,count_lb,count_ub)>0) then
            ls_a=ls_a/real(count_la,dp)
            us_a=us_a/real(count_ua,dp)
            ls_b=ls_b/real(count_lb,dp)
            us_b=us_b/real(count_ub,dp)
            if (us_b/=ls_b) kr(3)=(us_a-ls_a)/(us_b-ls_b)-baseline(3)
        end if
        if (present(status)) then
            status=0
            if (.not.all(ieee_is_finite(kr))) status=4
        end if
    end function robust_kurtosis_vector

    function robust_kurtosis_matrix(y, axis, ab, dg, excess, status) result(kr)
        !! Four Kim--White kurtosis measures for each row or column.
        real(dp), intent(in) :: y(:,:)            !! Input matrix
        integer, optional, intent(in) :: axis     !! 1=columns (default); 2=rows
        real(dp), optional, intent(in) :: ab(2)   !! KR3 percent bands [alpha, beta]
        real(dp), optional, intent(in) :: dg(2)   !! KR4 percent bands [delta, gamma]
        logical, optional, intent(in) :: excess   !! Subtract normal reference (default true)
        integer, optional, intent(out) :: status  !! First nonzero slice status
        real(dp), allocatable :: kr(:,:)          !! Shape (4, number of reduced slices)
        integer :: direction, i, local_status, overall_status

        direction=1
        if (present(axis)) direction=axis
        if (present(status)) status=3
        if (direction/=1 .and. direction/=2) then
            allocate(kr(0,0))
            return
        end if
        overall_status=0
        if (direction==1) then
            allocate(kr(4,size(y,2)))
            if (size(kr,2)==0) overall_status=1
            do i=1,size(y,2)
                kr(:,i)=robust_kurtosis_vector(y(:,i),ab=ab,dg=dg,excess=excess,status=local_status)
                if (overall_status==0 .and. local_status/=0) overall_status=local_status
            end do
        else
            allocate(kr(4,size(y,1)))
            if (size(kr,2)==0) overall_status=1
            do i=1,size(y,1)
                kr(:,i)=robust_kurtosis_vector(y(i,:),ab=ab,dg=dg,excess=excess,status=local_status)
                if (overall_status==0 .and. local_status/=0) overall_status=local_status
            end do
        end if
        if (present(status)) status=overall_status
    end function robust_kurtosis_matrix

    pure function linear_quantile(sorted, percentage) result(value)
        !! NumPy percentile default: type-7 interpolation of sorted observations.
        real(dp), intent(in) :: sorted(:)         !! Ascending finite sample, n>=2
        real(dp), intent(in) :: percentage        !! Percentile from 0 to 100
        real(dp) :: value                        !! Linearly interpolated order statistic
        real(dp) :: position, weight
        integer :: lo

        position=1.0_dp+real(size(sorted)-1,dp)*(percentage/100.0_dp)
        lo=max(1,min(size(sorted),int(position)))
        if (lo>=size(sorted)) then
            value=sorted(size(sorted))
        else if (sorted(lo)==sorted(lo+1)) then
            ! Preserve exact tie values: averaging identical endpoints can
            ! move a strict-tail cutoff by one ULP and change membership.
            value=sorted(lo)
        else
            weight=position-real(lo,dp)
            value=(1.0_dp-weight)*sorted(lo)+weight*sorted(lo+1)
        end if
    end function linear_quantile

    pure logical function valid_percentile_bands(a,d) result(valid)
        real(dp), intent(in) :: a(2)              !! KR3 alpha/beta percent cutoffs
        real(dp), intent(in) :: d(2)              !! KR4 delta/gamma percent cutoffs
        valid=.false.
        if (.not.all(ieee_is_finite(a)) .or. .not.all(ieee_is_finite(d))) return
        valid=(a(1)>0.0_dp .and. a(1)<a(2) .and. a(2)<100.0_dp .and. &
               d(1)>0.0_dp .and. d(1)<d(2) .and. d(2)<100.0_dp)
    end function valid_percentile_bands

    pure function standard_normal_quantile(p) result(x)
        !! Inverse standard normal CDF via the complementary error function.
        !! Bracket/bisect the positive tail to avoid cancellation for small p.
        real(dp), intent(in) :: p                 !! Strictly interior CDF probability
        real(dp) :: x                            !! Standard normal quantile
        real(dp) :: lower, upper, middle, target, tail
        integer :: iteration

        if (p==0.5_dp) then
            x=0.0_dp
            return
        end if
        target=min(p,1.0_dp-p)
        lower=0.0_dp
        upper=40.0_dp
        do iteration=1,90
            middle=0.5_dp*(lower+upper)
            tail=0.5_dp*erfc(middle/sqrt(2.0_dp))
            if (tail>target) then
                lower=middle
            else
                upper=middle
            end if
            if (middle==lower .and. middle==upper) exit
        end do
        x=0.5_dp*(lower+upper)
        if (p<0.5_dp) x=-x
    end function standard_normal_quantile

    function omni_normtest_vector(y, status) result(test)
        !! D'Agostino--Pearson K^2 test, identical transforms to scipy.stats.normaltest.
        !! As in statsmodels, n=8..19 is evaluated despite the kurtosis-z warning
        !! recommending 20 or more observations for accurate asymptotic inference.
        real(dp), intent(in) :: y(:)                 !! Univariate sample/residuals, length >=8
        integer, optional, intent(out) :: status    !! 0=success; 1=small; 2=nonfinite; 4=undefined
        type(omni_normtest_results) :: test         !! Statistic, p-value, z scores and status
        real(dp), allocatable :: centered(:)
        real(dp) :: rn, location, scale, m2, m3, m4, skewness, kurtosis
        real(dp) :: scaled_skew, beta2, w2, delta, alpha, expect_kurt, variance_kurt
        real(dp) :: x, sqrtbeta1, a, denominator, term2, nan_value
        integer :: n

        nan_value = ieee_value(0.0_dp, ieee_quiet_nan)
        test%statistic=nan_value
        test%pvalue=nan_value
        test%skew_z=nan_value
        test%kurtosis_z=nan_value
        test%status=1
        n=size(y)
        if (present(status)) status=test%status
        if (n<8) return
        test%status=2
        if (present(status)) status=test%status
        if (.not.all(ieee_is_finite(y))) return

        rn=real(n,dp)
        ! Divide by n before summing when this avoids overflow in the mean.
        if (maxval(abs(y))>huge(1.0_dp)/rn) then
            location=sum(y/rn)
        else
            location=sum(y)/rn
        end if
        centered=y-location
        if (.not.all(ieee_is_finite(centered))) then
            test%status=4
            if (present(status)) status=test%status
            return
        end if
        scale=maxval(abs(centered))
        if (scale<=tiny(1.0_dp) .or. .not.ieee_is_finite(scale)) then
            test%status=4
            if (present(status)) status=test%status
            return
        end if
        ! Match NumPy/SciPy central moments for ordinary magnitudes, retaining
        ! exact third-moment cancellations (important to the SciPy skew-z tie).
        ! Use scaled moments for extreme magnitudes to avoid overflow/underflow.
        if (scale>1.0e-70_dp .and. scale<1.0e70_dp) then
            m2=sum(centered**2)/rn
            m3=sum(centered**3)/rn
            m4=sum(centered**4)/rn
        else
            centered=centered/scale
            m2=sum(centered**2)/rn
            m3=sum(centered**3)/rn
            m4=sum(centered**4)/rn
        end if
        if (m2<=0.0_dp) then
            test%status=4
            if (present(status)) status=test%status
            return
        end if
        skewness=m3/(m2*sqrt(m2))
        kurtosis=m4/(m2*m2)

        ! D'Agostino (1971), SciPy skewtest transformation.
        scaled_skew=skewness*sqrt(((rn+1.0_dp)*(rn+3.0_dp))/(6.0_dp*(rn-2.0_dp)))
        beta2=3.0_dp*(rn**2+27.0_dp*rn-70.0_dp)*(rn+1.0_dp)*(rn+3.0_dp) / &
              ((rn-2.0_dp)*(rn+5.0_dp)*(rn+7.0_dp)*(rn+9.0_dp))
        w2=sqrt(2.0_dp*(beta2-1.0_dp))-1.0_dp
        delta=1.0_dp/sqrt(0.5_dp*log(w2))
        alpha=sqrt(2.0_dp/(w2-1.0_dp))
        ! Preserve SciPy's y==0 convention (it uses 1.0, not 0.0).
        if (scaled_skew==0.0_dp) scaled_skew=1.0_dp
        test%skew_z=delta*log(scaled_skew/alpha+sqrt((scaled_skew/alpha)**2+1.0_dp))

        ! Anscombe--Glynn (1983), SciPy kurtosistest transformation.
        expect_kurt=3.0_dp*(rn-1.0_dp)/(rn+1.0_dp)
        variance_kurt=24.0_dp*rn*(rn-2.0_dp)*(rn-3.0_dp) / &
                     ((rn+1.0_dp)**2*(rn+3.0_dp)*(rn+5.0_dp))
        x=(kurtosis-expect_kurt)/sqrt(variance_kurt)
        sqrtbeta1=6.0_dp*(rn*rn-5.0_dp*rn+2.0_dp)/((rn+7.0_dp)*(rn+9.0_dp)) * &
                  sqrt(6.0_dp*(rn+3.0_dp)*(rn+5.0_dp)/(rn*(rn-2.0_dp)*(rn-3.0_dp)))
        a=6.0_dp+8.0_dp/sqrtbeta1*(2.0_dp/sqrtbeta1+sqrt(1.0_dp+4.0_dp/sqrtbeta1**2))
        denominator=1.0_dp+x*sqrt(2.0_dp/(a-4.0_dp))
        if (denominator==0.0_dp) then
            test%status=4
            if (present(status)) status=test%status
            return
        end if
        term2=sign(((1.0_dp-2.0_dp/a)/abs(denominator))**(1.0_dp/3.0_dp),denominator)
        test%kurtosis_z=(1.0_dp-2.0_dp/(9.0_dp*a)-term2)/sqrt(2.0_dp/(9.0_dp*a))
        test%statistic=test%skew_z**2+test%kurtosis_z**2
        test%pvalue=exp(-0.5_dp*test%statistic)  ! chi-square with exactly 2 df
        if (.not.all(ieee_is_finite([test%statistic,test%pvalue,test%skew_z,test%kurtosis_z]))) then
            test%status=4
        else
            test%status=0
        end if
        if (present(status)) status=test%status
    end function omni_normtest_vector

    function omni_normtest_matrix(y, axis, status) result(tests)
        !! Apply the omnibus normality test to each 2-D row or column.
        real(dp), intent(in) :: y(:,:)              !! Matrix (observations, variables)
        integer, optional, intent(in) :: axis      !! 1=columns (default); 2=rows
        integer, optional, intent(out) :: status   !! 0 iff every returned slice succeeds
        type(omni_normtest_results), allocatable :: tests(:) !! One result per slice
        integer :: direction, i, local_status, overall_status

        direction=1
        if (present(axis)) direction=axis
        if (present(status)) status=3
        if (direction/=1 .and. direction/=2) then
            allocate(tests(0))
            return
        end if
        overall_status=0
        if (direction==1) then
            allocate(tests(size(y,2)))
            if (size(tests)==0) overall_status=1
            do i=1,size(y,2)
                tests(i)=omni_normtest_vector(y(:,i),local_status)
                if (overall_status==0 .and. local_status/=0) overall_status=local_status
            end do
        else
            allocate(tests(size(y,1)))
            if (size(tests)==0) overall_status=1
            do i=1,size(y,1)
                tests(i)=omni_normtest_vector(y(i,:),local_status)
                if (overall_status==0 .and. local_status/=0) overall_status=local_status
            end do
        end if
        if (present(status)) status=overall_status
    end function omni_normtest_matrix

end module statsmodels_stattools
