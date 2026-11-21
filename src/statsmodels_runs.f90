! SPDX-License-Identifier: MIT
! Independent Fortran implementations of statsmodels sandbox runs tests,
! median_test_ksample, and descriptivestats.sign_test.
! The runs-test continuity correction intentionally follows the statsmodels
! implementation, including its threshold branches for small samples.
module statsmodels_runs
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_gamma, only : gammaincc
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_two = 1.414213562373095048801688724209698_dp

    public :: runstest_1samp, runstest_2samp, median_test_ksample, sign_test
    public :: runs_test_results, median_test_results, sign_test_results

    type :: runs_test_results
        real(dp) :: statistic = 0.0_dp    !! Asymptotic standard normal z statistic
        real(dp) :: pvalue = 1.0_dp       !! Two-sided normal tail probability
        real(dp) :: expected_runs = 0.0_dp !! Expected number of runs under H0
        real(dp) :: variance_runs = 0.0_dp !! Variance of number of runs under H0
        real(dp) :: cutoff = 0.0_dp       !! Dichotomization threshold (one-sample only)
        integer :: n_runs = 0            !! Observed number of homogeneous runs
        integer :: n_positive = 0        !! Count of high/second-group observations
        integer :: n_negative = 0        !! Count of low/first-group observations
        integer :: nobs = 0              !! Total number of observations
        integer :: status = 1            !! 0=success; 1=invalid input; 2=degenerate
        logical :: ties = .false.        !! Cross-sample ties detected
        character(len=160) :: message = 'Not tested' !! Diagnostic text
    end type runs_test_results

    type :: median_test_results
        real(dp) :: statistic = 0.0_dp    !! Pearson chi-square statistic
        real(dp) :: pvalue = 1.0_dp       !! Right-tail chi-square probability
        real(dp) :: median = 0.0_dp       !! Pooled median of all observations
        real(dp), allocatable :: expected(:,:) !! Expected counts, shape (2, ngroups)
        integer, allocatable :: table(:,:) !! Observed counts, shape (2, ngroups)
        integer, allocatable :: group_labels(:) !! Ascending original integer labels
        integer :: df = 0                !! 2*k-2, matches statsmodels ddof=1
        integer :: nobs = 0              !! Total count
        integer :: status = 1            !! 0=success; 1=invalid; 2=degenerate
        logical :: small_expected = .false. !! Some expected cell count < 5
        character(len=160) :: message = 'Not tested' !! Diagnostic text
    end type median_test_results

    type :: sign_test_results
        real(dp) :: statistic = 0.0_dp    !! M = (npositive - nnegative) / 2
        real(dp) :: pvalue = 1.0_dp       !! Exact, two-sided binomial probability
        integer :: n_positive = 0        !! Strictly greater than hypothesized median
        integer :: n_negative = 0        !! Strictly less than hypothesized median
        integer :: n_ties = 0            !! Equal observations discarded
        integer :: status = 1            !! 0=success; 1=invalid; 2=all tied
        character(len=160) :: message = 'Not tested' !! Diagnostic text
    end type sign_test_results

    interface runstest_1samp
        module procedure runstest_1samp_text
        module procedure runstest_1samp_number
    end interface runstest_1samp

    interface runstest_2samp
        module procedure runstest_2samp_samples
        module procedure runstest_2samp_groups
    end interface runstest_2samp

contains

    function runstest_1samp_text(x, cutoff, correction) result(out)
        !! Wald-Wolfowitz runs test after split at sample mean or median.
        real(dp), intent(in) :: x(:)                  !! Ordered numeric observations
        character(len=*), intent(in), optional :: cutoff !! 'mean' (default) or 'median'
        logical, intent(in), optional :: correction   !! Apply n<50 continuity correction, default true
        type(runs_test_results) :: out                !! Test result and diagnostics
        character(len=:), allocatable :: method
        real(dp), allocatable :: tmp(:)
        real(dp) :: threshold
        integer :: n

        n=size(x)
        out%nobs=n
        out%message='At least two finite observations are required'
        if (n<2) return
        if (.not. all(ieee_is_finite(x))) return
        method='mean'
        if (present(cutoff)) method=trim(adjustl(cutoff))
        if (method=='mean') then
            threshold=sum(x/real(n,dp))
        else if (method=='median') then
            tmp=x
            call sort_real(tmp)
            if (mod(n,2)==0) then
                threshold=0.5_dp*tmp(n/2)+0.5_dp*tmp(n/2+1)
            else
                threshold=tmp((n+1)/2)
            end if
        else
            out%message='cutoff must be mean or median'
            return
        end if
        if (.not. ieee_is_finite(threshold)) then
            out%message='Non-finite sample mean or median'
            return
        end if
        out=runstest_1samp_core(x,threshold,correction)
    end function runstest_1samp_text

    function runstest_1samp_number(x, cutoff, correction) result(out)
        !! Overload using a numeric cutoff; ties at the cutoff count as high.
        real(dp), intent(in) :: x(:)                  !! Ordered numeric observations
        real(dp), intent(in) :: cutoff                !! User-defined finite threshold
        logical, intent(in), optional :: correction   !! Apply n<50 continuity correction
        type(runs_test_results) :: out                !! Test result and diagnostics

        out%message='cutoff must be finite'
        if (.not. ieee_is_finite(cutoff)) return
        out=runstest_1samp_core(x,cutoff,correction)
    end function runstest_1samp_number

    function runstest_1samp_core(x, threshold, correction) result(out)
        real(dp), intent(in) :: x(:)                !! Ordered observations
        real(dp), intent(in) :: threshold           !! Finite dichotomization threshold
        logical, intent(in), optional :: correction !! Apply small-sample correction
        type(runs_test_results) :: out              !! Test result
        integer, allocatable :: binary(:)
        integer :: n

        n=size(x)
        out%nobs=n
        out%cutoff=threshold
        out%message='At least two finite observations are required'
        if (n<2) return
        if (.not. all(ieee_is_finite(x))) return
        binary=merge(1,0,x>=threshold)
        out=compute_runs(binary,correction)
        out%cutoff=threshold
    end function runstest_1samp_core

    function runstest_2samp_samples(x, y, correction) result(out)
        !! Two-sample Wald-Wolfowitz test, accepting separate group samples.
        real(dp), intent(in) :: x(:)                !! First sample, nonempty
        real(dp), intent(in) :: y(:)                !! Second sample, nonempty
        logical, intent(in), optional :: correction !! Apply n<50 continuity correction
        type(runs_test_results) :: out              !! Test result and diagnostics
        real(dp), allocatable :: sample(:)
        integer, allocatable :: group(:)
        integer :: nx, ny

        nx=size(x)
        ny=size(y)
        out%message='Both samples must be nonempty and finite'
        out%nobs=nx+ny
        if (nx==0 .or. ny==0) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        sample=[x,y]
        group=[spread(0,1,nx),spread(1,1,ny)]
        out=runstest_2samp_core(sample,group,correction)
    end function runstest_2samp_samples

    function runstest_2samp_groups(x, groups, correction) result(out)
        !! Two-sample test from a single data vector and two integer group labels.
        real(dp), intent(in) :: x(:)                !! Stacked observations
        integer, intent(in) :: groups(:)            !! Exactly two distinct integer labels
        logical, intent(in), optional :: correction !! Apply n<50 continuity correction
        type(runs_test_results) :: out              !! Test result and diagnostics
        integer, allocatable :: binary(:)
        integer :: low, high

        out%message='values and groups must have equal length >= 2'
        out%nobs=size(x)
        if (size(x)<2 .or. size(x)/=size(groups)) return
        if (.not. all(ieee_is_finite(x))) then
            out%message='All observations must be finite'
            return
        end if
        low=minval(groups)
        high=maxval(groups)
        out%message='Exactly two distinct groups are required'
        if (low==high) return
        if (.not. all(groups==low .or. groups==high)) return
        binary=merge(0,1,groups==low)
        out=runstest_2samp_core(x,binary,correction)
    end function runstest_2samp_groups

    function runstest_2samp_core(x, binary, correction) result(out)
        real(dp), intent(in) :: x(:)                !! Pooled observations
        integer, intent(in) :: binary(:)            !! 0/1 sample membership
        logical, intent(in), optional :: correction !! Continuity correction flag
        type(runs_test_results) :: out              !! Test result
        type(runs_test_results) :: candidate
        real(dp), allocatable :: sorted(:)
        integer, allocatable :: ordered(:)
        integer :: n

        n=size(x)
        sorted=x
        ordered=binary
        call sort_observations(sorted,ordered,1) ! Match first statsmodels tie ordering
        out=compute_runs(ordered,correction)
        out%ties=.false.
        if (n>1) out%ties=any(sorted(2:n)==sorted(1:n-1))
        if (out%ties) then
            if (sorted(1)==sorted(n)) then
                out%status=2
                out%message='All pooled observations are identical'
                return
            end if
        end if
        if (.not. out%ties) return

        sorted=x
        ordered=binary
        call sort_observations(sorted,ordered,0) ! Reverse ordering within each tie
        candidate=compute_runs(ordered,correction)
        if (candidate%pvalue>out%pvalue) then
            out=candidate
        end if
        out%ties=.true.
    end function runstest_2samp_core

    function compute_runs(binary, correction) result(out)
        !! Normal approximation with statsmodels's continuity-correction branch.
        integer, intent(in) :: binary(:)            !! Ordered 0/1 indicator sequence
        logical, intent(in), optional :: correction !! True (default) for n<50
        type(runs_test_results) :: out              !! Standard normal test result
        integer :: n, n1, n0, nr
        real(dp) :: nreal, npn, rmean, rvar, delta, z
        logical :: adjust

        n=size(binary)
        out%nobs=n
        out%message='At least two observations are required'
        if (n<2) return
        n1=count(binary==1)
        n0=count(binary==0)
        out%n_positive=n1
        out%n_negative=n0
        out%message='Both categories must occur'
        if (n0==0 .or. n1==0 .or. n0+n1/=n) then
            out%status=2
            return
        end if
        nr=1+count(binary(2:n)/=binary(1:n-1))
        nreal=real(n,dp)
        npn=real(n0,dp)*real(n1,dp)
        rmean=1.0_dp+2.0_dp*npn/nreal
        rvar=2.0_dp*npn*(2.0_dp*npn-nreal)/(nreal*nreal*(nreal-1.0_dp))
        out%n_runs=nr
        out%expected_runs=rmean
        out%variance_runs=rvar
        out%message='Run-count variance must be positive'
        if (.not. ieee_is_finite(rvar) .or. rvar<=0.0_dp) then
            out%status=2
            return
        end if
        adjust=.true.
        if (present(correction)) adjust=correction
        delta=real(nr,dp)-rmean
        if (adjust .and. n<50) then
            if (delta>0.5_dp) then
                z=delta-0.5_dp
            else if (delta<0.5_dp) then
                z=delta+0.5_dp
            else
                z=0.0_dp
            end if
        else
            z=delta
        end if
        out%statistic=z/sqrt(rvar)
        out%pvalue=erfc(abs(out%statistic)/sqrt_two)
        out%status=0
        out%message='OK'
    end function compute_runs

    function median_test_ksample(x, groups) result(out)
        !! K-group Pearson chi-square median test with statsmodels ddof=1.
        !! The first table row is <= median; the second is > median.
        !! Note: df=2*k-2 follows statsmodels's flattened scipy.stats.chisquare,
        !! rather than the conventional (k-1) contingency-table degrees of freedom.
        real(dp), intent(in) :: x(:)         !! Pooled observations
        integer, intent(in) :: groups(:)     !! Integer group labels
        type(median_test_results) :: out     !! Counts, expected counts, statistic, p-value
        real(dp), allocatable :: sorted(:)
        integer, allocatable :: levels(:)
        integer :: n, k, i, j, nlow, nhigh
        real(dp) :: fraction_low, fraction_high, value

        n=size(x)
        out%nobs=n
        out%message='Values and groups must have the same nonzero length'
        if (n<2 .or. size(groups)/=n) return
        if (.not. all(ieee_is_finite(x))) then
            out%message='All observations must be finite'
            return
        end if
        sorted=x
        call sort_real(sorted)
        if (mod(n,2)==0) then
            out%median=0.5_dp*sorted(n/2)+0.5_dp*sorted(n/2+1)
        else
            out%median=sorted((n+1)/2)
        end if
        levels=groups
        call sort_integers(levels)
        k=1
        do i=2,n
            if (levels(i)/=levels(i-1)) k=k+1
        end do
        out%message='At least two distinct groups are required'
        if (k<2) return
        allocate(out%group_labels(k),out%table(2,k),out%expected(2,k))
        out%group_labels(1)=levels(1)
        j=1
        do i=2,n
            if (levels(i)/=levels(i-1)) then
                j=j+1
                out%group_labels(j)=levels(i)
            end if
        end do
        out%table=0
        do i=1,n
            do j=1,k
                if (groups(i)==out%group_labels(j)) then
                    if (x(i)>out%median) then
                        out%table(2,j)=out%table(2,j)+1
                    else
                        out%table(1,j)=out%table(1,j)+1
                    end if
                    exit
                end if
            end do
        end do
        nlow=sum(out%table(1,:))
        nhigh=n-nlow
        out%message='Need at least one observation above the pooled median'
        if (nlow==0 .or. nhigh==0) then
            out%status=2
            return
        end if
        fraction_low=real(nlow,dp)/real(n,dp)
        fraction_high=real(nhigh,dp)/real(n,dp)
        do j=1,k
            out%expected(1,j)=real(sum(out%table(:,j)),dp)*fraction_low
            out%expected(2,j)=real(sum(out%table(:,j)),dp)*fraction_high
        end do
        out%small_expected=any(out%expected<5.0_dp)
        out%statistic=0.0_dp
        do j=1,k
            do i=1,2
                value=real(out%table(i,j),dp)-out%expected(i,j)
                out%statistic=out%statistic+value*value/out%expected(i,j)
            end do
        end do
        out%df=2*k-2
        out%pvalue=gammaincc(0.5_dp*real(out%df,dp),0.5_dp*out%statistic)
        out%status=0
        out%message='OK'
    end function median_test_ksample

    function sign_test(samp, mu0) result(out)
        !! One-sample two-sided sign test with exact binomial tail probability.
        real(dp), intent(in) :: samp(:)        !! Sample observations
        real(dp), intent(in), optional :: mu0  !! Hypothesized median, default zero
        type(sign_test_results) :: out         !! M, exact p-value and counts
        real(dp) :: null_value, term, accum
        integer :: k, n, j

        null_value=0.0_dp
        if (present(mu0)) null_value=mu0
        out%message='All sample values and mu0 must be finite'
        if (size(samp)==0 .or. .not. ieee_is_finite(null_value)) return
        if (.not. all(ieee_is_finite(samp))) return
        out%n_positive=count(samp>null_value)
        out%n_negative=count(samp<null_value)
        out%n_ties=count(samp==null_value)
        out%statistic=0.5_dp*real(out%n_positive-out%n_negative,dp)
        n=out%n_positive+out%n_negative
        out%message='All observations equal mu0: no binomial trials'
        if (n==0) then
            out%status=2
            return
        end if
        k=min(out%n_positive,out%n_negative)
        term=exp(log_gamma(real(n+1,dp))-log_gamma(real(k+1,dp))- &
            log_gamma(real(n-k+1,dp))-real(n,dp)*log(2.0_dp))
        accum=term
        do j=k,1,-1
            term=term*real(j,dp)/real(n-j+1,dp)
            accum=accum+term
        end do
        out%pvalue=min(1.0_dp,2.0_dp*accum)
        out%status=0
        out%message='OK'
    end function sign_test

    subroutine sort_real(x)
        real(dp), intent(inout) :: x(:)      !! Values to sort ascending, in place
        real(dp), allocatable :: scratch(:)
        integer :: n

        n=size(x)
        if (n<2) return
        allocate(scratch(n))
        call mergesort_real(x,scratch,1,n)
    end subroutine sort_real

    recursive subroutine mergesort_real(x,work,lo,hi)
        real(dp), intent(inout) :: x(:)     !! Values to sort
        real(dp), intent(inout) :: work(:)  !! Scratch array
        integer, intent(in) :: lo          !! Inclusive lower bound
        integer, intent(in) :: hi          !! Inclusive upper bound
        integer :: mid, i, j, k

        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call mergesort_real(x,work,lo,mid)
        call mergesort_real(x,work,mid+1,hi)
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
    end subroutine mergesort_real

    subroutine sort_integers(x)
        integer, intent(inout) :: x(:)   !! Sorted ascending in place
        integer, allocatable :: work(:)
        integer :: n

        n=size(x)
        if (n<2) return
        allocate(work(n))
        call mergesort_int(x,work,1,n)
    end subroutine sort_integers

    recursive subroutine mergesort_int(x,work,lo,hi)
        integer, intent(inout) :: x(:)   !! Integer values to sort
        integer, intent(inout) :: work(:) !! Scratch storage
        integer, intent(in) :: lo       !! Inclusive lower bound
        integer, intent(in) :: hi       !! Inclusive upper bound
        integer :: mid, i, j, k

        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call mergesort_int(x,work,lo,mid)
        call mergesort_int(x,work,mid+1,hi)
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
    end subroutine mergesort_int

    subroutine sort_observations(values,groups,first_group)
        !! Sort numeric values ascending, breaking ties by one of the two groups.
        real(dp), intent(inout) :: values(:)  !! Observations, sorted in place
        integer, intent(inout) :: groups(:)   !! Aligned binary group indicators
        integer, intent(in) :: first_group   !! Group placed first among tied values
        real(dp), allocatable :: temp_values(:)
        integer, allocatable :: temp_groups(:)
        integer :: n

        n=size(values)
        if (n<2) return
        allocate(temp_values(n),temp_groups(n))
        call mergesort_obs(values,groups,temp_values,temp_groups,1,n,first_group)
    end subroutine sort_observations

    recursive subroutine mergesort_obs(values,groups,temp_values,temp_groups,lo,hi,first_group)
        real(dp), intent(inout) :: values(:)     !! Observations
        integer, intent(inout) :: groups(:)      !! Binary labels
        real(dp), intent(inout) :: temp_values(:) !! Workspace for values
        integer, intent(inout) :: temp_groups(:) !! Workspace for labels
        integer, intent(in) :: lo                !! Inclusive lower index
        integer, intent(in) :: hi                !! Inclusive upper index
        integer, intent(in) :: first_group       !! Label preceding other label on ties
        integer :: mid, i, j, k
        logical :: choose_left

        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call mergesort_obs(values,groups,temp_values,temp_groups,lo,mid,first_group)
        call mergesort_obs(values,groups,temp_values,temp_groups,mid+1,hi,first_group)
        i=lo
        j=mid+1
        do k=lo,hi
            if (i>mid) then
                choose_left=.false.
            else if (j>hi) then
                choose_left=.true.
            else if (values(i)<values(j)) then
                choose_left=.true.
            else if (values(i)>values(j)) then
                choose_left=.false.
            else if (groups(i)==groups(j)) then
                choose_left=.true.
            else
                choose_left=(groups(i)==first_group)
            end if
            if (choose_left) then
                temp_values(k)=values(i)
                temp_groups(k)=groups(i)
                i=i+1
            else
                temp_values(k)=values(j)
                temp_groups(k)=groups(j)
                j=j+1
            end if
        end do
        values(lo:hi)=temp_values(lo:hi)
        groups(lo:hi)=temp_groups(lo:hi)
    end subroutine mergesort_obs

end module statsmodels_runs
