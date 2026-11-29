! SPDX-License-Identifier: MIT
! Rank-based multiple comparisons extending statsmodels.sandbox.stats.multicomp.
module statsmodels_rank_multicomp
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_normal, only : normal_sf, normal_logsf
    use scifort_student_t, only : t_sf
    use scifort_math, only : log1p_safe, expm1_safe
    use statsmodels_multitest, only : multipletests, multitest_results
    use statsmodels_subset_multicomp, only : compact_group_labels, compact_group_results
    implicit none
    private
    integer, parameter :: dp=real64, max_pair_groups=256
    integer, parameter, public :: rank_multi_success=0, rank_multi_invalid=1, &
        rank_multi_degenerate=2, rank_multi_budget=3
    public :: kruskal_wallis, kruskal_wallis_results, rank_multiple_comparisons, rank_multicomp_results
    public :: dunn_test, conover_test, nemenyi_test

    type :: kruskal_wallis_results
        integer :: status=rank_multi_invalid
        character(len=160) :: message='Not evaluated'
        integer :: nobs=0, ngroups=0, df=0
        real(dp) :: statistic=0.0_dp, pvalue=1.0_dp, tie_correction=0.0_dp
        real(dp) :: rank_variance=0.0_dp, within_ss=0.0_dp
        integer, allocatable :: groups(:), counts(:)
        real(dp), allocatable :: ranks(:), mean_ranks(:)
    end type

    type :: rank_multicomp_results
        integer :: status=rank_multi_invalid
        character(len=160) :: message='Not evaluated'
        character(len=32) :: method='', p_adjust=''
        real(dp) :: alpha=0.05_dp, residual_df=0.0_dp
        type(kruskal_wallis_results) :: omnibus
        ! Pair indices index omnibus%groups, not the original integer group codes.
        integer, allocatable :: pair_i(:), pair_j(:)
        real(dp), allocatable :: differences(:), standard_errors(:), statistics(:)
        real(dp), allocatable :: pvalues_raw(:), pvalues(:)
        logical, allocatable :: reject(:), rejected(:,:)
        type(compact_group_results) :: labels
    end type
contains
    function kruskal_wallis(data,groups) result(out)
        real(dp), intent(in) :: data(:)
        integer, intent(in) :: groups(:)
        type(kruskal_wallis_results) :: out
        integer, allocatable :: order(:), work(:), membership(:)
        real(dp), allocatable :: totals(:)
        real(dp) :: nreal, center, rank, total_ss, between_ss, delta
        integer :: n,g,i,j,k,h
        n=size(data)
        if (n<2.or.size(groups)/=n) then
            out%message='At least two observations and matching group identifiers are required'
            return
        end if
        if (.not.all(ieee_is_finite(data))) then
            out%message='Observations must be finite'
            return
        end if
        out%nobs=n
        allocate(order(n),work(n),membership(n))
        order=[(i,i=1,n)]
        call merge_indices(real(groups,dp),order,work,1,n)
        g=1
        do i=2,n
            if (groups(order(i))/=groups(order(i-1))) g=g+1
        end do
        out%ngroups=g
        out%df=g-1
        if (g<2) then
            out%message='At least two distinct groups are required'
            return
        end if
        allocate(out%groups(g),out%counts(g),out%mean_ranks(g),totals(g),out%ranks(n))
        out%counts=0
        totals=0.0_dp
        h=1
        out%groups(h)=groups(order(1))
        do i=1,n
            j=order(i)
            if (groups(j)/=out%groups(h)) then
                h=h+1
                out%groups(h)=groups(j)
            end if
            membership(j)=h
            out%counts(h)=out%counts(h)+1
        end do
        order=[(i,i=1,n)]
        call merge_indices(data,order,work,1,n)
        nreal=real(n,dp)
        center=0.5_dp*(nreal+1.0_dp)
        ! Work with centered ranks, and accumulate their actual sum of squares.
        ! This avoids subtracting an almost equal tie correction from one.
        total_ss=0.0_dp
        i=1
        do while(i<=n)
            j=i
            do while(j<n)
                if (data(order(j+1))/=data(order(i))) exit
                j=j+1
            end do
            rank=0.5_dp*(real(i,dp)+real(j,dp))
            delta=rank-center
            total_ss=total_ss+real(j-i+1,dp)*delta**2
            do k=i,j
                h=membership(order(k))
                out%ranks(order(k))=rank
                totals(h)=totals(h)+delta
            end do
            i=j+1
        end do
        out%mean_ranks=totals/real(out%counts,dp)+center
        if (total_ss==0.0_dp) then
            out%status=rank_multi_degenerate
            out%message='All observations are tied; rank inference is undefined'
            return
        end if
        out%rank_variance=total_ss/(nreal-1.0_dp)
        out%tie_correction=min(1.0_dp,out%rank_variance/(nreal*(nreal+1.0_dp)/12.0_dp))
        between_ss=sum(totals**2/real(out%counts,dp))
        ! Centered ranks within each group give the Conover residual variance directly.
        out%within_ss=0.0_dp
        do i=1,n
            h=membership(i)
            delta=(out%ranks(i)-center)-totals(h)/real(out%counts(h),dp)
            out%within_ss=out%within_ss+delta**2
        end do
        out%statistic=max(0.0_dp,min(nreal-1.0_dp,(nreal-1.0_dp)*between_ss/total_ss))
        out%pvalue=gammaincc(0.5_dp*real(out%df,dp),0.5_dp*out%statistic)
        out%status=rank_multi_success
        out%message='Success'
    end function

    function rank_multiple_comparisons(data,groups,method,p_adjust,alpha,make_labels) result(out)
        real(dp), intent(in) :: data(:)
        integer, intent(in) :: groups(:)
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: p_adjust
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: make_labels
        type(rank_multicomp_results) :: out
        type(multitest_results) :: adjusted
        character(len=:), allocatable :: meth,adj
        real(dp) :: variance, t, se, n1,n2
        integer :: n,g,np,i,j,h
        logical :: labels
        meth='dunn'
        if (present(method)) meth=lowercase(trim(adjustl(method)))
        if (meth/='dunn'.and.meth/='conover'.and.meth/='nemenyi') then
            out%message='method must be dunn, conover or nemenyi'
            return
        end if
        adj='holm'
        if (meth=='nemenyi') adj='none'
        if (present(p_adjust)) adj=lowercase(trim(adjustl(p_adjust)))
        if (meth=='nemenyi'.and.adj/='none') then
            out%message='Nemenyi already adjusts all comparisons; p_adjust must be none'
            return
        end if
        out%method=meth
        out%p_adjust=adj
        if (meth=='nemenyi') out%p_adjust='studentized-range'
        if (present(alpha)) out%alpha=alpha
        if (.not.ieee_is_finite(out%alpha)) return
        if (out%alpha<=0.0_dp.or.out%alpha>=1.0_dp) then
            out%message='alpha must be in (0,1)'
            return
        end if
        labels=.true.
        if (present(make_labels)) labels=make_labels
        out%omnibus=kruskal_wallis(data,groups)
        if (out%omnibus%status/=rank_multi_success) then
            out%status=out%omnibus%status
            out%message=out%omnibus%message
            return
        end if
        n=out%omnibus%nobs
        g=out%omnibus%ngroups
        if (g>max_pair_groups) then
            out%status=rank_multi_budget
            out%message='All-pairs comparisons support up to 256 groups'
            return
        end if
        variance=out%omnibus%rank_variance
        if (meth=='conover') then
            if (n<=g.or.out%omnibus%within_ss<=0.0_dp) then
                out%status=rank_multi_degenerate
                out%message='Conover requires positive pooled within-group rank variance and residual df'
                return
            end if
            out%residual_df=real(n-g,dp)
            variance=out%omnibus%within_ss/out%residual_df
        end if
        np=g*(g-1)/2
        allocate(out%pair_i(np),out%pair_j(np),out%differences(np),out%standard_errors(np), &
            out%statistics(np),out%pvalues_raw(np),out%pvalues(np),out%reject(np),out%rejected(g,g))
        out%rejected=.false.
        h=0
        do i=1,g-1
            n1=real(out%omnibus%counts(i),dp)
            do j=i+1,g
                h=h+1
                n2=real(out%omnibus%counts(j),dp)
                out%pair_i(h)=i
                out%pair_j(h)=j
                out%differences(h)=out%omnibus%mean_ranks(j)-out%omnibus%mean_ranks(i)
                se=sqrt(variance*(1.0_dp/n1+1.0_dp/n2))
                t=out%differences(h)/se
                out%standard_errors(h)=se
                out%statistics(h)=t
                if (meth=='conover') then
                    out%pvalues_raw(h)=min(1.0_dp,2.0_dp*t_sf(abs(t),out%residual_df))
                else
                    out%pvalues_raw(h)=min(1.0_dp,2.0_dp*normal_sf(abs(t)))
                end if
                if (meth=='nemenyi') then
                    out%pvalues(h)=range_sf_normal(sqrt(2.0_dp)*abs(t),g)
                end if
            end do
        end do
        if (meth=='nemenyi') then
            out%reject=out%pvalues<=out%alpha
        else if (adj=='none') then
            out%pvalues=out%pvalues_raw
            out%reject=out%pvalues<=out%alpha
        else
            adjusted=multipletests(out%pvalues_raw,alpha=out%alpha,method=adj)
            if (adjusted%status/=0) then
                out%message=adjusted%message
                return
            end if
            out%pvalues=adjusted%pvalues_corrected
            out%reject=adjusted%reject
        end if
        do h=1,np
            i=out%pair_i(h)
            j=out%pair_j(h)
            out%rejected(i,j)=out%reject(h)
            out%rejected(j,i)=out%reject(h)
        end do
        if (labels) then
            out%labels=compact_group_labels(out%rejected)
            if (out%labels%status/=0) then
                out%message=out%labels%message
                return
            end if
        end if
        out%status=rank_multi_success
        out%message='Success'
    end function

    function dunn_test(data,groups,p_adjust,alpha,make_labels) result(out)
        real(dp), intent(in) :: data(:)
        integer, intent(in) :: groups(:)
        character(len=*), intent(in), optional :: p_adjust
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: make_labels
        type(rank_multicomp_results) :: out
        out=rank_multiple_comparisons(data,groups,'dunn',p_adjust,alpha,make_labels)
    end function

    function conover_test(data,groups,p_adjust,alpha,make_labels) result(out)
        real(dp), intent(in) :: data(:)
        integer, intent(in) :: groups(:)
        character(len=*), intent(in), optional :: p_adjust
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: make_labels
        type(rank_multicomp_results) :: out
        out=rank_multiple_comparisons(data,groups,'conover',p_adjust,alpha,make_labels)
    end function

    function nemenyi_test(data,groups,alpha,make_labels) result(out)
        real(dp), intent(in) :: data(:)
        integer, intent(in) :: groups(:)
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: make_labels
        type(rank_multicomp_results) :: out
        out=rank_multiple_comparisons(data,groups,'nemenyi',alpha=alpha,make_labels=make_labels)
    end function

    pure real(dp) function range_sf_normal(q,k) result(p)
        ! Direct positive-tail integration over the minimum of k iid normals.
        ! P(range>q)=k integral phi(x) sf(x)^(k-1) *
        !             [1-(1-sf(x+q)/sf(x))^(k-1)] dx.
        ! Composite 20-node Gaussian quadrature, with a shifted integration
        ! region and log scaling for far tails. The omitted normal mass is
        ! negligible at the chosen limits for 2<=k<=256.
        real(dp), intent(in) :: q
        integer, intent(in) :: k
        real(dp), parameter :: nodes(10)=[ &
            7.652652113349733831e-02_dp,2.277858511416450682e-01_dp, &
            3.737060887154195488e-01_dp,5.108670019508271265e-01_dp, &
            6.360536807265150250e-01_dp,7.463319064601507957e-01_dp, &
            8.391169718222187823e-01_dp,9.122344282513259461e-01_dp, &
            9.639719272779138093e-01_dp,9.931285991850949957e-01_dp]
        real(dp), parameter :: weights(10)=[ &
            1.527533871307262814e-01_dp,1.491729864726042409e-01_dp, &
            1.420961093183824020e-01_dp,1.316886384491768869e-01_dp, &
            1.181945319615186063e-01_dp,1.019301198172407052e-01_dp, &
            8.327674157670471311e-02_dp,6.267204833410879028e-02_dp, &
            4.060142980038644600e-02_dp,1.761400713915089317e-02_dp]
        real(dp), parameter :: log_sqrt_2pi=0.91893853320467274178032973640562_dp
        real(dp) :: lo,hi,half,mid,s,scale,nn,lower,upper
        integer :: nseg,j,i
        if (q==0.0_dp) then
            p=1.0_dp
            return
        end if
        if (k==2) then
            p=min(1.0_dp,2.0_dp*normal_sf(q/sqrt(2.0_dp)))
            return
        end if
        if (q>60.0_dp) then
            p=0.0_dp
            return
        end if
        lower=-0.5_dp*q-12.0_dp
        upper=12.0_dp
        nseg=ceiling((upper-lower)/2.0_dp)
        half=(upper-lower)/(2.0_dp*real(nseg,dp))
        scale=-0.25_dp*q*q
        nn=real(k-1,dp)
        s=0.0_dp
        do j=1,nseg
            lo=lower+2.0_dp*half*real(j-1,dp)
            hi=lo+2.0_dp*half
            mid=0.5_dp*(lo+hi)
            do i=1,size(nodes)
                s=s+weights(i)*(integrand(mid-half*nodes(i))+integrand(mid+half*nodes(i)))
            end do
        end do
        if (s>0.0_dp) then
            p=min(1.0_dp,exp(scale+log(real(k,dp)*half*s)))
        else
            p=0.0_dp
        end if
    contains
        pure real(dp) function integrand(x) result(v)
            real(dp), intent(in) :: x
            real(dp) :: a,b,r,log_factor
            a=normal_logsf(x)
            b=min(0.0_dp,normal_logsf(x+q)-a)
            ! If the ratio is very small, use the leading term directly in
            ! log space; the relative error is at most about k*exp(b)/2.
            if (b<log(1.0e-16_dp/nn)) then
                log_factor=log(nn)+b
            else
                r=exp(b)
                if (r>=1.0_dp) then
                    log_factor=0.0_dp
                else
                    log_factor=log(-expm1_safe(nn*log1p_safe(-r)))
                end if
            end if
            v=exp(-0.5_dp*x*x-log_sqrt_2pi+nn*a+log_factor-scale)
        end function
    end function

    pure recursive subroutine merge_indices(x,ind,work,lo,hi)
        real(dp), intent(in) :: x(:)
        integer, intent(inout) :: ind(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: i,j,k,mid
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call merge_indices(x,ind,work,lo,mid)
        call merge_indices(x,ind,work,mid+1,hi)
        i=lo
        j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=ind(j)
                j=j+1
            else if (j>hi) then
                work(k)=ind(i)
                i=i+1
            else if (x(ind(i))<=x(ind(j))) then
                work(k)=ind(i)
                i=i+1
            else
                work(k)=ind(j)
                j=j+1
            end if
        end do
        ind(lo:hi)=work(lo:hi)
    end subroutine

    pure function lowercase(s) result(t)
        character(len=*), intent(in) :: s
        character(len=len(s)) :: t
        integer :: i,k
        t=s
        do i=1,len(t)
            k=iachar(t(i:i))
            if (k>=iachar('A').and.k<=iachar('Z')) t(i:i)=achar(k+32)
        end do
    end function
end module statsmodels_rank_multicomp
