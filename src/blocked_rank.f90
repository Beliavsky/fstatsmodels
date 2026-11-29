! SPDX-License-Identifier: MIT
! Independent blocked-design rank tests: Friedman, Iman-Davenport, Quade,
! Skillings-Mack, and paired post-hoc tests.
module statsmodels_blocked_rank
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, &
        ieee_quiet_nan, ieee_positive_inf
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_incomplete_beta, only : betainc, betaincc
    use scifort_normal, only : normal_sf
    use scifort_student_t, only : t_sf
    use scifort_linalg, only : cholesky_lower, solve_lower
    use statsmodels_multitest, only : multitest_results, multipletests
    implicit none
    private
    integer, parameter :: dp=real64, max_treatments=512, max_pair_treatments=256
    integer, parameter, public :: blocked_rank_success=0, blocked_rank_invalid=1, &
        blocked_rank_degenerate=2, blocked_rank_budget=3, blocked_rank_numerical=4
    public :: friedman_test, iman_davenport, kendall_w, quade_test, skillings_mack
    public :: blocked_rank_results, blocked_rank_posthoc, blocked_posthoc_results

    type :: blocked_rank_results
        integer :: status=blocked_rank_invalid
        character(len=160) :: message='Not evaluated'
        character(len=24) :: method=''
        integer :: nblocks=0, ntreatments=0, nblocks_used=0, ncomponents=0, df=0
        real(dp) :: statistic=0.0_dp, pvalue=1.0_dp, f_statistic=0.0_dp, f_pvalue=1.0_dp
        real(dp) :: df1=0.0_dp, df2=0.0_dp, concordance=0.0_dp, tie_correction=0.0_dp
        real(dp) :: total_ss=0.0_dp, within_ss=0.0_dp
        logical :: tie_adjusted=.true.
        real(dp), allocatable :: score_sums(:), mean_ranks(:), score_cov(:,:)
        integer, allocatable :: counts(:), components(:)
    end type blocked_rank_results

    type :: blocked_posthoc_results
        integer :: status=blocked_rank_invalid
        character(len=160) :: message='Not evaluated'
        character(len=24) :: method='', p_adjust=''
        real(dp) :: alpha=0.05_dp
        integer, allocatable :: pair_i(:), pair_j(:), n_pairs(:), n_positive(:), n_negative(:), n_ties(:)
        real(dp), allocatable :: statistics(:), pvalues_raw(:), pvalues(:)
        logical, allocatable :: testable(:), reject(:)
    end type blocked_posthoc_results
contains
    recursive subroutine merge_order(x,order,work,lo,hi)
        real(dp), intent(in) :: x(:)
        integer, intent(inout) :: order(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call merge_order(x,order,work,lo,mid)
        call merge_order(x,order,work,mid+1,hi)
        i=lo
        j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=order(j)
                j=j+1
            else if (j>hi) then
                work(k)=order(i)
                i=i+1
            else if (x(order(i))<=x(order(j))) then
                work(k)=order(i)
                i=i+1
            else
                work(k)=order(j)
                j=j+1
            end if
        end do
        order(lo:hi)=work(lo:hi)
    end subroutine merge_order

    subroutine midranks(x,r,order,work)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: r(:)
        integer, intent(inout) :: order(:)
        integer, intent(inout) :: work(:)
        integer :: n,i,j
        n=size(x)
        order(:n)=[(i,i=1,n)]
        call merge_order(x,order,work,1,n)
        i=1
        do while(i<=n)
            j=i
            do while(j<n)
                if (x(order(j+1))/=x(order(i))) exit
                j=j+1
            end do
            r(order(i:j))=0.5_dp*(real(i,dp)+real(j,dp))
            i=j+1
        end do
    end subroutine midranks

    ! F tail via the complementary beta representation; no 1-CDF subtraction.
    real(dp) function f_tail(f,df1,df2) result(p)
        real(dp), intent(in) :: f
        real(dp), intent(in) :: df1
        real(dp), intent(in) :: df2
        real(dp) :: ratio
        if (.not.ieee_is_finite(f)) then
            p=0.0_dp
        else if (f<=0.0_dp) then
            p=1.0_dp
        else
            ratio=(df1/df2)*f
            if (ratio<1.0_dp) then
                p=betaincc(0.5_dp*df1,0.5_dp*df2,ratio/(1.0_dp+ratio))
            else
                p=betainc(0.5_dp*df2,0.5_dp*df1,1.0_dp/(1.0_dp+ratio))
            end if
        end if
    end function f_tail

    function complete_test(data,quade) result(out)
        real(dp), intent(in) :: data(:,:)
        logical, intent(in) :: quade
        type(blocked_rank_results) :: out
        real(dp), allocatable :: scores(:,:),r(:),ranges(:),range_rank(:),mean_score(:)
        integer, allocatable :: order(:),work(:)
        integer :: n,k,i
        real(dp) :: nr,kr,center,between,lo,hi,rank_ss
        logical :: scale_ranges
        n=size(data,1)
        k=size(data,2)
        out%nblocks=n
        out%ntreatments=k
        out%method='friedman'
        if (quade) out%method='quade'
        out%message='At least two blocks and two treatments are required'
        if (n<2.or.k<2) return
        out%message='Complete-block tests require finite observations in every cell'
        if (.not.all(ieee_is_finite(data))) return
        allocate(scores(n,k),r(k),order(max(n,k)),work(max(n,k)),out%counts(k), &
            out%score_sums(k),out%mean_ranks(k),mean_score(k))
        out%counts=n
        out%nblocks_used=n
        out%ncomponents=1
        out%df=k-1
        nr=real(n,dp)
        kr=real(k,dp)
        out%df1=kr-1.0_dp
        out%df2=(nr-1.0_dp)*(kr-1.0_dp)
        center=0.5_dp*(kr+1.0_dp)
        do i=1,n
            call midranks(data(i,:),r,order,work)
            scores(i,:)=r-center
        end do
        out%mean_ranks=sum(scores,dim=1)/nr+center
        rank_ss=sum(scores**2)
        out%tie_correction=rank_ss/(nr*kr*(kr*kr-1.0_dp)/12.0_dp)
        if (quade) then
            allocate(ranges(n),range_rank(n))
            ! Only rescale ranges when subtraction could overflow. A common
            ! power-of-two scale preserves the ordering of finite ranges.
            lo=minval(data)
            hi=maxval(data)
            scale_ranges=.false.
            if (lo<0.0_dp.and.hi>0.0_dp) scale_ranges=hi>huge(1.0_dp)+lo
            do i=1,n
                lo=minval(data(i,:))
                hi=maxval(data(i,:))
                if (scale_ranges) then
                    ranges(i)=0.5_dp*hi-0.5_dp*lo
                else
                    ranges(i)=hi-lo
                end if
            end do
            call midranks(ranges,range_rank,order,work)
            do i=1,n
                scores(i,:)=scores(i,:)*range_rank(i)
            end do
        end if
        out%score_sums=sum(scores,dim=1)
        mean_score=out%score_sums/nr
        between=nr*sum(mean_score**2)
        out%total_ss=sum(scores**2)
        ! Compute residual SS directly instead of subtracting two large sums.
        out%within_ss=0.0_dp
        do i=1,n
            out%within_ss=out%within_ss+sum((scores(i,:)-mean_score)**2)
        end do
        if (out%total_ss<=0.0_dp) then
            out%status=blocked_rank_degenerate
            out%message='All within-block ranks are tied'
            return
        end if
        if (out%within_ss==0.0_dp) then
            out%f_statistic=ieee_value(0.0_dp,ieee_positive_inf)
        else
            out%f_statistic=(nr-1.0_dp)*between/out%within_ss
        end if
        out%f_pvalue=f_tail(out%f_statistic,out%df1,out%df2)
        if (quade) then
            out%statistic=out%f_statistic
            out%pvalue=out%f_pvalue
        else
            out%concordance=min(1.0_dp,max(0.0_dp,between/out%total_ss))
            out%statistic=nr*(kr-1.0_dp)*out%concordance
            out%pvalue=gammaincc(0.5_dp*out%df1,0.5_dp*out%statistic)
        end if
        out%status=blocked_rank_success
        out%message='OK'
    end function complete_test

    function friedman_test(data) result(out)
        real(dp), intent(in) :: data(:,:)
        type(blocked_rank_results) :: out
        out=complete_test(data,.false.)
    end function friedman_test

    function iman_davenport(data) result(out)
        real(dp), intent(in) :: data(:,:)
        type(blocked_rank_results) :: out
        out=complete_test(data,.false.)
        out%method='iman-davenport'
        out%statistic=out%f_statistic
        out%pvalue=out%f_pvalue
    end function iman_davenport

    function kendall_w(data) result(w)
        real(dp), intent(in) :: data(:,:)
        real(dp) :: w
        type(blocked_rank_results) :: fit
        fit=friedman_test(data)
        w=ieee_value(0.0_dp,ieee_quiet_nan)
        if (fit%status==blocked_rank_success) w=fit%concordance
    end function kendall_w

    function quade_test(data) result(out)
        real(dp), intent(in) :: data(:,:)
        type(blocked_rank_results) :: out
        out=complete_test(data,.true.)
    end function quade_test

    integer function root(parent,i) result(r)
        integer, intent(in) :: parent(:)
        integer, intent(in) :: i
        r=i
        do while(parent(r)/=r)
            r=parent(r)
        end do
    end function root

    function skillings_mack(data,tie_adjust) result(out)
        real(dp), intent(in) :: data(:,:) !! Rows=blocks, columns=treatments; NaN=missing.
        logical, intent(in), optional :: tie_adjust !! Default: exact conditional permutation covariance.
        type(blocked_rank_results) :: out
        real(dp), allocatable :: values(:),r(:),a(:,:),l(:,:),rhs(:),z(:),diag_scale(:)
        integer, allocatable :: idx(:),order(:),work(:),parent(:),keep(:),component_id(:)
        integer :: n,k,i,j,h,m,c,ri,rj,d,status
        real(dp) :: mr,scale,ss,diag,off
        logical :: adjust
        n=size(data,1)
        k=size(data,2)
        out%method='skillings-mack'
        out%nblocks=n
        out%ntreatments=k
        adjust=.true.
        if (present(tie_adjust)) adjust=tie_adjust
        out%tie_adjusted=adjust
        out%message='At least two blocks and two treatments are required'
        if (n<2.or.k<2) return
        if (k>max_treatments) then
            out%status=blocked_rank_budget
            out%message='Skillings-Mack supports at most 512 treatments'
            return
        end if
        out%message='Only finite observations or NaN missing values are permitted'
        if (any(.not.ieee_is_finite(data).and..not.ieee_is_nan(data))) return
        allocate(values(k),r(k),idx(k),order(k),work(k),parent(k),component_id(k), &
            out%counts(k),out%components(k),out%score_sums(k),out%score_cov(k,k))
        parent=[(j,j=1,k)]
        out%counts=0
        out%score_sums=0.0_dp
        out%score_cov=0.0_dp
        do i=1,n
            m=0
            do j=1,k
                if (ieee_is_nan(data(i,j))) cycle
                m=m+1
                values(m)=data(i,j)
                idx(m)=j
                out%counts(j)=out%counts(j)+1
            end do
            if (m<2) cycle
            mr=real(m,dp)
            call midranks(values(:m),r(:m),order,work)
            scale=sqrt(12.0_dp/(mr+1.0_dp))
            r(:m)=r(:m)-0.5_dp*(mr+1.0_dp)
            ss=sum(r(:m)**2)
            if (adjust) then
                ! Actual covariance under permutation of the observed ranks.
                diag=12.0_dp*ss/(mr*(mr+1.0_dp))
            else
                ! Conventional untied Skillings-Mack covariance.
                diag=mr-1.0_dp
            end if
            if (diag<=0.0_dp) cycle
            off=-diag/(mr-1.0_dp)
            out%nblocks_used=out%nblocks_used+1
            ri=root(parent,idx(1))
            do j=1,m
                h=idx(j)
                out%score_sums(h)=out%score_sums(h)+scale*r(j)
                out%score_cov(h,h)=out%score_cov(h,h)+diag
                rj=root(parent,h)
                if (rj/=ri) parent(rj)=ri
                do c=1,j-1
                    d=idx(c)
                    out%score_cov(h,d)=out%score_cov(h,d)+off
                    out%score_cov(d,h)=out%score_cov(d,h)+off
                end do
            end do
        end do
        ! The covariance is a graph Laplacian. Drop one reference treatment
        ! in each connected component (including completely isolated ones).
        ! Its grounded principal submatrix is strictly positive definite.
        component_id=0
        out%ncomponents=0
        do j=1,k
            ri=root(parent,j)
            if (component_id(ri)==0) then
                out%ncomponents=out%ncomponents+1
                component_id(ri)=out%ncomponents
            end if
            out%components(j)=component_id(ri)
        end do
        d=k-out%ncomponents
        out%df=d
        out%df1=real(d,dp)
        if (d==0) then
            out%status=blocked_rank_degenerate
            out%message='No informative treatment comparisons'
            return
        end if
        keep=pack([(j,j=1,k)],[(parent(j)/=j,j=1,k)])
        allocate(a(d,d),l(d,d),rhs(d),z(d),diag_scale(d))
        a=out%score_cov(keep,keep)
        do j=1,d
            diag_scale(j)=sqrt(a(j,j))
        end do
        do j=1,d
            a(:,j)=a(:,j)/diag_scale/diag_scale(j)
        end do
        rhs=out%score_sums(keep)/diag_scale
        call cholesky_lower(a,l,status)
        if (status==0) call solve_lower(l,rhs,z,status)
        if (status/=0) then
            out%status=blocked_rank_numerical
            out%message='Grounded covariance factorization failed'
            return
        end if
        out%statistic=sum(z*z)
        out%pvalue=gammaincc(0.5_dp*out%df1,0.5_dp*out%statistic)
        out%status=blocked_rank_success
        out%message='OK'
        if (out%ncomponents>1) out%message='OK; disconnected treatments, within-component inference only'
    end function skillings_mack

    function blocked_rank_posthoc(data,method,p_adjust,alpha) result(out)
        real(dp), intent(in) :: data(:,:)
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: p_adjust
        real(dp), intent(in), optional :: alpha
        type(blocked_posthoc_results) :: out
        type(blocked_rank_results) :: fit
        type(multitest_results) :: adjusted
        character(len=:), allocatable :: meth,adj
        integer :: n,k,i,j,b,h,np,pos,neg,ties,nn,kk
        real(dp) :: nr,kr,se,delta
        n=size(data,1)
        k=size(data,2)
        meth='sign'
        adj='holm'
        if (present(method)) meth=trim(adjustl(method))
        if (present(p_adjust)) adj=trim(adjustl(p_adjust))
        if (present(alpha)) out%alpha=alpha
        out%method=meth
        out%p_adjust=adj
        out%message='Invalid significance level or matrix dimensions'
        if (.not.ieee_is_finite(out%alpha)) return
        if (out%alpha<=0.0_dp.or.out%alpha>=1.0_dp.or.n<2.or.k<2) return
        if (k>max_pair_treatments) then
            out%status=blocked_rank_budget
            out%message='Pairwise tests support at most 256 treatments'
            return
        end if
        out%message='Only finite observations or NaN missing values are permitted'
        if (any(.not.ieee_is_finite(data).and..not.ieee_is_nan(data))) return
        nr=real(n,dp)
        kr=real(k,dp)
        se=0.0_dp
        select case(meth)
        case('sign')
        case('friedman','quade')
            fit=complete_test(data,meth=='quade')
            if (fit%status/=blocked_rank_success) then
                out%status=fit%status
                out%message=fit%message
                return
            end if
            if (meth=='friedman') then
                se=sqrt(2.0_dp*fit%total_ss/(kr-1.0_dp))/nr
            else
                se=sqrt(2.0_dp*fit%within_ss/(fit%df2*nr))
            end if
        case default
            out%message='method must be sign, friedman or quade'
            return
        end select
        np=k*(k-1)/2
        allocate(out%pair_i(np),out%pair_j(np),out%n_pairs(np),out%n_positive(np),out%n_negative(np), &
            out%n_ties(np),out%statistics(np),out%pvalues_raw(np),out%pvalues(np),out%testable(np),out%reject(np))
        h=0
        out%testable=.true.
        out%statistics=0.0_dp
        out%pvalues_raw=1.0_dp
        do i=1,k-1
            do j=i+1,k
                h=h+1
                out%pair_i(h)=i
                out%pair_j(h)=j
                pos=0
                neg=0
                ties=0
                do b=1,n
                    if (ieee_is_nan(data(b,i)).or.ieee_is_nan(data(b,j))) cycle
                    if (data(b,j)>data(b,i)) then
                        pos=pos+1
                    else if (data(b,j)<data(b,i)) then
                        neg=neg+1
                    else
                        ties=ties+1
                    end if
                end do
                nn=pos+neg
                out%n_pairs(h)=nn+ties
                out%n_positive(h)=pos
                out%n_negative(h)=neg
                out%n_ties(h)=ties
                if (meth=='sign') then
                    out%statistics(h)=0.5_dp*real(pos-neg,dp)
                    out%testable(h)=nn>0
                    if (nn>0) then
                        kk=min(pos,neg)
                        ! Exact conditional binomial tail, excluding zero differences.
                        out%pvalues_raw(h)=min(1.0_dp,2.0_dp*betainc(real(nn-kk,dp),real(kk,dp)+1.0_dp,0.5_dp))
                    end if
                else
                    delta=(fit%score_sums(j)-fit%score_sums(i))/nr
                    if (se>0.0_dp) then
                        out%statistics(h)=delta/se
                        if (meth=='friedman') then
                            out%pvalues_raw(h)=2.0_dp*normal_sf(abs(out%statistics(h)))
                        else
                            out%pvalues_raw(h)=2.0_dp*t_sf(abs(out%statistics(h)),fit%df2)
                        end if
                    else if (delta/=0.0_dp) then
                        out%statistics(h)=sign(ieee_value(0.0_dp,ieee_positive_inf),delta)
                        out%pvalues_raw(h)=0.0_dp
                    else
                        ! Zero residual variance and equal scores: t is undefined.
                        out%testable(h)=.false.
                    end if
                end if
            end do
        end do
        if (adj=='none') then
            out%pvalues=out%pvalues_raw
        else
            adjusted=multipletests(out%pvalues_raw,alpha=out%alpha,method=adj)
            if (adjusted%status/=0) then
                out%message=adjusted%message
                return
            end if
            out%pvalues=adjusted%pvalues_corrected
        end if
        out%reject=out%testable.and.out%pvalues<=out%alpha
        out%status=blocked_rank_success
        out%message='OK'
        if (.not.any(out%testable)) then
            out%status=blocked_rank_degenerate
            out%message='No testable treatment pairs'
        else if (.not.all(out%testable)) then
            out%message='OK; untestable pairs retained with p=1'
        end if
    end function blocked_rank_posthoc
end module statsmodels_blocked_rank
