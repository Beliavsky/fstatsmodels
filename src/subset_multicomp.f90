! SPDX-License-Identifier: MIT
! Independent implementation of statsmodels.sandbox.stats.multicomp subset algorithms.
module statsmodels_subset_multicomp
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_multicomp, only : studentized_range_ppf
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter :: max_intervals=1024, max_groups=20, max_label_groups=256
    integer, parameter :: default_budget=1000000, max_membership=20000000
    integer, parameter, public :: subset_success=0, subset_invalid=1, subset_budget=2
    public :: homogeneous_subsets, stepdown, range_stepdown, subset_comparison_results
    public :: set_partition, set_remove_subs, subset_partition_results
    public :: compact_group_labels, compact_group_results

    type :: subset_comparison_results
        integer :: status=subset_invalid
        character(len=160) :: message='Not calculated'
        integer :: tested_subsets=0
        integer :: conflicting_subsets=0
        integer, allocatable :: order(:)
        logical, allocatable :: rejected(:,:), tested_pair(:,:), accepted(:,:)
        real(dp), allocatable :: critical(:)
    end type

    type :: subset_partition_results
        integer :: status=subset_invalid
        character(len=160) :: message='Not calculated'
        integer, allocatable :: selected(:), missing(:), group(:)
    end type

    type :: compact_group_results
        integer :: status=subset_invalid
        character(len=160) :: message='Not calculated'
        logical, allocatable :: membership(:,:)
        character(len=:), allocatable :: labels(:)
    end type

    interface homogeneous_subsets
        module procedure homogeneous_scalar, homogeneous_matrix
    end interface
    interface stepdown
        module procedure stepdown_scalar, stepdown_vector
    end interface

contains

    function homogeneous_scalar(vals,dcrit,max_subsets) result(out)
        real(dp), intent(in) :: vals(:)
        real(dp), intent(in) :: dcrit
        integer, intent(in), optional :: max_subsets
        type(subset_comparison_results) :: out
        real(dp), allocatable :: crit(:,:)
        integer :: n
        n=size(vals)
        if (n<1.or.n>max_intervals) then
            out%message='Interval traversal requires 1 to 1024 groups'
            if (n>max_intervals) out%status=subset_budget
            return
        end if
        if (.not.ieee_is_finite(dcrit).or.dcrit<0.0_dp) return
        allocate(crit(n,n),source=dcrit)
        out=homogeneous_matrix(vals,crit,max_subsets)
    end function

    function homogeneous_matrix(vals,dcrit,max_subsets) result(out)
        real(dp), intent(in) :: vals(:)
        real(dp), intent(in) :: dcrit(:,:)
        integer, intent(in), optional :: max_subsets
        type(subset_comparison_results) :: out
        real(dp), allocatable :: dist(:,:), crit(:,:)
        integer, allocatable :: order(:)
        integer :: n,i,j,a,b
        n=size(vals)
        if (n<1.or.any(shape(dcrit)/=[n,n])) then
            out%message='Invalid values or critical matrix dimensions'
            return
        end if
        if (n>max_intervals) then
            out%status=subset_budget
            out%message='Interval group limit exceeded'
            return
        end if
        if (.not.all(ieee_is_finite(vals))) return
        allocate(dist(n,n),crit(n,n),source=0.0_dp)
        do j=2,n
            do i=1,j-1
                if (.not.ieee_is_finite(dcrit(i,j))) return
                if (dcrit(i,j)<0.0_dp) return
                dist(i,j)=abs(vals(i)-vals(j))
                dist(j,i)=dist(i,j)
                crit(i,j)=dcrit(i,j)
                crit(j,i)=crit(i,j)
            end do
        end do
        if (.not.all(ieee_is_finite(dist))) then
            out%message='Pairwise difference overflow'
            return
        end if
        order=sorted_indices(vals)
        out=interval_traverse(dist,order,crit,max_subsets=max_subsets)
    end function

    function stepdown_scalar(distance,critical,max_subsets) result(out)
        real(dp), intent(in) :: distance(:,:)
        real(dp), intent(in) :: critical
        integer, intent(in), optional :: max_subsets
        type(subset_comparison_results) :: out
        real(dp), allocatable :: crit(:)
        if (size(distance,1)>max_groups) then
            out%status=subset_budget
            out%message='All-subsets traversal limited to 20 groups'
            return
        end if
        allocate(crit(size(distance,1)),source=critical)
        out=stepdown_vector(distance,crit,max_subsets)
    end function

    function stepdown_vector(distance,critical,max_subsets) result(out)
        real(dp), intent(in) :: distance(:,:)
        real(dp), intent(in) :: critical(:)
        integer, intent(in), optional :: max_subsets
        type(subset_comparison_results) :: out
        integer, allocatable :: state(:), members(:)
        integer :: n,budget,full,mask,i,j,a,b,m,s,naccepted,child
        logical :: reject
        n=size(distance,1)
        if (n<1.or.size(distance,2)/=n.or.size(critical)/=n) return
        if (n>max_groups) then
            out%status=subset_budget
            out%message='All-subsets traversal limited to 20 groups'
            return
        end if
        if (.not.all(ieee_is_finite(distance)).or..not.all(ieee_is_finite(critical))) return
        if (any(distance<0.0_dp).or.any(critical<0.0_dp)) return
        if (any(distance/=transpose(distance))) then
            out%message='Distance matrix must be symmetric'
            return
        end if
        if (any([(distance(i,i)/=0.0_dp,i=1,n)])) return
        budget=default_budget
        if (present(max_subsets)) budget=max_subsets
        if (budget<1) return
        call initialize(out,n)
        out%order=[(i,i=1,n)]
        out%critical=critical
        full=2**n-1
        ! 0 unseen, 1 reachable, 2 rejected subset, 3 accepted terminal subset.
        allocate(state(1:full),source=0)
        allocate(members(n))
        state(full)=1
        naccepted=0
        ! A child mask is strictly smaller than its parent: every mask is tested once.
        do mask=full,1,-1
            if (state(mask)/=1) cycle
            if (out%tested_subsets>=budget) then
                call fail_budget(out,'Subset evaluation budget exceeded')
                return
            end if
            out%tested_subsets=out%tested_subsets+1
            m=0
            do i=1,n
                if (.not.btest(mask,i-1)) cycle
                m=m+1
                members(m)=i
            end do
            reject=.false.
            do b=2,m
                j=members(b)
                do a=1,b-1
                    i=members(a)
                    if (distance(i,j)>critical(m)) then
                        reject=.true.
                        exit
                    end if
                end do
                if (reject) exit
            end do
            if (m==2) then
                i=members(1); j=members(2)
                out%tested_pair(i,j)=.true.
                out%tested_pair(j,i)=.true.
                out%rejected(i,j)=reject
                out%rejected(j,i)=reject
            end if
            if (reject) then
                state(mask)=2
                if (m>2) then
                    do a=1,m
                        child=ibclr(mask,members(a)-1)
                        if (state(child)==0) state(child)=1
                    end do
                end if
            else
                state(mask)=3
                naccepted=naccepted+1
            end if
        end do
        if (int(n,int64)*naccepted>max_membership) then
            call fail_budget(out,'Accepted subset output exceeds storage budget')
            return
        end if
        allocate(out%accepted(n,naccepted),source=.false.)
        s=0
        do mask=full,1,-1
            if (state(mask)/=3) cycle
            s=s+1
            do i=1,n
                out%accepted(i,s)=btest(mask,i-1)
            end do
        end do
        call finish(out)
    end function

    function range_stepdown(means,nobs,mse,alpha,df,method,max_subsets) result(out)
        real(dp), intent(in) :: means(:)
        integer, intent(in) :: nobs(:)
        real(dp), intent(in) :: mse
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: df
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: max_subsets
        type(subset_comparison_results) :: out
        real(dp), allocatable :: crit(:),dist(:,:)
        real(dp) :: a,d,se
        integer :: n,i,j,k
        logical :: snk,balanced
        n=size(means)
        if (n<2.or.size(nobs)/=n) return
        if (n>max_intervals) then
            out%status=subset_budget
            out%message='Group limit exceeded'
            return
        end if
        if (.not.all(ieee_is_finite(means)).or..not.ieee_is_finite(mse)) return
        if (any(nobs<1).or.mse<=0.0_dp) return
        a=0.05_dp
        if (present(alpha)) a=alpha
        d=sum(real(nobs,dp))-real(n,dp)
        if (present(df)) d=df
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(d)) return
        if (a<=0.0_dp.or.a>=1.0_dp.or.d<1.0_dp) return
        if (1.0_dp-a==1.0_dp.or.1.0_dp-a==0.0_dp) return
        snk=.false.
        if (present(method)) then
            select case(trim(method))
            case('tukey')
            case('snk','newman-keuls')
                snk=.true.
            case default
                return
            end select
        end if
        balanced=all(nobs==nobs(1))
        if (snk.and..not.balanced) then
            out%message='Newman-Keuls requires equal group sizes'
            return
        end if
        if (.not.balanced.and.n>max_groups) then
            out%status=subset_budget
            out%message='Unbalanced all-subsets traversal limited to 20 groups'
            return
        end if
        allocate(crit(n),source=0.0_dp)
        crit(n)=studentized_range_ppf(1.0_dp-a,n,d)
        if (crit(n)<=0.0_dp.or..not.ieee_is_finite(crit(n))) return
        crit(2:n)=crit(n)
        if (snk) then
            do k=2,n-1
                crit(k)=studentized_range_ppf(1.0_dp-a,k,d)
                if (crit(k)<=0.0_dp.or..not.ieee_is_finite(crit(k))) return
            end do
        end if
        allocate(dist(n,n),source=0.0_dp)
        do j=2,n
            do i=1,j-1
                se=sqrt(mse)*sqrt(0.5_dp*(1.0_dp/real(nobs(i),dp)+1.0_dp/real(nobs(j),dp)))
                if (se<=0.0_dp) return
                dist(i,j)=abs(means(i)-means(j))/se
                dist(j,i)=dist(i,j)
            end do
        end do
        if (.not.all(ieee_is_finite(dist))) return
        if (balanced) then
            out=interval_traverse(dist,sorted_indices(means),size_crit=crit,max_subsets=max_subsets)
        else
            out=stepdown_vector(dist,crit,max_subsets)
        end if
        if (out%status==subset_success) out%critical=crit
    end function

    function interval_traverse(dist,order,pair_crit,size_crit,max_subsets) result(out)
        real(dp), intent(in) :: dist(:,:)
        integer, intent(in) :: order(:)
        real(dp), intent(in), optional :: pair_crit(:,:)
        real(dp), intent(in), optional :: size_crit(:)
        integer, intent(in), optional :: max_subsets
        type(subset_comparison_results) :: out
        integer, allocatable :: state(:,:)
        integer :: n,budget,m,i,j,a,b,s,naccepted
        real(dp) :: c
        logical :: reject
        n=size(order)
        budget=default_budget
        if (present(max_subsets)) budget=max_subsets
        if (budget<1) return
        call initialize(out,n)
        out%order=order
        allocate(state(n,n),source=0)
        state(1,n)=1
        naccepted=0
        ! Each interval is reachable only through its two immediate larger intervals.
        do m=n,1,-1
            do i=1,n-m+1
                j=i+m-1
                if (state(i,j)/=1) cycle
                if (out%tested_subsets>=budget) then
                    call fail_budget(out,'Interval evaluation budget exceeded')
                    return
                end if
                out%tested_subsets=out%tested_subsets+1
                a=order(i); b=order(j)
                reject=.false.
                if (m>1) then
                    if (present(pair_crit)) then
                        c=pair_crit(a,b)
                    else
                        c=size_crit(m)
                    end if
                    reject=dist(a,b)>c
                    out%tested_pair(a,b)=.true.
                    out%tested_pair(b,a)=.true.
                    out%rejected(a,b)=reject
                    out%rejected(b,a)=reject
                end if
                if (reject) then
                    state(i,j)=2
                    state(i,j-1)=1
                    state(i+1,j)=1
                else
                    state(i,j)=3
                    naccepted=naccepted+1
                end if
            end do
        end do
        if (int(n,int64)*naccepted>max_membership) then
            call fail_budget(out,'Accepted interval output exceeds storage budget')
            return
        end if
        allocate(out%accepted(n,naccepted),source=.false.)
        s=0
        do m=n,1,-1
            do i=1,n-m+1
                j=i+m-1
                if (state(i,j)/=3) cycle
                s=s+1
                out%accepted(order(i:j),s)=.true.
            end do
        end do
        call finish(out)
    end function

    subroutine initialize(out,n)
        type(subset_comparison_results), intent(inout) :: out
        integer, intent(in) :: n
        allocate(out%rejected(n,n),out%tested_pair(n,n),source=.false.)
    end subroutine

    subroutine fail_budget(out,message)
        type(subset_comparison_results), intent(inout) :: out
        character(len=*), intent(in) :: message
        out%status=subset_budget
        out%message=message
        if (allocated(out%rejected)) deallocate(out%rejected)
        if (allocated(out%tested_pair)) deallocate(out%tested_pair)
        if (allocated(out%accepted)) deallocate(out%accepted)
    end subroutine

    subroutine finish(out)
        type(subset_comparison_results), intent(inout) :: out
        integer :: i,j,s,a,b,n
        integer, allocatable :: members(:), indices(:)
        logical :: conflict
        ! Variable thresholds can make terminal accepted subsets conflict with
        ! rejections reached along a different path; expose this explicitly.
        out%conflicting_subsets=0
        n=size(out%accepted,1)
        indices=[(i,i=1,n)]
        if (any(out%rejected)) then
            do s=1,size(out%accepted,2)
                members=pack(indices,out%accepted(:,s))
                conflict=.false.
                do b=2,size(members)
                    j=members(b)
                    do a=1,b-1
                        i=members(a)
                        if (out%rejected(i,j)) then
                            conflict=.true.
                            exit
                        end if
                    end do
                    if (conflict) exit
                end do
                if (conflict) out%conflicting_subsets=out%conflicting_subsets+1
            end do
        end if
        out%status=subset_success
        out%message='Success'
    end subroutine

    function sorted_indices(vals) result(order)
        real(dp), intent(in) :: vals(:)
        integer :: order(size(vals))
        integer :: i,j,key
        order=[(i,i=1,size(vals))]
        do i=2,size(vals)
            key=order(i); j=i-1
            do while(j>=1)
                if (vals(order(j))<=vals(key)) exit
                order(j+1)=order(j); j=j-1
            end do
            order(j+1)=key
        end do
    end function

    function set_partition(sets) result(out)
        ! Greedy largest-first disjoint selection. Ties use input column order.
        logical, intent(in) :: sets(:,:)
        type(subset_partition_results) :: out
        integer, allocatable :: counts(:),selected(:)
        integer :: n,m,k,j,s,i
        n=size(sets,1); m=size(sets,2)
        if (n<1) return
        if (int(n,int64)*m>max_membership) then
            out%status=subset_budget
            out%message='Subset matrix exceeds storage budget'
            return
        end if
        allocate(out%group(n),source=0)
        allocate(selected(n))
        counts=count(sets,dim=1)
        s=0
        do k=n,1,-1
            do j=1,m
                if (counts(j)/=k) cycle
                if (any(sets(:,j).and.out%group/=0)) cycle
                s=s+1
                selected(s)=j
                where(sets(:,j)) out%group=s
            end do
            if (all(out%group/=0)) exit
        end do
        out%selected=selected(:s)
        out%missing=pack([(i,i=1,n)],out%group==0)
        out%status=subset_success
        out%message='Success'
    end function

    function set_remove_subs(sets) result(maximal)
        ! Drop empty, duplicate and strictly contained sets. Largest first.
        logical, intent(in) :: sets(:,:)
        logical, allocatable :: maximal(:,:)
        integer, allocatable :: counts(:),selected(:)
        integer :: n,m,k,j,i,s
        logical :: contained
        n=size(sets,1); m=size(sets,2)
        counts=count(sets,dim=1)
        allocate(selected(m))
        s=0
        do k=n,1,-1
            do j=1,m
                if (counts(j)/=k) cycle
                contained=.false.
                do i=1,s
                    if (.not.any(sets(:,j).and..not.sets(:,selected(i)))) then
                        contained=.true.
                        exit
                    end if
                end do
                if (contained) cycle
                s=s+1
                selected(s)=j
            end do
        end do
        maximal=sets(:,selected(:s))
    end function

    function compact_group_labels(rejected) result(out)
        ! Deterministic greedy edge-clique cover of the nonrejection graph.
        ! Every nonrejected pair shares a token, and no rejected pair does.
        logical, intent(in) :: rejected(:,:)
        type(compact_group_results) :: out
        logical, allocatable :: covered(:,:),groups(:,:),clique(:),candidate(:)
        integer, allocatable :: lengths(:)
        integer :: n,i,j,k,g,a,b,width,pos
        character(len=:), allocatable :: token
        n=size(rejected,1)
        if (n<1.or.size(rejected,2)/=n) return
        if (n>max_label_groups) then
            out%status=subset_budget
            out%message='Compact label limit is 256 groups'
            return
        end if
        if (any(rejected.neqv.transpose(rejected))) return
        if (any([(rejected(i,i),i=1,n)])) return
        allocate(covered(n,n),source=rejected)
        allocate(groups(n,n*(n-1)/2+n),source=.false.)
        allocate(clique(n),candidate(n))
        g=0
        do i=1,n
            do j=i+1,n
                if (covered(i,j)) cycle
                clique=.false.
                clique(i)=.true.; clique(j)=.true.
                candidate=.not.(rejected(:,i).or.rejected(:,j).or.clique)
                do k=1,n
                    if (.not.candidate(k)) cycle
                    clique(k)=.true.
                    candidate=candidate.and..not.rejected(:,k)
                end do
                g=g+1
                groups(:,g)=clique
                do b=1,n
                    if (.not.clique(b)) cycle
                    do a=1,n
                        if (clique(a)) covered(a,b)=.true.
                    end do
                end do
            end do
        end do
        do i=1,n
            if (covered(i,i)) cycle
            g=g+1
            groups(i,g)=.true.
        end do
        ! Greedy cover, not necessarily a minimum clique cover.
        out%membership=groups(:,:g)
        allocate(lengths(n),source=0)
        do j=1,g
            token=group_token(j)
            where(out%membership(:,j)) lengths=lengths+len(token)+1
        end do
        width=maxval(lengths)-1
        allocate(character(len=width)::out%labels(n))
        out%labels=''
        lengths=0
        do j=1,g
            token=group_token(j)
            do i=1,n
                if (.not.out%membership(i,j)) cycle
                pos=lengths(i)+1
                if (pos>1) then
                    out%labels(i)(pos:pos)=' '
                    pos=pos+1
                end if
                out%labels(i)(pos:pos+len(token)-1)=token
                lengths(i)=pos+len(token)-1
            end do
        end do
        out%status=subset_success
        out%message='Success'
    end function

    function group_token(index) result(token)
        integer, intent(in) :: index
        character(len=:), allocatable :: token
        integer :: k
        token=''
        k=index
        do while(k>0)
            k=k-1
            token=achar(iachar('a')+mod(k,26))//token
            k=k/26
        end do
    end function
end module statsmodels_subset_multicomp
