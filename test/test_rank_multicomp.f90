! SPDX-License-Identifier: MIT
program test_rank_multicomp
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels, only : kruskal_wallis, kruskal_wallis_results, rank_multicomp_results, &
        rank_multiple_comparisons, dunn_test, conover_test, nemenyi_test, rank_multi_success, &
        rank_multi_invalid, rank_multi_degenerate, rank_multi_budget
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: methods(3)=[character(len=12)::'dunn','conover','nemenyi']
    type(kruskal_wallis_results) :: kw
    type(rank_multicomp_results) :: fit,other
    real(dp), allocatable :: x(:),ranks(:),means(:),diff(:),se(:),z(:),p(:),pa(:),big(:)
    integer, allocatable :: group(:),ids(:),counts(:),pi(:),pj(:),reject(:),biggroup(:)
    real(dp) :: fields(6),alpha,maxerr,maxrel,minp,nan
    integer :: u,ncase,c,n,g,m,np,j,k,h,kind,checks,comparisons,ntiny,i
    character(len=32) :: adj
    character(len=512) :: path
    path='test/fixtures/rank_multicomp_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase
    checks=0;comparisons=0;ntiny=0;maxerr=0.0_dp;maxrel=0.0_dp;minp=1.0_dp
    do c=1,ncase
        read(u,*) n,g,m
        np=g*(g-1)/2
        allocate(x(n),group(n),ids(g),counts(g),ranks(n),means(g),pi(np),pj(np), &
            diff(np),se(np),z(np),p(np),pa(np),reject(np))
        read(u,*) x
        read(u,*) group
        read(u,*) ids
        read(u,*) counts
        read(u,*) ranks
        read(u,*) means
        read(u,*) fields
        read(u,*) pi,pj
        read(u,*) diff
        alpha=fields(6)
        kw=kruskal_wallis(x,group)
        if (kw%status/=rank_multi_success) then
            print *,c,trim(kw%message)
            error stop 'Kruskal-Wallis failure'
        end if
        if (kw%df/=g-1.or.kw%nobs/=n.or.kw%ngroups/=g) error stop 'omnibus sizes'
        if (any(kw%groups/=ids).or.any(kw%counts/=counts)) error stop 'group mapping'
        checks=checks+3+2*g
        call check(kw%ranks,ranks)
        call check(kw%mean_ranks,means)
        call check([kw%statistic,kw%tie_correction,kw%rank_variance,kw%within_ss],fields([1,3,4,5]))
        call check_prob([kw%pvalue],fields(2:2))
        do j=1,m
            read(u,*) kind,adj
            read(u,*) se
            read(u,*) z
            read(u,*) p
            read(u,*) pa
            read(u,*) reject
            fit=rank_multiple_comparisons(x,group,methods(kind),trim(adj),alpha)
            if (fit%status/=rank_multi_success) then
                print *,c,j,kind,trim(adj),trim(fit%message)
                error stop 'pair comparison failure'
            end if
            if (any(fit%pair_i/=pi).or.any(fit%pair_j/=pj)) error stop 'pair order'
            checks=checks+2*np
            call check(fit%differences,diff)
            call check(fit%standard_errors,se)
            call check(fit%statistics,z)
            call check_prob(fit%pvalues_raw,p)
            call check_prob(fit%pvalues,pa)
            if (any(fit%reject.neqv.(reject/=0))) error stop 'reference decisions'
            checks=checks+np
            if (fit%labels%status/=0) error stop 'labels not made'
            do h=1,np
                i=pi(h); k=pj(h)
                if (fit%rejected(i,k).neqv.fit%reject(h)) error stop 'decision graph'
                if (fit%rejected(k,i).neqv.fit%reject(h)) error stop 'graph symmetry'
                if (any(fit%labels%membership(i,:).and.fit%labels%membership(k,:)).eqv.fit%reject(h)) &
                    error stop 'label graph invariant'
            end do
            checks=checks+3*np
            comparisons=comparisons+1
        end do
        other=dunn_test(x(n:1:-1),group(n:1:-1))
        fit=dunn_test(x,group)
        call check_prob(fit%pvalues,other%pvalues)
        other=conover_test(x,group)
        if (kw%within_ss==0.0_dp.or.n==g) then
            if (other%status/=rank_multi_degenerate) error stop 'degenerate Conover'
        else
            if (other%status/=rank_multi_success) error stop 'Conover default'
        end if
        other=nemenyi_test(x,group,make_labels=.false.)
        if (other%status/=rank_multi_success.or.allocated(other%labels%membership)) error stop 'optional labels'
        if (any(other%pvalues+2.0e-15_dp<other%pvalues_raw)) error stop 'range tail lower bound'
        deallocate(x,group,ids,counts,ranks,means,pi,pj,diff,se,z,p,pa,reject)
    end do
    close(u)
    nan=ieee_value(1.0_dp,ieee_quiet_nan)
    kw=kruskal_wallis([1.0_dp,2.0_dp],[1,1]);if (kw%status/=rank_multi_invalid) error stop 'single group'
    kw=kruskal_wallis([1.0_dp,1.0_dp],[1,2]);if (kw%status/=rank_multi_degenerate) error stop 'all ties'
    kw=kruskal_wallis([1.0_dp,nan],[1,2]);if (kw%status/=rank_multi_invalid) error stop 'NaN'
    kw=kruskal_wallis([1.0_dp,2.0_dp],[1]);if (kw%status/=rank_multi_invalid) error stop 'size mismatch'
    fit=rank_multiple_comparisons([1.0_dp,2.0_dp],[1,2],method='unknown')
    if (fit%status/=rank_multi_invalid) error stop 'unknown method'
    fit=dunn_test([1.0_dp,2.0_dp],[1,2],p_adjust='unknown')
    if (fit%status/=rank_multi_invalid) error stop 'unknown correction'
    fit=dunn_test([1.0_dp,2.0_dp],[1,2],alpha=nan)
    if (fit%status/=rank_multi_invalid) error stop 'invalid alpha'
    fit=rank_multiple_comparisons([1.0_dp,2.0_dp],[1,2],'nemenyi','holm')
    if (fit%status/=rank_multi_invalid) error stop 'double adjustment'
    fit=dunn_test([(real(i,dp),i=1,257)],[(i,i=1,257)])
    if (fit%status/=rank_multi_budget) error stop 'group limit'
    ! 200,000 observations; identical rank distributions in every group.
    n=200000
    allocate(big(n),biggroup(n))
    do i=1,n
        big(i)=real((i-1)/4,dp)
        biggroup(i)=mod(i-1,4)-20
    end do
    fit=dunn_test(big,biggroup)
    if (fit%status/=rank_multi_success) error stop 'large case'
    call check(fit%pvalues,[(1.0_dp,i=1,6)])
    call check([fit%omnibus%statistic,fit%omnibus%pvalue],[0.0_dp,1.0_dp])
    print *, 'PASS: omnibus cases=',ncase,' pairwise method/adjustment cases=',comparisons,' checks=',checks
    print *, 'Maximum scaled discrepancy=',maxerr,' maximum relative probability discrepancy=',maxrel
    print *, 'Smallest positive reference probability=',minp,' checks below 1e-30=',ntiny
contains
    subroutine check(a,b)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp) :: e
        if (size(a)/=size(b).or..not.all(ieee_is_finite(a))) error stop 'bad reference shape/value'
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        if (e>2.0e-10_dp) then
            print *,c,j,kind,trim(adj),e
            error stop 'numeric discrepancy'
        end if
        maxerr=max(maxerr,e)
        checks=checks+size(b)
    end subroutine
    subroutine check_prob(a,b)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp) :: e
        integer :: l
        call check(a,b)
        if (any(a<0.0_dp).or.any(a>1.0_dp)) error stop 'probability bounds'
        do l=1,size(b)
            if (b(l)>tiny(1.0_dp)) then
                minp=min(minp,b(l))
                if (b(l)<1.0e-30_dp) ntiny=ntiny+1
                e=abs(a(l)-b(l))/b(l)
                if (e>2.0e-8_dp) then
                    print *, 'probability discrepancy',c,j,kind,trim(adj),l,a(l),b(l),e
                    error stop 'relative probability discrepancy'
                end if
                maxrel=max(maxrel,e)
            end if
        end do
    end subroutine
end program
