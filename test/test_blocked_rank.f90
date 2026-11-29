! SPDX-License-Identifier: MIT
program test_blocked_rank
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite, ieee_is_nan
    use statsmodels, only : friedman_test, iman_davenport, kendall_w, quade_test, skillings_mack, &
        blocked_rank_results, blocked_rank_posthoc, blocked_posthoc_results, blocked_rank_success, &
        blocked_rank_invalid, blocked_rank_degenerate, blocked_rank_budget
    implicit none
    integer, parameter :: dp=real64
    type(blocked_rank_results) :: fr,qu,sm,other
    type(blocked_posthoc_results) :: post
    real(dp), allocatable :: data(:,:),v(:),big(:,:)
    real(dp) :: fields(12),refs(2),alpha,z,p,pa,nan,inf,maxerr,maxrel,minp
    integer, allocatable :: iv(:)
    integer :: n,k,c,ncase,u,i,j,h,mode,iscomplete,ints(3),pi,pj,np,pos,neg,ties,testable,reject,checks
    integer :: ncomplete,nsm,npost,npairs,method_count,large_n
    character(len=24) :: method,adj
    character(len=512) :: path
    path='test/fixtures/blocked_rank_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase
    checks=0; maxerr=0.0_dp; maxrel=0.0_dp; minp=1.0_dp
    ncomplete=0; nsm=0; npost=0; npairs=0
    do c=1,ncase
        read(u,*) n,k,iscomplete
        allocate(data(n,k),v(k),iv(k))
        do i=1,n
            read(u,*) data(i,:)
        end do
        if (iscomplete==1) then
            ncomplete=ncomplete+1
            fr=friedman_test(data)
            qu=quade_test(data)
            other=iman_davenport(data)
            call require(fr%status==blocked_rank_success,'Friedman status')
            call require(qu%status==blocked_rank_success,'Quade status')
            call require(other%status==blocked_rank_success,'Iman-Davenport status')
            read(u,*) fields
            call check(fr%statistic,fields(1),'Friedman statistic')
            call probability(fr%pvalue,fields(2),'Friedman p')
            call check(fr%f_statistic,fields(3),'Iman-Davenport F')
            call probability(fr%f_pvalue,fields(4),'Iman-Davenport p')
            call check(other%statistic,fields(3),'Iman-Davenport wrapper statistic')
            call probability(other%pvalue,fields(4),'Iman-Davenport wrapper p')
            call check(kendall_w(data),fields(5),'Kendall W wrapper')
            call check(fr%concordance,fields(5),'Kendall W')
            call check(fr%tie_correction,fields(6),'Friedman tie correction')
            call check(fr%total_ss,fields(7),'Friedman total SS')
            call check(fr%within_ss,fields(8),'Friedman within SS')
            call check(qu%statistic,fields(9),'Quade F')
            call probability(qu%pvalue,fields(10),'Quade p')
            call check(qu%total_ss,fields(11),'Quade total SS')
            call check(qu%within_ss,fields(12),'Quade within SS')
            call check(fr%df1,real(k-1,dp),'F numerator df')
            call check(fr%df2,real(n-1,dp)*real(k-1,dp),'F denominator df')
            read(u,*) v
            do i=1,k
                call check(fr%mean_ranks(i),v(i),'mean ranks')
                call check(qu%mean_ranks(i),v(i),'Quade mean ranks')
            end do
            read(u,*) v
            do i=1,k
                call check(fr%score_sums(i),v(i),'Friedman rank sum')
            end do
            read(u,*) v
            do i=1,k
                call check(qu%score_sums(i),v(i),'Quade score sum')
            end do
        end if
        do mode=1,2
            nsm=nsm+1
            sm=skillings_mack(data,tie_adjust=mode==1)
            read(u,*) ints
            call require(sm%nblocks_used==ints(1),'SM informative blocks')
            call require(sm%df==ints(2),'SM degrees of freedom')
            call require(sm%ncomponents==ints(3),'SM component count')
            if (ints(2)==0) then
                call require(sm%status==blocked_rank_degenerate,'SM degenerate status')
            else
                call require(sm%status==blocked_rank_success,'SM status')
            end if
            read(u,*) refs
            call check(sm%statistic,refs(1),'SM statistic')
            call probability(sm%pvalue,refs(2),'SM p')
            if (iscomplete==1.and.mode==1) call check(sm%statistic,fr%statistic,'SM/Friedman equivalence')
            read(u,*) v
            do i=1,k
                call check(sm%score_sums(i),v(i),'SM score sum')
            end do
            do i=1,k
                read(u,*) v
                do j=1,k
                    call check(sm%score_cov(i,j),v(j),'SM covariance')
                end do
            end do
            read(u,*) iv
            call require(all(sm%components==iv),'SM component identifiers')
            read(u,*) iv
            call require(all(sm%counts==iv),'SM observation counts')
            call require(maxval(abs(sum(sm%score_cov,dim=1)))<1.e-10_dp,'SM covariance row sums')
            other=skillings_mack(data(n:1:-1,:),tie_adjust=mode==1)
            call check(other%statistic,sm%statistic,'SM block permutation')
        end do
        method_count=1
        if (iscomplete==1) method_count=3
        do h=1,method_count
            read(u,*) method,adj,alpha
            post=blocked_rank_posthoc(data,method=trim(method),p_adjust=trim(adj),alpha=alpha)
            npost=npost+1
            np=k*(k-1)/2
            call require(allocated(post%pvalues),'posthoc results allocated')
            call require(size(post%pvalues)==np,'posthoc pair count')
            do i=1,np
                read(u,*) pi,pj,j,pos,neg,ties,testable,z,p,pa,reject
                call require(post%pair_i(i)==pi.and.post%pair_j(i)==pj,'pair indices')
                call require(post%n_pairs(i)==j,'paired observations')
                call require(post%n_positive(i)==pos.and.post%n_negative(i)==neg,'sign counts')
                call require(post%n_ties(i)==ties,'tie count')
                call require(post%testable(i).eqv.(testable==1),'testable')
                call require(post%reject(i).eqv.(reject==1),'reject')
                call check(post%statistics(i),z,'pair statistic')
                call probability(post%pvalues_raw(i),p,'raw p')
                call probability(post%pvalues(i),pa,'adjusted p')
                npairs=npairs+1
            end do
            if (any(post%testable)) then
                call require(post%status==blocked_rank_success,'posthoc success')
            else
                call require(post%status==blocked_rank_degenerate,'posthoc degenerate')
            end if
        end do
        deallocate(data,v,iv)
    end do
    close(u)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    allocate(data(5,4))
    data=3.0_dp
    fr=friedman_test(data)
    call require(fr%status==blocked_rank_degenerate,'all tied Friedman')
    qu=quade_test(data)
    call require(qu%status==blocked_rank_degenerate,'all tied Quade')
    call require(ieee_is_nan(kendall_w(data)),'all tied Kendall W')
    sm=skillings_mack(data)
    call require(sm%status==blocked_rank_degenerate,'all tied SM')
    data(1,1)=nan
    fr=friedman_test(data)
    call require(fr%status==blocked_rank_invalid,'Friedman missing')
    qu=quade_test(data)
    call require(qu%status==blocked_rank_invalid,'Quade missing')
    data(1,1)=inf
    sm=skillings_mack(data)
    call require(sm%status==blocked_rank_invalid,'SM infinity invalid')
    post=blocked_rank_posthoc(data)
    call require(post%status==blocked_rank_invalid,'posthoc infinity invalid')
    data(:,1)=-huge(1.0_dp)
    data(:,2)=huge(1.0_dp)
    data(:,3)=1.0_dp
    data(:,4)=2.0_dp
    post=blocked_rank_posthoc(data)
    call require(post%status==blocked_rank_success,'large pair differences')
    call probability(post%pvalues_raw(1),0.0625_dp,'exact sign test of extreme pair')
    qu=quade_test(data)
    call require(qu%status==blocked_rank_success,'large Quade ranges')
    call require(.not.ieee_is_finite(qu%statistic),'perfect Quade concordance')
    call probability(qu%pvalue,0.0_dp,'perfect Quade p')
    fr=friedman_test(data)
    call check(fr%concordance,1.0_dp,'perfect concordance')
    post=blocked_rank_posthoc(data,method='bad')
    call require(post%status==blocked_rank_invalid,'unknown posthoc method')
    post=blocked_rank_posthoc(data,p_adjust='bad')
    call require(post%status==blocked_rank_invalid,'unknown adjustment')
    post=blocked_rank_posthoc(data,alpha=0.0_dp)
    call require(post%status==blocked_rank_invalid,'invalid alpha')
    deallocate(data)
    allocate(data(2,513))
    data=1.0_dp
    sm=skillings_mack(data)
    call require(sm%status==blocked_rank_budget,'SM treatment budget')
    post=blocked_rank_posthoc(data)
    call require(post%status==blocked_rank_budget,'posthoc treatment budget')
    deallocate(data)
    large_n=50000
    allocate(big(large_n,4))
    do i=1,large_n
        big(i,:)=[real(i,dp),real(i,dp)+1.0_dp,real(i,dp)+2.0_dp,real(i,dp)+3.0_dp]
    end do
    fr=friedman_test(big)
    call require(fr%status==blocked_rank_success,'large Friedman')
    call check(fr%statistic,3.0_dp*large_n,'large Friedman statistic')
    sm=skillings_mack(big)
    call require(sm%status==blocked_rank_success,'large SM')
    call check(sm%statistic,fr%statistic,'large SM statistic')
    post=blocked_rank_posthoc(big)
    call require(all(post%pvalues==0.0_dp),'underflowing sign probabilities')
    post=blocked_rank_posthoc(big(:1000,:))
    call probability(post%pvalues_raw(1),2.0_dp**(-999),'tiny sign probability')
    print *, 'PASS: ',ncomplete,' complete-block cases; ',nsm,' Skillings-Mack cases; ',npost,' posthoc cases; ',npairs,' pairs'
    print *, 'Numerical/decision checks: ',checks,' max scaled error=',maxerr
    print *, 'Max relative probability error (positive probabilities)=',maxrel,' smallest positive p=',minp
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            print *, 'Case ',c,' failed: ',label
            error stop 1
        end if
    end subroutine require
    subroutine check(a,b,label)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (.not.ieee_is_finite(b)) then
            call require(.not.ieee_is_finite(a).and..not.ieee_is_nan(a),'infinite reference '//label)
            call require(sign(1.0_dp,a)==sign(1.0_dp,b),'infinity sign '//label)
            return
        end if
        err=abs(a-b)/max(1.0_dp,abs(b))
        maxerr=max(maxerr,err)
        if (.not.(err<2.e-10_dp)) print *, label, a,b,err
        call require(err<2.e-10_dp,label)
    end subroutine check
    subroutine probability(a,b,label)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        character(len=*), intent(in) :: label
        real(dp) :: err
        call check(a,b,label)
        if (b>=tiny(1.0_dp)) then
            err=abs(a-b)/b
            maxrel=max(maxrel,err)
            minp=min(minp,b)
            if (.not.(err<2.e-9_dp)) print *, label, a,b,err
            call require(err<2.e-9_dp,'relative '//label)
        end if
    end subroutine probability
end program test_blocked_rank
