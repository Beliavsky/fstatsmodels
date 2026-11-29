! SPDX-License-Identifier: MIT
program test_proportion_chisquare
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : proportions_chisquare, proportions_chisquare_allpairs, &
        proportions_chisquare_pairscontrol, proportion_chisquare_result, proportion_pairwise_result, &
        multitest_results, multipletests
    implicit none
    integer, parameter :: dp=real64
    type(proportion_chisquare_result) :: fit,other
    type(proportion_pairwise_result) :: pairs,pairs2
    type(multitest_results) :: adj
    integer :: u,ios,k,mode,df,small,m,control,maxiter,i,j,t,info,reject,ncase,no,np,checks,fail
    integer, allocatable :: count(:),nobs(:)
    real(dp), allocatable :: values(:),expected(:,:)
    real(dp) :: stat,pv,difference,pc,alpha,maxerr,maxrel
    character(len=1) :: family
    character(len=32) :: method,alternative
    character(len=512) :: fixture
    ncase=0; no=0; np=0; checks=0; fail=0; maxerr=0.0_dp; maxrel=0.0_dp
    fixture='test/fixtures/proportion_chisquare_reference.txt'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    do
        read(u,*,iostat=ios) family
        if (ios<0) exit
        if (ios/=0) error stop 'Invalid chi-square reference family'
        backspace(u)
        ncase=ncase+1
        select case(family)
        case('O')
            no=no+1
            read(u,*) family,k,mode,stat,pv,df,small
            allocate(count(k),nobs(k),values(k),expected(k,2))
            read(u,*) count
            read(u,*) nobs
            if (mode/=0) read(u,*) values
            read(u,*) expected(:,1)
            read(u,*) expected(:,2)
            select case(mode)
            case(0)
                fit=proportions_chisquare(count,nobs)
            case(1)
                if (k==1) then
                    fit=proportions_chisquare(count(1),nobs(1),values(1))
                else
                    fit=proportions_chisquare(count,nobs,values(1))
                end if
            case(2)
                fit=proportions_chisquare(count,nobs,values)
            case default
                error stop 'Invalid reference null mode'
            end select
            call check(fit%status==0,'omnibus status')
            if (fit%status/=0) error stop fit%message
            call check(fit%df==df,'omnibus df')
            call check(fit%pooled .eqv. (mode==0),'pooled flag')
            call check(fit%small_expected .eqv. (small==1),'small expected counts')
            call compare(fit%statistic,stat,'omnibus statistic')
            call compare(fit%pvalue,pv,'omnibus pvalue',.true.)
            do i=1,k
                call compare(fit%table(i,1),real(count(i),dp),'observed success')
                call compare(fit%table(i,2),real(nobs(i)-count(i),dp),'observed failure')
                call compare(fit%expected(i,1),expected(i,1),'expected success')
                call compare(fit%expected(i,2),expected(i,2),'expected failure')
            end do
            if (mode==0) then
                other=proportions_chisquare(nobs-count,nobs)
                call compare(other%statistic,fit%statistic,'complement invariance')
                other=proportions_chisquare(count(k:1:-1),nobs(k:1:-1))
                call compare(other%statistic,fit%statistic,'group-order invariance')
            end if
            deallocate(count,nobs,values,expected)
        case('P')
            np=np+1
            read(u,*) family,k,control,alternative,method,alpha,maxiter,m
            allocate(count(k),nobs(k))
            read(u,*) count
            read(u,*) nobs
            if (control==0) then
                pairs=proportions_chisquare_allpairs(count,nobs,method,alpha,maxiter)
            else
                pairs=proportions_chisquare_pairscontrol(count,nobs,method,alternative,alpha,control,maxiter)
            end if
            call check(pairs%status==0,'pairwise status')
            if (pairs%status/=0) error stop pairs%message
            call check(size(pairs%pvalues_raw)==m .and. size(pairs%pairs,1)==m,'number of pairs')
            call check(pairs%ngroups==k .and. pairs%control==control,'pairwise metadata')
            call check(pairs%alternative==alternative .and. pairs%method==method,'method and alternative')
            call compare(pairs%alpha,alpha,'alpha')
            adj=pairs%adjust()
            call check(adj%status==0,'reapply same correction')
            do t=1,m
                read(u,*) i,j,difference,stat,pv,info,small,pc,reject
                call check(all(pairs%pairs(t,:)==[i,j]),'pair indices')
                call check(pairs%informative(t) .eqv. (info==1),'informative flag')
                call check(pairs%small_expected(t) .eqv. (small==1),'pair small expected')
                call compare(pairs%difference(t),difference,'signed difference')
                if (difference/=0.0_dp) then
                    call check(abs(pairs%difference(t)/difference-1.0_dp)<3.0e-14_dp,'tiny difference accuracy')
                end if
                call compare(pairs%statistic(t),stat,'pair statistic')
                call compare(pairs%pvalues_raw(t),pv,'raw p-value',.true.)
                call compare(pairs%pvalues_corrected(t),pc,'corrected p-value',.true.)
                call check(pairs%reject(t) .eqv. (reject==1),'multiple-test decision')
                call compare(adj%pvalues_corrected(t),pairs%pvalues_corrected(t),'adjust method reproducibility',.true.)
                call check(adj%reject(t) .eqv. pairs%reject(t),'adjust decision')
                fit=proportions_chisquare([count(i),count(j)],[nobs(i),nobs(j)])
                call compare(fit%statistic,pairs%statistic(t),'omnibus/pair consistency')
            end do
            deallocate(count,nobs)
        case default
            error stop 'Invalid reference family'
        end select
    end do
    close(u)
    call check(no==180 .and. np==280,'fixture case counts')
    ! Fixed structural-zero contradictions, valid mixed deterministic nulls.
    fit=proportions_chisquare(1,100,0.0_dp)
    call check(fit%status==0 .and. .not.ieee_is_finite(fit%statistic) .and. fit%pvalue==0.0_dp,'impossible p=0')
    fit=proportions_chisquare([0,20,14],[10,20,30],[0.0_dp,1.0_dp,0.5_dp])
    call check(fit%status==0 .and. fit%df==1,'mixed deterministic degrees of freedom')
    call compare(fit%statistic,1.0_dp/7.5_dp,'mixed deterministic null')
    fit=proportions_chisquare(1000000000,1000000000,1.0e-310_dp)
    call check(fit%status==0 .and. .not.ieee_is_finite(fit%statistic) .and. fit%pvalue==0.0_dp,'overflow-safe statistic')
    ! Invalid inputs, including nonfinite probabilities and no identifiable omnibus null.
    fit=proportions_chisquare(1,10)
    call check(fit%status/=0,'single sample without null')
    fit=proportions_chisquare(11,10,0.5_dp)
    call check(fit%status/=0,'invalid count')
    fit=proportions_chisquare([1,2],[10],0.5_dp)
    call check(fit%status/=0,'mismatched lengths')
    fit=proportions_chisquare([1,2],[10,10],[0.5_dp])
    call check(fit%status/=0,'mismatched value vector')
    fit=proportions_chisquare([1,2],[10,10],[0.5_dp,1.1_dp])
    call check(fit%status/=0,'invalid value vector')
    fit=proportions_chisquare(1,10,ieee_value(0.0_dp,ieee_quiet_nan))
    call check(fit%status/=0,'NaN null')
    pairs=proportions_chisquare_allpairs([1],[10])
    call check(pairs%status/=0,'need two groups')
    adj=pairs%adjust()
    call check(adj%status/=0,'cannot adjust failed result')
    pairs=proportions_chisquare_allpairs([1,2],[10,10],multitest_method='invalid')
    call check(pairs%status/=0,'unknown correction')
    pairs=proportions_chisquare_allpairs([1,2],[10,10],alpha=ieee_value(0.0_dp,ieee_quiet_nan))
    call check(pairs%status/=0,'NaN alpha')
    pairs=proportions_chisquare_pairscontrol([1,2],[10,10],alternative='invalid')
    call check(pairs%status/=0,'unknown alternative')
    pairs=proportions_chisquare_pairscontrol([1,2],[10,10],control=0)
    call check(pairs%status/=0,'invalid control')
    ! Defaults and direction. A different correction/alpha can be applied without refitting.
    pairs=proportions_chisquare_pairscontrol([10,60,2],[100,100,100])
    call check(pairs%status==0 .and. pairs%control==1 .and. pairs%method=='hs','control defaults')
    pairs2=proportions_chisquare_pairscontrol([10,60,2],[100,100,100],alternative='larger')
    call check(pairs2%status==0,'one-sided comparison')
    call compare(pairs2%pvalues_raw(1),pairs%pvalues_raw(1)/2,'larger first treatment',.true.)
    call compare(pairs2%pvalues_raw(2),1-pairs%pvalues_raw(2)/2,'smaller second treatment')
    adj=pairs%adjust(method='bonferroni',alpha=0.01_dp)
    call check(adj%status==0,'change correction')
    call compare(adj%pvalues_corrected(1),min(1.0_dp,2*pairs%pvalues_raw(1)),'Bonferroni adjustment',.true.)
    ! Larger family tests ordering, allocation, correction, and exact equal proportions.
    allocate(count(300),nobs(300)); count=25; nobs=100
    pairs=proportions_chisquare_allpairs(count,nobs)
    call check(pairs%status==0 .and. size(pairs%pvalues_raw)==44850,'large family size')
    call check(all(pairs%pvalues_raw==1.0_dp) .and. all(pairs%pvalues_corrected==1.0_dp),'equal proportions')
    call check(all(pairs%pairs(44850,:)==[299,300]) .and. .not.any(pairs%reject),'large family order')
    deallocate(count,nobs)
    allocate(count(1500),nobs(1500)); count=1; nobs=10
    pairs=proportions_chisquare_allpairs(count,nobs)
    call check(pairs%status/=0,'allocation limit')
    deallocate(count,nobs)
    print '(a,i0,a,i0,a,i0)', 'Omnibus: ',no,', pairwise families: ',np,', checks: ',checks
    print '(a,es14.6,a,es14.6)', 'Maximum scaled error: ',maxerr,', relative probability error: ',maxrel
    if (fail/=0) then
        print *, 'FAILURES: ',fail
        error stop 'proportion chi-square tests failed'
    end if
    print *, 'PASS: proportion chi-square tests'
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            fail=fail+1
            print *, 'FAIL case ',ncase,': ',label
        end if
    end subroutine check
    subroutine compare(got,want,label,relative)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: want
        character(len=*), intent(in) :: label
        logical, intent(in), optional :: relative
        real(dp) :: e,tol
        logical :: rel
        rel=.false.
        if (present(relative)) rel=relative
        if (.not.ieee_is_finite(got)) then
            call check(.false.,label//' nonfinite')
            return
        end if
        e=abs(got-want)/max(1.0_dp,abs(want))
        maxerr=max(maxerr,e)
        tol=3.0e-9_dp
        if (rel) then
            e=abs(got-want)/max(1.0e-280_dp,abs(want))
            maxrel=max(maxrel,e)
            tol=3.0e-8_dp
        end if
        call check(e<=tol,label)
        if (e>tol) print *, 'got, wanted, error: ',got,want,e
    end subroutine compare
end program test_proportion_chisquare
