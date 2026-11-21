! SPDX-License-Identifier: MIT
program test_inter_rater
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_inter_rater, only : rater_counts_results, kappa_results, &
        cohens_kappa, fleiss_kappa, randolph_kappa, aggregate_raters, to_table
    implicit none
    integer, parameter :: dp=real64
    character(len=*), parameter :: base='test/fixtures/'
    integer :: u, ios, n_cases, icase, k, mode, n, nr, nc, nc2, st
    integer, allocatable :: tab(:,:), raw(:,:), cats(:), raw_agg(:,:), tab2(:,:), cats2(:)
    real(dp), allocatable :: weights(:), wm(:,:), ftab(:,:)
    real(dp) :: expected(11), actual(11), err, max_cohen, max_fleiss
    real(dp) :: fl_ref(2), fl, ra
    type(kappa_results) :: out
    type(rater_counts_results) :: agg, cnt

    max_cohen=0.0_dp
    max_fleiss=0.0_dp
    open(newunit=u,file=base//'inter_rater_cohen_statsmodels_reference.dat', &
        action='read',status='old',iostat=ios)
    if (ios /= 0) error stop 'Cohen fixture unavailable'
    read(u,*) n_cases
    do icase=1,n_cases
        read(u,*,iostat=ios) k,mode
        if (ios/=0) error stop 'Bad Cohen case header'
        allocate(tab(k,k))
        read(u,*,iostat=ios) tab
        if (ios/=0) error stop 'Bad Cohen table'
        select case(mode)
        case(0)
            out=cohens_kappa(tab)
        case(1)
            out=cohens_kappa(real(tab,dp),wt='linear')
        case(2)
            out=cohens_kappa(tab,wt='quadratic')
        case(3)
            out=cohens_kappa(real(tab,dp),wt='toeplitz')
        case(4:6)
            allocate(weights(k))
            read(u,*,iostat=ios) weights
            if (ios/=0) error stop 'Bad Cohen weights'
            if (mode==4) out=cohens_kappa(tab,weights=weights,wt='linear')
            if (mode==5) out=cohens_kappa(real(tab,dp),weights=weights,wt='quadratic')
            if (mode==6) out=cohens_kappa(tab,weights=weights,wt='toeplitz')
            deallocate(weights)
        case(7)
            allocate(wm(k,k))
            read(u,*,iostat=ios) wm
            if (ios/=0) error stop 'Bad Cohen weight matrix'
            if (mod(icase,2)==0) then
                out=cohens_kappa(tab,wm)
            else
                out=cohens_kappa(real(tab,dp),wm)
            end if
            deallocate(wm)
        case default
            error stop 'Bad fixture mode'
        end select
        read(u,*,iostat=ios) expected
        if (ios/=0) error stop 'Bad Cohen reference result'
        if (out%status/=0) then
            print *, 'COHEN FAILED',icase,'mode',mode,'status',out%status,trim(out%message)
            error stop 'Cohen fixture unexpectedly invalid'
        end if
        actual=[out%kappa,out%kappa_max,out%var_kappa,out%var_kappa0, &
            out%std_kappa,out%std_kappa0,out%z_value,out%pvalue_one_sided, &
            out%pvalue_two_sided,out%kappa_low,out%kappa_upp]
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        max_cohen=max(max_cohen,err)
        if (err>5.0e-11_dp) then
            print *, 'COHEN DIFFERENCE',icase,'mode',mode,'error=',err
            print *, 'Fortran:',actual
            print *, 'Python:',expected
            error stop 'Cohen does not match statsmodels'
        end if
        if (mode==0 .and. out%weighted) error stop 'Simple kappa marked weighted'
        if (mode/=0 .and. .not. out%weighted) error stop 'Weighted kappa marked simple'
        deallocate(tab)
    end do
    close(u)

    open(newunit=u,file=base//'inter_rater_fleiss_statsmodels_reference.dat', &
        action='read',status='old',iostat=ios)
    if (ios/=0) error stop 'Fleiss fixture unavailable'
    read(u,*) n_cases
    do icase=1,n_cases
        read(u,*,iostat=ios) n,k
        if (ios/=0) error stop 'Bad Fleiss case header'
        allocate(tab(n,k),ftab(n,k))
        read(u,*,iostat=ios) tab
        if (ios/=0) error stop 'Bad Fleiss table'
        read(u,*,iostat=ios) fl_ref
        if (ios/=0) error stop 'Bad Fleiss reference result'
        if (mod(icase,2)==0) then
            fl=fleiss_kappa(real(tab,dp),status=st)
            if (st/=0) error stop 'Fleiss real input failed'
            ra=fleiss_kappa(real(tab,dp),method='uniform',status=st)
        else
            fl=fleiss_kappa(tab,status=st)
            if (st/=0) error stop 'Fleiss integer input failed'
            ra=randolph_kappa(tab,st)
        end if
        if (st/=0) error stop 'Randolph kappa failed'
        err=max(abs(fl-fl_ref(1)),abs(ra-fl_ref(2)))
        max_fleiss=max(max_fleiss,err)
        if (err>2.0e-13_dp) then
            print *, 'FLEISS DIFFERENCE',icase,'error=',err
            error stop 'Fleiss/Randolph does not match statsmodels'
        end if
        ftab=real(tab,dp)
        if (abs(randolph_kappa(ftab)-ra)>1.0e-14_dp) error stop 'Randolph alias mismatch'
        deallocate(tab,ftab)
    end do
    close(u)

    open(newunit=u,file=base//'inter_rater_raw_statsmodels_reference.dat', &
        action='read',status='old',iostat=ios)
    if (ios/=0) error stop 'Raw data fixture unavailable'
    read(u,*) n_cases
    do icase=1,n_cases
        read(u,*,iostat=ios) n,nr,nc,nc2
        if (ios/=0) error stop 'Bad raw case header'
        allocate(raw(n,nr),cats(nc),raw_agg(n,nc),cats2(nc2),tab2(nc2,nc2))
        read(u,*,iostat=ios) raw
        read(u,*,iostat=ios) cats
        read(u,*,iostat=ios) raw_agg
        read(u,*,iostat=ios) cats2
        read(u,*,iostat=ios) tab2
        if (ios/=0) error stop 'Bad raw fixture contents'
        agg=aggregate_raters(raw)
        cnt=to_table(raw(:,:2))
        if (agg%status/=0 .or. cnt%status/=0) error stop 'Raw conversion returned error'
        if (any(shape(agg%counts)/=shape(raw_agg))) error stop 'Bad aggregate shape'
        if (any(shape(cnt%counts)/=shape(tab2))) error stop 'Bad to_table shape'
        if (any(agg%categories/=cats) .or. any(agg%counts/=raw_agg)) &
            error stop 'aggregate_raters disagrees with statsmodels'
        if (any(cnt%categories/=cats2) .or. any(cnt%counts/=tab2)) &
            error stop 'to_table disagrees with statsmodels'
        if (any(sum(agg%counts,dim=2)/=nr)) error stop 'Aggregate subjects have wrong counts'
        if (sum(cnt%counts)/=n) error stop 'Two-rater table has wrong total'
        deallocate(raw,cats,raw_agg,cats2,tab2)
    end do
    close(u)

    ! Explicit n_cat must preserve empty category columns and bins.
    block
        integer :: raw0(4,2), bad(3,3), table0(2,2)
        real(dp) :: negative_tab(2,2)
        raw0(1,:)=[0,2]
        raw0(2,:)=[2,2]
        raw0(3,:)=[0,0]
        raw0(4,:)=[2,0]
        agg=aggregate_raters(raw0,n_cat=4)
        cnt=to_table(raw0,n_cat=4)
        if (agg%status/=0 .or. cnt%status/=0) error stop 'Explicit n_cat failed'
        if (any(shape(agg%counts)/=[4,4])) error stop 'Missing empty aggregate categories'
        if (any(shape(cnt%counts)/=[4,4])) error stop 'Missing empty table categories'
        if (any(agg%categories/=[0,1,2,3])) error stop 'Wrong explicit labels'
        if (sum(cnt%counts)/=4 .or. any(cnt%counts(2,:)/=0)) error stop 'Empty bins not preserved'
        cnt=to_table(raw0,n_cat=2)
        if (cnt%status==0) error stop 'Too few explicit bins accepted'
        agg=aggregate_raters(raw0,n_cat=-3)
        if (agg%status==0) error stop 'Negative n_cat accepted'
        bad=0
        agg=aggregate_raters(bad(:,1:0))
        if (agg%status==0) error stop 'Zero raters accepted'
        cnt=to_table(bad)
        if (cnt%status==0) error stop 'More than two raters accepted'
        table0=0
        table0(1,1)=4
        fl=fleiss_kappa(table0,status=st)
        if (st==0 .or. ieee_is_finite(fl)) error stop 'Unrated subject accepted by Fleiss'
        fl=fleiss_kappa(reshape([1,1,1,1,1,1],[3,2]),method='bad',status=st)
        if (st==0) error stop 'Invalid Fleiss method accepted'
        out=cohens_kappa(reshape([10,0,0,0],[2,2]))
        if (out%status==0) error stop 'Degenerate Cohen accepted'
        negative_tab=reshape([2.0_dp,-1.0_dp,1.0_dp,4.0_dp],[2,2])
        out=cohens_kappa(negative_tab)
        if (out%status==0) error stop 'Negative Cohen count accepted'
        out=cohens_kappa(reshape([12,3,4,15],[2,2]),[0.0_dp,0.0_dp],wt='linear')
        if (out%status==0) error stop 'Constant category scores accepted'
        out=cohens_kappa(reshape([12,3,4,15],[2,2]),reshape([0.0_dp],[1,1]))
        if (out%status==0) error stop 'Incorrect weight matrix size accepted'
    end block

    print '(a,i0,a,es12.4)', 'Cohen reference cases PASSED: ', 381, ' max scaled error ',max_cohen
    print '(a,i0,a,es12.4)', 'Fleiss/Randolph cases PASSED: ', 144, ' max absolute error ',max_fleiss
    print '(a)', 'Raw conversion reference cases PASSED: 100'
    print '(a)', 'All input validation checks PASSED'
end program test_inter_rater
