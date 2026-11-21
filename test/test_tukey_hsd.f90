! SPDX-License-Identifier: MIT
program test_tukey_hsd
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_multicomp, only : tukey_hsd_results, pairwise_tukeyhsd, tukeyhsd, &
        studentized_range_cdf, studentized_range_ppf
    implicit none
    integer, parameter :: dp=real64
    type(tukey_hsd_results) :: r, s, cr
    integer, allocatable :: groups(:), group_labels(:), n_groups(:)
    real(dp), allocatable :: y(:), means(:), vars(:)
    integer :: un, ios, ncases, t, n, g, i, j, idx, nt, gref, lab, ct, ii, jj, rejected
    real(dp) :: alpha, mse, df, qcrit, mean, var, diff, stderr, pval, lo, hi, max_error
    real(dp), parameter :: tol=2.0e-7_dp
    character(len=10) :: cnames(6)
    max_error=0.0_dp
    nt=0
    open(newunit=un,file='test/fixtures/tukey_hsd_reference.dat',status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Missing Tukey reference fixture'
    read(un,*) ncases
    do t=1,ncases
        read(un,*) n,g,alpha
        allocate(groups(n),y(n),group_labels(g),n_groups(g),means(g),vars(g))
        do i=1,n
            read(un,*) groups(i),y(i)
        end do
        r=pairwise_tukeyhsd(y,groups,alpha=alpha)
        if (r%status /= 0) then
            print *, 'Case',t,' failed: ',trim(r%message)
            error stop 'Tukey raw fit failed'
        end if
        read(un,*) mse,df,qcrit
        call check(r%mse,mse,'pooled MSE')
        call check(r%df_error,df,'error df')
        call check(r%q_crit,qcrit,'critical q')
        if (r%ngroups /= g .or. r%nobs/=n) error stop 'Wrong fit dimensions'
        do j=1,g
            read(un,*) lab,ct,mean,var
            group_labels(j) = lab
            n_groups(j)=ct
            means(j)=mean
            vars(j)=var
            if (r%group_labels(j) /= lab) error stop 'Group ordering'
            if (r%group_counts(j) /= ct) error stop 'Group counts'
            call check(r%group_means(j),mean,'group mean')
            call check(r%group_variances(j),var,'group variance')
        end do
        s=tukeyhsd(means,n_groups,mse,alpha)
        if (s%status /= 0) error stop 'Tukey summary fit failed'
        call check(s%q_crit,qcrit,'summary critical q')
        do idx=1,g*(g-1)/2
            read(un,*) ii,jj,diff,stderr,pval,lo,hi,rejected
            if (r%group1(idx)/=ii .or. r%group2(idx)/=jj) error stop 'Pair indices'
            if (r%reject(idx) .neqv. (rejected==1)) error stop 'Reject flag'
            call check(r%meandiffs(idx),diff,'mean differences')
            call check(r%std_pairs(idx),stderr,'Tukey-Kramer standard error')
            call check(r%pvalues(idx),pval,'adjusted p-values')
            call check(r%conf_low(idx),lo,'lower confidence limit')
            call check(r%conf_high(idx),hi,'upper confidence limit')
            call check(s%pvalues(idx),pval,'summary p-values')
        end do
        deallocate(groups,y,group_labels,n_groups,means,vars)
    end do
    close(un)
    ! Lexicographic labels, validation and degenerate variance.
    cnames = ['C         ','A         ','B         ','C         ','A         ','B         ']
    cr=pairwise_tukeyhsd([2.0_dp,0.1_dp,1.1_dp,2.9_dp,0.3_dp,1.7_dp],cnames)
    if (cr%status /= 0) error stop 'character input fit failed'
    if (cr%group_names(1) /= 'A' .or. cr%group_names(2) /= 'B' .or. &
        cr%group_names(3) /= 'C') error stop 'Character label ordering'
    cr=pairwise_tukeyhsd([1.0_dp,1.0_dp,1.0_dp,1.0_dp],[1,1,2,2])
    if (cr%status /= 2) error stop 'Degenerate data not flagged'
    cr=pairwise_tukeyhsd([1.0_dp,2.0_dp,3.0_dp],[1,1,2],alpha=1.5_dp)
    if (cr%status==0) error stop 'Invalid alpha not flagged'
    cr=pairwise_tukeyhsd([1.0_dp,2.0_dp,3.0_dp],[1,1,1])
    if (cr%status==0) error stop 'One group not flagged'
    call check(studentized_range_cdf(0.0_dp,3,20.0_dp),0.0_dp,'zero range')
    if (studentized_range_ppf(-0.1_dp,3,20.0_dp)>=0.0_dp) error stop 'Invalid quantile not flagged'
    print '(a,i0,a,i0,a,es12.4)', &
        'Tukey HSD: ',ncases,' reference datasets, ',nt,' numerical comparisons, max scaled error ',max_error
contains
    subroutine check(actual,expected,what)
        real(dp), intent(in) :: actual, expected
        character(len=*), intent(in) :: what
        real(dp) :: error
        error = abs(actual-expected)/(1.0_dp+abs(expected))
        max_error=max(max_error,error)
        nt=nt+1
        if (error > tol .or. actual /= actual) then
            print *, 'Mismatch ',what,' actual/expected/error:',actual,expected,error
            error stop 'Tukey statsmodels reference mismatch'
        end if
    end subroutine check
end program test_tukey_hsd
