! SPDX-License-Identifier: MIT
program test_games_howell
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_multicomp, only : tukey_hsd_results, pairwise_tukeyhsd, games_howell
    implicit none
    integer, parameter :: dp=real64
    type(tukey_hsd_results) :: r, s, cr
    integer, allocatable :: labels(:), counts(:), group_labels(:)
    real(dp), allocatable :: y(:), means(:), variances(:)
    integer :: unit, ios, ncases, case_num, n, g, i, j, h, id, nn, ii,jj,rejected, nt
    real(dp) :: alpha, gm, v, df, qcrit, diff, se, pval, low, high, maxerr
    real(dp), parameter :: tol=3.0e-7_dp
    maxerr=0.0_dp
    nt=0
    open(newunit=unit,file='test/fixtures/games_howell_reference.dat',status='old',action='read',iostat=ios)
    if (ios /= 0) error stop 'Missing Games-Howell reference fixture'
    read(unit,*) ncases
    do case_num=1,ncases
        read(unit,*) n,g,alpha
        allocate(y(n),labels(n),group_labels(g),counts(g),means(g),variances(g))
        do i=1,n
            read(unit,*) labels(i),y(i)
        end do
        r=pairwise_tukeyhsd(y,labels,alpha,use_var='unequal')
        if (r%status /= 0) then
            print *, 'Case',case_num,' failure: ',trim(r%message)
            error stop 'Games-Howell fit failed'
        end if
        if (r%method /= 'games-howell') error stop 'Wrong method'
        do i=1,g
            read(unit,*) id,nn,gm,v
            group_labels(i)=id
            counts(i)=nn
            means(i)=gm
            variances(i)=v
            if (r%group_labels(i)/=id .or. r%group_counts(i)/=nn) error stop 'Groups mismatch'
            call check(r%group_means(i),gm,'group mean')
            call check(r%group_variances(i),v,'sample variance')
        end do
        s=games_howell(means,counts,variances,alpha)
        if (s%status/=0) error stop 'Games-Howell summary fit failed'
        h=0
        do i=1,g-1
            do j=i+1,g
                h=h+1
                read(unit,*) ii,jj,diff,se,df,qcrit,pval,low,high,rejected
                if (r%group1(h)/=ii .or. r%group2(h)/=jj) error stop 'Comparison index mismatch'
                if (r%reject(h) .neqv. (rejected==1)) error stop 'Rejection decision mismatch'
                call check(r%meandiffs(h),diff,'mean difference')
                call check(r%std_pairs(h),se,'Games-Howell standard error')
                call check(r%df_pairs(h),df,'Welch degrees of freedom')
                call check(r%q_critical(h),qcrit,'pair critical value')
                call check(r%pvalues(h),pval,'adjusted p-value')
                call check(r%conf_low(h),low,'lower confidence limit')
                call check(r%conf_high(h),high,'upper confidence limit')
                call check(s%pvalues(h),pval,'summary adjusted p-value')
            end do
        end do
        deallocate(y,labels,group_labels,counts,means,variances)
    end do
    close(unit)
    cr=pairwise_tukeyhsd([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1,1,1,2],use_var='unequal')
    if (cr%status==0) error stop 'One-observation group not rejected'
    cr=pairwise_tukeyhsd([1.0_dp,2.0_dp,3.0_dp,4.0_dp],[1,1,2,2],use_var='bad')
    if (cr%status==0) error stop 'Unknown use_var not rejected'
    cr=games_howell([1.0_dp,2.0_dp],[3,3],[-1.0_dp,1.0_dp])
    if (cr%status==0) error stop 'Negative sample variance not rejected'
    print '(a,i0,a,i0,a,es12.4)', &
        'Games-Howell: ',ncases,' reference datasets, ',nt,' numerical comparisons, max scaled error ',maxerr
contains
    subroutine check(actual,expected,what)
        real(dp), intent(in) :: actual, expected
        character(len=*), intent(in) :: what
        real(dp) :: e
        e=abs(actual-expected)/(1.0_dp+abs(expected))
        maxerr=max(maxerr,e)
        nt=nt+1
        if (e>tol) then
            print *, 'Mismatch ',what,' actual/expected/error',actual,expected,e
            error stop 'Games-Howell reference mismatch'
        end if
    end subroutine check
end program test_games_howell
