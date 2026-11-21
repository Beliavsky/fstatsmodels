! SPDX-License-Identifier: MIT
! Numerical comparisons to Python statsmodels 0.14.6.
program test_rank_compare
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels_rank_compare, only : rank_compare_2indep, rank_compare_2ordinal, &
        brunner_munzel, rank_compare_results, rank_prob_test_results, rank_tost_results
    implicit none
    integer, parameter :: dp=real64
    type(rank_compare_results) :: fit, other
    type(rank_prob_test_results) :: tst
    type(rank_tost_results) :: tost
    integer :: unit, ios, cases, c, kind, n1, n2, tflag, ddof, nchecks
    real(dp), allocatable :: x1(:),x2(:)
    integer, allocatable :: count1(:),count2(:)
    real(dp) :: fields(18), ci(2), max_error
    character(len=512) :: path

    path='test/fixtures/rank_compare_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Unable to open rank comparison fixtures'
    read(unit,*,iostat=ios) cases
    if (ios/=0) error stop 'Invalid reference header'
    nchecks=0
    max_error=0.0_dp
    do c=1,cases
        read(unit,*,iostat=ios) kind,n1,n2,tflag,ddof
        if (ios/=0) error stop 'Invalid fixture dimensions'
        if (kind==0) then
            allocate(x1(n1),x2(n2))
            read(unit,*,iostat=ios) x1
            if (ios/=0) error stop 'Invalid first sample'
            read(unit,*,iostat=ios) x2
            if (ios/=0) error stop 'Invalid second sample'
            fit=rank_compare_2indep(x1,x2,use_t=(tflag==1))
            other=brunner_munzel(x1,x2,use_t=(tflag==1))
            call assert_close(other%prob1,fit%prob1,'alias prob1',c)
            nchecks=nchecks+1
            deallocate(x1,x2)
        else
            allocate(count1(n1),count2(n2))
            read(unit,*,iostat=ios) count1
            if (ios/=0) error stop 'Invalid first count vector'
            read(unit,*,iostat=ios) count2
            if (ios/=0) error stop 'Invalid second count vector'
            fit=rank_compare_2ordinal(count1,count2,ddof=ddof,use_t=(tflag==1))
            deallocate(count1,count2)
        end if
        read(unit,*,iostat=ios) fields
        if (ios/=0) error stop 'Invalid numerical reference row'
        if (fit%status/=0) then
            write(*,*) 'Unexpected status',c,fit%status,fit%message
            error stop 'Rank-comparison fit failed'
        end if
        call assert_close(fit%prob1,fields(1),'prob1',c)
        call assert_close(fit%prob2,fields(2),'prob2',c)
        call assert_close(fit%var1,fields(3),'var1',c)
        call assert_close(fit%var2,fields(4),'var2',c)
        call assert_close(fit%var_prob,fields(5),'var_prob',c)
        if (tflag==1 .or. kind==1) call assert_close(fit%df,fields(6),'df',c)
        tst=fit%test_prob_superior()
        if (tst%status/=0) error stop 'Test for probability failed'
        call assert_close(tst%statistic,fields(7),'statistic',c)
        call assert_close(tst%pvalue,fields(8),'pvalue',c)
        ci=fit%conf_int(alpha=0.10_dp)
        call assert_close(ci(1),fields(9),'ci_lower',c)
        call assert_close(ci(2),fields(10),'ci_upper',c)
        tost=fit%tost_prob_superior(0.3_dp,0.7_dp)
        if (tost%status/=0) error stop 'TOST failed'
        call assert_close(tost%pvalue,fields(11),'tost_pvalue',c)
        call assert_close(fit%somersd1,fields(12),'somersd',c)
        tst=fit%test_prob_superior(0.4_dp,'larger')
        call assert_close(tst%statistic,fields(13),'larger_stat',c)
        call assert_close(tst%pvalue,fields(14),'larger_pvalue',c)
        if (kind==0) then
            call assert_close(fit%s1,fields(15),'s1',c)
            call assert_close(fit%s2,fields(16),'s2',c)
            call assert_close(fit%mean1,fields(17),'mean1',c)
            call assert_close(fit%mean2,fields(18),'mean2',c)
            call assert_close(fit%statistic,fields(7),'statistic direct',c)
            call assert_close(fit%pvalue,fields(8),'pvalue direct',c)
            nchecks=nchecks+6
        end if
        nchecks=nchecks+14
    end do
    close(unit)

    ! Exactly equivalent raw-data and ordered-count formulations.
    fit=rank_compare_2indep([1.0_dp,1.0_dp,2.0_dp,3.0_dp,3.0_dp], &
        [1.0_dp,2.0_dp,2.0_dp,2.0_dp,4.0_dp])
    other=rank_compare_2ordinal([2,1,2,0],[1,3,0,1])
    if (fit%status/=0 .or. other%status/=0) error stop 'Equivalent input failed'
    call assert_close(fit%prob1,other%prob1,'ordinal equivalence prob',0)
    call assert_close(fit%var_prob,other%var_prob,'ordinal equivalence var',0)
    call assert_close(fit%pvalue,other%pvalue,'ordinal equivalence pvalue',0)
    nchecks=nchecks+3

    ! One-sided confidence bounds and affine transformation.
    ci=fit%conf_int(alpha=0.05_dp,alternative='larger')
    if (.not.(ci(2)>1.0e100_dp)) error stop 'Larger CI upper bound is not infinite'
    ci=fit%conf_int(alpha=0.05_dp,alternative='smaller')
    if (.not.(ci(1)<-1.0e100_dp)) error stop 'Smaller CI lower bound is not infinite'
    ci=fit%somersd_conf_int(alpha=0.05_dp)
    if (.not.(ci(1)<=fit%somersd1 .and. fit%somersd1<=ci(2))) &
        error stop 'Somers D confidence interval does not contain estimate'
    fit=rank_compare_2indep([1.0_dp],[1.0_dp,2.0_dp])
    if (fit%status/=1) error stop 'Accepted a one-observation sample'
    fit=rank_compare_2indep([1.0_dp,1.0_dp],[1.0_dp,1.0_dp])
    if (fit%status/=2) error stop 'Accepted an undefined comparison with constant samples'
    fit=rank_compare_2ordinal([1,-1,3],[2,1,1])
    if (fit%status/=1) error stop 'Accepted negative category counts'
    fit=rank_compare_2ordinal([1,0,1],[2,1])
    if (fit%status/=1) error stop 'Accepted unmatched category counts'
    fit=rank_compare_2indep([1.0_dp,2.0_dp,3.0_dp], [1.5_dp,2.0_dp,3.5_dp])
    tst=fit%test_prob_superior(0.5_dp,'invalid')
    if (tst%status/=1) error stop 'Accepted invalid alternative'
    tst=fit%test_prob_superior(-0.1_dp)
    if (tst%status/=1) error stop 'Accepted invalid null probability'
    tost=fit%tost_prob_superior(0.7_dp,0.3_dp)
    if (tost%status/=1) error stop 'Accepted reversed equivalence limits'
    print '(a,i0,a,i0,a)', 'Rank-comparison test passed: ',cases, &
        ' reference datasets, ',nchecks,' checks'
    print '(a,es12.4)', 'Maximum scaled difference: ',max_error

contains
    subroutine assert_close(got,want,label,caseno)
        real(dp), intent(in) :: got  !! Fortran numerical result
        real(dp), intent(in) :: want !! Python reference
        character(len=*), intent(in) :: label !! Named statistic
        integer, intent(in) :: caseno !! Fixture index
        max_error=max(max_error,abs(got-want)/max(1.0_dp,abs(want)))
        if (.not.(abs(got-want)<=3.0e-10_dp*max(1.0_dp,abs(want)))) then
            print *, 'Mismatch in ',trim(label),' case=',caseno,' got/want=',got,want
            error stop 'Rank comparison reference mismatch'
        end if
    end subroutine assert_close
end program test_rank_compare
