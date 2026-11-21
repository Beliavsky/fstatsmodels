! SPDX-License-Identifier: MIT
! Numerical comparisons against independently generated Python statsmodels 0.14.6.
program test_contingency_tables
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_contingency_tables, only : contingency_test_results, &
        table2x2_results, stratified_table_results, table2x2, stratified_table, &
        mcnemar, cochrans_q, squaretable_symmetry, squaretable_homogeneity
    implicit none
    integer, parameter :: dp=real64
    integer :: ncase,ntotal
    real(dp) :: max_error
    ntotal=0
    max_error=0.0_dp
    call test_table2x2()
    call test_stratified()
    call test_square()
    call test_mcnemar()
    call test_cochran()
    call test_validation()
    print '(A,I0,A,ES11.3)', 'CONTINGENCY_TABLES PASSED cases=',ntotal,' max_abs_error=',max_error
contains
    subroutine check(label,computed,expected,tolerance)
        character(len=*), intent(in) :: label    !! Test block label
        real(dp), intent(in) :: computed(:)        !! Fortran outputs
        real(dp), intent(in) :: expected(:)        !! Statsmodels outputs
        real(dp), intent(in) :: tolerance          !! Relative+absolute tolerance
        integer :: j
        if (size(computed)/=size(expected)) error stop 'Reference test size mismatch'
        do j=1,size(expected)
            if (.not. ieee_is_finite(computed(j)) .or. .not. ieee_is_finite(expected(j))) then
                print *,label,' non-finite field ',j
                error stop 'Non-finite regression output'
            end if
            max_error=max(max_error,abs(computed(j)-expected(j)))
            if (abs(computed(j)-expected(j))>tolerance*(1.0_dp+abs(expected(j)))) then
                print *,label,' item=',j,' case=',ncase
                print '(A,2ES24.15)', 'fortran,python: ',computed(j),expected(j)
                error stop 'Regression mismatch'
            end if
        end do
        ntotal=ntotal+1
    end subroutine check

    subroutine test_table2x2()
        type(table2x2_results) :: fit
        integer :: u,ios
        logical :: shift
        real(dp) :: t(2,2), alpha, reference(14),got(14)
        ncase=0
        open(newunit=u,file='test/data/contingency_table2x2.txt',status='old')
        do
            read(u,*,iostat=ios) alpha,shift
            if (ios<0) exit
            if (ios/=0) error stop 'Unable to read 2x2 header'
            read(u,*) t
            read(u,*) reference
            fit=table2x2(t,alpha=alpha,shift_zeros=shift)
            if (fit%status/=0) then
                print *,fit%message
                error stop '2x2 reference failed'
            end if
            got=[fit%oddsratio,fit%log_oddsratio,fit%log_oddsratio_se, &
                fit%oddsratio_pvalue,fit%oddsratio_confint,fit%riskratio, &
                fit%log_riskratio,fit%log_riskratio_se,fit%riskratio_pvalue, &
                fit%riskratio_confint,fit%nominal_chi2,fit%nominal_pvalue]
            ncase=ncase+1
            call check('table2x2',got,reference,2.0e-10_dp)
        end do
        close(u)
        print '(A,I0)', 'Table2x2 fixture cases: ',ncase
    end subroutine test_table2x2

    subroutine test_stratified()
        type(stratified_table_results) :: fit
        integer :: u,ios,k
        logical :: shift
        real(dp) :: alpha,reference(14),got(14)
        real(dp), allocatable :: t(:,:,:)
        ncase=0
        open(newunit=u,file='test/data/contingency_stratified.txt',status='old')
        do
            read(u,*,iostat=ios) k,alpha,shift
            if (ios<0) exit
            if (ios/=0) error stop 'Cannot read stratified header'
            allocate(t(2,2,k))
            read(u,*) t
            read(u,*) reference
            fit=stratified_table(t,alpha=alpha,shift_zeros=shift)
            if (fit%status/=0) then
                print *,fit%message
                error stop 'Stratified reference failed'
            end if
            got=[fit%oddsratio_pooled,fit%logodds_pooled,fit%logodds_pooled_se, &
                fit%oddsratio_pooled_confint,fit%riskratio_pooled, &
                fit%null_odds_statistic,fit%null_odds_pvalue, &
                fit%null_odds_corrected_statistic,fit%null_odds_corrected_pvalue, &
                fit%equal_odds_statistic,fit%equal_odds_pvalue, &
                fit%tarone_statistic,fit%tarone_pvalue]
            ncase=ncase+1
            call check('stratified',got,reference,5.0e-9_dp)
            deallocate(t)
        end do
        close(u)
        print '(A,I0)', 'Stratified fixture cases: ',ncase
    end subroutine test_stratified

    subroutine test_square()
        type(contingency_test_results) :: a,b
        integer :: u,ios,k
        logical :: shift
        character(len=32) :: method
        real(dp) :: reference(6),got(6)
        real(dp), allocatable :: t(:,:)
        ncase=0
        open(newunit=u,file='test/data/contingency_square.txt',status='old')
        do
            read(u,*,iostat=ios) k,shift,method
            if (ios<0) exit
            if (ios/=0) error stop 'Unable to read square-table header'
            allocate(t(k,k))
            read(u,*) t
            read(u,*) reference
            a=squaretable_symmetry(t,shift_zeros=shift)
            b=squaretable_homogeneity(t,method=trim(method),shift_zeros=shift)
            if (a%status/=0 .or. b%status/=0) then
                print *,a%message,b%message
                error stop 'Square-table reference failed'
            end if
            got=[a%statistic,a%pvalue,real(a%df,dp), &
                b%statistic,b%pvalue,real(b%df,dp)]
            ncase=ncase+1
            call check('square',got,reference,2.0e-10_dp)
            deallocate(t)
        end do
        close(u)
        print '(A,I0)', 'Square-table fixture cases: ',ncase
    end subroutine test_square

    subroutine test_mcnemar()
        type(contingency_test_results) :: fit
        integer :: u,ios
        logical :: exact,corrected
        real(dp) :: reference(2),got(2),t(2,2)
        ncase=0
        open(newunit=u,file='test/data/contingency_mcnemar.txt',status='old')
        do
            read(u,*,iostat=ios) exact,corrected
            if (ios<0) exit
            if (ios/=0) error stop 'Unable to read McNemar header'
            read(u,*) t
            read(u,*) reference
            fit=mcnemar(t,exact=exact,correction=corrected)
            if (fit%status/=0) then
                print *,fit%message
                error stop 'McNemar reference failed'
            end if
            got=[fit%statistic,fit%pvalue]
            ncase=ncase+1
            call check('mcnemar',got,reference,2.0e-10_dp)
        end do
        close(u)
        print '(A,I0)', 'McNemar fixture cases: ',ncase
    end subroutine test_mcnemar

    subroutine test_cochran()
        type(contingency_test_results) :: fit
        integer :: u,ios,n,k
        real(dp) :: reference(3),got(3)
        real(dp), allocatable :: y(:,:)
        ncase=0
        open(newunit=u,file='test/data/contingency_cochrans_q.txt',status='old')
        do
            read(u,*,iostat=ios) n,k
            if (ios<0) exit
            if (ios/=0) error stop 'Unable to read Cochran header'
            allocate(y(n,k))
            read(u,*) y
            read(u,*) reference
            fit=cochrans_q(y)
            if (fit%status/=0) then
                print *,fit%message
                error stop 'Cochran reference failed'
            end if
            got=[fit%statistic,fit%pvalue,real(fit%df,dp)]
            ncase=ncase+1
            call check('cochran',got,reference,2.0e-10_dp)
            deallocate(y)
        end do
        close(u)
        print '(A,I0)', 'Cochran Q fixture cases: ',ncase
    end subroutine test_cochran

    subroutine test_validation()
        type(table2x2_results) :: a
        type(stratified_table_results) :: b
        type(contingency_test_results) :: c
        real(dp) :: t(2,2), s(2,2,2), bad, y(3,2)
        t=reshape([2.0_dp,3.0_dp,4.0_dp,-1.0_dp],[2,2])
        a=table2x2(t)
        if (a%status==0) error stop 'Negative table accepted'
        t(2,2)=0.0_dp
        a=table2x2(t,shift_zeros=.false.)
        if (a%status==0) error stop 'Uncorrected zero ratio accepted'
        a=table2x2(t,alpha=1.0_dp)
        if (a%status==0) error stop 'Invalid alpha accepted'
        bad=ieee_value(0.0_dp,ieee_quiet_nan)
        t(1,1)=bad
        a=table2x2(t)
        if (a%status==0) error stop 'NaN accepted'
        s=0.0_dp
        s(:,:,1)=reshape([5.0_dp,10.0_dp,10.0_dp,20.0_dp],[2,2])
        s(:,:,2)=s(:,:,1)
        b=stratified_table(s)
        if (b%status/=0) error stop 'Pooled OR=1 boundary should be supported'
        call check('odds=1 boundary',[b%oddsratio_pooled,b%equal_odds_statistic], &
            [1.0_dp,0.0_dp],1.0e-10_dp)
        s(1,1,1)=-1.0_dp
        b=stratified_table(s)
        if (b%status==0) error stop 'Negative stratum accepted'
        t=0.0_dp
        c=mcnemar(t)
        if (c%status==0) error stop 'No discordances not caught'
        t(1,2)=1.5_dp
        c=mcnemar(t)
        if (c%status==0) error stop 'Fractional exact McNemar accepted'
        y=0.0_dp
        c=cochrans_q(y)
        if (c%status==0) error stop 'Constant data accepted for Cochran Q'
        y(2,1)=2.0_dp
        c=cochrans_q(y)
        if (c%status==0) error stop 'Nonbinary response accepted'
        t=reshape([1.0_dp,0.0_dp,0.0_dp,1.0_dp],[2,2])
        c=squaretable_homogeneity(t,shift_zeros=.false.)
        if (c%status==0) error stop 'Singular marginal covariance accepted'
        c=squaretable_symmetry(reshape([1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp],[2,3]))
        if (c%status==0) error stop 'Non-square table accepted'
        print '(A)', 'Input-validation and odds=1 boundary tests: passed'
    end subroutine test_validation
end program test_contingency_tables
