! SPDX-License-Identifier: MIT
program test_oneway
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels_oneway
    implicit none
    integer, parameter :: dp=real64
    integer :: nfail,ncases
    real(dp) :: max_error
    nfail=0
    ncases=0
    max_error=0.0_dp
    call check_generic()
    call check_data()
    call check_equivalence()
    call check_power()
    call check_equivalence_data()
    call check_invalid()
    print '(a,i0,a,i0,a,es12.4)', 'ONEWAY cases=',ncases,' failed=',nfail,' max scaled error=',max_error
    if (nfail/=0 .or. ncases/=1110) error stop 'ONEWAY reference validation FAILED'
    print *, 'ONEWAY reference validation PASSED'
contains
    subroutine compare(a,b,where)
        real(dp), intent(in) :: a,b           !! Actual / expected value
        character(len=*), intent(in) :: where !! Diagnostic label
        real(dp) :: err
        if (.not.ieee_is_finite(a) .or. .not.ieee_is_finite(b)) then
            nfail=nfail+1
            if (nfail<=15) print '(2a)', 'NONFINITE ',where
            return
        end if
        err=abs(a-b)/max(1.0_dp,abs(b))
        max_error=max(max_error,err)
        if (err>2.0e-8_dp) then
            nfail=nfail+1
            if (nfail<=15) print '(a,1x,a,2es21.10)', 'ERROR',where,a,b
        end if
    end subroutine compare

    subroutine check_anova_result(a,stat,pval,df1,df2,pv2,where)
        type(oneway_anova_results), intent(in) :: a   !! Fitted ANOVA
        real(dp), intent(in) :: stat,pval,df1,df2,pv2 !! Expected results
        character(len=*), intent(in) :: where         !! Test family
        if (a%status/=0) then
            nfail=nfail+1
            if (nfail<=15) print '(3a)', 'ANOVA invalid ',where,trim(a%message)
            return
        end if
        call compare(a%statistic,stat,where//' F')
        call compare(a%pvalue,pval,where//' p')
        call compare(a%df_num,df1,where//' df_num')
        call compare(a%df_denom,df2,where//' df_denom')
        call compare(a%pvalue2,pv2,where//' pvalue2')
    end subroutine check_anova_result

    subroutine check_equiv_result(a,pval,crit,eff,crit_eff,power_zero,reject,where)
        type(oneway_equivalence_results), intent(in) :: a  !! Equivalence-test results
        real(dp), intent(in) :: pval,crit,eff,crit_eff,power_zero !! Expected values
        integer, intent(in) :: reject                        !! Expected rejection flag
        character(len=*), intent(in) :: where               !! Diagnostics label
        if (a%status/=0) then
            nfail=nfail+1
            if (nfail<=15) print '(3a)', 'EQUIV invalid ',where,trim(a%message)
            return
        end if
        call compare(a%pvalue,pval,where//' p')
        call compare(a%critical_f,crit,where//' crit')
        call compare(a%effectsize,eff,where//' eff')
        call compare(a%critical_effectsize,crit_eff,where//' crit_eff')
        call compare(a%power_zero,power_zero,where//' power_zero')
        if (a%reject .neqv. (reject==1)) then
            nfail=nfail+1
            if (nfail<=15) print '(2a)', 'REJECT mismatch ',where
        end if
    end subroutine check_equiv_result

    subroutine check_generic()
        integer :: iu,ios,k,correct
        character(len=9000) :: line
        character(len=24) :: mode
        real(dp), allocatable :: means(:),vv(:),nn(:)
        real(dp) :: stat,pval,df1,df2,pv2,eff
        type(oneway_anova_results) :: a
        open(newunit=iu,file='test/fixtures/oneway_generic_reference.txt',status='old')
        read(iu,'(a)') line
        do
            read(iu,'(a)',iostat=ios) line
            if (ios<0) exit
            if (ios/=0) error stop 'Failed to read generic fixture'
            read(line,*) mode,correct,k
            allocate(means(k),vv(k),nn(k))
            read(line,*) mode,correct,k,means,vv,nn,stat,pval,df1,df2,pv2,eff
            a=anova_generic(means,vv,nn,trim(mode),correct==1)
            call check_anova_result(a,stat,pval,df1,df2,pv2,'generic')
            call compare(effectsize_oneway(means,vv,nn,trim(mode)),eff,'effectsize')
            ncases=ncases+1
            deallocate(means,vv,nn)
        end do
        close(iu)
    end subroutine check_generic

    subroutine check_data()
        integer :: iu,ios,n
        character(len=12000) :: line
        character(len=24) :: kind,mode,center,trans
        integer, allocatable :: grp(:)
        real(dp), allocatable :: x(:)
        real(dp) :: cf,af,stat,pval,df1,df2,pv2
        type(oneway_anova_results) :: a
        open(newunit=iu,file='test/fixtures/oneway_data_reference.txt',status='old')
        read(iu,'(a)') line
        do
            read(iu,'(a)',iostat=ios) line
            if (ios<0) exit
            if (ios/=0) error stop 'Failed to read raw fixture'
            read(line,*) kind,mode,center,trans,cf,af,n
            allocate(x(n),grp(n))
            read(line,*) kind,mode,center,trans,cf,af,n,x,grp,stat,pval,df1,df2,pv2
            if (kind=='A') then
                a=anova_oneway(x,grp,trim(mode),trim_frac=af)
            else
                a=test_scale_oneway(x,grp,trim(mode),trim(center),trim(trans),cf,af)
            end if
            call check_anova_result(a,stat,pval,df1,df2,pv2,'raw '//kind)
            ncases=ncases+1
            deallocate(x,grp)
        end do
        close(iu)
    end subroutine check_data

    subroutine check_equivalence()
        integer :: iu,ios,k,reject
        character(len=9000) :: line
        character(len=24) :: margin_type
        real(dp), allocatable :: nn(:)
        real(dp) :: margin,alpha,stat,df1,df2,pv,crit,eff,ce,pzero
        type(oneway_equivalence_results) :: a
        open(newunit=iu,file='test/fixtures/oneway_equivalence_reference.txt',status='old')
        read(iu,'(a)') line
        do
            read(iu,'(a)',iostat=ios) line
            if (ios<0) exit
            if (ios/=0) error stop 'Failed to read equivalence fixture'
            read(line,*) margin_type,k
            allocate(nn(k))
            read(line,*) margin_type,k,margin,alpha,nn,stat,df1,df2,pv,crit,eff,ce,pzero,reject
            a=equivalence_oneway_generic(stat,k,nn,margin,df1,df2,alpha,trim(margin_type))
            call check_equiv_result(a,pv,crit,eff,ce,pzero,reject,'equiv generic')
            ncases=ncases+1
            deallocate(nn)
        end do
        close(iu)
    end subroutine check_equivalence

    subroutine check_power()
        integer :: iu,ios,k
        character(len=9000) :: line
        character(len=24) :: margin_type
        real(dp) :: margin,alpha,alt,nt,df1,df2,p
        open(newunit=iu,file='test/fixtures/oneway_power_reference.txt',status='old')
        read(iu,'(a)') line
        do
            read(iu,'(a)',iostat=ios) line
            if (ios<0) exit
            if (ios/=0) error stop 'Failed to read power fixture'
            read(line,*) margin_type,alt,margin,nt,k,alpha,df1,df2,p
            call compare(power_equivalence_oneway(alt,margin,nt,k,alpha,trim(margin_type),df1,df2),p, &
                         'equivalence power')
            ncases=ncases+1
        end do
        close(iu)
    end subroutine check_power

    subroutine check_equivalence_data()
        integer :: iu,ios,n,reject
        character(len=12000) :: line
        character(len=24) :: kind,mode,center,trans,margin_type
        integer, allocatable :: grp(:)
        real(dp), allocatable :: x(:)
        real(dp) :: cf,af,margin,alpha,pv,crit,eff,ce,pzero
        type(oneway_equivalence_results) :: a
        open(newunit=iu,file='test/fixtures/oneway_equivalence_data_reference.txt',status='old')
        read(iu,'(a)') line
        do
            read(iu,'(a)',iostat=ios) line
            if (ios<0) exit
            if (ios/=0) error stop 'Failed to read equivalence data fixture'
            read(line,*) kind,mode,center,trans,cf,af,margin_type,margin,alpha,n
            allocate(x(n),grp(n))
            read(line,*) kind,mode,center,trans,cf,af,margin_type,margin,alpha,n, &
                         x,grp,pv,crit,eff,ce,pzero,reject
            if (kind=='E') then
                a=equivalence_oneway(x,grp,margin,trim(mode),trim_frac=af,alpha=alpha,margin_type=trim(margin_type))
            else
                a=equivalence_scale_oneway(x,grp,margin,trim(mode),trim(center),trim(trans),cf,af,alpha)
            end if
            call check_equiv_result(a,pv,crit,eff,ce,pzero,reject,'equiv raw '//kind)
            ncases=ncases+1
            deallocate(x,grp)
        end do
        close(iu)
    end subroutine check_equivalence_data

    subroutine check_invalid()
        type(oneway_anova_results) :: a
        type(oneway_equivalence_results) :: e
        real(dp) :: m(2),v(2),n(2),dat(6),matrix(3,2)
        integer :: groups(6)
        m=[1.0_dp,2.0_dp]
        v=[1.0_dp,1.0_dp]
        n=[5.0_dp,5.0_dp]
        a=anova_generic(m,v,n,'unknown')
        if (a%status==0) nfail=nfail+1
        a=anova_generic(m,v,[1.0_dp,5.0_dp])
        if (a%status==0) nfail=nfail+1
        a=anova_generic(m,[0.0_dp,1.0_dp],n)
        if (a%status==0) nfail=nfail+1
        dat=[1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp]
        groups=[1,1,1,2,2,2]
        a=anova_oneway(dat,groups,trim_frac=0.5_dp)
        if (a%status==0) nfail=nfail+1
        a=anova_oneway(dat,groups,trim_frac=0.49_dp)
        if (a%status==0) nfail=nfail+1
        a=test_scale_oneway(dat,groups,transform='unknown')
        if (a%status==0) nfail=nfail+1
        e=equivalence_oneway(dat,groups,0.1_dp,margin_type='unknown')
        if (e%status==0) nfail=nfail+1
        e=equivalence_oneway(dat,groups,-0.1_dp)
        if (e%status==0) nfail=nfail+1
        if (.not.ieee_is_nan(power_equivalence_oneway(-0.2_dp,0.1_dp,60.0_dp,3))) nfail=nfail+1
        matrix(:,1)=[1.0_dp,2.0_dp,3.0_dp]
        matrix(:,2)=[4.0_dp,5.0_dp,6.0_dp]
        a=anova_oneway_matrix(matrix,[3,3],use_var='equal')
        if (a%status/=0) nfail=nfail+1
        if (a%status==0) then
            e=equivalence_oneway(dat,groups,0.3_dp,use_var='equal')
            if (e%status/=0) nfail=nfail+1
            call compare(a%statistic,13.5_dp,'matrix F')
        end if
    end subroutine check_invalid
end program test_oneway
