! SPDX-License-Identifier: MIT
program test_anova_lm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : anova_lm, anova_lm_results
    implicit none
    integer, parameter :: dp=real64
    integer :: iu, ios, ncases, icase, n, k, nt, typ, cov_id, nr, row, j, i
    integer :: nchecks, nfail, expected_id
    integer, allocatable :: column_term(:),mask(:)
    real(dp), allocatable :: x(:,:), y(:)
    real(dp) :: df, ss, fs, pv, dfr, ssr, mse, worst
    character(len=300) :: path
    character(len=12) :: cov
    type(anova_lm_results) :: out
    nfail=0
    nchecks=0
    worst=0.0_dp
    path='test/fixtures/anova_lm_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=iu,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open anova_lm reference fixture'
    read(iu,'(a)') path
    read(iu,*) ncases
    do icase=1,ncases
        read(iu,*) n,k,nt,typ,cov_id
        allocate(x(n,k),y(n),column_term(k),mask(nt))
        read(iu,*) mask
        read(iu,*) column_term
        do i=1,n
            read(iu,*) y(i),x(i,:)
        end do
        select case(cov_id)
        case(0)
            cov='nonrobust'
        case(1)
            cov='HC0'
        case(2)
            cov='HC1'
        case(3)
            cov='HC2'
        case(4)
            cov='HC3'
        case default
            error stop 'Invalid fixture covariance code'
        end select
        out=anova_lm(y,x,column_term,typ=typ,term_factor_mask=mask,cov_type=cov)
        if (out%status/=0) then
            print '(a,i0,2a)','FAIL case ',icase,' status: ',trim(out%message)
            nfail=nfail+1
        end if
        read(iu,*) nr
        if (out%status==0) then
            if (size(out%term_id)/=nr) then
                print '(a,i0,a,2i0)','FAIL case ',icase,' wrong number of terms ',size(out%term_id),nr
                nfail=nfail+1
            end if
        end if
        do row=1,nr
            read(iu,*) expected_id,df,ss,fs,pv
            if (out%status/=0) cycle
            if (row>size(out%term_id)) cycle
            nchecks=nchecks+1
            if (out%term_id(row)/=expected_id) then
                print '(a,3i0)','FAIL term ID ',icase,row,expected_id
                nfail=nfail+1
            end if
            call cmp(out%df(row),df,'df',icase,row)
            call cmp(out%sum_sq(row),ss,'ss',icase,row)
            call cmp(out%f_value(row),fs,'F',icase,row)
            call cmp(out%p_value(row),pv,'p',icase,row)
        end do
        read(iu,*) dfr,ssr,mse
        if (out%status==0) then
            call cmp(real(out%df_resid,dp),dfr,'df_resid',icase,0)
            call cmp(out%ss_resid,ssr,'ss_resid',icase,0)
            call cmp(out%mse_resid,mse,'mse',icase,0)
        end if
        deallocate(x,y,column_term,mask)
    end do
    close(iu)
    call invalid_tests()
    print '(a,i0,a,i0,a,i0,a,es14.6)', 'ANOVA_LM tables=',ncases,' checks=',nchecks, &
        ' failures=',nfail,' max scaled error=',worst
    if (nfail/=0) error stop 'ANOVA_LM validation FAILED'
    print *, 'ANOVA_LM validation PASSED'
contains
    subroutine cmp(actual,expected,name,case_no,row_no)
        real(dp), intent(in) :: actual,expected !! numeric comparison
        character(len=*), intent(in) :: name !! labeled quantity
        integer, intent(in) :: case_no,row_no !! dataset and table row
        real(dp) :: diff
        nchecks=nchecks+1
        if (.not. ieee_is_finite(actual) .or. .not. ieee_is_finite(expected)) then
            print '(a,i0,a,i0,1x,a)','NONFINITE ',case_no,' row ',row_no,name
            nfail=nfail+1
            return
        end if
        diff=abs(actual-expected)/max(1.0_dp,abs(expected))
        worst=max(worst,diff)
        if (diff>3.0e-7_dp) then
            if (nfail<15) print '(a,i0,a,i0,1x,a,2(1x,es22.12))', &
                'DIFF case ',case_no,' row ',row_no,name,actual,expected
            nfail=nfail+1
        end if
    end subroutine cmp
    subroutine invalid_tests()
        real(dp) :: yy(6), xx(6,2)
        integer :: ct(2),mask2(2)
        yy=[1.0_dp,2.0_dp,4.0_dp,2.0_dp,3.0_dp,2.7_dp]
        xx(:,1)=1.0_dp
        xx(:,2)=[-1.0_dp,1.0_dp,1.0_dp,-1.0_dp,1.0_dp,-1.0_dp]
        ct=[0,1]
        mask2=[1,2]
        out=anova_lm(yy,xx,ct,typ=2)
        call rejected('Missing Type II masks')
        out=anova_lm(yy,xx,[0,2])
        call rejected('Missing term number')
        out=anova_lm(yy,xx,[0,-1])
        call rejected('Negative column term')
        out=anova_lm(yy,xx,ct,typ=4)
        call rejected('Invalid ANOVA type')
        out=anova_lm(yy(:5),xx,ct)
        call rejected('Response length mismatch')
        out=anova_lm(yy,xx,ct,typ=2,term_factor_mask=[1,1])
        call rejected('Incorrect mask length')
        out=anova_lm(yy,xx,ct,typ=2,term_factor_mask=[0])
        call rejected('Zero factor mask')
        out=anova_lm(yy,xx,[1,1],typ=1,term_names=['one','two'])
        call rejected('Incorrect term name length')
        out=anova_lm(yy,xx,ct,cov_type='HAC')
        call rejected('Unsupported covariance')
        xx(:,2)=1.0_dp
        out=anova_lm(yy,xx,ct)
        call rejected('Rank deficiency')
    end subroutine invalid_tests
    subroutine rejected(name)
        character(len=*), intent(in) :: name !! error check label
        nchecks=nchecks+1
        if (out%status==0) then
            print '(2a)','Expected error: ',name
            nfail=nfail+1
        end if
    end subroutine rejected
end program test_anova_lm
