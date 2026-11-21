! SPDX-License-Identifier: MIT
program test_anova_compare
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : ols, wls, regression_results, anova_lm, &
        anova_lm_compare, anova_lm_compare_results
    implicit none
    integer, parameter :: dp=real64
    integer :: unit, ios, ncases, case_no, nmodels, n, k, m, i, row, nfail, nchecks
    integer :: number_expected
    real(dp), allocatable :: y(:), x(:,:)
    real(dp) :: chosen_scale, expected(6), error, max_error
    character(len=300) :: path
    type(regression_results), allocatable :: fits(:)
    type(anova_lm_compare_results) :: out, direct
    nfail=0
    nchecks=0
    max_error=0.0_dp
    path='test/fixtures/anova_compare_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open anova compare reference fixture'
    read(unit,'(a)') path
    read(unit,*) ncases
    do case_no=1,ncases
        read(unit,*) nmodels,n,chosen_scale
        allocate(fits(nmodels),y(n))
        read(unit,*) y
        do m=1,nmodels
            read(unit,*) k
            allocate(x(n,k))
            do i=1,n
                read(unit,*) x(i,:)
            end do
            fits(m)=ols(y,x)
            if (fits(m)%status/=0) then
                print '(a,i0,a,i0,2a)', 'OLS failed case ',case_no,' model ',m,': ',trim(fits(m)%message)
                nfail=nfail+1
            end if
            deallocate(x)
        end do
        if (chosen_scale>0.0_dp) then
            out=anova_lm(fits,scale=chosen_scale)
        else
            out=anova_lm(fits)
        end if
        if (out%status/=0) then
            print '(a,i0,2a)', 'ANOVA compare failed case ',case_no,': ',trim(out%message)
            nfail=nfail+1
        else
            number_expected=nmodels
            nchecks=nchecks+1
            if (out%nmodels/=number_expected .or. out%nobs/=n) nfail=nfail+1
            if (chosen_scale>0.0_dp) then
                call cmp(out%scale,chosen_scale,'scale',case_no,0)
            else
                call cmp(out%scale,fits(nmodels)%scale,'scale',case_no,0)
            end if
        end if
        do row=1,nmodels
            read(unit,*) expected
            if (out%status/=0) cycle
            call cmp(real(out%df_resid(row),dp),expected(1),'df_resid',case_no,row)
            call cmp(out%ssr(row),expected(2),'ssr',case_no,row)
            if (row==1) then
                nchecks=nchecks+1
                if (out%df_diff(1)/=0.0_dp .or. &
                    .not.ieee_is_nan(out%ss_diff(1)) .or. &
                    .not.ieee_is_nan(out%f_value(1)) .or. &
                    .not.ieee_is_nan(out%p_value(1))) then
                    print '(a,i0)','First row incorrect case ',case_no
                    nfail=nfail+1
                end if
            else
                call cmp(out%df_diff(row),expected(3),'df_diff',case_no,row)
                call cmp(out%ss_diff(row),expected(4),'ss_diff',case_no,row)
                call cmp(out%f_value(row),expected(5),'F',case_no,row)
                call cmp(out%p_value(row),expected(6),'p',case_no,row)
            end if
        end do
        if (case_no==1 .and. out%status==0) then
            if (chosen_scale>0.0_dp) then
                direct=anova_lm_compare(fits,scale=chosen_scale)
            else
                direct=anova_lm_compare(fits)
            end if
            nchecks=nchecks+1
            if (direct%status/=0 .or. any(direct%ssr/=out%ssr)) nfail=nfail+1
        end if
        deallocate(fits,y)
    end do
    close(unit)
    call invalid_tests()
    print '(a,i0,a,i0,a,i0,a,es14.6)', 'Nested ANOVA tables=',ncases,' checks=',nchecks, &
        ' failures=',nfail,' max scaled error=',max_error
    if (nfail/=0) error stop 'Nested ANOVA verification FAILED'
    print '(a)','Nested ANOVA verification PASSED'
contains
    subroutine cmp(actual,reference,name,table_number,row_number)
        real(dp), intent(in) :: actual             !! computed number
        real(dp), intent(in) :: reference          !! Python statsmodels reference
        character(len=*), intent(in) :: name       !! number label
        integer, intent(in) :: table_number       !! fixture table number
        integer, intent(in) :: row_number         !! model row number
        nchecks=nchecks+1
        if (.not. ieee_is_finite(actual)) then
            if (nfail<12) print '(a,i0,1x,a)','Not finite case ',table_number,name
            nfail=nfail+1
            return
        end if
        error=abs(actual-reference)/max(1.0_dp,abs(reference))
        max_error=max(max_error,error)
        if (error>3.0e-7_dp) then
            if (nfail<12) print '(a,i0,a,i0,1x,a,2(1x,es23.13))', &
                'Diff case ',table_number,' model ',row_number,name,actual,reference
            nfail=nfail+1
        end if
    end subroutine cmp

    subroutine invalid_tests()
        real(dp) :: response(32), shifted(32), a(32), b(32), c(32), &
            small(32,2), bigger(32,3), different(32,3), redundant(32,4), w(32)
        type(regression_results) :: models(2), one(1)
        integer :: j
        do j=1,32
            a(j)=sin(real(j,dp))
            b(j)=cos(0.51_dp*real(j,dp))
            c(j)=sin(0.36_dp*real(j,dp))
            response(j)=2.0_dp+0.4_dp*a(j)+0.7_dp*b(j)+0.3_dp*c(j)+0.2_dp*sin(2.3_dp*real(j,dp))
        end do
        small(:,1)=1.0_dp
        small(:,2)=a
        bigger(:,1)=1.0_dp
        bigger(:,2)=a
        bigger(:,3)=b
        different(:,1)=1.0_dp
        different(:,2)=b
        different(:,3)=c
        models(1)=ols(response,small)
        models(2)=ols(response,bigger)
        out=anova_lm(models)
        call accepted('nested baseline')
        ! A change of basis (including adding a multiple of the intercept)
        ! must not trigger a false non-nested error.
        bigger(:,2)=2.3_dp*a+1.4_dp
        models(2)=ols(response,bigger)
        out=anova_lm(models)
        call accepted('reparameterized larger model')
        redundant(:,1)=1.0_dp
        redundant(:,2)=a
        redundant(:,3)=a
        redundant(:,4)=b
        models(2)=ols(response,redundant)
        out=anova_lm(models)
        call accepted('rank-deficient larger matrix')
        one(1)=models(1)
        out=anova_lm(one)
        call rejected('one model only')
        models(2)=ols(response,different)
        out=anova_lm(models)
        call rejected('not nested')
        if (out%status/=2) nfail=nfail+1
        models(2)=ols(response(1:31),bigger(1:31,:))
        out=anova_lm(models)
        call rejected('different sample size')
        shifted=response+0.15_dp
        models(2)=ols(shifted,bigger)
        out=anova_lm(models)
        call rejected('different responses')
        models(2)=ols(response,bigger)
        models(1)=models(2)
        out=anova_lm(models)
        call rejected('same ranks')
        models(1)=ols(response,small)
        out=anova_lm(models,scale=-1.0_dp)
        call rejected('nonpositive scale')
        w=[(1.0_dp+real(j,dp)/10.0_dp,j=1,32)]
        models(2)=wls(response,bigger,w)
        out=anova_lm(models)
        call rejected('weighted regression')
    end subroutine invalid_tests

    subroutine accepted(name)
        character(len=*), intent(in) :: name !! validation case
        nchecks=nchecks+1
        if (out%status/=0) then
            print '(2a,2a)','Unexpected error: ',name,' : ',trim(out%message)
            nfail=nfail+1
        end if
    end subroutine accepted

    subroutine rejected(name)
        character(len=*), intent(in) :: name !! invalid case
        nchecks=nchecks+1
        if (out%status==0) then
            print '(2a)','Expected rejection: ',name
            nfail=nfail+1
        end if
    end subroutine rejected
end program test_anova_compare
