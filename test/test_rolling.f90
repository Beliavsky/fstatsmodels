! SPDX-License-Identifier: MIT
program test_rolling
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_rolling, only : rolling_ols_fit, rolling_wls_fit, rolling_results
    use statsmodels_regression, only : regression_results, ols, wls
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: sentinel=-9.9e299_dp
    integer :: iu, ncase, ic, mode, n, k, window, mn, mis, expn, cv, ut, f, comparisons, passed, j
    integer, allocatable :: nobs_ref(:)
    real(dp), allocatable :: y(:), x(:,:), w(:), ref2(:,:), ref3(:,:,:), ref1(:)
    real(dp), allocatable :: ci(:,:,:), ref3_ci(:,:,:)
    real(dp) :: nan, maxerr
    type(rolling_results) :: fit, slim
    character(len=12) :: missing, covtype
    character(len=12), parameter :: missing_names(3) = [character(len=12) :: 'drop','skip','raise']
    character(len=12), parameter :: cov_names(3) = [character(len=12) :: 'nonrobust','HC0','HCCM']
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    f=0
    comparisons=0
    passed=0
    maxerr=0.0_dp
    open(newunit=iu,file='test/fixtures/rolling_reference.dat',status='old',action='read')
    read(iu,*) ncase
    do ic=1,ncase
        read(iu,*) mode,n,k,window,mn,mis,expn,cv,ut
        missing=missing_names(mis+1)
        covtype=cov_names(cv+1)
        allocate(y(n), x(n,k), nobs_ref(n), w(n))
        read(iu,*) y
        read(iu,*) x
        if (mode==1) read(iu,*) w
        where (y==sentinel) y=nan
        where (x==sentinel) x=nan
        if (mode==1) then
            where (w==sentinel) w=nan
            fit=rolling_wls_fit(y,x,w,window,min_nobs=mn,missing=trim(missing), &
                expanding=expn==1,cov_type=trim(covtype),use_t=ut==1)
        else
            fit=rolling_ols_fit(y,x,window,min_nobs=mn,missing=trim(missing), &
                expanding=expn==1,cov_type=trim(covtype),use_t=ut==1)
        end if
        call check(fit%status==0,'fit status')
        call check(all(shape(fit%params)==[n,k]),'parameters dimensions')
        call check(all(shape(fit%cov_params)==[n,k,k]),'covariance dimensions')
        call check(fit%window==window .and. fit%min_nobs==mn,'window metadata')
        read(iu,*) nobs_ref
        call check(all(fit%nobs==nobs_ref),'nobs path')
        allocate(ref2(n,k),ref3(n,k,k),ref1(n))
        read(iu,*) ref2
        call check2('parameters',fit%params,ref2)
        read(iu,*) ref2
        call check2('bse',fit%bse,ref2)
        read(iu,*) ref2
        call check2('pvalues',fit%pvalues,ref2)
        read(iu,*) ref2
        call check2('tvalues',fit%tvalues,ref2)
        read(iu,*) ref3
        call check3('cov_params',fit%cov_params,ref3)
        read(iu,*) ref1
        call check1('rsquared',fit%rsquared,ref1)
        read(iu,*) ref1
        call check1('rsquared_adj',fit%rsquared_adj,ref1)
        read(iu,*) ref1
        call check1('ssr',fit%ssr,ref1)
        read(iu,*) ref1
        call check1('mse_resid',fit%scale,ref1)
        read(iu,*) ref1
        call check1('llf',fit%llf,ref1)
        read(iu,*) ref1
        call check1('aic',fit%aic,ref1)
        read(iu,*) ref1
        call check1('bic',fit%bic,ref1)
        read(iu,*) ref1
        call check1('fvalue',fit%fvalue,ref1)
        read(iu,*) ref1
        call check1('f_pvalue',fit%f_pvalue,ref1)
        allocate(ci(n,2,k))
        ci=fit%conf_int()
        allocate(ref3_ci(n,2,k))
        read(iu,*) ref3_ci
        call check3('conf_int',ci,ref3_ci)
        deallocate(ref3_ci)
        deallocate(ci)
        if (mode==0 .and. ic<=4) then
            slim=rolling_ols_fit(y,x,window,min_nobs=mn,missing=trim(missing), &
                expanding=expn==1,cov_type=trim(covtype),use_t=ut==1,params_only=.true.)
            call check(slim%status==0,'params_only status')
            call check2('params_only',slim%params,fit%params)
            call check(all(slim%nobs==fit%nobs),'params_only counts')
        end if
        passed=passed+1
        deallocate(y,x,w,nobs_ref,ref1,ref2,ref3)
    end do
    close(iu)
    call check_missing_windows()
    ! Invalid configurations must not abort execution.
    block
        real(dp) :: yt(8),xt(8,2),wt(8)
        yt=[(real(j,dp),j=1,8)]
        xt(:,1)=1.0_dp
        xt(:,2)=yt
        wt=1.0_dp
        fit=rolling_ols_fit(yt,xt,window=2)
        call check(fit%status/=0,'window <= k')
        fit=rolling_ols_fit(yt,xt,window=7,min_nobs=8)
        call check(fit%status/=0,'min_nobs > window')
        fit=rolling_ols_fit(yt,xt,window=7,missing='invalid')
        call check(fit%status/=0,'invalid missing choice')
        fit=rolling_ols_fit(yt,xt,window=7,cov_type='bogus')
        call check(fit%status/=0,'invalid covariance type')
        yt(4)=nan
        fit=rolling_ols_fit(yt,xt,window=7,missing='raise')
        call check(fit%status/=0,'raise on NaN')
        wt(1)=-1.0_dp
        fit=rolling_wls_fit(yt,xt,wt,window=7)
        call check(fit%status/=0,'negative weights')
    end block
    print '(a,i0,a,i0,a,i0,a,es13.5)', 'Rolling cases ',passed, &
        '; comparisons ',comparisons,'; failures ',f,'; max scaled err ',maxerr
    if (f/=0 .or. passed/=ncase) error stop 'Rolling reference test failed'
contains
    subroutine check_missing_windows()
        !! Test skip/drop against *fresh window refits*. The Python rolling
        !! incremental update can use stale sufficient statistics after a
        !! skipped missing-data window, especially with expanding=.true.
        integer, parameter :: ni=26,ki=2,wi=8
        real(dp) :: ylocal(ni),xlocal(ni,ki),wlocal(ni), nanloc
        real(dp), allocatable :: xuse(:,:), yuse(:), wuse(:)
        integer :: i, j, lo, nvalid, count_rows
        type(rolling_results) :: skip_fit, drop_fit, w_fit
        type(regression_results) :: expected
        nanloc=ieee_value(0.0_dp,ieee_quiet_nan)
        do i=1,ni
            xlocal(i,1)=1.0_dp
            xlocal(i,2)=sin(real(i,dp)*0.23_dp)+0.02_dp*real(i,dp)
            ylocal(i)=1.2_dp+0.7_dp*xlocal(i,2)+0.2_dp*cos(0.7_dp*real(i,dp))
            wlocal(i)=0.8_dp+0.08_dp*real(mod(i,9),dp)
        end do
        ylocal(4)=nanloc
        xlocal(16,2)=nanloc
        skip_fit=rolling_ols_fit(ylocal,xlocal,wi,min_nobs=ki+2, &
            expanding=.true.,missing='skip')
        drop_fit=rolling_ols_fit(ylocal,xlocal,wi,min_nobs=ki+2, &
            expanding=.true.,missing='drop')
        w_fit=rolling_wls_fit(ylocal,xlocal,wlocal,wi,min_nobs=ki+2, &
            expanding=.true.,missing='drop')
        call check(skip_fit%status==0,'missing: skip status')
        call check(drop_fit%status==0,'missing: drop status')
        call check(w_fit%status==0,'missing: WLS status')
        do i=ki+2,ni
            lo=max(1,i-wi+1)
            nvalid=count(ieee_is_finite(ylocal(lo:i)) .and. &
                ieee_is_finite(xlocal(lo:i,2)))
            if (nvalid/=(i-lo+1)) then
                call check(skip_fit%nobs(i)==0,'skip must leave missing window NaN')
                call check(.not.ieee_is_finite(skip_fit%params(i,1)), &
                    'skip coefficient must be NaN')
            else
                call check(skip_fit%nobs(i)==nvalid,'skip must resume on first clean window')
            end if
            if (nvalid<=ki) cycle
            allocate(yuse(nvalid),xuse(nvalid,ki),wuse(nvalid))
            count_rows=0
            do j=lo,i
                if (.not.ieee_is_finite(ylocal(j))) cycle
                if (.not.ieee_is_finite(xlocal(j,2))) cycle
                count_rows=count_rows+1
                yuse(count_rows)=ylocal(j)
                xuse(count_rows,:)=xlocal(j,:)
                wuse(count_rows)=wlocal(j)
            end do
            expected=ols(yuse,xuse,use_t=.false.)
            if (nvalid>=ki+2) then
                call check(drop_fit%nobs(i)==nvalid,'drop count agrees with window')
                call check2('drop independent OLS',reshape(drop_fit%params(i,:),[1,ki]), &
                    reshape(expected%params,[1,ki]))
                expected=wls(yuse,xuse,wuse,use_t=.false.)
                call check2('drop independent WLS',reshape(w_fit%params(i,:),[1,ki]), &
                    reshape(expected%params,[1,ki]))
            end if
            deallocate(yuse,xuse,wuse)
        end do
        xlocal(:,2)=xlocal(:,1)
        ylocal(4)=0.0_dp
        skip_fit=rolling_ols_fit(ylocal,xlocal,wi,missing='drop')
        call check(skip_fit%status==2,'all singular windows give diagnostics')
        call check(all(skip_fit%nobs==0),'all singular windows unestimated')
    end subroutine check_missing_windows
    subroutine check(ok,desc)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: desc
        if (.not.ok) then
            f=f+1
            if (f<=25) print '(a,i0,a,a)', 'Case ',ic,': ',desc
        end if
    end subroutine check
    subroutine checkval(desc,actual,expected)
        character(len=*),intent(in) :: desc
        real(dp), intent(in) :: actual,expected
        real(dp) :: err
        comparisons=comparisons+1
        if (.not.ieee_is_finite(expected) .or. expected==sentinel) then
            if (ieee_is_finite(actual)) then
                f=f+1
                if (f<=25) print '(a,i0,a,a,a,es15.7)', 'Case ',ic,': ',desc,' unexpected finite ',actual
            end if
            return
        end if
        if (.not.ieee_is_finite(actual)) then
            f=f+1
            if (f<=25) print '(a,i0,a,a)', 'Case ',ic,': ',desc
            return
        end if
        err=abs(actual-expected)/max(1.0_dp,abs(actual),abs(expected))
        maxerr=max(maxerr,err)
        if (err>3.0e-7_dp) then
            f=f+1
            if (f<=25) print '(a,i0,a,a,3es16.6)', 'Mismatch case ',ic,': ',desc,actual,expected,err
        end if
    end subroutine checkval
    subroutine check1(desc,actual,expected)
        character(len=*),intent(in) :: desc
        real(dp),intent(in) :: actual(:),expected(:)
        integer :: i
        do i=1,size(actual)
            call checkval(desc,actual(i),expected(i))
        end do
    end subroutine check1
    subroutine check2(desc,actual,expected)
        character(len=*),intent(in) :: desc
        real(dp),intent(in) :: actual(:,:),expected(:,:)
        integer :: i,j
        do j=1,size(actual,2)
            do i=1,size(actual,1)
                call checkval(desc,actual(i,j),expected(i,j))
            end do
        end do
    end subroutine check2
    subroutine check3(desc,actual,expected)
        character(len=*),intent(in) :: desc
        real(dp),intent(in) :: actual(:,:,:),expected(:,:,:)
        integer :: i,j,l
        do l=1,size(actual,3)
            do j=1,size(actual,2)
                do i=1,size(actual,1)
                    call checkval(desc,actual(i,j,l),expected(i,j,l))
                end do
            end do
        end do
    end subroutine check3
end program test_rolling
