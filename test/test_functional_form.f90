! SPDX-License-Identifier: MIT
program test_functional_form
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : test_fform, fform_statistic, fform_results, ols, regression_results, &
        fform_success, fform_invalid, fform_degenerate, fform_fit_failed, fform_budget
    implicit none
    type(fform_results) :: a,bfit
    character(len=512) :: path
    character(len=40) :: codes
    integer :: u,ns,nb,n,k,mode,cent,b,p,i,j,checks,refits,calls
    real(dp) :: ref(3),maxerr,stat_err,boot_err
    real(dp), parameter :: factors(7)=[0.25_dp,0.5_dp,0.75_dp,1.0_dp,1.5_dp,2.0_dp,4.0_dp]
    real(dp), allocatable :: x(:,:),y(:),h(:),loss(:),draws(:,:),beta(:),fit(:),boot(:)
    integer, allocatable :: seed_before(:),seed_after(:)
    real(dp) :: xe(12,2),ye(12),v(12),uu(12,3),xperm(12,2),rr(12),smallx(4,1)
    path='test/fixtures/functional_form_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ns,nb
    maxerr=0.0_dp; checks=0; refits=0; calls=0
    do i=1,ns
        read(u,*) n,k,mode,cent
        read(u,*) codes
        allocate(x(n,k),y(n),h(k),loss(7))
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) y; read(u,*) h; read(u,*) loss; read(u,*) ref(:2)
        select case(mode)
        case(0)
            a=fform_statistic(y,x,h,trim(codes),center=cent==1)
        case(1)
            a=fform_statistic(y,x,var_type=trim(codes),center=cent==1)
        case(2)
            a=fform_statistic(y,x,var_type=trim(codes),bw_method='cv_ml',cv_factors=factors,center=cent==1)
        end select
        if (a%status/=fform_success) then
            print *, 'Statistic case',i,trim(a%message)
            error stop 'Statistic failed'
        end if
        call check(a%bandwidth,h,'bandwidth')
        if (mode==2) then
            call check(a%cv_scores,loss,'CV grid')
            call check([a%bandwidth_score],[minval(loss)],'CV minimum')
        end if
        call check([a%statistic,a%pvalue],ref(:2),'statistic and asymptotic probability')
        deallocate(x,y,h,loss)
    end do
    stat_err=maxerr
    print '(a,i0,a,es13.5)', 'PASS ',ns,' statistic/bandwidth cases; max scaled error ',stat_err
    maxerr=0.0_dp
    do i=1,nb
        read(u,*) n,k,b,mode,cent,p
        read(u,*) codes
        allocate(x(n,k),y(n),h(k),draws(n,b),beta(p),fit(n),boot(b))
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) y; read(u,*) h
        do j=1,b
            read(u,*) draws(:,j)
        end do
        read(u,*) beta; read(u,*) fit; read(u,*) boot; read(u,*) ref
        if (mode==2) then
            calls=0
            a=test_fform(y,x,h,trim(codes),estimator=estimate_quad,predict=predict_quad, &
                center_bootstrap=cent==1,uniforms=draws)
            if (calls/=b+1) error stop 'Null not refit for every bootstrap sample'
        else
            a=test_fform(y,x,h,trim(codes),add_intercept=mode==0,center_bootstrap=cent==1,uniforms=draws)
        end if
        if (a%status/=fform_success) then
            print *, 'Bootstrap case',i,trim(a%message),a%failed_replication
            error stop 'Bootstrap failed'
        end if
        if (a%nrep/=b) error stop 'Bootstrap count'
        call check(a%params,beta,'null model parameters')
        call check(a%fittedvalues,fit,'null fitted values')
        call check(a%bootstrap_statistics,boot,'refitted bootstrap statistics')
        call check([a%statistic,a%pvalue,a%mc_se],ref,'observed statistic and bootstrap calibration')
        refits=refits+b
        deallocate(x,y,h,draws,beta,fit,boot)
    end do
    close(u)
    boot_err=maxerr
    print '(a,i0,a,i0,a,es13.5)', 'PASS ',nb,' bootstrap cases, ',refits,' refits; max scaled error ',boot_err

    do i=1,12
        xe(i,1)=real(i,dp)/5.0_dp
        xe(i,2)=real(mod(i,3),dp)
        ye(i)=sin(xe(i,1)*2.0_dp)+0.3_dp*xe(i,2)+cos(real(i,dp))
        v(i)=cos(real(i,dp))
    end do
    a=fform_statistic(v,xe,[0.4_dp,0.2_dp],'cu')
    bfit=fform_statistic(v*1.0e150_dp,xe,[0.4_dp,0.2_dp],'cu')
    call check([a%statistic],[bfit%statistic],'response scaling large')
    bfit=fform_statistic(v*1.0e-150_dp,xe,[0.4_dp,0.2_dp],'cu')
    call check([a%statistic],[bfit%statistic],'response scaling small')
    xperm=xe(12:1:-1,:); rr=v(12:1:-1)
    bfit=fform_statistic(rr,xperm,[0.4_dp,0.2_dp],'cu')
    call check([a%statistic],[bfit%statistic],'row permutation')
    xperm=xe; xperm(:,1)=xperm(:,1)*1.0e150_dp
    bfit=fform_statistic(v,xperm,[0.4e150_dp,0.2_dp],'cu')
    call check([a%statistic],[bfit%statistic],'predictor scaling large')
    xperm(:,1)=xe(:,1)*1.0e-150_dp
    bfit=fform_statistic(v,xperm,[0.4e-150_dp,0.2_dp],'cu')
    call check([a%statistic],[bfit%statistic],'predictor scaling small')
    a=fform_statistic(v,xe,var_type='cu',bw_method='cv_ml')
    xperm=xe
    where (xe(:,2)==0.0_dp) xperm(:,2)=234.0_dp
    where (xe(:,2)==1.0_dp) xperm(:,2)=-400.0_dp
    where (xe(:,2)==2.0_dp) xperm(:,2)=37.0_dp
    bfit=fform_statistic(v,xperm,var_type='cu',bw_method='cv_ml')
    call check(a%bandwidth,bfit%bandwidth,'nominal label invariant bandwidth')
    call check([a%statistic],[bfit%statistic],'nominal label invariant statistic')
    call random_seed(size=j); allocate(seed_before(j),seed_after(j))
    call random_seed(get=seed_before)
    a=test_fform(ye,xe,[0.4_dp,0.2_dp],'cu',nboot=19,seed=-17)
    bfit=test_fform(ye,xe,[0.4_dp,0.2_dp],'cu',nboot=19,seed=-17)
    call random_seed(get=seed_after)
    if (a%status/=0 .or. bfit%status/=0) error stop 'Seeded bootstrap failed'
    if (any(seed_before/=seed_after)) error stop 'Global RNG changed'
    if (any(a%bootstrap_statistics/=bfit%bootstrap_statistics)) error stop 'Seed is not reproducible'
    bfit=test_fform(ye,xe,[0.4_dp,0.2_dp],'cu',nboot=0)
    call check([a%statistic,a%asymptotic_pvalue],[bfit%statistic,bfit%pvalue],'asymptotic-only mode')
    if (bfit%nrep/=0 .or. bfit%pvalue_method/='asymptotic') error stop 'Wrong calibration'
    uu=0.25_dp; uu(:,2)=0.9_dp
    calls=0
    bfit=test_fform(ye,xe,[0.4_dp,0.2_dp],'cu',uniforms=uu,estimator=estimate_failure,predict=predict_quad)
    if (bfit%status/=fform_fit_failed .or. bfit%failed_replication/=2) error stop 'Refit failure not reported'
    if (.not.ieee_is_nan(bfit%pvalue)) error stop 'Failed bootstrap p-value reported'
    bfit=fform_statistic(v,xe,[0.4_dp,0.2_dp],'cu',max_pairs=20)
    if (bfit%status/=fform_budget) error stop 'Pair budget not enforced'
    bfit=fform_statistic(v,xe,[0.4_dp,1.0_dp],'cu')
    if (bfit%status/=fform_invalid) error stop 'Invalid unordered bandwidth'
    bfit=fform_statistic(v,xe,[0.4_dp,0.2_dp],'cx')
    if (bfit%status/=fform_invalid) error stop 'Invalid variable type'
    bfit=fform_statistic(v,xe,[0.0_dp,0.2_dp],'cu')
    if (bfit%status/=fform_invalid) error stop 'Invalid Gaussian bandwidth'
    bfit=fform_statistic(v,xe,var_type='cu',bw_method='cv_ml',cv_factors=[0.0_dp])
    if (bfit%status/=fform_invalid) error stop 'Invalid CV factor'
    bfit=fform_statistic(0.0_dp*v,xe,[0.4_dp,0.2_dp],'cu')
    if (bfit%status/=fform_degenerate) error stop 'Zero residual variance'
    smallx(:,1)=[1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    bfit=fform_statistic(v(:4),smallx,[0.0_dp],'u')
    if (bfit%status/=fform_degenerate) error stop 'No nonzero kernel pairs'
    bfit=fform_statistic(v(:4),smallx,[0.1_dp],'o')
    if (bfit%status/=fform_success) error stop 'Ordered unique categories'
    smallx(1,1)=1.3_dp
    bfit=fform_statistic(v(:4),smallx,[0.1_dp],'o')
    if (bfit%status/=fform_invalid) error stop 'Noninteger ordered categories'
    bfit=test_fform(ye,xe,[0.4_dp,0.2_dp],'cu',estimator=estimate_quad,nboot=0)
    if (bfit%status/=fform_invalid) error stop 'Incomplete callback pair'
    uu(1,1)=1.1_dp
    bfit=test_fform(ye,xe,[0.4_dp,0.2_dp],'cu',uniforms=uu)
    if (bfit%status/=fform_invalid) error stop 'Invalid bootstrap uniforms'
    rr=v; rr(1)=ieee_value(0.0_dp,ieee_quiet_nan)
    bfit=fform_statistic(rr,xe,[0.4_dp,0.2_dp],'cu')
    if (bfit%status/=fform_invalid) error stop 'NaN residual'
    print '(a,i0,a,es13.5)', 'PASS edge cases and ',checks,' scalar checks; max scaled error ',max(stat_err,boot_err,maxerr)
contains
    subroutine check(got,want,label)
        real(dp), intent(in) :: got(:)
        real(dp), intent(in) :: want(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(got)/=size(want)) error stop 'Unexpected result size'
        if (.not.all(ieee_is_finite(got))) error stop 'Unexpected nonfinite value'
        err=maxval(abs(got-want)/max(1.0_dp,abs(want)))
        maxerr=max(maxerr,err)
        checks=checks+size(got)
        if (err>2.0e-9_dp) then
            print *, trim(label),err
            print *, 'Got:',got
            print *, 'Expected:',want
            error stop 'Reference mismatch'
        end if
    end subroutine
    subroutine estimate_quad(y,x,params,status)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable, intent(out) :: params(:)
        integer, intent(out) :: status
        type(regression_results) :: fit
        real(dp) :: z(size(x,1),size(x,2)+1)
        calls=calls+1
        z(:,:size(x,2))=x; z(:,size(x,2)+1)=x(:,1)**2
        fit=ols(y,z,add_intercept=.true.)
        status=fit%status
        if (status==0) params=fit%params
    end subroutine
    subroutine predict_quad(x,params,fitted,status)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: params(:)
        real(dp), intent(out) :: fitted(:)
        integer, intent(out) :: status
        integer :: k
        k=size(x,2)
        fitted=params(1)+matmul(x,params(2:k+1))+params(k+2)*x(:,1)**2
        status=0
    end subroutine
    subroutine estimate_failure(y,x,params,status)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable, intent(out) :: params(:)
        integer, intent(out) :: status
        call estimate_quad(y,x,params,status)
        if (calls==3) status=1
    end subroutine
end program test_functional_form
