! SPDX-License-Identifier: MIT
program test_kernel_regression_significance
    use, intrinsic :: iso_fortran_env, only : dp=>real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : test_regcoef, test_regcoef_c, test_regcoef_d, regcoef_results, &
        regcoef_success, regcoef_invalid, regcoef_degenerate, regcoef_budget
    implicit none
    type(regcoef_results) :: fit,a,b
    integer :: u,ns,nu,n,k,nt,nc,nb,ip,inumeric,ia,iw,i,j,checks,bootchecks
    integer, allocatable :: selected(:),seed1(:),seed2(:)
    real(dp), allocatable :: x(:,:),y(:),h(:),draws(:,:),ef(:,:),m(:),vals(:)
    real(dp) :: ref(5),err,maxerr,xe(24,2),ye(24),q(24,2),hc(2),up(24,5)
    character(len=512) :: path
    character(len=20) :: types,method,boot
    path='test/fixtures/kernel_regression_significance_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ns,nu
    checks=0; maxerr=0.0_dp; bootchecks=0
    do i=1,ns
        read(u,*) n,k,nt,nc,nb,ip,inumeric,ia,iw
        read(u,*) types,method
        allocate(selected(nt),h(k),x(n,k),y(n),draws(n,nb),ef(n,nc),m(n),vals(nb))
        read(u,*) selected
        read(u,*) h
        read(u,*) ref
        read(u,*) x
        read(u,*) y
        read(u,*) draws
        read(u,*) ef
        read(u,*) m
        read(u,*) vals
        boot='residual'; if (iw==1) boot='wild'
        if (ia==1) then
            fit=test_regcoef(y,x,selected,var_type=trim(types),reg_type=trim(method), &
                uniforms=draws,pivot=ip==1,bootstrap_method=trim(boot),numeric_categories=inumeric==1)
        else
            fit=test_regcoef(y,x,selected,h,trim(types),trim(method),uniforms=draws, &
                pivot=ip==1,bootstrap_method=trim(boot),numeric_categories=inumeric==1)
        end if
        if (fit%status/=regcoef_success) then
            print *, 'case',i,fit%status,fit%message,fit%failed_replication
            error stop 'reference fit failed'
        end if
        if (fit%ncontrasts/=nc .or. fit%nboot/=nb) error stop 'shape metadata'
        call check([fit%raw_statistic,fit%standard_error,fit%statistic,fit%pvalue,fit%bandwidth_score],ref)
        call check(fit%bandwidth,h)
        call check(reshape(fit%effects,[n*nc]),reshape(ef,[n*nc]))
        call check(fit%component_statistics,sum(ef**2,dim=1)/real(n,dp))
        call check(fit%null_mean,m)
        call check(fit%bootstrap_statistics,vals)
        bootchecks=bootchecks+nb
        deallocate(selected,h,x,y,draws,ef,m,vals)
    end do
    close(u)
    do i=1,24
        xe(i,1)=real(i,dp)/12.0_dp-1.0_dp
        xe(i,2)=real(mod(i,3),dp)*7.0_dp+10.0_dp
        ye(i)=1.0_dp+2.5_dp*xe(i,1)+0.2_dp*sin(real(i,dp))
        do j=1,5
            up(i,j)=real(mod(17*i+13*j,101),dp)/101.0_dp
        end do
    end do
    hc=[0.5_dp,0.25_dp]
    a=test_regcoef_c(ye,xe,[1],hc,'cu',nboot=0)
    if (a%status/=0 .or. a%pvalue/=-1.0_dp) error stop 'continuous wrapper'
    b=test_regcoef_d(ye,xe,2,hc,'cu',uniforms=up)
    if (b%status/=0 .or. b%ncontrasts/=2) error stop 'discrete wrapper'
    call check(b%reference_level,[10.0_dp,10.0_dp])
    call check(b%component_level,[17.0_dp,24.0_dp])
    q=xe; q(:,2)=100.0_dp+1000.0_dp*xe(:,2)
    fit=test_regcoef_d(ye,q,2,hc,'cu',uniforms=up)
    if (fit%status/=0) error stop 'nominal relabeling'
    call check(fit%component_statistics,b%component_statistics)
    call check(fit%bootstrap_statistics,b%bootstrap_statistics)
    fit=test_regcoef_c(1.0_dp+2.5_dp*xe(:,1),xe,[1],hc,'cu',nboot=0)
    if (fit%status/=0) error stop 'linear reproduction'
    call check(fit%effects(:,1),spread(2.5_dp,1,24))
    a=test_regcoef(ye,xe,[1,2],hc,'cu',seed=41,nboot=5,pivot=.true.)
    call random_seed(size=n); allocate(seed1(n),seed2(n)); call random_seed(get=seed1)
    b=test_regcoef(ye,xe,[1,2],hc,'cu',seed=41,nboot=5,pivot=.true.)
    call random_seed(get=seed2)
    if (a%status/=0 .or. b%status/=0 .or. any(seed1/=seed2)) error stop 'local RNG'
    call check(a%bootstrap_statistics,b%bootstrap_statistics)
    fit=test_regcoef(ye,xe,[1,1],hc,'cu',nboot=0)
    if (fit%status/=regcoef_invalid) error stop 'duplicate index'
    fit=test_regcoef(ye,xe,[3],hc,'cu',nboot=0)
    if (fit%status/=regcoef_invalid) error stop 'invalid index'
    fit=test_regcoef(ye,xe,[1],hc,'cu',nboot=0,max_elements=1_int64)
    if (fit%status/=regcoef_budget) error stop 'memory budget'
    fit=test_regcoef_c(ye,xe,[2],hc,'cu',nboot=0)
    if (fit%status/=regcoef_invalid) error stop 'wrong variable type'
    fit=test_regcoef(ye,xe,[2],[0.5_dp,0.8_dp],'cu',nboot=0)
    if (fit%status/=regcoef_invalid) error stop 'invalid categorical bandwidth'
    fit=test_regcoef(0.0_dp*ye,xe,[1,2],hc,'cu',nboot=0,pivot=.true.)
    if (fit%status/=regcoef_degenerate) error stop 'undefined studentization'
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',ns,' cases, ',bootchecks,' bootstrap replications, ', &
        checks,' scalar comparisons; maximum scaled error ',maxerr
    print '(a,i0)', 'Upstream checks in reference generator: ',nu
contains
    subroutine check(v,r)
        real(dp), intent(in) :: v(:)
        real(dp), intent(in) :: r(:)
        if (size(v)/=size(r)) error stop 'comparison shape'
        if (.not.all(ieee_is_finite(v))) error stop 'nonfinite result'
        err=maxval(abs(v-r)/max(1.0_dp,abs(r)))
        maxerr=max(maxerr,err); checks=checks+size(v)
        if (err>2.0e-9_dp) then
            print *, 'mismatch case',i,' scaled error ',err
            print *, v(:min(size(v),5))
            print *, r(:min(size(r),5))
            error stop 'numeric comparison'
        end if
    end subroutine
end program test_kernel_regression_significance
