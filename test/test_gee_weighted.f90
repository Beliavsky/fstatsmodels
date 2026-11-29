! SPDX-License-Identifier: MIT
program test_gee_weighted
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use statsmodels, only: gee_fit, gee_weighted_fit, gee_results, gee_qic_results, &
        gee_compare_score_test, gee_score_test_result
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    type(gee_results) :: fit, alt
    type(gee_qic_results) :: qic
    type(gee_score_test_result) :: st
    real(dp), allocatable :: x(:,:), y(:), off(:), w(:), b(:), mu(:), rob(:,:), naive(:,:), bc(:,:)
    integer, allocatable :: groups(:)
    real(dp) :: rho0, rho, scale, maxerr
    integer :: ncase,c,f,s,n,p,fix,i,u,checks
    character(len=16) :: structure, mode, covtype
    character(len=512) :: path
    path='test/fixtures/gee_weighted_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old')
    read(u,*) ncase
    maxerr=0.0_dp
    checks=0
    do c=1,ncase
        read(u,*) f,s,n,p,fix,rho0
        allocate(x(n,p),y(n),off(n),w(n),groups(n),b(p),mu(n),rob(p,p),naive(p,p),bc(p,p))
        do i=1,n
            read(u,*) groups(i),y(i),off(i),w(i),x(i,:)
        end do
        read(u,*) rho,scale
        read(u,*) b
        read(u,*) mu
        read(u,*) rob
        read(u,*) naive
        read(u,*) bc
        structure='exchangeable'
        if (s==0) structure='independence'
        mode='precision'
        covtype='bias_reduced'
        if (s==2.or.s==3) then
            mode='right'
            covtype='robust'
        end if
        if (fix==1) then
            fit=gee_fit(y,x,groups,family=trim(families(f)),cov_struct=trim(structure),offset=off, &
                weights=w,weight_mode=trim(mode),fixed_rho=rho0,cov_type=trim(covtype),tol=1.0e-11_dp,max_iter=1000)
        else
            fit=gee_weighted_fit(y,x,groups,w,family=trim(families(f)),cov_struct=trim(structure),offset=off, &
                weight_mode=trim(mode),cov_type=trim(covtype),tol=1.0e-11_dp,max_iter=1000)
        end if
        if (fit%status/=0) then
            print *, c,fit%status,fit%message
            error stop 'Weighted GEE fit failed'
        end if
        if (.not.fit%weighted.or.fit%weight_mode/=mode) error stop 'Weight metadata'
        call check([fit%dep_params,fit%scale,fit%weight_sum],[rho,scale,sum(w)])
        call check(fit%params,b)
        call check(fit%fittedvalues,mu)
        call check(fit%predict(x,off),mu)
        call check(reshape(fit%cov_robust,[p*p]),reshape(rob,[p*p]))
        if (mode=='precision') then
            if (.not.fit%bias_reduced_available) error stop 'Bias correction unavailable'
            call check(reshape(fit%cov_naive,[p*p]),reshape(naive,[p*p]))
            call check(reshape(fit%cov_robust_bc,[p*p]),reshape(bc,[p*p]))
            call check(fit%bse,sqrt([(bc(i,i),i=1,p)]))
        else
            if (.not.all(ieee_is_nan(fit%cov_naive))) error stop 'Right-weighted naive covariance must be unavailable'
            call check(fit%bse,sqrt([(rob(i,i),i=1,p)]))
        end if
        ! Scaling weights leaves estimates and sandwich inference unchanged.
        alt=gee_weighted_fit(y(n:1:-1),x(n:1:-1,:),groups(n:1:-1),w(n:1:-1)*1.0e30_dp, &
            family=trim(families(f)),cov_struct=trim(structure),offset=off(n:1:-1), &
            weight_mode=trim(mode),fixed_rho=rho,cov_type=trim(covtype),tol=1.0e-11_dp,max_iter=1000)
        if (alt%status/=0) error stop 'Reordered weighted fit failed'
        call check(alt%params,b)
        call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]))
        if (mode=='precision') then
            call check(reshape(alt%cov_naive*1.0e30_dp,[p*p]),reshape(naive,[p*p]))
            call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]))
        end if
        if (fix==0) then
            alt=gee_weighted_fit(y(n:1:-1),x(n:1:-1,:),groups(n:1:-1),w(n:1:-1)*1.0e-30_dp, &
                family=trim(families(f)),cov_struct=trim(structure),offset=off(n:1:-1), &
                weight_mode=trim(mode),tol=1.0e-11_dp,max_iter=1000)
            if (alt%status/=0) error stop 'Reordered estimated correlation failed'
            call check(alt%params,b)
            call check([alt%dep_params],[rho])
            call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]))
        end if
        ! Prevent use of unweighted post-estimation procedures on weighted fits.
        qic=fit%qic(y,x)
        st=gee_compare_score_test(fit,y,x,x(:,1:1),groups)
        if (qic%status==0.or.st%status==0) error stop 'Unsupported weighted post-estimation'
        checks=checks+3
        deallocate(x,y,off,w,groups,b,mu,rob,naive,bc)
    end do
    close(u)
    ! A unit-weight estimated model agrees with the original unweighted fit.
    n=24
    allocate(x(n,2),y(n),w(n),groups(n))
    do i=1,n
        x(i,:)=[1.0_dp,real(mod(i,4),dp)]
        groups(i)=(i-1)/4
        y(i)=1.0_dp+0.3_dp*x(i,2)+sin(real(groups(i),dp))+0.1_dp*cos(real(i,dp))
    end do
    w=1.0_dp
    fit=gee_fit(y,x,groups,cov_struct='exchangeable',tol=1.0e-11_dp,cov_type='bias_reduced')
    alt=gee_weighted_fit(y,x,groups,w,cov_struct='exchangeable',tol=1.0e-11_dp,cov_type='bias_reduced')
    if (fit%status/=0.or.alt%status/=0) error stop 'Unit weight fit'
    call check(fit%params,alt%params)
    call check([fit%dep_params],[alt%dep_params])
    call check(reshape(fit%cov_robust,[4]),reshape(alt%cov_robust,[4]))
    call check(reshape(fit%cov_robust_bc,[4]),reshape(alt%cov_robust_bc,[4]))
    w(1)=0.0_dp
    fit=gee_weighted_fit(y,x,groups,w)
    if (fit%status==0) error stop 'Zero weight accepted'
    w(1)=1.0_dp
    fit=gee_weighted_fit(y,x,groups,w,cov_struct='exchangeable',fixed_rho=-0.5_dp)
    if (fit%status==0) error stop 'Indefinite fixed correlation accepted'
    fit=gee_weighted_fit(y,x,groups,w,cov_struct='exchangeable',weight_mode='right',cov_type='naive')
    if (fit%status==0) error stop 'Right weighting naive covariance accepted'
    fit=gee_weighted_fit(y,x,0*groups,w,cov_type='naive')
    if (fit%status/=0.or..not.all(ieee_is_nan(fit%cov_robust))) error stop 'Single cluster naive fit'
    fit=gee_weighted_fit(y,x,0*groups,w)
    if (fit%status==0) error stop 'Single cluster robust inference'
    fit=gee_weighted_fit(y,x(:,[1,1]),groups,w)
    if (fit%status==0) error stop 'Singular weighted design accepted'
    checks=checks+6
    deallocate(x,y,w,groups)
    ! Two long clusters, no quadratic pair/correlation allocation.
    n=60000
    allocate(x(n,1),y(n),w(n),groups(n))
    x=1.0_dp
    do i=1,n
        groups(i)=1+(i-1)/30000
        w(i)=1.0_dp+real(mod(i,3),dp)
        y(i)=real(groups(i),dp)
    end do
    fit=gee_fit(y,x,groups,weights=w,cov_struct='exchangeable',fixed_rho=0.2_dp,cov_type='bias_reduced')
    if (fit%status/=0.or..not.fit%bias_reduced_available) error stop 'Long weighted clusters'
    call check(fit%params,[1.5_dp])
    call check(reshape(fit%cov_robust,[1]),[0.125_dp])
    call check(reshape(fit%cov_robust_bc,[1]),[0.5_dp])
    w=1.0_dp
    fit=gee_fit(y,x,groups,weights=w,cov_struct='exchangeable',fixed_rho=0.999999_dp,cov_type='bias_reduced')
    if (fit%status/=0.or..not.fit%bias_reduced_available) error stop 'Highly correlated long clusters'
    call check(fit%params,[1.5_dp])
    call check(reshape(fit%cov_robust,[1]),[0.125_dp])
    call check(reshape(fit%cov_robust_bc,[1]),[0.5_dp])
    print '(a,i0,a,i0,a,es12.4)' , 'PASS weighted GEE: ',ncase,' reference datasets, ',checks, &
        ' checks; maximum scaled discrepancy ',maxerr
contains
    subroutine check(got,want)
        real(dp), intent(in) :: got(:)
        real(dp), intent(in) :: want(:)
        real(dp) :: err
        if (size(got)/=size(want)) error stop 'Size mismatch'
        if (any(ieee_is_nan(got))) error stop 'Unexpected NaN'
        err=maxval(abs(got-want)/(1.0_dp+abs(want)))
        maxerr=max(maxerr,err)
        if (err>2.0e-8_dp) then
            print *, c,s,f,err,got,want
            error stop 'Weighted GEE comparison failed'
        end if
        checks=checks+size(got)
    end subroutine check
end program test_gee_weighted
