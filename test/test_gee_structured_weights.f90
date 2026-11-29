! SPDX-License-Identifier: MIT
program test_gee_structured_weights
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: gee_results, gee_ar1_fit, gee_nested_fit, gee_nested_results, &
        gee_unstructured_fit, gee_unstructured_results, gee_stationary_fit, gee_stationary_results, gee_qic_results
    implicit none
    integer, parameter :: dp=real64
    real(dp), parameter :: floor=0.18_dp
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    type(gee_results) :: fit,alt
    type(gee_qic_results) :: criteria
    real(dp), allocatable :: x(:,:),y(:),off(:),w(:),b(:),mu(:),r(:),rr(:),rob(:,:),naive(:,:),bc(:,:)
    integer, allocatable :: groups(:),time(:),nested(:,:),perm(:)
    integer :: ncase,c,f,s,n,p,k,i,u,checks
    real(dp) :: scale,maxerr
    character(len=512) :: path
    path='test/fixtures/gee_structured_weights_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old')
    read(u,*) ncase
    checks=0
    maxerr=0.0_dp
    do c=1,ncase
        read(u,*) f,s,n,p,k
        allocate(x(n,p),y(n),off(n),w(n),groups(n),time(n),nested(n,2),perm(n), &
            b(p),mu(n),r(k),rr(k),rob(p,p),naive(p,p),bc(p,p))
        do i=1,n
            read(u,*) groups(i),time(i),nested(i,:),y(i),off(i),w(i),x(i,:)
        end do
        read(u,*) b
        read(u,*) mu
        read(u,*) r
        read(u,*) scale
        read(u,*) rob
        read(u,*) naive
        read(u,*) bc
        call estimate(y,x,groups,time,nested,off,w,f,s,fit,rr)
        if (fit%status/=0) then
            print *, 'Case',c,f,s,fit%status,fit%message,fit%score_inf_norm
            error stop 'Weighted structured GEE fit failed'
        end if
        if (.not.fit%weighted.or.fit%weight_mode/='precision') error stop 'Weight metadata'
        if (.not.fit%bias_reduced_available) error stop 'Bias-reduced covariance unavailable'
        call check(fit%params,b,'parameters')
        call check(fit%fittedvalues,mu,'means')
        call check(fit%predict(x,off),mu,'predict')
        call check(rr,r,'dependence')
        call check([fit%scale,fit%weight_sum],[scale,sum(w)],'scale and weight sum')
        call check(reshape(fit%cov_robust,[p*p]),reshape(rob,[p*p]),'robust covariance')
        call check(reshape(fit%cov_naive,[p*p]),reshape(naive,[p*p]),'naive covariance')
        call check(reshape(fit%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'bias-reduced covariance')
        call check(fit%bse,sqrt([(bc(i,i),i=1,p)]),'standard errors')
        criteria=fit%qic(y,x)
        if (criteria%status==0) error stop 'Unweighted QIC used with weighted fit'
        ! Weight-unit invariance, with reordered observations except grid and AR1,
        ! where the within-cluster input order defines the model.
        perm=[(i,i=1,n)]
        if (s/=0.and.s/=4) perm=perm(n:1:-1)
        call estimate(y(perm),x(perm,:),groups(perm),time(perm),nested(perm,:),off(perm),w(perm)*1.0e30_dp, &
            f,s,alt,rr)
        if (alt%status/=0) error stop 'Rescaled fit failed'
        call check(alt%params,b,'weight rescaling coefficients')
        call check(rr,r,'weight rescaling dependence')
        call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'weight rescaling robust covariance')
        call check(reshape(alt%cov_naive*1.0e30_dp,[p*p]),reshape(naive,[p*p]),'weight rescaling naive covariance')
        call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'weight rescaling BC covariance')
        if (all(w==1.0_dp)) then
            call estimate(y,x,groups,time,nested,off,f=f,s=s,fit=alt,rr=rr)
            if (alt%status/=0.or.alt%weighted) error stop 'Unweighted fit failed'
            call check(alt%params,b,'unit weights coefficients')
            call check(rr,r,'unit weights dependence')
            call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'unit weights covariance')
        end if
        w(1)=0.0_dp
        call estimate(y,x,groups,time,nested,off,w,f,s,alt,rr)
        if (alt%status==0) error stop 'Zero weights accepted'
        deallocate(x,y,off,w,groups,time,nested,perm,b,mu,r,rr,rob,naive,bc)
    end do
    close(u)
    ! Long clusters, nonconstant weights. Two clusters have identical time,
    ! design and weights, and responses symmetric about the known mean.
    n=60000
    allocate(x(n,1),y(n),groups(n),time(n),nested(n,2),w(n),off(n),rr(3))
    x=1.0_dp
    off=0.0_dp
    do i=1,n
        groups(i)=(i-1)/30000
        time(i)=mod(i-1,30000)
        nested(i,:)=[time(i)/100,time(i)/10]
        w(i)=1.0_dp+0.2_dp*real(mod(time(i),3),dp)
        y(i)=2.0_dp+0.3_dp*real(2*groups(i)-1,dp)
    end do
    do s=0,3
        if (s==2) cycle ! unstructured has a 256-occasion limit
        call estimate(y,x,groups,time,nested,off,w,0,s,fit,rr)
        if (fit%status/=0) then
            print *, 'Large fit',s,fit%status,fit%message
            error stop 'Long weighted cluster fit'
        end if
        call check(fit%params,[2.0_dp],'long cluster mean')
        call check(reshape(fit%cov_robust,[1]),[0.045_dp],'long cluster robust covariance')
        call check(reshape(fit%cov_robust_bc,[1]),[0.18_dp],'long cluster BC covariance')
    end do
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncase,' weighted structured GEE cases, ',checks,' checks; max error ',maxerr
contains
    subroutine estimate(y,x,g,t,dep,off,w,f,s,fit,rr)
        real(dp), intent(in) :: y(:),x(:,:),off(:)
        real(dp), intent(in), optional :: w(:)
        integer, intent(in) :: g(:),t(:),dep(:,:),f,s
        type(gee_results), intent(out) :: fit
        real(dp), intent(out) :: rr(:)
        type(gee_nested_results) :: a
        type(gee_unstructured_results) :: ufit
        type(gee_stationary_results) :: st
        rr=0.0_dp
        select case(s)
        case(0)
            fit=gee_ar1_fit(y,x,g,family=trim(families(f)),offset=off,weights=w, &
                tol=1.0e-11_dp,max_iter=1000,cov_type='bias_reduced')
            rr(1)=fit%dep_params
        case(1)
            a=gee_nested_fit(y,x,g,dep,family=trim(families(f)),offset=off,weights=w, &
                min_residual=floor,tol=1.0e-11_dp,max_iter=1000,cov_type='bias_reduced')
            fit=a%gee_results
            if (allocated(a%correlations)) rr=a%correlations
        case(2)
            ufit=gee_unstructured_fit(y,x,g,t,family=trim(families(f)),offset=off,weights=w, &
                min_eigen=floor,relaxation=0.5_dp,tol=1.0e-11_dp,max_iter=1000,cov_type='bias_reduced')
            fit=ufit%gee_results
            if (allocated(ufit%correlation)) rr=reshape(ufit%correlation,[size(rr)])
        case(3,4)
            st=gee_stationary_fit(y,x,g,t,family=trim(families(f)),offset=off,weights=w, &
                max_lag=2,grid=s==4,min_eigen=floor,relaxation=0.5_dp,tol=1.0e-11_dp, &
                max_iter=1000,cov_type='bias_reduced')
            fit=st%gee_results
            if (allocated(st%correlation)) rr=st%correlation
        end select
    end subroutine estimate

    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(a)/=size(b)) error stop 'Shape mismatch'
        if (.not.all(ieee_is_finite(a))) error stop 'Nonfinite reference result'
        err=maxval(abs(a-b)/(1.0_dp+abs(b)))
        maxerr=max(maxerr,err)
        checks=checks+size(a)
        if (err>2.0e-7_dp) then
            print *, 'Case',c,trim(label),err
            print *, a
            print *, b
            error stop 'Reference comparison failed'
        end if
    end subroutine check
end program test_gee_structured_weights
