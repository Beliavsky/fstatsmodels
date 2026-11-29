! SPDX-License-Identifier: MIT
program test_gee_bias_reduced
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels, only : gee_fit, gee_ar1_fit, gee_nested_fit, gee_unstructured_fit, &
        gee_stationary_fit, gee_results, gee_nested_results, gee_unstructured_results, gee_stationary_results
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    character(len=16), parameter :: structures(0:1)=[character(len=16)::'independence','exchangeable']
    type(gee_results) :: fit,rob,naiv
    type(gee_nested_results) :: nested
    type(gee_unstructured_results) :: unstructured
    type(gee_stationary_results) :: stationary
    real(dp), allocatable :: x(:,:),y(:),off(:),b(:),cr(:,:),cn(:,:),bc(:,:),se(:),z(:),pv(:)
    integer, allocatable :: labels(:,:)
    real(dp) :: floor,relax,maxerr
    integer :: u,ncase,c,n,p,k,q,flag,f,i,kind,checks,ios,counts(0:5)
    character(len=512) :: path
    path='test/fixtures/gee_bias_reduced_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open bias-reduced GEE fixtures'
    read(u,*) ncase
    maxerr=0.0_dp
    checks=0
    counts=0
    do c=1,ncase
        read(u,*) kind,f,n,p,k,q,floor,flag,relax
        counts(kind)=counts(kind)+1
        allocate(x(n,p),y(n),off(n),labels(n,k),b(p),cr(p,p),cn(p,p),bc(p,p),se(p),z(p),pv(p))
        do i=1,n
            read(u,*) labels(i,:),y(i),off(i),x(i,:)
        end do
        read(u,*) b
        read(u,*) cr
        read(u,*) cn
        read(u,*) bc
        read(u,*) se
        read(u,*) z
        read(u,*) pv
        call run_fit('bias_reduced',fit)
        if (fit%status/=0 .or. .not. fit%bias_reduced_available) then
            print *, 'case',c,'structure',kind,'status',fit%status,'failures',fit%bias_reduced_failed_clusters
            print *, trim(fit%message)
            error stop 'Bias-reduced GEE failed'
        end if
        if (fit%cov_type/='bias_reduced') error stop 'Covariance selection'
        if (fit%bias_reduced_failed_clusters/=0) error stop 'Unexpected singular deletion'
        call compare(fit%params,b,'coefficients')
        call compare(reshape(fit%cov_robust,[p*p]),reshape(cr,[p*p]),'robust covariance')
        call compare(reshape(fit%cov_naive,[p*p]),reshape(cn,[p*p]),'naive covariance')
        call compare(reshape(fit%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'bias-reduced covariance')
        call compare(fit%bse,se,'standard errors')
        call compare(fit%zvalues,z,'z statistics')
        call compare(fit%pvalues,pv,'p values')
        if (mod(c,5)==1) then
            call run_fit('robust',rob)
            call run_fit('naive',naiv)
            if (rob%status/=0 .or. naiv%status/=0) error stop 'Ordinary covariance selector'
            if (allocated(rob%cov_robust_bc) .or. allocated(naiv%cov_robust_bc)) error stop 'Unrequested correction'
            call compare(rob%params,fit%params,'robust fit unchanged')
            call compare(naiv%params,fit%params,'naive fit unchanged')
            call compare(rob%bse,sqrt([(cr(i,i),i=1,p)]),'robust SE')
            call compare(naiv%bse,sqrt([(cn(i,i),i=1,p)]),'naive SE')
            call compare(reshape(naiv%cov_robust,[p*p]),reshape(cr,[p*p]),'naive preserves robust covariance')
        end if
        deallocate(x,y,off,labels,b,cr,cn,bc,se,z,pv)
    end do
    close(u)
    ! For an intercept-only model with equally sized clusters, MD equals the
    ! ordinary sandwich multiplied by (G/(G-1))^2. Large-cluster banded case.
    n=60000
    allocate(x(n,1),y(n),labels(n,2))
    x=1.0_dp
    do i=1,n
        labels(i,:)=[(i-1)/30000,mod(i-1,30000)]
        y(i)=2.0_dp+0.3_dp*real(2*labels(i,1)-1,dp)
    end do
    stationary=gee_stationary_fit(y,x,labels(:,1),labels(:,2),max_lag=1, &
        min_eigen=0.1_dp,cov_type='bias_reduced')
    if (stationary%status/=0 .or. .not. stationary%bias_reduced_available) error stop 'Long cluster correction'
    call compare(stationary%params,[2.0_dp],'long cluster mean')
    call compare([stationary%cov_robust_bc(1,1)],[0.18_dp],'long cluster MD')
    call compare([stationary%cov_robust_bc(1,1)],[4.0_dp*stationary%cov_robust(1,1)],'balanced factor')
    ! Single-cluster fit is possible but the correction is undefined.
    fit=gee_fit(y(:6),x(:6,:),[1,1,1,1,1,1],cov_type='bias_reduced')
    if (fit%status/=0 .or. fit%bias_reduced_available) error stop 'Single cluster availability'
    if (fit%bias_reduced_failed_clusters/=1) error stop 'Single cluster failure count'
    if (.not. all(ieee_is_nan(fit%cov_robust_bc))) error stop 'Single cluster covariance'
    if (.not. all(ieee_is_nan(fit%bse))) error stop 'Single cluster SE'
    checks=checks+4
    deallocate(x,y,labels)
    ! Coefficient only identified by one cluster, so the remaining information
    ! is singular despite a nonsingular full fit. Do not substitute a pseudoinverse.
    allocate(x(6,2),y(6),labels(6,2))
    x(:,1)=1.0_dp
    x(:,2)=[0.0_dp,1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp]
    y=[1.0_dp,2.0_dp,1.4_dp,1.5_dp,1.1_dp,0.8_dp]
    labels(:,1)=[1,1,2,2,3,3]
    labels(:,2)=[0,1,0,1,0,1]
    fit=gee_fit(y,x,labels(:,1),cov_type='bias_reduced')
    if (fit%status/=0 .or. fit%bias_reduced_available) error stop 'Singular deletion availability'
    if (fit%bias_reduced_failed_clusters/=1) error stop 'Singular deletion count'
    if (.not. all(ieee_is_nan(fit%cov_robust_bc))) error stop 'Singular deletion covariance'
    if (.not. all(ieee_is_finite(fit%cov_robust))) error stop 'Ordinary covariance lost'
    call compare(fit%params,[1.16_dp,0.84_dp],'singular deletion retains coefficients')
    checks=checks+4
    fit=gee_fit(y,x,labels(:,1),cov_type='invalid')
    if (fit%status==0 .or. allocated(fit%params)) error stop 'Invalid covariance type'
    checks=checks+1
    ! Analytic singleton clusters reduce to HC3 in Gaussian independence GEE.
    labels(:,1)=[1,2,3,4,5,6]
    x(:,2)=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp]
    fit=gee_fit(y,x,labels(:,1),cov_type='bias_reduced')
    if (fit%status/=0 .or. .not. fit%bias_reduced_available) error stop 'HC3 equivalence'
    block
        real(dp) :: inv(2,2),h,inf(2),actual(2,2)
        inv=fit%cov_naive/fit%scale
        actual=0.0_dp
        do i=1,6
            h=dot_product(x(i,:),matmul(inv,x(i,:)))
            inf=matmul(inv,x(i,:))*(y(i)-fit%fittedvalues(i))/(1.0_dp-h)
            actual(:,1)=actual(:,1)+inf*inf(1)
            actual(:,2)=actual(:,2)+inf*inf(2)
        end do
        call compare(reshape(fit%cov_robust_bc,[4]),reshape(actual,[4]),'HC3 equivalent covariance')
    end block
    print '(a,i0,a,i0,a,es12.4)', 'PASS: ',ncase,' bias-reduced GEE datasets, checks=',checks,', max scaled error=',maxerr
    print *, 'Working-structure case counts:',counts
contains
    subroutine run_fit(cov_type,res)
        character(len=*), intent(in) :: cov_type
        type(gee_results), intent(out) :: res
        select case(kind)
        case(0,1)
            res=gee_fit(y,x,labels(:,1),family=trim(families(f)),cov_struct=trim(structures(kind)), &
                offset=off,tol=1.0e-11_dp,max_iter=1000,cov_type=cov_type)
        case(2)
            res=gee_ar1_fit(y,x,labels(:,1),family=trim(families(f)),offset=off, &
                tol=1.0e-11_dp,max_iter=250,cov_type=cov_type)
        case(3)
            nested=gee_nested_fit(y,x,labels(:,1),labels(:,2:k),family=trim(families(f)),offset=off, &
                min_residual=floor,tol=1.0e-11_dp,max_iter=500,cov_type=cov_type)
            res=nested%gee_results
        case(4)
            unstructured=gee_unstructured_fit(y,x,labels(:,1),labels(:,2),family=trim(families(f)), &
                offset=off,min_eigen=floor,ddof=flag,relaxation=relax,tol=1.0e-11_dp,max_iter=1000,cov_type=cov_type)
            res=unstructured%gee_results
        case(5)
            stationary=gee_stationary_fit(y,x,labels(:,1),labels(:,2),family=trim(families(f)), &
                offset=off,max_lag=q,grid=flag==1,min_eigen=floor,relaxation=relax,tol=1.0e-11_dp, &
                max_iter=1000,cov_type=cov_type)
            res=stationary%gee_results
        end select
    end subroutine run_fit
    subroutine compare(actual,want,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: want(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(want)) error stop 'Reference dimension mismatch'
        if (.not. all(ieee_is_finite(actual))) then
            print *, 'Case',c,trim(label),'nonfinite'
            error stop 'Nonfinite bias-reduced GEE result'
        end if
        err=maxval(abs(actual-want)/max(1.0_dp,abs(actual),abs(want)))
        maxerr=max(maxerr,err)
        checks=checks+size(want)
        if (err>6.0e-6_dp) then
            print *, 'Case',c,'structure',kind,trim(label),err
            print *, 'Actual',actual
            print *, 'Expected',want
            error stop 'Bias-reduced GEE mismatch'
        end if
    end subroutine compare
end program test_gee_bias_reduced
