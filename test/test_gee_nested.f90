! SPDX-License-Identifier: MIT
program test_gee_nested
    use, intrinsic :: iso_fortran_env, only : real64,int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite,ieee_is_nan
    use statsmodels, only : gee_nested_fit,gee_nested_results
    implicit none
    integer, parameter :: dp=real64
    type(gee_nested_results) :: fit,rev
    real(dp), allocatable :: x(:,:),y(:),off(:),b(:),mu(:),raw(:),vc(:),rho(:),naive(:,:),robust(:,:)
    integer, allocatable :: labels(:,:),order(:)
    integer(int64), allocatable :: pairs(:)
    real(dp) :: floor,scale,maxerr
    integer :: u,ncase,c,n,p,k,i,j,f,projected,checks,ios
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    character(len=512) :: path
    path='test/fixtures/gee_nested_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open nested GEE fixtures'
    read(u,*) ncase
    checks=0
    maxerr=0.0_dp
    do c=1,ncase
        read(u,*) f,n,p,k,floor,projected
        allocate(x(n,p),y(n),off(n),labels(n,k),b(p),mu(n),raw(k),vc(k),rho(k),pairs(k), &
            naive(p,p),robust(p,p),order(n))
        do i=1,n
            read(u,*) labels(i,:),y(i),off(i),x(i,:)
        end do
        read(u,*) b
        read(u,*) mu
        read(u,*) raw
        read(u,*) vc
        read(u,*) scale
        read(u,*) rho
        read(u,*) pairs
        read(u,*) naive
        read(u,*) robust
        fit=gee_nested_fit(y,x,labels(:,1),labels(:,2:k),family=trim(families(f)), &
            offset=off,min_residual=floor,tol=1.0e-11_dp,max_iter=500)
        if (fit%status/=0) then
            print *, 'Case',c,fit%status,trim(fit%message)
            error stop 'Nested GEE failed'
        end if
        call compare(fit%params,b,'coefficients')
        call compare(fit%fittedvalues,mu,'means')
        call compare(fit%predict(x,off),mu,'predict')
        call compare(fit%raw_components,raw,'raw moments')
        call compare(fit%variance_components,vc,'variance components')
        call compare(fit%correlations,rho,'correlations')
        call compare([fit%pearson_scale,fit%residual_variance], &
            [scale,scale-sum(vc)],'scales')
        call compare(reshape(fit%cov_naive,[p*p]),reshape(naive,[p*p]),'naive covariance')
        call compare(reshape(fit%cov_robust,[p*p]),reshape(robust,[p*p]),'robust covariance')
        call compare(fit%bse,sqrt([(robust(i,i),i=1,p)]),'SE')
        if (any(fit%pair_counts/=pairs)) error stop 'Pair counts'
        if (fit%projected .neqv. (projected==1)) error stop 'Projection flag'
        if (fit%n_groups/=fit%level_group_counts(1)) error stop 'Groups'
        if (sum(fit%correlations)>1.0_dp-floor+1.0e-14_dp) error stop 'Residual fraction'
        checks=checks+k+3
        ! Label names and row order do not affect the fitted model.
        if (mod(c,4)==1) then
            order=[(n+1-i,i=1,n)]
            rev=gee_nested_fit(y(order),x(order,:),-7-3*labels(order,1), &
                -11-2*labels(order,2:k),family=trim(families(f)),offset=off(order), &
                min_residual=floor,tol=1.0e-11_dp,max_iter=500)
            if (rev%status/=0) error stop 'Reversed fit failed'
            call compare(rev%params,fit%params,'reorder parameters')
            call compare(rev%correlations,fit%correlations,'reorder correlation')
            call compare(reshape(rev%cov_robust,[p*p]),reshape(fit%cov_robust,[p*p]),'reorder covariance')
        end if
        deallocate(x,y,off,labels,b,mu,raw,vc,rho,pairs,naive,robust,order)
    end do
    close(u)
    ! One large cluster: 2.45 billion pairs, beyond signed 32-bit integers.
    n=70000
    allocate(x(n,2),y(n),labels(n,2))
    x(:,1)=1.0_dp
    do i=1,n
        x(i,2)=real(mod(i,2),dp)
        j=(i-1)/10
        labels(i,:)=[-99,j]
        y(i)=2.0_dp+0.25_dp*x(i,2)+real(2*mod(j,2)-1,dp)*0.3_dp
    end do
    fit=gee_nested_fit(y,x,labels(:,1),labels(:,2:2),min_residual=0.01_dp)
    if (fit%status/=0) then
        print *, fit%status,trim(fit%message)
        error stop 'Large nested GEE'
    end if
    call compare(fit%params,[2.0_dp,0.25_dp],'large fit')
    if (sum(fit%pair_counts)/=int(n,int64)*int(n-1,int64)/2_int64) error stop '64-bit pair count'
    if (fit%n_groups/=1) error stop 'Top-level groups'
    if (fit%robust_inference_available) error stop 'Single cluster robust inference'
    if (.not. all(ieee_is_nan(fit%bse))) error stop 'Single cluster robust SE'
    checks=checks+4
    ! Invalid inputs and singular design.
    fit=gee_nested_fit(y(:20),x(:20,:),[(i,i=1,20)],labels(:20,2:2))
    if (fit%status/=1) error stop 'No pairs should fail'
    fit=gee_nested_fit(y(:20),x(:20,:),labels(:20,1),labels(:19,2:2))
    if (fit%status/=1) error stop 'Bad dimensions'
    fit=gee_nested_fit(y(:20),x(:20,:),labels(:20,1),labels(:20,2:2),family='binomial')
    if (fit%status/=1) error stop 'Invalid Bernoulli response'
    ! Exact Gaussian fit: arithmetic-noise residuals must not induce correlation.
    do i=1,64
        labels(i,:)=[(i-1)/8,(i-1)/4]
        x(i,:)=[1.0_dp,sin(real(i,dp))]
    end do
    y(:64)=0.7_dp+0.3_dp*x(:64,2)
    fit=gee_nested_fit(y(:64),x(:64,:),labels(:64,1),labels(:64,2:2))
    if (fit%status/=0) error stop 'Exact fit'
    call compare(fit%params,[0.7_dp,0.3_dp],'exact fit')
    call compare(fit%correlations,[0.0_dp,0.0_dp],'exact fit correlation')
    x(:,2)=x(:,1)
    fit=gee_nested_fit(y(:20),x(:20,:),labels(:20,1),labels(:20,2:2))
    if (fit%status/=1) error stop 'Singular design'
    checks=checks+4
    print '(a,i0,a,i0,a,es12.4)', 'PASS nested GEE: ',ncase,' cases, ',checks,' checks; max scaled error ',maxerr
contains
    subroutine compare(a,b,label)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(a)/=size(b)) error stop 'Shape mismatch'
        if (.not. all(ieee_is_finite(a))) error stop 'Nonfinite actual values'
        err=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (err>2.0e-7_dp) then
            print *, 'Case',c, label,err
            error stop 'Reference mismatch'
        end if
        checks=checks+size(a)
        maxerr=max(maxerr,err)
    end subroutine compare
end program test_gee_nested
