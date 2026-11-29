! SPDX-License-Identifier: MIT
program test_gee_constrained
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use statsmodels, only: gee_fit_constrained, gee_constrained_results, gee_qic_results, gee_fit, gee_results
    implicit none
    integer, parameter :: dp=real64
    character(len=16), parameter :: families(0:2)=[character(len=16)::'gaussian','binomial','poisson']
    character(len=16), parameter :: structures(0:5)=[character(len=16):: &
        'independence','exchangeable','autoregressive','nested','unstructured','stationary']
    type(gee_constrained_results) :: fit, again
    type(gee_qic_results) :: criteria, reduced_qic
    real(dp), allocatable :: x(:,:),y(:),off(:),r(:,:),rhs(:),b(:),cr(:,:),cn(:,:),bc(:,:),mu(:),rr(:,:),qq(:)
    integer, allocatable :: labels(:,:)
    real(dp) :: floor,relax,maxerr,want(2),err
    integer :: u,ncase,c,n,p,k,q,flag,f,i,j,kind,checks,ios,m,d,counts(0:5)
    character(len=512) :: path
    path='test/fixtures/gee_constrained_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',iostat=ios)
    if (ios/=0) error stop 'Cannot open constrained GEE fixtures'
    read(u,*) ncase
    maxerr=0.0_dp
    checks=0
    counts=0
    do c=1,ncase
        read(u,*) kind,f,n,p,k,q,floor,flag,relax,m
        counts(kind)=counts(kind)+1
        d=p+m
        allocate(x(n,d),y(n),off(n),labels(n,k),r(m,d),rhs(m),b(d),cr(d,d),cn(d,d),bc(d,d),mu(n))
        do i=1,n
            read(u,*) labels(i,:),y(i),off(i),x(i,:)
        end do
        do i=1,m
            read(u,*) r(i,:)
        end do
        read(u,*) rhs
        read(u,*) b
        read(u,*) cr
        read(u,*) cn
        read(u,*) bc
        read(u,*) mu
        read(u,*) want
        fit=run_fit(r,rhs,'bias_reduced')
        if (fit%status/=0.or..not.fit%bias_reduced_available) then
            print *,c,kind,f,trim(fit%message)
            error stop 'Constrained fit status'
        end if
        if (fit%constraint_rank/=m.or.fit%free_params/=p) error stop 'Constraint rank'
        if (fit%restriction_test%status/=0.or.fit%restriction_test%df/=m) then
            print *,c,kind,f,trim(fit%restriction_test%message)
            error stop 'Restriction test status'
        end if
        call compare(fit%params,b,'coefficients')
        call compare(fit%fittedvalues,mu,'fitted means')
        call compare(fit%predict(x,offset=off),mu,'prediction')
        call compare(reshape(fit%cov_robust,[d*d]),reshape(cr,[d*d]),'robust covariance')
        call compare(reshape(fit%cov_naive,[d*d]),reshape(cn,[d*d]),'naive covariance')
        call compare(reshape(fit%cov_robust_bc,[d*d]),reshape(bc,[d*d]),'bias reduced covariance')
        call compare(fit%bse,sqrt(max(0.0_dp,[(bc(j,j),j=1,d)])),'selected standard errors')
        call compare([fit%restriction_test%statistic,fit%restriction_test%pvalue],want,'restriction score test')
        call compare(matmul(r,fit%params),rhs,'restriction equation')
        call compare(reshape(matmul(r,fit%cov_robust),[m*d]),spread(0.0_dp,1,m*d),'covariance restrictions')
        call compare(reshape(matmul(r,fit%null_basis),[m*p]),spread(0.0_dp,1,m*p),'null basis')
        criteria=fit%qic(y,x,scale=1.0_dp)
        reduced_qic=fit%reduced_fit%qic(y,matmul(x,fit%null_basis),scale=1.0_dp)
        if (criteria%status/=0.or.criteria%df/=p) error stop 'QIC degrees of freedom'
        call compare([criteria%qic,criteria%qicu],[reduced_qic%qic,reduced_qic%qicu],'QIC')
        do j=1,d
            if (fit%fixed_params(j)) then
                if (abs(fit%bse(j))>0.0_dp.or..not.ieee_is_nan(fit%pvalues(j))) error stop 'Fixed parameter inference'
                checks=checks+1
            end if
        end do
        if (mod(c,5)==1) then
            ! Equivalent restrictions with a redundant row, drastically different units and zero row.
            allocate(rr(m+2,d),qq(m+2))
            do j=1,m
                rr(j,:)=r(j,:)*10.0_dp**(80*(-1)**j)
                qq(j)=rhs(j)*10.0_dp**(80*(-1)**j)
            end do
            rr(m+1,:)=sum(r,dim=1)
            qq(m+1)=sum(rhs)
            rr(m+2,:)=0.0_dp
            qq(m+2)=0.0_dp
            again=run_fit(rr,qq,'naive')
            if (again%status/=0.or.again%constraint_rank/=m) error stop 'Redundant restriction fit'
            call compare(again%params,b,'redundant restrictions')
            call compare(again%bse,sqrt(max(0.0_dp,[(cn(j,j),j=1,d)])),'naive SE')
            call compare([again%restriction_test%statistic,again%restriction_test%pvalue],want,'rescaled score')
            qq(m+1)=qq(m+1)+1.0_dp
            again=run_fit(rr,qq,'robust')
            if (again%status==0) error stop 'Inconsistent restrictions accepted'
            checks=checks+1
            deallocate(rr,qq)
        end if
        deallocate(x,y,off,labels,r,rhs,b,cr,cn,bc,mu)
    end do
    close(u)
    ! Exact affine restriction, redundant unrestricted direction, no restriction,
    ! fully fixed and missing schedule inputs.
    block
        real(dp) :: xx(12,3),yy(12),rr0(0,3),q0(0),eye(3,3),rr1(1,3),rfix(1,2),xx2(12,2)
        integer :: g(12)
        type(gee_results) :: ordinary
        do i=1,12
            xx(i,:)=[1.0_dp,real(i,dp),real(mod(i,3),dp)]
            yy(i)=2.0_dp+0.3_dp*xx(i,2)+real(mod(i,2),dp)
            g(i)=(i-1)/3
        end do
        ordinary=gee_fit(yy,xx,g)
        fit=gee_fit_constrained(yy,xx,g,rr0,q0)
        if (fit%status/=0.or.fit%constraint_rank/=0) error stop 'No restrictions'
        call compare(fit%params,ordinary%params,'no restrictions')
        eye=0.0_dp
        do i=1,3
            eye(i,i)=1.0_dp
        end do
        fit=gee_fit_constrained(yy,xx,g,eye,[1.0_dp,0.0_dp,0.0_dp])
        if (fit%status==0.or.fit%free_params/=0) error stop 'Fully fixed unsupported'
        rr1(1,:)=[0.0_dp,0.0_dp,1.0_dp]
        fit=gee_fit_constrained(yy,xx,g,rr1,[0.0_dp],cov_struct='unstructured')
        if (fit%status==0) error stop 'Missing occasion labels'
        fit=gee_fit_constrained(yy,xx,g,rr1,[0.0_dp],score_test=.false.)
        if (fit%status/=0.or.fit%restriction_test%status==0) error stop 'Disabled score test'
        xx2(:,1)=xx(:,1)
        xx2(:,2)=xx(:,1)
        rfix(1,:)=[0.0_dp,1.0_dp]
        fit=gee_fit_constrained(yy,xx2,g,rfix,[0.0_dp])
        if (fit%status/=0.or.fit%restriction_test%status/=3) error stop 'Identifiable reduced design'
        call compare(fit%params,[sum(yy)/12.0_dp,0.0_dp],'redundant full design')
        checks=checks+4
    end block
    ! Large stationary fit with no dependence beyond lag zero. With two equal
    ! clusters at means 1.7 and 2.3, the robust intercept variance is 0.045
    ! and the Mancl-DeRouen correction multiplies it by four.
    block
        real(dp), allocatable :: xx(:,:),yy(:)
        integer, allocatable :: g(:)
        allocate(xx(60000,2),yy(60000),g(60000))
        xx(:,1)=1.0_dp
        do i=1,60000
            g(i)=(i-1)/30000+1
            xx(i,2)=real(2*mod(i,2)-1,dp)
            yy(i)=2.0_dp+0.3_dp*real(2*g(i)-3,dp)
        end do
        fit=gee_fit_constrained(yy,xx,g,reshape([0.0_dp,1.0_dp],[1,2]),[0.0_dp], &
            cov_struct='stationary',max_lag=0,grid=.true.,cov_type='bias_reduced',score_test=.false.)
        if (fit%status/=0.or..not.fit%bias_reduced_available) error stop 'Large constrained stationary fit'
        call compare(fit%params,[2.0_dp,0.0_dp],'large sample coefficients')
        call compare([fit%cov_robust(1,1),fit%cov_robust_bc(1,1)],[0.045_dp,0.18_dp],'large sample covariance')
    end block
    print *, 'PASS constrained GEE:',ncase,'datasets; structures:',counts
    print *, 'Checks:',checks,'maximum scaled error:',maxerr
contains
    function run_fit(rnew,qnew,ct) result(res)
        real(dp), intent(in) :: rnew(:,:)
        real(dp), intent(in) :: qnew(:)
        character(len=*), intent(in) :: ct
        type(gee_constrained_results) :: res
        select case(kind)
        case(0,1,2)
            res=gee_fit_constrained(y,x,labels(:,1),rnew,qnew,family=trim(families(f)), &
                cov_struct=trim(structures(kind)),offset=off,tol=1.0e-11_dp,max_iter=1000,cov_type=ct)
        case(3)
            res=gee_fit_constrained(y,x,labels(:,1),rnew,qnew,family=trim(families(f)),cov_struct='nested', &
                dep_data=labels(:,2:k),offset=off,min_residual=floor,tol=1.0e-11_dp,max_iter=500,cov_type=ct)
        case(4)
            res=gee_fit_constrained(y,x,labels(:,1),rnew,qnew,family=trim(families(f)),cov_struct='unstructured', &
                time=labels(:,2),offset=off,min_eigen=floor,ddof=flag,relaxation=relax, &
                tol=1.0e-11_dp,max_iter=1000,cov_type=ct)
        case(5)
            res=gee_fit_constrained(y,x,labels(:,1),rnew,qnew,family=trim(families(f)),cov_struct='stationary', &
                time=labels(:,2),offset=off,max_lag=q,grid=flag==1,min_eigen=floor,relaxation=relax, &
                tol=1.0e-11_dp,max_iter=1000,cov_type=ct)
        end select
    end function
    subroutine compare(actual,expected,label)
        real(dp), intent(in) :: actual(:),expected(:)
        character(len=*), intent(in) :: label
        if (size(actual)/=size(expected).or..not.all(ieee_is_finite(actual))) error stop 'Invalid result vector'
        err=maxval(abs(actual-expected)/max(1.0_dp,abs(expected),abs(actual)))
        if (err>6.0e-7_dp) then
            print *,c,kind,f,trim(label),err
            print *,actual
            print *,expected
            error stop 'Constrained GEE mismatch'
        end if
        maxerr=max(maxerr,err)
        checks=checks+size(expected)
    end subroutine
end program
