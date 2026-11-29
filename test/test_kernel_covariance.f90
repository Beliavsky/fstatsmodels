! SPDX-License-Identifier: MIT
program test_kernel_covariance
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : kernel_covariance, kernel_covariance_model, kernel_covariance_result
    implicit none
    integer, parameter :: dp = real64
    type(kernel_covariance_model) :: fit, reversed
    type(kernel_covariance_result) :: res, rev, swapped
    integer :: u,ncase,k,n,p,d,ng,mode,product,nq,i,j,q,st,contrib,checks,queries
    integer, allocatable :: groups(:),fallback(:)
    real(dp), allocatable :: z(:,:),loc(:,:),bw(:),x(:),y(:),expected(:,:)
    real(dp) :: factor,threshold,logmass,ess,maxerr
    character(len=8) :: kernel
    character(len=512) :: fixture
    checks=0
    queries=0
    maxerr=0.0_dp
    fixture='test/fixtures/kernel_covariance_reference.txt'
    if (command_argument_count()>0) call get_command_argument(1,fixture)
    open(newunit=u,file=trim(fixture),status='old',action='read')
    read(u,*) ncase
    do k=1,ncase
        read(u,*) n,p,d,ng,mode,product,factor,threshold,nq
        allocate(z(n,p),loc(n,d),groups(n),bw(d),fallback(d),x(d),y(d),expected(p,p))
        read(u,*) bw
        read(u,*) fallback
        do i=1,n
            read(u,*) groups(i),loc(i,:),z(i,:)
        end do
        kernel='additive'
        if (product==1) kernel='product'
        fit=prepare(z,loc,groups)
        reversed=prepare(z(n:1:-1,:),loc(n:1:-1,:),17-groups(n:1:-1))
        call check(fit%status==0,'fit status: '//trim(fit%message))
        call check(reversed%status==0,'reversed fit status')
        call check(fit%nobs==n .and. fit%nvars==p .and. fit%ndim==d .and. fit%ngroups==ng,'model dimensions')
        do j=1,d
            call compare(fit%bandwidth(j),bw(j),'bandwidth',2.0e-13_dp)
            call check(fit%bandwidth_fallback(j) .eqv. (fallback(j)==1),'bandwidth fallback')
        end do
        do q=1,nq
            queries=queries+1
            read(u,*) x
            read(u,*) y
            read(u,*) st,logmass,ess,contrib
            if (st==0) then
                do i=1,p
                    read(u,*) expected(i,:)
                end do
            end if
            if (d==1) then
                res=fit%evaluate(x(1),y(1))
            else
                res=fit%evaluate(x,y)
            end if
            call check(res%status==st,'query status: '//trim(res%message))
            call compare(res%log_weight,logmass,'log weight',2.0e-12_dp)
            call compare(res%effective_groups,ess,'effective group count',3.0e-10_dp)
            call check(res%contributing_groups==contrib,'contributing group count')
            if (st==0) then
                call check(all(ieee_is_finite(res%covariance)),'finite covariance')
                swapped=fit%evaluate(y,x)
                rev=reversed%evaluate(x,y)
                call check(swapped%status==0 .and. rev%status==0,'invariance statuses')
                do j=1,p
                    do i=1,p
                        call compare(res%covariance(i,j),expected(i,j),'pair enumeration',3.0e-10_dp)
                        call compare(res%covariance(i,j),swapped%covariance(j,i),'transpose symmetry',3.0e-10_dp)
                        call compare(res%covariance(i,j),rev%covariance(i,j),'order and label invariance',3.0e-10_dp)
                    end do
                end do
                if (q==1 .or. q==3) then
                    do i=1,p
                        call check(res%covariance(i,i)>=-1.0e-13_dp,'nonnegative local variance')
                    end do
                    call check(sum(res%covariance)>=-1.0e-12_dp,'local PSD quadratic form')
                end if
            else
                call check(all(ieee_is_nan(res%covariance)),'missing covariance')
            end if
        end do
        deallocate(z,loc,groups,bw,fallback,x,y,expected)
    end do
    close(u)
    call edge_cases()
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',ncase,' datasets; ',queries, &
        ' query pairs; ',checks,' checks; max scaled error=',maxerr
contains
    function prepare(a,t,g) result(f)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: t(:,:)
        integer, intent(in) :: g(:)
        type(kernel_covariance_model) :: f
        select case(mode)
        case(0)
            if (d==1) then
                f=kernel_covariance(a,t(:,1),g,kernel=kernel,min_weight=threshold)
            else
                f=kernel_covariance(a,t,g,kernel=kernel,min_weight=threshold)
            end if
        case(1)
            f=kernel_covariance(a,t,g,bw_factor=factor,kernel=kernel,min_weight=threshold)
        case(2)
            f=kernel_covariance(a,t,g,bw=bw,kernel=kernel,min_weight=threshold)
        case default
            error stop 'Invalid fixture bandwidth mode'
        end select
    end function prepare

    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not. ok) then
            print *, 'FAIL: dataset ',k,' query ',q,' ',label
            error stop 1
        end if
    end subroutine check

    subroutine compare(actual,target,label,tol)
        real(dp), intent(in) :: actual
        real(dp), intent(in) :: target
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: tol
        real(dp) :: err
        call check(ieee_is_finite(actual),label//' finite')
        err=abs(actual-target)/max(1.0_dp,abs(target))
        maxerr=max(maxerr,err)
        if (err>tol) print *, label,actual,target,err
        call check(err<=tol,label)
    end subroutine compare

    subroutine edge_cases()
        type(kernel_covariance_model) :: f, f2
        type(kernel_covariance_result) :: a,b
        real(dp) :: v(3,1), t(3), nan
        real(dp), allocatable :: large(:,:), coords(:)
        integer, allocatable :: ids(:)
        integer :: j, m

        v(:,1)=[1.0_dp,3.0_dp,4.0_dp]
        t=0.0_dp
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp])
        a=f%evaluate(0.0_dp,0.0_dp)
        call check(a%status==0,'constant location with explicit bandwidth')
        call compare(a%covariance(1,1),6.4_dp,'analytic unequal group size',1.0e-14_dp)
        call compare(a%log_weight,log(5.0_dp),'analytic mass',1.0e-14_dp)
        call compare(a%effective_groups,25.0_dp/17.0_dp,'analytic effective groups',1.0e-14_dp)
        f=kernel_covariance(v,t,[4,4,-7])
        call check(f%status/=0,'constant coordinate requires explicit bandwidth')
        f=kernel_covariance(v,t,[4,4,-7],bw=[0.0_dp])
        call check(f%status/=0,'zero bandwidth')
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp],bw_factor=2.0_dp)
        call check(f%status/=0,'conflicting bandwidth arguments')
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp,1.0_dp])
        call check(f%status/=0,'bandwidth dimension')
        f=kernel_covariance(v,t,[4,4],bw=[1.0_dp])
        call check(f%status/=0,'group dimension')
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp],kernel='bad')
        call check(f%status/=0,'invalid kernel')
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp],min_weight=-1.0_dp)
        call check(f%status/=0,'invalid threshold')
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        t(1)=nan
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp])
        call check(f%status/=0,'nonfinite location')
        t=[-1.0_dp,0.0_dp,1.0_dp]
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp])
        a=f%evaluate(nan,0.0_dp)
        call check(a%status/=0,'nonfinite query')
        a=f%evaluate([0.0_dp,1.0_dp],[0.0_dp,1.0_dp])
        call check(a%status/=0,'invalid query dimension')
        a=f%evaluate(100.0_dp,-100.0_dp)
        call check(a%status==2,'outside range cutoff')
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp],min_weight=0.0_dp)
        a=f%evaluate(100.0_dp,-100.0_dp)
        call check(a%status==0 .and. all(ieee_is_finite(a%covariance)),'log-space extrapolation')
        ! All groups have negligible raw mass at one endpoint. Their shared
        ! weights are nevertheless identical and their second moments average.
        f=kernel_covariance(v(1:2,:),[-100.0_dp,100.0_dp],[1,2],bw=[1.0_dp],min_weight=0.0_dp)
        a=f%evaluate(-100.0_dp,100.0_dp)
        call check(a%status==0,'shared far-query group normalization')
        call compare(a%covariance(1,1),5.0_dp,'shared far-query value',1.0e-14_dp)
        call compare(a%effective_groups,2.0_dp,'shared far-query ESS',1.0e-14_dp)
        f=kernel_covariance(v,t,[4,4,-7],bw=[1.0_dp],min_weight=0.0_dp)
        f2=kernel_covariance(v,t*17.0_dp+40.0_dp,[4,4,-7],bw=[17.0_dp],min_weight=0.0_dp)
        a=f%evaluate(0.4_dp,-0.3_dp)
        b=f2%evaluate(0.4_dp*17.0_dp+40.0_dp,-0.3_dp*17.0_dp+40.0_dp)
        call compare(a%covariance(1,1),b%covariance(1,1),'location affine invariance',1.0e-14_dp)
        call compare(a%log_weight-b%log_weight,2.0_dp*log(17.0_dp),'bandwidth normalization',1.0e-14_dp)
        ! Representable cross-products even when the two scales are very different.
        f=kernel_covariance(reshape([1.0e-140_dp,1.0e140_dp],[1,2]),[0.0_dp],[1],bw=[1.0_dp])
        a=f%evaluate(0.0_dp,0.0_dp)
        call check(a%status==0,'large response scale range')
        call compare(a%covariance(1,2),1.0_dp,'large scale cross-product',1.0e-13_dp)
        call compare(a%covariance(2,2)/1.0e280_dp,1.0_dp,'large scale square',2.0e-13_dp)
        f=kernel_covariance(reshape([1.0e200_dp],[1,1]),[0.0_dp],[1],bw=[1.0_dp])
        a=f%evaluate(0.0_dp,0.0_dp)
        call check(a%status==3,'nonrepresentable covariance')
        f=kernel_covariance(reshape([1.0_dp],[1,1]),[-huge(1.0_dp)],[1],bw=[1.0_dp])
        a=f%evaluate(huge(1.0_dp),huge(1.0_dp))
        call check(a%status==2,'unrepresentable distance handled without overflow')
        m=50000
        allocate(large(m,2),coords(m),ids(m))
        do j=1,m
            large(j,:)=[2.0_dp,-3.0_dp]
            coords(j)=real(j,dp)/real(m,dp)
            ids(j)=9
        end do
        f=kernel_covariance(large,coords,ids,bw=[0.2_dp])
        a=f%evaluate(0.2_dp,0.8_dp)
        call check(a%status==0,'large single group')
        call compare(a%covariance(1,1),4.0_dp,'large group variance',1.0e-12_dp)
        call compare(a%covariance(1,2),-6.0_dp,'large group cross-covariance',1.0e-12_dp)
        call compare(a%effective_groups,1.0_dp,'large single group ESS',1.0e-14_dp)
        ! Same number of singleton groups stresses the group sorting and offsets.
        ids=[(j,j=m,1,-1)]
        f=kernel_covariance(large,coords,ids,bw=[0.2_dp])
        a=f%evaluate(0.2_dp,0.8_dp)
        call check(a%status==0 .and. f%ngroups==m,'many singleton groups')
        call compare(a%covariance(2,2),9.0_dp,'many groups variance',1.0e-12_dp)
    end subroutine edge_cases
end program test_kernel_covariance
