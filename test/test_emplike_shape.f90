! SPDX-License-Identifier: MIT
program test_emplike_shape
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : empirical_likelihood_result, el_skew_test, el_kurt_test, el_joint_skew_kurt_test
    implicit none
    integer, parameter :: dp=real64
    type(empirical_likelihood_result) :: r,t
    real(dp), allocatable :: x(:),w(:),z(:),g(:,:)
    real(dp) :: sk,ku,stat,p,mu,v,maxerr,m,s,sv,kv,err
    integer :: u,ncase,i,j,n,mode,checks,col
    character(len=512) :: filename
    filename='test/fixtures/emplike_shape_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read')
    read(u,*) ncase
    if (ncase/=96) error stop 'Unexpected shape reference count'
    maxerr=0.0_dp; checks=0
    do i=1,ncase
        read(u,*) mode,n,sk,ku,stat,p,mu,v
        allocate(x(n),w(n),z(n))
        do j=1,n
            read(u,*) x(j),w(j)
        end do
        select case(mode)
        case(1)
            r=el_skew_test(x,sk)
        case(2)
            r=el_kurt_test(x,ku)
        case(3)
            r=el_joint_skew_kurt_test(x,sk,ku)
        case default
            error stop 'Unknown reference mode'
        end select
        if (r%status/=0) then
            print *, 'Failed case',i,mode,trim(r%message)
            error stop 'Shape profile failed'
        end if
        call check(r%statistic,stat,3.0e-6_dp,'LR')
        call check(r%pvalue,p,3.0e-6_dp,'p-value')
        call check(r%nuisance(1),mu,2.0e-6_dp,'mean')
        call check(r%nuisance(2),v,2.0e-6_dp,'variance')
        do j=1,n
            call check(r%weights(j),w(j),2.0e-6_dp,'weight')
        end do
        call check(sum(r%weights),1.0_dp,2.0e-7_dp,'probability normalization')
        if (any(r%weights<=0.0_dp)) error stop 'Nonpositive probability'
        call check(-2.0_dp*sum(log(real(n,dp)*r%weights)),r%statistic,1.0e-10_dp,'LR from masses')
        m=dot_product(r%weights,x)/sum(r%weights)
        s=dot_product(r%weights,(x-m)**2)/sum(r%weights)
        z=(x-m)/sqrt(s)
        sv=dot_product(r%weights,z**3)/sum(r%weights)
        kv=dot_product(r%weights,z**4)/sum(r%weights)-3.0_dp
        if (mode/=2) call check(sv,sk,2.0e-6_dp,'skew constraint')
        if (mode/=1) call check(kv,ku,2.0e-6_dp,'kurt constraint')
        allocate(g(n,size(r%multipliers)))
        g(:,1)=x-r%nuisance(1)
        g(:,2)=g(:,1)**2-r%nuisance(2)
        col=2
        if (mode/=2) then
            col=col+1
            g(:,col)=(g(:,1)/sqrt(r%nuisance(2)))**3-sk
        end if
        if (mode/=1) g(:,col+1)=(g(:,1)/sqrt(r%nuisance(2)))**4-3.0_dp-ku
        z=1.0_dp+matmul(g,r%multipliers)
        if (minval(z)<=0.0_dp) error stop 'Nonpositive dual denominator'
        err=maxval(abs(1.0_dp/(real(n,dp)*z)-r%weights))
        call check(err,0.0_dp,1.0e-7_dp,'original-unit dual representation')
        if (i>=4 .and. i<=6) then
            select case(mode)
            case(1)
                t=el_skew_test(17.0_dp-2.5_dp*x(n:1:-1),-sk)
            case(2)
                t=el_kurt_test(17.0_dp-2.5_dp*x(n:1:-1),ku)
            case(3)
                t=el_joint_skew_kurt_test(17.0_dp-2.5_dp*x(n:1:-1),-sk,ku)
            end select
            if (t%status/=0) error stop 'Affine/order invariance fit failed'
            call check(t%statistic,r%statistic,1.0e-7_dp,'Affine/order invariance')
        end if
        deallocate(x,w,z,g)
    end do
    close(u)
    x=[-2.3_dp,-1.4_dp,-0.9_dp,-0.1_dp,0.3_dp,0.8_dp,1.0_dp,1.7_dp,2.8_dp]
    r=el_kurt_test(x,-2.0_dp)
    if (r%status==0) error stop 'Impossible boundary kurtosis accepted'
    r=el_joint_skew_kurt_test(x,2.0_dp,0.0_dp)
    if (r%status==0) error stop 'Impossible Pearson inequality accepted'
    r=el_skew_test([1.0_dp,1.0_dp,1.0_dp,1.0_dp],0.0_dp)
    if (r%status==0) error stop 'Constant sample accepted'
    r=el_joint_skew_kurt_test(x(:4),0.0_dp,0.0_dp)
    if (r%status==0) error stop 'Insufficient sample accepted'
    r=el_kurt_test(x,ieee_value(0.0_dp,ieee_quiet_nan))
    if (r%status==0) error stop 'Nonfinite target accepted'
    print '(A,I0,A,I0,A,ES12.4)', 'Shape cases: ',ncase,' scalar checks: ',checks,' max scaled error: ',maxerr
contains
    subroutine check(a,b,tol,label)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        real(dp) :: e
        e=abs(a-b)/max(1.0_dp,abs(b))
        if (.not.ieee_is_finite(a) .or. e>tol) then
            print *, 'Case',i,trim(label),a,b,e,tol
            error stop 'Shape numerical mismatch'
        end if
        maxerr=max(maxerr,e)
        checks=checks+1
    end subroutine check
end program test_emplike_shape
