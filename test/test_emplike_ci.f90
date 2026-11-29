! SPDX-License-Identifier: MIT
program test_emplike_ci
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : empirical_likelihood_ci_result, el_mean_ci, el_variance_ci, &
        el_skew_ci, el_kurt_ci, el_correlation_ci
    implicit none
    integer, parameter :: dp=real64
    type(empirical_likelihood_ci_result) :: r,t
    real(dp), allocatable :: x(:),y(:),wl(:),wu(:)
    real(dp) :: a,est,lo,hi,c,ll,lu,maxerr,sl,su,s
    integer :: n,mode,u,ncase,i,j,checks
    character(len=512) :: filename
    filename='test/fixtures/emplike_ci_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read')
    read(u,*) ncase
    checks=0; maxerr=0.0_dp
    do i=1,ncase
        read(u,*) mode,n,a,est,lo,hi,c,ll,lu
        allocate(x(n),y(n),wl(n),wu(n))
        do j=1,n
            read(u,*) x(j),y(j),wl(j),wu(j)
        end do
        r=fit(x,y,mode,a)
        if (r%status/=0) then
            print *, 'Failed case',i,mode,trim(r%message)
            error stop 'CI calculation failed'
        end if
        call check(r%estimate,est,2.0e-12_dp,'estimate')
        call check(r%lower,lo,2.0e-7_dp,'lower')
        call check(r%upper,hi,2.0e-7_dp,'upper')
        call check(r%critical_value,c,1.0e-12_dp,'chi-square critical')
        call check(r%alpha,a,1.0e-14_dp,'alpha')
        if (any(r%lower_weights<=0.0_dp) .or. any(r%upper_weights<=0.0_dp)) error stop 'Nonpositive weight'
        call check(sum(r%lower_weights),1.0_dp,2.0e-12_dp,'lower weight sum')
        call check(sum(r%upper_weights),1.0_dp,2.0e-12_dp,'upper weight sum')
        sl=-2.0_dp*sum(log(real(n,dp)*r%lower_weights))
        su=-2.0_dp*sum(log(real(n,dp)*r%upper_weights))
        call check(sl,r%lower_lr,1.0e-12_dp,'lower LR from probabilities')
        call check(su,r%upper_lr,1.0e-12_dp,'upper LR from probabilities')
        if (max(sl,su)>c+2.0e-6_dp*max(1.0_dp,c)) error stop 'Infeasible endpoint'
        call check(weighted_stat(x,y,r%lower_weights,mode),r%lower,2.0e-12_dp,'lower moment from probabilities')
        call check(weighted_stat(x,y,r%upper_weights,mode),r%upper,2.0e-12_dp,'upper moment from probabilities')
        if (abs(ll-c)<1.0e-6_dp) then
            call check(sl,ll,2.0e-6_dp,'lower LR')
            do j=1,n
                call check(r%lower_weights(j),wl(j),2.0e-6_dp,'lower probability')
            end do
        end if
        if (abs(lu-c)<1.0e-6_dp) then
            call check(su,lu,2.0e-6_dp,'upper LR')
            do j=1,n
                call check(r%upper_weights(j),wu(j),2.0e-6_dp,'upper probability')
            end do
        end if
        if (i<=5) then
            t=fit(17.0_dp-3.0_dp*x(n:1:-1),-2.0_dp+2.0_dp*y(n:1:-1),mode,a)
            if (t%status/=0) error stop 'Affine invariance fit failed'
            select case(mode)
            case(1)
                call check(t%lower,17.0_dp-3.0_dp*r%upper,2.0e-7_dp,'affine lower')
                call check(t%upper,17.0_dp-3.0_dp*r%lower,2.0e-7_dp,'affine upper')
            case(2)
                call check(t%lower,9.0_dp*r%lower,2.0e-7_dp,'affine lower')
                call check(t%upper,9.0_dp*r%upper,2.0e-7_dp,'affine upper')
            case(3,5)
                call check(t%lower,-r%upper,2.0e-7_dp,'affine lower')
                call check(t%upper,-r%lower,2.0e-7_dp,'affine upper')
            case(4)
                call check(t%lower,r%lower,2.0e-7_dp,'affine lower')
                call check(t%upper,r%upper,2.0e-7_dp,'affine upper')
            end select
            t=fit(x,y,mode,0.001_dp)
            if (t%status/=0) error stop '99.9% CI failed'
            if (t%lower>r%lower .or. t%upper<r%upper) error stop 'Non-nested intervals'
        end if
        if (i==ncase) then
            call check(r%upper,0.25_dp,1.0e-10_dp,'two-point support maximum variance')
            if (r%upper_lr>=c) error stop 'Expected interior maximum'
        end if
        deallocate(x,y,wl,wu)
    end do
    close(u)
    x=[-2.3_dp,-1.4_dp,-0.9_dp,-0.1_dp,0.3_dp,0.8_dp,1.0_dp,1.7_dp,2.8_dp]
    r=el_mean_ci(x,alpha=0.0_dp)
    if (r%status==0) error stop 'Accepted invalid alpha'
    r=el_mean_ci(x,alpha=ieee_value(0.0_dp,ieee_quiet_nan))
    if (r%status==0) error stop 'Accepted NaN alpha'
    r=el_correlation_ci(x,x)
    if (r%status==0) error stop 'Accepted perfect correlation'
    r=el_correlation_ci(x,x(:8))
    if (r%status==0) error stop 'Accepted unequal lengths'
    r=el_skew_ci([1.0_dp,1.0_dp,1.0_dp,1.0_dp])
    if (r%status==0) error stop 'Accepted constant sample'
    r=el_mean_ci(x)
    t=el_mean_ci(x,0.05_dp)
    call check(r%lower,t%lower,1.0e-14_dp,'default alpha')
    call check(r%upper,t%upper,1.0e-14_dp,'default alpha')
    r=el_variance_ci(x*1.0e-100_dp)
    t=el_variance_ci(x)
    if (r%status/=0 .or. t%status/=0) error stop 'Small scale variance failed'
    s=1.0e-200_dp
    call check(r%lower/s,t%lower,2.0e-7_dp,'small scale lower')
    call check(r%upper/s,t%upper,2.0e-7_dp,'small scale upper')
    print '(A,I0,A,I0,A,ES12.4)', 'PASS: ',ncase,' reference cases, ',checks,' scalar comparisons; maximum scaled error ',maxerr
contains
    function fit(x,y,mode,a) result(r)
        real(dp), intent(in) :: x(:),y(:),a
        integer, intent(in) :: mode
        type(empirical_likelihood_ci_result) :: r
        select case(mode)
        case(1)
            r=el_mean_ci(x,a)
        case(2)
            r=el_variance_ci(x,a)
        case(3)
            r=el_skew_ci(x,a)
        case(4)
            r=el_kurt_ci(x,a)
        case(5)
            r=el_correlation_ci(x,y,a)
        case default
            error stop 'Invalid mode'
        end select
    end function fit
    function weighted_stat(x,y,w,mode) result(v)
        real(dp), intent(in) :: x(:),y(:),w(:)
        integer, intent(in) :: mode
        real(dp) :: v,d(size(x)),e(size(x)),mu,s
        mu=dot_product(w,x)
        d=x-mu; s=dot_product(w,d*d)
        select case(mode)
        case(1)
            v=mu
        case(2)
            v=s
        case(3)
            v=dot_product(w,(d/sqrt(s))**3)
        case(4)
            v=dot_product(w,(d/sqrt(s))**4)-3.0_dp
        case(5)
            e=y-dot_product(w,y)
            v=dot_product(w,d*e)/sqrt(s*dot_product(w,e*e))
        case default
            error stop 'Invalid mode'
        end select
    end function weighted_stat
    subroutine check(got,want,tol,label)
        real(dp), intent(in) :: got,want,tol
        character(len=*), intent(in) :: label
        real(dp) :: err
        err=abs(got-want)/max(1.0_dp,abs(want))
        if (.not.ieee_is_finite(got) .or. err>tol) then
            print *, 'Case ',i,mode,trim(label),got,want,err,tol
            error stop 'Reference mismatch'
        end if
        maxerr=max(maxerr,err); checks=checks+1
    end subroutine check
end program test_emplike_ci
