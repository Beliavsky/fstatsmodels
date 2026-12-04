! SPDX-License-Identifier: MIT
program test_mdd
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_nan
    use statsmodels_martingale_difference, only : mdd_statistics, mdd_test, mdd_results, mdd_test_results, &
        mdd_success, mdd_invalid, mdd_degenerate, mdd_budget
    implicit none
    type(mdd_results) :: s, h
    type(mdd_test_results) :: t, v
    real(dp), allocatable :: x(:,:), y(:), draws(:), big(:)
    real(dp) :: expected(11), nan, inf, err=0.0_dp, sc
    integer :: io, nc, c, n, p, b, sd, m, uflag, degflag, overflag, j, checks=0, nrng
    integer, allocatable :: rng1(:), rng2(:)
    character(len=512) :: path
    character(len=11), parameter :: methods(*) = [character(len=11) :: 'rademacher','mammen','normal','rademacher']
    path='test/fixtures/mdd_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) n,p,b,sd,m,uflag,degflag,overflag
        allocate(x(n,p),y(n),draws(b))
        read(io,*) x
        read(io,*) y
        read(io,*) expected
        s=mdd_statistics(x,y)
        call require(s%status==mdd_success,'statistics status')
        call require(s%nobs==n.and.s%ndim==p,'dimensions')
        call require(s%unbiased_available.eqv.(uflag==1),'unbiased available')
        call require(s%unbiased_nondegenerate.eqv.(degflag==1),'unbiased nondegenerate')
        call require(s%units_overflow.eqv.(overflag==1),'units overflow')
        call near(s%mdd2,expected(1),abs(expected(1)),'MDD squared')
        call near(s%mdd,expected(2),abs(expected(2)),'MDD')
        call near(s%mdc2,expected(3),1.0_dp,'MDC squared')
        call near(s%mdc,expected(4),1.0_dp,'MDC')
        call near(s%distance_variance_x,expected(5),abs(expected(5)),'distance variance')
        call near(s%variance_y,expected(6),abs(expected(6)),'response variance')
        sc=abs(expected(7))
        if (.not.ieee_is_nan(expected(1))) sc=max(sc,abs(expected(1)))
        call near(s%mdd2_unbiased,expected(7),sc,'unbiased MDD squared')
        call near(s%mdc2_unbiased,expected(8),1.0_dp,'unbiased MDC squared')
        if (p==1) then
            h=mdd_statistics(x(:,1),y)
            call near(h%mdc2,s%mdc2,1.0_dp,'vector generic')
            call near(h%mdc2_unbiased,s%mdc2_unbiased,1.0_dp,'vector generic U')
        end if
        if (m==4) then
            t=mdd_test(x,y,b,sd,method='permutation')
        else
            t=mdd_test(x,y,b,sd,wild=methods(m))
        end if
        if (n<4) then
            call require(t%status==mdd_invalid,'short test')
        else if (degflag==0) then
            call require(t%status==mdd_degenerate,'degenerate test')
        else
            call require(t%status==mdd_success,'test status')
            call require(t%nresamples==b.and.t%seed==sd,'test options')
            call near(t%statistic,expected(9),1.0_dp,'observed statistic')
            call near(t%pvalue,expected(10),1.0_dp,'pvalue')
            call near(t%mcse,expected(11),1.0_dp,'Monte Carlo standard error')
            if (b>0) then
                read(io,*) draws
                call require(allocated(t%draws),'allocated draws')
                do j=1,b
                    call near(t%draws(j),draws(j),1.0_dp,'draw')
                end do
                call require(t%n_extreme==nint(expected(10)*real(b+1,dp))-1,'exceedance count')
            else
                call require(.not.allocated(t%draws),'no draws')
            end if
        end if
        deallocate(x,y,draws)
    end do
    close(io)
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    y=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp]
    t=mdd_test(y,y*y,nresamples=-1)
    call require(t%status==mdd_invalid,'negative count')
    t=mdd_test(y,y*y,seed=0)
    call require(t%status==mdd_invalid,'invalid seed')
    t=mdd_test(y,y*y,seed=2147483647)
    call require(t%status==mdd_invalid,'upper seed')
    t=mdd_test(y,y*y,method='unknown')
    call require(t%status==mdd_invalid,'invalid method')
    t=mdd_test(y,y*y,wild='unknown')
    call require(t%status==mdd_invalid,'invalid multiplier')
    t=mdd_test(y,y(2:))
    call require(t%status==mdd_invalid,'shape mismatch')
    s=mdd_statistics([nan,1.0_dp],[1.0_dp,2.0_dp])
    call require(s%status==mdd_invalid,'NaN')
    s=mdd_statistics([0.0_dp,1.0_dp],[1.0_dp,inf])
    call require(s%status==mdd_invalid,'infinite')
    allocate(x(8,0))
    s=mdd_statistics(x,y)
    call require(s%status==mdd_invalid,'empty predictor')
    deallocate(x)
    t=mdd_test(y,y*y,nresamples=1000001)
    call require(t%status==mdd_budget,'resample guard')
    allocate(big(30000))
    big=1.0_dp
    s=mdd_statistics(big,big)
    call require(s%status==mdd_budget,'work guard')
    deallocate(big)
    call random_seed(size=nrng)
    allocate(rng1(nrng),rng2(nrng))
    call random_seed(get=rng1)
    t=mdd_test(y,y*y,99,12345)
    v=mdd_test(y,y*y,99,12345)
    call random_seed(get=rng2)
    call require(all(rng1==rng2),'global RNG unchanged')
    call require(all(t%draws==v%draws),'reproducibility')
    ! Invariance under separate shifts, signed scaling and orthogonal rotations.
    allocate(x(8,2))
    x(:,1)=y
    x(:,2)=sin(y)
    s=mdd_statistics(x,y*y)
    h=mdd_statistics(3.0_dp*x(:,[2,1])+100.0_dp,-2.0_dp*y*y+300.0_dp)
    call near(s%mdc2,h%mdc2,1.0_dp,'affine invariance')
    call near(s%mdc2_unbiased,h%mdc2_unbiased,1.0_dp,'affine invariance U')
    call near(12.0_dp*s%mdd2,h%mdd2,abs(h%mdd2),'units transformation')
    ! Strong nonlinear mean dependence should be detected despite zero linear trend.
    deallocate(x,y)
    allocate(y(121),big(121))
    do j=1,121
        big(j)=real(j-61,dp)/60.0_dp
    end do
    y=big**2
    t=mdd_test(big,y,199,1001)
    call require(t%status==mdd_success.and.t%pvalue<=0.01_dp,'nonlinear alternative')
    write(*,'(a,i0,a,i0,a,es12.4)') 'PASS: ',nc,' datasets; ',checks,' checks; max scaled error ',err
contains
    subroutine require(ok,what)
        logical,intent(in) :: ok
        character(len=*),intent(in) :: what
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL case ',c,': ',what
            error stop 1
        end if
    end subroutine require
    subroutine near(a,b,scale,what)
        real(dp),intent(in) :: a
        real(dp),intent(in) :: b
        real(dp),intent(in) :: scale
        character(len=*),intent(in) :: what
        real(dp) :: d
        if (ieee_is_nan(b)) then
            call require(ieee_is_nan(a),what)
            return
        end if
        d=abs(a-b)/max(abs(b),scale,tiny(1.0_dp))
        if (.not.(d<=3.0e-11_dp)) print *, 'actual/expected/scaled error: ',a,b,d
        call require(d<=3.0e-11_dp,what)
        err=max(err,d)
    end subroutine near
end program test_mdd
