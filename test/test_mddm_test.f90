! SPDX-License-Identifier: MIT
program test_mddm_test
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels_martingale_difference, only : mddm_test, mddm_test_results, mddm_fit, mddm_results, &
        mdd_success, mdd_invalid, mdd_degenerate, mdd_budget
    implicit none
    type(mddm_test_results) :: t, u
    type(mddm_results) :: fit
    real(dp), allocatable :: x(:,:), y(:,:), a(:,:), draws(:,:), big(:), by(:,:)
    real(dp) :: stat(3), expected_p(3), nan, q(2,2), err=0.0_dp, physical
    integer :: io, nc, c, n, p, m, b, sd, w, e, i, j, checks=0, total_draws=0, counts(3), nrng
    integer, allocatable :: rng1(:), rng2(:)
    character(len=512) :: path
    character(len=10), parameter :: methods(3) = [character(len=10) :: 'rademacher','mammen','normal']
    path='test/fixtures/mddm_test_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) n,p,m,b,sd,w,e
        allocate(x(n,p),y(n,m),a(m,m),draws(3,b))
        read(io,*) x
        read(io,*) y
        read(io,*) a
        read(io,*) stat
        read(io,*) counts
        if (b>0) read(io,*) draws
        t=mddm_test(x,y,b,sd,methods(w))
        if (t%status/=mdd_success) print *, 'case/status:',c,t%status
        call require(t%status==mdd_success,'status')
        call require(t%nobs==n.and.t%ndim==p.and.t%nresponse==m,'dimensions')
        call require(t%scale_exponent==e,'scale exponent')
        call require(t%used_sort.eqv.(p==1),'sorted path')
        call require(t%completed_resamples==b,'completed draws')
        do i=1,m
            do j=1,m
                call near(t%scaled_matrix(i,j),a(i,j),'matrix')
            end do
        end do
        do i=1,3
            call near(t%scaled_statistic(i),stat(i),'observed norm')
            if (stat(i)>0.0_dp) then
                if (exponent(stat(i))+e>maxexponent(1.0_dp)) then
                    call require(ieee_is_nan(t%statistic(i)).and.t%units_overflow,'unit overflow')
                else if (exponent(stat(i))+e>=minexponent(1.0_dp)-digits(1.0_dp)) then
                    physical=scale(stat(i),e)
                    if (physical/=0.0_dp) call near(t%statistic(i)/physical,1.0_dp,'physical units')
                end if
            end if
        end do
        fit=mddm_fit(x,y,n_components=0)
        call require(fit%status==mdd_success,'existing estimator')
        call near(maxval(abs(t%scaled_matrix-fit%scaled_matrix)),0.0_dp,'existing matrix agreement')
        if (b>0) then
            call require(allocated(t%scaled_draws),'draw allocation')
            expected_p=real(counts+1,dp)/real(b+1,dp)
            if (any(t%n_extreme/=counts)) print *, 'case/counts:',c,t%n_extreme,counts
            call require(all(t%n_extreme==counts),'exceedance counts')
            do i=1,3
                call near(t%pvalue(i),expected_p(i),'pvalue')
                call near(t%mcse(i),sqrt(expected_p(i)*(1.0_dp-expected_p(i))/real(b+1,dp)),'mcse')
                do j=1,b
                    call near(t%scaled_draws(i,j),draws(i,j),'bootstrap draw')
                end do
            end do
            total_draws=total_draws+b
        else
            call require(.not.allocated(t%scaled_draws),'no draws requested')
            call require(all(ieee_is_nan(t%pvalue)),'no pvalue requested')
        end if
        if (p==1) then
            u=mddm_test(x(:,1),y,b,sd,methods(w))
            call require(u%status==mdd_success,'vector x overload')
            call near(maxval(abs(u%scaled_statistic-t%scaled_statistic)),0.0_dp,'vector x agreement')
        end if
        if (m==1) then
            u=mddm_test(x,y(:,1),b,sd,methods(w))
            call require(u%status==mdd_success,'vector y overload')
            call near(maxval(abs(u%scaled_statistic-t%scaled_statistic)),0.0_dp,'vector y agreement')
            if (p==1) then
                u=mddm_test(x(:,1),y(:,1),b,sd,methods(w))
                call require(u%status==mdd_success,'both vector overload')
                call near(maxval(abs(u%scaled_statistic-t%scaled_statistic)),0.0_dp,'both vector agreement')
            end if
            call require(all(t%scaled_statistic==t%scaled_statistic(1)),'scalar norms coincide')
        end if
        deallocate(x,y,a,draws)
    end do
    close(io)
    allocate(x(8,2),y(8,2))
    x(:,1)=[(real(i-4,dp),i=1,8)]
    x(:,2)=sin(x(:,1))
    y(:,1)=x(:,1)**2
    y(:,2)=cos(x(:,1))
    t=mddm_test(x,y,99,12345)
    call random_seed(size=nrng)
    allocate(rng1(nrng),rng2(nrng))
    call random_seed(get=rng1)
    u=mddm_test(x,y,99,12345)
    call random_seed(get=rng2)
    call require(all(rng1==rng2),'global RNG unchanged')
    call require(all(t%scaled_draws==u%scaled_draws),'reproducible draws')
    q=reshape([0.6_dp,0.8_dp,-0.8_dp,0.6_dp],[2,2])
    u=mddm_test(matmul(x,q),matmul(y,q),99,12345)
    call require(u%status==mdd_success,'rotated status')
    call near(maxval(abs(u%statistic-t%statistic)),0.0_dp,'orthogonal invariance')
    call require(all(u%n_extreme==t%n_extreme),'rotated pvalues')
    u=mddm_test(-8.0_dp*x+100.0_dp,4.0_dp*y-200.0_dp,99,12345)
    call require(u%status==mdd_success,'affine status')
    call near(maxval(abs(u%statistic/128.0_dp-t%statistic)),0.0_dp,'affine scaling')
    call require(all(u%n_extreme==t%n_extreme),'scaled pvalues')
    u=mddm_test(x,y,-1)
    call require(u%status==mdd_invalid,'negative count')
    u=mddm_test(x,y,seed=0)
    call require(u%status==mdd_invalid,'invalid seed')
    u=mddm_test(x,y,seed=2147483647)
    call require(u%status==mdd_invalid,'upper seed')
    u=mddm_test(x,y,wild='rademacher-extra')
    call require(u%status==mdd_invalid,'invalid multiplier')
    u=mddm_test(x,y(:7,:))
    call require(u%status==mdd_invalid,'shape mismatch')
    u=mddm_test(x(:3,:),y(:3,:))
    call require(u%status==mdd_invalid,'short sample')
    u=mddm_test(x(:,:0),y)
    call require(u%status==mdd_invalid,'empty x')
    u=mddm_test(x,y(:,:0))
    call require(u%status==mdd_invalid,'empty y')
    u=mddm_test(0.0_dp*x,y)
    call require(u%status==mdd_degenerate.and.all(ieee_is_nan(u%pvalue)),'constant x')
    u=mddm_test(x,0.0_dp*y)
    call require(u%status==mdd_degenerate,'constant y')
    u=mddm_test(x,y,1000001)
    call require(u%status==mdd_budget,'resample guard')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    y(1,1)=nan
    u=mddm_test(x,y)
    call require(u%status==mdd_invalid,'nonfinite data')
    allocate(big(100000),by(100000,2))
    big(:50000)=0.0_dp
    big(50001:)=1.0_dp
    by(:,1)=big
    by(:,2)=-2.0_dp*big
    t=mddm_test(big,by,0)
    call require(t%status==mdd_success.and.t%used_sort,'large sorted case')
    do i=1,3
        call near(t%statistic(i)/100000.0_dp,0.625_dp,'large analytic norm')
    end do
    t=mddm_test(by,by,0)
    call require(t%status==mdd_budget,'dense memory guard')
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',nc,' cases, ',total_draws,' draws, ',checks,' checks; max scaled error ',err
contains
    subroutine require(ok,message)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: message
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL: ',message,' case ',c
            error stop 1
        end if
    end subroutine require
    subroutine near(got,want,message)
        real(dp), intent(in) :: got
        real(dp), intent(in) :: want
        character(len=*), intent(in) :: message
        real(dp) :: delta
        delta=abs(got-want)/max(1.0_dp,abs(want))
        err=max(err,delta)
        if (.not.(delta<=5.0e-10_dp)) print *, 'values:',got,want,delta
        call require(delta<=5.0e-10_dp,message)
    end subroutine near
end program test_mddm_test
