! SPDX-License-Identifier: MIT
program test_linmdd
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_nan
    use statsmodels_martingale_difference, only : linmdd_test, linmdd_test_results, &
        mdd_success, mdd_invalid, mdd_degenerate, mdd_budget
    implicit none
    type(linmdd_test_results) :: t, u
    real(dp), allocatable :: x(:,:), y(:,:), z(:,:), r(:,:), draws(:), bigen(:,:)
    real(dp) :: stat, leverage, nan, err=0.0_dp, truncerr=0.0_dp, physical, expected_p, rtol, rot(2,2)
    real(dp) :: groups(8), group_y(8)
    integer :: io, nc, c, n, p, m, k, b, sd, w, e, ey, rank, i, checks=0, count, nrng
    integer :: total_draws=0, nmethod(4)=0, rankdefs=0
    integer, allocatable :: rng1(:), rng2(:)
    character(len=512) :: path
    character(len=10), parameter :: multipliers(4) = [character(len=10) :: 'rademacher','mammen','normal','rademacher']
    character(len=11), parameter :: methods(4) = [character(len=11) :: 'wild','wild','wild','permutation']
    path='test/fixtures/linmdd_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) n,p,m,k,b,sd,w,e,ey,rank,rtol
        allocate(x(n,p),y(n,m),z(n,k),r(n,m),draws(b))
        read(io,*) x
        read(io,*) y
        read(io,*) z
        read(io,*) r
        read(io,*) stat,leverage,count
        if (b>0) read(io,*) draws
        t=linmdd_test(x,y,z,b,sd,methods(w),multipliers(w),rtol)
        if (t%status/=mdd_success) print *, 'case/status:',c,t%status
        call require(t%status==mdd_success,'status')
        call require(t%nobs==n.and.t%ndim==p.and.t%nresponse==m.and.t%ncontrols==k,'dimensions')
        call require(t%scale_exponent==e.and.t%residual_exponent==ey,'scale exponent')
        if (t%control_rank/=rank) print *, 'ranks:',t%control_rank,rank
        call require(t%control_rank==rank.and.t%residual_df==n-rank,'control rank')
        call require(t%rank_deficient.eqv.(rank<k+1),'rank deficiency')
        if (t%rank_deficient) rankdefs=rankdefs+1
        call near(t%max_leverage,leverage,'maximum leverage')
        call near(maxval(abs(t%scaled_residuals-r)),0.0_dp,'residuals')
        call near(t%scaled_statistic,stat,'observed statistic')
        if (stat>0.0_dp) then
            if (exponent(stat)+e>maxexponent(1.0_dp)) then
                call require(ieee_is_nan(t%statistic).and.t%units_overflow,'unit overflow')
            else if (exponent(stat)+e>=minexponent(1.0_dp)-digits(1.0_dp)) then
                physical=scale(stat,e)
                if (abs(physical)>tiny(1.0_dp)) call near(t%statistic/physical,1.0_dp,'physical units')
            end if
        end if
        call require(t%completed_resamples==b,'completed draws')
        if (b>0) then
            call require(allocated(t%scaled_draws),'draw allocation')
            expected_p=real(count+1,dp)/real(b+1,dp)
            if (t%n_extreme/=count) print *, 'case/counts:',c,t%n_extreme,count
            call require(t%n_extreme==count,'exceedance counts')
            call near(t%pvalue,expected_p,'pvalue')
            call near(t%mcse,sqrt(expected_p*(1.0_dp-expected_p)/real(b+1,dp)),'mcse')
            do i=1,b
                call near(t%scaled_draws(i),draws(i),'resampling draw')
            end do
            total_draws=total_draws+b
        else
            call require(.not.allocated(t%scaled_draws),'no draws requested')
            call require(ieee_is_nan(t%pvalue),'no pvalue requested')
        end if
        nmethod(w)=nmethod(w)+1
        ! Cover every generic interface without resampling twice.
        if (p==1) then
            u=linmdd_test(x(:,1),y,z,0,rtol=rtol)
            call same(u,t,'vector x')
        end if
        if (m==1) then
            u=linmdd_test(x,y(:,1),z,0,rtol=rtol)
            call same(u,t,'vector y')
        end if
        if (k==1) then
            u=linmdd_test(x,y,z(:,1),0,rtol=rtol)
            call same(u,t,'vector z')
        end if
        if (p==1.and.m==1) then
            u=linmdd_test(x(:,1),y(:,1),z,0,rtol=rtol)
            call same(u,t,'vector x y')
        end if
        if (p==1.and.k==1) then
            u=linmdd_test(x(:,1),y,z(:,1),0,rtol=rtol)
            call same(u,t,'vector x z')
        end if
        if (m==1.and.k==1) then
            u=linmdd_test(x,y(:,1),z(:,1),0,rtol=rtol)
            call same(u,t,'vector y z')
        end if
        if (p==1.and.m==1.and.k==1) then
            u=linmdd_test(x(:,1),y(:,1),z(:,1),0,rtol=rtol)
            call same(u,t,'all vectors')
        end if
        deallocate(x,y,z,r,draws)
    end do
    close(io)
    allocate(x(13,2),y(13,2),z(13,2))
    x(:,1)=[(real(i-7,dp),i=1,13)]/6.0_dp
    x(:,2)=sin(x(:,1)*3.0_dp)
    z(:,1)=cos(4.0_dp*x(:,1))
    z(:,2)=sin(5.0_dp*x(:,1))
    y(:,1)=2*z(:,1)-z(:,2)+x(:,1)**2
    y(:,2)=-z(:,1)+x(:,2)**2
    t=linmdd_test(x,y,z,99,12345)
    call require(t%status==mdd_success,'base case')
    call random_seed(size=nrng)
    allocate(rng1(nrng),rng2(nrng))
    call random_seed(get=rng1)
    u=linmdd_test(x,y,z,99,12345)
    call random_seed(get=rng2)
    call require(all(rng1==rng2),'global RNG unchanged')
    call require(all(t%scaled_draws==u%scaled_draws),'reproducible draws')
    u=linmdd_test(x,y+3.0_dp*z-5.0_dp,z,99,12345)
    call require(u%status==mdd_success,'control-span shift')
    call near(u%statistic,t%statistic,'adding control linear combination leaves statistic unchanged')
    call require(u%n_extreme==t%n_extreme,'control-span pvalue')
    u=linmdd_test(8.0_dp*x+10.0_dp,4.0_dp*y+200.0_dp,-8.0_dp*z-15.0_dp,99,12345)
    call require(u%status==mdd_success,'affine status')
    call near(u%statistic/128.0_dp,t%statistic,'affine scaling')
    call require(u%n_extreme==t%n_extreme,'affine pvalue')
    rot=reshape([0.6_dp,0.8_dp,-0.8_dp,0.6_dp],[2,2])
    u=linmdd_test(matmul(x,rot),matmul(y,rot),matmul(z,rot),99,12345)
    call require(u%status==mdd_success,'orthogonal rotation')
    call near(u%statistic,t%statistic,'rotation invariance')
    call require(u%n_extreme==t%n_extreme,'rotation pvalue')
    u=linmdd_test(x,y,z,99,12345,method='permutation')
    call require(u%status==mdd_success,'permutation status')
    call near(u%statistic,t%statistic,'observed statistic independent of inference method')
    t=linmdd_test(x,y,z,99,12345,method='permutation')
    call require(all(t%scaled_draws==u%scaled_draws),'reproducible permutations')
    u=linmdd_test(x,y,z,-1)
    call require(u%status==mdd_invalid,'negative count')
    u=linmdd_test(x,y,z,seed=0)
    call require(u%status==mdd_invalid,'invalid seed')
    u=linmdd_test(x,y,z,seed=2147483647)
    call require(u%status==mdd_invalid,'upper seed')
    u=linmdd_test(x,y,z,wild='rademacher-extra')
    call require(u%status==mdd_invalid,'invalid multiplier')
    u=linmdd_test(x,y,z,method='permutation-extra')
    call require(u%status==mdd_invalid,'invalid method')
    u=linmdd_test(x,y,z,rtol=0.0_dp)
    call require(u%status==mdd_invalid,'invalid tolerance')
    u=linmdd_test(x,y(:7,:),z)
    call require(u%status==mdd_invalid,'shape mismatch y')
    u=linmdd_test(x,y,z(:7,:))
    call require(u%status==mdd_invalid,'shape mismatch z')
    u=linmdd_test(x(:3,:),y(:3,:),z(:3,:))
    call require(u%status==mdd_invalid,'short sample')
    u=linmdd_test(x(:,:0),y,z)
    call require(u%status==mdd_invalid,'empty x')
    u=linmdd_test(x,y(:,:0),z)
    call require(u%status==mdd_invalid,'empty y')
    u=linmdd_test(x,y,z(:,:0))
    call require(u%status==mdd_invalid,'empty z')
    u=linmdd_test(0.0_dp*x,y,z)
    call require(u%status==mdd_degenerate.and.ieee_is_nan(u%pvalue),'constant x')
    u=linmdd_test(x,0.0_dp*y,z)
    call require(u%status==mdd_degenerate,'constant y')
    u=linmdd_test(x,3.0_dp*z+1.0_dp,z)
    call require(u%status==mdd_degenerate,'exactly fitted response')
    u=linmdd_test(x,y,0.0_dp*z,0)
    call require(u%status==mdd_success.and.u%control_rank==1.and.u%rank_deficient,'constant controls')
    allocate(bigen(13,13))
    bigen=0.0_dp
    do i=1,13
        bigen(i,i)=1.0_dp
    end do
    u=linmdd_test(x,y,bigen,0)
    call require(u%status==mdd_degenerate.and.u%residual_df==0,'saturated controls')
    deallocate(bigen)
    ! A fully controlled two-group geometry has an exactly zero statistic
    ! for every refitted wild draw. Numerical roundoff is not evidence.
    groups=[0.0_dp,0.0_dp,0.0_dp,0.0_dp,1.0_dp,1.0_dp,1.0_dp,1.0_dp]
    group_y=[1.0_dp,-1.0_dp,3.0_dp,-3.0_dp,-2.0_dp,2.0_dp,4.0_dp,-4.0_dp]
    u=linmdd_test(groups,group_y,groups,99,12345)
    call require(u%status==mdd_success,'zero kernel after control projection')
    call require(u%pvalue==1.0_dp.and.u%n_extreme==99,'exact controlled ties')
    call near(u%scaled_statistic,0.0_dp,'zero observed statistic')
    call near(maxval(abs(u%scaled_draws)),0.0_dp,'zero bootstrap statistics')
    u=linmdd_test(x,y,z,1000001)
    call require(u%status==mdd_budget,'resample guard')
    allocate(bigen(3000,1))
    bigen=1.0_dp
    u=linmdd_test(bigen,bigen,bigen,0)
    call require(u%status==mdd_budget,'dense memory guard')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    z(1,1)=nan
    u=linmdd_test(x,y,z)
    call require(u%status==mdd_invalid,'nonfinite data')
    z(1,1)=0.0_dp
    u=linmdd_test(x,y,z,rtol=nan)
    call require(u%status==mdd_invalid,'nonfinite tolerance')
    print '(a,i0,a,i0,a,i0,a,i0,a,es12.4)', &
        'PASS: ',nc,' cases, ',total_draws,' draws, ',rankdefs,' rank-deficient designs, ',checks, &
        ' checks; max scaled error ',err
    print *, 'Method counts:',nmethod
    print '(a,es12.4)', 'Deliberately truncated near-collinear basis discrepancy: ',truncerr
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
        real(dp) :: delta, tolerance
        delta=abs(got-want)/max(1.0_dp,abs(want))
        tolerance=5.0e-11_dp
        if (c==nc) then
            ! Pivoted QR and SVD deliberately truncate different directions
            ! in the near-collinear case; exact agreement is not expected.
            truncerr=max(truncerr,delta)
            tolerance=5.0e-9_dp
        else
            err=max(err,delta)
        end if
        if (.not.(delta<=tolerance)) print *, 'values:',got,want,delta
        call require(delta<=tolerance,message)
    end subroutine near
    subroutine same(a,b,description)
        type(linmdd_test_results), intent(in) :: a
        type(linmdd_test_results), intent(in) :: b
        character(len=*), intent(in) :: description
        call require(a%status==mdd_success,description)
        call near(a%scaled_statistic,b%scaled_statistic,description)
    end subroutine same
end program test_linmdd
