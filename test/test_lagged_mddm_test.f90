! SPDX-License-Identifier: MIT
program test_lagged_mddm_test
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_martingale_difference, only : lagged_mddm_test, lagged_mddm_test_results, &
        mdd_success, mdd_invalid, mdd_budget
    implicit none
    type(lagged_mddm_test_results) :: t, u
    real(dp), allocatable :: y(:,:), e(:,:), a(:,:,:), s(:,:), w(:), draws(:,:), ld(:,:,:), big(:), by(:,:)
    integer, allocatable :: lc(:,:), rng1(:), rng2(:)
    real(dp) :: agg(4), err=0.0_dp, expected_p, nan, q(2,2)
    integer :: io, nc, c, nt, ne, p, m, l, first, b, sd, method, ex, j, i, k, checks=0, total_draws=0
    integer :: counts(4), nseed
    character(len=512) :: path
    character(len=10), parameter :: methods(3) = [character(len=10) :: 'rademacher','mammen','normal']
    path='test/fixtures/lagged_mddm_test_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) nt,ne,p,m,l,first,b,sd,method,ex
        allocate(y(nt,p),e(ne,m),a(m,m,l+1),s(2,l+1),w(l),ld(2,l,b),draws(4,b),lc(2,l))
        read(io,*) y
        read(io,*) e
        read(io,*) w
        read(io,*) a
        read(io,*) s
        read(io,*) agg
        read(io,*) counts
        read(io,*) lc
        if (b>0) then
            read(io,*) ld
            read(io,*) draws
        end if
        t=lagged_mddm_test(y,e,l,first,nresamples=b,seed=sd,wild=methods(method),known_mean=.true.)
        if (t%status/=mdd_success) print *, 'status/case: ',t%status,c
        call require(t%status==mdd_success,'status')
        call require(t%nobs==nt-first+1.and.t%first==first.and.t%max_lag==l,'alignment')
        call require(t%nseries==p.and.t%nresponse==m,'dimensions')
        call require(t%scale_exponent==ex,'scale exponent')
        call require(t%completed_resamples==b,'completed draws')
        do j=1,l
            call near(t%lag_weights(j),w(j),'weight')
            call near(maxval(abs(t%scaled_lag_matrices(:,:,j)-a(:,:,j))),0.0_dp,'lag matrix')
            do i=1,2
                call near(t%scaled_lag_statistic(i,j),s(i,j),'lag norm')
            end do
        end do
        call near(maxval(abs(t%scaled_joint_matrix-a(:,:,l+1))),0.0_dp,'joint matrix')
        do i=1,4
            call near(t%scaled_statistic(i),agg(i),'aggregate statistic')
            if (agg(i)>0.0_dp) then
                if (exponent(agg(i))+ex>maxexponent(1.0_dp)) then
                    call require(ieee_is_nan(t%statistic(i)).and.t%units_overflow,'overflow')
                else if (exponent(agg(i))+ex>=minexponent(1.0_dp)-digits(1.0_dp)) then
                    call near(t%statistic(i)/max(abs(scale(agg(i),ex)),tiny(1.0_dp)), &
                        scale(agg(i),ex)/max(abs(scale(agg(i),ex)),tiny(1.0_dp)),'physical units')
                end if
            end if
        end do
        if (b>0) then
            if (any(t%n_extreme/=counts)) print *, 'aggregate counts:',t%n_extreme,counts
            call require(all(t%n_extreme==counts),'aggregate counts')
            if (any(t%lag_n_extreme/=lc)) print *, 'lag counts:',t%lag_n_extreme,lc
            call require(all(t%lag_n_extreme==lc),'lag counts')
            do i=1,4
                expected_p=real(counts(i)+1,dp)/real(b+1,dp)
                call near(t%pvalue(i),expected_p,'aggregate pvalue')
                call near(t%mcse(i),sqrt(expected_p*(1.0_dp-expected_p)/real(b+1,dp)),'aggregate mcse')
                do j=1,b
                    call near(t%scaled_draws(i,j),draws(i,j),'aggregate draw')
                end do
            end do
            do j=1,l
                do i=1,2
                    expected_p=real(lc(i,j)+1,dp)/real(b+1,dp)
                    call near(t%lag_pvalue(i,j),expected_p,'lag pvalue')
                    call near(t%lag_mcse(i,j),sqrt(expected_p*(1.0_dp-expected_p)/real(b+1,dp)),'lag mcse')
                    do k=1,b
                        call near(t%scaled_lag_draws(i,j,k),ld(i,j,k),'lag draw')
                    end do
                end do
            end do
            total_draws=total_draws+b
        else
            call require(.not.allocated(t%scaled_draws),'no draws')
            call require(all(ieee_is_nan(t%pvalue)),'no pvalues')
        end if
        u=lagged_mddm_test(y,e,l,first,joint=.false.,nresamples=b,seed=sd,wild=methods(method),known_mean=.true.)
        call require(u%status==mdd_success.and..not.allocated(u%joint_matrix),'pairwise only')
        call require(all(ieee_is_nan(u%statistic(3:4))).and.all(ieee_is_nan(u%pvalue(3:4))),'joint omitted')
        call near(maxval(abs(u%scaled_statistic(:2)-t%scaled_statistic(:2))),0.0_dp,'pairwise agreement')
        if (b>0) call require(all(u%scaled_draws(:2,:)==t%scaled_draws(:2,:)),'shared pairwise draws')
        if (p==1) then
            u=lagged_mddm_test(y(:,1),e,l,first,nresamples=b,seed=sd,wild=methods(method),known_mean=.true.)
            call require(u%status==mdd_success,'vector series')
            call near(maxval(abs(u%scaled_statistic-t%scaled_statistic)),0.0_dp,'vector series agreement')
        end if
        if (m==1) then
            u=lagged_mddm_test(y,e(:,1),l,first,nresamples=b,seed=sd,wild=methods(method),known_mean=.true.)
            call require(u%status==mdd_success,'vector residuals')
            call near(maxval(abs(u%scaled_statistic-t%scaled_statistic)),0.0_dp,'vector residual agreement')
            call require(t%scaled_statistic(1)==t%scaled_statistic(2),'scalar pairwise norms')
            call require(t%scaled_statistic(3)==t%scaled_statistic(4),'scalar joint norms')
            if (p==1) then
                u=lagged_mddm_test(y(:,1),e(:,1),l,first,nresamples=b,seed=sd,wild=methods(method),known_mean=.true.)
                call require(u%status==mdd_success,'both vectors')
                call near(maxval(abs(u%scaled_statistic-t%scaled_statistic)),0.0_dp,'both vector agreement')
            end if
        end if
        if (l==1) then
            call require(all(t%scaled_statistic(:2)==t%scaled_statistic(3:4)),'one-lag identity')
            if (b>0) call require(all(t%scaled_draws(:2,:)==t%scaled_draws(3:4,:)),'one-lag draw identity')
        end if
        deallocate(y,e,a,s,w,ld,draws,lc)
    end do
    close(io)
    allocate(y(16,2),e(14,2))
    y(:,1)=[(sin(real(i,dp)),i=1,16)]
    y(:,2)=[(cos(real(i*i,dp)),i=1,16)]
    e(:,1)=y(:14,1)**2
    e(:,2)=y(2:15,2)*e(:,1)
    t=lagged_mddm_test(y,e,2,nresamples=19,known_mean=.true.)
    call require(t%status==mdd_success.and.t%first==3,'default alignment')
    call random_seed(size=nseed)
    allocate(rng1(nseed),rng2(nseed))
    call random_seed(get=rng1)
    u=lagged_mddm_test(y,e,2,nresamples=19,known_mean=.true.)
    call random_seed(get=rng2)
    call require(all(rng1==rng2),'global RNG unchanged')
    call require(all(t%scaled_draws==u%scaled_draws),'reproducibility')
    q=reshape([0.6_dp,0.8_dp,-0.8_dp,0.6_dp],[2,2])
    u=lagged_mddm_test(matmul(y,q),matmul(e,q),2,nresamples=19,known_mean=.true.)
    call require(u%status==mdd_success,'rotation status')
    call near(maxval(abs(u%statistic-t%statistic)),0.0_dp,'rotation invariance')
    call require(all(t%n_extreme==u%n_extreme),'rotation pvalues')
    u=lagged_mddm_test(-8.0_dp*y+100.0_dp,4.0_dp*e-200.0_dp,2,nresamples=19,known_mean=.true.)
    call require(u%status==mdd_success,'affine status')
    call near(maxval(abs(u%statistic/128.0_dp-t%statistic)),0.0_dp,'affine scaling')
    call require(all(t%n_extreme==u%n_extreme),'affine pvalues')
    u=lagged_mddm_test(y,e,2,nresamples=19)
    call require(u%status==mdd_invalid,'known mean guard')
    u=lagged_mddm_test(y,e,2)
    call require(u%status==mdd_success.and.all(ieee_is_nan(u%pvalue)),'fitted residual statistic only')
    u=lagged_mddm_test(y,e,0)
    call require(u%status==mdd_invalid,'zero lag')
    u=lagged_mddm_test(y,e,10)
    call require(u%status==mdd_invalid,'negative lag weight avoided')
    u=lagged_mddm_test(y,e,2,first=2)
    call require(u%status==mdd_invalid,'invalid first')
    u=lagged_mddm_test(y(:10,:),e,2)
    call require(u%status==mdd_invalid,'unaligned residuals')
    u=lagged_mddm_test(y,e,2,seed=0)
    call require(u%status==mdd_invalid,'invalid seed')
    u=lagged_mddm_test(y,e,2,wild='invalid')
    call require(u%status==mdd_invalid,'invalid multiplier')
    u=lagged_mddm_test(y,e,2,nresamples=1000001,known_mean=.true.)
    call require(u%status==mdd_budget,'resampling guard')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    e(2,1)=nan
    u=lagged_mddm_test(y,e,2)
    call require(u%status==mdd_invalid,'nonfinite residual')
    e(2,1)=0.0_dp
    y(2,1)=nan
    u=lagged_mddm_test(y,e,2)
    call require(u%status==mdd_invalid,'nonfinite lag')
    allocate(big(100001),by(100000,2))
    big(:50000)=0.0_dp
    big(50001:)=1.0_dp
    by(:,1)=big(:100000)
    by(:,2)=-2.0_dp*big(:100000)
    t=lagged_mddm_test(big,by,1)
    call require(t%status==mdd_success.and.t%nobs==100000,'large sorted case')
    do i=1,4
        call near(t%statistic(i)/100000.0_dp,0.625_dp,'large analytic norm')
    end do
    t=lagged_mddm_test(big,by,2)
    call require(t%status==mdd_budget,'joint memory guard')
    t=lagged_mddm_test(big,by,2,joint=.false.)
    call require(t%status==mdd_success,'large scalar pairwise')
    print '(a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',nc,' cases, ',total_draws,' shared draws, ',checks, &
        ' checks; max scaled error ',err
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
end program test_lagged_mddm_test
