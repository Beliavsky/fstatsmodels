! SPDX-License-Identifier: MIT
module mddm_refit_test_callbacks
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    implicit none
    integer :: calls = 0, fail_at = -1
    logical :: return_nan = .false.
    real(dp), allocatable :: fixed_design(:,:)
contains
    subroutine sin_fit(design,response,residuals,status)
        real(dp), intent(in) :: design(:,:)
        real(dp), intent(in) :: response(:,:)
        real(dp), intent(out) :: residuals(:,:)
        integer, intent(out) :: status
        real(dp) :: z(size(design,1)),den,rn
        integer :: j
        calls=calls+1
        status=0
        if (calls==fail_at) then
            status=29
            return
        end if
        if (return_nan) then
            residuals=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        if (allocated(fixed_design)) then
            if (any(shape(fixed_design)/=shape(design))) error stop 'design shape changed'
            if (any(fixed_design/=design)) error stop 'fixed design changed'
        end if
        rn=real(size(design,1),dp)
        z=sin(design(:,1)); z=z-sum(z)/rn
        den=sum(z*z)
        do j=1,size(response,2)
            residuals(:,j)=response(:,j)-sum(response(:,j))/rn
            if (den>0.0_dp) residuals(:,j)=residuals(:,j)-z*(dot_product(z,residuals(:,j))/den)
        end do
    end subroutine sin_fit
end module mddm_refit_test_callbacks

program test_mddm_refit
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_martingale_difference, only : mddm_refit_results, mddm_refit_test, var_mddm_test, &
        mdd_success, mdd_invalid, mdd_budget, mdd_degenerate, mdd_refit_failure, &
        lagged_mddm_test, lagged_mddm_test_results
    use mddm_refit_test_callbacks, only : sin_fit,calls,fail_at,return_nan,fixed_design
    implicit none
    type(mddm_refit_results) :: t,u
    type(lagged_mddm_test_results) :: old
    real(dp), allocatable :: y(:,:),z(:,:),r(:,:),a(:,:,:),s(:,:),w(:),draws(:,:),ld(:,:,:),big(:)
    integer, allocatable :: lc(:,:),rng1(:),rng2(:)
    real(dp) :: agg(4),err=0.0_dp, expected_p, nan, x(30,2),d(29,2),dc(29,1),empty(30,0)
    integer :: io,nc,c,nt,p,nfit,k,l,first,b,sd,method,lags,trend,drop,custom,rank,er,ex,j,i,h,delta
    integer :: counts(4),nseed,checks=0,total_draws=0,rank_deficient=0,callback_draws=0
    character(len=512) :: path
    character(len=10), parameter :: methods(3)=[character(len=10)::'rademacher','mammen','normal']
    character(len=3), parameter :: trends(0:3)=[character(len=3)::'n','c','ct','ctt']
    path='test/fixtures/mddm_refit_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=io,file=trim(path),status='old',action='read')
    read(io,*) nc
    do c=1,nc
        read(io,*) nt,p,nfit,k,l,first,b,sd,method,lags,trend,drop,custom,rank,er,ex
        allocate(y(nt,p),z(nfit,k),r(nfit,p),a(p,p,l+1),s(2,l+1),w(l),ld(2,l,b),draws(4,b),lc(2,l))
        read(io,*) y
        if (k>0) read(io,*) z
        read(io,*) r; read(io,*) w; read(io,*) a; read(io,*) s; read(io,*) agg; read(io,*) counts; read(io,*) lc
        if (b>0) then
            read(io,*) ld; read(io,*) draws
        end if
        if (custom==1) then
            calls=0; fixed_design=z
            t=mddm_refit_test(y,z,l,refit=sin_fit,first=first,nresamples=b,seed=sd,wild=methods(method))
            call require(calls==b+1,'callback called on every draw')
            call require(t%custom_model.and.t%design_rank==-1,'callback metadata')
            deallocate(fixed_design)
            callback_draws=callback_draws+b
        else if (lags>=0) then
            t=var_mddm_test(y,lags,l,trend=trends(trend),hold_back=drop,first=first,nresamples=b,seed=sd,wild=methods(method))
            call require(t%var_lags==lags.and.t%trend==trends(trend),'VAR metadata')
        else
            t=mddm_refit_test(y,z,l,first=first,nresamples=b,seed=sd,wild=methods(method))
        end if
        if (t%status/=mdd_success) print *, 'status:',t%status,t%failed_draw,t%callback_status
        call require(t%status==mdd_success,'status')
        call require(t%first==first.and.t%fit_nobs==nfit.and.t%fit_first==drop+1,'alignment')
        call require(t%nobs==nt-first+1.and.t%completed_refits==b.and.t%completed_resamples==b,'counts')
        call require(.not.t%known_mean,'estimated model')
        if (custom==0) then
            call require(t%design_rank==rank.and.t%residual_df==nfit-rank,'rank')
            call require(t%rank_deficient.eqv.(rank<k),'deficiency flag')
            if (rank<k) rank_deficient=rank_deficient+1
        end if
        call near(maxval(abs(scale(t%scaled_residuals,t%residual_exponent-er)-r)),0.0_dp,'residuals')
        delta=t%scale_exponent-ex
        do j=1,l
            call near(t%lag_weights(j),w(j),'weight')
            call near(maxval(abs(scale(t%scaled_lag_matrices(:,:,j),delta)-a(:,:,j))),0.0_dp,'matrix')
            do i=1,2
                call near(scale(t%scaled_lag_statistic(i,j),delta),s(i,j),'lag statistic')
            end do
        end do
        call near(maxval(abs(scale(t%scaled_joint_matrix,delta)-a(:,:,l+1))),0.0_dp,'joint matrix')
        do i=1,4
            call near(scale(t%scaled_statistic(i),delta),agg(i),'aggregate')
        end do
        if (b>0) then
            if (any(t%n_extreme/=counts)) print *, 'aggregate count:',t%n_extreme,counts
            call require(all(t%n_extreme==counts),'aggregate tail counts')
            if (any(t%lag_n_extreme/=lc)) print *, 'lag count:',t%lag_n_extreme,lc
            call require(all(t%lag_n_extreme==lc),'lag tail counts')
            do i=1,4
                expected_p=real(counts(i)+1,dp)/real(b+1,dp)
                call near(t%pvalue(i),expected_p,'pvalue')
                call near(t%mcse(i),sqrt(expected_p*(1.0_dp-expected_p)/real(b+1,dp)),'mcse')
                do h=1,b
                    call near(scale(t%scaled_draws(i,h),delta),draws(i,h),'aggregate draw')
                end do
            end do
            do j=1,l
                do i=1,2
                    call near(t%lag_pvalue(i,j),real(lc(i,j)+1,dp)/real(b+1,dp),'lag pvalue')
                    do h=1,b
                        call near(scale(t%scaled_lag_draws(i,j,h),delta),ld(i,j,h),'lag draw')
                    end do
                end do
            end do
            total_draws=total_draws+b
        else
            call require(.not.allocated(t%scaled_draws).and.all(ieee_is_nan(t%pvalue)),'no draws')
        end if
        if (custom==0) then
            u=mddm_refit_test(y,z,l,first=first,joint=.false.,nresamples=b,seed=sd,wild=methods(method))
            call require(u%status==mdd_success.and..not.allocated(u%joint_matrix),'pairwise only')
            call near(maxval(abs(scale(u%scaled_statistic(:2),u%scale_exponent-t%scale_exponent)- &
                t%scaled_statistic(:2))),0.0_dp,'pairwise agreement')
            if (b>0) call require(all(u%scaled_draws(:2,:)==t%scaled_draws(:2,:)),'shared refits')
            if (p==1.and.lags>=0) then
                u=var_mddm_test(y(:,1),lags,l,trend=trends(trend),hold_back=drop,first=first, &
                    nresamples=b,seed=sd,wild=methods(method))
                call require(u%status==mdd_success,'scalar VAR overload')
                call near(maxval(abs(u%scaled_statistic-t%scaled_statistic)),0.0_dp,'scalar agreement')
            end if
        end if
        deallocate(y,z,r,a,s,w,ld,draws,lc)
    end do
    close(io)
    do i=1,30
        x(i,1)=sin(real(i,dp)); x(i,2)=cos(real(i*i,dp))
    end do
    d(:,1)=1.0_dp; d(:,2)=x(:29,1)
    dc(:,1)=x(:29,1)
    call random_seed(size=nseed); allocate(rng1(nseed),rng2(nseed))
    call random_seed(get=rng1)
    t=mddm_refit_test(x,d,2,nresamples=21,seed=291)
    u=mddm_refit_test(x,d,2,nresamples=21,seed=291)
    call random_seed(get=rng2)
    call require(t%status==mdd_success.and.u%status==mdd_success,'RNG status')
    call require(all(rng1==rng2).and.all(t%scaled_draws==u%scaled_draws),'reproducible local RNG')
    old=lagged_mddm_test(x,t%residuals,2)
    call require(old%status==mdd_success,'original statistic status')
    call near(maxval(abs(old%statistic-t%statistic)),0.0_dp,'observed statistic agreement')
    old=lagged_mddm_test(x,t%residuals,2,nresamples=10)
    call require(old%status==mdd_invalid,'known mean guard remains')
    t=var_mddm_test(x,1,3,nresamples=19)
    u=var_mddm_test(4.0_dp*x+100.0_dp,1,3,nresamples=19)
    call require(t%status==mdd_success.and.u%status==mdd_success,'affine status')
    call near(maxval(abs(t%statistic-u%statistic/64.0_dp)),0.0_dp,'affine scale and translation')
    call require(all(t%n_extreme==u%n_extreme),'affine pvalues')
    t=mddm_refit_test(x(:,1),dc,2,refit=sin_fit,nresamples=5)
    call require(t%status==mdd_success,'scalar callback overload')
    calls=0; fail_at=3
    t=mddm_refit_test(x,dc,2,refit=sin_fit,nresamples=5)
    call require(t%status==mdd_refit_failure.and.t%failed_draw==2.and.t%callback_status==29,'failed draw')
    call require(t%completed_refits==1.and.all(ieee_is_nan(t%pvalue)),'no partial pvalues')
    calls=0; fail_at=1
    t=mddm_refit_test(x,dc,2,refit=sin_fit,nresamples=5)
    call require(t%status==mdd_refit_failure.and.t%failed_draw==0,'original callback failure')
    fail_at=-1; return_nan=.true.
    t=mddm_refit_test(x,dc,2,refit=sin_fit,nresamples=5)
    call require(t%status==mdd_refit_failure,'nonfinite callback output')
    return_nan=.false.; calls=0
    t=mddm_refit_test(x,dc,2,refit=sin_fit,nresamples=1000001)
    call require(t%status==mdd_budget.and.calls==0,'budget before callback')
    t=mddm_refit_test(x,empty,1,nresamples=9)
    call require(t%status==mdd_success.and.t%design_rank==0,'empty design')
    t=var_mddm_test(x,0,1,trend='n',nresamples=9)
    call require(t%status==mdd_success.and.t%design_rank==0,'VAR(0) zero mean')
    t=var_mddm_test(x,1,2,trend='bogus',nresamples=9)
    call require(t%status==mdd_invalid,'invalid trend')
    t=var_mddm_test(x,2,2,hold_back=1,nresamples=9)
    call require(t%status==mdd_invalid,'invalid hold back')
    t=var_mddm_test(x,1,2,first=2,nresamples=9)
    call require(t%status==mdd_invalid,'invalid first')
    t=mddm_refit_test(x,d,2,seed=0,nresamples=9)
    call require(t%status==mdd_invalid,'invalid seed')
    t=mddm_refit_test(x,d,2,rtol=1.0_dp,nresamples=9)
    call require(t%status==mdd_invalid,'invalid rank tolerance')
    nan=ieee_value(0.0_dp,ieee_quiet_nan); d(1,1)=nan
    t=mddm_refit_test(x,d,2,nresamples=9)
    call require(t%status==mdd_invalid,'nonfinite design')
    t=var_mddm_test(spread(3.0_dp,1,30),1,1,nresamples=9)
    call require(t%status==mdd_success.and.all(t%pvalue==1.0_dp),'constant series')
    allocate(big(100001)); big(:50000)=0.0_dp; big(50001:)=1.0_dp
    t=var_mddm_test(big,0,1,trend='c',nresamples=3)
    call require(t%status==mdd_success.and.t%nobs==100000.and.t%completed_resamples==3,'large scalar')
    call require(all(t%pvalue>0.0_dp).and.all(t%pvalue<=1.0_dp),'large sample pvalues')
    print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,es12.4)', 'PASS: ',nc,' cases, ',total_draws,' refitted draws, ', &
        callback_draws,' callback draws, ',rank_deficient,' rank-deficient designs, ',checks,' checks; max scaled error ',err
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
        real(dp) :: diff
        diff=abs(got-want)/max(1.0_dp,abs(want))
        err=max(err,diff)
        if (.not.(diff<=2.0e-10_dp)) print *, 'values:',got,want,diff
        call require(diff<=2.0e-10_dp,message)
    end subroutine near
end program test_mddm_refit
