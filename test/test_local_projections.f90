program test_local_projections
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_is_finite
    use statsmodels_local_projections, only : local_projections_fit, local_projections_results, &
        lp_success, lp_invalid, lp_rank_deficient
    implicit none
    integer, parameter :: dp=real64
    type(local_projections_results) :: fit, fit2
    real(dp), allocatable :: y(:,:),x(:,:),ci(:,:,:,:),cum(:,:,:),big(:,:)
    integer, allocatable :: shock(:),bw(:)
    integer :: u,ncase,ic,t,p,ns,lags,hmax,ne,nw,i,j,h,nchecks
    real(dp) :: alpha,ref(5),actual(5),unit,err,maxerr,nan
    character(len=2) :: trend
    character(len=1024) :: path
    path='test/fixtures/local_projections_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase
    maxerr=0.0_dp
    nchecks=0
    do ic=1,ncase
        read(u,*) t,p,ns,lags,hmax,ne,trend,nw,alpha
        allocate(y(t,p),x(t,ne),shock(ns),bw(0:hmax))
        read(u,*) shock
        do i=1,t
            read(u,*) y(i,:)
        end do
        if (ne>0) then
            do i=1,t
                read(u,*) x(i,:)
            end do
        end if
        read(u,*) bw
        if (nw<0) then
            fit=local_projections_fit(y,shock,lags,hmax,x,trim(trend))
        else
            fit=local_projections_fit(y,shock,lags,hmax,x,trim(trend),nw)
        end if
        if (fit%status/=lp_success) then
            print *, 'Case ',ic, ': ', fit%message
            error stop 'Fit failed'
        end if
        call check(fit%nobs==t-lags-hmax,'common sample')
        call check(fit%rank==ns+lags*p+ne+len_trim(trend)-merge(1,0,trend=='n'),'design rank')
        call check(all(fit%shock_idx==shock),'shock ordering')
        call check(lbound(fit%irfs,1)==0,'horizon indexing')
        call check(all(fit%nw_lags==bw),'bandwidth')
        allocate(ci(0:hmax,p,ns,2),cum(0:hmax,p,ns))
        ci(:,:,:,:)=fit%conf_int(alpha)
        cum(:,:,:)=fit%cumulative_effects()
        do h=0,hmax
            do i=1,p
                do j=1,ns
                    read(u,*) ref
                    actual=[fit%irfs(h,i,j),fit%stderr(h,i,j),cum(h,i,j),ci(h,i,j,1),ci(h,i,j,2)]
                    unit=maxval(abs(y(:,i)))/maxval(abs(y(:,shock(j))))
                    if (unit==0.0_dp) unit=1.0_dp
                    err=maxval(abs(actual/unit-ref/unit)/(1.0_dp+abs(ref/unit)))
                    maxerr=max(maxerr,err)
                    if (.not.all(ieee_is_finite(actual)) .or. err>3.0e-9_dp) then
                        print *, 'Mismatch: ',ic,h,i,j,err
                        print *, actual/unit
                        print *, ref/unit
                        error stop 'Reference comparison'
                    end if
                    nchecks=nchecks+5
                end do
            end do
        end do
        if (ns==1) then
            if (nw<0) then
                fit2=local_projections_fit(y,shock(1),lags,hmax,x,trim(trend))
            else
                fit2=local_projections_fit(y,shock(1),lags,hmax,x,trim(trend),nw)
            end if
            call check(fit2%status==lp_success,'scalar shock overload')
            call check(all(fit2%irfs==fit%irfs),'scalar overload equality')
            if (p==1) then
                if (nw<0) then
                    fit2=local_projections_fit(y(:,1),lags=lags,horizons=hmax,exog=x,trend=trim(trend))
                else
                    fit2=local_projections_fit(y(:,1),lags=lags,horizons=hmax,exog=x,trend=trim(trend),nw_lags=nw)
                end if
                call check(fit2%status==lp_success,'univariate overload')
                call check(all(fit2%stderr==fit%stderr),'univariate overload equality')
            end if
        end if
        deallocate(y,x,shock,bw,ci,cum)
    end do
    close(u)
    allocate(y(30,2),x(30,1))
    do i=1,30
        y(i,:)=[sin(real(i,dp)),cos(0.7_dp*real(i,dp))]
    end do
    x(:,1)=1.0_dp
    fit=local_projections_fit(y,horizons=3,exog=x)
    call check(fit%status==lp_rank_deficient,'duplicate intercept rejected')
    fit=local_projections_fit(y,shock_idx=[1,1],horizons=3)
    call check(fit%status==lp_invalid,'duplicate shock rejected')
    fit=local_projections_fit(y,shock_idx=0,horizons=3)
    call check(fit%status==lp_invalid,'zero shock rejected')
    fit=local_projections_fit(y,shock_idx=[integer::],horizons=3)
    call check(fit%status==lp_invalid,'empty shock rejected')
    fit=local_projections_fit(y,lags=-1)
    call check(fit%status==lp_invalid,'negative lags rejected')
    fit=local_projections_fit(y,horizons=-1)
    call check(fit%status==lp_invalid,'negative horizon rejected')
    fit=local_projections_fit(y,lags=huge(1),horizons=huge(1))
    call check(fit%status==lp_invalid,'integer overflow guard')
    fit=local_projections_fit(y,horizons=3,nw_lags=-1)
    call check(fit%status==lp_invalid,'negative bandwidth rejected')
    fit=local_projections_fit(y,horizons=3,trend='ctt')
    call check(fit%status==lp_invalid,'unsupported trend rejected')
    fit=local_projections_fit(y,horizons=3,exog=x(:29,:))
    call check(fit%status==lp_invalid,'exog rows rejected')
    fit=local_projections_fit(y,horizons=28,lags=1)
    call check(fit%status==lp_invalid,'insufficient sample rejected')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    y(1,2)=nan
    fit=local_projections_fit(y,horizons=3)
    call check(fit%status==lp_invalid,'nonfinite endog rejected')
    ci=fit%conf_int()
    call check(size(ci)==0,'failed result interval')
    cum=fit%cumulative_effects()
    call check(size(cum)==0,'failed result cumulative')
    ! Long sample with huge bandwidth exercises the O(n) HAC path.
    allocate(big(100000,2))
    do i=1,size(big,1)
        big(i,1)=sin(real(i,dp)*0.71_dp)+cos(real(i,dp)*0.18_dp)
        big(i,2)=0.3_dp*big(i,1)+sin(real(i,dp)*1.29_dp)
    end do
    fit=local_projections_fit(big,horizons=4,lags=0,nw_lags=huge(1))
    call check(fit%status==lp_success,'large sample huge bandwidth')
    call check(fit%nobs==99996,'large sample nobs')
    call check(abs(fit%irfs(0,2,1)-0.3_dp)<1.0e-4_dp,'large sample response')
    call check(fit%stderr(0,1,1)==0.0_dp,'exact shock identity')
    ci=fit%conf_int(1.0_dp)
    call check(size(ci)==0,'invalid alpha')
    print '(a,i0,a,i0,a,es12.4)', 'Passed ',ncase,' reference cases; checks=',nchecks,', max scaled error=',maxerr
contains
    subroutine check(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, label
            error stop 'Validation failed'
        end if
        nchecks=nchecks+1
    end subroutine check
end program test_local_projections
