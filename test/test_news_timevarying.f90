program test_news_timevarying
    !! Time-varying Gaussian news: statsmodels smoothed-reference and
    !! independent conditional Gaussian weights and forecasts.
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : statespace_news_from_time_varying_system, &
        statespace_news_kalman, statespace_news_from_system, statespace_news_results
    implicit none
    type(statespace_news_results) :: result, dense, fast, invalid
    real(dp), allocatable :: old(:,:),new(:,:),z(:,:,:),tmat(:,:,:),q(:,:,:),h(:,:,:)
    real(dp), allocatable :: m0(:),p0(:,:),c(:,:),d(:,:),rprev(:),rrevimpact(:), &
        rnewsimpact(:),rnew(:),rnews(:),rrev(:),rweights(:,:),rrweights(:,:),rforecasts(:)
    integer, allocatable :: impacts(:)
    integer :: ncases,icase,nt,nv,ns,ni,nu,nr,corr,i,checks
    character(len=500) :: path
    real(dp) :: maxerr,nan
    call get_command_argument(1,path)
    if (len_trim(path)==0) path='test/data/news_timevarying_reference_0194.txt'
    open(32,file=trim(path),status='old',action='read')
    read(32,*) ncases
    maxerr=0.0_dp;checks=0
    do icase=1,ncases
        read(32,*) nt,nv,ns,ni,nu,nr,corr
        allocate(old(nt,nv),new(nt,nv),z(nv,ns,nt),tmat(ns,ns,nt),q(ns,ns,nt),h(nv,nv,nt), &
            m0(ns),p0(ns,ns),c(ns,nt),d(nv,nt),impacts(ni), &
            rprev(ni*nv),rrevimpact(ni*nv),rnewsimpact(ni*nv),rnew(ni*nv),rnews(nu), &
            rrev(nr),rweights(ni*nv,nu),rrweights(ni*nv,nr),rforecasts(nu))
        read(32,*) old
        read(32,*) new
        read(32,*) z
        read(32,*) tmat
        read(32,*) q
        read(32,*) h
        read(32,*) m0
        read(32,*) p0
        read(32,*) c
        read(32,*) d
        read(32,*) impacts
        read(32,*) rprev
        read(32,*) rrevimpact
        read(32,*) rnewsimpact
        read(32,*) rnew
        if (nu>0) then
            read(32,*) rnews
        else
            read(32,*) i
        end if
        if (nr>0) then
            read(32,*) rrev
        else
            read(32,*) i
        end if
        if (nu>0) then
            read(32,*) rweights
        else
            read(32,*) i
        end if
        if (nr>0) then
            read(32,*) rrweights
        else
            read(32,*) i
        end if
        if (nu>0) then
            read(32,*) rforecasts
        else
            read(32,*) i
        end if
        result=statespace_news_from_time_varying_system(old,new,impacts,z,tmat,q,h,m0,p0, &
            state_intercept=c,obs_intercept=d)
        call check_result(result,icase,'auto')
        dense=statespace_news_from_time_varying_system(old,new,impacts,z,tmat,q,h,m0,p0, &
            state_intercept=c,obs_intercept=d,method='dense')
        call check_result(dense,icase,'dense')
        if (corr==0) then
            fast=statespace_news_kalman(old,new,impacts,z,tmat,q,h,m0,p0, &
                state_intercept=c,obs_intercept=d)
            call check_result(fast,icase,'kalman')
        else
            invalid=statespace_news_kalman(old,new,impacts,z,tmat,q,h,m0,p0, &
                state_intercept=c,obs_intercept=d)
            call require(invalid%status/=0,'correlated H rejects Kalman algorithm')
        end if
        deallocate(old,new,z,tmat,q,h,m0,p0,c,d,impacts,rprev,rrevimpact, &
            rnewsimpact,rnew,rnews,rrev,rweights,rrweights,rforecasts)
    end do
    close(32)
    ! Time-invariant system accepts one time-slice and agrees with legacy API.
    block
        real(dp) :: prev(5,1),post(5,1),z0(1,1),t0(1,1),q0(1,1),h0(1,1), &
            z1(1,1,1),t1(1,1,1),q1(1,1,1),h1(1,1,1),init(1),cov(1,1)
        prev(:,1)=[.2_dp,-.3_dp,.5_dp,1.2_dp,ieee_value(0.0_dp,ieee_quiet_nan)]
        post=prev
        post(2,1)=-.2_dp
        post(5,1)=.6_dp
        z0=1.0_dp;t0=.7_dp;q0=.2_dp;h0=.1_dp;init=0.0_dp;cov=1.0_dp
        z1(:,:,1)=z0;t1(:,:,1)=t0;q1(:,:,1)=q0;h1(:,:,1)=h0
        fast=statespace_news_kalman(prev,post,[2,5],z1,t1,q1,h1,init,cov)
        dense=statespace_news_from_system(prev,post,[2,5],z0,t0,q0,h0,init,cov)
        call require(fast%status==0.and.dense%status==0,'time invariant equivalence')
        call compare(fast%new_estimates,dense%new_estimates,'legacy forecast')
        call compare(fast%news,dense%news,'legacy news')
        call compare(reshape(fast%news_weights,[size(fast%news_weights)]), &
            reshape(dense%news_weights,[size(dense%news_weights)]),'legacy news weights')
        invalid=statespace_news_from_time_varying_system(prev,post,[0],z1,t1,q1,h1,init,cov)
        call require(invalid%status/=0,'reject invalid dates')
        invalid=statespace_news_from_time_varying_system(prev,post,[2],z1,t1,q1,h1,init,cov,method='nonsense')
        call require(invalid%status/=0,'reject invalid algorithm')
        invalid=statespace_news_from_time_varying_system(prev,post,[2],z1,t1,q1,h1,init,cov,impact_variables=[2])
        call require(invalid%status/=0,'reject invalid variable')
        h1(1,1,1)=-1.0_dp
        invalid=statespace_news_kalman(prev,post,[2],z1,t1,q1,h1,init,cov)
        call require(invalid%status/=0,'reject invalid measurement covariance')
    end block
    ! Long ragged-edge series checks memory-sparse Kalman path without ever
    ! constructing the dense observation covariance (3600x3600).
    block
        integer, parameter :: nlong=1800
        real(dp) :: prev(nlong,2),post(nlong,2),z(2,2,1),t(2,2,1), &
            q(2,2,1),h(2,2,1),init(2),cov(2,2)
        prev=0.0_dp;post=prev
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        prev(nlong-2:nlong,:)=nan
        post=prev
        post(nlong-2,1)=0.3_dp
        post(nlong,2)=0.5_dp
        z=0.0_dp;t=0.0_dp;q=0.0_dp;h=0.0_dp
        do i=1,2
            z(i,i,1)=1.0_dp;t(i,i,1)=.8_dp
            q(i,i,1)=.3_dp;h(i,i,1)=.1_dp
        end do
        init=0.0_dp;cov=0.0_dp;cov(1,1)=1.0_dp;cov(2,2)=1.0_dp
        fast=statespace_news_kalman(prev,post,[nlong-2,nlong],z,t,q,h,init,cov)
        call require(fast%status==0,'long series filtering and smoothing')
        call require(fast%nupdates==2.and.fast%nrevisions==0,'long series update count')
        call compare(fast%prev_estimates+fast%total_impacts,fast%new_estimates,'long-series reconciliation')
    end block
    print '(a,i0,a,i0,a,es12.4)', 'TIME-VARYING NEWS VERIFIED: ',ncases, &
        ' reference systems, comparisons=',checks,'; max scaled error=',maxerr
contains
    subroutine check_result(r,idx,label)
        type(statespace_news_results), intent(in) :: r  !! Result
        integer, intent(in) :: idx                     !! Case index
        character(len=*), intent(in) :: label          !! Dense, auto or Kalman
        if (r%status/=0) then
            print *, 'FAILED ',idx,label,trim(r%message)
            error stop 1
        end if
        call require(r%nupdates==nu,'update count')
        call require(r%nrevisions==nr,'revision count')
        call require(r%nimpacts==ni*nv,'impact count')
        call compare(r%prev_estimates,rprev,'old signal '//label)
        call compare(r%revision_impacts,rrevimpact,'revision impact '//label)
        call compare(r%update_impacts,rnewsimpact,'news impact '//label)
        call compare(r%new_estimates,rnew,'new signal '//label)
        call compare(r%news,rnews,'news surprise '//label)
        call compare(r%revisions,rrev,'revision difference '//label)
        call compare(r%update_forecasts,rforecasts,'news forecasts '//label)
        call compare(reshape(r%news_weights,[size(r%news_weights)]), &
            reshape(rweights,[size(rweights)]),'news weights '//label)
        call compare(reshape(r%revision_weights,[size(r%revision_weights)]), &
            reshape(rrweights,[size(rrweights)]),'revision weights '//label)
        call compare(r%prev_estimates+r%total_impacts,r%new_estimates,'reconciliation')
    end subroutine check_result

    subroutine compare(actual,expected,label)
        real(dp), intent(in) :: actual(:) !! Calculated outputs
        real(dp), intent(in) :: expected(:) !! NumPy/statsmodels reference
        character(len=*), intent(in) :: label !! Diagnostic label
        integer :: j
        real(dp) :: err
        if (size(actual)/=size(expected)) then
            print *, 'Wrong size in ',label,size(actual),size(expected)
            error stop 1
        end if
        do j=1,size(actual)
            if (.not.(abs(actual(j)-expected(j))<=1.0e-9_dp* &
                (1.0_dp+abs(expected(j))))) then
                print *, 'MISMATCH ',label,' at index ',j,actual(j),expected(j)
                error stop 1
            end if
            err=abs(actual(j)-expected(j))/(1.0_dp+abs(expected(j)))
            maxerr=max(maxerr,err)
            checks=checks+1
        end do
    end subroutine compare

    subroutine require(condition,message)
        logical, intent(in) :: condition !! Condition
        character(len=*), intent(in) :: message !! Diagnostic
        checks=checks+1
        if (.not.condition) then
            print *, 'FAILED ',message
            error stop 1
        end if
    end subroutine require
end program test_news_timevarying
