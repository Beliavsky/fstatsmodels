program test_news
    !! Reference comparisons with statsmodels.tsa.statespace.news (fixed parameters).
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels_news, only : statespace_news, statespace_news_from_system, &
        dynamic_factor_mq_news, statespace_news_results
    use statsmodels_dynamic_factor_mq, only : dynamic_factor_mq_results
    implicit none
    integer :: ncases, icase, nt, nv, ns, ndates, nu, nr, i, checks
    real(dp) :: max_scaled_error
    integer, allocatable :: times(:)
    real(dp), allocatable :: old(:,:),updated(:,:),z(:,:),t(:,:),q(:,:),h(:,:),m0(:),p0(:,:),&
        state_drift(:),obs_drift(:),mu(:,:),prior_cov(:,:),refprev(:),refrevision(:), &
        refnewsimpact(:),refupdated(:),refnews(:),refrevisions(:),refw(:,:),refrw(:,:),refforecast(:)
    type(statespace_news_results) :: result, result2, invalid
    character(len=400) :: fixture
    real(dp) :: nan

    checks=0
    max_scaled_error=0.0_dp
    call get_command_argument(1,fixture)
    if (len_trim(fixture)==0) fixture='test/data/news_reference_0193.txt'
    open(10,file=trim(fixture),status='old',action='read')
    read(10,*) ncases
    do icase=1,ncases
        read(10,*) nt,nv,ns,ndates,nu,nr
        allocate(old(nt,nv),updated(nt,nv),z(nv,ns),t(ns,ns),q(ns,ns),h(nv,nv), &
            m0(ns),p0(ns,ns),state_drift(ns),obs_drift(nv),mu(nt,nv), &
            prior_cov(nt*nv,nt*nv),times(ndates),refprev(ndates*nv), &
            refrevision(ndates*nv),refnewsimpact(ndates*nv),refupdated(ndates*nv), &
            refnews(nu),refrevisions(nr),refw(ndates*nv,nu),refrw(ndates*nv,nr),refforecast(nu))
        read(10,*) old
        read(10,*) updated
        read(10,*) z
        read(10,*) t
        read(10,*) q
        read(10,*) h
        read(10,*) m0
        read(10,*) p0
        read(10,*) state_drift
        read(10,*) obs_drift
        read(10,*) mu
        read(10,*) prior_cov
        read(10,*) times
        read(10,*) refprev
        read(10,*) refrevision
        read(10,*) refnewsimpact
        read(10,*) refupdated
        if (nu>0) then
            read(10,*) refnews
        else
            read(10,*) i
        end if
        if (nr>0) then
            read(10,*) refrevisions
        else
            read(10,*) i
        end if
        if (nu>0) then
            read(10,*) refw
        else
            read(10,*) i
        end if
        if (nr>0) then
            read(10,*) refrw
        else
            read(10,*) i
        end if
        if (nu>0) then
            read(10,*) refforecast
        else
            read(10,*) i
        end if
        result=statespace_news_from_system(old,updated,times,z,t,q,h,m0,p0, &
            state_intercept=state_drift,obs_intercept=obs_drift)
        if (result%status/=0) then
            print *, 'FAILED system:',icase,trim(result%message)
            error stop 1
        end if
        call compare_result(result, 'system',icase)
        result2=statespace_news(old,updated,mu,prior_cov,times,measurement_covariance=h)
        if (result2%status/=0) then
            print *, 'FAILED joint:',icase,trim(result2%message)
            error stop 1
        end if
        call compare_result(result2, 'joint',icase)
        deallocate(old,updated,z,t,q,h,m0,p0,state_drift,obs_drift,mu,prior_cov,times, &
            refprev,refrevision,refnewsimpact,refupdated,refnews,refrevisions,refw,refrw,refforecast)
    end do
    close(10)

    ! The DynamicFactorMQ adapter has no state/observation intercepts, matching
    ! the zero-intercept MQ model.  Verify it against the direct system path.
    block
        type(dynamic_factor_mq_results) :: synthetic_fit
        type(statespace_news_results) :: wrapper, direct
        real(dp) :: old_data(5,1),new_data(5,1),missing
        missing=ieee_value(0.0_dp,ieee_quiet_nan)
        old_data(:,1)=[0.1_dp,-0.2_dp,0.6_dp,missing,missing]
        new_data=old_data
        new_data(2,1)=-0.1_dp
        new_data(4,1)=0.5_dp
        synthetic_fit%status=0
        synthetic_fit%design=reshape([1.0_dp],[1,1])
        synthetic_fit%transition=reshape([0.6_dp],[1,1])
        synthetic_fit%state_noise=reshape([0.3_dp],[1,1])
        synthetic_fit%obs_noise=reshape([0.2_dp],[1,1])
        synthetic_fit%predicted_state=reshape([0.0_dp],[1,1])
        synthetic_fit%predicted_cov=reshape([1.0_dp],[1,1,1])
        wrapper=dynamic_factor_mq_news(synthetic_fit,old_data,new_data,[3,4,5])
        direct=statespace_news_from_system(old_data,new_data,[3,4,5], &
            synthetic_fit%design,synthetic_fit%transition, &
            synthetic_fit%state_noise,synthetic_fit%obs_noise, &
            [0.0_dp],reshape([1.0_dp],[1,1]))
        call require(wrapper%status==0.and.direct%status==0,'DynamicFactorMQ adapter')
        call compare(wrapper%new_estimates,direct%new_estimates,'MQ updated estimate')
        call compare(wrapper%news,direct%news,'MQ news')
        call compare(wrapper%revision_impacts,direct%revision_impacts,'MQ revisions')
        synthetic_fit%status=1
        invalid=dynamic_factor_mq_news(synthetic_fit,old_data,new_data,[4,5])
        call require(invalid%status/=0,'MQ rejects unsuccessful fit')
    end block

    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    block
        real(dp) :: prev(3,1),post(3,1),pm(3,1),pc(3,3)
        integer :: impact(2)
        prev(:,1)=[1.0_dp,nan,nan]
        post(:,1)=[1.0_dp,2.0_dp,nan]
        pm=0.0_dp
        pc=0.0_dp
        do i=1,3
            pc(i,i)=1.0_dp
        end do
        impact=[2,3]
        invalid=statespace_news(prev,post,pm,pc,impact)
        call require(invalid%status==0,'independent normal news')
        call compare(invalid%news,[2.0_dp],'independent surprise')
        call compare(invalid%news_weights(:,1),[1.0_dp,0.0_dp],'independent weight')
        call compare(invalid%new_estimates,[2.0_dp,0.0_dp],'independent impact')
        post(1,1)=nan
        invalid=statespace_news(prev,post,pm,pc,impact)
        call require(invalid%status/=0,'reject observation deletion')
        post(1,1)=1.0_dp
        invalid=statespace_news(prev,post,pm,pc,[4])
        call require(invalid%status/=0,'reject out of range date')
        pc(1,2)=.4_dp
        invalid=statespace_news(prev,post,pm,pc,impact)
        call require(invalid%status/=0,'reject asymmetric covariance')
        pc(1,2)=0.0_dp
        pc(2,2)=0.0_dp
        invalid=statespace_news(prev,post,pm,pc,impact)
        call require(invalid%status/=0,'reject singular news covariance')
        post=prev
        pc(2,2)=1.0_dp
        invalid=statespace_news(prev,post,pm,pc,impact)
        call require(invalid%status==0,'no updates or revisions')
        call require(invalid%nupdates==0.and.invalid%nrevisions==0,'empty change lists')
        call compare(invalid%new_estimates,invalid%prev_estimates,'no change impacts')
        block
            real(dp) :: previous_two(3,2), updated_two(3,2),mean_two(3,2),cov_two(6,6)
            type(statespace_news_results) :: selected
            integer :: j
            previous_two=nan
            updated_two=nan
            updated_two(2,1)=2.0_dp
            mean_two=0.0_dp
            cov_two=0.0_dp
            do j=1,6
                cov_two(j,j)=1.0_dp
            end do
            selected=statespace_news(previous_two,updated_two,mean_two,cov_two, &
                [1,2,3],impact_variables=[2,1,2])
            call require(selected%status==0,'selected variables')
            call compare(selected%new_estimates,[0.0_dp,2.0_dp,0.0_dp],'selected forecasts')
            call require(all(selected%impact_variable==[2,1,2]),'selected variables indexes')
        end block
    end block
    print '(a,i0,a,i0,a,es12.4)', 'NEWS VERIFIED: ', ncases, ' reference sets; checks=', &
        checks, '; max scaled error=',max_scaled_error
contains
    subroutine compare_result(r,mode,icase)
        type(statespace_news_results), intent(in) :: r !! Results to verify
        character(len=*), intent(in) :: mode !! System or joint-covariance path
        integer, intent(in) :: icase !! Dataset number
        integer :: k,j,idx
        call require(r%nupdates==nu,'update count')
        call require(r%nrevisions==nr,'revision count')
        call require(r%nimpacts==ndates*nv,'impact count')
        call compare(r%news,refnews,'news surprise '//mode)
        call compare(reshape(r%news_weights,[size(r%news_weights)]), &
            reshape(refw,[size(refw)]),'news weights '//mode)
        call compare(r%prev_estimates,refprev,'previous forecast '//mode)
        call compare(r%revision_impacts,refrevision,'revision impact '//mode)
        call compare(r%update_impacts,refnewsimpact,'news impact '//mode)
        call compare(r%new_estimates,refupdated,'updated forecast '//mode)
        call compare(r%news,refnews,'news surprise '//mode)
        call compare(r%revisions,refrevisions,'revisions '//mode)
        call compare(r%update_forecasts,refforecast,'forecast of new data '//mode)
        call compare(reshape(r%news_weights,[size(r%news_weights)]), &
            reshape(refw,[size(refw)]),'news weights '//mode)
        call compare(reshape(r%revision_weights,[size(r%revision_weights)]), &
            reshape(refrw,[size(refrw)]),'revision weights '//mode)
        call compare(r%total_impacts,refupdated-refprev,'total impact '//mode)
        call compare(r%revised_estimates,refprev+refrevision,'revised forecast '//mode)
        do j=1,ndates
            do k=1,nv
                idx=(j-1)*nv+k
                call require(r%impact_time(idx)==times(j),'impact date')
                call require(r%impact_variable(idx)==k,'impacted variable')
            end do
        end do
        if (nu>0) call compare(sum(r%news_detail_impacts,dim=2),r%update_impacts,'news sum')
        if (nr>0) call compare(sum(r%revision_detail_impacts,dim=2),r%revision_impacts,'revision sum')
    end subroutine compare_result

    subroutine compare(a,b,label)
        real(dp), intent(in) :: a(:) !! Computed values
        real(dp), intent(in) :: b(:) !! Reference values
        character(len=*), intent(in) :: label !! Name of comparison
        real(dp) :: err
        call require(size(a)==size(b),'size '//label)
        if (size(a)==0) return
        err=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (err>2.0e-9_dp.or..not.(err>=0.0_dp)) then
            print *, 'CASE',icase,' FAILED ',label,' scaled difference',err
            print *, 'computed ',a
            print *, 'expected ',b
            error stop 1
        end if
        checks=checks+size(a)
        max_scaled_error=max(max_scaled_error,err)
    end subroutine compare

    subroutine require(ok,label)
        logical, intent(in) :: ok !! Condition expected to hold
        character(len=*), intent(in) :: label !! Name of condition
        if (.not.ok) then
            print *, 'CASE',icase, ' FAILED assertion:',label
            error stop 1
        end if
        checks=checks+1
    end subroutine require
end program test_news
