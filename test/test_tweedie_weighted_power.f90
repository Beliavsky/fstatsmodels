! SPDX-License-Identifier: MIT
program test_tweedie_weighted_power
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: estimate_tweedie_power,tweedie_power_result,glm_tweedie,glm_tweedie_log, &
        glm_power_results,glm_tweedie_fit_power,tweedie_power_fit_result
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: links(4)=[character(len=12)::'log','identity','inverse','sqrt']
    type(tweedie_power_result) :: est,other
    type(glm_power_results) :: fit,robust,pearson
    type(tweedie_power_fit_result) :: outer
    real(dp), allocatable :: y(:),mu(:),fw(:),vw(:),x(:,:),off(:),expo(:),yr(:),mr(:),vr(:)
    real(dp) :: df,a,b,p,start,relax,ref(6),fref(5),beta(3),bse(3),cov(3,3),rcov(3,3)
    real(dp) :: maxerr,rooterr,fiterr,outererr
    integer :: u,n,nfixed,nordinary,nouter,i,j,k,id,lk,eq,dev,checks,replications,deletions
    character(len=3) :: st
    checks=0; maxerr=0.0_dp; replications=0; deletions=0
    open(newunit=u,file='test/fixtures/tweedie_weighted_power_reference.dat',status='old',action='read')
    read(u,*) nfixed,nordinary,nouter
    do id=1,nfixed
        read(u,*) n,df,a,b
        allocate(y(n),mu(n),fw(n),vw(n))
        read(u,*) y; read(u,*) mu; read(u,*) fw; read(u,*) vw; read(u,*) ref
        est=estimate_tweedie_power(y,mu,df,a,b,freq_weights=fw,var_weights=vw)
        call require(est%status==0,'weighted root '//trim(est%message))
        call check([est%power,est%scale,est%score_derivative,est%log_scale,est%score_low,est%score_high], &
                   ref,2.0e-9_dp,'root statistics')
        call check([est%score],[0.0_dp],2.0e-9_dp,'root score')
        other=estimate_tweedie_power(y(n:1:-1),mu(n:1:-1),df,a,b, &
            freq_weights=fw(n:1:-1),var_weights=vw(n:1:-1))
        call require(other%status==0,'reordered root')
        call check([other%power,other%scale],[est%power,est%scale],2.0e-9_dp,'reordered root')
        if (any(fw==0.0_dp)) then
            other=estimate_tweedie_power(pack(y,fw>0.0_dp),pack(mu,fw>0.0_dp),df,a,b, &
                freq_weights=pack(fw,fw>0.0_dp),var_weights=pack(vw,fw>0.0_dp))
            call require(other%status==0,'zero-frequency deletion')
            call check([other%power,other%scale,other%score_derivative],[est%power,est%scale,est%score_derivative], &
                2.0e-9_dp,'zero-frequency deletion')
            deletions=deletions+1
        end if
        if (all(fw==real(nint(fw),dp))) then
            allocate(yr(nint(sum(fw))),mr(nint(sum(fw))),vr(nint(sum(fw))))
            k=0
            do i=1,n
                do j=1,nint(fw(i))
                    k=k+1; yr(k)=y(i); mr(k)=mu(i); vr(k)=vw(i)
                end do
            end do
            other=estimate_tweedie_power(yr,mr,nint(df),a,b,var_weights=vr)
            call require(other%status==0,'integer-frequency replication')
            call check([other%power,other%scale,other%score_derivative],[est%power,est%scale,est%score_derivative], &
                2.0e-9_dp,'integer-frequency replication')
            replications=replications+1
            deallocate(yr,mr,vr)
        end if
        deallocate(y,mu,fw,vw)
    end do
    rooterr=maxerr; maxerr=0.0_dp
    do id=1,nordinary
        read(u,*) n,lk,p,eq
        allocate(x(n,2),y(n),off(n),fw(n),vw(n),mu(n))
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) y; read(u,*) off; read(u,*) fw; read(u,*) vw
        read(u,*) beta; read(u,*) mu; read(u,*) bse
        do i=1,3
            read(u,*) cov(i,:)
        end do
        do i=1,3
            read(u,*) rcov(i,:)
        end do
        read(u,*) fref
        fit=glm_tweedie(y,x,p,link=trim(links(lk)),add_intercept=.true.,offset=off, &
            freq_weights=fw,var_weights=vw,eql=eq==1,scale_type='dev')
        call require(fit%status==0,'deviance fit '//trim(fit%message))
        call check(fit%params,beta,2.0e-6_dp,'fit parameters')
        call check(fit%fittedvalues,mu,2.0e-6_dp,'fit means')
        call check(fit%bse,bse,2.0e-6_dp,'fit bse')
        call check(reshape(fit%cov_params,[9]),reshape(cov,[9]),2.0e-6_dp,'fit covariance')
        call check([fit%df_resid,fit%scale,fit%deviance,fit%pearson_chi2],fref(:4),2.0e-6_dp,'fit diagnostics')
        call check([fit%scale],[fit%deviance/fit%df_resid],1.0e-13_dp,'deviance scale equation')
        call check(fit%fitted_variance,fit%scale*fit%fittedvalues**p/vw,1.0e-12_dp,'fitted variance')
        if (p>=1.0_dp.and.p<=2.0_dp) then
            call check([fit%llf,fit%aic,fit%bic_llf], &
                [fref(5),-2*fref(5)+6,-2*fref(5)+3*log(sum(fw))],2.0e-6_dp,'likelihood criteria')
        else
            call require(ieee_is_nan(fit%llf),'unavailable likelihood')
        end if
        robust=glm_tweedie(y,x,p,link=trim(links(lk)),add_intercept=.true.,offset=off, &
            freq_weights=fw,var_weights=vw,eql=eq==1,scale_type='DEV',cov_type='HC0')
        call require(robust%status==0,'robust fit '//trim(robust%message))
        call check(reshape(robust%cov_params,[9]),reshape(rcov,[9]),2.0e-6_dp,'HC0 covariance')
        pearson=glm_tweedie(y,x,p,link=trim(links(lk)),add_intercept=.true.,offset=off, &
            freq_weights=fw,var_weights=vw,eql=eq==1,scale_type='X2')
        call require(pearson%status==0,'Pearson fit')
        call check(pearson%params,fit%params,1.0e-12_dp,'scale-independent coefficients')
        call check(reshape(pearson%cov_params,[9])*fit%scale/pearson%scale, &
            reshape(fit%cov_params,[9]),1.0e-12_dp,'covariance scaling')
        if (lk==1) then
            pearson=glm_tweedie_log(y,x,p,add_intercept=.true.,offset=off, &
                freq_weights=fw,var_weights=vw,eql=eq==1,scale_type='dev')
            call require(pearson%status==0,'log-link wrapper')
            call check([pearson%scale],[fit%scale],1.0e-12_dp,'log-link wrapper scale')
        end if
        deallocate(x,y,off,fw,vw,mu)
    end do
    fiterr=maxerr; maxerr=0.0_dp
    do id=1,nouter
        read(u,*) n,a,b,start,relax,dev
        allocate(x(n,2),y(n),off(n),expo(n),fw(n),vw(n),mu(n))
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) y; read(u,*) off; read(u,*) expo; read(u,*) fw; read(u,*) vw
        read(u,*) beta; read(u,*) mu
        do i=1,3
            read(u,*) cov(i,:)
        end do
        read(u,*) ref
        st='X2'; if (dev==1) st='dev'
        outer=glm_tweedie_fit_power(y,x,start_power=start,low=a,high=b,relaxation=relax, &
            add_intercept=.true.,offset=off,exposure=expo,freq_weights=fw,var_weights=vw,scale_type=trim(st))
        call require(outer%status==0,'alternating fit '//trim(outer%message))
        fit=outer%fit
        call check([outer%power,outer%power_estimate%power,outer%power_estimate%scale,fit%scale, &
            fit%df_resid,fit%deviance],ref,4.0e-6_dp,'alternating diagnostics')
        call check(fit%params,beta,4.0e-6_dp,'alternating params')
        call check(fit%fittedvalues,mu,4.0e-6_dp,'alternating means')
        call check(reshape(fit%cov_params,[9]),reshape(cov,[9]),4.0e-6_dp,'alternating covariance')
        call check([fit%var_power],[outer%power],1.0e-14_dp,'alternating fitted power')
        deallocate(x,y,off,expo,fw,vw,mu)
    end do
    close(u)
    outererr=maxerr
    ! Failure paths must return status rather than silently rounding df or ignoring invalid weights.
    est=estimate_tweedie_power([1.0_dp,2.0_dp],[0.5_dp,1.5_dp],0.0_dp)
    call require(est%status==1,'zero df rejected')
    est=estimate_tweedie_power([1.0_dp,2.0_dp],[0.5_dp,1.5_dp],2.1_dp)
    call require(est%status==1,'df above effective n rejected')
    est=estimate_tweedie_power([1.0_dp,2.0_dp],[0.5_dp,1.5_dp],1.0_dp,freq_weights=[-1.0_dp,2.0_dp])
    call require(est%status==1,'negative weight rejected')
    est=estimate_tweedie_power([1.0_dp,2.0_dp],[0.5_dp,1.5_dp],1.0_dp,var_weights=[1.0_dp,0.0_dp])
    call require(est%status==1,'zero analytic weight rejected')
    est=estimate_tweedie_power([1.0_dp,2.0_dp],[0.5_dp,1.5_dp],1.0_dp,freq_weights=[1.0_dp])
    call require(est%status==1,'wrong weight size rejected')
    x=reshape([0.0_dp,1.0_dp,2.0_dp,3.0_dp],[4,1]); y=[1.0_dp,2.0_dp,1.5_dp,2.0_dp]
    fit=glm_tweedie(y,x,1.5_dp,add_intercept=.true.,scale_type='bad')
    call require(fit%status/=0,'invalid scale type rejected')
    fit=glm_tweedie(y,x,1.5_dp,add_intercept=.true.,scale_type='dev',fixed_scale=1.0_dp)
    call require(fit%status/=0,'conflicting scale choices rejected')
    print *, 'PASS weighted roots, deviance fits, alternating fits:',nfixed,nordinary,nouter
    print *, 'Replication and deletion checks:',replications,deletions,' total checks:',checks
    print *, 'Maximum scaled errors:',rooterr,fiterr,outererr
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print *, 'Failure:',id,trim(label)
            error stop 'Invalid status'
        end if
        checks=checks+1
    end subroutine require
    subroutine check(actual,expected,tol,label)
        real(dp), intent(in) :: actual(:),expected(:),tol
        character(len=*), intent(in) :: label
        real(dp) :: err
        integer :: i
        if (size(actual)/=size(expected)) error stop 'Length mismatch'
        do i=1,size(actual)
            if (.not.ieee_is_finite(actual(i))) error stop 'Nonfinite result'
            err=abs(actual(i)-expected(i))/max(1.0_dp,abs(expected(i)))
            maxerr=max(maxerr,err); checks=checks+1
            if (err>tol) then
                print *, trim(label),id,i,actual(i),expected(i),err,tol
                error stop 'Reference mismatch'
            end if
        end do
    end subroutine check
end program test_tweedie_weighted_power
