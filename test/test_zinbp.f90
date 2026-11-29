program test_zinbp
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: zero_inflated_negative_binomial_p_fit, zero_inflated_negative_binomial_fit, &
        zero_inflated_negative_binomial_p_loglike_score, zero_inflated_results, zero_inflated_diagnostics, &
        compare_count_models, count_model_comparison_results, glm_poisson, glm_results, count_parametric_lr_results
    use statsmodels_count_restricted, only: count_simulate_model
    implicit none
    integer, parameter :: dp=real64
    type(zero_inflated_results) :: fit,other
    type(zero_inflated_diagnostics) :: diag
    type(count_model_comparison_results) :: compare
    type(glm_results) :: pois
    type(count_parametric_lr_results) :: boot
    integer :: u,ncases,nstress,ic,p,n,k,q,m,i,j,checks,iy,rng
    integer, allocatable :: groups(:)
    real(dp), allocatable :: y(:),x(:,:),z(:,:),off(:),expo(:),params(:),cov(:,:),mu(:),pi(:),mean(:),var(:), &
        pmf(:,:),cdf(:),trial(:),llobs_ref(:),sobs_ref(:,:),info_ref(:,:),hc0(:,:),cluster(:,:), &
        score(:),llobs(:),sobs(:,:),info(:,:),pred(:),probs(:,:),draw(:)
    real(dp) :: ll_ref,ll,max_error,theta(3),g_ref(3),h_ref(3,3),xx(1,1),alpha,avg,v
    logical :: ok
    character(len=512) :: path
    checks=0;max_error=0.0_dp
    path='test/fixtures/zinbp_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases,nstress
    do ic=1,ncases
        read(u,*) p,n,k,q
        m=k+q+1
        allocate(y(n),x(n,k),z(n,q),off(n),expo(n),params(m),cov(m,m),mu(n),pi(n),mean(n),var(n), &
            pmf(n,7),cdf(n),trial(m),llobs_ref(n),sobs_ref(n,m),info_ref(m,m),hc0(m,m),cluster(m,m),groups(n))
        read(u,*) y
        read(u,*) ((x(i,j),j=1,k),i=1,n)
        read(u,*) ((z(i,j),j=1,q),i=1,n)
        read(u,*) off
        read(u,*) expo
        read(u,*) params
        read(u,*) ((cov(i,j),j=1,m),i=1,m)
        read(u,*) ll_ref
        read(u,*) mu
        read(u,*) pi
        read(u,*) mean
        read(u,*) var
        read(u,*) ((pmf(i,j),j=1,7),i=1,n)
        read(u,*) cdf
        read(u,*) trial
        read(u,*) llobs_ref
        read(u,*) ((sobs_ref(i,j),j=1,m),i=1,n)
        read(u,*) ((info_ref(i,j),j=1,m),i=1,m)
        read(u,*) ((hc0(i,j),j=1,m),i=1,m)
        read(u,*) ((cluster(i,j),j=1,m),i=1,m)
        fit=zero_inflated_negative_binomial_p_fit(y,x,exog_infl=z,p=p,offset=off,exposure=expo)
        if (fit%status/=0) then
            print *, 'Fit failed',ic,p,n,k,q,trim(fit%message),fit%gradient_inf_norm
            error stop 1
        end if
        if (fit%p/=p.or.fit%model/=merge('zinb1','zinb2',p==1).or..not.fit%converged) error stop 'model flags'
        call close_vec(fit%params,params,3.0e-6_dp,'fit params')
        call close_vec(reshape(fit%cov_params,[m*m]),reshape(cov,[m*m]),3.0e-6_dp,'covariance')
        call close_vec([fit%llf],[ll_ref],2.0e-10_dp,'loglike')
        call close_vec(fit%main_mean,mu,4.0e-6_dp,'main mean')
        call close_vec(fit%inflation_prob,pi,3.0e-6_dp,'gate prob')
        call close_vec(fit%fittedvalues,mean,4.0e-6_dp,'mixture mean')
        call close_vec(fit%prob_zero,pmf(:,1),3.0e-6_dp,'zero prob')
        call close_vec(fit%variance(x,z,off,expo),var,8.0e-6_dp,'variance')
        call close_vec(fit%predict(x,z,off,expo),fit%fittedvalues,1.0e-12_dp,'predict')
        call close_vec(fit%cdf(int(y),x,z,off,expo),cdf,4.0e-6_dp,'cdf')
        probs=fit%predict_prob(x,6,z,off,expo)
        call close_vec(reshape(probs,[n*7]),reshape(pmf,[n*7]),4.0e-6_dp,'probabilities')
        call close_vec([fit%aic,fit%bic],[-2*ll_ref+2*m,-2*ll_ref+log(real(n,dp))*m],2.0e-10_dp,'IC')
        diag=fit%diagnose(y)
        if (diag%status/=0) error stop 'diagnostics failed'
        call close_vec(diag%pearson_resid,(y-mean)/sqrt(var),8.0e-6_dp,'Pearson residual')
        call close_vec(diag%pit_upper,cdf,4.0e-6_dp,'PIT upper')
        call close_vec(diag%prob_zero,pmf(:,1),3.0e-6_dp,'diagnostic zeros')
        call close_vec([sum(diag%logpmf)],[fit%llf],2.0e-12_dp,'observed logpmf')
        call zero_inflated_negative_binomial_p_loglike_score(y,x,z,trial,ll,score,ok,p,off,expo,sobs,llobs,info)
        if (.not.ok) error stop 'trial likelihood failed'
        call close_vec(llobs,llobs_ref,1.0e-9_dp,'trial llobs')
        call close_vec([ll],[sum(llobs_ref)],1.0e-10_dp,'trial ll')
        call close_vec(score,sum(sobs_ref,dim=1),3.0e-8_dp,'trial score')
        call close_vec(reshape(sobs,[n*m]),reshape(sobs_ref,[n*m]),2.0e-8_dp,'trial score obs')
        call close_vec(reshape(info,[m*m]),reshape(info_ref,[m*m]),3.0e-7_dp,'trial info')
        call zero_inflated_negative_binomial_p_loglike_score(y,x,z,fit%params,ll,score,ok,p,off,expo,information=info)
        if (.not.ok.or.maxval(abs(score))>2.0e-5_dp) error stop 'fit score'
        call close_vec(reshape(matmul(info,fit%cov_params),[m*m]), &
            reshape(reshape([((merge(1.0_dp,0.0_dp,i==j),i=1,m),j=1,m)],[m,m]),[m*m]),2.0e-6_dp,'info inverse')
        checks=checks+2
        if (mod(ic,4)==1) then
            other=zero_inflated_negative_binomial_p_fit(y,x(:,2:),exog_infl=z,p=p, &
                offset=off+log(expo),add_intercept=.true.,start_params=trial,cov_type='HC0')
            if (other%status/=0.or..not.other%inserted_intercept) error stop 'HC0/start/intercept failed'
            call close_vec(other%params,params,3.0e-6_dp,'start invariance')
            call close_vec(reshape(other%cov_params,[m*m]),reshape(hc0,[m*m]),4.0e-6_dp,'HC0 covariance')
            call close_vec(other%predict(x(:,2:),z,off,expo),mean,4.0e-6_dp,'auto intercept predict')
            groups=[(mod(i-1,17),i=1,n)]
            other=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,p=p,offset=off,exposure=expo, &
                start_params=trial,cov_type='cluster',groups=groups,cluster_correction=.false.)
            if (other%status/=0.or.other%n_groups/=17) error stop 'cluster failed'
            call close_vec(reshape(other%cov_params,[m*m]),reshape(cluster,[m*m]),5.0e-6_dp,'cluster CR0')
            pois=glm_poisson(y,x)
            compare=compare_count_models(poisson=pois,zinb=fit)
            if (compare%status/=0) error stop 'compare failed'
            if (compare%names(2)/=merge('ZINB1','ZINB2',p==1)) error stop 'compare label failed'
            checks=checks+1
        end if
        if (ic==1) then
            other=zero_inflated_negative_binomial_p_fit(y,x,p=p,offset=off,exposure=expo)
            if (other%status/=0.or..not.other%default_inflation) error stop 'default inflation'
            call close_vec(other%params,fit%params,1.0e-10_dp,'default inflation equivalence')
            call close_vec(other%predict(x,offset=off,exposure=expo),mean,4.0e-6_dp,'default gate predict')
            boot=fit%parametric_lr_bootstrap(m,null_value=fit%alpha,n_reps=19,seed=13579,max_iter=250,tol=1.0e-4_dp)
            if (boot%status/=0.or.boot%observed_lr>1.0e-4_dp) then
                print *, trim(boot%message),boot%n_success,boot%observed_lr
                error stop 'NB1 dispersion bootstrap failed'
            end if
            call close_vec([boot%restricted_params(m)],[fit%alpha],1.0e-12_dp,'NB1 bootstrap alpha scale')
            checks=checks+1
        end if
        if (ic==ncases) then
            other=zero_inflated_negative_binomial_fit(y,x,exog_infl=z,offset=off,exposure=expo)
            if (other%status/=0.or.other%p/=2) error stop 'default NB2 failed'
            call close_vec(other%params,fit%params,1.0e-12_dp,'legacy default')
        end if
        deallocate(y,x,z,off,expo,params,cov,mu,pi,mean,var,pmf,cdf,trial,llobs_ref,sobs_ref,info_ref,hc0,cluster,groups)
    end do
    xx=1.0_dp
    do ic=1,nstress
        read(u,*) p,iy
        read(u,*) theta
        read(u,*) ll_ref
        read(u,*) g_ref
        read(u,*) ((h_ref(i,j),j=1,3),i=1,3)
        call zero_inflated_negative_binomial_p_loglike_score([real(iy,dp)],xx,xx,theta,ll,score,ok,p,information=info)
        if (.not.ok) error stop 'stress likelihood'
        call close_vec([ll],[ll_ref],2.0e-7_dp,'stress ll')
        call close_vec(score,g_ref,1.0e-5_dp,'stress score')
        call close_vec(reshape(info,[9]),reshape(h_ref,[9]),3.0e-5_dp,'stress information')
    end do
    close(u)
    ! Verify the NB1/NB2 mixture sampler with an intercept-only fixed parameter vector.
    n=100000;allocate(x(n,1),z(n,1),off(n));x=1.0_dp;z=1.0_dp;off=0.0_dp
    theta=[-0.4_dp,log(4.0_dp),log(0.7_dp)];alpha=exp(theta(3));rng=1357924
    do p=1,2
        call count_simulate_model(theta,x,z,off,merge('zinb1','zinb2',p==1),.false.,rng,draw,ok)
        if (.not.ok) error stop 'NB mixture simulation'
        avg=sum(draw)/n;v=sum((draw-avg)**2)/n
        call close_vec([avg],[4.0_dp/(1.0_dp+exp(theta(1)))],0.015_dp,'simulated mean',.false.)
        call close_vec([v],[(4.0_dp+alpha*4.0_dp**p+16.0_dp/(1.0_dp+exp(-theta(1))))/ &
            (1.0_dp+exp(theta(1)))],0.04_dp,'simulated variance',.false.)
    end do
    other=zero_inflated_negative_binomial_p_fit([0.0_dp,1.0_dp],xx,p=3)
    if (other%status==0) error stop 'invalid power accepted'
    call zero_inflated_negative_binomial_p_loglike_score([0.0_dp],xx,xx,[0.0_dp,0.0_dp,-1.0_dp],ll,score,ok)
    if (ok) error stop 'invalid dispersion accepted'
    checks=checks+2
    print *, 'PASS: ',ncases,' fitted models, ',nstress,' high-precision cases; ',checks,' checks'
    print *, 'Maximum scaled deterministic reference error: ',max_error
contains
    subroutine close_vec(a,b,tol,label,track)
        real(dp), intent(in) :: a(:),b(:),tol
        character(len=*), intent(in) :: label
        logical, optional, intent(in) :: track
        real(dp) :: err(size(a))
        integer :: loc(1)
        logical :: include
        if (size(a)/=size(b).or..not.all(ieee_is_finite(a))) error stop 'shape/nonfinite'
        err=abs(a-b)/(1.0_dp+abs(b));loc=maxloc(err)
        include=.true.;if (present(track)) include=track
        if (include) max_error=max(max_error,maxval(err))
        if (maxval(err)>tol) then
            print *, 'FAIL ',ic,p,label,' index',loc,' actual',a(loc),' expected',b(loc),' scaled error',maxval(err)
            error stop 1
        end if
        checks=checks+size(a)
    end subroutine close_vec
end program test_zinbp
