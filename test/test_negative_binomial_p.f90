program test_negative_binomial_p
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use statsmodels, only: negative_binomial_p_fit, negative_binomial_p_results, &
        negative_binomial_p_loglike_score, negative_binomial_p_information, &
        negative_binomial_p_probabilities, negative_binomial_p_score_obs
    implicit none
    integer, parameter :: dp=real64
    type(negative_binomial_p_results) :: fit, other
    integer :: u,ncases,nstress,ic,p,n,k,nc,i,j,checks,yy
    integer, allocatable :: y(:),counts(:)
    real(dp), allocatable :: x(:,:),off(:),expo(:),params(:),cov(:,:),mu(:),var(:),trial(:), &
        llobs_ref(:),sobs_ref(:,:),info_ref(:,:),prob_ref(:,:),llobs(:),sobs(:,:),info(:,:),prob(:,:),pred(:),score(:)
    real(dp) :: ll_ref,ll,max_error,beta,alpha,g_ref(2),h_ref(2,2),nan
    real(dp) :: xx(1,1)
    logical :: ok
    character(len=512) :: path
    checks=0;max_error=0.0_dp
    path='test/fixtures/negative_binomial_p_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases,nstress
    do ic=1,ncases
        read(u,*) p,n,k,nc
        allocate(y(n),counts(nc),x(n,k),off(n),expo(n),params(k+1),cov(k+1,k+1),mu(n),var(n),trial(k+1), &
            llobs_ref(n),sobs_ref(n,k+1),info_ref(k+1,k+1),prob_ref(n,nc))
        read(u,*) y
        read(u,*) ((x(i,j),j=1,k),i=1,n)
        read(u,*) off
        read(u,*) expo
        read(u,*) params
        read(u,*) ((cov(i,j),j=1,k+1),i=1,k+1)
        read(u,*) ll_ref
        read(u,*) mu
        read(u,*) var
        read(u,*) trial
        read(u,*) llobs_ref
        read(u,*) ((sobs_ref(i,j),j=1,k+1),i=1,n)
        read(u,*) ((info_ref(i,j),j=1,k+1),i=1,k+1)
        read(u,*) counts
        read(u,*) ((prob_ref(i,j),j=1,nc),i=1,n)
        fit=negative_binomial_p_fit(y,x,p=p,offset=off,exposure=expo)
        if (fit%status/=0) then
            print *, 'Fit failed: ',ic,p,n,k,fit%status,trim(fit%message),fit%gradient_inf_norm
            error stop 1
        end if
        call close_vec(fit%params,params,2.0e-6_dp,'fit params')
        call close_vec(reshape(fit%cov_params,[(k+1)**2]),reshape(cov,[(k+1)**2]),4.0e-6_dp,'covariance')
        call close_vec([fit%llf],[ll_ref],2.0e-9_dp,'fit likelihood')
        call close_vec(fit%fittedvalues,mu,2.0e-6_dp,'fit means')
        call close_vec(fit%fitted_variance,var,4.0e-6_dp,'fit variance')
        call close_vec(fit%resid_pearson,(real(y,dp)-mu)/sqrt(var),3.0e-6_dp,'Pearson residuals')
        call close_vec([fit%aic,fit%bic],[-2*ll_ref+2*(k+1),-2*ll_ref+log(real(n,dp))*(k+1)], &
            2.0e-9_dp,'information criteria')
        if (fit%df_model/=k-1.or.fit%df_resid/=n-k.or..not.fit%converged) error stop 'df/convergence'
        checks=checks+3
        call close_vec([sum(fit%loglike_obs)],[fit%llf],2.0e-12_dp,'sum loglikeobs')
        if (maxval(abs(sum(fit%score_obs,dim=1)))/n>3.0e-6_dp) error stop 'nonstationary fit'
        checks=checks+1
        call negative_binomial_p_score_obs(y,x,trial,llobs,sobs,ok,p,off,expo)
        if (.not.ok) error stop 'score obs failed'
        call close_vec(llobs,llobs_ref,3.0e-8_dp,'loglikeobs trial')
        call close_vec(reshape(sobs,[n*(k+1)]),reshape(sobs_ref,[n*(k+1)]),2.0e-8_dp,'score obs trial')
        call negative_binomial_p_loglike_score(y,x,trial,ll,score,ok,p,off,expo)
        if (.not.ok) error stop 'score failed'
        call close_vec(score,sum(sobs_ref,dim=1),2.0e-8_dp,'sum score')
        call close_vec([ll],[sum(llobs_ref)],2.0e-9_dp,'sum likelihood')
        call negative_binomial_p_information(y,x,trial,info,ok,p,off,expo)
        if (.not.ok) error stop 'info failed'
        call close_vec(reshape(info,[(k+1)**2]),reshape(info_ref,[(k+1)**2]),2.0e-7_dp,'analytic Hessian trial')
        prob=negative_binomial_p_probabilities(x,trial,counts,p,off,expo,ok)
        if (.not.ok) error stop 'probabilities failed'
        call close_vec(reshape(prob,[n*nc]),reshape(prob_ref,[n*nc]),3.0e-9_dp,'probabilities')
        pred=fit%predict(x,off,expo,ok)
        if (.not.ok) error stop 'predict failed'
        call close_vec(pred,fit%fittedvalues,2.0e-12_dp,'predict')
        pred=fit%variance(x,off,expo,ok)
        if (.not.ok) error stop 'variance failed'
        call close_vec(pred,fit%fitted_variance,2.0e-12_dp,'variance')
        prob=fit%predict_prob(x,counts,off,expo,ok)
        if (.not.ok) error stop 'predict_prob failed'
        if (any(prob<0.0_dp).or.any(prob>1.0_dp+1.0e-12_dp)) error stop 'invalid probs'
        checks=checks+1
        if (mod(ic,8)==2.and.k>1) then
            other=negative_binomial_p_fit(y,x(:,2:),p=p,offset=off+log(expo),add_intercept=.true.)
            if (other%status/=0.or..not.other%inserted_intercept) error stop 'automatic constant'
            call close_vec(other%params,fit%params,2.0e-6_dp,'offset/exposure/constant equivalence')
            pred=other%predict(x(:,2:),off,expo,ok)
            if (.not.ok) error stop 'auto constant predict'
            call close_vec(pred,fit%fittedvalues,2.0e-6_dp,'automatic constant prediction')
            other=negative_binomial_p_fit(y,x,p=p,offset=off,exposure=expo,start_params=trial)
            if (other%status/=0) error stop 'explicit start failed'
            call close_vec(other%params,fit%params,2.0e-6_dp,'explicit start invariance')
        end if
        deallocate(y,counts,x,off,expo,params,cov,mu,var,trial,llobs_ref,sobs_ref,info_ref,prob_ref)
    end do
    xx=1.0_dp
    do ic=1,nstress
        read(u,*) p,yy
        read(u,*) beta,alpha,ll_ref
        read(u,*) g_ref
        read(u,*) ((h_ref(i,j),j=1,2),i=1,2)
        call negative_binomial_p_loglike_score([yy],xx,[beta,alpha],ll,score,ok,p)
        if (.not.ok) error stop 'stress score'
        call close_vec([ll],[ll_ref],2.0e-7_dp,'high precision ll')
        call close_vec(score,g_ref,3.0e-6_dp,'high precision score')
        call negative_binomial_p_information([yy],xx,[beta,alpha],info,ok,p)
        if (.not.ok) error stop 'stress information'
        ! Cross derivatives can be near zero when y is almost exactly mu;
        ! exp(beta) has an absolute rounding error of order eps*mu. For
        ! NB2 this is amplified by up to mu on the raw alpha scale.
        call close_vec([info(1,1),info(2,2)],[h_ref(1,1),h_ref(2,2)],2.0e-5_dp,'high precision Hessian diagonal')
        if (abs(info(1,2)-h_ref(1,2))>2.0e-5_dp*(1.0_dp+abs(h_ref(1,2)))+ &
            8.0_dp*epsilon(1.0_dp)*exp(real(p,dp)*beta)) then
            print *, 'Stress cross derivative',ic,info(1,2),h_ref(1,2)
            error stop 'high precision cross derivative'
        end if
        checks=checks+2
    end do
    close(u)
    allocate(y(12),x(12,2),expo(12));x(:,1)=1.0_dp
    do i=1,12
        y(i)=mod(i,5);x(i,2)=real(i,dp)/4.0_dp
    end do
    expo=1.0_dp
    other=negative_binomial_p_fit(y,x,p=3)
    if (other%status==0) error stop 'bad power accepted'
    other=negative_binomial_p_fit(y,x,max_iter=0)
    if (other%status==0) error stop 'bad iteration limit accepted'
    other=negative_binomial_p_fit(y,x,start_params=[0.0_dp,0.0_dp,-0.1_dp])
    if (other%status==0) error stop 'bad start accepted'
    other=negative_binomial_p_fit(y,spread(x(:,1),2,2))
    if (other%status==0) error stop 'rank deficiency accepted'
    expo(1)=0.0_dp
    other=negative_binomial_p_fit(y,x,exposure=expo)
    if (other%status==0) error stop 'zero exposure accepted'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    expo(1)=nan
    other=negative_binomial_p_fit(y,x,exposure=expo)
    if (other%status==0) error stop 'nonfinite exposure accepted'
    y=-1
    other=negative_binomial_p_fit(y,x)
    if (other%status==0) error stop 'negative counts accepted'
    y=0
    other=negative_binomial_p_fit(y,x)
    if (other%status==0) error stop 'all zero counts accepted'
    y=3
    other=negative_binomial_p_fit(y,x(:,1:1))
    if (other%status==0) error stop 'Poisson boundary accepted as positive-dispersion MLE'
    checks=checks+9
    print *, 'PASS NB-P ',ncases,' fitted datasets, ',nstress,' stress cases, ',checks,' checks; max scaled error ',max_error
contains
    subroutine close_vec(actual,expected,tol,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        real(dp) :: err(size(expected))
        integer :: at
        if (size(actual)/=size(expected)) error stop 'shape mismatch'
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite result'
        err=abs(actual-expected)/(1.0_dp+abs(expected))
        at=maxloc(err,dim=1)
        max_error=max(max_error,err(at));checks=checks+size(expected)
        if (err(at)>tol) then
            print *, 'Case ',ic,' p ',p,' ',label,' error ',err(at),' got ',actual(at),' expected ',expected(at),' index ',at
            error stop 1
        end if
    end subroutine close_vec
end program test_negative_binomial_p
