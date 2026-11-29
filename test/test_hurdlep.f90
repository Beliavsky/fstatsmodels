! SPDX-License-Identifier: MIT
program test_hurdlep
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: hurdle_negative_binomial_p_fit, hurdle_negative_binomial_fit, &
        hurdle_poisson_fit, hurdle_results, count_marginal_effects, zero_inflated_diagnostics, count_parametric_lr_results, &
        compare_count_models, count_model_comparison_results
    use statsmodels_count_restricted, only: count_simulate_model
    implicit none
    integer, parameter :: dp=real64
    integer :: u,ncases,ic,n,k,q,m,p,pz,i,j,checks,rng,ibeta
    real(dp), allocatable :: y(:),x(:,:),z(:,:),off(:),expo(:),params(:),cov(:,:),hc0(:,:),llobs(:),sobs(:,:), &
        mu(:),lambda(:),mean(:),var(:),pmf(:,:),cdf(:),mec(:),meg(:),pred(:,:),draw(:),xx(:,:),zz(:,:),oo(:)
    real(dp) :: maxerr,smu,slam,a,az,r,prob0,pc0,avg,v,theta(4),se
    character(len=512) :: path
    character(len=8) :: zero_dist,model
    logical :: ok
    type(hurdle_results) :: fit,other
    type(zero_inflated_diagnostics) :: diag
    type(count_marginal_effects) :: eff
    type(count_parametric_lr_results) :: boot
    type(count_model_comparison_results) :: cmp
    checks=0; maxerr=0.0_dp
    path='test/fixtures/hurdlep_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    do ic=1,ncases
        read(u,*) p,pz,n,k,q
        m=k+q+merge(1,0,p>0)+merge(1,0,pz>0)
        ibeta=q+merge(1,0,pz>0)+1
        allocate(y(n),x(n,k),z(n,q),off(n),expo(n),params(m),cov(m,m),hc0(m,m),llobs(n),sobs(n,m), &
            mu(n),lambda(n),mean(n),var(n),pmf(n,7),cdf(n),mec(n),meg(n))
        read(u,*) y
        read(u,*) ((x(i,j),j=1,k),i=1,n)
        read(u,*) ((z(i,j),j=1,q),i=1,n)
        read(u,*) off
        read(u,*) expo
        read(u,*) params
        read(u,*) ((cov(i,j),j=1,m),i=1,m)
        read(u,*) ((hc0(i,j),j=1,m),i=1,m)
        read(u,*) llobs
        read(u,*) ((sobs(i,j),j=1,m),i=1,n)
        read(u,*) mu
        read(u,*) lambda
        read(u,*) mean
        read(u,*) var
        read(u,*) ((pmf(i,j),j=1,7),i=1,n)
        read(u,*) cdf
        read(u,*) mec
        read(u,*) meg
        zero_dist='poisson'
        if (pz>0) zero_dist='negbin'
        if (p==0) then
            fit=hurdle_poisson_fit(y,x,exog_zero=z,offset=off,exposure=expo,zero_dist=zero_dist, &
                pzero=max(1,pz),cov_type='HC0')
            model='hpoisson'
        else
            fit=hurdle_negative_binomial_p_fit(y,x,exog_zero=z,p=p,offset=off,exposure=expo, &
                zero_dist=zero_dist,pzero=max(1,pz),cov_type='HC0')
            model=merge('hnb1','hnb2',p==1)
        end if
        if (fit%status/=0) then
            print *, 'Fit failed case',ic,p,pz,trim(fit%message),fit%gradient_inf_norm
            error stop 1
        end if
        if (fit%p/=p.or.fit%pzero/=pz.or.fit%model/=model.or..not.fit%converged) error stop 'power/model flags'
        call check(fit%params,params,2.0e-6_dp,'params')
        call check(reshape(fit%cov_params_nonrobust,[m*m]),reshape(cov,[m*m]),3.0e-6_dp,'covariance')
        call check(reshape(fit%cov_params,[m*m]),reshape(hc0,[m*m]),4.0e-6_dp,'HC0')
        call check([fit%llf],[sum(llobs)],2.0e-10_dp,'llf')
        call check(reshape(fit%score_obs,[n*m]),reshape(sobs,[n*m]),4.0e-6_dp,'score obs')
        call check(sum(fit%score_obs,dim=1),[(0.0_dp,j=1,m)],3.0e-5_dp,'total score')
        call check(fit%main_mean,mu,3.0e-6_dp,'count mean')
        call check(fit%zero_mean,lambda,3.0e-6_dp,'gate mean')
        call check(fit%prob_zero,pmf(:,1),3.0e-6_dp,'P0')
        call check(fit%fittedvalues,mean,3.0e-6_dp,'mean')
        call check(fit%predict(x,z,off,expo),mean,3.0e-6_dp,'predict')
        call check(fit%predict_prob_zero(x,z,off,expo),pmf(:,1),3.0e-6_dp,'predict zero')
        call check(fit%variance(x,z,off,expo),var,4.0e-6_dp,'variance')
        pred=fit%predict_prob(x,6,z,off,expo)
        call check(reshape(pred,[n*7]),reshape(pmf,[n*7]),3.0e-6_dp,'probabilities')
        call check(fit%cdf(int(y),x,z,off,expo),cdf,3.0e-6_dp,'CDF')
        call check(fit%logpmf(int(y),x,z,off,expo),llobs,5.0e-6_dp,'log PMF')
        diag=fit%diagnose(y)
        if (diag%status/=0) error stop 'diagnostics'
        call check(diag%prob_zero,pmf(:,1),3.0e-6_dp,'diagnostic zeros')
        call check(diag%pearson_resid,(y-mean)/sqrt(var),4.0e-6_dp,'Pearson')
        call check(diag%pit_upper,cdf,3.0e-6_dp,'PIT')
        call check([sum(diag%logpmf)],[fit%llf],1.0e-11_dp,'diagnostic llf')
        eff=fit%marginal_effects(x,z,off,expo)
        call check(eff%dmean_deta_count,mec,5.0e-6_dp,'count marginal derivative')
        call check(eff%dmean_deta_gate,meg,5.0e-6_dp,'gate marginal derivative')
        do j=1,k
            call check(eff%dmean_dx_count(:,j),mec*params(ibeta+j-1),5.0e-6_dp,'count marginal effect')
        end do
        do j=1,q
            call check(eff%dmean_dx_gate(:,j),meg*params(j),5.0e-6_dp,'gate marginal effect')
        end do
        ! Test old API, NB1 alias and combined exposure, plus bootstrap with both NB1 components.
        if (ic==14) then
            other=hurdle_negative_binomial_fit(y,x(:,2:),exog_zero=z,add_intercept=.true., &
                p=1,offset=off+log(expo),zero_dist='nb1')
            if (other%status/=0.or..not.other%inserted_intercept) error stop 'NB1 alias/intercept'
            call check(other%params,params,2.0e-6_dp,'alias params')
            call check(other%predict(x(:,2:),z,off,expo),mean,3.0e-6_dp,'inserted intercept predict')
            boot=other%parametric_lr_bootstrap(m,null_value=other%alpha,n_reps=19,seed=847,max_iter=300,tol=1.0e-5_dp)
            if (boot%status/=0) then
                print *, trim(boot%message)
                error stop 'NB1/NB1 parametric bootstrap'
            end if
            other=hurdle_negative_binomial_fit(y,x,exog_zero=z,p=2,offset=off,exposure=expo, &
                zero_dist='negbin',pzero=1)
            if (other%status/=0) error stop 'NB2 comparison fit'
            cmp=compare_count_models(hurdle_nb1=fit,hurdle_nb2=other)
            if (cmp%status/=0.or.cmp%names(2)/='HurdleNB1') error stop 'NB1 comparison'
            other=hurdle_negative_binomial_fit(y,x,p=1,zero_dist='negbin',pzero=1)
            if (other%status==0.or.index(other%message,'not identified')==0) error stop 'intercept identification'
            other=hurdle_negative_binomial_fit(y,x,p=3)
            if (other%status==0) error stop 'invalid count power'
            other=hurdle_poisson_fit(y,x,zero_dist='nb1',pzero=2)
            if (other%status==0) error stop 'conflicting zero power'
        end if
        print *, 'PASS case',ic,'p/pzero',p,pz
        deallocate(y,x,z,off,expo,params,cov,hc0,llobs,sobs,mu,lambda,mean,var,pmf,cdf,mec,meg)
    end do
    close(u)
    ! Independent simulation moments at fixed covariates, all four NB combinations.
    n=100000; allocate(xx(n,1),zz(n,1),oo(n)); xx=1.0_dp; zz=1.0_dp; oo=0.0_dp
    smu=2.4_dp; slam=0.8_dp; a=1.1_dp; az=0.8_dp
    theta=[log(slam),log(az),log(smu),log(a)]
    do p=1,2
        model=merge('hnb1','hnb2',p==1)
        do pz=1,2
            rng=90127+p+2*pz
            call count_simulate_model(theta,xx,zz,oo,model,.true.,rng,draw,ok,pzero=pz)
            if (.not.ok) error stop 'simulation'
            r=slam**(2-pz)/az; prob0=(1+slam/r)**(-r)
            r=smu**(2-p)/a; pc0=(1+smu/r)**(-r)
            avg=(1-prob0)*smu/(1-pc0)
            v=(1-prob0)*(smu+smu**2+a*smu**p)/(1-pc0)-avg**2
            se=sqrt(v/n)
            if (abs(sum(draw)/n-avg)>6*se) error stop 'simulation mean'
            if (abs(real(count(draw==0.0_dp),dp)/n-prob0)>6*sqrt(prob0*(1-prob0)/n)) error stop 'simulation P0'
            if (abs(sum((draw-avg)**2)/n-v)>0.07_dp*v) error stop 'simulation variance'
            checks=checks+3
        end do
    end do
    print *, 'PASS hurdle-P cases:',ncases,' checks:',checks,' max scaled error:',maxerr
contains
    subroutine check(actual,expected,tol,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'shape mismatch'
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite result'
        err=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        if (err>tol) then
            print *, 'Mismatch',ic,trim(label),err,tol
            error stop 2
        end if
        maxerr=max(maxerr,err); checks=checks+size(actual)
    end subroutine check
end program test_hurdlep
