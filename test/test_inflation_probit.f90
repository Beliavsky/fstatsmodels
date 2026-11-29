program test_inflation_probit
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_negative_binomial_p_fit, &
        zero_inflated_results, zero_inflated_poisson_loglike_score, zero_inflated_negative_binomial_p_loglike_score, &
        zero_inflated_generalized_poisson_fit, zigp_results, zigp_loglike_score, zigp_information, &
        count_marginal_effects, zero_inflated_diagnostics, count_parametric_lr_results
    use statsmodels_count_restricted, only: count_simulate_model
    implicit none
    integer :: u,ncase,nstress,ic,mid,p,ip,n,k,q,m,i,j,checks=0,rng,iy
    integer, allocatable :: iyvec(:)
    real(dp), allocatable :: y(:),x(:,:),z(:,:),off(:),expo(:),trial(:),lref(:),sref(:,:),href(:,:), &
        params(:),cov(:,:),robust(:,:),mu(:),pi(:),mean(:),v(:),pmf(:,:),ame(:),amese(:), &
        score(:),sobs(:,:),llobs(:),info(:,:),a(:),b(:),probs(:,:),draw(:),theta(:)
    real(dp) :: ll,llref,max_error=0.0_dp,xx(1,1),zz(1,1),tail,ratio
    logical :: ok
    character(len=6) :: link
    character(len=512) :: path
    type(zero_inflated_results) :: fit,other
    type(zigp_results) :: gp,gpother
    type(count_marginal_effects) :: eff
    type(zero_inflated_diagnostics) :: diag
    type(count_parametric_lr_results) :: boot
    path='test/fixtures/inflation_probit_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncase,nstress
    do ic=1,ncase
        read(u,*) mid,p,ip,n,k,q
        link=merge('probit','logit ',ip==1)
        m=k+q+merge(0,1,mid==0)
        allocate(y(n),x(n,k),z(n,q),off(n),expo(n),trial(m),lref(n),sref(n,m),href(m,m), &
            params(m),cov(m,m),robust(m,m),mu(n),pi(n),mean(n),v(n),pmf(n,7),ame(k+q),amese(k+q))
        read(u,*) y
        read(u,*) ((x(i,j),j=1,k),i=1,n)
        read(u,*) ((z(i,j),j=1,q),i=1,n)
        read(u,*) off
        read(u,*) expo
        read(u,*) trial
        read(u,*) lref
        read(u,*) ((sref(i,j),j=1,m),i=1,n)
        read(u,*) ((href(i,j),j=1,m),i=1,m)
        read(u,*) params
        read(u,*) ((cov(i,j),j=1,m),i=1,m)
        read(u,*) ((robust(i,j),j=1,m),i=1,m)
        read(u,*) llref
        read(u,*) mu
        read(u,*) pi
        read(u,*) mean
        read(u,*) v
        read(u,*) ((pmf(i,j),j=1,7),i=1,n)
        read(u,*) ame
        read(u,*) amese
        iyvec=int(y)
        select case(mid)
        case(0)
            call zero_inflated_poisson_loglike_score(y,x,z,trial,ll,score,ok,off,expo,sobs,llobs,info,link)
        case(1,2)
            call zero_inflated_negative_binomial_p_loglike_score(y,x,z,trial,ll,score,ok,p,off,expo,sobs,llobs,info,link)
        case(3,4)
            call zigp_loglike_score(iyvec,x,z,trial,ll,score,ok,p,off,expo,link,sobs,llobs)
            if (.not.ok) error stop 'GP score failed'
            call zigp_information(iyvec,x,z,trial,info,ok,p,off,expo,link)
        end select
        if (.not.ok) error stop 'trial likelihood invalid'
        call close_vec([ll],[sum(lref)],3.0e-11_dp,'trial likelihood')
        call close_vec(llobs,lref,3.0e-10_dp,'observation likelihoods')
        call close_vec(score,sum(sref,dim=1),3.0e-8_dp,'score')
        call close_mat(sobs,sref,3.0e-8_dp,'observation scores')
        call close_mat(info,href,4.0e-7_dp,'information')
        ! Some fits start automatically; others use a perturbed reference point.
        select case(mid)
        case(0)
            if (q==1) then
                fit=zero_inflated_poisson_fit(y,x,z,offset=off,exposure=expo,inflation=link,cov_type='HC0')
            else
                fit=zero_inflated_poisson_fit(y,x,z,offset=off,exposure=expo,inflation=link,cov_type='HC0',start_params=trial)
            end if
        case(1,2)
            if (q==1) then
                fit=zero_inflated_negative_binomial_p_fit(y,x,z,p=p,offset=off,exposure=expo,inflation=link,cov_type='HC0')
            else
                fit=zero_inflated_negative_binomial_p_fit(y,x,z,p=p,offset=off,exposure=expo, &
                    inflation=link,cov_type='HC0',start_params=trial)
            end if
        case(3,4)
            if (q==1) then
                gp=zero_inflated_generalized_poisson_fit(iyvec,x,z,p,off,expo,inflation=link,cov_type='HC0',tol=1.0e-9_dp)
            else
                gp=zero_inflated_generalized_poisson_fit(iyvec,x,z,p,off,expo,inflation=link, &
                    cov_type='HC0',start_params=trial,tol=1.0e-9_dp)
            end if
        end select
        if (mid<=2) then
            if (fit%status/=0) then
                print *, 'Fit failed:',ic,mid,link,trim(fit%message),fit%gradient_inf_norm
                error stop 1
            end if
            if (fit%inflation/=link) error stop 'link not retained'
            call close_vec(fit%params,params,5.0e-6_dp,'fit params')
            call close_mat(fit%cov_params_nonrobust,cov,5.0e-6_dp,'covariance')
            call close_mat(fit%cov_params,robust,5.0e-6_dp,'robust covariance')
            call close_vec([fit%llf],[llref],3.0e-10_dp,'fit loglike')
            call close_vec(fit%main_mean,mu,7.0e-6_dp,'count mean')
            call close_vec(fit%inflation_prob,pi,7.0e-6_dp,'gate prob')
            call close_vec(fit%fittedvalues,mean,7.0e-6_dp,'mean')
            call close_vec(fit%predict(x,z,off,expo),mean,7.0e-6_dp,'predict mean')
            call close_vec(fit%variance(x,z,off,expo),v,1.0e-5_dp,'variance')
            probs=fit%predict_prob(x,6,z,off,expo)
            call close_mat(probs,pmf,7.0e-6_dp,'probabilities')
            diag=fit%diagnose(y)
            if (diag%status/=0) error stop 'diagnostic status'
            call close_vec([sum(diag%logpmf)],[fit%llf],1.0e-10_dp,'diagnostic log probability')
            eff=fit%marginal_effects(x,z,off,expo)
            if (ic==1) then
                other=zero_inflated_poisson_fit(y,x,offset=off,exposure=expo,inflation=link,start_params=trial)
                if (other%status/=0.or..not.other%default_inflation) error stop 'ZIP default gate'
                call close_vec(other%params,fit%params,5.0e-6_dp,'default gate equivalence')
                other=zero_inflated_poisson_fit(y,x,z,inflation='invalid')
                if (other%status==0) error stop 'invalid inflation'
                boot=fit%parametric_lr_bootstrap(2,n_reps=19,seed=881,null_value=fit%params(2),max_iter=400)
                if (boot%status/=0) then
                    print *,trim(boot%message)
                    error stop 'probit bootstrap'
                end if
                ! Tail prediction where 1-Phi(10) rounds to zero.
                other=fit
                other%params(1)=10.0_dp
                a=other%predict(x(:1,:),z(:1,:),off(:1),expo(:1))
                b=other%predict_main(x(:1,:),z(:1,:),off(:1),expo(:1))
                tail=0.5_dp*erfc(10.0_dp/sqrt(2.0_dp))
                ratio=a(1)/(b(1)*tail)
                call close_vec([ratio],[1.0_dp],1.0e-12_dp,'tail prediction')
                a=other%logpmf([1],x(:1,:),z(:1,:),off(:1),expo(:1))
                call close_vec(a,[log(tail)+log(b(1))-b(1)],1.0e-12_dp,'tail logpmf')
            end if
        else
            if (gp%status/=0) then
                print *, 'GP fit failed:',ic,mid,link,trim(gp%message),gp%gradient_inf_norm
                error stop 1
            end if
            if (gp%inflation/=link) error stop 'GP link not retained'
            call close_vec(gp%params,params,5.0e-6_dp,'GP fit params')
            call close_mat(gp%cov_params_nonrobust,cov,5.0e-6_dp,'GP covariance')
            call close_mat(gp%cov_params,robust,5.0e-6_dp,'GP robust covariance')
            call close_vec([gp%llf],[llref],3.0e-10_dp,'GP fit loglike')
            call close_vec(gp%main_mean,mu,7.0e-6_dp,'GP count mean')
            call close_vec(gp%inflation_prob,pi,7.0e-6_dp,'GP gate prob')
            call close_vec(gp%fittedvalues,mean,7.0e-6_dp,'GP mean')
            call close_vec(gp%predict(x,z,off,expo,ok),mean,7.0e-6_dp,'GP predict mean')
            if (.not.ok) error stop 'GP predict'
            call close_vec(gp%variance(x,z,off,expo,ok),v,1.0e-5_dp,'GP variance')
            if (.not.ok) error stop 'GP variance'
            probs=gp%predict_prob(x,[(j,j=0,6)],z,off,expo,ok)
            if (.not.ok) error stop 'GP probabilities'
            call close_mat(probs,pmf,7.0e-6_dp,'GP probabilities')
            eff=gp%marginal_effects(x,z,off,expo)
            if (mid==3.and.ip==1.and.q==1) then
                gpother=zero_inflated_generalized_poisson_fit(iyvec,x,p=p,offset=off,exposure=expo, &
                    start_params=trial,inflation=link,tol=1.0e-9_dp)
                if (gpother%status/=0.or..not.gpother%default_inflation) error stop 'GP default gate'
                call close_vec(gpother%params,gp%params,5.0e-6_dp,'GP default gate equivalence')
                gpother=gp
                gpother%params(1)=10.0_dp
                a=gpother%predict(x(:1,:),z(:1,:),off(:1),expo(:1),ok)
                if (.not.ok) error stop 'GP tail predict'
                b=gpother%predict_main(x(:1,:),z(:1,:),off(:1),expo(:1),ok)
                tail=0.5_dp*erfc(10.0_dp/sqrt(2.0_dp))
                call close_vec([a(1)/(b(1)*tail)],[1.0_dp],1.0e-12_dp,'GP tail prediction')
            end if
        end if
        call close_vec([eff%ame_count,eff%ame_gate],ame,1.0e-5_dp,'marginal effects')
        call close_vec([eff%ame_se_count,eff%ame_se_gate],amese,1.0e-5_dp,'marginal effect standard errors')
        print *, 'PASS fit',ic,mid,trim(link)
        deallocate(y,x,z,off,expo,trial,lref,sref,href,params,cov,robust,mu,pi,mean,v,pmf,ame,amese)
    end do
    xx=1.0_dp;zz=1.0_dp
    do ic=1,nstress
        read(u,*) mid,p,iy
        m=2+merge(0,1,mid==0)
        allocate(theta(m),sref(1,m),href(m,m))
        read(u,*) theta
        read(u,*) llref
        read(u,*) sref(1,:)
        read(u,*) ((href(i,j),j=1,m),i=1,m)
        select case(mid)
        case(0)
            call zero_inflated_poisson_loglike_score([real(iy,dp)],xx,zz,theta,ll,score,ok, &
                information=info,inflation='probit')
        case(1,2)
            call zero_inflated_negative_binomial_p_loglike_score([real(iy,dp)],xx,zz,theta,ll,score,ok,p, &
                information=info,inflation='probit')
        case(3,4)
            call zigp_loglike_score([iy],xx,zz,theta,ll,score,ok,p,inflation='probit')
            if (.not.ok) error stop 'stress GP score'
            call zigp_information([iy],xx,zz,theta,info,ok,p,inflation='probit')
        end select
        if (.not.ok) error stop 'stress likelihood invalid'
        call close_vec([ll],[llref],2.0e-10_dp,'stress loglike')
        call close_vec(score,sref(1,:),2.0e-9_dp,'stress score')
        call close_mat(info,href,2.0e-9_dp,'stress Hessian')
        deallocate(theta,sref,href)
    end do
    close(u)
    print '(a,es13.5)', 'Maximum scaled deterministic reference error: ',max_error
    ! The structural gate must affect simulated probabilities, not just the likelihood.
    allocate(x(100000,1),z(100000,1),off(100000))
    x=1.0_dp;z=1.0_dp;off=0.0_dp;rng=487133
    call count_simulate_model([1.0_dp,log(4.0_dp)],x,z,off,'zip',.false.,rng,draw,ok,inflation='probit')
    if (.not.ok) error stop 'probit simulation'
    tail=0.5_dp*erfc(1.0_dp/sqrt(2.0_dp))
    call close_vec([sum(draw)/real(size(draw),dp)],[4.0_dp*tail],1.5e-2_dp,'simulation mean')
    print '(a,i0,a,i0,a,i0,a,es13.5)', 'PASS: ',ncase,' fitted datasets, ',nstress,' high-precision cases, ', &
        checks,' checks; maximum error including simulation ',max_error
contains
    subroutine close_vec(got,expected,tol,label)
        real(dp), intent(in) :: got(:)
        real(dp), intent(in) :: expected(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(got)/=size(expected)) error stop 'comparison dimensions'
        if (.not.all(ieee_is_finite(got))) error stop 'nonfinite comparison'
        err=maxval(abs(got-expected)/(1.0_dp+abs(expected)))
        checks=checks+size(got)
        max_error=max(max_error,err)
        if (err>tol) then
            print *, 'Case',ic,' ',label,' error',err,' tolerance',tol
            i=maxloc(abs(got-expected)/(1.0_dp+abs(expected)),dim=1)
            print *, 'Got, expected:',got(i),expected(i)
            error stop 2
        end if
    end subroutine close_vec
    subroutine close_mat(got,expected,tol,label)
        real(dp), intent(in) :: got(:,:)
        real(dp), intent(in) :: expected(:,:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        call close_vec(reshape(got,[size(got)]),reshape(expected,[size(expected)]),tol,label)
    end subroutine close_mat
end program test_inflation_probit
