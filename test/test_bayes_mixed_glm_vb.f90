program test_bayes_mixed_glm_vb
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : bayes_mixed_glm_vb_results, binomial_bayes_mixed_glm_vb_fit, &
        poisson_bayes_mixed_glm_vb_fit, bayes_mixed_glm_vb_elbo
    implicit none
    type(bayes_mixed_glm_vb_results) :: fit, bad
    real(dp), allocatable :: y(:),x(:,:),z(:,:), mean(:), sd(:),ref_mean(:),ref_sd(:), &
        gm(:),gs(:),ref_gm(:),ref_gs(:),pred(:)
    integer, allocatable :: ident(:)
    integer :: io, i, j, n,p,q,k,nc,icase,ncase,family,passed
    real(dp) :: fp,vp,reference_elbo,final_elbo,current_elbo,err,largest,graderr,fiterr
    real(dp) :: eps, plusval, minusval, numerical_grad
    logical :: valid
    character(len=8) :: fam
    character(len=512) :: fixture
    fixture='test/fixtures/bayes_mixed_glm_vb_reference.dat'
    if (command_argument_count()>=1) call get_command_argument(1,fixture)
    open(newunit=io,file=trim(fixture),status='old',action='read')
    read(io,*) ncase
    largest=0.0_dp
    passed=0
    do icase=1,ncase
        read(io,*) n,p,q,family,fp,vp
        allocate(ident(q))
        read(io,*) ident
        nc=maxval(ident)+1
        k=p+nc+q
        allocate(y(n),x(n,p),z(n,q),mean(k),sd(k),ref_mean(k),ref_sd(k), &
            gm(k),gs(k),ref_gm(k),ref_gs(k))
        do i=1,n
            read(io,*) y(i),x(i,:),z(i,:)
        end do
        read(io,*) reference_elbo
        read(io,*) ref_gm
        read(io,*) ref_gs
        read(io,*) ref_mean
        read(io,*) ref_sd
        read(io,*) final_elbo
        mean=0.0_dp;mean(p+1:p+nc)=-0.25_dp
        sd=exp(-0.5_dp)
        fam='poisson'
        if (family==0) fam='binomial'
        current_elbo=bayes_mixed_glm_vb_elbo(y,x,z,ident,trim(fam),mean,sd, &
            fe_p=fp,vcp_p=vp,grad_mean=gm,grad_logsd=gs,valid=valid)
        if (.not.valid) error stop 'ELBO evaluator rejected valid reference case'
        err=abs(current_elbo-reference_elbo)
        graderr=max(maxval(abs(gm-ref_gm)),maxval(abs(gs-ref_gs)))
        print '(a,i0,a,a,a,es12.4,a,es12.4)', 'case ',icase,' family ',trim(fam), &
            ' initial ELBO error ',err, ' gradient error ',graderr
        if (err>1.0e-8_dp .or. graderr>2.0e-6_dp) error stop 'VB ELBO/gradient mismatch'
        if (icase<=4) then
            ! Independent central differences test all analytic mean/log-SD gradients.
            eps=2.0e-5_dp
            do j=1,k
                mean(j)=mean(j)+eps
                plusval=bayes_mixed_glm_vb_elbo(y,x,z,ident,trim(fam),mean,sd,fe_p=fp,vcp_p=vp)
                mean(j)=mean(j)-2.0_dp*eps
                minusval=bayes_mixed_glm_vb_elbo(y,x,z,ident,trim(fam),mean,sd,fe_p=fp,vcp_p=vp)
                mean(j)=mean(j)+eps
                numerical_grad=(plusval-minusval)/(2.0_dp*eps)
                if (abs(numerical_grad-gm(j))>1.0e-5_dp) error stop 'VB mean gradient finite difference mismatch'
                sd(j)=sd(j)*exp(eps)
                plusval=bayes_mixed_glm_vb_elbo(y,x,z,ident,trim(fam),mean,sd,fe_p=fp,vcp_p=vp)
                sd(j)=sd(j)*exp(-2.0_dp*eps)
                minusval=bayes_mixed_glm_vb_elbo(y,x,z,ident,trim(fam),mean,sd,fe_p=fp,vcp_p=vp)
                sd(j)=sd(j)*exp(eps)
                numerical_grad=(plusval-minusval)/(2.0_dp*eps)
                if (abs(numerical_grad-gs(j))>1.0e-5_dp) error stop 'VB log-SD gradient finite difference mismatch'
            end do
        end if
        if (family==0) then
            fit=binomial_bayes_mixed_glm_vb_fit(y,x,z,ident,fe_p=fp,vcp_p=vp, &
                tol=1.0e-6_dp,max_iter=1300)
        else
            fit=poisson_bayes_mixed_glm_vb_fit(y,x,z,ident,fe_p=fp,vcp_p=vp, &
                tol=1.0e-6_dp,max_iter=1300)
        end if
        if (.not.allocated(fit%params)) error stop 'Fit returned no parameters'
        fiterr=max(maxval(abs(fit%params-ref_mean)),maxval(abs(fit%posterior_sd-ref_sd)))
        print '(a,i0,a,i0,a,l1,a,i0,a,es12.4,a,es12.4,a,es12.4)', &
            '  fit case ',icase,' status ',fit%status,' converged ',fit%converged, &
            ' iterations ',fit%iterations,' max error ',fiterr, &
            ' ELBO error ',abs(fit%elbo-final_elbo),' gradient ',fit%gradient_norm
        if (.not.all(ieee_is_finite(fit%params)) .or. .not.all(ieee_is_finite(fit%posterior_sd))) &
            error stop 'VB fit returned invalid parameters'
        if (fit%status/=0) error stop 'VB fit did not converge'
        if (fiterr>1.5e-3_dp) error stop 'VB fitted posterior mismatch'
        if (abs(fit%elbo-final_elbo)>2.0e-5_dp) error stop 'VB fit ELBO mismatch'
        pred=fit%predict(x,z,valid=valid)
        if (.not.valid .or. size(pred)/=n) error stop 'VB prediction failed'
        pred=fit%predict(x(:1,:),z(:1,:),include_random=.false.,marginal=.false.,valid=valid)
        if (.not.valid .or. size(pred)/=1) error stop 'Single-row VB prediction failed'
        if (icase==1) then
            bad=binomial_bayes_mixed_glm_vb_fit(y+0.2_dp,x,z,ident)
            if (bad%status==0) error stop 'Invalid Bernoulli data accepted'
            bad=binomial_bayes_mixed_glm_vb_fit(y,x,z,ident+1)
            if (bad%status==0) error stop 'Invalid variance-class labels accepted'
            bad=binomial_bayes_mixed_glm_vb_fit(y,x,z,ident,fe_p=-2.0_dp)
            if (bad%status==0) error stop 'Invalid prior scale accepted'
            bad=binomial_bayes_mixed_glm_vb_fit(y,x,z,ident,offset=y(:n-1))
            if (bad%status==0) error stop 'Invalid offset length accepted'
            bad=binomial_bayes_mixed_glm_vb_fit(y,x,z,ident,start_sd=-sd)
            if (bad%status==0) error stop 'Nonpositive starting SD accepted'
        end if
        if (family==0) then
            if (any(pred<=0.0_dp) .or. any(pred>=1.0_dp)) error stop 'Bad binomial probability'
        else
            if (any(pred<=0.0_dp)) error stop 'Bad Poisson predictive mean'
        end if
        largest=max(largest,err,graderr,fiterr,abs(fit%elbo-final_elbo))
        passed=passed+1
        deallocate(y,x,z,ident,mean,sd,ref_mean,ref_sd,gm,gs,ref_gm,ref_gs,pred)
    end do
    close(io)
    print '(a,i0,a,es12.4)', 'VB tests passed for ',passed,' cases; largest difference ',largest
end program test_bayes_mixed_glm_vb
