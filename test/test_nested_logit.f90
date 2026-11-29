program test_nested_logit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    use statsmodels, only : nested_logit_results, nested_logit_prediction, nested_logit_fit, &
        nested_logit_evaluate, nested_logit_predict, nested_logit_success, nested_logit_invalid, nested_logit_budget
    implicit none
    integer, parameter :: dp=real64
    integer :: unit,ncases,nfits,c,n,j,p,g,st,checks,i,k
    integer, allocatable :: nest(:),y(:),av_int(:,:),est(:),bound(:),infer(:)
    real(dp), allocatable :: x(:,:,:),beta(:),tau(:),lp(:,:),pr(:,:),jac(:,:,:),scores(:,:),score(:),sobs(:,:), &
        theta(:),cov(:,:)
    logical, allocatable :: av(:,:)
    real(dp) :: ll,lower,llref,err,fiterr,coverr,lldiff
    character(1024) :: path
    type(nested_logit_prediction) :: pred
    type(nested_logit_results) :: fit
    path='test/fixtures/nested_logit_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    checks=0
    err=0.0_dp
    fiterr=0.0_dp
    coverr=0.0_dp
    lldiff=0.0_dp
    read(unit,*) ncases
    do c=1,ncases
        read(unit,*) n,j,p,g
        allocate(nest(j),x(n,j,p),av_int(n,j),av(n,j),y(n),beta(p),tau(g),lp(n,j),pr(n,j),jac(n,j,j), &
            scores(n,p+g),score(p+g),sobs(n,p+g))
        read(unit,*) nest
        read(unit,*) x
        read(unit,*) av_int
        av=av_int/=0
        read(unit,*) y
        read(unit,*) beta
        read(unit,*) tau
        read(unit,*) lp
        read(unit,*) pr
        read(unit,*) jac
        read(unit,*) scores
        pred=nested_logit_predict(x,nest,beta,tau,av,marginal_effects=.true.)
        if (pred%status/=nested_logit_success) error stop 'Prediction status'
        call compare(reshape(pred%probabilities,[n*j]),reshape(pr,[n*j]),2.0e-12_dp,err,'probabilities')
        call compare(pack(pred%log_probabilities,av),pack(lp,av),2.0e-12_dp,err,'log probabilities')
        call compare(reshape(pred%utility_derivatives,[n*j*j]),reshape(jac,[n*j*j]),5.0e-12_dp,err,'utility derivatives')
        if (any(ieee_is_finite(pack(pred%log_probabilities,.not.av)))) error stop 'Unavailable log probability'
        if (any(pack(pred%probabilities,.not.av)/=0.0_dp)) error stop 'Unavailable probability'
        call compare(sum(pred%probabilities,dim=2),spread(1.0_dp,1,n),1.0e-13_dp,err,'probability normalization')
        call compare(reshape(sum(pred%utility_derivatives,dim=2),[n*j]),spread(0.0_dp,1,n*j), &
            1.0e-13_dp,err,'derivative normalization')
        call nested_logit_evaluate(x,y,nest,beta,tau,ll,score,st,av,sobs)
        if (st/=nested_logit_success) error stop 'Score status'
        call compare([ll],[sum([(lp(i,y(i)),i=1,n)])],2.0e-12_dp,err,'likelihood')
        call compare(score,sum(scores,dim=1),2.0e-11_dp,err,'score')
        call compare(reshape(sobs,[n*(p+g)]),reshape(scores,[n*(p+g)]),2.0e-11_dp,err,'observation scores')
        ! Invariance to an observation-specific common utility shift.
        x(:,:,1)=x(:,:,1)+1024.0_dp
        pred=nested_logit_predict(x,nest,beta,tau,av)
        call compare(reshape(pred%probabilities,[n*j]),reshape(pr,[n*j]),2.0e-10_dp,err,'utility shift')
        deallocate(nest,x,av_int,av,y,beta,tau,lp,pr,jac,scores,score,sobs)
    end do
    read(unit,*) nfits
    do c=1,nfits
        read(unit,*) n,j,p,g
        allocate(nest(j),x(n,j,p),av_int(n,j),av(n,j),y(n),tau(g),est(g),theta(p+g),pr(n,j), &
            bound(p+g),infer(p+g),cov(p+g,p+g))
        read(unit,*) nest
        read(unit,*) x
        read(unit,*) av_int
        av=av_int/=0
        read(unit,*) y
        read(unit,*) tau
        read(unit,*) est
        read(unit,*) lower
        read(unit,*) theta
        read(unit,*) llref
        read(unit,*) pr
        read(unit,*) bound
        read(unit,*) infer
        read(unit,*) cov
        fit=nested_logit_fit(x,y,nest,tau_start=tau,estimate_tau=est/=0,available=av,min_tau=lower, &
            maxiter=1200,tol=1.0e-9_dp)
        if (.not.fit%converged .or. fit%status/=nested_logit_success) then
            print *, 'Fit failure case',c,fit%status,fit%iterations,fit%projected_score_norm,trim(fit%message)
            if (allocated(fit%params)) print *,fit%params,fit%tau,theta
            error stop 'Fit failed'
        end if
        call compare([fit%params,fit%tau],theta,5.0e-5_dp,fiterr,'MLE parameters')
        call compare([fit%loglike],[llref],1.0e-9_dp,lldiff,'MLE log likelihood')
        call compare(reshape(fit%fitted%probabilities,[n*j]),reshape(pr,[n*j]),5.0e-5_dp,fiterr,'MLE probabilities')
        if (any(fit%at_bound .neqv. (bound/=0))) error stop 'Active-bound classification'
        if (.not.fit%covariance_valid) error stop 'Covariance not valid'
        if (any(fit%covariance_mask .neqv. (infer/=0))) error stop 'Inference mask'
        do k=1,p+g
            if (infer(k)==0) then
                if (.not.ieee_is_nan(fit%bse(k))) error stop 'Unidentified/boundary standard error'
                cycle
            end if
            call compare(pack(fit%covariance(:,k),infer/=0),pack(cov(:,k),infer/=0),1.0e-5_dp,coverr,'covariance')
        end do
        if (any(fit%loglike_history(2:)<fit%loglike_history(:fit%iterations)-1.0e-10_dp)) error stop 'Likelihood descent'
        if (fit%nparams/=p+count(est/=0)) error stop 'Parameter count'
        pred=fit%predict(x,av)
        call compare(reshape(pred%probabilities,[n*j]),reshape(fit%fitted%probabilities,[n*j]), &
            1.0e-14_dp,err,'fitted prediction')
        deallocate(nest,x,av_int,av,y,tau,est,theta,pr,bound,infer,cov)
    end do
    close(unit)
    call edge_cases()
    print '(a,i0,a,i0,a,i0)', 'PASS: ',ncases,' evaluation cases, ',nfits,' fitted cases, ',checks
    print '(a,es14.6)', 'Maximum scaled evaluation discrepancy: ',err
    print '(a,es14.6)', 'Maximum scaled MLE discrepancy: ',fiterr
    print '(a,es14.6)', 'Maximum scaled likelihood discrepancy: ',lldiff
    print '(a,es14.6)', 'Maximum scaled covariance discrepancy: ',coverr
contains
    subroutine compare(a,b,tol,maximum,what)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tol
        real(dp), intent(inout) :: maximum
        character(*), intent(in) :: what
        real(dp) :: e
        integer :: q
        if (size(a)/=size(b)) error stop 'Size mismatch'
        if (size(a)==0) return
        if (.not.all(ieee_is_finite(a))) error stop 'Unexpected nonfinite result'
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        maximum=max(maximum,e)
        checks=checks+size(a)
        if (e>tol) then
            q=maxloc(abs(a-b)/max(1.0_dp,abs(b)),dim=1)
            print *, 'Case',c,what,e,a(q),b(q)
            error stop 'Reference mismatch'
        end if
    end subroutine compare
    subroutine edge_cases()
        real(dp) :: z(4,3,1),score1(3),ll1
        integer :: ys(4),ns(3),s
        logical :: mask(4,3)
        type(nested_logit_prediction) :: pp
        type(nested_logit_results) :: ff
        z(:,:,1)=reshape([0.0_dp,1.0_dp,2.0_dp,3.0_dp,1.0_dp,0.0_dp,0.0_dp,3.0_dp, &
            -1.0_dp,0.0_dp,1.0_dp,3.0_dp],[4,3])
        ns=[1,1,2]
        ys=[2,1,3,1]
        mask=.true.
        mask(1,:)=[.false.,.true.,.false.]
        pp=nested_logit_predict(z,ns,[0.2_dp],[0.4_dp,1.0_dp],mask,.true.)
        if (pp%status/=0 .or. pp%probabilities(1,2)/=1.0_dp) error stop 'Single available alternative'
        if (any(pp%utility_derivatives(1,:,:)/=0.0_dp)) error stop 'Single available derivative'
        call nested_logit_evaluate(z,ys,ns,[0.2_dp],[0.4_dp,1.0_dp],ll1,score1,s,mask)
        if (s/=0) error stop 'Valid availability'
        mask(1,2)=.false.
        pp=nested_logit_predict(z,ns,[0.2_dp],[0.4_dp,1.0_dp],mask)
        if (pp%status/=nested_logit_invalid) error stop 'Empty choice set'
        mask(1,1)=.true.
        call nested_logit_evaluate(z,ys,ns,[0.2_dp],[0.4_dp,1.0_dp],ll1,score1,s,mask)
        if (s/=nested_logit_invalid) error stop 'Unavailable observed choice'
        ff=nested_logit_fit(z,ys,ns,estimate_tau=[.true.,.true.])
        if (ff%status/=nested_logit_invalid) error stop 'Singleton nest scale must be fixed'
        pp=nested_logit_predict(z,ns,[0.2_dp],[0.0_dp,1.0_dp])
        if (pp%status/=nested_logit_invalid) error stop 'Invalid inclusive value'
        pp=nested_logit_predict(z,[1,1,3],[0.2_dp],[0.4_dp,0.7_dp,1.0_dp])
        if (pp%status/=nested_logit_invalid) error stop 'Noncontiguous nest labels'
        ff=nested_logit_fit(z,ys,ns,estimate_tau=[.false.,.false.],maxiter=1,tol=1.0e-16_dp)
        if (ff%status/=nested_logit_budget) error stop 'Budget status'
        z=1.0_dp
        ff=nested_logit_fit(z,ys,ns,estimate_tau=[.false.,.false.])
        if (ff%covariance_valid) error stop 'Common intercept nonidentification'
    end subroutine edge_cases
end program test_nested_logit
