program test_latent_class_logit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : latent_class_logit_fit, latent_class_logit_evaluate, latent_class_logit_predict, &
        latent_class_logit_select, latent_logit_results, latent_logit_evaluation, latent_logit_prediction, &
        latent_logit_selection, latent_logit_success, latent_logit_invalid, latent_logit_budget
    implicit none
    integer, parameter :: dp=real64
    type(latent_logit_evaluation) :: ev
    type(latent_logit_prediction) :: pred
    type(latent_logit_results) :: fit,fit2
    type(latent_logit_selection) :: sel
    integer :: unit,ncase,nfit,c,n,j,p,k,g,it,checks,l,i
    integer, allocatable :: y(:),groups(:),ids(:),idx(:),iav(:,:),state(:),state2(:)
    logical, allocatable :: av(:,:)
    real(dp), allocatable :: x(:,:,:),b(:,:),w(:),post(:,:),gl(:),pr(:,:),lp(:,:),cp(:,:,:),clp(:,:,:), &
        b1(:,:),w1(:),lh(:),oh(:)
    real(dp) :: ll,reg,evalerr,fiterr,conv_err,oneerr
    character(1024) :: path
    path='test/fixtures/latent_class_logit_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=unit,file=trim(path),status='old',action='read')
    checks=0
    evalerr=0.0_dp
    fiterr=0.0_dp
    conv_err=0.0_dp
    oneerr=0.0_dp
    read(unit,*) ncase
    do c=1,ncase
        read(unit,*) n,j,p,k,g
        allocate(x(n,j,p),y(n),groups(n),ids(g),idx(n),iav(n,j),av(n,j),b(p,k),w(k),post(g,k),gl(g), &
            pr(n,j),lp(n,j),cp(n,j,k),clp(n,j,k))
        read(unit,*) x
        read(unit,*) y
        read(unit,*) groups
        read(unit,*) iav
        av=iav/=0
        read(unit,*) b
        read(unit,*) w
        read(unit,*) ids
        read(unit,*) idx
        read(unit,*) ll
        read(unit,*) post
        read(unit,*) gl
        read(unit,*) cp
        read(unit,*) pr
        read(unit,*) clp
        read(unit,*) lp
        ev=latent_class_logit_evaluate(x,y,b,w,groups,av)
        if (ev%status/=latent_logit_success) error stop 'Evaluation failed'
        if (any(ev%group_labels/=ids).or.any(ev%group_index/=idx)) error stop 'Group mapping'
        call compare([ev%loglike],[ll],5.0e-12_dp,evalerr,'likelihood')
        call compare(reshape(ev%posterior,[g*k]),reshape(post,[g*k]),2.0e-11_dp,evalerr,'posterior')
        call compare(ev%group_loglike,gl,5.0e-12_dp,evalerr,'group likelihood')
        call compare(reshape(ev%fitted%probabilities,[n*j]),reshape(pr,[n*j]),2.0e-11_dp,evalerr,'mixture probabilities')
        call compare(pack(ev%fitted%log_probabilities,av),pack(lp,av),5.0e-12_dp,evalerr,'mixture log probabilities')
        if (any(ieee_is_finite(pack(ev%fitted%log_probabilities,.not.av)))) error stop 'Unavailable log probabilities'
        call compare(reshape(ev%fitted%class_probabilities,[n*j*k]),reshape(cp,[n*j*k]),2.0e-11_dp,evalerr,'class probs')
        call compare(pack(ev%fitted%class_log_probabilities,spread(av,3,k)),pack(clp,spread(av,3,k)), &
            5.0e-12_dp,evalerr,'class log probabilities')
        call compare(sum(ev%posterior,dim=2),spread(1.0_dp,1,g),1.0e-13_dp,evalerr,'posterior normalization')
        call compare(sum(ev%fitted%probabilities,dim=2),spread(1.0_dp,1,n),1.0e-13_dp,evalerr,'mixture normalization')
        ! Reversal of class labels and common utility shift.
        pred=latent_class_logit_predict(x,b(:,k:1:-1),w(k:1:-1),av)
        call compare(reshape(pred%probabilities,[n*j]),reshape(pr,[n*j]),2.0e-11_dp,evalerr,'class permutation')
        x(:,:,1)=x(:,:,1)+256.0_dp
        pred=latent_class_logit_predict(x,b,w,av)
        call compare(reshape(pred%probabilities,[n*j]),reshape(pr,[n*j]),3.0e-10_dp,evalerr,'utility shift')
        deallocate(x,y,groups,ids,idx,iav,av,b,w,post,gl,pr,lp,cp,clp)
    end do
    read(unit,*) nfit
    do c=1,nfit
        read(unit,*) n,j,p,k,g,it
        allocate(x(n,j,p),y(n),groups(n),iav(n,j),av(n,j),b(p,k),w(k),b1(p,k),w1(k), &
            lh(it+1),oh(it+1),post(g,k),gl(g),pr(n,j))
        read(unit,*) x
        read(unit,*) y
        read(unit,*) groups
        read(unit,*) iav
        av=iav/=0
        read(unit,*) b
        read(unit,*) w
        read(unit,*) reg
        read(unit,*) b1
        read(unit,*) w1
        read(unit,*) lh
        read(unit,*) oh
        read(unit,*) post
        read(unit,*) gl
        read(unit,*) pr
        fit=latent_class_logit_fit(x,y,k,groups,av,b,w,maxiter=it,tol=1.0e-15_dp,mstep_tol=1.0e-11_dp,ridge=reg)
        if (fit%status/=latent_logit_budget.and.fit%status/=latent_logit_success) then
            print *, 'EM failure case',c,fit%status,fit%start_status,fit%start_loglike
            error stop 'Fit failed'
        end if
        if (fit%iterations/=it) error stop 'Wrong EM iteration count'
        if (fit%ngroups/=g.or.fit%nparams/=k*p+k-1) error stop 'Group or parameter count'
        call compare(reshape(fit%params,[p*k]),reshape(b1,[p*k]),3.0e-7_dp,fiterr,'EM parameters')
        call compare(fit%class_weights,w1,3.0e-7_dp,fiterr,'EM weights')
        call compare(fit%loglike_history,lh,1.0e-9_dp,fiterr,'EM likelihood history')
        call compare(fit%objective_history,oh,1.0e-9_dp,fiterr,'EM objective history')
        call compare(reshape(fit%posterior,[g*k]),reshape(post,[g*k]),3.0e-7_dp,fiterr,'EM posterior')
        call compare(fit%group_loglike,gl,3.0e-7_dp,fiterr,'EM group likelihood')
        call compare(reshape(fit%fitted%probabilities,[n*j]),reshape(pr,[n*j]),3.0e-7_dp,fiterr,'EM predictions')
        if (any(fit%objective_history(2:)<fit%objective_history(:it)-1.0e-10_dp)) error stop 'EM objective descent'
        if (reg==0.0_dp) then
            call compare([fit%aic,fit%bic],[-2.0_dp*lh(it+1)+2.0_dp*fit%nparams, &
                -2.0_dp*lh(it+1)+log(real(g,dp))*fit%nparams],1.0e-9_dp,fiterr,'information criteria')
        else
            if (.not.ieee_is_nan(fit%aic).or..not.ieee_is_nan(fit%bic)) error stop 'Penalized IC must be unavailable'
        end if
        ev=fit%evaluate(x,y,groups,av)
        call compare([ev%loglike],[fit%loglike],1.0e-12_dp,fiterr,'fit reevaluation')
        if (any(fit%labels/=maxloc(fit%posterior,dim=2))) error stop 'Classification'
        deallocate(x,y,groups,iav,av,b,w,b1,w1,lh,oh,post,gl,pr)
    end do
    read(unit,*) n,j,p,k,g
    allocate(x(n,j,p),y(n),groups(n),iav(n,j),av(n,j),b(p,k),w(k),b1(p,k),w1(k))
    read(unit,*) x
    read(unit,*) y
    read(unit,*) groups
    read(unit,*) iav
    av=iav/=0
    read(unit,*) b
    read(unit,*) w
    read(unit,*) b1
    read(unit,*) w1
    read(unit,*) ll
    close(unit)
    fit=latent_class_logit_fit(x,y,k,groups,av,b,w,maxiter=300,tol=1.0e-13_dp,mstep_tol=1.0e-11_dp)
    if (.not.fit%converged) then
        print *,fit%status,fit%iterations,fit%incomplete_msteps,fit%loglike
        error stop 'Converged fit failed'
    end if
    call compare(reshape(fit%params,[p*k]),reshape(b1,[p*k]),2.0e-6_dp,conv_err,'converged params')
    call compare(fit%class_weights,w1,2.0e-6_dp,conv_err,'converged weights')
    call compare([fit%loglike],[ll],1.0e-10_dp,conv_err,'converged likelihood')
    ! Independent one-class Bernoulli MLE, shared panel groups do not change it.
    fit2=latent_class_logit_fit(x,y,1,groups,av,n_init=1,maxiter=20,tol=1.0e-12_dp)
    if (.not.fit2%converged) then
        print *, 'one class failure',fit2%status,fit2%iterations,fit2%incomplete_msteps,fit2%loglike
        if (allocated(fit2%params)) print *,fit2%params,log(real(count(y==2),dp)/real(count(y==1),dp))
        error stop 'One class fit'
    end if
    call compare([fit2%params(1,1)],[log(real(count(y==2),dp)/real(count(y==1),dp))],1.0e-7_dp,oneerr,'one class MLE')
    call random_seed(size=l)
    allocate(state(l),state2(l))
    call random_seed(get=state)
    sel=latent_class_logit_select(x,y,[1,2],groups=groups,available=av,n_init=3,seed=42,maxiter=250,tol=1.0e-10_dp)
    if (sel%status/=latent_logit_success.or.sel%selected/=2) error stop 'BIC model selection'
    if (sel%best%best_start<1.or.sel%best%successful_starts<1) error stop 'Multistart diagnostics'
    call random_seed(get=state2)
    if (any(state/=state2)) error stop 'Global RNG changed'
    fit2=latent_class_logit_fit(x,y,2,groups,av,n_init=3,seed=42,maxiter=250,tol=1.0e-10_dp)
    call compare(reshape(fit2%params,[2]),reshape(sel%best%params,[2]),1.0e-14_dp,oneerr,'seed repeatability')
    call compare([fit2%loglike],[ll],1.0e-8_dp,oneerr,'multistart likelihood')
    sel=latent_class_logit_select(x,y,[1,2],criterion='aic',groups=groups,available=av,n_init=2,seed=42, &
        maxiter=250,tol=1.0e-9_dp)
    if (sel%status/=latent_logit_success.or.sel%selected/=2) error stop 'AIC model selection'
    ! Permuted group observations have identical total likelihood and membership by ID.
    ev=fit%evaluate(x(n:1:-1,:,:),y(n:1:-1),groups(n:1:-1),av(n:1:-1,:))
    call compare([ev%loglike],[fit%loglike],1.0e-12_dp,oneerr,'permuted group likelihood')
    do i=1,g
        l=findloc(fit%group_labels,ev%group_labels(i),dim=1)
        call compare(ev%posterior(i,:),fit%posterior(l,:),1.0e-12_dp,oneerr,'permuted membership')
    end do
    call edge_cases()
    print '(a,i0,a,i0,a,i0)', 'PASS: ',ncase,' evaluation cases; ',nfit,' fixed-step fits; ',checks
    print '(a,es14.6)', 'Maximum scaled evaluation error: ',evalerr
    print '(a,es14.6)', 'Maximum scaled fixed-step EM error: ',fiterr
    print '(a,es14.6)', 'Maximum scaled converged-fit error: ',conv_err
    print '(a,es14.6)', 'Maximum scaled other checks error: ',oneerr
contains
    subroutine compare(a,b,tol,err,name)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tol
        real(dp), intent(inout) :: err
        character(*), intent(in) :: name
        real(dp) :: e
        if (size(a)/=size(b)) error stop 'Comparison size mismatch'
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) error stop 'Nonfinite comparison'
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        err=max(err,e)
        checks=checks+size(a)
        if (e>tol) then
            print *,trim(name),c,e,tol
            error stop 'Numerical mismatch'
        end if
    end subroutine compare

    subroutine edge_cases()
        real(dp) :: xx(3,2,1),bb(1,2),ww(2)
        integer :: yy(3),gg(3)
        logical :: mask(3,2)
        type(latent_logit_evaluation) :: e
        type(latent_logit_results) :: f
        xx(:,1,1)=0.0_dp
        xx(:,2,1)=1.0_dp
        bb(1,:)=[-1000.0_dp,1000.0_dp]
        ww=[1.0_dp,1.0e-300_dp]
        yy=2
        gg=[-huge(1),-huge(1),huge(1)]
        e=latent_class_logit_evaluate(xx,yy,bb,ww,gg)
        if (e%status/=latent_logit_success) error stop 'Rare class evaluation'
        call compare(e%group_loglike,spread(log(1.0e-300_dp),1,2),1.0e-13_dp,oneerr,'rare panel likelihood')
        call compare(e%posterior(:,2),spread(1.0_dp,1,2),1.0e-13_dp,oneerr,'rare posterior')
        e=latent_class_logit_evaluate(xx,yy,bb,[0.0_dp,1.0_dp],gg)
        if (e%status/=latent_logit_success) error stop 'Zero class weight evaluation'
        call compare(e%posterior(:,2),spread(1.0_dp,1,2),1.0e-13_dp,oneerr,'zero class posterior')
        call compare(e%group_loglike,[0.0_dp,0.0_dp],1.0e-13_dp,oneerr,'zero class likelihood')
        f=latent_class_logit_fit(xx,yy,2,gg,params_init=bb,weights_init=[0.0_dp,1.0_dp])
        if (f%status/=latent_logit_invalid) error stop 'Zero initial weight accepted'
        e=latent_class_logit_evaluate(xx,yy,bb,ww)
        if (size(e%group_labels)/=3) error stop 'Independent default groups'
        mask=.true.
        mask(1,2)=.false.
        e=latent_class_logit_evaluate(xx,yy,bb,ww,gg,mask)
        if (e%status/=latent_logit_invalid) error stop 'Unavailable chosen alt accepted'
        mask(1,:)=.false.
        e=latent_class_logit_evaluate(xx,yy,bb,ww,gg,mask)
        if (e%status/=latent_logit_invalid) error stop 'Empty choice set accepted'
        e=latent_class_logit_evaluate(xx,yy,bb,[-1.0_dp,2.0_dp],gg)
        if (e%status/=latent_logit_invalid) error stop 'Negative weights accepted'
        f=latent_class_logit_fit(xx,yy,3,gg)
        if (f%status/=latent_logit_invalid) error stop 'Too many classes accepted'
        f=latent_class_logit_fit(xx,yy,2,gg,params_init=bb)
        if (f%status/=latent_logit_invalid) error stop 'Partial initialization accepted'
        f=latent_class_logit_fit(xx,yy,2,gg,params_init=bb,weights_init=ww,maxiter=0)
        if (f%status/=latent_logit_budget.or.f%iterations/=0) error stop 'Zero EM steps'
        xx(1,1,1)=ieee_value(0.0_dp,ieee_quiet_nan)
        e=latent_class_logit_evaluate(xx,yy,bb,ww,gg)
        if (e%status/=latent_logit_invalid) error stop 'NaN design accepted'
    end subroutine edge_cases
end program test_latent_class_logit
