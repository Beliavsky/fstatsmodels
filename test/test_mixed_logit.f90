program test_mixed_logit
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels, only : mixed_logit_draws, mixed_logit_evaluate, mixed_logit_predict, mixed_logit_fit, &
        mixed_logit_nparams, mixed_logit_evaluation, mixed_logit_prediction, mixed_logit_results, &
        mixed_logit_success, mixed_logit_budget, mixed_logit_invalid
    implicit none
    type(mixed_logit_evaluation) :: ev, ev2
    type(mixed_logit_prediction) :: pr, pr2
    type(mixed_logit_results) :: fit
    real(dp), allocatable :: x(:,:,:), z(:,:), theta(:), score(:), gl(:), gs(:,:), post(:,:), &
        probs(:,:), logs(:,:), own(:,:,:), pp(:,:), target(:), w(:,:), z2(:,:), a(:,:), b(:,:), ones(:,:)
    integer, allocatable :: y(:), groups(:), idx(:), kind(:), ia(:,:), ifree(:), before(:), after(:)
    logical, allocatable :: av(:,:)
    integer :: u, ncase, nfit, c, n,j,k,nr,r,p,ng,idg, nchecks, m, np, i
    real(dp) :: ll, maxeval, maxfit, err, tol
    logical :: diag
    character(512) :: filename
    filename='test/fixtures/mixed_logit_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read')
    nchecks=0
    maxeval=0.0_dp
    maxfit=0.0_dp
    read(u,*) ncase
    do c=1,ncase
        call read_case()
        allocate(score(p),gl(ng),gs(p,ng),post(ng,r),probs(n,j),logs(n,j),own(n,j,k),pp(n,j),w(n,r))
        read(u,*) ll
        read(u,*) score
        read(u,*) gl
        read(u,*) gs
        read(u,*) post
        read(u,*) probs
        read(u,*) logs
        read(u,*) own
        read(u,*) pp
        ev=mixed_logit_evaluate(x,y,theta,idx,z,kind,groups,av,diag)
        call require(ev%status==mixed_logit_success,'evaluation')
        call check([ev%loglike],[ll],2.0e-10_dp,maxeval,'log likelihood')
        call check(ev%score,score,2.0e-10_dp,maxeval,'score')
        call check(ev%group_loglike,gl,2.0e-10_dp,maxeval,'group loglike')
        call check(reshape(ev%group_score,[p*ng]),reshape(gs,[p*ng]),2.0e-10_dp,maxeval,'group score')
        call check(reshape(ev%posterior,[ng*r]),reshape(post,[ng*r]),2.0e-10_dp,maxeval,'posterior')
        call require(all(abs(sum(ev%posterior,dim=2)-1.0_dp)<1.0e-13_dp),'posterior normalization')
        pr=mixed_logit_predict(x,theta,idx,z,kind,av,diag)
        call require(pr%status==mixed_logit_success,'prediction')
        call check(reshape(pr%probabilities,[n*j]),reshape(probs,[n*j]),2.0e-10_dp,maxeval,'probabilities')
        call check(pack(pr%log_probabilities,av),pack(logs,av),2.0e-10_dp,maxeval,'log probabilities')
        call require(all(.not.ieee_is_finite(pack(pr%log_probabilities,.not.av))),'unavailable log probability')
        call check(reshape(pr%own_effects,[n*j*k]),reshape(own,[n*j*k]),2.0e-10_dp,maxeval,'marginal effects')
        w=ev%posterior(ev%group_index,:)
        pr2=mixed_logit_predict(x,theta,idx,z,kind,av,diag,draw_weights=w,effects=.false.)
        call require(pr2%status==mixed_logit_success,'posterior prediction')
        call check(reshape(pr2%probabilities,[n*j]),reshape(pp,[n*j]),2.0e-10_dp,maxeval,'posterior predictions')
        call require(.not.allocated(pr2%own_effects),'optional effects')
        ev2=mixed_logit_evaluate(x,y,theta,idx,z(:,r:1:-1),kind,groups,av,diag,posterior=.false.)
        call require(ev2%status==mixed_logit_success.and..not.allocated(ev2%posterior),'streaming mode')
        call check(ev2%score,ev%score,2.0e-10_dp,maxeval,'draw permutation')
        ev2=mixed_logit_evaluate(x(n:1:-1,:,:),y(n:1:-1),theta,idx,z,kind,groups(n:1:-1),av(n:1:-1,:),diag)
        call require(ev2%status==mixed_logit_success,'observation permutation')
        call check(ev2%score,ev%score,2.0e-10_dp,maxeval,'permuted score')
        deallocate(score,gl,gs,post,probs,logs,own,pp,w)
        call clear_case()
    end do
    print '(a,i0,a,es13.6)', 'Evaluation cases: ',ncase,' max scaled error: ',maxeval
    read(u,*) nfit
    do c=1,nfit
        call read_case()
        allocate(ifree(p),target(p))
        read(u,*) ifree
        read(u,*) target
        read(u,*) ll
        fit=mixed_logit_fit(x,y,idx,theta,z,kind,groups,av,diag,free=ifree==1,maxiter=400,tol=2.0e-9_dp)
        print '(a,i0,a,i0,a,i0,a,es13.6)', 'Fit ',c,' status ',fit%status,' iterations ',fit%iterations, &
            ' score norm ',fit%score_norm
        call require(fit%status==mixed_logit_success.and.fit%converged,'fit convergence')
        call check(fit%params,target,5.0e-6_dp,maxfit,'fit parameters')
        call check([fit%loglike],[ll],2.0e-10_dp,maxfit,'fit log likelihood')
        call require(all(pack(fit%params,ifree==0)==pack(theta,ifree==0)),'fixed parameters')
        call require(all(fit%loglike_history(2:)>=fit%loglike_history(:fit%iterations)-1.0e-10_dp),'monotonic fit')
        call check([fit%aic],[2.0_dp*count(ifree==1)-2.0_dp*ll],2.0e-10_dp,maxfit,'AIC')
        call check([fit%bic],[log(real(ng,dp))*count(ifree==1)-2.0_dp*ll],2.0e-10_dp,maxfit,'BIC')
        pr=fit%predict(x,av)
        call require(pr%status==mixed_logit_success,'fitted prediction')
        deallocate(ifree,target)
        call clear_case()
    end do
    close(u)
    print '(a,i0,a,es13.6)', 'Fit cases: ',nfit,' max scaled error: ',maxfit
    ! Halton antithetic pairing, reproducibility and RNG isolation.
    call random_seed(size=m)
    allocate(before(m),after(m))
    call random_seed(get=before)
    a=mixed_logit_draws(3,128,seed=75)
    b=mixed_logit_draws(3,128,seed=75)
    call random_seed(get=after)
    call require(all(before==after),'global RNG isolation')
    call require(all(a==b).and.all(a(:,:64)==-a(:,65:)),'antithetic and reproducible')
    b=mixed_logit_draws(3,128,seed=76)
    call require(any(a/=b),'shifted Halton')
    a=mixed_logit_draws(2,4,seed=0,skip=0,antithetic=.false.)
    call check(reshape(a,[8]),[0.0_dp,-0.43072729929545756_dp,-0.6744897501960817_dp, &
        0.43072729929545744_dp,0.6744897501960817_dp,-1.2206403488473496_dp, &
        -1.1503493803760079_dp,-0.13971029888186212_dp],1.0e-13_dp,maxeval,'Halton normals')
    a=mixed_logit_draws(3,5)
    call require(size(a)==0,'invalid antithetic count')
    allocate(x(3,2,1),y(3),av(3,2),theta(2),idx(1),z(1,8),kind(1))
    x(:,1,1)=0.0_dp
    x(:,2,1)=1.0_dp
    y=[1,2,1]
    theta=[0.5_dp,log(0.6_dp)]
    idx=[1]
    kind=0
    av=.true.
    z=mixed_logit_draws(1,8)
    ev=mixed_logit_evaluate(x,y,theta,idx,z,kind,available=av)
    call require(ev%status==mixed_logit_success.and.size(ev%group_labels)==3,'independent observations')
    fit=mixed_logit_fit(x,y,idx,theta,z,maxiter=0)
    call require(fit%status==mixed_logit_budget.and.fit%iterations==0,'iteration budget')
    fit=mixed_logit_fit(x,y,idx,theta,ndraws=8,free=[.false.,.false.])
    call require(fit%status==mixed_logit_success.and.fit%iterations==0,'all fixed default draws')
    av(1,1)=.false.
    ev=mixed_logit_evaluate(x,y,theta,idx,z,available=av)
    call require(ev%status==mixed_logit_invalid,'invalid chosen alternative')
    pr=mixed_logit_predict(x,theta,[2],z)
    call require(pr%status==mixed_logit_invalid,'invalid random index')
    pr=mixed_logit_predict(x,theta,idx,z,distribution=[2])
    call require(pr%status==mixed_logit_invalid,'invalid distribution')
    pr=mixed_logit_predict(x,theta,idx,z,draw_weights=spread([0.0_dp,0.0_dp,0.0_dp],2,8))
    call require(pr%status==mixed_logit_invalid,'zero prediction weights')
    print '(a,i0)', 'PASS: scalar numerical comparisons: ',nchecks
contains
    subroutine require(ok,msg)
        logical, intent(in) :: ok
        character(*), intent(in) :: msg
        if (.not.ok) then
            print *, 'Failed case',c,': ',msg
            error stop 1
        end if
    end subroutine require
    subroutine check(a,b,tolerance,maximum,msg)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tolerance
        real(dp), intent(inout) :: maximum
        character(*), intent(in) :: msg
        real(dp) :: e
        call require(size(a)==size(b),'comparison shape')
        call require(all(ieee_is_finite(a)).and.all(ieee_is_finite(b)),'finite comparison')
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        maximum=max(maximum,e)
        nchecks=nchecks+size(a)
        if (e>tolerance) then
            print *, msg,' error ',e,' allowed ',tolerance
            print *, 'worst ',maxloc(abs(a-b)/max(1.0_dp,abs(b)))
            error stop 2
        end if
    end subroutine check
    subroutine read_case()
        read(u,*) n,j,k,nr,r,p,ng,idg
        diag=idg==1
        call require(p==mixed_logit_nparams(k,nr,diag),'parameter count')
        allocate(x(n,j,k),y(n),groups(n),ia(n,j),av(n,j),idx(nr),kind(nr),z(nr,r),theta(p))
        read(u,*) x
        read(u,*) y
        read(u,*) groups
        read(u,*) ia
        av=ia==1
        if (nr>0) then
            read(u,*) idx
            read(u,*) kind
            read(u,*) z
        end if
        read(u,*) theta
    end subroutine read_case
    subroutine clear_case()
        deallocate(x,y,groups,ia,av,idx,kind,z,theta)
    end subroutine clear_case
end program test_mixed_logit
