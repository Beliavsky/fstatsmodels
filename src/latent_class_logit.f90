! SPDX-License-Identifier: MIT
! Finite-mixture alternative-specific logit with shared panel latent classes.
! Independent implementation extending the existing discrete-choice models.
module statsmodels_latent_class_logit
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_negative_inf, ieee_quiet_nan
    use scifort_linalg, only : cholesky_lower, solve_lower
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter, public :: latent_logit_success=0, latent_logit_budget=1, latent_logit_invalid=2, &
        latent_logit_numerical=3
    public :: latent_class_logit_fit, latent_class_logit_evaluate, latent_class_logit_predict, latent_class_logit_select
    public :: latent_logit_results, latent_logit_prediction, latent_logit_evaluation, latent_logit_selection

    type :: latent_logit_prediction
        integer :: status=latent_logit_invalid
        real(dp), allocatable :: probabilities(:,:), log_probabilities(:,:)
        real(dp), allocatable :: class_probabilities(:,:,:), class_log_probabilities(:,:,:)
    end type latent_logit_prediction

    type :: latent_logit_evaluation
        integer :: status=latent_logit_invalid
        real(dp) :: loglike=0.0_dp
        integer, allocatable :: group_labels(:), group_index(:)
        real(dp), allocatable :: posterior(:,:), group_loglike(:)
        type(latent_logit_prediction) :: fitted
    end type latent_logit_evaluation

    type :: latent_logit_results
        integer :: status=latent_logit_invalid, nobs=0, ngroups=0, nclasses=0, nparams=0
        integer :: iterations=0, best_start=0, successful_starts=0, incomplete_msteps=0
        logical :: converged=.false.
        real(dp) :: loglike=0.0_dp, objective=0.0_dp, aic=0.0_dp, bic=0.0_dp, ridge=0.0_dp
        real(dp), allocatable :: params(:,:), class_weights(:), posterior(:,:), group_loglike(:)
        real(dp), allocatable :: loglike_history(:), objective_history(:), start_loglike(:), start_objective(:)
        integer, allocatable :: group_labels(:), group_index(:), start_status(:), labels(:)
        type(latent_logit_prediction) :: fitted
    contains
        procedure :: predict => fitted_predict
        procedure :: evaluate => fitted_evaluate
    end type latent_logit_results

    type :: latent_logit_selection
        integer :: status=latent_logit_invalid, selected=0
        integer, allocatable :: counts(:), fit_status(:)
        real(dp), allocatable :: aic(:), bic(:), loglike(:)
        type(latent_logit_results) :: best
    end type latent_logit_selection
contains
    ! First-occurrence group order, including arbitrary signed integer IDs.
    subroutine group_map(n,groups,ids,index,ok)
        integer, intent(in) :: n
        integer, intent(in), optional :: groups(:)
        integer, allocatable, intent(out) :: ids(:)
        integer, allocatable, intent(out) :: index(:)
        logical, intent(out) :: ok
        integer, allocatable :: table(:), keys(:)
        integer :: i,g,h,m,label
        ok=.false.
        if (n<1) return
        allocate(index(n))
        if (.not.present(groups)) then
            index=[(i,i=1,n)]
            ids=index
            ok=.true.
            return
        end if
        if (size(groups)/=n .or. n>(huge(n)-1)/2) return
        m=2*n+1
        allocate(table(m),keys(n))
        table=0
        g=0
        do i=1,n
            label=groups(i)
            h=int(modulo(int(label,int64)*104729_int64,int(m,int64)))+1
            do
                if (table(h)==0) then
                    g=g+1
                    keys(g)=label
                    table(h)=g
                    exit
                end if
                if (keys(table(h))==label) exit
                h=mod(h,m)+1
            end do
            index(i)=table(h)
        end do
        ids=keys(:g)
        ok=.true.
    end subroutine group_map

    subroutine prepare(x,available,d,av,ok)
        real(dp), intent(in) :: x(:,:,:)
        logical, intent(in), optional :: available(:,:)
        real(dp), allocatable, intent(out) :: d(:,:,:)
        logical, allocatable, intent(out) :: av(:,:)
        logical, intent(out) :: ok
        integer :: n,j,i,k,ref
        n=size(x,1)
        j=size(x,2)
        ok=.false.
        if (n<1 .or. j<2 .or. size(x,3)<1) return
        if (.not.all(ieee_is_finite(x))) return
        allocate(av(n,j))
        av=.true.
        if (present(available)) then
            if (any(shape(available)/=[n,j])) return
            av=available
        end if
        if (any(count(av,dim=2)==0)) return
        allocate(d(n,j,size(x,3)))
        d=0.0_dp
        ! Differencing before multiplication removes common utility offsets.
        do i=1,n
            ref=findloc(av(i,:),.true.,dim=1)
            do k=1,j
                if (av(i,k)) d(i,k,:)=x(i,k,:)-x(i,ref,:)
            end do
        end do
        ok=all(ieee_is_finite(d))
    end subroutine prepare

    logical function valid_choices(y,av) result(ok)
        integer, intent(in) :: y(:)
        logical, intent(in) :: av(:,:)
        integer :: i
        ok=.false.
        if (size(y)/=size(av,1)) return
        if (any(y<1) .or. any(y>size(av,2))) return
        do i=1,size(y)
            if (.not.av(i,y(i))) return
        end do
        ok=.true.
    end function valid_choices

    subroutine normalize_weights(weights,w,ok)
        real(dp), intent(in) :: weights(:)
        real(dp), allocatable, intent(out) :: w(:)
        logical, intent(out) :: ok
        ok=.false.
        if (size(weights)<1) return
        if (.not.all(ieee_is_finite(weights)) .or. any(weights<0.0_dp).or.maxval(weights)<=0.0_dp) return
        w=weights/maxval(weights)
        w=w/sum(w)
        ok=all(ieee_is_finite(w)).and.any(w>0.0_dp)
    end subroutine normalize_weights

    subroutine row_logprob(d,av,b,lp,ok)
        real(dp), intent(in) :: d(:,:)
        logical, intent(in) :: av(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: lp(:)
        logical, intent(out) :: ok
        real(dp) :: v(size(av)),top,z
        integer :: j
        lp=ieee_value(0.0_dp,ieee_negative_inf)
        v=lp
        ok=.false.
        do j=1,size(av)
            if (.not.av(j)) cycle
            v(j)=dot_product(d(j,:),b)
            if (.not.ieee_is_finite(v(j))) return
        end do
        top=maxval(v,mask=av)
        z=0.0_dp
        do j=1,size(av)
            if (.not.av(j)) cycle
            lp(j)=v(j)-top
            if (.not.ieee_is_finite(lp(j))) return
            z=z+exp(lp(j))
        end do
        where(av) lp=lp-log(z)
        ok=.true.
    end subroutine row_logprob

    function latent_class_logit_predict(x,params,class_weights,available) result(out)
        real(dp), intent(in) :: x(:,:,:)
        real(dp), intent(in) :: params(:,:)
        real(dp), intent(in) :: class_weights(:)
        logical, intent(in), optional :: available(:,:)
        type(latent_logit_prediction) :: out
        real(dp), allocatable :: d(:,:,:),w(:)
        logical, allocatable :: av(:,:)
        logical :: ok
        call prepare(x,available,d,av,ok)
        if (.not.ok) return
        if (any(shape(params)/=[size(x,3),size(class_weights)])) return
        if (.not.all(ieee_is_finite(params))) return
        call normalize_weights(class_weights,w,ok)
        if (.not.ok) return
        call predict_core(d,av,params,w,out)
    end function latent_class_logit_predict

    subroutine predict_core(d,av,b,w,out)
        real(dp), intent(in) :: d(:,:,:)
        logical, intent(in) :: av(:,:)
        real(dp), intent(in) :: b(:,:)
        real(dp), intent(in) :: w(:)
        type(latent_logit_prediction), intent(out) :: out
        real(dp) :: a(size(w)),top,lw(size(w))
        integer :: n,j,k,i,c,l
        logical :: ok
        n=size(d,1)
        j=size(d,2)
        k=size(w)
        allocate(out%class_log_probabilities(n,j,k),out%log_probabilities(n,j))
        lw=ieee_value(0.0_dp,ieee_negative_inf)
        do c=1,k
            if (w(c)>0.0_dp) lw(c)=log(w(c))
        end do
        do c=1,k
            do i=1,n
                call row_logprob(d(i,:,:),av(i,:),b(:,c),out%class_log_probabilities(i,:,c),ok)
                if (.not.ok) then
                    out%status=latent_logit_numerical
                    return
                end if
            end do
        end do
        out%log_probabilities=ieee_value(0.0_dp,ieee_negative_inf)
        do l=1,j
            do i=1,n
                if (.not.av(i,l)) cycle
                a=lw+out%class_log_probabilities(i,l,:)
                top=maxval(a)
                out%log_probabilities(i,l)=top+log(sum(exp(a-top)))
            end do
        end do
        out%class_probabilities=exp(out%class_log_probabilities)
        out%probabilities=exp(out%log_probabilities)
        out%status=latent_logit_success
    end subroutine predict_core

    subroutine expectation(d,y,av,index,b,w,post,group_ll,ll,ok)
        real(dp), intent(in) :: d(:,:,:)
        integer, intent(in) :: y(:)
        logical, intent(in) :: av(:,:)
        integer, intent(in) :: index(:)
        real(dp), intent(in) :: b(:,:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(out) :: post(:,:)
        real(dp), intent(out) :: group_ll(:)
        real(dp), intent(out) :: ll
        logical, intent(out) :: ok
        real(dp) :: lp(size(av,2)),top,z
        integer :: i,c,g
        post=ieee_value(0.0_dp,ieee_negative_inf)
        ll=0.0_dp
        do c=1,size(w)
            if (w(c)==0.0_dp) cycle
            post(:,c)=log(w(c))
            do i=1,size(y)
                call row_logprob(d(i,:,:),av(i,:),b(:,c),lp,ok)
                if (.not.ok) return
                g=index(i)
                post(g,c)=post(g,c)+lp(y(i))
            end do
            if (.not.all(ieee_is_finite(post(:,c)))) then
                ok=.false.
                return
            end if
        end do
        ok=.false.
        do g=1,size(post,1)
            top=maxval(post(g,:))
            post(g,:)=exp(post(g,:)-top)
            z=sum(post(g,:))
            group_ll(g)=top+log(z)
            post(g,:)=post(g,:)/z
        end do
        ll=sum(group_ll)
        ok=ieee_is_finite(ll)
    end subroutine expectation

    function latent_class_logit_evaluate(x,y,params,class_weights,groups,available) result(out)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: params(:,:)
        real(dp), intent(in) :: class_weights(:)
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: available(:,:)
        type(latent_logit_evaluation) :: out
        real(dp), allocatable :: d(:,:,:),w(:)
        logical, allocatable :: av(:,:)
        logical :: ok
        integer :: g
        call prepare(x,available,d,av,ok)
        if (.not.ok) return
        if (.not.valid_choices(y,av)) return
        if (any(shape(params)/=[size(x,3),size(class_weights)])) return
        if (.not.all(ieee_is_finite(params))) return
        call normalize_weights(class_weights,w,ok)
        if (.not.ok) return
        call group_map(size(y),groups,out%group_labels,out%group_index,ok)
        if (.not.ok) return
        g=size(out%group_labels)
        allocate(out%posterior(g,size(w)),out%group_loglike(g))
        call expectation(d,y,av,out%group_index,params,w,out%posterior,out%group_loglike,out%loglike,ok)
        if (.not.ok) then
            out%status=latent_logit_numerical
            return
        end if
        call predict_core(d,av,params,w,out%fitted)
        out%status=out%fitted%status
    end function latent_class_logit_evaluate

    ! Weighted conditional logit objective, score, and Fisher/observed information.
    subroutine weighted_eval(d,y,av,r,b,ridge,ll,score,info,derivatives,ok)
        real(dp), intent(in) :: d(:,:,:)
        integer, intent(in) :: y(:)
        logical, intent(in) :: av(:,:)
        real(dp), intent(in) :: r(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: ridge
        real(dp), intent(out) :: ll
        real(dp), intent(out) :: score(:)
        real(dp), intent(out) :: info(:,:)
        logical, intent(in) :: derivatives
        logical, intent(out) :: ok
        real(dp) :: lp(size(av,2)),p(size(av,2)),mu(size(b)),z(size(b)),w,comp,term,total
        integer :: i,j,k
        ll=0.0_dp
        comp=0.0_dp
        score=0.0_dp
        info=0.0_dp
        do i=1,size(y)
            if (r(i)==0.0_dp) cycle
            call row_logprob(d(i,:,:),av(i,:),b,lp,ok)
            if (.not.ok) return
            term=r(i)*lp(y(i))-comp
            total=ll+term
            comp=(total-ll)-term
            ll=total
            if (.not.derivatives) cycle
            p=exp(lp)
            mu=matmul(transpose(d(i,:,:)),p)
            score=score+r(i)*(d(i,y(i),:)-mu)
            do j=1,size(av,2)
                if (p(j)==0.0_dp) cycle
                z=d(i,j,:)-mu
                w=r(i)*p(j)
                do k=1,size(b)
                    info(:,k)=info(:,k)+(w*z(k))*z
                end do
            end do
        end do
        if (ridge>0.0_dp) ll=ll-0.5_dp*ridge*dot_product(b,b)
        if (derivatives) then
            score=score-ridge*b
            do k=1,size(b)
                info(k,k)=info(k,k)+ridge
            end do
        end if
        ok=ieee_is_finite(ll).and.all(ieee_is_finite(score)).and.all(ieee_is_finite(info))
    end subroutine weighted_eval

    ! Damped Newton M step. A diagonal-scaled gradient fallback handles a
    ! singular information matrix without treating it as an invertible one.
    subroutine weighted_fit(d,y,av,r,b,ridge,limit,tol,status)
        real(dp), intent(in) :: d(:,:,:)
        integer, intent(in) :: y(:)
        logical, intent(in) :: av(:,:)
        real(dp), intent(in) :: r(:)
        real(dp), intent(inout) :: b(:)
        real(dp), intent(in) :: ridge
        integer, intent(in) :: limit
        real(dp), intent(in) :: tol
        integer, intent(out) :: status
        real(dp) :: score(size(b)),info(size(b),size(b)),l(size(b),size(b)),step(size(b)),trial(size(b))
        real(dp) :: dummy(size(b)),dummyinfo(size(b),size(b)),s(size(b)),z(size(b)),rhs(size(b))
        real(dp) :: ll,newll,a,slope,sw,peak,roundoff
        integer :: it,j,k,st,ls,p
        logical :: ok,accepted
        p=size(b)
        sw=sum(r)
        status=latent_logit_numerical
        if (sw<=0.0_dp) return
        do it=0,limit
            call weighted_eval(d,y,av,r,b,ridge,ll,score,info,.true.,ok)
            if (.not.ok) return
            if (maxval(abs(score))<=tol*max(1.0_dp,sw)) then
                status=latent_logit_success
                return
            end if
            if (it==limit) exit
            s=sqrt(max([(info(j,j),j=1,p)],tiny(1.0_dp)))
            do k=1,p
                l(:,k)=(info(:,k)/s)/s(k)
            end do
            call cholesky_lower(l,info,st)
            if (st==0) then
                rhs=score/s
                call solve_lower(info,rhs,z,st)
                if (st==0) then
                    do j=p,1,-1
                        step(j)=(z(j)-dot_product(info(j+1:p,j),step(j+1:p)))/info(j,j)
                    end do
                    step=step/s
                end if
            end if
            if (st/=0) step=score/max(sw,1.0_dp)
            if (.not.all(ieee_is_finite(step))) step=score/max(sw,1.0_dp)
            peak=maxval(abs(step))
            if (peak>10.0_dp) step=step*(10.0_dp/peak)
            slope=dot_product(score,step)
            if (slope<=0.0_dp .or. .not.ieee_is_finite(slope)) return
            a=1.0_dp
            roundoff=16.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(ll))
            accepted=.false.
            do ls=1,60
                trial=b+a*step
                call weighted_eval(d,y,av,r,trial,ridge,newll,dummy,dummyinfo,.false.,ok)
                if (ok) then
                    if (newll>=ll+1.0e-4_dp*a*slope-roundoff) then
                        accepted=.true.
                        exit
                    end if
                end if
                a=a*0.5_dp
            end do
            if (.not.accepted) then
                status=latent_logit_budget
                return
            end if
            b=trial
        end do
        status=latent_logit_budget
    end subroutine weighted_fit

    real(dp) function uniform(state) result(u)
        integer(int64), intent(inout) :: state
        state=mod(16807_int64*state,2147483647_int64)
        u=real(state,dp)/2147483647.0_dp
    end function uniform

    function latent_class_logit_fit(x,y,nclasses,groups,available,params_init,weights_init,n_init,seed, &
                                    maxiter,tol,mstep_maxiter,mstep_tol,ridge) result(out)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        integer, intent(in) :: nclasses
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: available(:,:)
        real(dp), intent(in), optional :: params_init(:,:)
        real(dp), intent(in), optional :: weights_init(:)
        integer, intent(in), optional :: n_init
        integer, intent(in), optional :: seed
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: mstep_maxiter
        real(dp), intent(in), optional :: mstep_tol
        real(dp), intent(in), optional :: ridge
        type(latent_logit_results) :: out
        real(dp), allocatable :: d(:,:,:),scale(:),b(:,:),w(:),w0(:),post(:,:),gll(:),pool(:),r(:), &
            bh(:,:),wh(:),ph(:,:),gh(:),lh(:),oh(:)
        logical, allocatable :: av(:,:)
        logical :: ok,supplied,all_inner
        real(dp) :: tolerance,mtol,reg,ll,obj,newll,newobj,bestobj,allow,nan
        integer :: n,p,k,g,s,c,i,it,starts,limit,mlimit,st,run_status,miss,used
        integer(int64) :: state
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out%loglike=nan
        out%objective=nan
        out%aic=nan
        out%bic=nan
        call prepare(x,available,d,av,ok)
        if (.not.ok) return
        if (.not.valid_choices(y,av)) return
        call group_map(size(y),groups,out%group_labels,out%group_index,ok)
        if (.not.ok) return
        n=size(y)
        p=size(x,3)
        k=nclasses
        g=size(out%group_labels)
        if (k<1 .or. k>g) return
        if (int(k,int64)*(int(p,int64)+1_int64)-1_int64>int(huge(k),int64)) return
        out%nobs=n
        out%ngroups=g
        out%nclasses=k
        out%nparams=int(int(k,int64)*(int(p,int64)+1_int64)-1_int64)
        supplied=present(params_init).or.present(weights_init)
        starts=5
        if (supplied) starts=1
        if (present(n_init)) starts=n_init
        limit=500
        if (present(maxiter)) limit=maxiter
        mlimit=60
        if (present(mstep_maxiter)) mlimit=mstep_maxiter
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        mtol=1.0e-9_dp
        if (present(mstep_tol)) mtol=mstep_tol
        reg=0.0_dp
        if (present(ridge)) reg=ridge
        if (starts<1 .or. limit<0 .or. limit>1000000 .or. mlimit<1 .or. mlimit>1000000) return
        if (.not.ieee_is_finite(tolerance).or.tolerance<=0.0_dp) return
        if (.not.ieee_is_finite(mtol).or.mtol<=0.0_dp) return
        if (.not.ieee_is_finite(reg).or.reg<0.0_dp) return
        out%ridge=reg
        if (supplied) then
            if (.not.(present(params_init).and.present(weights_init))) return
            if (starts/=1 .or. any(shape(params_init)/=[p,k]).or.size(weights_init)/=k) return
            if (.not.all(ieee_is_finite(params_init))) return
            call normalize_weights(weights_init,w0,ok)
            if (.not.ok) return
            if (any(w0<=0.0_dp)) return
        end if
        allocate(scale(p),b(p,k),w(k),post(g,k),gll(g),pool(p),r(n),bh(p,k),wh(k),ph(g,k),gh(g), &
            lh(0:limit),oh(0:limit),out%start_loglike(starts),out%start_objective(starts),out%start_status(starts))
        do i=1,p
            scale(i)=maxval(abs(d(:,:,i)))
            if (scale(i)==0.0_dp) scale(i)=1.0_dp
            d(:,:,i)=d(:,:,i)/scale(i)
        end do
        if (supplied) then
            b=params_init*spread(scale,2,k)
            if (.not.all(ieee_is_finite(b))) return
        else
            pool=0.0_dp
            r=1.0_dp
            call weighted_fit(d,y,av,r,pool,reg,mlimit,mtol,st)
            if (st==latent_logit_numerical) then
                out%status=st
                return
            end if
        end if
        state=1234567_int64
        if (present(seed)) state=modulo(int(seed,int64),2147483646_int64)+1_int64
        out%start_loglike=nan
        out%start_objective=nan
        out%start_status=latent_logit_numerical
        bestobj=-huge(1.0_dp)
        do s=1,starts
            if (supplied) then
                b=params_init*spread(scale,2,k)
                w=w0
            else
                do c=1,k
                    do i=1,p
                        b(i,c)=pool(i)
                        if (k>1) b(i,c)=b(i,c)+4.0_dp*(uniform(state)-0.5_dp)
                    end do
                    w(c)=0.5_dp+uniform(state)
                end do
                w=w/sum(w)
            end if
            call expectation(d,y,av,out%group_index,b,w,post,gll,ll,ok)
            if (.not.ok) cycle
            obj=ll
            if (reg>0.0_dp) obj=obj-0.5_dp*reg*sum(b*b)
            if (.not.ieee_is_finite(obj)) cycle
            lh(0)=ll
            oh(0)=obj
            used=0
            miss=0
            run_status=latent_logit_budget
            do it=1,limit
                bh=b
                wh=sum(post,dim=1)/real(g,dp)
                if (any(wh<=0.0_dp)) then
                    run_status=latent_logit_numerical
                    exit
                end if
                wh=wh/sum(wh)
                all_inner=.true.
                do c=1,k
                    r=post(out%group_index,c)
                    call weighted_fit(d,y,av,r,bh(:,c),reg,mlimit,mtol,st)
                    if (st==latent_logit_numerical) exit
                    if (st/=latent_logit_success) all_inner=.false.
                end do
                if (st==latent_logit_numerical) then
                    run_status=st
                    exit
                end if
                call expectation(d,y,av,out%group_index,bh,wh,ph,gh,newll,ok)
                if (.not.ok) then
                    run_status=latent_logit_numerical
                    exit
                end if
                newobj=newll
                if (reg>0.0_dp) newobj=newobj-0.5_dp*reg*sum(bh*bh)
                allow=128.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(obj))
                if (.not.ieee_is_finite(newobj).or.newobj<obj-allow) then
                    run_status=latent_logit_numerical
                    exit
                end if
                b=bh
                w=wh
                post=ph
                gll=gh
                ll=newll
                used=it
                lh(it)=ll
                oh(it)=newobj
                if (.not.all_inner) miss=miss+1
                if (abs(newobj-obj)<=tolerance*max(1.0_dp,abs(obj)).and.all_inner) run_status=latent_logit_success
                obj=newobj
                if (run_status==latent_logit_success) exit
            end do
            out%start_status(s)=run_status
            out%start_loglike(s)=ll
            out%start_objective(s)=obj
            if (run_status==latent_logit_success) out%successful_starts=out%successful_starts+1
            if (run_status==latent_logit_numerical) cycle
            if (out%best_start==0.or.obj>bestobj) then
                bestobj=obj
                out%best_start=s
                out%status=run_status
                out%iterations=used
                out%incomplete_msteps=miss
                out%loglike=ll
                out%objective=obj
                out%params=b/spread(scale,2,k)
                out%class_weights=w
                out%posterior=post
                out%group_loglike=gll
                out%loglike_history=lh(:used)
                out%objective_history=oh(:used)
            end if
        end do
        if (out%best_start==0) then
            out%status=latent_logit_numerical
            return
        end if
        if (.not.all(ieee_is_finite(out%params))) then
            out%status=latent_logit_numerical
            return
        end if
        out%converged=out%status==latent_logit_success
        if (reg==0.0_dp) then
            out%aic=-2.0_dp*out%loglike+2.0_dp*out%nparams
            out%bic=-2.0_dp*out%loglike+log(real(g,dp))*out%nparams
        end if
        out%labels=maxloc(out%posterior,dim=2)
        out%fitted=latent_class_logit_predict(x,out%params,out%class_weights,av)
        if (out%fitted%status/=latent_logit_success) then
            out%status=latent_logit_numerical
            out%converged=.false.
        end if
    end function latent_class_logit_fit

    function fitted_predict(self,x,available) result(out)
        class(latent_logit_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:,:)
        logical, intent(in), optional :: available(:,:)
        type(latent_logit_prediction) :: out
        if (.not.allocated(self%params).or..not.allocated(self%class_weights)) return
        out=latent_class_logit_predict(x,self%params,self%class_weights,available)
    end function fitted_predict

    function fitted_evaluate(self,x,y,groups,available) result(out)
        class(latent_logit_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: available(:,:)
        type(latent_logit_evaluation) :: out
        if (.not.allocated(self%params).or..not.allocated(self%class_weights)) return
        out=latent_class_logit_evaluate(x,y,self%params,self%class_weights,groups,available)
    end function fitted_evaluate

    function latent_class_logit_select(x,y,counts,criterion,groups,available,n_init,seed,maxiter,tol, &
                                       mstep_maxiter,mstep_tol) result(out)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        integer, intent(in) :: counts(:)
        character(*), intent(in), optional :: criterion
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: available(:,:)
        integer, intent(in), optional :: n_init
        integer, intent(in), optional :: seed
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: mstep_maxiter
        real(dp), intent(in), optional :: mstep_tol
        type(latent_logit_selection) :: out
        type(latent_logit_results) :: fit
        logical :: use_aic
        integer :: i
        real(dp) :: best,value
        use_aic=.false.
        if (present(criterion)) then
            select case(trim(criterion))
            case('aic','AIC')
                use_aic=.true.
            case('bic','BIC')
            case default
                return
            end select
        end if
        if (size(counts)<1.or.any(counts<1)) return
        out%counts=counts
        allocate(out%fit_status(size(counts)),out%aic(size(counts)),out%bic(size(counts)),out%loglike(size(counts)))
        best=huge(1.0_dp)
        do i=1,size(counts)
            fit=latent_class_logit_fit(x,y,counts(i),groups,available,n_init=n_init,seed=seed,maxiter=maxiter, &
                tol=tol,mstep_maxiter=mstep_maxiter,mstep_tol=mstep_tol)
            out%fit_status(i)=fit%status
            out%aic(i)=fit%aic
            out%bic(i)=fit%bic
            out%loglike(i)=fit%loglike
            if (.not.fit%converged) cycle
            value=fit%bic
            if (use_aic) value=fit%aic
            if (value<best) then
                best=value
                out%selected=counts(i)
                out%best=fit
            end if
        end do
        out%status=latent_logit_budget
        if (all(out%fit_status==latent_logit_invalid)) out%status=latent_logit_invalid
        if (out%selected>0) out%status=latent_logit_success
    end function latent_class_logit_select
end module statsmodels_latent_class_logit
