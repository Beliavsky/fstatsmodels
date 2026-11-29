! SPDX-License-Identifier: MIT
! Simulated maximum likelihood for continuous random-coefficient logit.
! Independent extension; design/group helpers adapted from latent_class_logit.f90.
module statsmodels_mixed_logit
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_negative_inf
    use scifort_normal, only : normal_ppf
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter, public :: mixed_logit_success=0, mixed_logit_budget=1, mixed_logit_invalid=2, &
        mixed_logit_numerical=3
    public :: mixed_logit_draws, mixed_logit_evaluate, mixed_logit_predict, mixed_logit_fit, mixed_logit_nparams
    public :: mixed_logit_evaluation, mixed_logit_prediction, mixed_logit_results

    type :: mixed_logit_evaluation
        integer :: status=mixed_logit_invalid
        real(dp) :: loglike=0.0_dp
        real(dp), allocatable :: score(:), group_loglike(:), group_score(:,:), posterior(:,:)
        integer, allocatable :: group_labels(:), group_index(:)
    end type mixed_logit_evaluation

    type :: mixed_logit_prediction
        integer :: status=mixed_logit_invalid
        real(dp), allocatable :: probabilities(:,:), log_probabilities(:,:), own_effects(:,:,:)
    end type mixed_logit_prediction

    type :: mixed_logit_results
        integer :: status=mixed_logit_invalid, iterations=0, nobs=0, ngroups=0, ndraws=0
        logical :: converged=.false., diagonal=.false.
        real(dp) :: loglike=0.0_dp, aic=0.0_dp, bic=0.0_dp, score_norm=0.0_dp
        real(dp), allocatable :: params(:), factor(:,:), draws(:,:), loglike_history(:)
        integer, allocatable :: random_index(:), distribution(:)
        type(mixed_logit_evaluation) :: evaluation
    contains
        procedure :: predict => fitted_predict
    end type mixed_logit_results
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

    ! Normal integration draws, shifted Halton with optional antithetic pairs.
    ! Seed 0 disables shifts; no use of the process-global random generator.
    function mixed_logit_draws(nrandom, ndraws, seed, skip, antithetic) result(z)
        integer, intent(in) :: nrandom
        integer, intent(in) :: ndraws
        integer, intent(in), optional :: seed
        integer, intent(in), optional :: skip
        logical, intent(in), optional :: antithetic
        real(dp), allocatable :: z(:,:)
        integer :: p, k, j, b, start, base, half
        integer(int64) :: state, m
        real(dp) :: u, f, shift
        logical :: pair, prime
        allocate(z(0,0))
        if (nrandom<0 .or. nrandom>128 .or. ndraws<1) return
        start=31
        if (present(skip)) start=skip
        if (start<0) return
        pair=.true.
        if (present(antithetic)) pair=antithetic
        if (pair.and.mod(ndraws,2)/=0) return
        if (int(nrandom,int64)*ndraws>100000000_int64) return
        state=0_int64
        if (present(seed)) then
            if (seed/=0) state=1_int64+modulo(int(seed,int64),2147483646_int64)
        end if
        deallocate(z)
        allocate(z(nrandom,ndraws))
        half=ndraws
        if (pair) half=ndraws/2
        base=1
        do k=1,nrandom
            do
                base=base+1
                prime=.true.
                do p=2,int(sqrt(real(base,dp)))
                    if (mod(base,p)==0) then
                        prime=.false.
                        exit
                    end if
                end do
                if (prime) exit
            end do
            shift=0.0_dp
            if (state/=0) then
                state=mod(48271_int64*state,2147483647_int64)
                shift=real(state,dp)/2147483647.0_dp
            end if
            do j=1,half
                m=int(start,int64)+int(j,int64)
                f=1.0_dp/real(base,dp)
                u=0.0_dp
                do while(m>0)
                    b=int(mod(m,int(base,int64)))
                    u=u+f*real(b,dp)
                    m=m/base
                    f=f/real(base,dp)
                end do
                u=modulo(u+shift,1.0_dp)
                u=max(epsilon(1.0_dp),min(1.0_dp-epsilon(1.0_dp),u))
                z(k,j)=normal_ppf(u)
                if (pair) z(k,j+half)=-z(k,j)
            end do
        end do
    end function mixed_logit_draws

    pure integer function mixed_logit_nparams(k,r,diagonal) result(p)
        integer, intent(in) :: k
        integer, intent(in) :: r
        logical, intent(in), optional :: diagonal
        p=0
        if (k<1.or.r<0.or.r>k.or.r>128.or.k>100000) return
        p=k+r*(r+1)/2
        if (present(diagonal)) then
            if (diagonal) p=k+r
        end if
    end function mixed_logit_nparams

    subroutine setup(k,idx,z,params,distribution,diagonal,kind,fac,diag,ok)
        integer, intent(in) :: k
        integer, intent(in) :: idx(:)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: params(:)
        integer, intent(in), optional :: distribution(:)
        logical, intent(in), optional :: diagonal
        integer, allocatable, intent(out) :: kind(:)
        real(dp), allocatable, intent(out) :: fac(:,:)
        logical, intent(out) :: diag
        logical, intent(out) :: ok
        integer :: r,i,j,h,p
        ok=.false.
        r=size(idx)
        diag=.false.
        if (present(diagonal)) diag=diagonal
        p=mixed_logit_nparams(k,r,diag)
        if (p==0.or.size(params)/=p.or.size(z,1)/=r.or.size(z,2)<1) return
        if (any(idx<1).or.any(idx>k)) return
        do i=1,r
            if (count(idx==idx(i))/=1) return
        end do
        if (.not.all(ieee_is_finite(params)).or..not.all(ieee_is_finite(z))) return
        allocate(kind(r),fac(r,r))
        kind=0
        if (present(distribution)) then
            if (size(distribution)/=r.or.any(distribution < -1).or.any(distribution > 1)) return
            kind=distribution
        end if
        fac=0.0_dp
        h=k
        do i=1,r
            do j=1,i
                if (diag.and.j/=i) cycle
                h=h+1
                if (j==i) then
                    if (params(h)>log(huge(1.0_dp))-2.0_dp.or.params(h)<log(tiny(1.0_dp))) return
                    fac(i,j)=exp(params(h))
                else
                    fac(i,j)=params(h)
                end if
            end do
        end do
        ok=.true.
    end subroutine setup

    subroutine coefficients(params,idx,kind,fac,diag,z,b,db,ok)
        real(dp), intent(in) :: params(:)
        integer, intent(in) :: idx(:)
        integer, intent(in) :: kind(:)
        real(dp), intent(in) :: fac(:,:)
        logical, intent(in) :: diag
        real(dp), intent(in) :: z(:)
        real(dp), intent(out) :: b(:)
        real(dp), intent(out) :: db(:,:)
        logical, intent(out) :: ok
        integer :: i,j,h,k
        real(dp) :: v,mult
        k=size(b)
        b=params(:k)
        db=0.0_dp
        do i=1,k
            db(i,i)=1.0_dp
        end do
        h=k
        ok=.false.
        do i=1,size(idx)
            v=b(idx(i))+dot_product(fac(i,:),z)
            if (.not.ieee_is_finite(v)) return
            mult=1.0_dp
            if (kind(i)/=0) then
                if (v>log(huge(1.0_dp))-2.0_dp) return
                v=real(kind(i),dp)*exp(v)
                mult=v
            end if
            b(idx(i))=v
            db(idx(i),idx(i))=mult
            do j=1,i
                if (diag.and.j/=i) cycle
                h=h+1
                db(idx(i),h)=mult*z(j)
                if (j==i) db(idx(i),h)=db(idx(i),h)*fac(i,j)
            end do
        end do
        ok=all(ieee_is_finite(b)).and.all(ieee_is_finite(db))
    end subroutine coefficients

    ! Streaming log-sum-exp accumulation across draws. The group score is the
    ! posterior expectation of each draw's conditional likelihood score.
    subroutine evaluate_core(d,y,av,index,params,idx,z,kind,fac,diag,out,posterior)
        real(dp), intent(in) :: d(:,:,:)
        integer, intent(in) :: y(:)
        logical, intent(in) :: av(:,:)
        integer, intent(in) :: index(:)
        real(dp), intent(in) :: params(:)
        integer, intent(in) :: idx(:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in) :: kind(:)
        real(dp), intent(in) :: fac(:,:)
        logical, intent(in) :: diag
        type(mixed_logit_evaluation), intent(inout) :: out
        logical, intent(in) :: posterior
        real(dp), allocatable :: top(:), total(:), gl(:), gs(:,:), weighted(:,:)
        real(dp) :: b(size(d,3)),db(size(d,3),size(params)),lp(size(d,2)),s(size(d,3))
        real(dp) :: shift,w,old,comp,term,tmp
        integer :: g,n,r,i,h,ng
        logical :: ok
        out%status=mixed_logit_numerical
        n=size(y)
        ng=size(out%group_labels)
        r=size(z,2)
        allocate(top(ng),total(ng),gl(ng),gs(size(params),ng),weighted(size(params),ng))
        allocate(out%group_score(size(params),ng),out%group_loglike(ng),out%score(size(params)))
        if (posterior) then
            if (int(ng,int64)*r>100000000_int64) return
            allocate(out%posterior(ng,r))
        end if
        top=-huge(1.0_dp)
        total=0.0_dp
        weighted=0.0_dp
        do h=1,r
            call coefficients(params,idx,kind,fac,diag,z(:,h),b,db,ok)
            if (.not.ok) return
            gl=0.0_dp
            gs=0.0_dp
            do i=1,n
                g=index(i)
                call row_logprob(d(i,:,:),av(i,:),b,lp,ok)
                if (.not.ok) return
                gl(g)=gl(g)+lp(y(i))
                s=d(i,y(i),:)-matmul(transpose(d(i,:,:)),exp(lp))
                gs(:,g)=gs(:,g)+matmul(transpose(db),s)
            end do
            if (.not.all(ieee_is_finite(gl)).or..not.all(ieee_is_finite(gs))) return
            if (posterior) out%posterior(:,h)=gl
            do g=1,ng
                shift=max(top(g),gl(g))
                old=exp(top(g)-shift)
                w=exp(gl(g)-shift)
                total(g)=total(g)*old+w
                weighted(:,g)=weighted(:,g)*old+w*gs(:,g)
                top(g)=shift
            end do
        end do
        do g=1,ng
            out%group_loglike(g)=top(g)+log(total(g)/real(r,dp))
            out%group_score(:,g)=weighted(:,g)/total(g)
            if (posterior) out%posterior(g,:)=exp(out%posterior(g,:)-top(g))/total(g)
        end do
        out%loglike=0.0_dp
        comp=0.0_dp
        do g=1,ng
            term=out%group_loglike(g)-comp
            tmp=out%loglike+term
            comp=(tmp-out%loglike)-term
            out%loglike=tmp
        end do
        out%score=sum(out%group_score,dim=2)
        if (.not.ieee_is_finite(out%loglike).or..not.all(ieee_is_finite(out%score))) return
        out%status=mixed_logit_success
    end subroutine evaluate_core

    function mixed_logit_evaluate(x,y,params,random_index,draws,distribution,groups,available,diagonal, &
            posterior) result(out)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: params(:)
        integer, intent(in) :: random_index(:)
        real(dp), intent(in) :: draws(:,:)
        integer, intent(in), optional :: distribution(:)
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: available(:,:)
        logical, intent(in), optional :: diagonal
        logical, intent(in), optional :: posterior
        type(mixed_logit_evaluation) :: out
        real(dp), allocatable :: d(:,:,:),fac(:,:)
        logical, allocatable :: av(:,:)
        integer, allocatable :: kind(:)
        logical :: ok,diag,post
        call prepare(x,available,d,av,ok)
        if (.not.ok) return
        if (.not.valid_choices(y,av)) return
        call setup(size(x,3),random_index,draws,params,distribution,diagonal,kind,fac,diag,ok)
        if (.not.ok) return
        call group_map(size(y),groups,out%group_labels,out%group_index,ok)
        if (.not.ok) return
        post=.true.
        if (present(posterior)) post=posterior
        call evaluate_core(d,y,av,out%group_index,params,random_index,draws,kind,fac,diag,out,post)
    end function mixed_logit_evaluate

    function mixed_logit_predict(x,params,random_index,draws,distribution,available,diagonal, &
            draw_weights,effects) result(out)
        real(dp), intent(in) :: x(:,:,:)
        real(dp), intent(in) :: params(:)
        integer, intent(in) :: random_index(:)
        real(dp), intent(in) :: draws(:,:)
        integer, intent(in), optional :: distribution(:)
        logical, intent(in), optional :: available(:,:)
        logical, intent(in), optional :: diagonal
        real(dp), intent(in), optional :: draw_weights(:,:)
        logical, intent(in), optional :: effects
        type(mixed_logit_prediction) :: out
        real(dp), allocatable :: d(:,:,:),fac(:,:),w(:,:)
        logical, allocatable :: av(:,:)
        integer, allocatable :: kind(:)
        real(dp) :: b(size(x,3)),db(size(x,3),size(params)),lp(size(x,2)),p(size(x,2)), &
            a,c,top,weight,wp
        integer :: n,j,k,r,i,h,l
        logical :: ok,diag,eff
        call prepare(x,available,d,av,ok)
        if (.not.ok) return
        call setup(size(x,3),random_index,draws,params,distribution,diagonal,kind,fac,diag,ok)
        if (.not.ok) return
        n=size(x,1)
        j=size(x,2)
        k=size(x,3)
        r=size(draws,2)
        if (present(draw_weights)) then
            if (any(shape(draw_weights)/=[n,r])) return
            if (.not.all(ieee_is_finite(draw_weights)).or.any(draw_weights<0.0_dp)) return
            if (any(maxval(draw_weights,dim=2)<=0.0_dp)) return
            allocate(w(n,r))
            do i=1,n
                w(i,:)=draw_weights(i,:)/maxval(draw_weights(i,:))
                w(i,:)=w(i,:)/sum(w(i,:))
            end do
        end if
        eff=.true.
        if (present(effects)) eff=effects
        allocate(out%log_probabilities(n,j))
        out%log_probabilities=ieee_value(0.0_dp,ieee_negative_inf)
        if (eff) then
            allocate(out%own_effects(n,j,k))
            out%own_effects=0.0_dp
        end if
        out%status=mixed_logit_numerical
        do h=1,r
            call coefficients(params,random_index,kind,fac,diag,draws(:,h),b,db,ok)
            if (.not.ok) return
            do i=1,n
                weight=1.0_dp/real(r,dp)
                if (allocated(w)) weight=w(i,h)
                if (weight==0.0_dp) cycle
                call row_logprob(d(i,:,:),av(i,:),b,lp,ok)
                if (.not.ok) return
                p=exp(lp)
                do l=1,j
                    if (.not.av(i,l)) cycle
                    a=out%log_probabilities(i,l)
                    c=log(weight)+lp(l)
                    top=max(a,c)
                    out%log_probabilities(i,l)=top+log(exp(a-top)+exp(c-top))
                    if (eff) then
                        ! Sum the other probabilities instead of subtracting from 1.
                        wp=sum(p(:l-1))+sum(p(l+1:))
                        out%own_effects(i,l,:)=out%own_effects(i,l,:)+(weight*p(l)*wp)*b
                    end if
                end do
            end do
        end do
        out%probabilities=exp(out%log_probabilities)
        if (eff) then
            if (.not.all(ieee_is_finite(out%own_effects))) return
        end if
        out%status=mixed_logit_success
    end function mixed_logit_predict

    ! BFGS on the negative simulated log likelihood per independent group.
    ! Draws are held fixed across every evaluation. Fixed parameters permit
    ! restricted fits (including known dispersion or ordinary logit).
    function mixed_logit_fit(x,y,random_index,params_init,draws,distribution,groups,available,diagonal, &
            free,maxiter,tol,ndraws,seed) result(out)
        real(dp), intent(in) :: x(:,:,:)
        integer, intent(in) :: y(:)
        integer, intent(in) :: random_index(:)
        real(dp), intent(in) :: params_init(:)
        real(dp), intent(in), optional :: draws(:,:)
        integer, intent(in), optional :: distribution(:)
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: available(:,:)
        logical, intent(in), optional :: diagonal
        logical, intent(in), optional :: free(:)
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: ndraws
        integer, intent(in), optional :: seed
        type(mixed_logit_results) :: out
        type(mixed_logit_evaluation) :: cur,trial
        real(dp), allocatable :: z(:,:),hess(:,:),b(:),bt(:),g(:),gt(:),step(:),s(:),v(:),hv(:),hist(:),fac(:,:)
        integer, allocatable :: kind(:)
        logical, allocatable :: mask(:)
        real(dp) :: tolerance,ng,alpha,slope,sy,yhy,peak,roundoff
        integer :: p,lim,r,it,i,j,ls,accepted_steps
        logical :: diag,ok,accepted
        p=size(params_init)
        if (p<1.or.p>2048) return
        lim=250
        if (present(maxiter)) lim=maxiter
        if (lim<0.or.lim>1000000) return
        tolerance=1.0e-7_dp
        if (present(tol)) tolerance=tol
        if (.not.ieee_is_finite(tolerance).or.tolerance<=0.0_dp) return
        r=256
        if (present(ndraws)) r=ndraws
        if (present(draws)) then
            z=draws
        else
            z=mixed_logit_draws(size(random_index),r,seed=seed)
        end if
        call setup(size(x,3),random_index,z,params_init,distribution,diagonal,kind,fac,diag,ok)
        if (.not.ok) return
        allocate(mask(p))
        mask=.true.
        if (present(free)) then
            if (size(free)/=p) return
            mask=free
        end if
        b=params_init
        cur=mixed_logit_evaluate(x,y,b,random_index,z,kind,groups,available,diag,posterior=.false.)
        out%status=cur%status
        if (cur%status/=mixed_logit_success) return
        ng=real(size(cur%group_labels),dp)
        allocate(hess(p,p),hist(lim+1))
        call reset_hessian()
        hist(1)=cur%loglike
        accepted_steps=0
        g=-cur%score/ng
        where(.not.mask) g=0.0_dp
        out%status=mixed_logit_budget
        do it=0,lim
            if (maxval(abs(g))<=tolerance) then
                out%status=mixed_logit_success
                out%converged=.true.
                exit
            end if
            if (it==lim) exit
            step=-matmul(hess,g)
            where(.not.mask) step=0.0_dp
            if (.not.all(ieee_is_finite(step))) step=-g
            slope=dot_product(g,step)
            if (slope>=0.0_dp.or..not.ieee_is_finite(slope)) then
                call reset_hessian()
                step=-g
            end if
            peak=maxval(abs(step))
            if (peak>5.0_dp) step=step*(5.0_dp/peak)
            slope=dot_product(g,step)
            if (.not.ieee_is_finite(slope).or.slope>=0.0_dp) then
                out%status=mixed_logit_numerical
                exit
            end if
            alpha=1.0_dp
            accepted=.false.
            roundoff=16.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(cur%loglike))
            do ls=1,60
                bt=b+alpha*step
                trial=mixed_logit_evaluate(x,y,bt,random_index,z,kind,groups,available,diag,posterior=.false.)
                if (trial%status==mixed_logit_success) then
                    if (trial%loglike>=cur%loglike-1.0e-4_dp*alpha*slope*ng-roundoff) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=0.5_dp*alpha
            end do
            if (.not.accepted) then
                out%status=mixed_logit_numerical
                exit
            end if
            gt=-trial%score/ng
            where(.not.mask) gt=0.0_dp
            s=bt-b
            v=gt-g
            sy=dot_product(s,v)
            if (sy>1.0e-12_dp*norm2(s)*norm2(v).and.sy>tiny(1.0_dp)) then
                hv=matmul(hess,v)
                yhy=dot_product(v,hv)
                ! Algebraically equivalent inverse BFGS update; O(p^2).
                do j=1,p
                    do i=1,p
                        hess(i,j)=hess(i,j)+(1.0_dp+yhy/sy)*(s(i)/sy)*s(j) &
                            -(s(i)*hv(j)+hv(i)*s(j))/sy
                    end do
                end do
                if (.not.all(ieee_is_finite(hess))) call reset_hessian()
            else
                call reset_hessian()
            end if
            b=bt
            g=gt
            cur=trial
            accepted_steps=accepted_steps+1
            hist(accepted_steps+1)=cur%loglike
        end do
        out%iterations=accepted_steps
        out%params=b
        out%draws=z
        out%random_index=random_index
        out%distribution=kind
        out%diagonal=diag
        call setup(size(x,3),random_index,z,b,kind,diag,out%distribution,out%factor,out%diagonal,ok)
        if (.not.ok) then
            out%status=mixed_logit_numerical
            out%converged=.false.
            return
        end if
        out%evaluation=mixed_logit_evaluate(x,y,b,random_index,z,kind,groups,available,diag)
        if (out%evaluation%status/=mixed_logit_success) then
            out%status=out%evaluation%status
            out%converged=.false.
            return
        end if
        out%loglike=out%evaluation%loglike
        out%score_norm=maxval(abs(g))
        out%loglike_history=hist(:accepted_steps+1)
        out%nobs=size(y)
        out%ngroups=size(out%evaluation%group_labels)
        out%ndraws=size(z,2)
        out%aic=2.0_dp*count(mask)-2.0_dp*out%loglike
        out%bic=log(ng)*count(mask)-2.0_dp*out%loglike
    contains
        subroutine reset_hessian()
            integer :: m
            hess=0.0_dp
            do m=1,p
                hess(m,m)=1.0_dp
            end do
        end subroutine reset_hessian
    end function mixed_logit_fit

    function fitted_predict(self,x,available,draw_weights,effects) result(out)
        class(mixed_logit_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:,:)
        logical, intent(in), optional :: available(:,:)
        real(dp), intent(in), optional :: draw_weights(:,:)
        logical, intent(in), optional :: effects
        type(mixed_logit_prediction) :: out
        if (.not.allocated(self%params)) return
        out=mixed_logit_predict(x,self%params,self%random_index,self%draws,self%distribution,available, &
            self%diagonal,draw_weights,effects)
    end function fitted_predict
end module statsmodels_mixed_logit
