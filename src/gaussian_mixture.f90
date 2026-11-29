! SPDX-License-Identifier: MIT
! Independent Gaussian-mixture EM estimator; observations are in rows.
module statsmodels_gaussian_mixture
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_math, only : quiet_nan, negative_infinity
    use statsmodels_mv_elliptical, only : mv_elliptical_distribution, mvnormal
    implicit none
    private
    integer, parameter :: dp = real64
    integer, parameter, public :: gmmix_success=0, gmmix_budget=1, gmmix_invalid=2, gmmix_singular=3
    public :: gaussian_mixture_fit, gaussian_mixture_select, gaussian_mixture_results, gaussian_mixture_selection

    type :: gaussian_mixture_results
        integer :: status=gmmix_invalid, nobs=0, nfeatures=0, ncomponents=0, nparams=0
        integer :: iterations=0, best_start=0, successful_starts=0
        logical :: converged=.false.
        character(9) :: covariance_type='full'
        real(dp) :: loglike=0.0_dp, aic=0.0_dp, bic=0.0_dp, reg_covar=0.0_dp
        real(dp), allocatable :: weights(:), means(:,:), covariances(:,:,:), responsibilities(:,:)
        real(dp), allocatable :: loglike_history(:), start_loglike(:)
        integer, allocatable :: labels(:), start_status(:)
        type(mv_elliptical_distribution), allocatable, private :: components(:)
    contains
        procedure :: valid => mixture_valid
        procedure :: score_samples => mixture_score
        procedure :: predict_proba => mixture_proba
        procedure :: predict => mixture_predict
        procedure :: rvs => mixture_rvs
    end type gaussian_mixture_results

    type :: gaussian_mixture_selection
        type(gaussian_mixture_results) :: best
        integer :: status=gmmix_invalid, selected=0
        integer, allocatable :: counts(:), fit_status(:)
        real(dp), allocatable :: aic(:), bic(:), loglike(:)
    end type gaussian_mixture_selection
contains
    function gaussian_mixture_fit(x,ncomponents,covariance_type,reg_covar,n_init,maxiter,tol,seed, &
                                  means_init,covariances_init,weights_init) result(out)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: ncomponents
        character(*), intent(in), optional :: covariance_type
        real(dp), intent(in), optional :: reg_covar
        integer, intent(in), optional :: n_init
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: seed
        real(dp), intent(in), optional :: means_init(:,:)
        real(dp), intent(in), optional :: covariances_init(:,:,:)
        real(dp), intent(in), optional :: weights_init(:)
        type(gaussian_mixture_results) :: out
        type(mv_elliptical_distribution), allocatable :: models(:)
        real(dp), allocatable :: z(:,:), mu(:,:), cov(:,:,:), w(:), r(:,:), lp(:), hist(:), origin(:)
        real(dp), allocatable :: best_mu(:,:), best_cov(:,:,:), best_w(:), best_hist(:), centered(:,:)
        real(dp) :: reg, rs, scale, shift, ll, oldll, bestll, tolerance, delta, sw
        integer :: n,p,k,mode,starts,limit,j,s,it,st,bestit
        integer(int64) :: state, parameters, p64, k64
        logical :: supplied,ok

        out%loglike=quiet_nan(0.0_dp)
        out%aic=out%loglike
        out%bic=out%loglike
        n=size(x,1)
        p=size(x,2)
        k=ncomponents
        out%nobs=n
        out%nfeatures=p
        out%ncomponents=k
        if (n<1 .or. p<1 .or. k<1 .or. k>n) return
        if (.not. all(ieee_is_finite(x))) return
        if (present(covariance_type)) then
            select case(trim(covariance_type))
            case('full','diag','tied','spherical')
                out%covariance_type=covariance_type
            case default
                return
            end select
        end if
        p64=int(p,int64)
        k64=int(k,int64)
        select case(out%covariance_type)
        case('full')
            mode=1
            parameters=k64*p64*(p64+1_int64)/2_int64+k64*p64+k64-1_int64
        case('diag')
            mode=2
            parameters=2_int64*k64*p64+k64-1_int64
        case('tied')
            mode=3
            parameters=p64*(p64+1_int64)/2_int64+k64*p64+k64-1_int64
        case default
            mode=4
            parameters=k64*p64+2_int64*k64-1_int64
        end select
        if (parameters>int(huge(out%nparams),int64)) return
        out%nparams=int(parameters)
        reg=1.0e-6_dp
        if (present(reg_covar)) reg=reg_covar
        if (.not. ieee_is_finite(reg) .or. reg<0.0_dp) return
        out%reg_covar=reg
        supplied=present(means_init) .or. present(covariances_init) .or. present(weights_init)
        starts=5
        if (supplied) starts=1
        if (present(n_init)) starts=n_init
        limit=300
        if (present(maxiter)) limit=maxiter
        tolerance=1.0e-6_dp
        if (present(tol)) tolerance=tol
        if (starts<1 .or. limit<0 .or. limit>1000000) return
        if (.not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) return
        if (supplied) then
            if (.not.(present(means_init).and.present(covariances_init).and.present(weights_init))) return
            if (starts/=1) return
            if (any(shape(means_init)/=[k,p]) .or. any(shape(covariances_init)/=[p,p,k]) &
                .or. size(weights_init)/=k) return
            if (.not. all(ieee_is_finite(means_init)) .or. .not. all(ieee_is_finite(covariances_init)) &
                .or. .not. all(ieee_is_finite(weights_init))) return
            if (any(weights_init<=0.0_dp)) return
            if (.not. structure_valid(covariances_init,mode)) return
        end if
        ! Use a common scalar scale: per-coordinate scaling would change spherical models.
        origin=x(1,:)
        centered=x-spread(origin,1,n)
        if (.not. all(ieee_is_finite(centered))) return
        scale=maxval(abs(centered))
        if (scale==0.0_dp) then
            scale=1.0_dp
            if (reg>0.0_dp) scale=sqrt(reg)
        end if
        z=centered/scale
        rs=(sqrt(reg)/scale)**2
        if (.not. ieee_is_finite(rs)) return
        shift=real(p,dp)*log(scale)
        allocate(mu(k,p),cov(p,p,k),w(k),r(n,k),lp(n),hist(limit+1),models(k))
        allocate(out%start_status(starts),out%start_loglike(starts))
        out%start_status=gmmix_singular
        out%start_loglike=quiet_nan(0.0_dp)
        state=1_int64
        if (present(seed)) state=modulo(int(seed,int64),2147483646_int64)+1_int64
        bestll=negative_infinity(0.0_dp)
        bestit=0
        do s=1,starts
            if (supplied) then
                mu=(means_init-spread(origin,1,k))/scale
                cov=(covariances_init/scale)/scale
                w=weights_init/maxval(weights_init)
                sw=sum(w)
                w=w/sw
                if (any(w<=0.0_dp)) cycle
            else
                call initialize(z,k,state,r)
                call mstep(z,r,mode,rs,w,mu,cov,ok)
                if (.not. ok) cycle
            end if
            call build_models(mu,cov,models,ok)
            if (.not. ok) cycle
            call evaluate(models,w,z,r,lp,ok)
            if (.not. ok) cycle
            ll=sum(lp)/real(n,dp)
            hist(1)=real(n,dp)*(ll-shift)
            st=gmmix_budget
            it=0
            do j=1,limit
                oldll=ll
                call mstep(z,r,mode,rs,w,mu,cov,ok)
                if (.not. ok) exit
                call build_models(mu,cov,models,ok)
                if (.not. ok) exit
                call evaluate(models,w,z,r,lp,ok)
                if (.not. ok) exit
                ll=sum(lp)/real(n,dp)
                if (.not. ieee_is_finite(ll)) then
                    ok=.false.
                    exit
                end if
                it=j
                hist(it+1)=real(n,dp)*(ll-shift)
                delta=ll-oldll
                ! Unregularized EM should be monotone; tolerate rounding only.
                if (reg==0.0_dp .and. delta < -1.0e-9_dp*(1.0_dp+abs(oldll))) then
                    ok=.false.
                    exit
                end if
                if (abs(delta)<=tolerance) then
                    st=gmmix_success
                    exit
                end if
            end do
            if (.not. ok) cycle
            out%successful_starts=out%successful_starts+1
            out%start_status(s)=st
            out%start_loglike(s)=hist(it+1)
            if (out%best_start==0 .or. ll>bestll) then
                out%best_start=s
                bestll=ll
                bestit=it
                best_mu=mu
                best_cov=cov
                best_w=w
                best_hist=hist(:it+1)
            end if
        end do
        out%status=gmmix_singular
        if (out%best_start==0) return
        out%means=best_mu*scale+spread(origin,1,k)
        out%covariances=(best_cov*scale)*scale
        out%weights=best_w
        allocate(out%components(k))
        call build_models(out%means,out%covariances,out%components,ok)
        if (.not. ok) then
            deallocate(out%components)
            return
        end if
        call evaluate(out%components,out%weights,x,r,lp,ok)
        if (.not. ok) then
            deallocate(out%components)
            return
        end if
        out%responsibilities=r
        out%labels=maxloc(r,dim=2)
        out%loglike=sum(lp)
        out%aic=2.0_dp*real(out%nparams,dp)-2.0_dp*out%loglike
        out%bic=log(real(n,dp))*real(out%nparams,dp)-2.0_dp*out%loglike
        out%iterations=bestit
        out%loglike_history=best_hist
        out%status=out%start_status(out%best_start)
        out%converged=out%status==gmmix_success
    end function gaussian_mixture_fit

    pure logical function structure_valid(cov,mode) result(ok)
        real(dp), intent(in) :: cov(:,:,:)
        integer, intent(in) :: mode
        integer :: i,j,k
        ok=.false.
        do k=1,size(cov,3)
            if (mode==3) then
                if (any(cov(:,:,k)/=cov(:,:,1))) return
            end if
            if (mode==2 .or. mode==4) then
                do i=1,size(cov,1)
                    if (mode==4 .and. cov(i,i,k)/=cov(1,1,k)) return
                    do j=1,size(cov,2)
                        if (i/=j .and. cov(i,j,k)/=0.0_dp) return
                    end do
                end do
            end if
        end do
        ok=.true.
    end function structure_valid

    subroutine mstep(z,r,mode,reg,w,mu,cov,ok)
        real(dp), intent(in) :: z(:,:),r(:,:)
        integer, intent(in) :: mode
        real(dp), intent(in) :: reg
        real(dp), intent(out) :: w(:),mu(:,:),cov(:,:,:)
        logical, intent(out) :: ok
        real(dp) :: mass(size(r,2)),v(size(z,2)),s,pooled(size(z,2),size(z,2))
        integer :: n,p,k,i,j,a,b
        n=size(z,1)
        p=size(z,2)
        k=size(r,2)
        mass=sum(r,dim=1)
        ok=.false.
        if (any(mass<=tiny(1.0_dp))) return
        w=mass/sum(mass)
        cov=0.0_dp
        pooled=0.0_dp
        do j=1,k
            mu(j,:)=matmul(r(:,j)/mass(j),z)
            do i=1,n
                if (r(i,j)==0.0_dp) cycle
                v=z(i,:)-mu(j,:)
                do a=1,p
                    if (mode==2 .or. mode==4) then
                        cov(a,a,j)=cov(a,a,j)+(r(i,j)/mass(j))*v(a)*v(a)
                    else
                        do b=1,a
                            cov(a,b,j)=cov(a,b,j)+(r(i,j)/mass(j))*v(a)*v(b)
                        end do
                    end if
                end do
            end do
            do a=1,p
                do b=1,a-1
                    cov(b,a,j)=cov(a,b,j)
                end do
            end do
            if (mode==4) then
                s=0.0_dp
                do a=1,p
                    s=s+cov(a,a,j)/real(p,dp)
                end do
                do a=1,p
                    cov(a,a,j)=s
                end do
            end if
            if (mode==3) pooled=pooled+w(j)*cov(:,:,j)
        end do
        do j=1,k
            if (mode==3) cov(:,:,j)=pooled
            do a=1,p
                cov(a,a,j)=cov(a,a,j)+reg
            end do
        end do
        ok=all(ieee_is_finite(cov)) .and. all(ieee_is_finite(mu)) .and. all(w>0.0_dp)
    end subroutine mstep

    subroutine build_models(mu,cov,models,ok)
        real(dp), intent(in) :: mu(:,:),cov(:,:,:)
        type(mv_elliptical_distribution), intent(out) :: models(:)
        logical, intent(out) :: ok
        integer :: j
        ok=.false.
        do j=1,size(models)
            models(j)=mvnormal(mu(j,:),cov(:,:,j))
            if (.not. models(j)%valid()) return
        end do
        ok=.true.
    end subroutine build_models

    subroutine evaluate(models,w,x,r,lp,ok)
        type(mv_elliptical_distribution), intent(in) :: models(:)
        real(dp), intent(in) :: w(:),x(:,:)
        real(dp), intent(out) :: r(:,:),lp(:)
        logical, intent(out) :: ok
        integer :: i,j
        real(dp) :: v,s
        ok=.false.
        do j=1,size(w)
            r(:,j)=log(w(j))+models(j)%logpdf(x)
        end do
        do i=1,size(x,1)
            v=maxval(r(i,:))
            if (.not. ieee_is_finite(v)) return
            r(i,:)=exp(r(i,:)-v)
            s=sum(r(i,:))
            lp(i)=v+log(s)
            r(i,:)=r(i,:)/s
        end do
        ok=all(ieee_is_finite(lp)) .and. all(ieee_is_finite(r))
    end subroutine evaluate

    ! Private Park-Miller generator: fitting does not change the intrinsic RNG state.
    real(dp) function uniform_local(state) result(u)
        integer(int64), intent(inout) :: state
        state=mod(16807_int64*state,2147483647_int64)
        u=real(state,dp)/2147483647.0_dp
    end function uniform_local

    subroutine initialize(z,k,state,r)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in) :: k
        integer(int64), intent(inout) :: state
        real(dp), intent(out) :: r(:,:)
        real(dp) :: centers(k,size(z,2)),dist(size(z,1)),d(k),v,total
        integer :: labels(size(z,1)),previous(size(z,1)),counts(k),n,j,i,idx,it
        logical :: chosen(size(z,1))
        n=size(z,1)
        chosen=.false.
        idx=1+int(uniform_local(state)*real(n,dp))
        dist=huge(1.0_dp)
        do j=1,k
            centers(j,:)=z(idx,:)
            chosen(idx)=.true.
            do i=1,n
                dist(i)=min(dist(i),sum((z(i,:)-centers(j,:))**2))
            end do
            if (j==k) exit
            total=sum(dist)
            idx=0
            if (total>0.0_dp) then
                v=uniform_local(state)*total
                do i=1,n
                    v=v-dist(i)
                    if (v<=0.0_dp .and. .not. chosen(i)) then
                        idx=i
                        exit
                    end if
                end do
            end if
            if (idx==0) then
                do i=1,n
                    if (.not. chosen(i)) then
                        idx=i
                        exit
                    end if
                end do
            end if
        end do
        previous=0
        do it=1,30
            counts=0
            do i=1,n
                do j=1,k
                    d(j)=sum((z(i,:)-centers(j,:))**2)
                end do
                labels(i)=minloc(d,dim=1)
                dist(i)=d(labels(i))
                counts(labels(i))=counts(labels(i))+1
            end do
            ! Rescue empty clusters by moving the farthest point from a donor with >1 row.
            do j=1,k
                if (counts(j)>0) cycle
                idx=0
                v=-1.0_dp
                do i=1,n
                    if (counts(labels(i))<=1) cycle
                    if (dist(i)>v) then
                        idx=i
                        v=dist(i)
                    end if
                end do
                counts(labels(idx))=counts(labels(idx))-1
                labels(idx)=j
                counts(j)=1
            end do
            if (all(labels==previous)) exit
            previous=labels
            centers=0.0_dp
            do i=1,n
                j=labels(i)
                centers(j,:)=centers(j,:)+z(i,:)/real(counts(j),dp)
            end do
        end do
        r=0.0_dp
        do i=1,n
            r(i,labels(i))=1.0_dp
        end do
    end subroutine initialize

    logical function mixture_valid(self) result(ok)
        class(gaussian_mixture_results), intent(in) :: self
        ok=allocated(self%components)
    end function mixture_valid

    function mixture_proba(self,x) result(r)
        class(gaussian_mixture_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp) :: r(size(x,1),max(0,self%ncomponents)),lp(size(x,1))
        logical :: ok
        r=quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x,2)/=self%nfeatures) return
        if (.not. all(ieee_is_finite(x))) return
        call evaluate(self%components,self%weights,x,r,lp,ok)
        if (.not. ok) r=quiet_nan(0.0_dp)
    end function mixture_proba

    function mixture_score(self,x) result(lp)
        class(gaussian_mixture_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp) :: lp(size(x,1))
        real(dp), allocatable :: r(:,:)
        logical :: ok
        lp=quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x,2)/=self%nfeatures) return
        if (.not. all(ieee_is_finite(x))) return
        allocate(r(size(x,1),self%ncomponents))
        call evaluate(self%components,self%weights,x,r,lp,ok)
        if (.not. ok) lp=quiet_nan(0.0_dp)
    end function mixture_score

    function mixture_predict(self,x) result(labels)
        class(gaussian_mixture_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        integer :: labels(size(x,1)),i
        real(dp), allocatable :: r(:,:)
        labels=0
        if (.not. self%valid() .or. size(x,2)/=self%nfeatures) return
        r=self%predict_proba(x)
        do i=1,size(x,1)
            if (all(ieee_is_finite(r(i,:)))) labels(i)=maxloc(r(i,:),dim=1)
        end do
    end function mixture_predict

    subroutine mixture_rvs(self,draws,status,labels)
        class(gaussian_mixture_results), intent(in) :: self
        real(dp), intent(out) :: draws(:,:)
        integer, intent(out) :: status
        integer, intent(out), optional :: labels(:)
        integer :: idx(size(draws,1)),chosen(size(draws,1)),i,j,m,info
        real(dp) :: u,cum(max(0,self%ncomponents))
        real(dp), allocatable :: v(:,:)
        status=gmmix_invalid
        draws=quiet_nan(0.0_dp)
        if (present(labels)) labels=0
        if (.not. self%valid() .or. size(draws,2)/=self%nfeatures) return
        if (present(labels)) then
            if (size(labels)/=size(draws,1)) return
        end if
        do j=1,self%ncomponents
            cum(j)=sum(self%weights(:j))
        end do
        cum(self%ncomponents)=1.0_dp
        do i=1,size(draws,1)
            call random_number(u)
            j=1
            do while (j<self%ncomponents)
                if (u<cum(j)) exit
                j=j+1
            end do
            chosen(i)=j
        end do
        do j=1,self%ncomponents
            m=0
            do i=1,size(draws,1)
                if (chosen(i)/=j) cycle
                m=m+1
                idx(m)=i
            end do
            if (m==0) cycle
            allocate(v(m,self%nfeatures))
            call self%components(j)%rvs(v,info)
            if (info/=0) then
                status=gmmix_singular
                return
            end if
            draws(idx(:m),:)=v
            deallocate(v)
        end do
        if (present(labels)) labels=chosen
        status=gmmix_success
    end subroutine mixture_rvs

    function gaussian_mixture_select(x,counts,covariance_type,criterion,reg_covar,n_init,maxiter,tol,seed) result(out)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: counts(:)
        character(*), intent(in), optional :: covariance_type
        character(*), intent(in), optional :: criterion
        real(dp), intent(in), optional :: reg_covar
        integer, intent(in), optional :: n_init
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: seed
        type(gaussian_mixture_selection) :: out
        type(gaussian_mixture_results) :: fit
        logical :: use_aic
        real(dp) :: value,best
        integer :: i,n
        n=size(counts)
        if (n==0 .or. any(counts<1) .or. any(counts>size(x,1))) return
        use_aic=.false.
        if (present(criterion)) then
            select case(trim(criterion))
            case('aic')
                use_aic=.true.
            case('bic')
                use_aic=.false.
            case default
                return
            end select
        end if
        out%counts=counts
        allocate(out%aic(n),out%bic(n),out%loglike(n),out%fit_status(n))
        out%aic=quiet_nan(0.0_dp)
        out%bic=out%aic
        out%loglike=out%aic
        best=huge(1.0_dp)
        do i=1,n
            fit=gaussian_mixture_fit(x,counts(i),covariance_type,reg_covar,n_init,maxiter,tol,seed)
            out%fit_status(i)=fit%status
            if (.not. fit%valid()) cycle
            out%aic(i)=fit%aic
            out%bic(i)=fit%bic
            out%loglike(i)=fit%loglike
            ! Do not select a fit that did not reach its convergence tolerance.
            if (.not. fit%converged) cycle
            value=fit%bic
            if (use_aic) value=fit%aic
            if (value<best) then
                best=value
                out%selected=counts(i)
                out%best=fit
            end if
        end do
        out%status=gmmix_budget
        if (all(out%fit_status==gmmix_invalid)) out%status=gmmix_invalid
        if (all(out%fit_status==gmmix_singular)) out%status=gmmix_singular
        if (out%selected>0) out%status=gmmix_success
    end function gaussian_mixture_select
end module statsmodels_gaussian_mixture
