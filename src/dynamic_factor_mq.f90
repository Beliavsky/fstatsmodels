! SPDX-License-Identifier: MIT
! Mixed-frequency DynamicFactorMQ-style Gaussian state-space model.
! First implementation: common factor VAR(p) block with monthly / quarterly
! observations, Mariano--Murasawa quarterly aggregation, and optional EM.
module statsmodels_dynamic_factor_mq
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter :: weights(5)=[1,2,3,2,1]
    real(dp), parameter :: log2pi=log(2.0_dp*acos(-1.0_dp))
    real(dp), parameter :: z95=1.959963984540054_dp
    public :: dynamic_factor_mq_fit, dynamic_factor_mq_results, dynamic_factor_mq_forecast_results

    type :: dynamic_factor_mq_forecast_results
        real(dp), allocatable :: mean(:,:)           !! (steps,nseries) monthly-resolution prediction
        real(dp), allocatable :: variance(:,:)       !! Marginal predictive variance
        real(dp), allocatable :: lower(:,:),upper(:,:) !! 95% pointwise Gaussian intervals
        real(dp), allocatable :: covariance(:,:,:,:) !! (nseries,nseries,steps,steps)
        integer :: status=1
        character(len=200) :: message='Not computed'
    end type

    type :: dynamic_factor_mq_results
        real(dp), allocatable :: loadings(:,:)       !! (nseries,k_factors)
        real(dp), allocatable :: factor_ar(:,:,:)     !! (k_factors,k_factors,p)
        real(dp), allocatable :: factor_cov(:,:)      !! (k_factors,k_factors)
        real(dp), allocatable :: idiosyncratic_ar(:)  !! (nseries); zero for idio_ar1=false
        real(dp), allocatable :: idiosyncratic_var(:) !! (nseries) innovation variances
        real(dp), allocatable :: design(:,:),transition(:,:),state_noise(:,:),obs_noise(:,:)
        real(dp), allocatable :: predicted_state(:,:),filtered_state(:,:),smoothed_state(:,:)
        real(dp), allocatable :: predicted_cov(:,:,:),filtered_cov(:,:,:),smoothed_cov(:,:,:)
        real(dp), allocatable :: fittedvalues(:,:),resid(:,:),forecast_error_cov(:,:,:),loglikeobs(:)
        real(dp), allocatable :: last_state(:),last_covariance(:,:)
        real(dp) :: llf=-huge(1.0_dp),aic=huge(1.0_dp),bic=huge(1.0_dp)
        integer :: nobs=0,nvalid=0,k_endog=0,k_endog_monthly=0,k_factors=0,factor_order=0
        integer :: k_states=0,n_params=0,iterations=0,status=1
        logical :: idiosyncratic_ar1=.true.,optimized=.false.,converged=.false.
        character(len=200) :: message='Not fitted'
    contains
        procedure :: forecast => dynamic_factor_mq_forecast
    end type

    type :: mq_system
        integer :: n=0,nm=0,nq=0,m=0,p=0,l=0,s=0,off_m=0,off_q=0
        logical :: ar1=.true.,known_init=.false.
        real(dp), allocatable :: load(:,:),ar(:,:,:),fcov(:,:),rho(:),variance(:)
        real(dp), allocatable :: z(:,:),t(:,:),w(:,:),h(:,:),a0(:),p0(:,:)
    end type
contains
    function dynamic_factor_mq_fit(y,k_endog_monthly,k_factors,factor_order,loadings, &
        factor_ar,factor_cov,idiosyncratic_ar,idiosyncratic_var,idiosyncratic_ar1, &
        optimized,max_iter,tol,initial_state,initial_covariance) result(res)
        !! Fit or evaluate a mixed-frequency Gaussian dynamic factor model.
        !! Quarterly series occupy the final columns and generally have data
        !! only at quarter ends; arbitrary additional NaN gaps are permitted.
        real(dp), intent(in) :: y(:,:)                      !! (months,monthly+quarterly), missing=NaN
        integer, intent(in) :: k_endog_monthly             !! Number of monthly columns, first in y
        integer, intent(in), optional :: k_factors         !! Number of shared factors, default 1
        integer, intent(in), optional :: factor_order      !! VAR order 1..3, default 1
        real(dp), intent(in), optional :: loadings(:,:)   !! Fixed loadings (nseries,k_factors)
        real(dp), intent(in), optional :: factor_ar(:,:,:) !! Fixed VAR coefficients (m,m,p)
        real(dp), intent(in), optional :: factor_cov(:,:) !! Fixed factor innovation covariance (m,m)
        real(dp), intent(in), optional :: idiosyncratic_ar(:) !! Fixed AR(1) coefficients (nseries)
        real(dp), intent(in), optional :: idiosyncratic_var(:) !! Fixed variances (nseries)
        logical, intent(in), optional :: idiosyncratic_ar1 !! Include monthly AR(1) errors (default true)
        logical, intent(in), optional :: optimized       !! EM estimate absent parameter blocks (default true)
        integer, intent(in), optional :: max_iter        !! Maximum EM iterations, default 100
        real(dp), intent(in), optional :: tol            !! Relative convergence tolerance, default 1e-6
        real(dp), intent(in), optional :: initial_state(:) !! Known predicted state at first month
        real(dp), intent(in), optional :: initial_covariance(:,:) !! Known predicted state covariance
        type(dynamic_factor_mq_results) :: res
        type(mq_system) :: sys,trial
        logical :: free(5),do_opt,ok,smooth_ok,accepted
        integer :: n,nt,m,p,nm,nq,i,j,k,it,limit
        real(dp) :: scale,tolerance,old_llf,threshold
        type(dynamic_factor_mq_results) :: candidate
        nt=size(y,1); n=size(y,2); nm=k_endog_monthly; nq=n-nm
        m=1; p=1
        if (present(k_factors)) m=k_factors
        if (present(factor_order)) p=factor_order
        res%nobs=nt; res%k_endog=n; res%k_endog_monthly=nm
        res%k_factors=m; res%factor_order=p
        if (nt<6.or.nm<1.or.nm>n.or.m<1.or.m>min(nm,3).or.p<1.or.p>3) then
            res%message='Require months>=6, 1<=monthly<=nseries, 1<=factors<=min(monthly,3), 1<=order<=3'
            return
        end if
        if (any(.not.ieee_is_finite(y).and..not.ieee_is_nan(y))) then
            res%message='Data may contain finite observations and NaN, not infinity'
            return
        end if
        res%nvalid=count(.not.ieee_is_nan(y))
        if (res%nvalid<2) then
            res%message='At least two observed scalar values are required'
            return
        end if
        sys%n=n; sys%nm=nm; sys%nq=nq; sys%m=m; sys%p=p
        sys%ar1=.true.
        if (present(idiosyncratic_ar1)) sys%ar1=idiosyncratic_ar1
        res%idiosyncratic_ar1=sys%ar1
        sys%l=max(p,1)
        if (nq>0) sys%l=max(5,p)
        sys%off_m=m*sys%l
        sys%off_q=sys%off_m
        if (sys%ar1) sys%off_q=sys%off_q+nm
        sys%s=sys%off_q+5*nq
        res%k_states=sys%s
        if (sys%s>64) then
            res%message='More than 64 states; reduce series or factors'
            return
        end if
        if (present(initial_state).neqv.present(initial_covariance)) then
            res%message='initial_state and initial_covariance must be supplied together'
            return
        end if
        allocate(sys%load(n,m),sys%ar(m,m,p),sys%fcov(m,m),sys%rho(n),sys%variance(n), &
            sys%z(n,sys%s),sys%t(sys%s,sys%s),sys%w(sys%s,sys%s),sys%h(n,n), &
            sys%a0(sys%s),sys%p0(sys%s,sys%s))
        sys%load=0.0_dp; sys%ar=0.0_dp; sys%fcov=0.0_dp
        sys%rho=0.0_dp; sys%variance=1.0_dp
        do j=1,n
            scale=0.0_dp; k=0
            do i=1,nt
                if (ieee_is_nan(y(i,j))) cycle
                scale=scale+y(i,j)**2
                k=k+1
            end do
            if (k>0) scale=scale/real(k,dp)
            sys%variance(j)=max(0.05_dp,0.35_dp*scale)
            sys%load(j,1)=sqrt(max(0.1_dp,scale))*0.5_dp
            if (j>nm) sys%load(j,1)=sys%load(j,1)/9.0_dp
        end do
        do i=1,m
            sys%ar(i,i,1)=0.55_dp
            sys%fcov(i,i)=0.4_dp
        end do
        if (sys%ar1) sys%rho=0.2_dp
        if (present(loadings)) then
            if (any(shape(loadings)/=[n,m])) then
                res%message='loadings must be (nseries,k_factors)'
                return
            end if
            sys%load=loadings
        end if
        if (present(factor_ar)) then
            if (any(shape(factor_ar)/=[m,m,p])) then
                res%message='factor_ar must be (k_factors,k_factors,factor_order)'
                return
            end if
            sys%ar=factor_ar
        end if
        if (present(factor_cov)) then
            if (any(shape(factor_cov)/=[m,m])) then
                res%message='factor_cov must be (k_factors,k_factors)'
                return
            end if
            sys%fcov=factor_cov
        end if
        if (present(idiosyncratic_ar)) then
            if (size(idiosyncratic_ar)/=n) then
                res%message='idiosyncratic_ar must be (nseries)'
                return
            end if
            sys%rho=idiosyncratic_ar
        end if
        if (.not.sys%ar1) then
            if (present(idiosyncratic_ar)) then
                if (any(abs(idiosyncratic_ar)>0.0_dp)) then
                    res%message='idiosyncratic_ar1=false requires zero idiosyncratic_ar'
                    return
                end if
            end if
            sys%rho=0.0_dp
        end if
        if (present(idiosyncratic_var)) then
            if (size(idiosyncratic_var)/=n) then
                res%message='idiosyncratic_var must be (nseries)'
                return
            end if
            sys%variance=idiosyncratic_var
        end if
        if (present(initial_state)) then
            if (size(initial_state)/=sys%s.or. &
                any(shape(initial_covariance)/=[sys%s,sys%s])) then
                res%message='Known initialization shape inconsistent with state size'
                return
            end if
            if (any(.not.ieee_is_finite(initial_state)).or. &
                any(.not.ieee_is_finite(initial_covariance))) then
                res%message='Known initial state/covariance must be finite'
                return
            end if
            sys%known_init=.true.
            sys%a0=initial_state
            sys%p0=initial_covariance
        end if
        free=[.not.present(loadings),.not.present(factor_ar),.not.present(factor_cov), &
            .not.present(idiosyncratic_ar),.not.present(idiosyncratic_var)]
        if (.not.sys%ar1) free(4)=.false.
        do_opt=any(free)
        if (present(optimized)) do_opt=optimized.and.any(free)
        res%optimized=do_opt
        limit=100
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-6_dp
        if (present(tol)) tolerance=tol
        if (limit<0.or.tolerance<=0.0_dp) then
            res%message='max_iter must be >=0 and tol must be positive'
            return
        end if
        call configure_system(sys,ok)
        if (.not.ok) then
            res%message='Invalid covariance or nonstationary state transition'
            return
        end if
        if (do_opt) then
            old_llf=-huge(1.0_dp)
            do it=1,limit
                candidate=dynamic_factor_mq_results()
                call gaussian_filter(y,sys,.true.,candidate,ok)
                if (.not.ok) exit
                call gaussian_smooth(y,sys,candidate,smooth_ok)
                if (.not.smooth_ok) exit
                trial=sys
                call em_step(y,sys,candidate,free,trial,ok)
                if (.not.ok) exit
                call configure_system(trial,ok)
                if (.not.ok) exit
                call gaussian_filter(y,trial,.false.,candidate,accepted)
                if (.not.accepted) exit
                ! EM increases likelihood in exact arithmetic; reject deteriorating updates.
                if (candidate%llf < old_llf-1.0e-5_dp*max(1.0_dp,abs(old_llf)) .and. it>1) exit
                threshold=tolerance*max(1.0_dp,abs(candidate%llf))
                res%iterations=it
                if (it>1.and.abs(candidate%llf-old_llf)<=threshold) then
                    sys=trial
                    res%converged=.true.
                    exit
                end if
                old_llf=candidate%llf
                sys=trial
            end do
        else
            res%converged=.true.
        end if
        ! Persist final parameterization, then create fresh filtering histories.
        call configure_system(sys,ok)
        if (.not.ok) then
            res%message='Final state-space configuration was unstable'
            return
        end if
        call gaussian_filter(y,sys,.true.,res,ok)
        if (.not.ok) then
            res%message='Kalman filter failed (singular forecast covariance)'
            return
        end if
        call gaussian_smooth(y,sys,res,ok)
        if (.not.ok) then
            res%message='State smoother failed'
            return
        end if
        res%loadings=sys%load; res%factor_ar=sys%ar; res%factor_cov=sys%fcov
        res%idiosyncratic_ar=sys%rho; res%idiosyncratic_var=sys%variance
        res%design=sys%z; res%transition=sys%t; res%state_noise=sys%w; res%obs_noise=sys%h
        res%n_params=n*m+m*m*p+m*(m+1)/2+n
        if (sys%ar1) res%n_params=res%n_params+n
        res%aic=-2.0_dp*res%llf+2.0_dp*real(res%n_params,dp)
        res%bic=-2.0_dp*res%llf+log(real(nt,dp))*real(res%n_params,dp)
        res%status=0
        if (do_opt.and..not.res%converged) then
            res%message='EM ended without convergence; inspect iterations and likelihood'
        else
            res%message='OK'
        end if
    end function dynamic_factor_mq_fit

    subroutine configure_system(s,ok)
        !! Build statsmodels M/Q design, transition and covariance matrices.
        type(mq_system), intent(inout) :: s   !! Candidate model / initial state
        logical, intent(out) :: ok            !! Stationarity and covariance validation
        real(dp), allocatable :: a(:,:),term(:,:),newp(:,:),inv(:,:)
        real(dp) :: logdet,scale
        integer :: i,j,k,l,idx,nm,nq,m,n
        n=s%n; nm=s%nm; nq=s%nq; m=s%m
        ok=.false.
        if (any(.not.ieee_is_finite(s%load)).or.any(.not.ieee_is_finite(s%ar)).or. &
            any(.not.ieee_is_finite(s%fcov)).or.any(.not.ieee_is_finite(s%rho)).or. &
            any(.not.ieee_is_finite(s%variance))) return
        if (any(s%variance<=0.0_dp).or.any(abs(s%rho)>=1.0_dp)) return
        if (maxval(abs(s%fcov-transpose(s%fcov)))>1.0e-9_dp) return
        call spd_inverse(s%fcov,inv,logdet,ok)
        if (.not.ok) return
        ok=.false.
        s%z=0.0_dp; s%t=0.0_dp; s%w=0.0_dp; s%h=0.0_dp
        do l=1,s%p
            s%t(1:m,(l-1)*m+1:l*m)=s%ar(:,:,l)
        end do
        do l=2,s%l
            do k=1,m
                s%t((l-1)*m+k,(l-2)*m+k)=1.0_dp
            end do
        end do
        s%w(1:m,1:m)=s%fcov
        do i=1,n
            if (i<=nm) then
                s%z(i,1:m)=s%load(i,:)
                if (s%ar1) then
                    idx=s%off_m+i
                    s%z(i,idx)=1.0_dp
                    s%t(idx,idx)=s%rho(i)
                    s%w(idx,idx)=s%variance(i)
                else
                    s%h(i,i)=s%variance(i)
                end if
            else
                j=i-nm
                do l=1,5
                    s%z(i,(l-1)*m+1:l*m)=real(weights(l),dp)*s%load(i,:)
                    idx=s%off_q+(l-1)*nq+j
                    s%z(i,idx)=real(weights(l),dp)
                    if (l==1) then
                        s%t(idx,idx)=s%rho(i)
                        s%w(idx,idx)=s%variance(i)
                    else
                        s%t(idx,s%off_q+(l-2)*nq+j)=1.0_dp
                    end if
                end do
            end if
        end do
        if (.not.s%known_init) then
            s%a0=0.0_dp
            s%p0=s%w
            a=s%t
            do i=1,60
                term=matmul(a,matmul(s%p0,transpose(a)))
                if (any(.not.ieee_is_finite(term))) return
                scale=max(1.0_dp,maxval(abs(s%p0)))
                newp=s%p0+term
                if (any(abs(newp)>1.0e24_dp)) return
                s%p0=0.5_dp*(newp+transpose(newp))
                if (maxval(abs(term))<=1.0e-12_dp*scale) exit
                a=matmul(a,a)
                if (any(.not.ieee_is_finite(a))) return
            end do
            if (i>60) return
        end if
        ok=.true.
    end subroutine configure_system

    subroutine spd_inverse(a,inv,logdet,ok)
        !! Cholesky-based SPD inverse and log determinant (no external BLAS/LAPACK).
        real(dp), intent(in) :: a(:,:)       !! Symmetric positive-definite matrix
        real(dp), allocatable, intent(out) :: inv(:,:) !! Inverse, if success
        real(dp), intent(out) :: logdet     !! Natural log determinant
        logical, intent(out) :: ok         !! True on positive definite input
        real(dp), allocatable :: l(:,:),rhs(:),v(:)
        real(dp) :: pivot
        integer :: n,i,j,k
        n=size(a,1)
        allocate(l(n,n),inv(n,n),rhs(n),v(n))
        l=0.0_dp
        inv=0.0_dp
        ok=.false.
        logdet=0.0_dp
        do i=1,n
            do j=1,i
                pivot=a(i,j)
                do k=1,j-1
                    pivot=pivot-l(i,k)*l(j,k)
                end do
                if (i==j) then
                    if (.not.ieee_is_finite(pivot).or.pivot<=1.0e-14_dp) return
                    l(i,j)=sqrt(pivot)
                    logdet=logdet+2.0_dp*log(l(i,j))
                else
                    l(i,j)=pivot/l(j,j)
                end if
            end do
        end do
        do j=1,n
            rhs=0.0_dp
            rhs(j)=1.0_dp
            do i=1,n
                v(i)=(rhs(i)-dot_product(l(i,1:i-1),v(1:i-1)))/l(i,i)
            end do
            do i=n,1,-1
                inv(i,j)=(v(i)-dot_product(l(i+1:n,i),inv(i+1:n,j)))/l(i,i)
            end do
        end do
        inv=0.5_dp*(inv+transpose(inv))
        ok=all(ieee_is_finite(inv))
    end subroutine spd_inverse

    subroutine gaussian_filter(y,s,store,res,ok)
        !! Multivariate Gaussian Kalman filter; drop only missing observed components.
        real(dp), intent(in) :: y(:,:)               !! (nobs,k_endog), NaN denotes missing
        type(mq_system), intent(in) :: s          !! Fully configured state matrices
        logical, intent(in) :: store                 !! Save filtering states and residuals
        type(dynamic_factor_mq_results), intent(inout) :: res !! Result arrays when store=true
        logical, intent(out) :: ok                    !! All innovation covariances were SPD
        real(dp), allocatable :: ap(:),pf(:,:),an(:),pn(:,:),zobs(:,:),hobs(:,:),f(:,:),finv(:,:)
        real(dp), allocatable :: mean(:),v(:),gain(:,:),u(:,:)
        integer, allocatable :: ids(:)
        real(dp) :: logdet,one_ll
        integer :: nobs,n,ns,j,t,nseen,k
        logical :: spd
        nobs=size(y,1)
        n=s%n
        ns=s%s
        allocate(ap(ns),pf(ns,ns),an(ns),pn(ns,ns),mean(n))
        ap=s%a0
        pf=s%p0
        res%llf=0.0_dp
        ok=.false.
        if (store) then
            allocate(res%predicted_state(ns,nobs),res%filtered_state(ns,nobs), &
                res%smoothed_state(ns,nobs),res%predicted_cov(ns,ns,nobs), &
                res%filtered_cov(ns,ns,nobs),res%smoothed_cov(ns,ns,nobs), &
                res%fittedvalues(nobs,n),res%resid(nobs,n), &
                res%forecast_error_cov(n,n,nobs),res%loglikeobs(nobs))
            res%resid=ieee_value(0.0_dp,ieee_quiet_nan)
        end if
        do t=1,nobs
            if (any(.not.ieee_is_finite(ap)).or.any(.not.ieee_is_finite(pf))) return
            mean=matmul(s%z,ap)
            if (store) then
                res%predicted_state(:,t)=ap
                res%predicted_cov(:,:,t)=pf
                res%fittedvalues(t,:)=mean
                res%forecast_error_cov(:,:,t)=matmul(s%z,matmul(pf,transpose(s%z)))+s%h
            end if
            nseen=count(.not.ieee_is_nan(y(t,:)))
            one_ll=0.0_dp
            an=ap
            pn=pf
            if (nseen>0) then
                allocate(ids(nseen),zobs(nseen,ns),hobs(nseen,nseen),f(nseen,nseen), &
                    finv(nseen,nseen),v(nseen),gain(ns,nseen),u(ns,nseen))
                k=0
                do j=1,n
                    if (ieee_is_nan(y(t,j))) cycle
                    k=k+1
                    ids(k)=j
                    zobs(k,:)=s%z(j,:)
                    v(k)=y(t,j)-mean(j)
                    if (store) res%resid(t,j)=v(k)
                end do
                hobs=s%h(ids,ids)
                u=matmul(pf,transpose(zobs))
                f=matmul(zobs,u)+hobs
                call spd_inverse(f,finv,logdet,spd)
                if (.not.spd) return
                gain=matmul(u,finv)
                an=ap+matmul(gain,v)
                pn=pf-matmul(gain,transpose(u))
                pn=0.5_dp*(pn+transpose(pn))
                one_ll=-0.5_dp*(real(nseen,dp)*log2pi+logdet+dot_product(v,matmul(finv,v)))
                deallocate(ids,zobs,hobs,f,finv,v,gain,u)
            end if
            if (.not.ieee_is_finite(one_ll)) return
            res%llf=res%llf+one_ll
            if (store) then
                res%filtered_state(:,t)=an
                res%filtered_cov(:,:,t)=pn
                res%loglikeobs(t)=one_ll
            end if
            ap=matmul(s%t,an)
            pf=matmul(s%t,matmul(pn,transpose(s%t)))+s%w
            pf=0.5_dp*(pf+transpose(pf))
        end do
        if (store) then
            res%last_state=an
            res%last_covariance=pn
        end if
        ok=.true.
    end subroutine gaussian_filter

    subroutine gaussian_smooth(y,s,res,ok)
        !! Durbin--Koopman information smoother avoids inverses of singular
        !! filtered covariances when observation noise lives in latent states.
        real(dp), intent(in) :: y(:,:)               !! Observed multivariate series
        type(mq_system), intent(in) :: s          !! State-space representation
        type(dynamic_factor_mq_results), intent(inout) :: res !! Filter results updated with smoothing
        logical, intent(out) :: ok                    !! Computation success flag
        real(dp), allocatable :: r(:),nmat(:,:),zobs(:,:),f(:,:),finv(:,:),v(:),u(:,:),kmat(:,:),lmat(:,:)
        real(dp), allocatable :: tmp(:,:),newn(:,:),rnew(:)
        integer, allocatable :: ids(:)
        real(dp) :: logdet
        integer :: ns,n,k,t,i,j
        logical :: spd
        ns=s%s
        n=s%n
        allocate(r(ns),nmat(ns,ns),lmat(ns,ns))
        r=0.0_dp
        nmat=0.0_dp
        ok=.false.
        do t=size(y,1),1,-1
            k=count(.not.ieee_is_nan(y(t,:)))
            lmat=s%t
            if (k>0) then
                allocate(ids(k),zobs(k,ns),f(k,k),v(k),u(ns,k),kmat(ns,k))
                j=0
                do i=1,n
                    if (ieee_is_nan(y(t,i))) cycle
                    j=j+1
                    ids(j)=i
                    zobs(j,:)=s%z(i,:)
                    v(j)=res%resid(t,i)
                end do
                u=matmul(res%predicted_cov(:,:,t),transpose(zobs))
                f=matmul(zobs,u)+s%h(ids,ids)
                call spd_inverse(f,finv,logdet,spd)
                if (.not.spd) return
                kmat=matmul(s%t,matmul(u,finv))
                lmat=s%t-matmul(kmat,zobs)
                rnew=matmul(transpose(zobs),matmul(finv,v))+matmul(transpose(lmat),r)
                newn=matmul(transpose(zobs),matmul(finv,zobs))+ &
                    matmul(transpose(lmat),matmul(nmat,lmat))
                r=rnew
                nmat=newn
                deallocate(ids,zobs,f,finv,v,u,kmat)
            else
                r=matmul(transpose(s%t),r)
                nmat=matmul(transpose(s%t),matmul(nmat,s%t))
            end if
            res%smoothed_state(:,t)=res%predicted_state(:,t)+matmul(res%predicted_cov(:,:,t),r)
            tmp=matmul(res%predicted_cov(:,:,t),matmul(nmat,res%predicted_cov(:,:,t)))
            res%smoothed_cov(:,:,t)=res%predicted_cov(:,:,t)-tmp
            res%smoothed_cov(:,:,t)=0.5_dp*(res%smoothed_cov(:,:,t)+transpose(res%smoothed_cov(:,:,t)))
            if (any(.not.ieee_is_finite(res%smoothed_state(:,t)))) return
        end do
        ok=.true.
    end subroutine gaussian_smooth

    function dynamic_factor_mq_forecast(self,steps) result(fc)
        !! Conditional forecast and joint cross-horizon covariance for all series.
        class(dynamic_factor_mq_results), intent(in) :: self  !! Previous filtered model
        integer, intent(in) :: steps                     !! Horizons >0
        type(dynamic_factor_mq_forecast_results) :: fc
        real(dp), allocatable :: ap(:),p(:,:),powers(:,:,:),state_cov(:,:,:)
        real(dp), allocatable :: cross(:,:),cov(:,:)
        integer :: ns,n,h,g,i
        if (self%status/=0.or.steps<1) then
            fc%message='A valid fitted model and positive steps are required'
            return
        end if
        n=self%k_endog
        ns=self%k_states
        allocate(fc%mean(steps,n),fc%variance(steps,n),fc%lower(steps,n),fc%upper(steps,n), &
            fc%covariance(n,n,steps,steps),ap(ns),p(ns,ns), &
            powers(ns,ns,0:steps),state_cov(ns,ns,steps))
        powers=0.0_dp
        do i=1,ns
            powers(i,i,0)=1.0_dp
        end do
        do h=1,steps
            powers(:,:,h)=matmul(self%transition,powers(:,:,h-1))
        end do
        ap=self%last_state
        p=self%last_covariance
        do h=1,steps
            ap=matmul(self%transition,ap)
            p=matmul(self%transition,matmul(p,transpose(self%transition)))+self%state_noise
            p=0.5_dp*(p+transpose(p))
            state_cov(:,:,h)=p
            fc%mean(h,:)=matmul(self%design,ap)
            cov=matmul(self%design,matmul(p,transpose(self%design)))+self%obs_noise
            fc%variance(h,:)=[(max(0.0_dp,cov(i,i)),i=1,n)]
            fc%lower(h,:)=fc%mean(h,:)-z95*sqrt(fc%variance(h,:))
            fc%upper(h,:)=fc%mean(h,:)+z95*sqrt(fc%variance(h,:))
        end do
        do g=1,steps
            do h=1,steps
                if (h>=g) then
                    cross=matmul(powers(:,:,h-g),state_cov(:,:,g))
                else
                    cross=matmul(state_cov(:,:,h),transpose(powers(:,:,g-h)))
                end if
                fc%covariance(:,:,h,g)=matmul(self%design,matmul(cross,transpose(self%design)))
                if (h==g) fc%covariance(:,:,h,g)=fc%covariance(:,:,h,g)+self%obs_noise
            end do
        end do
        fc%status=0
        fc%message='OK'
    end function dynamic_factor_mq_forecast

    subroutine em_step(y,s,res,free,trial,ok)
        !! EM M-step using smoothed first, second and adjacent-time moments.
        !! Observation loadings obey the 1,2,3,2,1 quarterly restrictions.
        real(dp), intent(in) :: y(:,:)                 !! (months,series) observed data
        type(mq_system), intent(in) :: s              !! Model at current EM iteration
        type(dynamic_factor_mq_results), intent(in) :: res !! Filtered and smoothed moments
        logical, intent(in) :: free(5)                !! Estimate loading, VAR, Q, rho, idio variance
        type(mq_system), intent(inout) :: trial       !! Parameter updates
        logical, intent(out) :: ok                    !! True when moments were usable
        real(dp), allocatable :: lagcov(:,:,:),jj(:,:),inv(:,:),a(:,:),b(:,:),c(:,:),coef(:,:)
        real(dp), allocatable :: av(:,:),bv(:),fv(:),vv(:),mom(:,:),cross(:)
        real(dp) :: ld,exx,exlag,exprev,ss,er,mu
        integer :: nt,n,m,sn,mp,t,i,j,k,l,idx,nseen
        logical :: good
        nt=size(y,1); n=s%n; m=s%m; sn=s%s; mp=m*s%p
        ok=.false.
        allocate(lagcov(sn,sn,nt),jj(sn,sn),fv(m),vv(sn),mom(m,m),cross(m),av(m,m),bv(m))
        lagcov=0.0_dp
        do t=2,nt
            ! Cov(x_t,x_(t-1)|Y) = P_t^smoothed * J_(t-1)^T.
            ! J=P_(t-1)^filtered T^T [P_t^predicted]^-1.
            call spd_inverse(res%predicted_cov(:,:,t),inv,ld,good)
            if (.not.good) then
                vv=[(max(1.0_dp,abs(res%predicted_cov(i,i,t))),i=1,sn)]
                jj=res%predicted_cov(:,:,t)
                do i=1,sn
                    jj(i,i)=jj(i,i)+1.0e-9_dp*vv(i)
                end do
                call spd_inverse(jj,inv,ld,good)
                if (.not.good) return
            end if
            jj=matmul(res%filtered_cov(:,:,t-1),matmul(transpose(s%t),inv))
            lagcov(:,:,t)=matmul(res%smoothed_cov(:,:,t),transpose(jj))
        end do
        if (free(1)) then
            do i=1,n
                av=0.0_dp; bv=0.0_dp; nseen=0
                do t=1,nt
                    if (ieee_is_nan(y(t,i))) cycle
                    fv=0.0_dp; mom=0.0_dp; cross=0.0_dp; er=0.0_dp
                    if (i<=s%nm) then
                        fv=res%smoothed_state(1:m,t)
                        mom=res%smoothed_cov(1:m,1:m,t)
                        if (s%ar1) then
                            idx=s%off_m+i
                            er=res%smoothed_state(idx,t)
                            cross=res%smoothed_cov(1:m,idx,t)
                        end if
                    else
                        j=i-s%nm
                        do l=1,5
                            fv=fv+real(weights(l),dp)*res%smoothed_state((l-1)*m+1:l*m,t)
                            idx=s%off_q+(l-1)*s%nq+j
                            er=er+real(weights(l),dp)*res%smoothed_state(idx,t)
                            do k=1,5
                                cross=cross+real(weights(l)*weights(k),dp)* &
                                    res%smoothed_cov((l-1)*m+1:l*m,s%off_q+(k-1)*s%nq+j,t)
                                mom=mom+real(weights(l)*weights(k),dp)* &
                                    res%smoothed_cov((l-1)*m+1:l*m,(k-1)*m+1:k*m,t)
                            end do
                        end do
                    end if
                    av=av+mom+outer(fv,fv)
                    bv=bv+y(t,i)*fv-cross-fv*er
                    nseen=nseen+1
                end do
                if (nseen==0) cycle
                do j=1,m
                    av(j,j)=av(j,j)+1.0e-9_dp
                end do
                call spd_inverse(av,inv,ld,good)
                if (.not.good) return
                trial%load(i,:)=matmul(inv,bv)
            end do
        end if
        if (free(2).or.free(3)) then
            allocate(a(mp,mp),b(m,mp),c(m,m),coef(m,mp))
            a=0.0_dp; b=0.0_dp; c=0.0_dp
            do t=2,nt
                a=a+res%smoothed_cov(1:mp,1:mp,t-1)+ &
                    outer(res%smoothed_state(1:mp,t-1),res%smoothed_state(1:mp,t-1))
                b=b+lagcov(1:m,1:mp,t)+ &
                    outer(res%smoothed_state(1:m,t),res%smoothed_state(1:mp,t-1))
                c=c+res%smoothed_cov(1:m,1:m,t)+ &
                    outer(res%smoothed_state(1:m,t),res%smoothed_state(1:m,t))
            end do
            if (free(2)) then
                do i=1,mp
                    a(i,i)=a(i,i)+1.0e-9_dp
                end do
                call spd_inverse(a,inv,ld,good)
                if (.not.good) return
                coef=matmul(b,inv)
                ! Aggressive clipping of unstable iterates is preferable to returning NaNs.
                do k=1,s%p
                    trial%ar(:,:,k)=coef(:,(k-1)*m+1:k*m)
                end do
            else
                do k=1,s%p
                    coef(:,(k-1)*m+1:k*m)=s%ar(:,:,k)
                end do
            end if
            if (free(3)) then
                trial%fcov=(c-matmul(coef,transpose(b))-matmul(b,transpose(coef))+ &
                    matmul(coef,matmul(a,transpose(coef))))/real(nt-1,dp)
                trial%fcov=0.5_dp*(trial%fcov+transpose(trial%fcov))
                do i=1,m
                    trial%fcov(i,i)=trial%fcov(i,i)+1.0e-7_dp
                end do
            end if
        end if
        if (free(4).or.free(5)) then
            do i=1,n
                if (.not.s%ar1.and.i<=s%nm) then
                    if (free(5)) then
                        ss=0.0_dp; nseen=0
                        do t=1,nt
                            if (ieee_is_nan(y(t,i))) cycle
                            fv=res%smoothed_state(1:m,t)
                            mu=y(t,i)-dot_product(trial%load(i,:),fv)
                            ss=ss+mu*mu+dot_product(trial%load(i,:), &
                                matmul(res%smoothed_cov(1:m,1:m,t),trial%load(i,:)))
                            nseen=nseen+1
                        end do
                        if (nseen>0) trial%variance(i)=max(1.0e-7_dp,ss/real(nseen,dp))
                    end if
                    cycle
                end if
                if (i<=s%nm) then
                    idx=s%off_m+i
                else
                    idx=s%off_q+(i-s%nm)
                end if
                exx=0.0_dp; exlag=0.0_dp; exprev=0.0_dp
                do t=2,nt
                    exx=exx+res%smoothed_cov(idx,idx,t)+res%smoothed_state(idx,t)**2
                    exlag=exlag+lagcov(idx,idx,t)+res%smoothed_state(idx,t)*res%smoothed_state(idx,t-1)
                    exprev=exprev+res%smoothed_cov(idx,idx,t-1)+res%smoothed_state(idx,t-1)**2
                end do
                if (free(4)) then
                    if (exprev>1.0e-12_dp) trial%rho(i)=max(-0.98_dp,min(0.98_dp,exlag/exprev))
                end if
                if (free(5)) then
                    trial%variance(i)=max(1.0e-7_dp,(exx-2.0_dp*trial%rho(i)*exlag+ &
                        trial%rho(i)**2*exprev)/real(nt-1,dp))
                end if
            end do
        end if
        ok=.true.
    end subroutine em_step

    pure function outer(a,b) result(c)
        !! Matrix of pairwise products.
        real(dp), intent(in) :: a(:)  !! First vector, length n
        real(dp), intent(in) :: b(:)  !! Second vector, length m
        real(dp) :: c(size(a),size(b)) !! Outer product n by m
        integer :: j
        do j=1,size(b)
            c(:,j)=a*b(j)
        end do
    end function outer
end module statsmodels_dynamic_factor_mq
