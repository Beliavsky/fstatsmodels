! SPDX-License-Identifier: MIT
! Fixed-parameter Gaussian news for time-varying state-space systems.
! Memory-efficient Kalman/RTS smoother and dense covariance reference paths.
module statsmodels_news_timevarying
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels_news, only : statespace_news, statespace_news_results
    implicit none
    private
    integer, parameter :: dp=real64
    public :: statespace_news_from_time_varying_system, statespace_news_kalman
contains
    function statespace_news_from_time_varying_system(previous,updated,impact_times,design, &
        transition,state_cov,obs_cov,initial_mean,initial_covariance,impact_variables, &
        state_intercept,obs_intercept,method) result(res)
        !! News decomposition of a time-varying linear Gaussian state-space model.
        !! alpha(1) ~ N(initial_mean,initial_covariance), a *predicted* first state.
        !! alpha(t+1) = T(:,:,t)*alpha(t)+c(:,t)+w(t), Cov(w(t))=Q(:,:,t).
        !! y(t) = Z(:,:,t)*alpha(t)+d(:,t)+v(t), Cov(v(t))=H(:,:,t).
        !! Each matrix's last dimension is 1 (time-invariant) or the number of
        !! periods it serves (nobs for Z/H; nobs-1 for T/Q). A last dimension
        !! of nobs is also accepted for T/Q with the final slice unused.
        !! method='auto' (default) selects Kalman/RTS when H is diagonal,
        !! otherwise exact dense Gaussian conditioning. 'kalman' explicitly
        !! requires diagonal H, and 'dense' always uses the reference path.
        real(dp), intent(in) :: previous(:,:)               !! (nobs,k_endog), NaNs mark missing
        real(dp), intent(in) :: updated(:,:)                !! (nobs,k_endog), revised release
        integer, intent(in) :: impact_times(:)              !! 1-based requested times
        real(dp), intent(in) :: design(:,:,:)               !! (k_endog,k_states,1 or nobs)
        real(dp), intent(in) :: transition(:,:,:)           !! (k_states,k_states,1 or nobs-1)
        real(dp), intent(in) :: state_cov(:,:,:)            !! (k_states,k_states,1 or nobs-1)
        real(dp), intent(in) :: obs_cov(:,:,:)              !! (k_endog,k_endog,1 or nobs)
        real(dp), intent(in) :: initial_mean(:)             !! (k_states), predicted at first period
        real(dp), intent(in) :: initial_covariance(:,:)     !! (k_states,k_states), first period
        integer, intent(in), optional :: impact_variables(:) !! One variable per impact time
        real(dp), intent(in), optional :: state_intercept(:,:) !! (k_states,1 or nobs-1)
        real(dp), intent(in), optional :: obs_intercept(:,:) !! (k_endog,1 or nobs)
        character(len=*), intent(in), optional :: method     !! 'auto', 'kalman' or 'dense'
        type(statespace_news_results) :: res                !! Estimates, news and weights
        character(len=20) :: selection
        integer :: nt,nv,ns,t,j,k
        real(dp) :: cutoff
        logical :: diagonal_h

        nt=size(previous,1); nv=size(previous,2); ns=size(initial_mean)
        res%message='Invalid state-space dimensions'
        if (nt<1.or.nv<1.or.ns<1) return
        if (any(shape(updated)/=[nt,nv])) return
        if (size(impact_times)<1) return
        if (any(impact_times<1).or.any(impact_times>nt)) return
        if (present(impact_variables)) then
            if (size(impact_variables)/=size(impact_times)) return
            if (any(impact_variables<1).or.any(impact_variables>nv)) return
        end if
        if (size(design,1)/=nv.or.size(design,2)/=ns.or. &
            .not.valid_periods(size(design,3),nt)) return
        if (size(transition,1)/=ns.or.size(transition,2)/=ns.or. &
            .not.valid_transitions(size(transition,3),nt)) return
        if (size(state_cov,1)/=ns.or.size(state_cov,2)/=ns.or. &
            .not.valid_transitions(size(state_cov,3),nt)) return
        if (size(obs_cov,1)/=nv.or.size(obs_cov,2)/=nv.or. &
            .not.valid_periods(size(obs_cov,3),nt)) return
        if (any(shape(initial_covariance)/=[ns,ns])) return
        if (present(state_intercept)) then
            if (size(state_intercept,1)/=ns.or. &
                .not.valid_transitions(size(state_intercept,2),nt)) return
        end if
        if (present(obs_intercept)) then
            if (size(obs_intercept,1)/=nv.or. &
                .not.valid_periods(size(obs_intercept,2),nt)) return
        end if
        res%message='Nonfinite state-space matrices or intercepts'
        if (.not.all(ieee_is_finite(design)).or..not.all(ieee_is_finite(transition)).or. &
            .not.all(ieee_is_finite(state_cov)).or..not.all(ieee_is_finite(obs_cov)).or. &
            .not.all(ieee_is_finite(initial_mean)).or..not.all(ieee_is_finite(initial_covariance))) return
        if (present(state_intercept)) then
            if (.not.all(ieee_is_finite(state_intercept))) return
        end if
        if (present(obs_intercept)) then
            if (.not.all(ieee_is_finite(obs_intercept))) return
        end if
        res%message='State-space covariance matrices must be symmetric'
        if (.not.symmetric_matrix(initial_covariance)) return
        do t=1,size(state_cov,3)
            if (.not.symmetric_matrix(state_cov(:,:,t))) return
        end do
        diagonal_h=.true.
        do t=1,size(obs_cov,3)
            if (.not.symmetric_matrix(obs_cov(:,:,t))) return
            cutoff=1.0e-13_dp*max(1.0_dp,maxval(abs(obs_cov(:,:,t))))
            do j=1,nv
                do k=1,nv
                    if (j/=k.and.abs(obs_cov(j,k,t))>cutoff) diagonal_h=.false.
                end do
            end do
        end do
        res%message='Data must be finite or NaN; previously observed data cannot disappear'
        if (any(.not.ieee_is_finite(previous).and..not.ieee_is_nan(previous))) return
        if (any(.not.ieee_is_finite(updated).and..not.ieee_is_nan(updated))) return
        if (any(ieee_is_finite(previous).and.ieee_is_nan(updated))) return
        selection='auto'
        if (present(method)) selection=method
        res%message="method must be 'auto', 'kalman' or 'dense'"
        if (selection/='auto'.and.selection/='kalman'.and.selection/='dense') return
        res%message='Kalman path requires uncorrelated contemporaneous measurement errors'
        if (selection=='kalman'.and..not.diagonal_h) return
        if (selection=='dense'.or.(selection=='auto'.and..not.diagonal_h)) then
            res=news_dense(previous,updated,impact_times,design,transition,state_cov,obs_cov, &
                initial_mean,initial_covariance,impact_variables,state_intercept,obs_intercept)
        else
            res=news_smoother(previous,updated,impact_times,design,transition,state_cov,obs_cov, &
                initial_mean,initial_covariance,impact_variables,state_intercept,obs_intercept)
        end if
    end function statespace_news_from_time_varying_system

    function statespace_news_kalman(previous,updated,impact_times,design,transition, &
        state_cov,obs_cov,initial_mean,initial_covariance,impact_variables, &
        state_intercept,obs_intercept) result(res)
        !! Kalman-smoother path, avoiding quadratic history-sized covariance.
        !! Storage O(nobs*(k_states**2+k_states*nrevisions) + nupdates**2).
        !! Requires observation-noise covariance diagonal at every period.
        real(dp), intent(in) :: previous(:,:)               !! (nobs,k_endog)
        real(dp), intent(in) :: updated(:,:)                !! (nobs,k_endog)
        integer, intent(in) :: impact_times(:)              !! 1-based requested dates
        real(dp), intent(in) :: design(:,:,:)               !! Time-varying design
        real(dp), intent(in) :: transition(:,:,:)           !! Time-varying transition
        real(dp), intent(in) :: state_cov(:,:,:)            !! State innovation covariance
        real(dp), intent(in) :: obs_cov(:,:,:)              !! Observation covariance
        real(dp), intent(in) :: initial_mean(:)             !! Predicted first state
        real(dp), intent(in) :: initial_covariance(:,:)     !! Predicted first covariance
        integer, intent(in), optional :: impact_variables(:) !! Variable selection
        real(dp), intent(in), optional :: state_intercept(:,:) !! State drift by step
        real(dp), intent(in), optional :: obs_intercept(:,:) !! Observation intercept by period
        type(statespace_news_results) :: res
        res=statespace_news_from_time_varying_system(previous,updated,impact_times, &
            design,transition,state_cov,obs_cov,initial_mean,initial_covariance, &
            impact_variables,state_intercept,obs_intercept,method='kalman')
    end function statespace_news_kalman

    function news_dense(previous,updated,impact_times,z,tmat,q,h,m0,p0,vars,c,d) result(res)
        !! Unconditional Gaussian observation covariance; exact fallback for
        !! correlated measurement errors and an independent regression oracle.
        real(dp), intent(in) :: previous(:,:)             !! Old observations
        real(dp), intent(in) :: updated(:,:)              !! Revised observations
        integer, intent(in) :: impact_times(:)            !! Dates
        real(dp), intent(in) :: z(:,:,:)                  !! Observation matrices
        real(dp), intent(in) :: tmat(:,:,:)               !! Transition matrices
        real(dp), intent(in) :: q(:,:,:)                  !! State noise
        real(dp), intent(in) :: h(:,:,:)                  !! Measurement noise
        real(dp), intent(in) :: m0(:)                     !! First predicted state
        real(dp), intent(in) :: p0(:,:)                   !! First predicted covariance
        integer, intent(in), optional :: vars(:)          !! Variable selection
        real(dp), intent(in), optional :: c(:,:)          !! State drift
        real(dp), intent(in), optional :: d(:,:)          !! Observation intercept
        type(statespace_news_results) :: res
        real(dp), allocatable :: am(:,:),ap(:,:,:,:),mu(:,:),joint(:,:),block(:,:)
        integer :: nt,nv,ns,s,t,step,step_s
        nt=size(previous,1);nv=size(previous,2);ns=size(m0)
        allocate(am(ns,nt),ap(ns,ns,nt,nt),mu(nt,nv),joint(nt*nv,nt*nv))
        am(:,1)=m0;ap(:,:,1,1)=p0
        do t=2,nt
            step=min(t-1,size(tmat,3))
            am(:,t)=matmul(tmat(:,:,step),am(:,t-1))
            if (present(c)) am(:,t)=am(:,t)+c(:,min(t-1,size(c,2)))
            ap(:,:,t,t)=matmul(matmul(tmat(:,:,step),ap(:,:,t-1,t-1)), &
                transpose(tmat(:,:,step)))+q(:,:,min(t-1,size(q,3)))
            do s=1,t-1
                ap(:,:,t,s)=matmul(tmat(:,:,step),ap(:,:,t-1,s))
                ap(:,:,s,t)=transpose(ap(:,:,t,s))
            end do
        end do
        do t=1,nt
            step=min(t,size(z,3))
            mu(t,:)=matmul(z(:,:,step),am(:,t))
            if (present(d)) mu(t,:)=mu(t,:)+d(:,min(t,size(d,2)))
            do s=1,nt
                step_s=min(s,size(z,3))
                block=matmul(matmul(z(:,:,step),ap(:,:,t,s)),transpose(z(:,:,step_s)))
                if (s==t) block=block+h(:,:,min(t,size(h,3)))
                joint((t-1)*nv+1:t*nv,(s-1)*nv+1:s*nv)=block
            end do
        end do
        res=statespace_news(previous,updated,mu,joint,impact_times,vars, &
            measurement_covariances=h)
    end function news_dense

    function news_smoother(previous,updated,impact_times,z,tmat,q,h,m0,p0,vars,c,d) result(res)
        !! Kalman-filter / Rauch-Tung-Striebel-smoother news decomposition.
        !! Only retains state moment arrays, update-to-update and target-to-
        !! update covariances. No dense (nobs*k_endog)**2 array is needed.
        real(dp), intent(in) :: previous(:,:)             !! Old observations
        real(dp), intent(in) :: updated(:,:)              !! Revised observations
        integer, intent(in) :: impact_times(:)            !! Impact times
        real(dp), intent(in) :: z(:,:,:)                  !! Observation matrices
        real(dp), intent(in) :: tmat(:,:,:)               !! Transition matrices
        real(dp), intent(in) :: q(:,:,:)                  !! State covariance
        real(dp), intent(in) :: h(:,:,:)                  !! Measurement covariance (diagonal)
        real(dp), intent(in) :: m0(:)                     !! Initial state mean
        real(dp), intent(in) :: p0(:,:)                   !! Initial state covariance
        integer, intent(in), optional :: vars(:)          !! Variable selection
        real(dp), intent(in), optional :: c(:,:)          !! State intercept
        real(dp), intent(in), optional :: d(:,:)          !! Observation intercept
        type(statespace_news_results) :: res
        real(dp), allocatable :: mp(:,:),mf(:,:),ms(:,:),pp(:,:,:),pf(:,:,:),ps(:,:,:)
        real(dp), allocatable :: gain(:,:,:),jgain(:,:,:),dmp(:,:,:),dmf(:,:,:),dms(:,:,:)
        real(dp), allocatable :: zz(:,:),hh(:,:),s(:,:),rhs(:,:),sol(:,:),kk(:,:),a(:,:),innov(:)
        real(dp), allocatable :: news_cov(:,:),cross(:,:),covar(:,:),z0(:),z1(:),weights_t(:,:)
        integer, allocatable :: observed(:)
        integer :: nt,nv,ns,ni,nu,nr,t,j,k,i,u,v,r,idx,nobs,ntstep
        logical :: ok
        nt=size(previous,1);nv=size(previous,2);ns=size(m0)
        call initialise_news(previous,updated,impact_times,vars,res)
        ni=res%nimpacts;nu=res%nupdates;nr=res%nrevisions
        allocate(mp(ns,nt),mf(ns,nt),ms(ns,nt),pp(ns,ns,nt),pf(ns,ns,nt), &
            ps(ns,ns,nt),gain(ns,nv,nt),jgain(ns,ns,max(0,nt-1)))
        gain=0.0_dp
        mp(:,1)=m0;pp(:,:,1)=p0
        do t=1,nt
            ntstep=min(t,size(z,3))
            nobs=count(ieee_is_finite(previous(t,:)))
            if (nobs>0) then
                observed=pack([(j,j=1,nv)],ieee_is_finite(previous(t,:)))
                zz=z(observed,:,ntstep)
                hh=h(observed,observed,min(t,size(h,3)))
                s=matmul(matmul(zz,pp(:,:,t)),transpose(zz))+hh
                rhs=matmul(pp(:,:,t),transpose(zz))
                call solve_spd_tv(s,transpose(rhs),sol,ok)
                res%message='Kalman innovation covariance is singular or not positive definite'
                if (.not.ok) return
                kk=transpose(sol)
                gain(:,observed,t)=kk
                innov=previous(t,observed)-matmul(zz,mp(:,t))
                if (present(d)) innov=innov-d(observed,min(t,size(d,2)))
                mf(:,t)=mp(:,t)+matmul(kk,innov)
                a=identity(ns)-matmul(kk,zz)
                pf(:,:,t)=matmul(matmul(a,pp(:,:,t)),transpose(a))+ &
                    matmul(matmul(kk,hh),transpose(kk))
                pf(:,:,t)=0.5_dp*(pf(:,:,t)+transpose(pf(:,:,t)))
            else
                mf(:,t)=mp(:,t);pf(:,:,t)=pp(:,:,t)
            end if
            if (t<nt) then
                ntstep=min(t,size(tmat,3))
                mp(:,t+1)=matmul(tmat(:,:,ntstep),mf(:,t))
                if (present(c)) mp(:,t+1)=mp(:,t+1)+c(:,min(t,size(c,2)))
                pp(:,:,t+1)=matmul(matmul(tmat(:,:,ntstep),pf(:,:,t)), &
                    transpose(tmat(:,:,ntstep)))+q(:,:,min(t,size(q,3)))
                pp(:,:,t+1)=0.5_dp*(pp(:,:,t+1)+transpose(pp(:,:,t+1)))
            end if
        end do
        ms(:,nt)=mf(:,nt);ps(:,:,nt)=pf(:,:,nt)
        do t=nt-1,1,-1
            ntstep=min(t,size(tmat,3))
            rhs=matmul(pf(:,:,t),transpose(tmat(:,:,ntstep)))
            call solve_spd_tv(pp(:,:,t+1),transpose(rhs),sol,ok)
            res%message='Predicted state covariance is singular or not positive definite'
            if (.not.ok) return
            jgain(:,:,t)=transpose(sol)
            ms(:,t)=mf(:,t)+matmul(jgain(:,:,t),ms(:,t+1)-mp(:,t+1))
            ps(:,:,t)=pf(:,:,t)+matmul(matmul(jgain(:,:,t), &
                ps(:,:,t+1)-pp(:,:,t+1)),transpose(jgain(:,:,t)))
            ps(:,:,t)=0.5_dp*(ps(:,:,t)+transpose(ps(:,:,t)))
        end do
        ! Linear response to each revised old observation: reuse Kalman gains
        ! and RTS smoother gains instead of one separate smoother per revision.
        allocate(dmp(ns,nr,nt),dmf(ns,nr,nt),dms(ns,nr,nt))
        dmp=0.0_dp;dmf=0.0_dp;dms=0.0_dp
        if (nr>0) then
            do t=1,nt
                if (t>1) then
                    ntstep=min(t-1,size(tmat,3))
                    dmp(:,:,t)=matmul(tmat(:,:,ntstep),dmf(:,:,t-1))
                end if
                ntstep=min(t,size(z,3))
                zz=z(:,:,ntstep)
                dmf(:,:,t)=dmp(:,:,t)-matmul(gain(:,:,t),matmul(zz,dmp(:,:,t)))
                do r=1,nr
                    if (res%revision_time(r)==t) then
                        dmf(:,r,t)=dmf(:,r,t)+gain(:,res%revision_variable(r),t)
                    end if
                end do
            end do
            dms(:,:,nt)=dmf(:,:,nt)
            do t=nt-1,1,-1
                dms(:,:,t)=dmf(:,:,t)+matmul(jgain(:,:,t), &
                    dms(:,:,t+1)-dmp(:,:,t+1))
            end do
        end if
        res%revision_weights=0.0_dp
        do i=1,ni
            t=res%impact_time(i);j=res%impact_variable(i)
            ntstep=min(t,size(z,3))
            z0=z(j,:,ntstep)
            res%prev_estimates(i)=dot_product(z0,ms(:,t))
            if (present(d)) res%prev_estimates(i)=res%prev_estimates(i)+d(j,min(t,size(d,2)))
            if (nr>0) res%revision_weights(i,:)=matmul(z0,dms(:,:,t))
        end do
        res%revision_detail_impacts=spread(res%revisions,1,ni)*res%revision_weights
        res%revision_impacts=matmul(res%revision_weights,res%revisions)
        res%revised_estimates=res%prev_estimates+res%revision_impacts
        do u=1,nu
            t=res%update_time(u);j=res%update_variable(u)
            ntstep=min(t,size(z,3))
            z0=z(j,:,ntstep)
            res%update_forecasts(u)=dot_product(z0,ms(:,t))
            if (present(d)) res%update_forecasts(u)=res%update_forecasts(u)+d(j,min(t,size(d,2)))
            if (nr>0) res%update_forecasts(u)=res%update_forecasts(u)+ &
                dot_product(matmul(z0,dms(:,:,t)),res%revisions)
        end do
        res%news=res%updates-res%update_forecasts
        res%news_weights=0.0_dp;res%update_impacts=0.0_dp
        if (nu>0) then
            allocate(news_cov(nu,nu),cross(ni,nu))
            do u=1,nu
                t=res%update_time(u);j=res%update_variable(u)
                ntstep=min(t,size(z,3))
            z0=z(j,:,ntstep)
                do v=1,nu
                    k=res%update_time(v);idx=res%update_variable(v)
                    z1=z(idx,:,min(k,size(z,3)))
                    covar=smoothed_cross(t,k,jgain,ps)
                    news_cov(u,v)=dot_product(z0,matmul(covar,z1))
                    if (t==k) news_cov(u,v)=news_cov(u,v)+h(j,idx,min(t,size(h,3)))
                end do
                do i=1,ni
                    k=res%impact_time(i);idx=res%impact_variable(i)
                    z1=z(idx,:,min(k,size(z,3)))
                    covar=smoothed_cross(k,t,jgain,ps)
                    cross(i,u)=dot_product(z1,matmul(covar,z0))
                end do
            end do
            news_cov=0.5_dp*(news_cov+transpose(news_cov))
            call solve_spd_tv(news_cov,transpose(cross),weights_t,ok)
            res%message='Conditional news covariance is singular or not positive definite'
            if (.not.ok) return
            res%news_weights=transpose(weights_t)
            res%update_impacts=matmul(res%news_weights,res%news)
        end if
        res%news_detail_impacts=spread(res%news,1,ni)*res%news_weights
        res%new_estimates=res%revised_estimates+res%update_impacts
        res%total_impacts=res%new_estimates-res%prev_estimates
        res%status=0
        res%message='OK'
    end function news_smoother

    subroutine initialise_news(previous,updated,times,vars,res)
        real(dp), intent(in) :: previous(:,:) !! Old data
        real(dp), intent(in) :: updated(:,:) !! New data
        integer, intent(in) :: times(:)      !! Requested times
        integer, intent(in), optional :: vars(:) !! Requested variables
        type(statespace_news_results), intent(inout) :: res !! Result to initialize
        integer :: nt,nv,ni,nu,nr,t,j,k,u,r,i
        nt=size(previous,1);nv=size(previous,2)
        nu=count(ieee_is_nan(previous).and.ieee_is_finite(updated))
        nr=count(ieee_is_finite(previous).and.ieee_is_finite(updated).and.previous/=updated)
        ni=size(times)*nv
        if (present(vars)) ni=size(times)
        res%nupdates=nu;res%nrevisions=nr;res%nimpacts=ni
        allocate(res%update_time(nu),res%update_variable(nu),res%revision_time(nr), &
            res%revision_variable(nr),res%updates(nu),res%revisions(nr), &
            res%impact_time(ni),res%impact_variable(ni), &
            res%update_forecasts(nu),res%news(nu),res%prev_estimates(ni), &
            res%revised_estimates(ni),res%new_estimates(ni), &
            res%revision_impacts(ni),res%update_impacts(ni),res%total_impacts(ni), &
            res%news_weights(ni,nu),res%revision_weights(ni,nr), &
            res%news_detail_impacts(ni,nu),res%revision_detail_impacts(ni,nr))
        u=0;r=0;i=0
        do t=1,nt
            do j=1,nv
                if (ieee_is_finite(previous(t,j))) then
                    if (updated(t,j)/=previous(t,j)) then
                        r=r+1
                        res%revision_time(r)=t;res%revision_variable(r)=j
                        res%revisions(r)=updated(t,j)-previous(t,j)
                    end if
                else if (ieee_is_finite(updated(t,j))) then
                    u=u+1
                    res%update_time(u)=t;res%update_variable(u)=j
                    res%updates(u)=updated(t,j)
                end if
            end do
        end do
        do k=1,size(times)
            if (present(vars)) then
                i=i+1;res%impact_time(i)=times(k);res%impact_variable(i)=vars(k)
            else
                do j=1,nv
                    i=i+1;res%impact_time(i)=times(k);res%impact_variable(i)=j
                end do
            end if
        end do
    end subroutine initialise_news

    function smoothed_cross(t,s,jgain,ps) result(c)
        !! Smoothed covariance Cov(alpha(t),alpha(s) | old observations).
        integer, intent(in) :: t                   !! First 1-based time
        integer, intent(in) :: s                   !! Second 1-based time
        real(dp), intent(in) :: jgain(:,:,:)      !! RTS smoother gains (ns,ns,nt-1)
        real(dp), intent(in) :: ps(:,:,:)         !! Smoothed marginal covariances
        real(dp), allocatable :: c(:,:)          !! Covariance
        integer :: lo,hi,k
        lo=min(t,s);hi=max(t,s)
        c=ps(:,:,hi)
        do k=hi-1,lo,-1
            c=matmul(jgain(:,:,k),c)
        end do
        if (t>s) c=transpose(c)
    end function smoothed_cross

    function identity(n) result(a)
        integer, intent(in) :: n       !! Matrix dimension
        real(dp) :: a(n,n)            !! Identity matrix
        integer :: i
        a=0.0_dp
        do i=1,n
            a(i,i)=1.0_dp
        end do
    end function identity

    logical function valid_periods(n,nt)
        integer, intent(in) :: n   !! Slice count
        integer, intent(in) :: nt  !! Number of periods
        valid_periods=(n==1.or.n==nt)
    end function valid_periods

    logical function valid_transitions(n,nt)
        integer, intent(in) :: n   !! Slice count
        integer, intent(in) :: nt  !! Number of periods
        valid_transitions=(n==1.or.n==max(1,nt-1).or.n==nt)
    end function valid_transitions

    logical function symmetric_matrix(a)
        real(dp), intent(in) :: a(:,:) !! Matrix to check
        symmetric_matrix=maxval(abs(a-transpose(a)))<= &
            2.0e-10_dp*max(1.0_dp,maxval(abs(a)))
    end function symmetric_matrix

    subroutine solve_spd_tv(a,b,x,ok)
        !! Cholesky solve A X = B, portable; no system LAPACK dependency.
        real(dp), intent(in) :: a(:,:)              !! SPD coefficient matrix
        real(dp), intent(in) :: b(:,:)              !! Right-hand sides
        real(dp), allocatable, intent(out) :: x(:,:) !! Solution (n,nrhs)
        logical, intent(out) :: ok                  !! True if factorization succeeds
        real(dp), allocatable :: l(:,:),v(:,:)
        real(dp) :: diagv,scale
        integer :: n,nrhs,i,j,k
        n=size(a,1);nrhs=size(b,2)
        ok=.false.
        if (size(a,2)/=n.or.size(b,1)/=n) return
        allocate(l(n,n),v(n,nrhs),x(n,nrhs))
        l=0.0_dp;v=b;x=0.0_dp
        if (n==0) then
            ok=.true.
            return
        end if
        scale=maxval(abs(a))
        do i=1,n
            diagv=a(i,i)-dot_product(l(i,1:i-1),l(i,1:i-1))
            if (.not.ieee_is_finite(diagv).or.diagv<=1.0e-14_dp*scale) return
            l(i,i)=sqrt(diagv)
            do j=i+1,n
                l(j,i)=(a(j,i)-dot_product(l(j,1:i-1),l(i,1:i-1)))/l(i,i)
            end do
        end do
        do i=1,n
            do k=1,nrhs
                v(i,k)=(v(i,k)-dot_product(l(i,1:i-1),v(1:i-1,k)))/l(i,i)
            end do
        end do
        do i=n,1,-1
            do k=1,nrhs
                x(i,k)=(v(i,k)-dot_product(l(i+1:n,i),x(i+1:n,k)))/l(i,i)
            end do
        end do
        ok=.true.
    end subroutine solve_spd_tv
end module statsmodels_news_timevarying
