! SPDX-License-Identifier: MIT
! Fixed-parameter Gaussian data-release news and revision decomposition.
! Corresponds to the core Gaussian news calculation of
! statsmodels.tsa.statespace.news and KalmanSmoother.news.
module statsmodels_news
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels_dynamic_factor_mq, only : dynamic_factor_mq_results
    implicit none
    private
    integer, parameter :: dp = real64
    public :: statespace_news, statespace_news_from_system, dynamic_factor_mq_news
    public :: statespace_news_results

    type :: statespace_news_results
        !! News decomposition at fixed Gaussian state-space parameters.
        integer :: status = 1                        !! Zero on success
        character(len=240) :: message = 'Not computed' !! Diagnostic on failure
        integer :: nupdates = 0                      !! Number of newly available observations
        integer :: nrevisions = 0                    !! Number of revised observations
        integer :: nimpacts = 0                      !! Number of requested impact cells
        integer, allocatable :: update_time(:)       !! 1-based observation indices of news
        integer, allocatable :: update_variable(:)   !! 1-based variables of news
        integer, allocatable :: revision_time(:)     !! 1-based observation indices of revisions
        integer, allocatable :: revision_variable(:) !! 1-based variables of revisions
        integer, allocatable :: impact_time(:)       !! 1-based requested impact dates
        integer, allocatable :: impact_variable(:)   !! 1-based requested variables
        real(dp), allocatable :: updates(:)          !! Actual new values
        real(dp), allocatable :: update_forecasts(:) !! E[new value | revised old data]
        real(dp), allocatable :: news(:)             !! updates - update_forecasts
        real(dp), allocatable :: revisions(:)        !! revised - old value
        real(dp), allocatable :: news_weights(:,:)   !! (nimpacts,nupdates)
        real(dp), allocatable :: revision_weights(:,:) !! (nimpacts,nrevisions)
        real(dp), allocatable :: news_detail_impacts(:,:) !! weight * surprise
        real(dp), allocatable :: revision_detail_impacts(:,:) !! weight * revision
        real(dp), allocatable :: prev_estimates(:)   !! E[impact | old observations]
        real(dp), allocatable :: revised_estimates(:) !! E[impact | revised old observations]
        real(dp), allocatable :: new_estimates(:)    !! E[impact | all updated observations]
        real(dp), allocatable :: revision_impacts(:) !! Sum of revision contributions
        real(dp), allocatable :: update_impacts(:)   !! Sum of news contributions
        real(dp), allocatable :: total_impacts(:)    !! new_estimates - prev_estimates
    end type statespace_news_results

contains

    function statespace_news(previous, updated, prior_mean, prior_covariance, impact_times, impact_variables, &
        measurement_covariance,measurement_covariances) result(res)
        !! Decompose the effects of newly observed and revised Gaussian data.
        !! The covariance is the *unconditional* joint covariance of observations,
        !! flattened in time-major order: (t-1)*k_endog + variable.
        !! NaN marks missing values.  Previously observed entries cannot disappear.
        !! This computes conditional signal estimates, including observation noise.
        real(dp), intent(in) :: previous(:,:)       !! (nobs,k_endog), old data with NaNs
        real(dp), intent(in) :: updated(:,:)        !! (nobs,k_endog), new data with NaNs
        real(dp), intent(in) :: prior_mean(:,:)     !! (nobs,k_endog), unconditional mean
        real(dp), intent(in) :: prior_covariance(:,:) !! (nobs*k_endog,nobs*k_endog)
        integer, intent(in) :: impact_times(:)      !! 1-based requested dates
        integer, intent(in), optional :: impact_variables(:) !! One variable per date, or all if absent
        real(dp), intent(in), optional :: measurement_covariance(:,:) !! (k_endog,k_endog) constant H for signal
        real(dp), intent(in), optional :: measurement_covariances(:,:,:) !! H(:,:,time), varying H for signal
        type(statespace_news_results) :: res          !! Decomposition and diagnostics
        integer :: nt,nv,n,io,iu,ir,ni,i,t,j,idx,k,ng, nr, nold
        integer, allocatable :: old_indices(:),news_indices(:),rev_indices(:),impact_indices(:)
        real(dp), allocatable :: coo(:,:),inverse_oo(:,:),rhs(:,:),s(:,:),meanflat(:)
        real(dp), allocatable :: old_diff(:),revised_diff(:),cn(:,:),wtemp(:,:),cross(:,:)
        real(dp) :: tolerance, sym_error
        logical :: ok

        nt=size(previous,1)
        nv=size(previous,2)
        n=nt*nv
        res%message='Invalid previous, updated, mean, or covariance dimensions'
        if (nt<1.or.nv<1.or.size(updated,1)/=nt.or.size(updated,2)/=nv.or. &
            size(prior_mean,1)/=nt.or.size(prior_mean,2)/=nv.or. &
            size(prior_covariance,1)/=n.or.size(prior_covariance,2)/=n) return
        res%message='Invalid impact dates or variable selection'
        if (size(impact_times)<1) return
        if (any(impact_times<1).or.any(impact_times>nt)) return
        if (present(impact_variables)) then
            if (size(impact_variables)/=size(impact_times)) return
            if (any(impact_variables<1).or.any(impact_variables>nv)) return
            ni=size(impact_times)
        else
            ni=size(impact_times)*nv
        end if
        if (present(measurement_covariance)) then
            res%message='Measurement covariance must be finite and (k_endog,k_endog)'
            if (any(shape(measurement_covariance)/=[nv,nv])) return
            if (.not.all(ieee_is_finite(measurement_covariance))) return
            if (.not.is_symmetric(measurement_covariance)) return
        end if
        if (present(measurement_covariances)) then
            res%message='Time-varying measurement covariance must have shape (k_endog,k_endog,1 or nobs)'
            if (present(measurement_covariance)) return
            if (size(measurement_covariances,1)/=nv.or.size(measurement_covariances,2)/=nv) return
            if (size(measurement_covariances,3)/=1.and.size(measurement_covariances,3)/=nt) return
            if (.not.all(ieee_is_finite(measurement_covariances))) return
            do t=1,size(measurement_covariances,3)
                if (.not.is_symmetric(measurement_covariances(:,:,t))) return
            end do
        end if
        res%message='Data must consist of finite observations or NaN (not infinity)'
        if (any(.not.ieee_is_finite(previous).and..not.ieee_is_nan(previous))) return
        if (any(.not.ieee_is_finite(updated).and..not.ieee_is_nan(updated))) return
        res%message='Prior mean and covariance must be finite'
        if (.not.all(ieee_is_finite(prior_mean)).or..not.all(ieee_is_finite(prior_covariance))) return
        res%message='Prior covariance must be symmetric'
        tolerance=2.0e-10_dp*max(1.0_dp,maxval(abs(prior_covariance)))
        sym_error=maxval(abs(prior_covariance-transpose(prior_covariance)))
        if (sym_error>tolerance) return
        res%message='Previously available observations cannot become missing'
        if (any(ieee_is_finite(previous).and.ieee_is_nan(updated))) return

        nold=count(ieee_is_finite(previous))
        ng=count(ieee_is_nan(previous).and.ieee_is_finite(updated))
        nr=count(ieee_is_finite(previous).and.ieee_is_finite(updated).and.previous/=updated)
        res%nupdates=ng
        res%nrevisions=nr
        res%nimpacts=ni
        allocate(old_indices(nold),news_indices(ng),rev_indices(nr),impact_indices(ni))
        allocate(res%update_time(ng),res%update_variable(ng), &
            res%revision_time(nr),res%revision_variable(nr), &
            res%impact_time(ni),res%impact_variable(ni), &
            res%updates(ng),res%update_forecasts(ng),res%news(ng),res%revisions(nr), &
            res%prev_estimates(ni),res%revised_estimates(ni),res%new_estimates(ni), &
            res%revision_impacts(ni),res%update_impacts(ni),res%total_impacts(ni), &
            res%news_weights(ni,ng),res%revision_weights(ni,nr), &
            res%news_detail_impacts(ni,ng),res%revision_detail_impacts(ni,nr), &
            meanflat(n),old_diff(nold),revised_diff(nold),cross(ni,n))
        io=0; iu=0; ir=0
        do t=1,nt
            do j=1,nv
                idx=(t-1)*nv+j
                meanflat(idx)=prior_mean(t,j)
                if (ieee_is_finite(previous(t,j))) then
                    io=io+1
                    old_indices(io)=idx
                    old_diff(io)=previous(t,j)-prior_mean(t,j)
                    revised_diff(io)=0.0_dp
                    if (updated(t,j)/=previous(t,j)) then
                        ir=ir+1
                        rev_indices(ir)=idx
                        res%revision_time(ir)=t
                        res%revision_variable(ir)=j
                        res%revisions(ir)=updated(t,j)-previous(t,j)
                        revised_diff(io)=res%revisions(ir)
                    end if
                else if (ieee_is_finite(updated(t,j))) then
                    iu=iu+1
                    news_indices(iu)=idx
                    res%update_time(iu)=t
                    res%update_variable(iu)=j
                    res%updates(iu)=updated(t,j)
                end if
            end do
        end do
        idx=0
        do t=1,size(impact_times)
            if (present(impact_variables)) then
                idx=idx+1
                res%impact_time(idx)=impact_times(t)
                res%impact_variable(idx)=impact_variables(t)
                impact_indices(idx)=(impact_times(t)-1)*nv+impact_variables(t)
            else
                do j=1,nv
                    idx=idx+1
                    res%impact_time(idx)=impact_times(t)
                    res%impact_variable(idx)=j
                    impact_indices(idx)=(impact_times(t)-1)*nv+j
                end do
            end if
        end do

        ! Statsmodels reports smoothed signals (Z*alpha + intercept), not
        ! the random observation including measurement noise.  Subtract the
        ! same-period measurement-noise covariance in Cov(signal, observed).
        ! If H is absent, the caller requests impacts on observed Y itself.
        cross=prior_covariance(impact_indices,:)
        if (present(measurement_covariance)) then
            do i=1,ni
                t=res%impact_time(i)
                j=res%impact_variable(i)
                cross(i,(t-1)*nv+1:t*nv)=cross(i,(t-1)*nv+1:t*nv)-measurement_covariance(j,:)
            end do
        end if
        if (present(measurement_covariances)) then
            do i=1,ni
                t=res%impact_time(i)
                j=res%impact_variable(i)
                cross(i,(t-1)*nv+1:t*nv)=cross(i,(t-1)*nv+1:t*nv)- &
                    measurement_covariances(j,:,min(t,size(measurement_covariances,3)))
            end do
        end if

        ! Conditioning on the original observations.  Compute the inverse of the
        ! observed covariance via a Cholesky solve; avoid explicit inversion of
        ! the large unconditional covariance matrix.
        allocate(inverse_oo(nold,nold))
        if (nold>0) then
            coo=prior_covariance(old_indices,old_indices)
            allocate(rhs(nold,nold))
            rhs=0.0_dp
            do i=1,nold
                rhs(i,i)=1.0_dp
            end do
            call solve_spd(coo,rhs,inverse_oo,ok)
            res%message='The old-observation covariance is singular or not positive definite'
            if (.not.ok) return
        end if
        res%prev_estimates=meanflat(impact_indices)
        res%revised_estimates=res%prev_estimates
        res%revision_weights=0.0_dp
        if (nold>0) then
            res%prev_estimates=res%prev_estimates+ &
                matmul(cross(:,old_indices),matmul(inverse_oo,old_diff))
            res%revised_estimates=res%prev_estimates+ &
                matmul(cross(:,old_indices),matmul(inverse_oo,revised_diff))
            do i=1,nr
                idx=find_index(old_indices,rev_indices(i))
                res%revision_weights(:,i)=matmul(cross(:,old_indices),inverse_oo(:,idx))
            end do
        end if
        res%revision_detail_impacts=spread(res%revisions,1,ni)*res%revision_weights
        res%revision_impacts=res%revised_estimates-res%prev_estimates

        ! Construct the joint *conditional* innovations for all new data;
        ! the news are forecast errors conditional on the revised old data.
        res%update_forecasts=meanflat(news_indices)
        if (ng>0 .and. nold>0) then
            res%update_forecasts=res%update_forecasts+ &
                matmul(prior_covariance(news_indices,old_indices), &
                matmul(inverse_oo,old_diff+revised_diff))
        end if
        res%news=res%updates-res%update_forecasts
        res%news_weights=0.0_dp
        res%update_impacts=0.0_dp
        if (ng>0) then
            cn=prior_covariance(news_indices,news_indices)
            wtemp=cross(:,news_indices)
            if (nold>0) then
                cn=cn-matmul(prior_covariance(news_indices,old_indices), &
                    matmul(inverse_oo,prior_covariance(old_indices,news_indices)))
                wtemp=wtemp-matmul(cross(:,old_indices), &
                    matmul(inverse_oo,prior_covariance(old_indices,news_indices)))
            end if
            cn=0.5_dp*(cn+transpose(cn))
            call solve_spd(cn,transpose(wtemp),s,ok)
            res%message='Conditional covariance of newly observed data is singular or not positive definite'
            if (.not.ok) return
            res%news_weights=transpose(s)
            res%update_impacts=matmul(res%news_weights,res%news)
        end if
        res%news_detail_impacts=spread(res%news,1,ni)*res%news_weights
        res%new_estimates=res%revised_estimates+res%update_impacts
        res%total_impacts=res%new_estimates-res%prev_estimates
        res%status=0
        res%message='OK'
    end function statespace_news

    function statespace_news_from_system(previous,updated,impact_times,design,transition, &
        state_cov,obs_cov,initial_mean,initial_covariance,impact_variables, &
        state_intercept,obs_intercept) result(res)
        !! Build joint observation moments from a time-invariant linear Gaussian
        !! state-space system, then decompose news and revisions at fixed parameters.
        !! alpha(1) ~ N(initial_mean, initial_covariance)
        !! alpha(t) = transition*alpha(t-1) + state_intercept + noise(t), t >= 2
        !! y(t) = design*alpha(t) + obs_intercept + eps(t)
        real(dp), intent(in) :: previous(:,:)            !! Old (time,variable) observations
        real(dp), intent(in) :: updated(:,:)             !! New (time,variable) observations
        integer, intent(in) :: impact_times(:)           !! 1-based dates of interest
        real(dp), intent(in) :: design(:,:)              !! (k_endog,k_states)
        real(dp), intent(in) :: transition(:,:)          !! (k_states,k_states)
        real(dp), intent(in) :: state_cov(:,:)           !! (k_states,k_states) Q
        real(dp), intent(in) :: obs_cov(:,:)             !! (k_endog,k_endog) H
        real(dp), intent(in) :: initial_mean(:)          !! (k_states), predicted state at t=1
        real(dp), intent(in) :: initial_covariance(:,:)  !! (k_states,k_states), at t=1
        integer, intent(in), optional :: impact_variables(:) !! Per-date variable, if supplied
        real(dp), intent(in), optional :: state_intercept(:) !! (k_states) additive state drift
        real(dp), intent(in), optional :: obs_intercept(:) !! (k_endog) additive observation mean
        type(statespace_news_results) :: res
        real(dp), allocatable :: state_mean(:,:),state_covar(:,:,:,:),obs_mean(:,:),obs_joint(:,:)
        real(dp), allocatable :: drift(:),offset(:),block(:,:)
        integer :: nt,nv,ns,t,s
        res%message='Invalid state-space system dimensions'
        nt=size(previous,1);nv=size(previous,2);ns=size(initial_mean)
        if (nt<1.or.nv<1.or.ns<1) return
        if (any(shape(updated)/=[nt,nv])) return
        if (any(shape(design)/=[nv,ns]).or.any(shape(transition)/=[ns,ns]).or. &
            any(shape(state_cov)/=[ns,ns]).or.any(shape(obs_cov)/=[nv,nv]).or. &
            any(shape(initial_covariance)/=[ns,ns])) return
        if (present(state_intercept)) then
            if (size(state_intercept)/=ns) return
        end if
        if (present(obs_intercept)) then
            if (size(obs_intercept)/=nv) return
        end if
        res%message='State-space system matrices and intercepts must be finite'
        if (.not.all(ieee_is_finite(design)).or..not.all(ieee_is_finite(transition)).or. &
            .not.all(ieee_is_finite(state_cov)).or..not.all(ieee_is_finite(obs_cov)).or. &
            .not.all(ieee_is_finite(initial_mean)).or..not.all(ieee_is_finite(initial_covariance))) return
        if (present(state_intercept)) then
            if (.not.all(ieee_is_finite(state_intercept))) return
        end if
        if (present(obs_intercept)) then
            if (.not.all(ieee_is_finite(obs_intercept))) return
        end if
        res%message='State covariance, observation covariance and initial covariance must be symmetric'
        if (.not.is_symmetric(state_cov).or..not.is_symmetric(obs_cov).or. &
            .not.is_symmetric(initial_covariance)) return
        allocate(state_mean(ns,nt),state_covar(ns,ns,nt,nt), &
            obs_mean(nt,nv),obs_joint(nt*nv,nt*nv),drift(ns),offset(nv))
        drift=0.0_dp;offset=0.0_dp
        if (present(state_intercept)) drift=state_intercept
        if (present(obs_intercept)) offset=obs_intercept
        state_mean(:,1)=initial_mean
        state_covar(:,:,1,1)=initial_covariance
        do t=2,nt
            state_mean(:,t)=matmul(transition,state_mean(:,t-1))+drift
            state_covar(:,:,t,t)=matmul(matmul(transition,state_covar(:,:,t-1,t-1)), &
                transpose(transition))+state_cov
            do s=1,t-1
                state_covar(:,:,t,s)=matmul(transition,state_covar(:,:,t-1,s))
                state_covar(:,:,s,t)=transpose(state_covar(:,:,t,s))
            end do
        end do
        do t=1,nt
            obs_mean(t,:)=matmul(design,state_mean(:,t))+offset
            do s=1,nt
                block=matmul(matmul(design,state_covar(:,:,t,s)),transpose(design))
                if (t==s) block=block+obs_cov
                obs_joint((t-1)*nv+1:t*nv,(s-1)*nv+1:s*nv)=block
            end do
        end do
        res=statespace_news(previous,updated,obs_mean,obs_joint,impact_times,impact_variables, &
            measurement_covariance=obs_cov)
    end function statespace_news_from_system

    function dynamic_factor_mq_news(fit,previous,updated,impact_times,impact_variables) result(res)
        !! Decompose a data release for a fitted, fixed-parameter DynamicFactorMQ.
        !! The model matrices and t=1 predicted state moments are read from fit.
        !! Parameters are held fixed: no EM re-estimation after new observations.
        type(dynamic_factor_mq_results), intent(in) :: fit !! Successfully fitted MQ model
        real(dp), intent(in) :: previous(:,:)             !! Old monthly-grid observations; NaN missing
        real(dp), intent(in) :: updated(:,:)              !! New monthly-grid observations; NaN missing
        integer, intent(in) :: impact_times(:)            !! 1-based monthly time positions
        integer, intent(in), optional :: impact_variables(:) !! 1-based series selection per date
        type(statespace_news_results) :: res               !! Decomposition and diagnostics
        res%message='A successfully fitted DynamicFactorMQ model is required'
        if (fit%status/=0) return
        res%message='Missing DynamicFactorMQ state-space matrices or initial moments'
        if (.not.allocated(fit%design).or..not.allocated(fit%transition).or. &
            .not.allocated(fit%state_noise).or..not.allocated(fit%obs_noise).or. &
            .not.allocated(fit%predicted_state).or..not.allocated(fit%predicted_cov)) return
        if (size(fit%predicted_state,2)<1.or.size(fit%predicted_cov,3)<1) return
        res=statespace_news_from_system(previous,updated,impact_times, &
            fit%design,fit%transition,fit%state_noise,fit%obs_noise, &
            fit%predicted_state(:,1),fit%predicted_cov(:,:,1),impact_variables)
    end function dynamic_factor_mq_news

    logical function is_symmetric(a)
        real(dp), intent(in) :: a(:,:)                 !! Square matrix
        is_symmetric=maxval(abs(a-transpose(a)))<= &
            2.0e-10_dp*max(1.0_dp,maxval(abs(a)))
    end function is_symmetric

    integer function find_index(values,value) result(pos)
        integer, intent(in) :: values(:)               !! Search vector
        integer, intent(in) :: value                   !! Target
        integer :: i
        pos=0
        do i=1,size(values)
            if (values(i)==value) then
                pos=i
                return
            end if
        end do
    end function find_index

    subroutine solve_spd(a,b,x,ok)
        !! Cholesky solve A*X=B, with no external BLAS/LAPACK dependency.
        real(dp), intent(in) :: a(:,:)                 !! Symmetric positive-definite matrix
        real(dp), intent(in) :: b(:,:)                 !! (n,nrhs)
        real(dp), allocatable, intent(out) :: x(:,:)   !! (n,nrhs), only allocated on success
        logical, intent(out) :: ok                     !! Whether factorization succeeded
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
    end subroutine solve_spd

end module statsmodels_news
