! SPDX-License-Identifier: MIT
! Durbin-Koopman (2002) conditional Gaussian state and disturbance simulation.
module statsmodels_simulation_smoother
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    implicit none
    private
    real(dp), parameter :: two_pi = 2.0_dp * acos(-1.0_dp)

    public :: simulation_smoother, simulation_smoother_results

    type :: simulation_smoother_results
        !! Draw conditional on observed Y, plus unconstrained simulation.
        integer :: status = 1                                      !! Zero on success
        character(len=192) :: message = 'Not evaluated'             !! Error or success message
        real(dp), allocatable :: simulated_state(:,:)               !! (k_states,nobs)
        real(dp), allocatable :: simulated_state_disturbance(:,:)    !! (k_states,nobs-1)
        real(dp), allocatable :: simulated_measurement_disturbance(:,:) !! (k_endog,nobs)
        real(dp), allocatable :: generated_state(:,:)               !! Unconditional states (k_states,nobs)
        real(dp), allocatable :: generated_observations(:,:)        !! Unconditional observations (k_endog,nobs)
        real(dp), allocatable :: smoothed_state(:,:)                !! E[state | observed Y]
    end type simulation_smoother_results

contains
    function simulation_smoother(observed,design,transition,state_cov,obs_cov,initial_mean, &
        initial_covariance,state_intercept,obs_intercept,initial_variates, &
        state_variates,measurement_variates) result(res)
        !! Conditional Gaussian simulation using Durbin-Koopman auxiliary draws.
        !! Model: alpha(1) ~ N(initial_mean,initial_covariance).
        !! alpha(t+1) = T(:,:,t) alpha(t) + c(:,t) + w(t), Cov(w)=Q(:,:,t).
        !! y(t) = Z(:,:,t) alpha(t) + d(:,t) + v(t), Cov(v)=H(:,:,t).
        !! Supply standard-normal variates to reproduce a draw, otherwise uses
        !! Fortran RANDOM_NUMBER (Box-Muller) with its current global seed.
        !! Third dimensions of matrices can be 1 or nobs; T,Q,c may also
        !! use nobs-1 slices. NaNs in observed mark missing observations.
        real(dp), intent(in) :: observed(:,:)              !! (nobs,k_endog)
        real(dp), intent(in) :: design(:,:,:)              !! (k_endog,k_states,1 or nobs)
        real(dp), intent(in) :: transition(:,:,:)          !! (k_states,k_states,1 or nobs-1)
        real(dp), intent(in) :: state_cov(:,:,:)           !! (k_states,k_states,1 or nobs-1)
        real(dp), intent(in) :: obs_cov(:,:,:)             !! (k_endog,k_endog,1 or nobs)
        real(dp), intent(in) :: initial_mean(:)            !! (k_states), predicted first state
        real(dp), intent(in) :: initial_covariance(:,:)    !! (k_states,k_states)
        real(dp), intent(in), optional :: state_intercept(:,:) !! (k_states,1 or nobs-1)
        real(dp), intent(in), optional :: obs_intercept(:,:) !! (k_endog,1 or nobs)
        real(dp), intent(in), optional :: initial_variates(:) !! (k_states), independent N(0,1)
        real(dp), intent(in), optional :: state_variates(:,:) !! (k_states,nobs-1), independent N(0,1)
        real(dp), intent(in), optional :: measurement_variates(:,:) !! (k_endog,nobs), N(0,1)
        type(simulation_smoother_results) :: res          !! Conditional state and shocks
        integer :: nt,nv,ns,t,i,na,slot
        integer, allocatable :: obs_index(:),missing_index(:)
        real(dp), allocatable :: g0(:),gw(:,:),gv(:,:),chol(:,:),base_w(:,:),base_v(:,:)
        real(dp), allocatable :: deviation(:,:),correction(:,:),hmat(:,:),sol(:,:)
        real(dp), allocatable :: zmat(:,:),resid(:)
        logical :: ok

        nt=size(observed,1);nv=size(observed,2);ns=size(initial_mean)
        res%message='Observed data or state dimensions are invalid'
        if (nt<1.or.nv<1.or.ns<1) return
        if (size(design,1)/=nv.or.size(design,2)/=ns.or. &
            .not.valid_periods(size(design,3),nt)) return
        if (size(transition,1)/=ns.or.size(transition,2)/=ns.or. &
            .not.valid_steps(size(transition,3),nt)) return
        if (size(state_cov,1)/=ns.or.size(state_cov,2)/=ns.or. &
            .not.valid_steps(size(state_cov,3),nt)) return
        if (size(obs_cov,1)/=nv.or.size(obs_cov,2)/=nv.or. &
            .not.valid_periods(size(obs_cov,3),nt)) return
        if (any(shape(initial_covariance)/=[ns,ns])) return
        if (present(state_intercept)) then
            if (size(state_intercept,1)/=ns.or..not.valid_steps(size(state_intercept,2),nt)) return
        end if
        if (present(obs_intercept)) then
            if (size(obs_intercept,1)/=nv.or..not.valid_periods(size(obs_intercept,2),nt)) return
        end if
        res%message='Normal variates have inconsistent dimensions'
        if (present(initial_variates)) then
            if (size(initial_variates)/=ns) return
            if (.not.all(ieee_is_finite(initial_variates))) return
        end if
        if (present(state_variates)) then
            if (any(shape(state_variates)/=[ns,nt-1])) return
            if (.not.all(ieee_is_finite(state_variates))) return
        end if
        if (present(measurement_variates)) then
            if (any(shape(measurement_variates)/=[nv,nt])) return
            if (.not.all(ieee_is_finite(measurement_variates))) return
        end if
        res%message='Observations must be finite or NaN (not infinity)'
        if (any(.not.ieee_is_finite(observed).and..not.ieee_is_nan(observed))) return
        res%message='State-space matrices and means must be finite'
        if (.not.all(ieee_is_finite(design)).or..not.all(ieee_is_finite(transition)).or. &
            .not.all(ieee_is_finite(state_cov)).or..not.all(ieee_is_finite(obs_cov)).or. &
            .not.all(ieee_is_finite(initial_covariance)).or..not.all(ieee_is_finite(initial_mean))) return
        if (present(state_intercept)) then
            if (.not.all(ieee_is_finite(state_intercept))) return
        end if
        if (present(obs_intercept)) then
            if (.not.all(ieee_is_finite(obs_intercept))) return
        end if
        res%message='Invalid initial state covariance (must be symmetric and positive semidefinite)'
        call cholesky_psd(initial_covariance,chol,ok)
        if (.not.ok) return
        allocate(g0(ns),gw(ns,max(nt-1,0)),gv(nv,nt))
        if (present(initial_variates)) then
            g0=initial_variates
        else
            call gaussian_variates(g0)
        end if
        if (present(state_variates)) then
            gw=state_variates
        else
            do t=1,nt-1
                call gaussian_variates(gw(:,t))
            end do
        end if
        if (present(measurement_variates)) then
            gv=measurement_variates
        else
            do t=1,nt
                call gaussian_variates(gv(:,t))
            end do
        end if
        allocate(res%generated_state(ns,nt),res%generated_observations(nv,nt), &
            base_w(ns,nt-1),base_v(nv,nt),deviation(nt,nv), &
            res%simulated_state(ns,nt),res%simulated_state_disturbance(ns,nt-1), &
            res%simulated_measurement_disturbance(nv,nt))
        res%generated_state(:,1)=initial_mean+matmul(chol,g0)
        do t=1,nt
            res%message='Invalid observation covariance (must be symmetric and positive semidefinite)'
            slot=min(t,size(obs_cov,3))
            call cholesky_psd(obs_cov(:,:,slot),chol,ok)
            if (.not.ok) return
            base_v(:,t)=matmul(chol,gv(:,t))
            slot=min(t,size(design,3))
            zmat=design(:,:,slot)
            res%generated_observations(:,t)=matmul(zmat, &
                res%generated_state(:,t))+base_v(:,t)
            if (present(obs_intercept)) then
                res%generated_observations(:,t)=res%generated_observations(:,t)+ &
                    obs_intercept(:,min(t,size(obs_intercept,2)))
            end if
            if (t<nt) then
                res%message='Invalid state covariance (must be symmetric and positive semidefinite)'
                slot=min(t,size(state_cov,3))
                call cholesky_psd(state_cov(:,:,slot),chol,ok)
                if (.not.ok) return
                base_w(:,t)=matmul(chol,gw(:,t))
                slot=min(t,size(transition,3))
                res%generated_state(:,t+1)=matmul(transition(:,:,slot), &
                    res%generated_state(:,t))+base_w(:,t)
                if (present(state_intercept)) then
                    res%generated_state(:,t+1)=res%generated_state(:,t+1)+ &
                        state_intercept(:,min(t,size(state_intercept,2)))
                end if
            end if
        end do
        deviation=observed
        where (ieee_is_finite(observed))
            deviation=observed-transpose(res%generated_observations)
        elsewhere
            deviation=0.0_dp
        end where
        ! For missing observations use NaNs in both filters (not zeros).
        where (ieee_is_nan(observed))
            deviation=observed
        end where
        call smooth_state(observed,design,transition,state_cov,obs_cov,initial_mean, &
            initial_covariance,res%smoothed_state,ok,state_intercept,obs_intercept)
        res%message='Conditional smoother failed (singular innovation or state prediction)'
        if (.not.ok) return
        call smooth_state(deviation,design,transition,state_cov,obs_cov, &
            [ (0.0_dp,i=1,ns) ],initial_covariance,correction,ok)
        if (.not.ok) return
        res%simulated_state=res%generated_state+correction
        do t=1,nt-1
            slot=min(t,size(transition,3))
            res%simulated_state_disturbance(:,t)=base_w(:,t)+correction(:,t+1)- &
                matmul(transition(:,:,slot),correction(:,t))
        end do
        ! Conditional measurement errors. For observed values the residual is
        ! fixed; for missing correlated channels, use E[v_mis | v_obs] (the
        ! Gaussian linear projection). Keep the simulated v+ part in the draw.
        res%simulated_measurement_disturbance=base_v
        do t=1,nt
            slot=min(t,size(design,3))
            zmat=design(:,:,slot)
            na=count(ieee_is_finite(observed(t,:)))
            if (na==0) cycle
            obs_index=pack([(i,i=1,nv)],ieee_is_finite(observed(t,:)))
            missing_index=pack([(i,i=1,nv)],ieee_is_nan(observed(t,:)))
            resid=deviation(t,obs_index)-matmul(zmat(obs_index,:),correction(:,t))
            res%simulated_measurement_disturbance(obs_index,t)=base_v(obs_index,t)+resid
            if (size(missing_index)==0) cycle
            hmat=obs_cov(:,:,min(t,size(obs_cov,3)))
            if (maxval(abs(hmat(missing_index,obs_index)))<= &
                1.0e-15_dp*max(1.0_dp,maxval(abs(hmat)))) cycle
            call solve_spd(hmat(obs_index,obs_index),reshape(resid,[na,1]),sol,ok)
            res%message='Correlated missing measurements require nonsingular observed-noise covariance'
            if (.not.ok) return
            res%simulated_measurement_disturbance(missing_index,t)=base_v(missing_index,t)+ &
                matmul(hmat(missing_index,obs_index),sol(:,1))
        end do
        res%status=0
        res%message='OK'
    end function simulation_smoother

    subroutine smooth_state(y,z,tmat,q,h,m0,p0,ms,ok,c,d)
        !! Kalman filter and RTS state mean smoother. Time varying, missing Y,
        !! and unrestricted contemporaneous observation-error covariance.
        real(dp), intent(in) :: y(:,:)                 !! (nobs,k_endog), NaN missing
        real(dp), intent(in) :: z(:,:,:)               !! Observation design
        real(dp), intent(in) :: tmat(:,:,:)            !! Transition matrices
        real(dp), intent(in) :: q(:,:,:)               !! State covariance
        real(dp), intent(in) :: h(:,:,:)               !! Measurement covariance
        real(dp), intent(in) :: m0(:)                  !! Predicted first state
        real(dp), intent(in) :: p0(:,:)                !! Initial covariance
        real(dp), allocatable, intent(out) :: ms(:,:)  !! (k_states,nobs), posterior means
        logical, intent(out) :: ok                      !! True on success
        real(dp), intent(in), optional :: c(:,:)       !! State intercept
        real(dp), intent(in), optional :: d(:,:)       !! Measurement intercept
        real(dp), allocatable :: mp(:,:),mf(:,:),pp(:,:,:),pf(:,:,:),zz(:,:),hh(:,:),kk(:,:), &
            aa(:,:),rhs(:,:),sol(:,:),inno(:),jgain(:,:)
        integer, allocatable :: idx(:)
        integer :: nt,nv,ns,k,j,no,slot
        nt=size(y,1);nv=size(y,2);ns=size(m0)
        ok=.false.
        allocate(mp(ns,nt),mf(ns,nt),pp(ns,ns,nt),pf(ns,ns,nt),ms(ns,nt))
        mp(:,1)=m0;pp(:,:,1)=p0
        do k=1,nt
            no=count(ieee_is_finite(y(k,:)))
            if (no>0) then
                idx=pack([(j,j=1,nv)],ieee_is_finite(y(k,:)))
                zz=z(idx,:,min(k,size(z,3)))
                hh=h(idx,idx,min(k,size(h,3)))
                rhs=matmul(pp(:,:,k),transpose(zz))
                call solve_spd(matmul(zz,rhs)+hh,transpose(rhs),sol,ok)
                if (.not.ok) return
                kk=transpose(sol)
                inno=y(k,idx)-matmul(zz,mp(:,k))
                if (present(d)) inno=inno-d(idx,min(k,size(d,2)))
                mf(:,k)=mp(:,k)+matmul(kk,inno)
                aa=identity(ns)-matmul(kk,zz)
                pf(:,:,k)=matmul(matmul(aa,pp(:,:,k)),transpose(aa))+ &
                    matmul(matmul(kk,hh),transpose(kk))
                pf(:,:,k)=0.5_dp*(pf(:,:,k)+transpose(pf(:,:,k)))
            else
                mf(:,k)=mp(:,k);pf(:,:,k)=pp(:,:,k)
            end if
            if (k<nt) then
                slot=min(k,size(tmat,3))
                mp(:,k+1)=matmul(tmat(:,:,slot),mf(:,k))
                if (present(c)) mp(:,k+1)=mp(:,k+1)+c(:,min(k,size(c,2)))
                pp(:,:,k+1)=matmul(matmul(tmat(:,:,slot),pf(:,:,k)), &
                    transpose(tmat(:,:,slot)))+q(:,:,min(k,size(q,3)))
                pp(:,:,k+1)=0.5_dp*(pp(:,:,k+1)+transpose(pp(:,:,k+1)))
            end if
        end do
        ms(:,nt)=mf(:,nt)
        do k=nt-1,1,-1
            slot=min(k,size(tmat,3))
            rhs=matmul(pf(:,:,k),transpose(tmat(:,:,slot)))
            call solve_spd(pp(:,:,k+1),transpose(rhs),sol,ok)
            if (.not.ok) return
            jgain=transpose(sol)
            ms(:,k)=mf(:,k)+matmul(jgain,ms(:,k+1)-mp(:,k+1))
        end do
        ok=.true.
    end subroutine smooth_state

    subroutine cholesky_psd(a,l,ok)
        !! Lower Cholesky factor accepting semidefinite covariance matrices.
        real(dp), intent(in) :: a(:,:)                !! (n,n), symmetric PSD
        real(dp), allocatable, intent(out) :: l(:,:)   !! (n,n), lower factor
        logical, intent(out) :: ok                     !! True for PSD matrix
        integer :: n,i,j
        real(dp) :: delta,tolerance,scale
        n=size(a,1);ok=.false.
        if (size(a,2)/=n.or.n<1) return
        if (.not.all(ieee_is_finite(a))) return
        scale=max(1.0_dp,maxval(abs(a)))
        tolerance=1.0e-12_dp*scale
        if (maxval(abs(a-transpose(a)))>tolerance) return
        allocate(l(n,n));l=0.0_dp
        do i=1,n
            delta=a(i,i)-dot_product(l(i,1:i-1),l(i,1:i-1))
            if (delta < -tolerance) return
            if (delta <= tolerance) then
                l(i,i)=0.0_dp
            else
                l(i,i)=sqrt(delta)
            end if
            do j=i+1,n
                delta=a(j,i)-dot_product(l(j,1:i-1),l(i,1:i-1))
                if (l(i,i)==0.0_dp) then
                    if (abs(delta)>tolerance) return
                else
                    l(j,i)=delta/l(i,i)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky_psd

    subroutine solve_spd(a,b,x,ok)
        !! Portable Cholesky solve for SPD A; no external BLAS required.
        real(dp), intent(in) :: a(:,:)                 !! SPD matrix (n,n)
        real(dp), intent(in) :: b(:,:)                 !! Right-hand sides (n,nrhs)
        real(dp), allocatable, intent(out) :: x(:,:)    !! Solutions (n,nrhs)
        logical, intent(out) :: ok                      !! True on success
        real(dp), allocatable :: l(:,:),v(:,:)
        integer :: n,i,j,k,nrhs
        real(dp) :: diagv,scale
        n=size(a,1);nrhs=size(b,2);ok=.false.
        if (n<1.or.size(a,2)/=n.or.size(b,1)/=n) return
        scale=maxval(abs(a))
        if (scale<=0.0_dp) return
        allocate(l(n,n),v(n,nrhs),x(n,nrhs));l=0.0_dp;v=b;x=0.0_dp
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

    function identity(n) result(a)
        integer, intent(in) :: n                       !! Order of the identity
        real(dp) :: a(n,n)                             !! Identity matrix
        integer :: k
        a=0.0_dp
        do k=1,n
            a(k,k)=1.0_dp
        end do
    end function identity

    logical function valid_periods(n,nt)
        integer, intent(in) :: n                      !! Number of slices
        integer, intent(in) :: nt                     !! Number of periods
        valid_periods=(n==1.or.n==nt)
    end function valid_periods

    logical function valid_steps(n,nt)
        integer, intent(in) :: n                      !! Number of slices
        integer, intent(in) :: nt                     !! Number of periods
        valid_steps=(n==1.or.n==max(1,nt-1).or.n==nt)
    end function valid_steps

    subroutine gaussian_variates(z)
        !! Standard normal draws using Fortran's default random stream.
        real(dp), intent(out) :: z(:)                 !! Independent N(0,1) variates
        real(dp) :: u1,u2
        integer :: j
        do j=1,size(z)
            call random_number(u1)
            call random_number(u2)
            z(j)=sqrt(-2.0_dp*log(max(tiny(1.0_dp),u1)))*cos(two_pi*u2)
        end do
    end subroutine gaussian_variates
end module statsmodels_simulation_smoother
