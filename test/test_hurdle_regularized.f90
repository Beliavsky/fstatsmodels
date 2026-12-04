! SPDX-License-Identifier: MIT
program test_hurdle_regularized
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use statsmodels, only: hurdle_fit_regularized, hurdle_regularized_results, hurdle_results, hurdle_poisson_fit
    use statsmodels, only: count_marginal_effects, count_joint_wald_results, zero_inflated_diagnostics
    implicit none
    type(hurdle_regularized_results) :: fit, other
    type(hurdle_results) :: mle
    type(count_marginal_effects) :: eff
    type(count_joint_wald_results) :: wald
    type(zero_inflated_diagnostics) :: diag
    real(dp), allocatable :: y(:),x(:,:),z(:,:),off(:),start(:),a(:),b(:),score(:),cov(:,:),mean(:),p0(:),pr(:)
    integer, allocatable :: active(:)
    integer :: u,ncases,ic,p,pz,n,k,q,m,kind,has_start,i,j,checks,trimmed,default_nb,default_nb_ok
    real(dp) :: ll,maxerr,err
    character(len=8) :: dist,zd
    checks=0;maxerr=0.0_dp;trimmed=0;default_nb=0;default_nb_ok=0
    open(newunit=u,file='test/fixtures/hurdle_regularized_reference.dat',status='old',action='read')
    read(u,*) ncases
    do ic=1,ncases
        read(u,*) p,pz,n,k,q,m,kind,has_start
        allocate(y(n),x(n,k),z(n,q),off(n),start(m),a(m),b(m),score(m),active(m),cov(m,m),mean(n),p0(n))
        read(u,*) y
        read(u,*) ((x(i,j),j=1,k),i=1,n)
        read(u,*) ((z(i,j),j=1,q),i=1,n)
        read(u,*) off
        read(u,*) start
        read(u,*) a
        read(u,*) b
        read(u,*) ll
        read(u,*) score
        read(u,*) active
        read(u,*) ((cov(i,j),j=1,m),i=1,m)
        read(u,*) mean
        read(u,*) p0
        dist='poisson';zd='poisson'
        if (p>0) dist='negbin'
        if (pz>0) zd='negbin'
        if (has_start==0) then
            if (kind==1) then
                fit=hurdle_fit_regularized(y,x,alpha=a(1),exog_zero=z,offset=off)
            else
                fit=hurdle_fit_regularized(y,x,alpha_vector=a,exog_zero=z,offset=off)
            end if
        else
            if (kind==1) then
                fit=hurdle_fit_regularized(y,x,alpha=a(1),dist=dist,zero_dist=zd,p=max(p,1),pzero=max(pz,1), &
                    exog_zero=z,offset=off,start_params=start)
            else
                fit=hurdle_fit_regularized(y,x,alpha_vector=a,dist=dist,zero_dist=zd,p=max(p,1),pzero=max(pz,1), &
                    exog_zero=z,offset=off,start_params=start)
            end if
        end if
        if (fit%status/=0.or..not.fit%converged) then
            print *, 'Failure case',ic,p,pz,fit%status,trim(fit%message),fit%regularization%kkt_inf_norm
            if (allocated(fit%params)) print *,fit%params
            print *,b
            error stop 1
        end if
        if (.not.fit%regularization%covariance_valid) error stop 'covariance invalid'
        if (any(fit%regularization%trimmed.neqv.(active==0))) then
            print *,ic,fit%params,b
            error stop 'selection mismatch'
        end if
        trimmed=trimmed+count(active==0)
        checks=checks+m
        call check(fit%params,b,3.0e-6_dp,'params')
        call check([fit%llf],[ll],1.0e-10_dp,'llf')
        call check(fit%regularization%alpha,a,1.0e-14_dp,'penalty vector')
        call check(fit%regularization%score,score,2.0e-6_dp,'score')
        call check([fit%regularization%penalty,fit%regularization%objective], &
            [sum(a*abs(b)),-ll+sum(a*abs(b))],2.0e-6_dp,'objective')
        call check(fit%fittedvalues,mean,3.0e-6_dp,'mean')
        call check(fit%prob_zero,p0,3.0e-6_dp,'prob0')
        call check(fit%predict(x,z,offset=off),mean,3.0e-6_dp,'predict')
        do j=1,m
            if (active(j)==1) then
                call check(pack(fit%cov_params(:,j),active==1),pack(cov(:,j),active==1),2.0e-5_dp,'cov')
                call check([fit%bse(j)],[sqrt(cov(j,j))],1.0e-5_dp,'bse')
            else
                if (.not.all(ieee_is_nan(fit%cov_params(:,j))).or..not.ieee_is_nan(fit%bse(j))) &
                    error stop 'trimmed inference must be NaN'
                checks=checks+m+1
            end if
        end do
        if (fit%df_resid/=n-count(active==1)) error stop 'df residual'
        if (ic==1) then
            eff=fit%joint_marginal_effects(x,z,[2],[2],offset=off)
            if (allocated(eff%ame_se_count).or.allocated(eff%ame_se_joint)) error stop 'postselection margins'
            call check(eff%ame_joint,[eff%ame_count(2)+eff%ame_gate(2)],1.0e-12_dp,'joint point effects')
            wald=fit%joint_wald_test(reshape([1.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp],[1,6]),[0.0_dp])
            if (wald%status==0) error stop 'ordinary Wald inference should be disabled'
            diag=fit%diagnose(y)
            if (diag%status/=0) error stop 'regularized diagnostics'
            call check([sum(diag%logpmf)],[ll],1.0e-10_dp,'diagnostic likelihood')
        end if
        if (allocated(fit%bootstrap_y)) error stop 'ordinary bootstrap should be disabled'
        if (ic==2) then
            other=hurdle_fit_regularized(y,x(:,2:),alpha_vector=a,exog_zero=z, &
                add_intercept=.true.,offset=0.5_dp*off,exposure=exp(0.5_dp*off))
            if (other%status/=0) error stop 'combined exposure/offset fit failed'
            call check(other%params,b,3.0e-6_dp,'exposure and intercept')
        end if
        if (ic==2) then
            mle=hurdle_poisson_fit(y,x,exog_zero=z,offset=off)
            if (mle%status/=0) error stop 'unpenalized comparison failed'
            call check(fit%params,mle%params,3.0e-6_dp,'alpha zero vs MLE')
        end if
        if (has_start/=0) then
            default_nb=default_nb+1
            other=hurdle_fit_regularized(y,x,alpha_vector=a,dist=dist,zero_dist=zd,p=max(p,1),pzero=max(pz,1), &
                exog_zero=z,offset=off)
            if (other%status==0) then
                if (maxval(abs(other%params-b)/max(1.0_dp,abs(b)))<3.0e-6_dp) default_nb_ok=default_nb_ok+1
            else
                print *, 'NB default start failure',ic,p,pz,other%regularization%kkt_inf_norm
            end if
        end if
        deallocate(y,x,z,off,start,a,b,score,active,cov,mean,p0)
    end do
    close(u)
    ! Large exact-zero L1 solution, separate and auto-intercept interfaces.
    n=100000
    allocate(y(n),x(n,1))
    do i=1,n
        x(i,1)=sin(real(i,dp)*0.73_dp)
        y(i)=real(mod(i,4),dp)
    end do
    fit=hurdle_fit_regularized(y,x,alpha=real(n,dp)*10.0_dp,add_intercept=.true.)
    if (fit%status/=0) error stop 'large fit failed'
    if (any(fit%params/=0.0_dp).or.size(fit%regularization%selected)/=0) error stop 'large trimmed fit'
    other=hurdle_fit_regularized(y(:100),x(:100,:),alpha=-1.0_dp)
    if (other%status==0) error stop 'negative penalty'
    other=hurdle_fit_regularized(y(:100),x(:100,:),alpha_vector=[1.0_dp])
    if (other%status==0) error stop 'penalty shape'
    other=hurdle_fit_regularized(y(:100),x(:100,:),alpha=1.0_dp,alpha_vector=[1.0_dp,1.0_dp])
    if (other%status==0) error stop 'ambiguous penalty'
    other=hurdle_fit_regularized(y(:100),x(:100,:),dist='negbin',start_params=[0.0_dp,0.0_dp,-1.0_dp])
    if (other%status==0) error stop 'negative dispersion start'
    if (default_nb_ok/=default_nb) error stop 'NB default-start reference mismatch'
    print *, 'NB default-start agreements:',default_nb_ok,default_nb
    print *, 'PASS datasets, checks, trimmed, max scaled error:',ncases,checks,trimmed,maxerr
contains
    subroutine check(got,want,tol,label)
        real(dp), intent(in) :: got(:)
        real(dp), intent(in) :: want(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: label
        if (.not.all(ieee_is_finite(got))) error stop 'nonfinite result'
        err=maxval(abs(got-want)/max(1.0_dp,abs(want)))
        if (err>tol) then
            print *, 'Mismatch case',ic,trim(label),err,tol
            if (size(got)<20) print *,got,want
            error stop 2
        end if
        checks=checks+size(got)
        maxerr=max(maxerr,err)
    end subroutine check
end program test_hurdle_regularized
