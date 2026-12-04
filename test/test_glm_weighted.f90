! SPDX-License-Identifier: MIT
program test_glm_weighted
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: glm_binomial, glm_poisson, glm_results
    implicit none
    type(glm_results) :: fit, expanded, alternate
    real(dp), allocatable :: y(:,:), x(:,:), off(:), expo(:), fw(:), vw(:), nt(:)
    real(dp), allocatable :: beta(:), cov(:,:), mu(:), resid(:), variance(:), prediction(:)
    integer, allocatable :: idx(:)
    real(dp) :: stats(8), maxerr, xx(5,1), yy(5), gg(5,2), ww(5)
    integer :: u, cases, id, fam, n, k, kp, add, mode, i, j, checks, repchecks, groupchecks, ratechecks
    maxerr=0.0_dp; checks=0; repchecks=0; groupchecks=0; ratechecks=0
    open(newunit=u,file='test/fixtures/glm_weighted_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) fam,n,k,kp,add,mode
        allocate(y(n,2),x(n,k),off(n),expo(n),fw(n),vw(n),nt(n))
        allocate(beta(kp),cov(kp,kp),mu(n),resid(n),variance(n))
        read(u,*) y(:,1)
        read(u,*) y(:,2)
        read(u,*) off
        read(u,*) expo
        read(u,*) fw
        read(u,*) vw
        read(u,*) nt
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) beta
        do i=1,kp
            read(u,*) cov(i,:)
        end do
        read(u,*) mu
        read(u,*) resid
        read(u,*) variance
        read(u,*) stats
        fit=run_fit(y,x,off,expo,fw,vw)
        call success(fit)
        call check(fit%params,beta,'parameters')
        call check(reshape(fit%cov_params,[kp*kp]),reshape(cov,[kp*kp]),'covariance')
        call check(fit%bse,[(sqrt(cov(i,i)),i=1,kp)],'standard errors')
        call check(fit%fittedvalues,mu,'fitted mean')
        call check(fit%resid_response,resid,'response residual')
        call check(fit%fitted_variance,variance,'response variance')
        call check(statistics(fit),stats,'fit statistics')
        call check(fit%freq_weights,fw,'saved frequency weights')
        call check(fit%var_weights,vw,'saved variance weights')
        if (fam<3) then
            call check(fit%n_trials,nt,'saved trials')
            prediction=fit%predict(x,offset=off)
        else
            prediction=fit%predict(x,offset=off,exposure=expo)
        end if
        call check(prediction,mu,'predicted mean')
        if (fit%nobs/=n.or.(fit%inserted_intercept.neqv.(add==1))) error stop 'fit dimensions'
        if (mode/=3) then
            allocate(idx(nint(sum(fw))))
            j=0
            do i=1,n
                idx(j+1:j+nint(fw(i)))=i
                j=j+nint(fw(i))
            end do
            expanded=run_fit(y(idx,:),x(idx,:),off(idx),expo(idx),spread(1.0_dp,1,size(idx)),vw(idx))
            call success(expanded)
            call check(expanded%params,fit%params,'frequency replication params')
            call check(reshape(expanded%cov_params,[kp*kp]),reshape(fit%cov_params,[kp*kp]),'replication covariance')
            call check(statistics(expanded),statistics(fit),'replication statistics')
            repchecks=repchecks+1
            deallocate(idx)
        end if
        if (fam==1) then
            alternate=glm_binomial(y(:,1)/nt,x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw*nt)
            call success(alternate)
            call check(alternate%params,fit%params,'group/proportion parameters')
            call check(reshape(alternate%cov_params,[kp*kp]),reshape(fit%cov_params,[kp*kp]),'group/proportion covariance')
            call check([alternate%deviance,alternate%pearson_chi2,alternate%df_resid], &
                [fit%deviance,fit%pearson_chi2,fit%df_resid],'group/proportion diagnostics')
            groupchecks=groupchecks+1
        else if (fam==3) then
            alternate=glm_poisson(y(:,1)/expo,x,add_intercept=add==1,offset=off, &
                freq_weights=fw,var_weights=vw*expo)
            call success(alternate)
            call check(alternate%params,fit%params,'count/rate parameters')
            call check(reshape(alternate%cov_params,[kp*kp]),reshape(fit%cov_params,[kp*kp]),'count/rate covariance')
            call check([alternate%deviance,alternate%pearson_chi2,alternate%df_resid], &
                [fit%deviance,fit%pearson_chi2,fit%df_resid],'count/rate diagnostics')
            ratechecks=ratechecks+1
        end if
        deallocate(y,x,off,expo,fw,vw,nt,beta,cov,mu,resid,variance)
    end do
    close(u)
    xx(:,1)=[-1.0_dp,-0.4_dp,0.0_dp,0.6_dp,1.0_dp]; yy=[1.0_dp,0.0_dp,2.0_dp,1.0_dp,3.0_dp]
    ww=1.0_dp; ww(1)=-1.0_dp
    fit=glm_poisson(yy,xx,freq_weights=ww)
    if (fit%status==0) error stop 'negative frequency accepted'
    ww=1.0_dp; ww(2)=0.0_dp
    fit=glm_poisson(yy,xx,var_weights=ww)
    if (fit%status==0) error stop 'zero precision accepted'
    fit=glm_poisson(yy,xx,exposure=ww)
    if (fit%status==0) error stop 'zero exposure accepted'
    fit=glm_poisson(yy,xx,freq_weights=ww(:3))
    if (fit%status==0) error stop 'invalid weight length accepted'
    fit=glm_poisson(yy,xx,freq_weights=0.0_dp*ww)
    if (fit%status==0) error stop 'zero effective sample accepted'
    gg(:,1)=yy; gg(:,2)=2.0_dp; gg(2,2)=0.0_dp
    fit=glm_binomial(gg,xx)
    if (fit%status==0) error stop 'zero-trial row accepted'
    gg(2,2)=2.0_dp; gg(1,1)=0.5_dp
    fit=glm_binomial(gg,xx)
    if (fit%status==0) error stop 'noninteger grouped count accepted'
    fit=glm_binomial(yy,xx)
    if (fit%status==0) error stop 'proportion > 1 accepted'
    fit=glm_poisson(yy/2.0_dp,xx)
    if (fit%status==0) error stop 'noninteger unweighted Poisson count accepted'
    ww=1.0_dp; ww(2)=0.0_dp
    fit=glm_poisson(yy,xx(:,:0),offset=0.0_dp*yy,freq_weights=ww)
    call success(fit)
    if (size(fit%params)/=0) error stop 'offset-only params'
    call check(fit%fittedvalues,[(1.0_dp,i=1,5)],'offset-only means')
    call check([fit%df_resid,fit%pearson_chi2],[sum(ww),sum(ww*(yy-1.0_dp)**2)],'offset-only stats')
    print *, 'test_glm_weighted: PASS cases=',cases,' comparisons=',checks,' maximum scaled error=',maxerr
    print *, 'replication=',repchecks,' grouped/proportion=',groupchecks,' count/rate=',ratechecks
contains
    function run_fit(y,x,off,expo,fw,vw) result(r)
        real(dp), intent(in) :: y(:,:),x(:,:),off(:),expo(:),fw(:),vw(:)
        type(glm_results) :: r
        select case(fam)
        case(0,2)
            r=glm_binomial(y(:,1),x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw)
        case(1)
            r=glm_binomial(y,x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw)
        case default
            r=glm_poisson(y(:,1),x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw,exposure=expo)
        end select
    end function run_fit
    function statistics(r) result(a)
        type(glm_results), intent(in) :: r
        real(dp) :: a(8)
        a=[r%llf,r%deviance,r%pearson_chi2,r%aic,r%bic_llf,r%df_resid,r%nobs_effective,r%scale]
    end function statistics
    subroutine success(r)
        type(glm_results), intent(in) :: r
        if (r%status/=0.or..not.r%converged) then
            print *, 'case ',id,': ',trim(r%message)
            error stop 'weighted GLM failure'
        end if
    end subroutine success
    subroutine check(got,expected,label)
        real(dp), intent(in) :: got(:),expected(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(got)/=size(expected).or..not.all(ieee_is_finite(got))) error stop 'invalid result'
        if (size(got)==0) return
        err=maxval(abs(got-expected)/(1.0_dp+abs(expected)))
        maxerr=max(maxerr,err); checks=checks+size(got)
        if (err>2.0e-8_dp) then
            print *, 'case ',id,', ',label,', scaled error=',err
            error stop 'weighted GLM mismatch'
        end if
    end subroutine check
end program test_glm_weighted
