! SPDX-License-Identifier: MIT
program test_glm_power_weighted_regularized
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: glm_power_fit_regularized, glm_power_regularized_results
    implicit none
    type(glm_power_regularized_results) :: fit, auto, other
    real(dp), allocatable :: y(:),x(:,:),off(:),expo(:),fw(:),vw(:),a(:),start(:),b(:),bf(:),fm(:),cov(:,:), &
        xx(:,:),pred(:),mu(:),eta(:),der(:),g(:)
    integer, allocatable :: selected(:),idx(:)
    real(dp) :: p,phi,l1,stats(5),maxerr,kkt,ratio,smallx(6,2),smally(6),w(6),v(6),nan
    integer :: id,fam,power,n,k,ins,rf,mode,m,i,j,u,ncases,checks,reps,kx
    character(len=20) :: family,link
    logical :: valid
    maxerr=0.0_dp; checks=0; reps=0
    open(newunit=u,file='test/fixtures/glm_power_weighted_regularized_reference.dat',status='old',action='read')
    read(u,*) ncases
    do id=1,ncases
        read(u,*) fam,power,n,k,ins,phi,l1,rf,p,mode,m
        select case(fam)
        case(1); family='gamma'
        case(2); family='inverse_gaussian'
        case(3); family='tweedie'
        end select
        select case(power)
        case(0); link='log'
        case(1); link='identity'
        case(-1); link='inverse'
        case(-2); link='inverse_squared'
        end select
        kx=k-ins
        allocate(y(n),x(n,kx),off(n),expo(n),fw(n),vw(n),a(k),start(k),b(k),bf(k),fm(n),cov(k,k),selected(m),xx(n,k))
        read(u,*) y
        read(u,*) off
        read(u,*) expo
        read(u,*) fw
        read(u,*) vw
        read(u,*) a
        read(u,*) start
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) b
        read(u,*) bf
        read(u,*) fm
        read(u,*) stats
        do i=1,k
            read(u,*) cov(i,:)
        end do
        if (m>0) read(u,*) selected
        fit=run(y,x,off,expo,fw,vw,a,start)
        auto=run(y,x,off,expo,fw,vw,a)
        call verify(fit)
        call verify(auto)
        if (ins==1) then
            xx(:,1)=1.0_dp; xx(:,2:)=x
        else
            xx=x
        end if
        eta=matmul(xx,fit%regularization%penalized_params)+off
        if (power==0) then
            eta=eta+log(expo); mu=exp(eta); der=mu
        else
            mu=eta**(1.0_dp/real(power,dp)); der=mu/(real(power,dp)*eta)
        end if
        g=matmul(transpose(xx),fw*vw*(mu-y)*der/mu**p)/(real(n,dp)*phi) &
            +a*(1.0_dp-l1)*fit%regularization%penalized_params
        kkt=0.0_dp
        do j=1,k
            if (fit%regularization%penalized_params(j)==0.0_dp) then
                kkt=max(kkt,max(abs(g(j))-a(j)*l1,0.0_dp))
            else
                kkt=max(kkt,abs(g(j)+sign(a(j)*l1,fit%regularization%penalized_params(j))))
            end if
        end do
        if (kkt>1.02e-9_dp) error stop 'independent KKT'
        if (all(fw==real(nint(fw),dp))) then
            allocate(idx(nint(sum(fw))))
            j=0
            do i=1,n
                idx(j+1:j+nint(fw(i)))=i; j=j+nint(fw(i))
            end do
            ratio=real(n,dp)/real(size(idx),dp)
            other=run(y(idx),x(idx,:),off(idx),expo(idx),spread(1.0_dp,1,size(idx)),vw(idx),a*ratio,start)
            if (other%status/=0) error stop 'replicated fit failed'
            call check(other%regularization%penalized_params,fit%regularization%penalized_params,'replicated penalized')
            call check(other%params,fit%params,'replicated params')
            call check([other%deviance,other%pearson_chi2],[fit%deviance,fit%pearson_chi2],'replicated deviance')
            if (fam/=3) call check([other%llf],[fit%llf],'replicated likelihood')
            if (rf==1) then
                call check(reshape(other%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'replicated covariance')
                call check([other%df_resid,other%pearson_scale],[fit%df_resid,fit%pearson_scale],'replicated df and scale')
            end if
            reps=reps+1; deallocate(idx)
        end if
        deallocate(y,x,off,expo,fw,vw,a,start,b,bf,fm,cov,selected,xx,eta,mu,der,g)
    end do
    close(u)
    ! Invalid weights, optional weights, scalar penalty and underdetermined ridge.
    smallx(:,1)=1.0_dp; smallx(:,2)=[-1.0_dp,0.0_dp,1.0_dp,-1.0_dp,0.0_dp,1.0_dp]
    smally=[1.0_dp,1.1_dp,1.3_dp,0.9_dp,1.2_dp,1.5_dp]
    w=[0.0_dp,0.5_dp,1.0_dp,2.0_dp,1.5_dp,0.0_dp]; v=[1.0_dp,2.0_dp,0.5_dp,1.0_dp,1.5_dp,0.7_dp]
    fit=glm_power_fit_regularized(smally,smallx,'gamma',alpha=0.1_dp,freq_weights=w)
    other=glm_power_fit_regularized(smally,smallx,'gamma',alpha_vector=[0.1_dp,0.1_dp],freq_weights=w,var_weights=0*w+1)
    if (fit%status/=0.or.other%status/=0) error stop 'scalar/frequency only fit'
    call check(fit%params,other%params,'scalar alpha and omitted precision')
    fit=glm_power_fit_regularized(smally,smallx,'gamma',alpha=0.1_dp,var_weights=v)
    other=glm_power_fit_regularized(smally,smallx,'gamma',alpha=0.1_dp,var_weights=v,freq_weights=0*w+1)
    if (fit%status/=0.or.other%status/=0) error stop 'variance only fit'
    call check(fit%params,other%params,'omitted frequencies')
    fit=glm_power_fit_regularized(smally,smallx,'gamma',freq_weights=w(:5))
    if (fit%status==0) error stop 'weight shape'
    fit=glm_power_fit_regularized(smally,smallx,'gamma',freq_weights=-w)
    if (fit%status==0) error stop 'negative frequency'
    fit=glm_power_fit_regularized(smally,smallx,'gamma',freq_weights=0*w)
    if (fit%status==0) error stop 'all zero frequency'
    fit=glm_power_fit_regularized(smally,smallx,'gamma',var_weights=w)
    if (fit%status==0) error stop 'zero precision'
    nan=ieee_value(0.0_dp,ieee_quiet_nan); v(1)=nan
    fit=glm_power_fit_regularized(smally,smallx,'gamma',var_weights=v)
    if (fit%status==0) error stop 'nonfinite precision'
    fit=glm_power_fit_regularized(smally,smallx,'gamma',freq_weights=[0.0_dp,0.0_dp,0.0_dp,0.5_dp,0.0_dp,0.0_dp], &
        alpha=0.1_dp,l1_wt=0.0_dp)
    if (fit%status/=0.or.fit%nobs_effective/=0.5_dp) error stop 'underdetermined weighted ridge'
    ! With known scale a full-rank selected refit remains valid even when
    ! the sum of fractional frequencies is smaller than its dimension.
    w=[0.25_dp,0.25_dp,0.25_dp,0.0_dp,0.0_dp,0.0_dp]
    fit=glm_power_fit_regularized(smally,smallx,'gamma',alpha=0.1_dp,l1_wt=0.0_dp,refit=.true.,freq_weights=w)
    if (fit%status/=0.or..not.fit%regularization%refitted) error stop 'small effective n refit'
    if (fit%df_resid/=sum(w)-2.0_dp.or.fit%has_pearson_scale) error stop 'nonpositive residual df'
    if (.not.ieee_is_nan(fit%pearson_scale)) error stop 'undefined estimated scale'
    ! A zero-frequency response must not affect the estimated coefficients.
    smally(4:6)=10.0_dp*smally(4:6)
    other=glm_power_fit_regularized(smally,smallx,'gamma',alpha=0.1_dp,l1_wt=0.0_dp,refit=.true.,freq_weights=w)
    if (other%status/=0) error stop 'zero weight response change'
    call check(other%params,fit%params,'zero frequency invariance')
    call check([other%llf,other%deviance],[fit%llf,fit%deviance],'zero frequency likelihood')
    print '(a,i0,a,i0,a,i0,a,es12.5)' , 'PASS: ',ncases,' weighted references; ',reps, &
        ' replications; ',checks,' comparisons; max scaled error ',maxerr
contains
    function run(yy,xxx,oo,ee,ff,vv,aa,ss) result(r)
        real(dp), intent(in) :: yy(:),xxx(:,:),oo(:),ee(:),ff(:),vv(:),aa(:)
        real(dp), intent(in), optional :: ss(:)
        type(glm_power_regularized_results) :: r
        if (power==0) then
            r=glm_power_fit_regularized(yy,xxx,trim(family),var_power=p,alpha_vector=aa,l1_wt=l1,scale=phi, &
                add_intercept=ins==1,offset=oo,exposure=ee,start_params=ss,refit=rf==1,link=trim(link), &
                freq_weights=ff,var_weights=vv)
        else
            r=glm_power_fit_regularized(yy,xxx,trim(family),var_power=p,alpha_vector=aa,l1_wt=l1,scale=phi, &
                add_intercept=ins==1,offset=oo,start_params=ss,refit=rf==1,link=trim(link), &
                freq_weights=ff,var_weights=vv)
        end if
    end function run
    subroutine verify(r)
        type(glm_power_regularized_results), intent(in) :: r
        if (r%status/=0) then
            print *,id,trim(family),' ',trim(link),r%status,trim(r%message),r%regularization%kkt_inf_norm
            error stop 'fit failed'
        end if
        if (.not.r%converged.or.(r%regularization%refitted.neqv.(rf==1))) error stop 'fit flags'
        if (size(r%regularization%selected)/=m) error stop 'selection count'
        if (any(r%regularization%selected/=selected)) error stop 'selection'
        call check(r%regularization%penalized_params,b,'penalized coefficients')
        call check(r%params,bf,'final coefficients')
        call check(r%fittedvalues,fm,'fitted means')
        call check(r%fitted_variance,phi*fm**p/vw,'fitted variance')
        call check(r%freq_weights,fw,'frequency weights')
        call check(r%var_weights,vw,'variance weights')
        call check([r%nobs_effective,r%scale],[sum(fw),phi],'effective n and fixed scale')
        if (r%nobs/=n) error stop 'physical n'
        call check([r%deviance,r%pearson_chi2],stats(:2),'weighted deviance and Pearson')
        if (fam/=3) then
            call check([r%llf],stats(3:3),'weighted loglike')
        else
            if (.not.ieee_is_finite(r%llf)) error stop 'Tweedie likelihood missing'
        end if
        call check([r%regularization%objective,r%regularization%penalty],stats(4:5),'objective/penalty')
        if (power==0) then
            pred=r%variance(x,off,expo,valid=valid,var_weights=vw)
        else
            pred=r%variance(x,off,valid=valid,var_weights=vw)
        end if
        if (.not.valid) error stop 'variance prediction'
        call check(pred,phi*fm**p/vw,'prediction variance')
        if (rf==1) then
            call check(reshape(r%cov_params,[k*k]),reshape(cov,[k*k]),'selected covariance')
            call check(r%bse,sqrt([(cov(i,i),i=1,k)]),'selected bse')
            call check([r%df_resid,r%pearson_scale],[sum(fw)-m,stats(2)/(sum(fw)-m)],'df and Pearson scale')
            if (.not.r%has_pearson_scale) error stop 'missing scale flag'
            if (fam/=3) call check([r%aic,r%bic_llf],[-2*stats(3)+2*m,-2*stats(3)+log(sum(fw))*m],'AIC/BIC')
        else
            if (allocated(r%cov_params).or.r%has_pearson_scale) error stop 'unexpected inference'
        end if
    end subroutine verify
    subroutine check(actual,expected,label)
        real(dp), intent(in) :: actual(:),expected(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'comparison shape'
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite result'
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        maxerr=max(maxerr,err); checks=checks+size(actual)
        if (err>2e-7_dp) then
            print *,id,trim(label),err
            error stop 'reference discrepancy'
        end if
    end subroutine check
end program test_glm_power_weighted_regularized
