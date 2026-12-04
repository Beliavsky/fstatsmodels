! SPDX-License-Identifier: MIT
program test_glm_tweedie_regularized
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: glm_power_fit_regularized, glm_tweedie_fit_regularized, glm_power_regularized_results, &
        binary_marginal_effects_results
    implicit none
    type(glm_power_regularized_results) :: fit, auto, other
    real(dp), allocatable :: y(:),x(:,:),off(:),expo(:),fw(:),vw(:),a(:),start(:),b(:),bf(:),fm(:),cov(:,:), &
        xx(:,:),pred(:),mu(:),eta(:),der(:),g(:)
    integer, allocatable :: selected(:),idx(:)
    type(binary_marginal_effects_results) :: margins
    real(dp), allocatable :: jac(:,:), ame(:)
    real(dp) :: power,p,phi,l1,stats(5),llref,maxerr,kkt,ratio,smallx(6,2),smally(6),w(6),nan
    integer :: id,fam,n,k,ins,rf,mode,m,i,j,u,ul,ncases,checks,reps,kx,aliases,refits
    character(len=20) :: link
    logical :: valid
    aliases=0; refits=0
    maxerr=0.0_dp; checks=0; reps=0
    open(newunit=u,file='test/fixtures/glm_tweedie_regularized_reference.dat',status='old',action='read')
    open(newunit=ul,file='test/fixtures/glm_tweedie_regularized_llf_reference.dat',status='old',action='read')
    read(u,*) ncases
    do id=1,ncases
        read(u,*) fam,power,n,k,ins,phi,l1,rf,p,mode,m
        if (fam/=3) error stop 'unexpected family'
        link='power'
        if (power==0.0_dp) link='log'
        if (power==1.0_dp) link='identity'
        if (power==0.5_dp) link='sqrt'
        if (power==-1.0_dp) link='inverse'
        if (power==-2.0_dp) link='inverse_squared'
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
        read(ul,*) llref
        do i=1,k
            read(u,*) cov(i,:)
        end do
        if (m>0) read(u,*) selected
        fit=run(y,x,off,expo,fw,vw,a,start)
        auto=run(y,x,off,expo,fw,vw,a)
        call verify(fit)
        call verify(auto)
        if (rf==1) refits=refits+1
        if (power/=0.0_dp) then
            other=glm_power_fit_regularized(y,x,'tweedie',var_power=p,alpha_vector=a,l1_wt=l1,scale=phi, &
                add_intercept=ins==1,offset=off,start_params=start,refit=rf==1,link='power',link_power=power, &
                freq_weights=fw,var_weights=vw)
            call verify(other)
            aliases=aliases+1
        end if
        if (ins==1) then
            xx(:,1)=1.0_dp; xx(:,2:)=x
        else
            xx=x
        end if
        eta=matmul(xx,fit%regularization%penalized_params)+off
        if (power==0) then
            eta=eta+log(expo); mu=exp(eta); der=mu
        else
            mu=eta**(1.0_dp/power); der=mu/(power*eta)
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
            if (rf==1) then
                call check(reshape(other%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'replicated covariance')
                call check([other%df_resid,other%pearson_scale],[fit%df_resid,fit%pearson_scale],'replicated df and scale')
            end if
            reps=reps+1; deallocate(idx)
        end if
        eta=matmul(xx,fit%params)+off
        if (power==0.0_dp) then
            eta=eta+log(expo); der=exp(eta)
        else
            der=eta**(1.0_dp/power-1.0_dp)/power
        end if
        margins=fit%get_margeff()
        if (margins%status/=0.or.(margins%has_inference.neqv.(rf==1))) error stop 'margins status'
        ame=fit%params(2:)*sum(der)/real(n,dp)
        call check(margins%margeff,ame,'marginal effects')
        if (rf==1) then
            allocate(jac(k-1,k))
            if (power==0.0_dp) then
                mu=der
            else
                mu=(1.0_dp/power-1.0_dp)*der/eta
            end if
            do j=1,k-1
                jac(j,:)=fit%params(j+1)*matmul(mu,xx)/real(n,dp)
                jac(j,j+1)=jac(j,j+1)+sum(der)/real(n,dp)
            end do
            call check(reshape(margins%margeff_cov,[(k-1)**2]), &
                reshape(matmul(matmul(jac,fit%cov_params),transpose(jac)),[(k-1)**2]),'margins covariance')
            deallocate(jac)
        end if
        deallocate(y,x,off,expo,fw,vw,a,start,b,bf,fm,cov,selected,xx,eta,mu,der,g)
    end do
    close(u); close(ul)
    smallx(:,1)=1.0_dp; smallx(:,2)=[-1.0_dp,0.0_dp,1.0_dp,-1.0_dp,0.0_dp,1.0_dp]
    smally=[0.0_dp,1.1_dp,1.3_dp,0.9_dp,1.2_dp,1.5_dp]
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='power')
    if (fit%status==0) error stop 'missing exponent accepted'
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='power',link_power=0.0_dp)
    if (fit%status==0) error stop 'zero exponent accepted'
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='power',link_power=4.1_dp)
    if (fit%status==0) error stop 'out of range exponent accepted'
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='power',link_power=nan)
    if (fit%status==0) error stop 'NaN exponent accepted'
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='sqrt',link_power=0.5_dp)
    if (fit%status==0) error stop 'extraneous exponent accepted'
    fit=glm_power_fit_regularized(smally+1.0_dp,smallx,'gamma',link='power',link_power=0.5_dp)
    if (fit%status==0) error stop 'unsupported family accepted'
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='sqrt',exposure=smally+1.0_dp)
    if (fit%status==0) error stop 'nonlog exposure accepted'
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='power',link_power=-0.35_dp, &
        start_params=[-1.0_dp,0.0_dp])
    if (fit%status==0) error stop 'invalid start accepted'
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='sqrt',alpha_vector=[0.0_dp,10.0_dp],refit=.true.)
    if (fit%status/=0.or.size(fit%regularization%selected)/=1) error stop 'intercept only refit'
    pred=fit%predict(smallx,offset=-100.0_dp*smallx(:,1),valid=valid)
    if (valid.or..not.all(ieee_is_nan(pred))) error stop 'invalid prediction accepted'
    call check(fit%params,[sqrt(sum(smally)/size(smally)),0.0_dp],'intercept only')
    ! Scalar/vector equivalence and zero-weight row deletion, including
    ! penalty normalization by the physical row count.
    w=[0.0_dp,1.0_dp,1.5_dp,2.0_dp,0.0_dp,1.0_dp]
    fit=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='sqrt',alpha=0.05_dp, &
        l1_wt=0.0_dp,freq_weights=w,refit=.true.)
    other=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='sqrt',alpha_vector=[0.05_dp,0.05_dp], &
        l1_wt=0.0_dp,freq_weights=w,refit=.true.)
    if (fit%status/=0.or.other%status/=0) error stop 'scalar penalty fit'
    call check(fit%params,other%params,'scalar/vector equivalence')
    smally(1)=100.0_dp; smally(5)=100.0_dp
    other=glm_tweedie_fit_regularized(smally,smallx,1.5_dp,link='sqrt',alpha=0.05_dp, &
        l1_wt=0.0_dp,freq_weights=w,refit=.true.,start_params=[1.0_dp,0.0_dp])
    if (other%status/=0) error stop 'zero-weight responses fit'
    call check(other%params,fit%params,'zero-weight response invariance')
    idx=pack([(i,i=1,6)],w>0.0_dp)
    other=glm_tweedie_fit_regularized(smally(idx),smallx(idx,:),1.5_dp,link='sqrt', &
        alpha=0.05_dp*6.0_dp/real(size(idx),dp),l1_wt=0.0_dp,freq_weights=w(idx),refit=.true.)
    if (other%status/=0) error stop 'zero-weight deletion fit'
    call check(other%params,fit%params,'zero-weight deletion coefficients')
    call check(other%regularization%penalized_params,fit%regularization%penalized_params,'zero-weight deletion penalized')
    call check(reshape(other%cov_params,[4]),reshape(fit%cov_params,[4]),'zero-weight deletion covariance')
    deallocate(idx)
    print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,es12.5)', 'PASS: ',ncases,' weighted references; ',reps, &
        ' replications; ',aliases,' power aliases; ',refits,' refits; ',checks,' comparisons; max scaled error ',maxerr
contains
    function run(yy,xxx,oo,ee,ff,vv,aa,ss) result(r)
        real(dp), intent(in) :: yy(:),xxx(:,:),oo(:),ee(:),ff(:),vv(:),aa(:)
        real(dp), intent(in), optional :: ss(:)
        type(glm_power_regularized_results) :: r
        if (power==0.0_dp) then
            r=glm_tweedie_fit_regularized(yy,xxx,p,alpha_vector=aa,l1_wt=l1,scale=phi, &
                add_intercept=ins==1,offset=oo,exposure=ee,start_params=ss,refit=rf==1,link=trim(link), &
                freq_weights=ff,var_weights=vv)
        else if (link=='power') then
            r=glm_tweedie_fit_regularized(yy,xxx,p,alpha_vector=aa,l1_wt=l1,scale=phi, &
                add_intercept=ins==1,offset=oo,start_params=ss,refit=rf==1,link=trim(link), &
                freq_weights=ff,var_weights=vv,link_power=power)
        else
            r=glm_tweedie_fit_regularized(yy,xxx,p,alpha_vector=aa,l1_wt=l1,scale=phi, &
                add_intercept=ins==1,offset=oo,start_params=ss,refit=rf==1,link=trim(link), &
                freq_weights=ff,var_weights=vv)
        end if
    end function run
    subroutine verify(r)
        type(glm_power_regularized_results), intent(in) :: r
        if (r%status/=0) then
            print *,id,trim(link),r%status,trim(r%message),r%regularization%kkt_inf_norm
            error stop 'fit failed'
        end if
        if (.not.r%converged.or.(r%regularization%refitted.neqv.(rf==1))) error stop 'fit flags'
        if (r%family/='tweedie'.or.r%link_power/=power) error stop 'link metadata'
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
        call check([r%llf],[llref],'exact likelihood')
        if (rf==1) then
            call check([r%aic,r%bic_llf],[-2*llref+2*m,-2*llref+log(sum(fw))*m],'refitted AIC BIC')
        else
            if (.not.all(ieee_is_nan([r%aic,r%bic_llf]))) error stop 'penalized information criteria unavailable'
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
end program test_glm_tweedie_regularized
