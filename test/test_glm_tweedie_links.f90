program test_glm_tweedie_links
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_tweedie, glm_tweedie_log, glm_power_results, binary_marginal_effects_results
    implicit none
    type(glm_power_results) :: fit, robust, other, bad
    type(binary_marginal_effects_results) :: margins
    real(dp), allocatable :: y(:),x(:,:),off(:),fw(:),vw(:),start(:),beta(:),cov(:,:), &
        se(:),z(:),pv(:),mu(:),rr(:),variance(:),cv(:,:,:),ame(:),mcov(:,:),pred(:),lp
    integer, allocatable :: g1(:),g2(:),ids(:)
    real(dp) :: stats(4),vp,a,errmax,llref
    character(len=20) :: lk,ct,kernel
    character(len=20), parameter :: links(5)=[character(len=20)::'identity','sqrt','inverse','inverse_squared','power']
    character(len=3), parameter :: hc(4)=[character(len=3)::'HC0','HC1','HC2','HC3']
    integer :: u,ul,ncase,ic,n,p,k,add,mode,lid,j,c,i,lag,checks,repchecks,delchecks,negvar,autos,aliases
    logical :: ok,correction
    real(dp) :: xx(8,1),yy(8),factor,limit_dev
    real(dp) :: positive_y(8)
    checks=0; repchecks=0; delchecks=0; negvar=0; autos=0; aliases=0; errmax=0.0_dp
    open(newunit=u,file='test/fixtures/glm_tweedie_links_reference.dat',status='old',action='read')
    open(newunit=ul,file='test/fixtures/glm_tweedie_links_llf_reference.dat',status='old',action='read')
    read(u,*) ncase
    do ic=1,ncase
        read(u,*) n,p,k,add,mode,lid,vp,a
        lk=links(lid)
        allocate(y(n),x(n,p),off(n),fw(n),vw(n),g1(n),g2(n),start(k),beta(k),cov(k,k), &
            se(k),z(k),pv(k),mu(n),rr(n),variance(n),cv(k,k,7),ame(k-1),mcov(k-1,k-1))
        read(u,*) y
        read(u,*) x
        read(u,*) off
        read(u,*) fw
        read(u,*) vw
        read(u,*) g1
        read(u,*) g2
        read(u,*) start
        read(u,*) beta
        read(u,*) cov
        read(u,*) se
        read(u,*) z
        read(u,*) pv
        read(u,*) mu
        read(u,*) rr
        read(u,*) variance
        read(u,*) stats
        read(ul,*) llref
        do j=1,7
            read(u,*) cv(:,:,j)
        end do
        read(u,*) ame
        read(u,*) mcov
        if (lid==5) lp=a
        fit=glm_tweedie(y,x,vp,lk,add==1,offset=off,link_power=lp, &
            freq_weights=fw,var_weights=vw,tol=1.0e-12_dp,max_iter=500)
        call success(fit,'ordinary')
        autos=autos+1
        call compare(fit%params,beta,'params')
        call compare(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),'covariance')
        call compare(fit%bse,se,'standard errors')
        call compare(fit%zvalues,z,'z values')
        call compare(fit%pvalues,pv,'p values')
        call compare(fit%fittedvalues,mu,'fitted means')
        call compare(fit%resid_response,rr,'response residuals')
        call compare(fit%fitted_variance,variance,'fitted variance')
        call compare([fit%deviance,fit%pearson_chi2,fit%df_resid,fit%scale],stats,'statistics')
        call compare([fit%llf,fit%aic,fit%bic_llf], &
            [llref,-2*llref+2*k,-2*llref+log(sum(fw))*k],'exact likelihood AIC BIC')
        call compare([fit%nobs_effective],[sum(fw)],'effective nobs')
        call compare(fit%freq_weights,fw,'frequency weights')
        call compare(fit%var_weights,vw,'variance weights')
        if (fit%family/='tweedie'.or.fit%link/=lk.or.fit%var_power/=vp.or.fit%link_power/=a) error stop 'bad metadata'
        pred=fit%predict(x,offset=off,valid=ok)
        if (.not.ok) error stop 'prediction invalid'
        call compare(pred,mu,'prediction')
        pred=fit%variance(x,offset=off,valid=ok,var_weights=vw)
        if (.not.ok) error stop 'variance prediction invalid'
        call compare(pred,variance,'variance prediction')
        margins=fit%get_margeff()
        if (margins%status/=0.or..not.margins%has_inference) then
            print *,ic,trim(margins%message)
            error stop 'margins failed'
        end if
        call compare(margins%margeff,ame,'average margins')
        call compare(reshape(margins%margeff_cov,[(k-1)**2]),reshape(mcov,[(k-1)**2]),'margins covariance')
        other=glm_tweedie(y,x,vp,lk,add==1,link_power=lp,offset=off, &
            freq_weights=fw,var_weights=vw,start_params=start,tol=1.0e-12_dp,max_iter=500)
        call success(other,'supplied start')
        call compare(other%params,beta,'supplied start')
        call compare(reshape(other%cov_params,[k*k]),reshape(cov,[k*k]),'supplied start covariance')
        ! Every named alias must agree with its corresponding general power link.
        if (lid/=5) then
            other=glm_tweedie(y,x,vp,'power',add==1,link_power=a,offset=off,freq_weights=fw,var_weights=vw, &
                tol=1.0e-12_dp,max_iter=500,cov_type='HC0')
            call success(other,'power alias')
            call compare(other%params,beta,'power alias parameters')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'power alias robust covariance')
            aliases=aliases+1
        end if
        do j=1,10
            select case(j)
            case(1:4)
                c=1; ct=hc(j)
                robust=run_fit(ct)
            case(5:6)
                c=j-3; ct='HAC'; lag=3; kernel='bartlett'; correction=j==6
                if (j==6) kernel='uniform'
                robust=run_fit(ct,lag=lag,kernel=kernel,correction=correction)
            case(7:8)
                c=j-3; ct='cluster'
                robust=run_fit(ct,groups=g1,correction=j==7)
            case(9:10)
                c=j-3; ct='cluster'
                robust=run_fit(ct,groups=g1,groups2=g2,correction=j==9)
            end select
            call success(robust,'robust')
            call compare(robust%params,beta,'robust parameters')
            call compare(reshape(robust%cov_params,[k*k]),reshape(cv(:,:,c),[k*k]),'robust covariance')
            do i=1,k
                if (cv(i,i,c)<0.0_dp) then
                    if (.not.ieee_is_nan(robust%bse(i))) error stop 'negative variance not NaN'
                    negvar=negvar+1
                else if (cv(i,i,c)>0.0_dp) then
                    call compare([robust%bse(i)],[sqrt(cv(i,i,c))],'robust standard error')
                    call compare([robust%zvalues(i)],[beta(i)/sqrt(cv(i,i,c))],'robust z value')
                end if
            end do
        end do
        if (mode<=4) then
            allocate(ids(nint(sum(fw)))); c=0
            do i=1,n
                do j=1,nint(fw(i))
                    c=c+1; ids(c)=i
                end do
            end do
            other=glm_tweedie(y(ids),x(ids,:),vp,lk,add==1,link_power=lp,offset=off(ids),var_weights=vw(ids), &
                tol=1.0e-12_dp,max_iter=500)
            call success(other,'replication')
            call compare(other%params,beta,'replicated parameters')
            call compare(reshape(other%cov_params,[k*k]),reshape(cov,[k*k]),'replicated covariance')
            call compare([other%deviance,other%pearson_chi2,other%df_resid,other%scale],stats,'replicated statistics')
            other=glm_tweedie(y(ids),x(ids,:),vp,lk,add==1,link_power=lp,offset=off(ids),var_weights=vw(ids), &
                tol=1.0e-12_dp,max_iter=500,cov_type='HC0')
            call success(other,'replicated HC0')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'replicated HC0')
            repchecks=repchecks+1; deallocate(ids)
        end if
        if (any(fw==0.0_dp)) then
            ids=pack([(i,i=1,n)],fw>0.0_dp)
            other=glm_tweedie(y(ids),x(ids,:),vp,lk,add==1,link_power=lp,offset=off(ids),freq_weights=fw(ids),var_weights=vw(ids), &
                tol=1.0e-12_dp,max_iter=500,cov_type='HC0')
            call success(other,'zero deletion HC0')
            call compare(other%params,beta,'zero deletion parameters')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'zero deletion HC0')
            delchecks=delchecks+1; deallocate(ids)
        end if
        if (allocated(lp)) deallocate(lp)
        deallocate(y,x,off,fw,vw,g1,g2,start,beta,cov,se,z,pv,mu,rr,variance,cv,ame,mcov)
    end do
    close(u); close(ul)
    xx(:,1)=[-2.0_dp,-1.5_dp,-1.0_dp,-0.5_dp,0.5_dp,1.0_dp,1.5_dp,2.0_dp]
    yy=[0.0_dp,0.8_dp,0.9_dp,0.3_dp,1.1_dp,1.7_dp,1.0_dp,1.3_dp]
    fit=glm_tweedie(yy,xx,1.5_dp,add_intercept=.true.,cov_type='HC0')
    call success(fit,'default log')
    other=glm_tweedie_log(yy,xx,1.5_dp,add_intercept=.true.,cov_type='HC0')
    call success(other,'legacy log')
    call compare(fit%params,other%params,'default log')
    call compare(reshape(fit%cov_params,[4]),reshape(other%cov_params,[4]),'legacy covariance')
    other=glm_tweedie(yy,xx,1.5_dp,link='log',add_intercept=.true.,start_params=fit%params)
    call success(other,'log supplied start')
    call compare(other%params,fit%params,'log supplied start')
    bad=glm_tweedie(yy,xx,1.5_dp,link='power',link_power=0.0_dp,add_intercept=.true.)
    if (bad%status==0) error stop 'zero exponent accepted'
    bad=glm_tweedie(yy,xx,1.5_dp,link='power',link_power=5.0_dp,add_intercept=.true.)
    if (bad%status==0) error stop 'out of range exponent accepted'
    bad=glm_tweedie(yy,xx,2.0_dp,link='identity',add_intercept=.true.)
    if (bad%status==0) error stop 'invalid variance power accepted'
    bad=glm_tweedie(-yy,xx,1.5_dp,link='identity',add_intercept=.true.)
    if (bad%status==0) error stop 'negative response accepted'
    bad=glm_tweedie(yy,xx,1.5_dp,link='inverse',add_intercept=.true.,start_params=[0.0_dp,0.0_dp])
    if (bad%status==0) error stop 'singular start accepted'
    bad=glm_tweedie(yy,xx,1.5_dp,link='inverse',add_intercept=.true.,exposure=yy+1.0_dp)
    if (bad%status==0) error stop 'nonlog exposure accepted'
    bad=glm_tweedie(yy,xx,1.5_dp,link='log',link_power=1.0_dp,add_intercept=.true.)
    if (bad%status==0) error stop 'unused exponent accepted'
    bad=glm_tweedie(0.0_dp*yy,xx,1.5_dp,link='sqrt',add_intercept=.true.)
    if (bad%status==0) error stop 'all zero response accepted'
    ! Response-unit equivariance for non-log power links.
    positive_y=exp(0.2_dp+0.3_dp*xx(:,1))+0.1_dp*yy
    factor=1.0e5_dp; a=-0.75_dp; vp=1.5_dp
    fit=glm_tweedie(positive_y,xx,vp,link='power',link_power=a,add_intercept=.true.,cov_type='HC0')
    call success(fit,'power unit baseline')
    other=glm_tweedie(factor*positive_y,xx,vp,link='power',link_power=a,add_intercept=.true.,cov_type='HC0')
    call success(other,'power unit change')
    call compare(other%params/factor**a,fit%params,'power response scaling')
    call compare(reshape(other%cov_params/factor**(2.0_dp*a),[4]),reshape(fit%cov_params,[4]),'power robust scaling')
    call compare([other%scale/factor**(2.0_dp-vp)],[fit%scale],'power dispersion scaling')
    pred=fit%predict(xx,offset=-100.0_dp+0.0_dp*yy,valid=ok)
    if (ok.or..not.all(ieee_is_nan(pred))) error stop 'invalid predictor accepted'
    pred=fit%variance(xx,exposure=positive_y,valid=ok)
    if (ok.or..not.all(ieee_is_nan(pred))) error stop 'invalid variance prediction accepted'
    ! Deviance approaches the Poisson/Gamma limits stably near p=1 and p=2.
    fit=glm_tweedie(yy,xx,1.0_dp+1.0e-10_dp,link='identity',add_intercept=.true.)
    call success(fit,'near-Poisson identity')
    limit_dev=0.0_dp
    do i=1,size(yy)
        limit_dev=limit_dev+2.0_dp*(fit%fittedvalues(i)-yy(i))
        if (yy(i)>0.0_dp) limit_dev=limit_dev+2.0_dp*yy(i)*log(yy(i)/fit%fittedvalues(i))
    end do
    call compare([fit%deviance],[limit_dev],'Poisson deviance limit')
    fit=glm_tweedie(positive_y,xx,2.0_dp-1.0e-10_dp,link='identity',add_intercept=.true.)
    call success(fit,'near-Gamma identity')
    pred=positive_y/fit%fittedvalues
    limit_dev=2.0_dp*sum(pred-1.0_dp-log(pred))
    call compare([fit%deviance],[limit_dev],'Gamma deviance limit')
    ! A group with all-zero outcomes has a boundary optimum, not an interior fit.
    xx(:4,1)=0.0_dp; xx(5:,1)=1.0_dp
    yy(:4)=0.0_dp; yy(5:)=[0.9_dp,1.0_dp,1.1_dp,1.2_dp]
    bad=glm_tweedie(yy,xx,1.5_dp,link='identity',add_intercept=.true.)
    if (bad%status==0) error stop 'zero-mean boundary incorrectly converged'
    print *, 'PASS Tweedie GLM datasets=',ncase,' robust configurations=',10*ncase,' comparisons=',checks
    print *, 'Automatic starts=',autos,' replications=',repchecks,' zero deletions=',delchecks, &
        ' power alias equivalences=',aliases,' negative robust variances=',negvar
    print *, 'Maximum scaled discrepancy=',errmax
contains
    function run_fit(ct,lag,kernel,groups,groups2,correction) result(res)
        character(len=*), intent(in) :: ct
        character(len=*), optional,intent(in) :: kernel
        integer, optional,intent(in) :: lag,groups(:),groups2(:)
        logical, optional,intent(in) :: correction
        type(glm_power_results) :: res
        res=glm_tweedie(y,x,vp,lk,add==1,link_power=lp,offset=off,freq_weights=fw,var_weights=vw, &
            tol=1.0e-12_dp,max_iter=500,cov_type=ct,hac_lags=lag, &
            kernel=kernel,groups=groups,groups2=groups2,use_correction=correction)
    end function run_fit
    subroutine success(res,what)
        type(glm_power_results),intent(in) :: res
        character(len=*),intent(in) :: what
        if (res%status/=0.or..not.res%converged) then
            print *,ic,trim(what),': ',trim(res%message)
            error stop 'Tweedie fit failed'
        end if
    end subroutine success
    subroutine compare(a,b,what)
        real(dp),intent(in) :: a(:),b(:)
        character(len=*),intent(in) :: what
        real(dp) :: err
        if (size(a)/=size(b)) error stop 'comparison shape mismatch'
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) error stop 'nonfinite comparison'
        err=maxval(abs(a-b)/(1.0_dp+abs(b)))
        errmax=max(errmax,err); checks=checks+size(a)
        if (err>3.0e-8_dp) then
            print *,ic,trim(what),err
            print *,a,b
            error stop 'reference mismatch'
        end if
    end subroutine compare
end program test_glm_tweedie_links
