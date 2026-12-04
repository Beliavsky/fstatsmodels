! SPDX-License-Identifier: MIT
program test_glm_power_links_regularized
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_power_fit_regularized, glm_power_regularized_results, &
        glm_mean_marginal_effects_results
    implicit none
    integer, parameter :: dp=real64
    type(glm_power_regularized_results) :: fit, auto, other
    type(glm_mean_marginal_effects_results) :: margins
    real(dp), allocatable :: y(:),x(:,:),off(:),a(:),start(:),b(:),bf(:),cov(:,:),fm(:),pred(:),xx(:,:),eta(:),mu(:),g(:)
    integer, allocatable :: selected(:)
    real(dp) :: p,phi,l1,stats(5),err,max_error,kk,derpower,smallx(6,2),smally(6),badx(6,2)
    integer :: n,k,kx,ins,rf,m,fam,id,j,u,ncases,checks,power,nzero,autocases
    logical :: valid
    character(len=20) :: family,link
    character(len=350) :: file
    file='test/fixtures/glm_power_links_regularized_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*) ncases
    checks=0; max_error=0.0_dp; nzero=0; autocases=0
    do id=1,ncases
        read(u,*) fam,power,n,k,ins,phi,l1,rf,m
        kx=k-ins; p=real(fam+1,dp); derpower=real(power,dp)
        family='gamma'; if (fam==2) family='inverse_gaussian'
        select case(power)
        case(1)
            link='identity'
        case(-1)
            link='inverse'
        case(-2)
            link='inverse_squared'
        case default
            error stop 'bad reference link'
        end select
        allocate(y(n),x(n,kx),off(n),a(k),start(k),b(k),bf(k),cov(k,k),fm(n),selected(m),xx(n,k))
        read(u,*) y
        read(u,*) off
        read(u,*) a
        read(u,*) start
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) b
        read(u,*) bf
        read(u,*) fm
        read(u,*) stats
        do j=1,k
            read(u,*) cov(j,:)
        end do
        if (m>0) read(u,*) selected
        fit=glm_power_fit_regularized(y,x,trim(family),alpha_vector=a,l1_wt=l1,scale=phi, &
            add_intercept=ins==1,offset=off,start_params=start,refit=rf==1,link=trim(link))
        call verify(fit)
        auto=glm_power_fit_regularized(y,x,trim(family),alpha_vector=a,l1_wt=l1,scale=phi, &
            add_intercept=ins==1,offset=off,refit=rf==1,link=trim(link))
        call verify(auto)
        autocases=autocases+1
        nzero=nzero+count(b==0.0_dp)
        if (ins==1) then
            xx(:,1)=1.0_dp; xx(:,2:)=x
        else
            xx=x
        end if
        eta=matmul(xx,fit%regularization%penalized_params)+off
        if (any(eta<=0.0_dp)) error stop 'domain violation'
        mu=eta**(1.0_dp/derpower)
        g=matmul(transpose(xx),(mu-y)*mu**(1.0_dp-p)/(derpower*eta))/(real(n,dp)*phi) &
            +a*(1.0_dp-l1)*fit%regularization%penalized_params
        kk=0.0_dp
        do j=1,k
            if (fit%regularization%penalized_params(j)==0.0_dp) then
                kk=max(kk,max(abs(g(j))-a(j)*l1,0.0_dp))
            else
                kk=max(kk,abs(g(j)+sign(a(j)*l1,fit%regularization%penalized_params(j))))
            end if
        end do
        if (kk>1.01e-9_dp) error stop 'independent KKT check'
        checks=checks+1
        ! Fixed dispersion simply rescales the penalty. Check with automatic start.
        other=glm_power_fit_regularized(y,x,trim(family),alpha_vector=a*phi,l1_wt=l1,scale=1.0_dp, &
            add_intercept=ins==1,offset=off,link=trim(link))
        if (other%status/=0) error stop 'rescaled fit'
        call check(other%params,b,'rescaled dispersion')
        deallocate(y,x,off,a,start,b,bf,cov,fm,selected,xx,eta,mu,g)
    end do
    close(u)
    ! Exact intercept-only fit, with one redundant covariate penalized out.
    smallx(:,1)=1.0_dp; smallx(:,2)=[-2.0_dp,-1.0_dp,0.0_dp,0.0_dp,1.0_dp,2.0_dp]
    smally=1.25_dp
    fit=glm_power_fit_regularized(smally,smallx,'gamma',link='inverse',alpha_vector=[0.0_dp,10.0_dp],refit=.true.)
    if (fit%status/=0.or..not.fit%regularization%refitted) error stop 'exact inverse fit'
    call check(fit%params,[0.8_dp,0.0_dp],'exact fit')
    if (fit%deviance>1.0e-24_dp) error stop 'exact deviance'
    ! Nonpositive linear predictors are rejected during prediction.
    badx=smallx; badx(:,1)=-1.0_dp
    pred=fit%predict(badx,valid=valid)
    if (valid.or..not.all(ieee_is_nan(pred))) error stop 'invalid prediction domain'
    ! User starts outside the domain are rejected rather than silently changed.
    fit=glm_power_fit_regularized(smally,smallx,'gamma',link='inverse',start_params=[0.0_dp,0.0_dp])
    if (fit%status==0) error stop 'invalid start'
    fit=glm_power_fit_regularized(smally,smallx,'gamma',link='inverse_squared')
    if (fit%status==0) error stop 'unsupported Gamma link'
    fit=glm_power_fit_regularized(smally,smallx,'gamma',link='identity',exposure=smally)
    if (fit%status==0) error stop 'exposure for nonlog link'
    fit=glm_power_fit_regularized(smally,smallx,'tweedie',var_power=1.5_dp,link='cloglog')
    if (fit%status==0) error stop 'unsupported Tweedie link'
    fit=glm_power_fit_regularized(smally,smallx,'gamma',link='inverse',alpha=-1.0_dp)
    if (fit%status==0) error stop 'invalid alpha'
    fit=glm_power_fit_regularized(smally,smallx,'gamma',link='inverse',start_params=[1.0_dp])
    if (fit%status==0) error stop 'invalid start shape'
    ! Impossible design for a positive mean with no offset.
    fit=glm_power_fit_regularized(smally,smallx(:,2:2),'gamma',link='identity')
    if (fit%status==0) error stop 'infeasible design'
    ! Singular selected refit must retain penalized coefficients.
    smallx(:,2)=1.0_dp
    smally=[0.8_dp,1.0_dp,1.2_dp,1.4_dp,1.6_dp,1.8_dp]
    fit=glm_power_fit_regularized(smally,smallx,'gamma',link='inverse',alpha=0.1_dp,l1_wt=0.0_dp,refit=.true.)
    other=glm_power_fit_regularized(smally,smallx,'gamma',link='inverse',alpha=0.1_dp,l1_wt=0.0_dp)
    if (fit%status/=4.or.other%status/=0.or.fit%regularization%refitted) error stop 'singular refit status'
    call check(fit%params,other%params,'singular refit preserves estimate')
    ! Large sample: exact intercept and zero penalized slope; canonical links.
    n=100000
    allocate(y(n),x(n,2)); x(:,1)=1.0_dp; y=1.25_dp
    do j=1,n
        x(j,2)=real(mod(j,2)*2-1,dp)
    end do
    fit=glm_power_fit_regularized(y,x,'gamma',link='inverse',alpha_vector=[0.0_dp,0.1_dp])
    if (fit%status/=0) error stop 'large Gamma fit'
    call check(fit%params,[0.8_dp,0.0_dp],'large Gamma')
    fit=glm_power_fit_regularized(y,x,'inverse_gaussian',link='inverse_squared',alpha_vector=[0.0_dp,0.1_dp])
    if (fit%status/=0) error stop 'large IG fit'
    call check(fit%params,[0.64_dp,0.0_dp],'large IG')
    print '(a,i0,a,i0,a,i0,a,i0,a,es12.5)', 'PASS: ',ncases,' reference cases; ',autocases, &
        ' automatic starts; ',nzero,' zero coefficients; ',checks,' numeric checks; max scaled error ',max_error
contains
    subroutine verify(f)
        type(glm_power_regularized_results), intent(in) :: f
        real(dp) :: avg_derivative
        if (f%status/=0) then
            print *, 'case',id,'family ',trim(family),' link ',trim(link),' status',f%status,trim(f%message)
            print *, 'KKT',f%regularization%kkt_inf_norm,' iterations',f%iterations
            error stop 'fit failed'
        end if
        if (.not.f%converged.or.(f%inserted_intercept.neqv.(ins==1))) error stop 'fit flags'
        if (f%link/=link.or.(f%regularization%refitted.neqv.(rf==1))) error stop 'link/refit flag'
        if (size(f%regularization%selected)/=m) error stop 'selected dimension'
        if (any(f%regularization%selected/=selected)) error stop 'selected coefficients'
        if (f%regularization%kkt_inf_norm>1.01e-9_dp) error stop 'KKT tolerance'
        call check(f%regularization%penalized_params,b,'penalized coefficients')
        call check(f%params,bf,'final coefficients')
        call check(f%fittedvalues,fm,'fitted means')
        call check(f%fitted_variance,phi*fm**p,'fitted variance')
        call check([f%deviance,f%pearson_chi2,f%llf],stats(:3),'deviance Pearson likelihood')
        call check([f%regularization%objective,f%regularization%penalty],stats(4:5),'objective penalty')
        pred=f%predict(x,off,valid=valid)
        if (.not.valid) error stop 'prediction invalid'
        call check(pred,fm,'prediction')
        pred=f%variance(x,off,valid=valid)
        if (.not.valid) error stop 'variance invalid'
        call check(pred,phi*fm**p,'variance prediction')
        if (rf==1) then
            if (.not.allocated(f%cov_params)) error stop 'missing covariance'
            call check(reshape(f%cov_params,[k*k]),reshape(cov,[k*k]),'refit covariance')
            call check(f%bse,sqrt([(cov(j,j),j=1,k)]),'refit bse')
            if (f%df_resid/=n-m.or..not.f%has_pearson_scale) error stop 'refit dispersion flag'
            call check([f%pearson_scale],[stats(2)/real(n-m,dp)],'Pearson scale')
        else
            if (allocated(f%cov_params).or.f%has_pearson_scale) error stop 'unexpected covariance'
        end if
        margins=f%get_margeff()
        if (margins%status/=0) error stop 'margins failed'
        if (.not.all(ieee_is_finite(margins%margeff))) error stop 'invalid margins'
        avg_derivative=sum(fm/(derpower*(matmul(f%exog,bf)+off)))/real(n,dp)
        call check(margins%margeff,avg_derivative*bf(margins%regressor_index),'marginal effects')
        if (margins%has_inference.neqv.(rf==1)) error stop 'marginal inference flag'
    end subroutine verify
    subroutine check(actual,expected,what)
        real(dp), intent(in) :: actual(:),expected(:)
        character(len=*), intent(in) :: what
        if (size(actual)/=size(expected)) error stop 'size mismatch'
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite result'
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        max_error=max(max_error,err);checks=checks+size(actual)
        if (err>2.0e-7_dp) then
            print *, 'case',id,trim(what),' error',err
            error stop 'reference mismatch'
        end if
    end subroutine check
end program test_glm_power_links_regularized
