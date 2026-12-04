! SPDX-License-Identifier: MIT
program test_glm_power_regularized
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use statsmodels, only: glm_power_fit_regularized, glm_power_regularized_results
    implicit none
    integer, parameter :: dp=real64
    type(glm_power_regularized_results) :: fit, other
    real(dp), allocatable :: y(:),x(:,:),off(:),expo(:),a(:),start(:),b(:),bf(:),cov(:,:),fm(:),pred(:)
    real(dp), allocatable :: xx(:,:),g(:),w(:)
    integer, allocatable :: selected(:)
    real(dp) :: p,phi,l1,stats(5),err,max_error,kk,loss
    integer :: n,k,kx,ins,rf,m,fam,id,j,u,ncases,checks
    logical :: valid
    character(len=350) :: file
    character(len=20) :: family
    real(dp) :: smallx(6,2),smally(6),z(6),tiny_response(6)

    file='test/fixtures/glm_power_regularized_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*) ncases
    checks=0
    max_error=0.0_dp
    do id=1,ncases
        read(u,*) fam,n,k,ins,p,phi,l1,rf,m
        kx=k-ins
        allocate(y(n),x(n,kx),off(n),expo(n),a(k),start(k),b(k),bf(k),cov(k,k),fm(n),selected(m))
        read(u,*) y
        read(u,*) off
        read(u,*) expo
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
        select case(fam)
        case(1)
            family='gamma'
        case(2)
            family='inverse_gaussian'
        case(3)
            family='tweedie'
        case default
            error stop 'bad fixture family'
        end select
        fit=glm_power_fit_regularized(y,x,trim(family),var_power=p,alpha_vector=a, &
            l1_wt=l1,scale=phi,add_intercept=ins==1,offset=off,exposure=expo, &
            start_params=start,refit=rf==1)
        if (fit%status/=0) then
            print *, 'case',id,'family ',trim(family),'status',fit%status,trim(fit%message)
            print *, 'KKT',fit%regularization%kkt_inf_norm
            error stop 'fit failed'
        end if
        if (.not.fit%converged .or. (fit%inserted_intercept.neqv.(ins==1))) error stop 'fit flags'
        if (fit%regularization%refitted.neqv.(rf==1)) error stop 'refit flag'
        call check(fit%regularization%penalized_params,b,'penalized params')
        call check(fit%params,bf,'final params')
        call check(fit%fittedvalues,fm,'fitted means')
        call check(fit%fitted_variance,phi*fm**p,'fitted variance')
        call check([fit%deviance,fit%pearson_chi2],stats(:2),'deviance Pearson')
        if (fam<3) then
            call check([fit%llf],stats(3:3),'log likelihood')
        else
            if (.not.ieee_is_finite(fit%llf)) error stop 'Tweedie likelihood missing'
        end if
        call check([fit%regularization%objective,fit%regularization%penalty],stats(4:5),'penalized objective')
        if (size(fit%regularization%selected)/=m) error stop 'selected dimension'
        if (any(fit%regularization%selected/=selected)) error stop 'selected coefficients'
        if (fit%regularization%kkt_inf_norm>1.01e-9_dp) error stop 'KKT tolerance'
        if (ins==1) then
            allocate(xx(n,k))
            xx(:,1)=1.0_dp
            xx(:,2:)=x
        else
            xx=x
        end if
        w=exp(matmul(xx,fit%regularization%penalized_params)+off+log(expo))
        g=matmul(transpose(xx),(w-y)*w**(1.0_dp-p))/(real(n,dp)*phi) &
            +a*(1.0_dp-l1)*fit%regularization%penalized_params
        kk=0.0_dp
        do j=1,k
            if (fit%regularization%penalized_params(j)==0.0_dp) then
                kk=max(kk,max(abs(g(j))-a(j)*l1,0.0_dp))
            else
                kk=max(kk,abs(g(j)+sign(a(j)*l1,fit%regularization%penalized_params(j))))
            end if
        end do
        if (kk>1.02e-9_dp) error stop 'independent KKT check'
        pred=fit%predict(x,off,expo,valid)
        if (.not.valid) error stop 'prediction invalid'
        call check(pred,fm,'predict')
        pred=fit%variance(x,off,expo,valid)
        if (.not.valid) error stop 'variance invalid'
        call check(pred,phi*fm**p,'variance prediction')
        if (rf==1) then
            if (.not.allocated(fit%cov_params)) error stop 'refit covariance absent'
            call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),'refit covariance')
            call check(fit%bse,sqrt([(cov(j,j),j=1,k)]),'refit SE')
            if (.not.fit%has_pearson_scale.or.fit%df_resid/=n-m) error stop 'refit dispersion flags'
            call check([fit%pearson_scale],[stats(2)/real(n-m,dp)],'Pearson dispersion')
        else
            if (allocated(fit%cov_params).or.fit%has_pearson_scale) error stop 'penalized inference must be absent'
            if (.not.ieee_is_nan(fit%aic)) error stop 'penalized AIC unavailable'
        end if
        if (mod(id-1,16)==0) then
            other=glm_power_fit_regularized(y,x,trim(family),var_power=p,alpha_vector=a*phi, &
                l1_wt=l1,scale=1.0_dp,add_intercept=ins==1,offset=off,exposure=expo, &
                start_params=0.15_dp-start)
            if (other%status/=0) error stop 'alternative starting point'
            call check(other%params,b,'alternative starting point')
        end if
        if (mod(id-1,16)==1) then
            other=glm_power_fit_regularized(y,x,trim(family),var_power=p,alpha_vector=a*phi, &
                l1_wt=l1,scale=1.0_dp,add_intercept=ins==1,offset=off,exposure=expo)
            if (other%status/=0) error stop 'rescaled fixed dispersion'
            call check(other%params,b,'rescaled dispersion and penalty')
        end if
        deallocate(y,x,off,expo,a,start,b,bf,cov,fm,selected,xx,g,w)
    end do
    close(u)
    ! Degenerate and exactly fitted designs: retain unpenalized zero intercept.
    smallx(:,1)=1.0_dp
    smallx(:,2)=[-2.0_dp,-1.0_dp,0.0_dp,0.0_dp,1.0_dp,2.0_dp]
    smally=1.0_dp
    fit=glm_power_fit_regularized(smally,smallx,'gamma',alpha_vector=[0.0_dp,1.0_dp],refit=.true.)
    if (fit%status/=0.or..not.fit%regularization%refitted) error stop 'exact fit'
    if (size(fit%regularization%selected)/=1) error stop 'retain unpenalized intercept'
    if (fit%regularization%selected(1)/=1) error stop 'selected intercept'
    call check(fit%params,[0.0_dp,0.0_dp],'exact fit coefficients')
    call check([fit%deviance,fit%pearson_scale],[0.0_dp,0.0_dp],'exact fit deviance and scale')
    ! A singular selected refit must not destroy the converged ridge result.
    smallx(:,2)=smallx(:,1)
    smally=[1.0_dp,1.2_dp,1.3_dp,1.5_dp,1.7_dp,2.0_dp]
    fit=glm_power_fit_regularized(smally,smallx,'gamma',alpha=0.2_dp,l1_wt=0.0_dp,refit=.true.)
    other=glm_power_fit_regularized(smally,smallx,'gamma',alpha=0.2_dp,l1_wt=0.0_dp)
    if (fit%status/=4.or..not.fit%converged.or.fit%regularization%refitted.or.other%status/=0) &
        error stop 'singular refit should preserve ridge fit'
    call check(fit%params,other%params,'preserved ridge estimate')
    ! Large penalties can select no coefficients; fixed-zero refit remains valid.
    fit=glm_power_fit_regularized(smally,smallx,'gamma',alpha=1.0e3_dp,refit=.true.)
    if (fit%status/=0.or..not.fit%regularization%refitted) error stop 'zero-coefficient refit'
    if (size(fit%regularization%selected)/=0) error stop 'empty model selection'
    call check(fit%params,[0.0_dp,0.0_dp],'empty model coefficients')
    ! At a nearly perfect fit, the deviance must not lose its quadratic term.
    smallx(:,2)=0.0_dp
    z=0.0_dp
    tiny_response=exp(1.0e-7_dp)
    do j=1,3
        select case(j)
        case(1)
            p=2.0_dp;family='gamma'
        case(2)
            p=3.0_dp;family='inverse_gaussian'
        case(3)
            p=1.9999999_dp;family='tweedie'
        end select
        fit=glm_power_fit_regularized(tiny_response,smallx,trim(family),var_power=p,alpha=100.0_dp)
        if (fit%status/=0) error stop 'tiny deviance fit'
        loss=real(size(tiny_response),dp)*1.0e-14_dp
        if (abs(fit%deviance/loss-1.0_dp)>3.0e-7_dp) error stop 'tiny deviance cancellation'
        checks=checks+1
    end do
    ! Saturated gamma log likelihood at small fixed dispersion (mpmath 60-digit reference).
    smally=1.0_dp
    fit=glm_power_fit_regularized(smally,smallx,'gamma',scale=1.0e-8_dp,alpha=100.0_dp)
    if (fit%status/=0) error stop 'small-scale gamma fit'
    call check([fit%llf],[49.748411027629059966_dp],'small-scale Gamma likelihood')
    ! Invalid domains and penalty controls must return an error, not a plausible fit.
    smally(1)=0.0_dp
    fit=glm_power_fit_regularized(smally,smallx,'gamma')
    if (fit%status==0) error stop 'Gamma response domain'
    fit=glm_power_fit_regularized(smally,smallx,'tweedie',var_power=2.0_dp)
    if (fit%status==0) error stop 'Tweedie variance power'
    fit=glm_power_fit_regularized(smally,smallx,'tweedie',var_power=1.5_dp,scale=0.0_dp)
    if (fit%status==0) error stop 'invalid scale'
    fit=glm_power_fit_regularized(smally,smallx,'tweedie',var_power=1.5_dp,exposure=z)
    if (fit%status==0) error stop 'invalid exposure'
    fit=glm_power_fit_regularized(smally,smallx,'tweedie',var_power=1.5_dp,alpha=-1.0_dp)
    if (fit%status==0) error stop 'invalid penalty'
    print '(a,i0,a,i0,a,es12.5)', 'PASS: ',ncases,' reference fits; ',checks,' numeric checks; max scaled error ',max_error
contains
    subroutine check(actual,expected,what)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: what
        if (size(actual)/=size(expected)) error stop 'check size'
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite result'
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        max_error=max(max_error,err)
        checks=checks+size(actual)
        if (err>2.0e-7_dp) then
            print *, 'case',id,trim(what),'error',err
            error stop 'reference mismatch'
        end if
    end subroutine check
end program test_glm_power_regularized
