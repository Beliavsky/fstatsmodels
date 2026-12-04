! SPDX-License-Identifier: MIT
program test_glm_tweedie_eql
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use statsmodels, only: glm_tweedie, glm_tweedie_log, glm_power_results, &
        glm_tweedie_fit_regularized, glm_power_regularized_results, tweedie_loglike, tweedie_loglike_obs
    implicit none
    integer :: u,no,nc,i,j,id,n,k,ie,ifixed,ir,checks
    real(dp) :: p,a,phi,l1,v,y0,mu0,w,expected,err,maxerr,obs_error,st(5),rst(5)
    real(dp), allocatable :: y(:),x(:,:),off(:),fw(:),vw(:),start(:),pen(:),b(:),mu(:),cov(:,:),hc(:,:), &
        pb(:),fb(:),fm(:),rcov(:,:)
    type(glm_power_results) :: fit,robust,legacy,bad
    type(glm_power_regularized_results) :: reg
    character(len=20) :: lk
    checks=0; maxerr=0.0_dp; id=0
    open(newunit=u,file='test/fixtures/glm_tweedie_eql_reference.dat',status='old',action='read')
    read(u,*) no
    do i=1,no
        read(u,*) p,ie,y0,mu0,phi,w,expected
        call check([tweedie_loglike_obs(y0,mu0,p,phi,w,ie==1)],[expected],'observation',3.0e-11_dp)
    end do
    obs_error=maxerr
    read(u,*) nc
    do id=1,nc
        read(u,*) p,a,ie,ifixed,ir,l1,phi,n,k
        allocate(y(n),x(n,k-1),off(n),fw(n),vw(n),start(k),pen(k),b(k),mu(n),cov(k,k),hc(k,k), &
            pb(k),fb(k),fm(n),rcov(k,k))
        read(u,*) y; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) start; read(u,*) pen
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) b; read(u,*) mu; read(u,*) st
        do j=1,k
            read(u,*) cov(j,:)
        end do
        do j=1,k
            read(u,*) hc(j,:)
        end do
        read(u,*) pb; read(u,*) fb; read(u,*) fm; read(u,*) rst
        do j=1,k
            read(u,*) rcov(j,:)
        end do
        lk='power'
        if (a==0.0_dp) lk='log'
        if (a==1.0_dp) lk='identity'
        if (a==-1.0_dp) lk='inverse'
        fit=ordinary('nonrobust'); robust=ordinary('HC0')
        call success(fit,'ordinary'); call success(robust,'robust')
        if (fit%eql.neqv.(ie==1)) error stop 'EQL metadata'
        call check(fit%params,b,'params'); call check(fit%fittedvalues,mu,'fitted values')
        call check([fit%scale,fit%deviance,fit%pearson_chi2,fit%df_resid],st(:4),'ordinary diagnostics')
        call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),'Fisher covariance')
        call check(reshape(robust%cov_params,[k*k]),reshape(hc,[k*k]),'HC0 covariance')
        call check(fit%fitted_variance,fit%scale*mu**p/vw,'weighted variance')
        call check([fit%llf],[st(5)],'ordinary likelihood')
        call check([fit%aic,fit%bic_llf],[-2.0_dp*st(5)+2.0_dp*k,-2.0_dp*st(5)+log(sum(fw))*k],'AIC/BIC')
        if (a==0.0_dp) then
            if (ifixed==1) then
                legacy=glm_tweedie_log(y,x,p,add_intercept=.true.,offset=off,freq_weights=fw,var_weights=vw, &
                    eql=ie==1,fixed_scale=phi)
            else
                legacy=glm_tweedie_log(y,x,p,add_intercept=.true.,offset=off,freq_weights=fw,var_weights=vw,eql=ie==1)
            end if
            call success(legacy,'legacy'); call check(legacy%params,b,'legacy API')
            call check([legacy%llf],[st(5)],'legacy likelihood')
        end if
        if (lk=='power') then
            reg=glm_tweedie_fit_regularized(y,x,p,alpha_vector=pen,l1_wt=l1,scale=phi,add_intercept=.true., &
                offset=off,freq_weights=fw,var_weights=vw,link=lk,link_power=a,eql=ie==1,refit=ir==1,start_params=start)
        else
            reg=glm_tweedie_fit_regularized(y,x,p,alpha_vector=pen,l1_wt=l1,scale=phi,add_intercept=.true., &
                offset=off,freq_weights=fw,var_weights=vw,link=lk,eql=ie==1,refit=ir==1,start_params=start)
        end if
        if (reg%status/=0) then
            print *,id,p,lk,reg%message
            error stop 'regularized fit'
        end if
        if (reg%eql.neqv.(ie==1)) error stop 'regularized EQL metadata'
        call check(reg%regularization%penalized_params,pb,'penalized params',2.0e-7_dp)
        call check(reg%params,fb,'regularized final params',2.0e-7_dp)
        call check(reg%fittedvalues,fm,'regularized fitted values',2.0e-7_dp)
        call check([reg%deviance,reg%pearson_chi2,reg%llf],rst(:3),'regularized diagnostics',2.0e-7_dp)
        if (ir==1) then
            if (.not.reg%regularization%refitted) error stop 'missing refit'
            call check(reshape(reg%cov_params,[k*k]),reshape(rcov,[k*k]),'refitted covariance',2.0e-7_dp)
            call check([reg%df_resid,reg%pearson_scale],rst(4:),'refitted df and Pearson scale',2.0e-7_dp)
        end if
        deallocate(y,x,off,fw,vw,start,pen,b,mu,cov,hc,pb,fb,fm,rcov)
    end do
    close(u)
    if (.not.ieee_is_nan(tweedie_loglike_obs(0.0_dp,1.0_dp,1.5_dp,1.0_dp,eql=.true.))) error stop 'EQL zero'
    v=tweedie_loglike([0.0_dp,2.0_dp],[1.0_dp,1.5_dp],1.5_dp,0.7_dp,[0.0_dp,1.5_dp],eql=.true.)
    call check([v],[1.5_dp*tweedie_loglike_obs(2.0_dp,1.5_dp,1.5_dp,0.7_dp,eql=.true.)],'EQL omitted zero')
    if (.not.ieee_is_nan(tweedie_loglike_obs(1.0_dp,1.0_dp,2.5_dp,1.0_dp,eql=.true.))) error stop 'EQL power'
    allocate(x(6,1),y(6)); x(:,1)=[-0.5_dp,0.5_dp,-0.3_dp,0.3_dp,-0.1_dp,0.1_dp]
    y=[1.0_dp,1.0_dp,1.3_dp,1.3_dp,0.9_dp,0.9_dp]
    bad=glm_tweedie(y,x,2.5_dp,add_intercept=.true.,eql=.true.)
    if (bad%status==0) error stop 'invalid EQL power fit'
    bad=glm_tweedie(y,x,1.5_dp,add_intercept=.true.,fixed_scale=-1.0_dp)
    if (bad%status==0) error stop 'invalid fixed scale'
    bad=glm_tweedie(y,x,4.5_dp,add_intercept=.true.)
    if (bad%status==0) error stop 'unsupported power'
    y=1.5_dp
    fit=glm_tweedie(y,x,1.0_dp,add_intercept=.true.,fixed_scale=1.0_dp)
    call success(fit,'fixed-scale constant response log fit')
    call check([fit%scale,fit%params(1),fit%params(2)],[1.0_dp,log(1.5_dp),0.0_dp],'fixed-scale constant response')
    fit=glm_tweedie(y,x,2.0_dp,add_intercept=.true.,link='identity',fixed_scale=0.5_dp)
    call success(fit,'fixed-scale constant response identity fit')
    call check([fit%scale,fit%params(1),fit%params(2)],[0.5_dp,1.5_dp,0.0_dp],'fixed-scale identity constant')
    y=[0.0_dp,0.0_dp,1.3_dp,1.3_dp,0.9_dp,0.9_dp]
    fit=glm_tweedie(y,x,1.5_dp,add_intercept=.true.,eql=.true.)
    call success(fit,'EQL zero response fit')
    if (.not.ieee_is_nan(fit%llf)) error stop 'EQL zero response fit likelihood'
    bad=glm_tweedie(y,x,2.0_dp,add_intercept=.true.)
    if (bad%status==0) error stop 'Gamma zero response'
    reg=glm_tweedie_fit_regularized(y,x,2.0_dp,add_intercept=.true.)
    if (reg%status==0) error stop 'regularized Gamma zero response'
    print '(a,i0,a,es12.4)', 'PASS EQL and endpoints: ',no,' observations; max scaled error ',obs_error
    print '(a,i0,a,i0,a,es12.4)', 'PASS expanded Tweedie: ',nc,' ordinary/regularized datasets; ',checks, &
        ' numerical checks; max scaled error ',maxerr
contains
    function ordinary(ct) result(r)
        character(len=*), intent(in) :: ct
        type(glm_power_results) :: r
        if (lk=='power') then
            if (ifixed==1) then
                r=glm_tweedie(y,x,p,link=lk,link_power=a,add_intercept=.true.,offset=off, &
                    start_params=start,freq_weights=fw,var_weights=vw,eql=ie==1,fixed_scale=phi,cov_type=ct)
            else
                r=glm_tweedie(y,x,p,link=lk,link_power=a,add_intercept=.true.,offset=off, &
                    start_params=start,freq_weights=fw,var_weights=vw,eql=ie==1,cov_type=ct)
            end if
        else
            if (ifixed==1) then
                r=glm_tweedie(y,x,p,link=lk,add_intercept=.true.,offset=off,start_params=start, &
                    freq_weights=fw,var_weights=vw,eql=ie==1,fixed_scale=phi,cov_type=ct)
            else
                r=glm_tweedie(y,x,p,link=lk,add_intercept=.true.,offset=off,start_params=start, &
                    freq_weights=fw,var_weights=vw,eql=ie==1,cov_type=ct)
            end if
        end if
    end function ordinary
    subroutine success(r,label)
        type(glm_power_results), intent(in) :: r
        character(len=*), intent(in) :: label
        if (r%status/=0) then
            print *,id,p,trim(label),r%message
            error stop 'ordinary fit failed'
        end if
    end subroutine success
    subroutine check(actual,reference,label,tol)
        real(dp), intent(in) :: actual(:),reference(:)
        character(len=*), intent(in) :: label
        real(dp), intent(in), optional :: tol
        real(dp) :: t
        integer :: z
        t=2.0e-8_dp
        if (present(tol)) t=tol
        if (size(actual)/=size(reference)) error stop 'shape'
        do z=1,size(actual)
            if (ieee_is_nan(reference(z))) then
                if (.not.ieee_is_nan(actual(z))) error stop 'expected NaN'
                cycle
            end if
            if (.not.ieee_is_finite(actual(z))) error stop 'unexpected nonfinite value'
            err=abs(actual(z)-reference(z))/(1.0_dp+abs(reference(z)))
            checks=checks+1; maxerr=max(maxerr,err)
            if (err>t) then
                print *,id,p,trim(label),z,actual(z),reference(z),err
                error stop 'reference mismatch'
            end if
        end do
    end subroutine check
end program test_glm_tweedie_eql
