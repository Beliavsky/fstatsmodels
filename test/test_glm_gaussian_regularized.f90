! SPDX-License-Identifier: MIT
program test_glm_gaussian_regularized
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_is_finite
    use statsmodels, only: glm_gaussian_fit_regularized,glm_power_fit_regularized,glm_power_regularized_results, &
        binary_marginal_effects_results
    implicit none
    type(glm_power_regularized_results) :: fit,other
    type(binary_marginal_effects_results) :: margins
    real(dp), allocatable :: y(:),x(:,:),off(:),expo(:),fw(:),vw(:),a(:),start(:),b(:),bf(:),fm(:),cov(:,:), &
        design(:,:),eta(:),mu(:),der(:),g(:),pred(:)
    integer, allocatable :: selected(:),idx(:)
    real(dp) :: phi,l1,stats(7),maxerr,kkt,ratio,xx(6,2),yy(6),oo(6),aa(2),ww(6)
    integer :: id,lid,n,k,ins,rf,fixed,m,aut,i,j,u,ncases,checks,reps,autos,empty,refits
    character(len=20) :: link
    logical :: valid
    checks=0; reps=0; autos=0; empty=0; refits=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/glm_gaussian_regularized_reference.dat',status='old',action='read')
    read(u,*) ncases
    do id=1,ncases
        read(u,*) lid,n,k,ins,rf,fixed,phi,l1,m,aut
        select case(lid)
        case(0); link='identity'
        case(1); link='log'
        case default; link='inverse'
        end select
        allocate(y(n),x(n,k-ins),off(n),expo(n),fw(n),vw(n),a(k),start(k),b(k),bf(k),fm(n),cov(k,k), &
            selected(m),design(n,k))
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
        if (ins==1) then
            design(:,1)=1.0_dp; design(:,2:)=x
        else
            design=x
        end if
        fit=run(y,x,off,expo,fw,vw,a,start)
        call verify(fit)
        if (rf==1) then
            refits=refits+1
            if (m==0) empty=empty+1
        end if
        if (aut==1) then
            other=run(y,x,off,expo,fw,vw,a)
            call verify(other)
            autos=autos+1
        end if
        ! Verify the KKT conditions independently of the shared solver.
        eta=matmul(design,fit%regularization%penalized_params)+off+log(expo)
        select case(lid)
        case(0); mu=eta; der=0.0_dp*mu+1.0_dp
        case(1); mu=exp(eta); der=mu
        case default; mu=1.0_dp/eta; der=-mu**2
        end select
        g=matmul(transpose(design),fw*vw*(mu-y)*der)/(real(n,dp)*phi) &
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
            call check([other%deviance,other%llf,other%scale],[fit%deviance,fit%llf,fit%scale],'replicated diagnostics')
            if (rf==1) then
                call check(reshape(other%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'replicated covariance')
                call check([other%df_resid,other%pearson_scale],[fit%df_resid,fit%pearson_scale],'replicated df and scale')
            end if
            reps=reps+1; deallocate(idx)
        end if
        if (lid==1) then
            if (fixed==1) then
                other=glm_gaussian_fit_regularized(y,x,alpha_vector=a,l1_wt=l1,scale=phi,add_intercept=ins==1, &
                    offset=off+log(expo),start_params=start,refit=rf==1,link=link,freq_weights=fw,var_weights=vw, &
                    refit_scale=0.42_dp)
            else
                other=glm_gaussian_fit_regularized(y,x,alpha_vector=a,l1_wt=l1,scale=phi,add_intercept=ins==1, &
                    offset=off+log(expo),start_params=start,refit=rf==1,link=link,freq_weights=fw,var_weights=vw)
            end if
            call verify(other)
        end if
        deallocate(y,x,off,expo,fw,vw,a,start,b,bf,fm,cov,selected,design,eta,mu,der,g)
    end do
    close(u)
    ! Scalar penalty, family dispatch, zero-frequency invariance and rank-deficient ridge.
    xx(:,1)=1.0_dp; xx(:,2)=[-1.0_dp,0.0_dp,1.0_dp,-1.0_dp,0.0_dp,1.0_dp]
    yy=[-1.0_dp,0.3_dp,1.1_dp,-0.8_dp,-0.2_dp,1.4_dp]; oo=0.0_dp
    aa=0.1_dp; ww=[1.0_dp,0.0_dp,2.0_dp,0.5_dp,0.0_dp,1.0_dp]
    fit=glm_gaussian_fit_regularized(yy,xx,alpha=0.1_dp,freq_weights=ww,refit=.true.)
    other=glm_power_fit_regularized(yy,xx,'gaussian',alpha_vector=aa,freq_weights=ww,refit=.true.)
    if (fit%status/=0.or.other%status/=0) error stop 'scalar/default family dispatch'
    call check(fit%params,other%params,'family alias')
    call check([fit%scale,fit%llf],[other%scale,other%llf],'family alias likelihood')
    yy(2)=10.0_dp; yy(5)=-10.0_dp
    other=glm_gaussian_fit_regularized(yy,xx,alpha=0.1_dp,freq_weights=ww,refit=.true.)
    if (other%status/=0) error stop 'zero frequency response change'
    call check(fit%params,other%params,'zero frequency coefficients')
    call check([fit%scale,fit%llf],[other%scale,other%llf],'zero frequency likelihood')
    margins=fit%get_margeff()
    if (margins%status/=0) error stop 'refitted identity margins'
    ! Identity can have zero/negative means; log may have negative responses.
    yy=[-0.1_dp,1.1_dp,1.3_dp,0.8_dp,1.2_dp,1.4_dp]
    fit=glm_gaussian_fit_regularized(yy,xx,alpha=0.1_dp,link='log')
    if (fit%status/=0) then
        print *,fit%status,fit%message,fit%regularization%kkt_inf_norm
        error stop 'log with negative responses'
    end if
    fit=glm_gaussian_fit_regularized(yy,xx,alpha=0.1_dp,link='inverse',start_params=[0.0_dp,0.0_dp])
    if (fit%status==0) error stop 'inverse singular start'
    fit=glm_gaussian_fit_regularized(yy,xx,link='identity',exposure=oo+1.0_dp)
    if (fit%status==0) error stop 'invalid exposure link'
    fit=glm_gaussian_fit_regularized(yy,xx,freq_weights=-ww)
    if (fit%status==0) error stop 'negative frequency'
    fit=glm_gaussian_fit_regularized(yy,xx,scale=0.0_dp)
    if (fit%status==0) error stop 'invalid penalty scale'
    fit=glm_gaussian_fit_regularized(yy,xx,refit_scale=-1.0_dp)
    if (fit%status==0) error stop 'invalid refit scale'
    ww=0.0_dp; ww(3)=0.5_dp
    fit=glm_gaussian_fit_regularized(yy,xx,alpha=0.2_dp,l1_wt=0.0_dp,freq_weights=ww)
    if (fit%status/=0.or.fit%nobs_effective/=0.5_dp) error stop 'underdetermined ridge'
    ! Full-rank known-scale selected refit with nonpositive effective residual df.
    ww=0.0_dp; ww(1:3)=0.5_dp
    fit=glm_gaussian_fit_regularized(yy,xx,alpha=0.1_dp,l1_wt=0.0_dp,refit=.true.,freq_weights=ww,refit_scale=0.7_dp)
    if (fit%status/=0.or.fit%has_pearson_scale.or.fit%scale/=0.7_dp) error stop 'known-scale small effective n'
    fit=glm_gaussian_fit_regularized(yy,xx,alpha=0.1_dp,l1_wt=0.0_dp,refit=.true.,freq_weights=ww)
    if (fit%status==0) error stop 'undefined estimated refit dispersion'
    print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,es12.5)', 'PASS: ',ncases,' datasets; ',autos,' auto starts; ',reps, &
        ' replications; ',refits,' refits; ',empty,' empty refits; ',checks,' comparisons; max scaled error ',maxerr
contains
    function run(yy,xxx,oo,ee,ff,vv,aa,ss) result(r)
        real(dp), intent(in) :: yy(:),xxx(:,:),oo(:),ee(:),ff(:),vv(:),aa(:)
        real(dp), intent(in), optional :: ss(:)
        type(glm_power_regularized_results) :: r
        real(dp), allocatable :: exposure(:),rs
        if (lid==1) exposure=ee
        if (fixed==1) rs=0.42_dp
        r=glm_gaussian_fit_regularized(yy,xxx,alpha_vector=aa,l1_wt=l1,scale=phi,add_intercept=ins==1, &
            offset=oo,exposure=exposure,start_params=ss,refit=rf==1,link=link,freq_weights=ff,var_weights=vv,refit_scale=rs)
    end function run
    subroutine verify(r)
        type(glm_power_regularized_results), intent(in) :: r
        real(dp), allocatable :: ep(:)
        if (r%status/=0) then
            print *,id,lid,r%status,trim(r%message),r%regularization%kkt_inf_norm
            error stop 'Gaussian regularized fit'
        end if
        if (.not.r%converged.or.(r%regularization%refitted.neqv.(rf==1))) error stop 'fit flags'
        if (size(r%regularization%selected)/=m) error stop 'selection count'
        if (any(r%regularization%selected/=selected)) error stop 'selected coefficients'
        call check(r%regularization%penalized_params,b,'penalized')
        call check(r%params,bf,'final coefficients')
        call check(r%fittedvalues,fm,'means')
        call check(r%resid_response,y-fm,'residuals')
        call check(r%fitted_variance,stats(5)/vw,'variance')
        call check([r%scale,r%llf,r%deviance,r%pearson_chi2],[stats(5),stats(2),stats(1),stats(1)],'diagnostics')
        call check([r%regularization%objective,r%regularization%penalty],stats(3:4),'penalty objective')
        call check([r%nobs_effective],[sum(fw)],'effective frequency')
        if (r%nobs/=n) error stop 'physical count'
        if (lid==1) ep=expo
        pred=r%predict(x,off,ep,valid=valid)
        if (.not.valid) error stop 'predict'
        call check(pred,fm,'predict')
        pred=r%variance(x,off,ep,valid=valid,var_weights=vw)
        if (.not.valid) error stop 'variance predict'
        call check(pred,stats(5)/vw,'predicted variance')
        if (rf==1) then
            if (.not.r%has_pearson_scale) error stop 'missing Pearson scale'
            call check([r%df_resid,r%pearson_scale],stats(6:7),'df and Pearson')
            call check(reshape(r%cov_params,[k*k]),reshape(cov,[k*k]),'covariance')
            call check(reshape(r%regularization%cov_params,[k*k]),reshape(cov,[k*k]),'nested covariance')
            call check(r%bse,sqrt([(cov(j,j),j=1,k)]),'standard errors')
            call check([r%aic,r%bic_llf],[-2.0_dp*stats(2)+2.0_dp*m,-2.0_dp*stats(2)+log(sum(fw))*m],'AIC BIC')
        else
            if (allocated(r%cov_params).or.r%has_pearson_scale) error stop 'spurious inference'
            if (.not.ieee_is_nan(r%aic)) error stop 'unrefitted AIC'
        end if
    end subroutine verify
    subroutine check(got,want,label)
        real(dp), intent(in) :: got(:),want(:)
        character(len=*), intent(in) :: label
        real(dp) :: e
        if (size(got)/=size(want)) error stop 'comparison shape'
        if (.not.all(ieee_is_finite(got))) error stop 'nonfinite comparison'
        e=maxval(abs(got-want)/(1.0_dp+abs(want)))
        maxerr=max(maxerr,e); checks=checks+size(got)
        if (e>3.0e-7_dp) then
            print *,id,lid,label,e
            error stop 'reference difference'
        end if
    end subroutine check
end program test_glm_gaussian_regularized
