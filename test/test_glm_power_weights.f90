! SPDX-License-Identifier: MIT
program test_glm_power_weights
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_gamma, glm_inverse_gaussian, glm_tweedie_log, glm_gamma_log, &
        glm_inverse_gaussian_log, glm_power_results
    implicit none
    type(glm_power_results) :: fit, second, expanded
    real(dp), allocatable :: y(:),x(:,:),off(:),expo(:),fw(:),vw(:),start(:),params(:),cov(:,:),mu(:),v(:), pred(:)
    real(dp) :: p,stats(8),err,maxerr,llref
    integer :: u,ul,n,k,kp,add,mode,fam,code,id,cases,i,j,checks,repchecks
    integer, allocatable :: idx(:)
    logical :: ok
    character(len=20) :: link
    maxerr=0.0_dp; checks=0; repchecks=0
    open(newunit=u,file='test/fixtures/glm_power_weights_reference.dat',status='old',action='read')
    open(newunit=ul,file='test/fixtures/glm_power_weights_llf_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) fam,code,n,k,kp,add,mode,p
        select case(code)
        case(0); link='log'
        case(1); link='inverse'
        case(2); link='identity'
        case(3); link='inverse_squared'
        end select
        allocate(y(n),x(n,k),off(n),expo(n),fw(n),vw(n),start(kp),params(kp),cov(kp,kp),mu(n),v(n))
        read(u,*) y
        read(u,*) off
        read(u,*) expo
        read(u,*) fw
        read(u,*) vw
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) start
        read(u,*) params
        do i=1,kp
            read(u,*) cov(i,:)
        end do
        read(u,*) mu
        read(u,*) v
        read(u,*) stats
        if (fam==4) read(ul,*) llref
        fit=run_fit(y,x,off,expo,fw,vw,.false.)
        second=run_fit(y,x,off,expo,fw,vw,.true.)
        call verify(fit)
        call verify(second)
        if (mode==0.or.mode==2) then
            allocate(idx(nint(sum(fw))))
            j=0
            do i=1,n
                idx(j+1:j+nint(fw(i)))=i
                j=j+nint(fw(i))
            end do
            expanded=run_fit(y(idx),x(idx,:),off(idx),expo(idx),spread(1.0_dp,1,size(idx)),vw(idx),.false.)
            if (expanded%status/=0) error stop 'replicated fit'
            do i=1,kp
                call check(expanded%params(i),fit%params(i),'replication params')
                do j=1,kp
                    call check(expanded%cov_params(i,j),fit%cov_params(i,j),'replication cov')
                end do
            end do
            call check(expanded%scale,fit%scale,'replication scale')
            call check(expanded%deviance,fit%deviance,'replication deviance')
            call check(expanded%llf,fit%llf,'replication loglike')
            repchecks=repchecks+1
            deallocate(idx)
        end if
        if (code==0) then
            if (fam==2) then
                second=glm_gamma_log(y,x,add_intercept=add==1,offset=off,exposure=expo,freq_weights=fw,var_weights=vw)
                call verify(second)
            else if (fam==3) then
                second=glm_inverse_gaussian_log(y,x,add_intercept=add==1,offset=off,exposure=expo, &
                    freq_weights=fw,var_weights=vw)
                call verify(second)
            end if
        end if
        deallocate(y,x,off,expo,fw,vw,start,params,cov,mu,v)
    end do
    close(u); close(ul)
    call edge_cases()
    call rescale_and_large()
    print *, 'Weighted GLM reference datasets:',cases,'; frequency replication:',repchecks
    print *, 'Numerical checks:',checks,'; maximum scaled discrepancy:',maxerr
contains
    function run_fit(yy,xx,oo,ee,ff,vv,use_start) result(r)
        real(dp), intent(in) :: yy(:),xx(:,:),oo(:),ee(:),ff(:),vv(:)
        logical, intent(in) :: use_start
        type(glm_power_results) :: r
        real(dp), allocatable :: initial(:),ex(:)
        if (use_start) initial=start
        if (code==0) ex=ee
        select case(fam)
        case(2)
            r=glm_gamma(yy,xx,link,add_intercept=add==1,offset=oo,exposure=ex, &
                start_params=initial,freq_weights=ff,var_weights=vv)
        case(3)
            r=glm_inverse_gaussian(yy,xx,link,add_intercept=add==1,offset=oo,exposure=ex, &
                start_params=initial,freq_weights=ff,var_weights=vv)
        case(4)
            r=glm_tweedie_log(yy,xx,p,add_intercept=add==1,offset=oo,exposure=ee, &
                freq_weights=ff,var_weights=vv)
        end select
    end function run_fit
    subroutine verify(r)
        type(glm_power_results), intent(in) :: r
        integer :: a,b
        if (r%status/=0.or..not.r%converged) then
            print *, 'Failed case',id,fam,code,trim(r%message)
            error stop 'weighted fit'
        end if
        if (r%nobs/=n) error stop 'nobs'
        if (any(r%freq_weights/=fw).or.any(r%var_weights/=vw)) error stop 'stored weights'
        call check(r%scale,stats(1),'scale')
        call check(r%pearson_chi2,stats(2),'pearson')
        call check(r%deviance,stats(3),'deviance')
        if (fam/=4) then
            call check(r%llf,stats(4),'llf')
            call check(r%aic,stats(5),'aic')
            call check(r%bic_llf,stats(6),'bic')
        else
            call check(r%llf,llref,'Tweedie llf')
            call check(r%aic,-2*llref+2*kp,'Tweedie AIC')
            call check(r%bic_llf,-2*llref+log(sum(fw))*kp,'Tweedie BIC')
        end if
        call check(r%df_resid,stats(7),'df')
        call check(r%nobs_effective,stats(8),'effective nobs')
        do a=1,kp
            call check(r%params(a),params(a),'params')
            call check(r%bse(a),sqrt(cov(a,a)),'bse')
            do b=1,kp
                call check(r%cov_params(a,b),cov(a,b),'cov')
            end do
        end do
        if (code==0) then
            pred=r%variance(x,offset=off,exposure=expo,valid=ok,var_weights=vw)
        else
            pred=r%variance(x,offset=off,valid=ok,var_weights=vw)
        end if
        if (.not.ok) error stop 'variance prediction'
        do a=1,n
            call check(r%fittedvalues(a),mu(a),'mean')
            call check(r%resid_response(a),y(a)-mu(a),'resid')
            call check(r%fitted_variance(a),v(a),'variance')
            call check(pred(a),v(a),'predicted variance')
        end do
    end subroutine verify
    subroutine check(a,b,label)
        real(dp), intent(in) :: a,b
        character(len=*), intent(in) :: label
        err=abs(a-b)/max(1.0_dp,abs(b))
        checks=checks+1; maxerr=max(maxerr,err)
        if (.not.ieee_is_finite(a).or.err>5.0e-7_dp) then
            print *, 'case',id,trim(label),a,b,err
            error stop 'numeric comparison'
        end if
    end subroutine check
    subroutine edge_cases()
        real(dp) :: xx(8,1),yy(8),ff(8),vv(8)
        xx(:,1)=[-1.0_dp,-0.6_dp,-0.3_dp,0.0_dp,0.2_dp,0.5_dp,0.7_dp,1.0_dp]
        yy=[1.0_dp,1.3_dp,1.1_dp,1.2_dp,1.7_dp,1.4_dp,1.5_dp,1.6_dp]
        ff=1.0_dp; vv=1.0_dp
        second=glm_gamma(yy,xx,add_intercept=.true.,freq_weights=ff(:7))
        if (second%status==0) error stop 'frequency shape'
        ff(1)=-1.0_dp
        second=glm_gamma(yy,xx,add_intercept=.true.,freq_weights=ff)
        if (second%status==0) error stop 'negative frequency'
        ff=0.0_dp
        second=glm_gamma(yy,xx,add_intercept=.true.,freq_weights=ff)
        if (second%status==0) error stop 'zero total frequency'
        ff=0.1_dp
        second=glm_gamma(yy,xx,add_intercept=.true.,freq_weights=ff)
        if (second%status==0) error stop 'insufficient effective observations'
        vv(1)=0.0_dp
        second=glm_gamma_log(yy,xx,add_intercept=.true.,var_weights=vv)
        if (second%status==0) error stop 'zero variance weight'
        vv=1.0_dp; ff=1.0_dp
        second=glm_gamma(yy,xx,add_intercept=.true.,freq_weights=ff,var_weights=vv)
        if (second%status/=0) error stop 'unit weights'
        fit=glm_gamma(yy,xx,add_intercept=.true.)
        if (fit%status/=0) error stop 'unweighted'
        do i=1,2
            call check(fit%params(i),second%params(i),'unit weights')
        end do
        pred=second%variance(xx,valid=ok,var_weights=vv(:7))
        if (ok.or..not.all(ieee_is_nan(pred))) error stop 'invalid prediction weights'
    end subroutine edge_cases
    subroutine rescale_and_large()
        integer, parameter :: nn=100000
        real(dp), allocatable :: xx(:,:), yy(:), ff(:), vv(:)
        integer :: a,b
        allocate(xx(nn,1),yy(nn),ff(nn),vv(nn))
        do a=1,nn
            xx(a,1)=sin(real(a,dp)*0.133_dp)
            yy(a)=exp(0.4_dp+0.2_dp*xx(a,1))*(1.0_dp+0.3_dp*cos(real(a,dp)*0.121_dp))
            ff(a)=real(mod(a,4),dp)
            vv(a)=1.0_dp+0.6_dp*cos(real(a,dp)*0.111_dp)
        end do
        do a=1,2
            if (a==1) then
                fit=glm_gamma_log(yy,xx,add_intercept=.true.,freq_weights=ff,var_weights=vv)
                second=glm_gamma_log(yy,xx,add_intercept=.true.,freq_weights=ff,var_weights=vv*1.0e-20_dp)
            else
                fit=glm_inverse_gaussian(yy,xx,add_intercept=.true.,freq_weights=ff,var_weights=vv)
                second=glm_inverse_gaussian(yy,xx,add_intercept=.true.,freq_weights=ff,var_weights=vv*1.0e-20_dp)
            end if
            if (fit%status/=0.or.second%status/=0) then
                print *,trim(fit%message),trim(second%message)
                error stop 'large weighted fit'
            end if
            do b=1,2
                call check(fit%params(b),second%params(b),'precision scaling params')
                call check(fit%bse(b),second%bse(b),'precision scaling bse')
            end do
            call check(fit%scale,second%scale*1.0e20_dp,'precision scaling dispersion')
            call check(fit%llf,second%llf,'precision scaling likelihood')
            call check(fit%df_resid,sum(ff)-2.0_dp,'large df')
        end do
        print *, 'Large weighted fits and uniform precision rescaling passed:',nn
    end subroutine rescale_and_large
end program test_glm_power_weights
