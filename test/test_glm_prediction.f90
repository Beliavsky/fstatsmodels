! SPDX-License-Identifier: MIT
program test_glm_prediction
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: glm_prediction_results, glm_prediction_from_params, &
        glm_results, glm_binomial, glm_poisson, glm_power_results, glm_gamma, glm_inverse_gaussian, &
        glm_gaussian, glm_tweedie, glm_negative_binomial_results, glm_negative_binomial
    implicit none
    type(glm_prediction_results) :: got,base
    type(glm_results) :: fit
    type(glm_power_results) :: pf
    type(glm_negative_binomial_results) :: nf
    real(dp), allocatable :: y(:),x(:,:),extra(:,:),beta(:),off(:),fw(:),vw(:),nt(:),counts(:,:), &
        newx(:,:),newoff(:),ref(:,:),b(:),cov(:,:),fitted(:)
    real(dp), parameter :: w(5)=[0.2_dp,0.8_dp,1.2_dp,2.0_dp,0.5_dp]
    real(dp) :: phi,vp,lp,a,maxerr,err,discard(2),expo(5),eta(5)
    integer :: u,v,nc,ic,n,k,m,mode,i,j,form,nn,checks,configs,endpoints,robust,exposures
    character(len=24) :: fam,link,ff,ll
    character(len=12) :: ct
    character(len=16), parameter :: whiches(3)=[character(len=16)::'mean','linear','var_unscaled']
    logical :: avg
    checks=0; configs=0; endpoints=0; robust=0; exposures=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/glm_general_score_reference.dat',status='old',action='read')
    open(newunit=v,file='test/fixtures/glm_prediction_reference.dat',status='old',action='read')
    read(u,*) nc; read(v,*) i
    if(i/=nc) error stop 'Fixture count mismatch'
    do ic=1,nc
        read(u,*) fam,link,mode,n,k,m,phi,vp,lp,a
        read(v,*) ff,ll
        if(ff/=fam.or.ll/=link) error stop 'Fixture mismatch'
        allocate(y(n),x(n,k),extra(n,m),beta(k),off(n),fw(n),vw(n),nt(n),counts(n,2))
        read(u,*) y; read(u,*) beta; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) nt
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,n
            read(u,*) extra(i,:)
        end do
        do i=1,6
            read(u,*) discard
        end do
        ct='nonrobust'
        if(mode==1) ct='HC0'
        counts(:,1)=anint(y*nt); counts(:,2)=nt-counts(:,1)
        select case(fam)
        case('binomial')
            if(mode==0) then
                fit=glm_binomial(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi,cov_type=ct)
            else
                fit=glm_binomial(counts,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi,cov_type=ct)
            end if
        case('poisson')
            fit=glm_poisson(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct)
        case('negative_binomial')
            if(link=='power') then
                nf=glm_negative_binomial(y,x(:,2:),add_intercept=.true.,alpha=a,link=link,link_power=lp,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct)
            else
                nf=glm_negative_binomial(y,x(:,2:),add_intercept=.true.,alpha=a,link=link,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct)
            end if
        case('gaussian')
            pf=glm_gaussian(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct)
        case('gamma')
            pf=glm_gamma(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct)
        case('inverse_gaussian')
            pf=glm_inverse_gaussian(y,x(:,2:),add_intercept=.true.,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi,cov_type=ct)
        case('tweedie')
            if(link=='power') then
                pf=glm_tweedie(y,x(:,2:),vp,add_intercept=.true.,link=link,link_power=lp,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct)
            else
                pf=glm_tweedie(y,x(:,2:),vp,add_intercept=.true.,link=link,offset=off, &
                    freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi,cov_type=ct)
            end if
        end select
        select case(fam)
        case('binomial','poisson')
            if(fit%status/=0) then
                print *,fam,link,fit%message; error stop 'Fit'
            end if
            b=fit%params; cov=fit%cov_params; fitted=fit%fittedvalues
            got=fit%get_prediction()
        case('negative_binomial')
            if(nf%status/=0) then
                print *,fam,link,nf%message; error stop 'NB fit'
            end if
            b=nf%params; cov=nf%cov_params; fitted=nf%fittedvalues
            got=nf%get_prediction()
        case default
            if(pf%status/=0) then
                print *,fam,link,pf%message; error stop 'Power fit'
            end if
            b=pf%params; cov=pf%cov_params; fitted=pf%fittedvalues
            got=pf%get_prediction()
        end select
        call check_status(got)
        call check(got%predicted,fitted,1.0e-10_dp)
        newx=x(:5,:); newx(:,2:)=0.8_dp*newx(:,2:); newoff=off(:5)+0.002_dp
        do j=1,3
            do form=0,2
                avg=form/=0; nn=5
                if(avg) nn=1
                allocate(ref(nn,7+k))
                do i=1,nn
                    read(v,*) ref(i,:)
                end do
                if(form==2) then
                    got=method(newx(:,2:),newoff,whiches(j),avg,w)
                else
                    got=method(newx(:,2:),newoff,whiches(j),avg)
                end if
                call check_status(got)
                if(got%which/=whiches(j).or.(got%average.neqv.avg)) error stop 'Prediction metadata'
                call check(got%predicted,ref(:,1)); call check(got%se,ref(:,2)); call check(got%var_pred,ref(:,2)**2)
                call check(got%delta_lower,ref(:,3)); call check(got%delta_upper,ref(:,4))
                if(any(got%endpoint_valid.neqv.(ref(:,7)>0.5_dp))) error stop 'Endpoint validity'
                if(j==1.and.form==0) then
                    do i=1,nn
                        if(got%endpoint_valid(i)) then
                            call check([got%lower(i),got%upper(i)],ref(i,5:6))
                            endpoints=endpoints+1
                        else
                            if(.not.ieee_is_nan(got%lower(i)).or..not.ieee_is_nan(got%upper(i))) error stop 'Invalid CI'
                        end if
                    end do
                else
                    call check(got%lower,ref(:,5)); call check(got%upper,ref(:,6))
                end if
                call check(reshape(got%jacobian,[nn*k]),reshape(ref(:,8:),[nn*k]))
                ! Direct API with the original full design must agree exactly with the method.
                if(form==2) then
                    base=glm_prediction_from_params(b,cov,newx,fam,link,newoff,alpha=0.10_dp, &
                        which=whiches(j),average=avg,agg_weights=w,variance_power=vp,link_power=lp,nb_alpha=a)
                else
                    base=glm_prediction_from_params(b,cov,newx,fam,link,newoff,alpha=0.10_dp, &
                        which=whiches(j),average=avg,variance_power=vp,link_power=lp,nb_alpha=a)
                end if
                call check_status(base); call check(got%predicted,base%predicted,1.0e-12_dp)
                call check(got%se,base%se,1.0e-12_dp)
                configs=configs+1
                if(mode==1) robust=robust+1
                deallocate(ref)
            end do
        end do
        if(link=='log'.and.fam/='binomial') then
            expo=1.05_dp+w/10.0_dp
            got=method(newx(:,2:),newoff,'mean',.false.,exposure=expo)
            base=method(newx,newoff+log(expo),'mean',.false.)
            call check_status(got); call check_status(base)
            call check(got%predicted,base%predicted,1.0e-12_dp); call check(got%se,base%se,1.0e-12_dp)
            exposures=exposures+1
        end if
        deallocate(y,x,extra,beta,off,fw,vw,nt,counts,newx,newoff,b,cov,fitted)
    end do
    close(u); close(v)
    call edge_cases()
    print *, 'PASS: datasets, configurations, robust configurations, endpoints, exposures, checks:', &
        nc,configs,robust,endpoints,exposures,checks
    print *, 'Maximum scaled error:',maxerr
contains
    function method(xx,oo,wh,average,weights,exposure) result(p)
        real(dp), intent(in) :: xx(:,:),oo(:)
        character(len=*), intent(in) :: wh
        logical, intent(in) :: average
        real(dp), intent(in), optional :: weights(:),exposure(:)
        type(glm_prediction_results) :: p
        select case(fam)
        case('binomial','poisson')
            p=fit%get_prediction(xx,oo,exposure,alpha=0.10_dp,which=trim(wh),average=average,agg_weights=weights)
        case('negative_binomial')
            p=nf%get_prediction(xx,oo,exposure,alpha=0.10_dp,which=trim(wh),average=average,agg_weights=weights)
        case default
            p=pf%get_prediction(xx,oo,exposure,alpha=0.10_dp,which=trim(wh),average=average,agg_weights=weights)
        end select
    end function
    subroutine check_status(p)
        type(glm_prediction_results), intent(in) :: p
        if(p%status/=0) then
            print *,ic,fam,link,j,form,p%message; error stop 'Prediction status'
        end if
    end subroutine
    subroutine check(actual,expected,tol)
        real(dp), intent(in) :: actual(:),expected(:)
        real(dp), intent(in), optional :: tol
        real(dp) :: threshold,e
        threshold=2.0e-7_dp
        if(present(tol)) threshold=tol
        if(size(actual)/=size(expected)) error stop 'Size mismatch'
        if(.not.all(ieee_is_finite(actual))) error stop 'Nonfinite comparison'
        e=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        maxerr=max(maxerr,e); checks=checks+size(actual)
        if(e>threshold) then
            print *,ic,fam,link,j,form,e,threshold; print *,actual; print *,expected
            error stop 'Numerical comparison'
        end if
    end subroutine
    subroutine edge_cases()
        type(glm_results) :: emptyfit
        real(dp) :: xx(2,1),bb(1),cc(1,1),nan
        xx(:,1)=[1.0_dp,2.0_dp]; bb=0.2_dp; cc=1.0_dp
        got=glm_prediction_from_params(bb,cc,xx,'gaussian','inverse')
        call check_status(got)
        if(any(got%endpoint_valid).or.any(.not.ieee_is_nan(got%lower))) error stop 'Inverse pole not detected'
        got=glm_prediction_from_params(bb,cc,xx,'binomial','identity')
        call check_status(got)
        if(any(got%endpoint_valid)) error stop 'Invalid probability endpoint'
        got=glm_prediction_from_params(bb,cc,xx,'binomial','identity',average=.true.,agg_weights=[1.0_dp,-1.0_dp])
        call check_status(got); call check(got%predicted,[-0.1_dp]); call check(got%se,[0.5_dp])
        got=glm_prediction_from_params(bb,cc,xx,'gaussian','identity',alpha=1.0_dp)
        if(got%status==0) error stop 'Invalid alpha'
        got=glm_prediction_from_params(bb,cc,xx,'gaussian','identity',agg_weights=[1.0_dp,1.0_dp])
        if(got%status==0) error stop 'Weights without averaging'
        got=glm_prediction_from_params(bb,cc,xx,'gaussian','identity',average=.true.,agg_weights=[1.0_dp])
        if(got%status==0) error stop 'Invalid weights length'
        got=glm_prediction_from_params(bb,cc,xx,'gaussian','identity',which='invalid')
        if(got%status==0) error stop 'Invalid which'
        got=glm_prediction_from_params(bb,-cc,xx,'gaussian','identity')
        if(got%status==0) error stop 'Negative prediction variance'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        got=glm_prediction_from_params(bb,cc,xx,'gaussian','identity',offset=[nan,0.0_dp])
        if(got%status==0) error stop 'Nonfinite offset'
        got=emptyfit%get_prediction(xx)
        if(got%status==0) error stop 'Unfitted model'
        ! Zero coefficients (offset-only) have zero inference variance.
        got=glm_prediction_from_params(bb(:0),cc(:0,:0),xx(:,:0),'poisson','log',offset=[0.0_dp,log(2.0_dp)])
        call check_status(got); call check(got%predicted,[1.0_dp,2.0_dp]); call check(got%se,[0.0_dp,0.0_dp])
    end subroutine
end program
