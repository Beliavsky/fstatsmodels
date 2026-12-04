! SPDX-License-Identifier: MIT
program test_glm_nb_regularized
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_nb_regularized_results, glm_negative_binomial_fit_regularized
    implicit none
    type(glm_nb_regularized_results) :: fit, expanded, alternate
    real(dp), allocatable :: y(:),x(:,:),off(:),fw(:),vw(:),expo(:),a(:),start(:),b(:),final(:)
    real(dp), allocatable :: cov(:,:),mu(:),resid(:),variance(:),pzero(:),prediction(:),xx(:,:)
    integer, allocatable :: idx(:),sel(:)
    real(dp) :: stats(10), l1, dispersion, power, maxerr, ratio, tinyx(5,7), tinyy(5), base(5,1)
    integer :: u,cases,id,lid,n,k,add,mode,refit,scalar,started,i,j,checks,repchecks,equivchecks,empty
    character(len=20), parameter :: links(9)=[character(len=20) :: &
        'log','identity','cloglog','negative_binomial','power','power','power','power','power']
    maxerr=0.0_dp; checks=0; repchecks=0; equivchecks=0; empty=0
    open(newunit=u,file='test/fixtures/glm_nb_regularized_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) lid,n,k,add,mode,refit,scalar,started
        read(u,*) l1,dispersion,power
        allocate(y(n),x(n,k),off(n),fw(n),vw(n),expo(n),a(k),start(k),b(k),final(k),sel(k))
        allocate(cov(k,k),mu(n),resid(n),variance(n),pzero(n))
        read(u,*) y
        read(u,*) off
        read(u,*) fw
        read(u,*) vw
        read(u,*) expo
        read(u,*) a
        read(u,*) start
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) b
        read(u,*) final
        read(u,*) sel
        do i=1,k
            read(u,*) cov(i,:)
        end do
        read(u,*) mu
        read(u,*) resid
        read(u,*) variance
        read(u,*) pzero
        read(u,*) stats
        xx=x(:,1+add:)
        fit=run_fit(y,xx,off,fw,vw,a,expo)
        call success(fit)
        call check(fit%params,final,'parameters')
        call check(fit%regularization%penalized_params,b,'penalized coefficients')
        if (size(fit%regularization%selected)/=sum(sel)) error stop 'selection size'
        if (any(fit%regularization%selected/=pack([(i,i=1,k)],sel==1))) error stop 'selected indices'
        call check(fit%fittedvalues,mu,'means')
        call check(fit%resid_response,resid,'response residual')
        call check(fit%fitted_variance,variance,'response variance')
        call check(fit%zero_probability,pzero,'zero probability')
        call check([fit%alpha],[dispersion],'fixed dispersion')
        call check([fit%link_power],[power],'link power')
        call check(statistics(fit),stats(:7),'diagnostics')
        if (fit%regularization%kkt_inf_norm>1.01e-9_dp) error stop 'KKT'
        call check(fit%freq_weights,fw,'saved frequency')
        call check(fit%var_weights,vw,'saved variance')
        if (fit%link/=links(lid)) error stop 'link identifier'
        prediction=fit%predict(xx,offset=off+log(expo))
        call check(prediction,mu,'prediction')
        if (fit%nobs/=n.or.(fit%inserted_intercept.neqv.(add==1))) error stop 'dimensions'
        if (refit==1) then
            if (.not.fit%regularization%refitted) error stop 'refit missing'
            call check(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),'refit covariance')
            call check(fit%bse,[(sqrt(cov(i,i)),i=1,k)],'standard errors')
            call check([fit%df_resid,fit%aic,fit%bic_llf],stats(8:),'refit diagnostics')
            do i=1,k
                if (sel(i)==0) then
                    if (.not.ieee_is_nan(fit%zvalues(i)).or..not.ieee_is_nan(fit%pvalues(i))) error stop 'excluded inference'
                else
                    call check([fit%zvalues(i),fit%pvalues(i)], &
                        [final(i)/sqrt(cov(i,i)),erfc(abs(final(i)/sqrt(cov(i,i)))/sqrt(2.0_dp))],'refit inference')
                end if
            end do
            if (sum(sel)==0) empty=empty+1
        else
            if (fit%regularization%refitted.or.allocated(fit%cov_params).or.allocated(fit%bse)) error stop 'unexpected inference'
            if (.not.ieee_is_nan(fit%aic).or..not.ieee_is_nan(fit%bic_llf)) error stop 'unexpected IC'
        end if
        ! Integer-frequency expansion: penalize by n/nrep so both problems
        ! have identical unnormalized likelihood and penalty.
        if (mode/=1) then
            allocate(idx(nint(sum(fw))))
            j=0
            do i=1,n
                idx(j+1:j+nint(fw(i)))=i
                j=j+nint(fw(i))
            end do
            ratio=real(n,dp)/real(j,dp)
            expanded=run_fit(y(idx),xx(idx,:),off(idx),spread(1.0_dp,1,j),vw(idx),a*ratio,expo(idx))
            call success(expanded)
            call check(expanded%params,fit%params,'replicated coefficients')
            call check(expanded%regularization%penalized_params,fit%regularization%penalized_params,'replicated penalized')
            call check([expanded%llf,expanded%deviance,expanded%pearson_chi2], &
                [fit%llf,fit%deviance,fit%pearson_chi2],'replicated diagnostics')
            if (refit==1) then
                call check(reshape(expanded%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'replicated covariance')
                call check([expanded%df_resid],[fit%df_resid],'replicated df')
            end if
            repchecks=repchecks+1
            deallocate(idx)
        end if
        if (lid==1) then
            ! The exposure argument is exactly equivalent to a log-offset.
            alternate=run_fit(y,xx,off+log(expo),fw,vw,a,spread(1.0_dp,1,n))
            call success(alternate)
            call check(alternate%params,fit%params,'exposure equivalence')
            call check(alternate%regularization%penalized_params,fit%regularization%penalized_params,'exposure penalized')
            if (refit==1) call check(reshape(alternate%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'exposure cov')
            equivchecks=equivchecks+1
        end if
        deallocate(y,x,xx,off,fw,vw,expo,a,start,b,final,sel,cov,mu,resid,variance,pzero)
    end do
    close(u)
    ! Intercept-only NB2, underdetermined ridge, validation and empty refits.
    id=cases+1; lid=1
    tinyx=reshape([(sin(real(i,dp)),i=1,35)],[5,7]); tinyy=[1.0_dp,2.0_dp,3.0_dp,1.0_dp,3.0_dp]
    base=1.0_dp
    fit=glm_negative_binomial_fit_regularized(tinyy,tinyx,alpha=.6_dp,penalty_alpha=.2_dp,l1_wt=0.0_dp)
    call success(fit)
    if (size(fit%params)/=7) error stop 'ridge dimensions'
    do lid=1,9
        if (lid==3) tinyy=tinyy*.2_dp
        if (lid==4) tinyy=tinyy*5.0_dp
        power=0.0_dp
        select case(lid)
        case(5); power=.5_dp
        case(6); power=-1.0_dp
        case(7); power=-2.0_dp
        case(8); power=1.6_dp
        case(9); power=.3_dp
        end select
        block
            real(dp), allocatable :: lp
            if (lid>=5) lp=power
            fit=glm_negative_binomial_fit_regularized(tinyy,base,alpha=.6_dp,penalty_alpha=0.0_dp, &
                refit=.true.,link=trim(links(lid)),link_power=lp)
            call success(fit)
            call check(fit%fittedvalues,spread(sum(tinyy)/5.0_dp,1,5),'intercept-only mean')
            fit=glm_negative_binomial_fit_regularized(tinyy,base,penalty_alpha=-1.0_dp,link=trim(links(lid)),link_power=lp)
            if (fit%status==0) error stop 'negative penalty accepted'
            fit=glm_negative_binomial_fit_regularized(tinyy,base,alpha=-1.0_dp,link=trim(links(lid)),link_power=lp)
            if (fit%status==0) error stop 'negative dispersion accepted'
            fit=glm_negative_binomial_fit_regularized(tinyy,base,start_params=[1.0_dp,2.0_dp], &
                link=trim(links(lid)),link_power=lp)
            if (fit%status==0) error stop 'invalid start shape accepted'
            if (lid/=1) then
                fit=glm_negative_binomial_fit_regularized(tinyy,base,exposure=spread(2.0_dp,1,5), &
                    link=trim(links(lid)),link_power=lp)
                if (fit%status==0) error stop 'invalid exposure accepted'
            end if
            if (lid==2.or.lid>=4) then
                fit=glm_negative_binomial_fit_regularized(tinyy,base,start_params=[0.0_dp], &
                    link=trim(links(lid)),link_power=lp)
                if (fit%status==0) error stop 'invalid zero start accepted'
            end if
        end block
    end do
    fit=glm_negative_binomial_fit_regularized(tinyy,base,link='power',link_power=0.0_dp)
    if (fit%status==0) error stop 'zero power accepted'
    fit=glm_negative_binomial_fit_regularized(tinyy,base,penalty_alpha=.1_dp,alpha_vector=[.1_dp])
    if (fit%status==0) error stop 'two penalties accepted'
    fit=glm_negative_binomial_fit_regularized(tinyy,base,link='probit')
    if (fit%status==0) error stop 'unsupported link accepted'
    fit=glm_negative_binomial_fit_regularized(tinyy,base,link='log',max_iter=0)
    if (fit%status==0) error stop 'invalid iteration limit accepted'
    fit=glm_negative_binomial_fit_regularized(tinyy,base,penalty_alpha=.02_dp)
    call success(fit)
    alternate=glm_negative_binomial_fit_regularized(tinyy,base,penalty_alpha=.02_dp,link='log')
    call success(alternate)
    call check(alternate%params,fit%params,'explicit/default log link')
    print *, 'PASS NB2 GLM elastic net datasets=',cases,' comparisons=',checks,' max scaled error=',maxerr
    print *, 'replications=',repchecks,' exposure equivalences=',equivchecks,' empty refits=',empty
contains
    function run_fit(y,x,off,fw,vw,a,expo) result(out)
        real(dp), intent(in) :: y(:),x(:,:),off(:),fw(:),vw(:),a(:),expo(:)
        type(glm_nb_regularized_results) :: out
        real(dp), allocatable :: av(:),st(:),ex(:)
        real(dp), allocatable :: al,lp
        if (scalar==1) then
            al=a(1)
        else
            av=a
        end if
        if (started==1) st=start
        if (lid==1) ex=expo
        if (lid>=5) lp=power
        out=glm_negative_binomial_fit_regularized(y,x,alpha=dispersion,penalty_alpha=al,alpha_vector=av,l1_wt=l1, &
            add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw,start_params=st,refit=refit==1, &
            link=trim(links(lid)),link_power=lp,exposure=ex)
    end function run_fit
    function statistics(fit) result(v)
        type(glm_nb_regularized_results), intent(in) :: fit
        real(dp) :: v(7)
        v=[fit%llf,fit%deviance,fit%pearson_chi2,fit%nobs_effective,fit%regularization%penalized_llf, &
            fit%regularization%penalty,fit%regularization%objective]
    end function statistics
    subroutine success(fit)
        type(glm_nb_regularized_results), intent(in) :: fit
        if (fit%status/=0.or..not.fit%converged) then
            print *, 'case=',id,' link=',lid,' status=',fit%status,' message=',trim(fit%message), &
                ' KKT=',fit%regularization%kkt_inf_norm
            error stop 'fit failed'
        end if
    end subroutine success
    subroutine check(actual,expected,name)
        real(dp), intent(in) :: actual(:),expected(:)
        character(len=*), intent(in) :: name
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'comparison shape'
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite comparison'
        err=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        checks=checks+size(actual); maxerr=max(maxerr,err)
        if (err>2.0e-7_dp) then
            print *, 'case=',id,' link=',lid,' error=',err,' check=',name
            error stop 'reference discrepancy'
        end if
    end subroutine check
end program test_glm_nb_regularized
