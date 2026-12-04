! SPDX-License-Identifier: MIT
program test_glm_binomial_domain_links_regularized
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_regularized_results, glm_binomial_fit_regularized
    implicit none
    type(glm_regularized_results) :: fit, expanded, alternate
    real(dp), allocatable :: y(:,:),x(:,:),off(:),fw(:),vw(:),nt(:),a(:),start(:),b(:),final(:)
    real(dp), allocatable :: cov(:,:),mu(:),resid(:),variance(:),prediction(:),xx(:,:)
    integer, allocatable :: idx(:),sel(:)
    real(dp) :: stats(10), l1, maxerr, ratio, tinyx(5,7), tinyy(5), base(5,1)
    integer :: u,cases,id,lid,fam,n,k,add,mode,refit,scalar,started,i,j,checks,repchecks,equivchecks,empty,complementchecks
    character(len=8), parameter :: links(3)=[character(len=8) :: 'identity','log','logc']
    maxerr=0.0_dp; checks=0; repchecks=0; equivchecks=0; empty=0; complementchecks=0
    open(newunit=u,file='test/fixtures/glm_binomial_domain_links_regularized_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) lid,fam,n,k,add,mode,refit,scalar,started
        read(u,*) l1
        allocate(y(n,2),x(n,k),off(n),fw(n),vw(n),nt(n),a(k),start(k),b(k),final(k),sel(k))
        allocate(cov(k,k),mu(n),resid(n),variance(n))
        read(u,*) y(:,1)
        read(u,*) y(:,2)
        read(u,*) off
        read(u,*) fw
        read(u,*) vw
        read(u,*) nt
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
        read(u,*) stats
        xx=x(:,1+add:)
        fit=run_fit(fam,y,xx,off,fw,vw,a)
        call success(fit)
        call check(fit%params,final,'parameters')
        call check(fit%regularization%penalized_params,b,'penalized coefficients')
        if (size(fit%regularization%selected)/=sum(sel)) error stop 'selection size'
        if (any(fit%regularization%selected/=pack([(i,i=1,k)],sel==1))) error stop 'selected indices'
        call check(fit%fittedvalues,mu,'means')
        call check(fit%resid_response,resid,'response residual')
        call check(fit%fitted_variance,variance,'response variance')
        call check(statistics(fit),stats(:7),'diagnostics')
        if (fit%regularization%kkt_inf_norm>1.01e-9_dp) error stop 'KKT'
        call check(fit%freq_weights,fw,'saved frequency')
        call check(fit%var_weights,vw,'saved variance')
        call check(fit%n_trials,nt,'saved trials')
        if (fit%link/=links(lid)) error stop 'link identifier'
        prediction=fit%predict(xx,offset=off)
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
            expanded=run_fit(fam,y(idx,:),xx(idx,:),off(idx),spread(1.0_dp,1,j),vw(idx),a*ratio)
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
        if (fam==2) then
            alternate=run_fit(3,reshape([y(:,1)/nt,y(:,2)],[n,2]),xx,off,fw,vw*nt,a)
            call success(alternate)
            call check(alternate%params,fit%params,'equivalent coefficients')
            call check(alternate%regularization%penalized_params,fit%regularization%penalized_params,'equivalent penalized')
            if (refit==1) call check(reshape(alternate%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'equivalent cov')
            equivchecks=equivchecks+1
        end if
        if (lid==3) then
            ! log(1-p) with y equals log(p) with successes/failures reversed.
            if (fam==2) then
                alternate=run_fit(fam,y(:,2:1:-1),xx,off,fw,vw,a,'log')
            else
                alternate=run_fit(fam,reshape([1.0_dp-y(:,1),y(:,2)],[n,2]),xx,off,fw,vw,a,'log')
            end if
            call success(alternate)
            call check(alternate%params,fit%params,'complement coefficients')
            call check(alternate%regularization%penalized_params,fit%regularization%penalized_params,'complement penalized')
            call check(alternate%fittedvalues,1.0_dp-fit%fittedvalues,'complement means')
            call check([alternate%llf,alternate%deviance,alternate%pearson_chi2], &
                [fit%llf,fit%deviance,fit%pearson_chi2],'complement diagnostics')
            if (refit==1) call check(reshape(alternate%cov_params,[k*k]),reshape(fit%cov_params,[k*k]),'complement cov')
            complementchecks=complementchecks+1
        end if
        deallocate(y,x,xx,off,fw,vw,nt,a,start,b,final,sel,cov,mu,resid,variance)
    end do
    close(u)
    ! Underdetermined ridge, invalid starts, alias, and intercept-only analytic MLE.
    tinyx=reshape([(sin(real(i,dp)),i=1,35)],[5,7]); tinyy=[0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp]
    base=1.0_dp
    do lid=1,3
        fit=glm_binomial_fit_regularized(tinyy,tinyx,alpha=1.0_dp,l1_wt=0.0_dp,link=trim(links(lid)), &
            offset=spread(merge(.6_dp,-.7_dp,lid==1),1,5))
        call success(fit)
        if (size(fit%params)/=7) error stop 'ridge dimensions'
        fit=glm_binomial_fit_regularized(tinyy,base,alpha=0.0_dp,refit=.true.,link=trim(links(lid)))
        call success(fit)
        call check(fit%fittedvalues,spread(.6_dp,1,5),'intercept-only fitted mean')
        fit=glm_binomial_fit_regularized(tinyy,base,alpha=-1.0_dp,link=trim(links(lid)))
        if (fit%status==0) error stop 'negative penalty accepted'
        fit=glm_binomial_fit_regularized(tinyy,base,start_params=[1.0e15_dp],link=trim(links(lid)))
        if (fit%status==0) error stop 'invalid start accepted'
        fit=glm_binomial_fit_regularized(tinyy,base,start_params=[0.0_dp],link=trim(links(lid)))
        if (fit%status==0) error stop 'boundary starting value accepted'
        base(:,1)=[.9_dp,.95_dp,1.0_dp,1.05_dp,1.1_dp]
        fit=glm_binomial_fit_regularized(tinyy,base,alpha=.05_dp,l1_wt=0.0_dp,link=trim(links(lid)))
        call success(fit) ! automatic weighted projection, no constant column
        base=1.0_dp
        fit=glm_binomial_fit_regularized(spread(merge(0.0_dp,1.0_dp,lid==3),1,5),base, &
            alpha=0.0_dp,max_iter=100,link=trim(links(lid)))
        if (fit%status==0.or.fit%converged) error stop 'boundary optimum falsely converged'
    end do
    fit=glm_binomial_fit_regularized(tinyy,base,link='unsupported')
    if (fit%status==0) error stop 'unsupported link accepted'
    fit=glm_binomial_fit_regularized(tinyy,base,link='log-complement')
    call success(fit)
    if (fit%link/='logc') error stop 'alias'
    print *, 'PASS probability-domain binomial GLM elastic net datasets=',cases,' comparisons=',checks,' max scaled error=',maxerr
    print *, 'replications=',repchecks,' equivalent representations=',equivchecks,' empty refits=',empty
    print *, 'complement equivalence=',complementchecks
contains
    function run_fit(f,y,x,off,fw,vw,a,link_override) result(out)
        integer, intent(in) :: f
        real(dp), intent(in) :: y(:,:),x(:,:),off(:),fw(:),vw(:),a(:)
        character(len=*), intent(in), optional :: link_override
        type(glm_regularized_results) :: out
        character(len=8) :: chosen_link
        real(dp), allocatable :: av(:),st(:)
        real(dp), allocatable :: al
        chosen_link=links(lid)
        if (present(link_override)) chosen_link=link_override
        if (scalar==1) then
            al=a(1)
        else
            av=a
        end if
        if (started==1) st=start
        select case(f)
        case(1,3)
            out=glm_binomial_fit_regularized(y(:,1),x,alpha=al,alpha_vector=av,l1_wt=l1, &
                add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw,start_params=st,refit=refit==1, &
                link=trim(chosen_link))
        case(2)
            out=glm_binomial_fit_regularized(y,x,alpha=al,alpha_vector=av,l1_wt=l1, &
                add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw,start_params=st,refit=refit==1, &
                link=trim(chosen_link))
        end select
    end function run_fit
    function statistics(fit) result(v)
        type(glm_regularized_results), intent(in) :: fit
        real(dp) :: v(7)
        v=[fit%llf,fit%deviance,fit%pearson_chi2,fit%nobs_effective,fit%regularization%penalized_llf, &
            fit%regularization%penalty,fit%regularization%objective]
    end function statistics
    subroutine success(fit)
        type(glm_regularized_results), intent(in) :: fit
        if (fit%status/=0.or..not.fit%converged) then
            print *, 'case=',id,' link=',lid,' family=',fam,' status=',fit%status,' message=',trim(fit%message), &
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
            print *, 'case=',id,' link=',lid,' family=',fam,' error=',err,' check=',name
            error stop 'reference discrepancy'
        end if
    end subroutine check
end program test_glm_binomial_domain_links_regularized
