! SPDX-License-Identifier: MIT
program test_glm_binomial_domain_links
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_binomial, glm_results
    implicit none
    type(glm_results) :: fit, base, other
    real(dp), allocatable :: y(:,:),x(:,:),off(:),fw(:),vw(:),nt(:),beta(:),mu(:),resid(:),variance(:),pred(:),cv(:,:,:)
    real(dp) :: diag(7),maxerr
    integer, allocatable :: g1(:),g2(:),idx(:)
    integer :: u,cases,id,li,form,mode,n,k,kp,add,i,m,j,checks,replications,equivalences,negative,starts,complements
    character(len=8), parameter :: links(3)=[character(len=8)::'identity','log','logc']
    character(len=9), parameter :: ct(11)=[character(len=9)::'nonrobust','HC0','HC1','HC2','HC3','HAC','HAC', &
        'cluster','cluster','cluster','cluster']
    integer, parameter :: ref_idx(11)=[1,2,2,2,2,3,4,5,6,7,8]
    checks=0; maxerr=0.0_dp; replications=0; equivalences=0; negative=0; starts=0; complements=0
    open(newunit=u,file='test/fixtures/glm_binomial_domain_links_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) li,form,mode,n,k,kp,add
        allocate(y(n,2),x(n,k),off(n),fw(n),vw(n),nt(n),g1(n),g2(n),beta(kp),mu(n),resid(n), &
            variance(n),pred(n),cv(kp,kp,8))
        read(u,*) y(:,1)
        read(u,*) y(:,2)
        read(u,*) off
        read(u,*) fw
        read(u,*) vw
        read(u,*) nt
        read(u,*) g1
        read(u,*) g2
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) beta
        read(u,*) diag
        read(u,*) mu
        read(u,*) resid
        read(u,*) variance
        read(u,*) pred
        do m=1,8
            do i=1,kp
                read(u,*) cv(i,:,m)
            end do
        end do
        base=run_fit(y,x,off,fw,vw,'nonrobust')
        call require_fit(base)
        call check(base%params,beta,'params')
        call check(base%fittedvalues,mu,'fitted')
        call check(base%resid_response,resid,'response residual')
        call check(base%fitted_variance,variance,'variance')
        call check(base%predict(x),pred,'new predictions')
        call check(base%predict(x,offset=off),mu,'offset predictions')
        call check([base%llf,base%deviance,base%pearson_chi2,base%aic,base%bic_llf, &
            base%df_resid,base%nobs_effective],diag,'diagnostics')
        if (base%link/=links(li).or.base%scale/=1.0_dp) error stop 'metadata'
        do m=1,11
            select case(m)
            case(1); fit=base
            case(2:5); fit=run_fit(y,x,off,fw,vw,trim(ct(m)))
            case(6); fit=run_fit(y,x,off,fw,vw,'HAC',lags=3)
            case(7); fit=run_fit(y,x,off,fw,vw,'HAC',lags=3,correct=.true.,kern='uniform')
            case(8); fit=run_fit(y,x,off,fw,vw,'cluster',groups=g1)
            case(9); fit=run_fit(y,x,off,fw,vw,'cluster',groups=g1,correct=.false.)
            case(10); fit=run_fit(y,x,off,fw,vw,'cluster',groups=g1,groups2=g2)
            case(11); fit=run_fit(y,x,off,fw,vw,'cluster',groups=g1,groups2=g2,correct=.false.)
            end select
            call require_fit(fit)
            if (fit%cov_type/=ct(m)) error stop 'covariance type'
            if (any(fit%params/=base%params)) error stop 'robust covariance changed point fit'
            call check_cov(fit,cv(:,:,ref_idx(m)))
            do i=1,kp
                if (cv(i,i,ref_idx(m))<0.0_dp) then
                    negative=negative+1
                    if (.not.ieee_is_nan(fit%bse(i))) error stop 'negative variance'
                else if (cv(i,i,ref_idx(m))>0.0_dp) then
                    call check([fit%bse(i)],[sqrt(cv(i,i,ref_idx(m)))],'standard error')
                    call check([fit%pvalues(i)],[erfc(abs(beta(i))/sqrt(2.0_dp*cv(i,i,ref_idx(m))))],'p value')
                end if
            end do
        end do
        if (all(fw==anint(fw))) then
            allocate(idx(nint(sum(fw))))
            j=0
            do i=1,n
                idx(j+1:j+nint(fw(i)))=i
                j=j+nint(fw(i))
            end do
            fit=run_fit(y,x,off,fw,vw,'HC0')
            other=run_fit(y(idx,:),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),'HC0')
            call require_fit(other)
            call check(other%params,fit%params,'replication params')
            call check_cov(other,fit%cov_params)
            fit=run_fit(y,x,off,fw,vw,'cluster',groups=g1,correct=.false.)
            other=run_fit(y(idx,:),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),'cluster', &
                groups=g1(idx),correct=.false.)
            call require_fit(other)
            call check_cov(other,fit%cov_params)
            replications=replications+2
            deallocate(idx)
        end if
        if (form==1) then
            fit=run_fit(y,x,off,fw,vw,'HC0')
            other=glm_binomial(y(:,1)/nt,x,add_intercept=add==1,offset=off, &
                freq_weights=fw,var_weights=vw*nt,cov_type='HC0',link=trim(links(li)))
            call require_fit(other)
            call check(other%params,fit%params,'grouped proportion params')
            call check_cov(other,fit%cov_params)
            equivalences=equivalences+1
        end if
        if (li==3) then
            if (form==1) then
                other=glm_binomial(y,x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw,link='log-complement')
            else
                other=glm_binomial(y(:,1),x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw,link='log-complement')
            end if
            call require_fit(other)
            call check(other%params,base%params,'logc alias')
        end if
        if (li==3) then
            ! log(1-p) for successes is log(p) for failures. Both the score
            ! and observed-information sandwich covariance must be identical.
            fit=run_fit(y,x,off,fw,vw,'HC0')
            if (form==1) then
                other=glm_binomial(y(:,[2,1]),x,add_intercept=add==1,offset=off, &
                    freq_weights=fw,var_weights=vw,link='log',cov_type='HC0')
            else
                other=glm_binomial(1.0_dp-y(:,1),x,add_intercept=add==1,offset=off, &
                    freq_weights=fw,var_weights=vw,link='log',cov_type='HC0')
            end if
            call require_fit(other)
            call check(other%params,fit%params,'complement parameters')
            call check_cov(other,fit%cov_params)
            call check(other%fittedvalues,1.0_dp-fit%fittedvalues,'complement probabilities')
            complements=complements+1
        end if
        if (form==1) then
            other=glm_binomial(y,x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw, &
                link=trim(links(li)),start_params=beta)
        else
            other=glm_binomial(y(:,1),x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw, &
                link=trim(links(li)),start_params=beta)
        end if
        call require_fit(other)
        call check(other%params,base%params,'supplied start')
        starts=starts+1
        deallocate(y,x,off,fw,vw,nt,g1,g2,beta,mu,resid,variance,pred,cv)
    end do
    close(u)
    ! Interior intercept-only fit, with a no-constant projection and explicit
    ! offset-only model, infeasible start, and boundary optima for every link.
    do li=1,3
        id=0; form=0; mode=0
        allocate(y(6,2),x(6,1),off(6))
        y(:,1)=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp,0.0_dp]
        x=1.0_dp
        if (li==1) then
            off=0.5_dp
        else
            off=log(0.5_dp)
        end if
        fit=glm_binomial(y(:,1),x,link=trim(links(li)))
        call require_fit(fit)
        call check(fit%fittedvalues,spread(0.5_dp,1,6),'intercept fit')
        fit=glm_binomial(y(:,1),x(:,:0),offset=off,link=trim(links(li)))
        call require_fit(fit)
        call check(fit%fittedvalues,spread(0.5_dp,1,6),'offset-only fit')
        fit=glm_binomial(y(:,1),x,link=trim(links(li)),start_params=[2.0_dp])
        if (fit%status==0.or.fit%converged) error stop 'infeasible start accepted'
        x(:,1)=[0.8_dp,1.1_dp,0.95_dp,1.2_dp,1.05_dp,0.9_dp]
        fit=glm_binomial(y(:,1),x,link=trim(links(li)))
        call require_fit(fit)
        if (any(fit%fittedvalues<=0.0_dp).or.any(fit%fittedvalues>=1.0_dp)) error stop 'projection domain'
        ! Perfectly predicted groups: no interior stationary solution.
        x(:,1)=y(:,1)
        fit=glm_binomial(y(:,1),x,add_intercept=.true.,link=trim(links(li)))
        if (fit%status==0.or.fit%converged) error stop 'boundary optimum reported as converged'
        deallocate(y,x,off)
    end do
    print *, 'Binomial links datasets, covariance configurations:',cases,11*cases
    print *, 'Replication, equivalent representation, negative covariance diagonals:',replications,equivalences,negative
    print *, 'Supplied-start and complement-equivalence checks:',starts,complements
    print *, 'Comparisons, maximum scaled error:',checks,maxerr
contains
    function run_fit(yy,xx,oo,ff,vv,cov_type,lags,groups,correct,groups2,kern) result(r)
        real(dp), intent(in) :: yy(:,:),xx(:,:),oo(:),ff(:),vv(:)
        character(len=*), intent(in) :: cov_type
        integer, intent(in), optional :: lags,groups(:),groups2(:)
        logical, intent(in), optional :: correct
        character(len=*), intent(in), optional :: kern
        type(glm_results) :: r
        if (form==1) then
            r=glm_binomial(yy,xx,add_intercept=add==1,offset=oo,freq_weights=ff,var_weights=vv, &
                cov_type=cov_type,hac_lags=lags,groups=groups,groups2=groups2,use_correction=correct, &
                kernel=kern,link=trim(links(li)))
        else
            r=glm_binomial(yy(:,1),xx,add_intercept=add==1,offset=oo,freq_weights=ff,var_weights=vv, &
                cov_type=cov_type,hac_lags=lags,groups=groups,groups2=groups2,use_correction=correct, &
                kernel=kern,link=trim(links(li)))
        end if
    end function run_fit
    subroutine require_fit(r)
        type(glm_results), intent(in) :: r
        if (r%status/=0.or..not.r%converged) then
            print *, id,li,form,mode,trim(r%message)
            error stop 'fit failed'
        end if
    end subroutine require_fit
    subroutine check(a,b,what)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: what
        real(dp) :: e
        if (size(a)/=size(b)) error stop 'shape'
        if (.not.all(ieee_is_finite(a))) error stop 'nonfinite comparison'
        e=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        checks=checks+size(a); maxerr=max(maxerr,e)
        if (e>2.0e-7_dp) then
            print *, id,li,form,mode,what,e
            print *, a
            print *, b
            error stop 'reference comparison'
        end if
    end subroutine check
    subroutine check_cov(r,c)
        type(glm_results), intent(in) :: r
        real(dp), intent(in) :: c(:,:)
        call check(reshape(r%cov_params,[size(c)]),reshape(c,[size(c)]),'covariance')
    end subroutine check_cov
end program test_glm_binomial_domain_links
