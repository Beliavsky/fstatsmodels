! SPDX-License-Identifier: MIT
program test_glm_poisson_links
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_poisson, glm_results, binary_marginal_effects_results
    implicit none
    type(glm_results) :: fit, base, other
    type(binary_marginal_effects_results) :: margins
    real(dp), allocatable :: y(:),x(:,:),off(:),fw(:),vw(:),beta(:),mu(:),resid(:),variance(:),pred(:),cv(:,:,:),ame(:),mcov(:,:)
    real(dp), allocatable :: scale_eta(:), scaled_design(:,:)
    real(dp) :: diag(7),maxerr
    integer, allocatable :: g1(:),g2(:),idx(:)
    integer :: u,cases,id,li,form,mode,n,k,kp,add,i,m,j,checks,replications,negative,nm,starts,equivalences
    character(len=8), parameter :: links(2)=[character(len=8)::'identity','sqrt']
    character(len=9), parameter :: ct(11)=[character(len=9)::'nonrobust','HC0','HC1','HC2','HC3','HAC','HAC', &
        'cluster','cluster','cluster','cluster']
    integer, parameter :: ref_idx(11)=[1,2,2,2,2,3,4,5,6,7,8]
    checks=0; maxerr=0.0_dp; replications=0; negative=0; starts=0; equivalences=0
    open(newunit=u,file='test/fixtures/glm_poisson_links_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) li,form,mode,n,k,kp,add,nm
        allocate(y(n),x(n,k),off(n),fw(n),vw(n),g1(n),g2(n),beta(kp),mu(n),resid(n), &
            variance(n),pred(n),cv(kp,kp,8),ame(nm),mcov(nm,nm))
        read(u,*) y
        read(u,*) off
        read(u,*) fw
        read(u,*) vw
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
        read(u,*) ame
        do i=1,nm
            read(u,*) mcov(i,:)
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
            other=run_fit(y(idx),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),'HC0')
            call require_fit(other)
            call check(other%params,fit%params,'replication params')
            call check_cov(other,fit%cov_params)
            fit=run_fit(y,x,off,fw,vw,'cluster',groups=g1,correct=.false.)
            other=run_fit(y(idx),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),'cluster', &
                groups=g1(idx),correct=.false.)
            call require_fit(other)
            call check_cov(other,fit%cov_params)
            replications=replications+2
            deallocate(idx)
        end if
        ! Counts with scaled design/offset give the same score and information
        ! as rates with variance weights; the likelihood constants differ.
        if (form==1) then
            scale_eta=vw
            if (li==2) scale_eta=sqrt(vw)
            scaled_design=base%exog*spread(scale_eta,2,kp)
            fit=run_fit(y,x,off,fw,vw,'HC0')
            other=glm_poisson(anint(y*vw),scaled_design,offset=off*scale_eta, &
                freq_weights=fw,cov_type='HC0',link=trim(links(li)),start_params=base%params)
            call require_fit(other)
            call check(other%params,fit%params,'rate/count equivalence params')
            call check_cov(other,fit%cov_params)
            call check(other%fittedvalues,base%fittedvalues*vw,'rate/count fitted means')
            equivalences=equivalences+1
            deallocate(scale_eta,scaled_design)
        end if
        ! Margins here are ordinary (unweighted) averages, even when the fit
        ! used weights. They must not be interpreted as weighted AMEs.
        margins=base%get_margeff()
        if (margins%status/=0) then
            print *, id,trim(margins%message)
            error stop 'margins failed'
        end if
        call check(margins%margeff,ame,'average marginal effects')
        call check(reshape(margins%margeff_cov,[nm*nm]),reshape(mcov,[nm*nm]),'marginal effect covariance')
        other=glm_poisson(y,x,add_intercept=add==1,offset=off,freq_weights=fw,var_weights=vw, &
            link=trim(links(li)),start_params=beta)
        call require_fit(other)
        call check(other%params,base%params,'supplied start')
        starts=starts+1
        if (mode==0.and.form==0) then
            other=glm_poisson(y,x,add_intercept=add==1,link=trim(links(li)))
            call require_fit(other)
            call check(other%params,base%params,'default weights')
        end if
        deallocate(y,x,off,fw,vw,g1,g2,beta,mu,resid,variance,pred,cv,ame,mcov)
    end do
    close(u)
    ! Invalid inputs and a noninterior optimum (all positive counts in
    ! one design group, all zero in the other) must not report convergence.
    fit=glm_poisson([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp],[3,1]),link='bad')
    if (fit%status==0) error stop 'unknown link accepted'
    do li=1,2
        fit=glm_poisson([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp],[3,1]), &
            link=trim(links(li)),exposure=[1.0_dp,1.0_dp,1.0_dp])
        if (fit%status==0) error stop 'non-log exposure accepted'
        fit=glm_poisson([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp],[3,1]), &
            link=trim(links(li)),start_params=[-1.0_dp])
        if (fit%status==0) error stop 'negative start accepted'
        fit=glm_poisson([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,-1.0_dp,1.0_dp],[3,1]),link=trim(links(li)))
        if (fit%status==0) error stop 'infeasible design accepted'
        fit=glm_poisson([0.0_dp,0.0_dp,3.0_dp,4.0_dp],reshape([0.0_dp,0.0_dp,1.0_dp,1.0_dp],[4,1]), &
            link=trim(links(li)),add_intercept=.true.)
        if (fit%status==0.or.fit%converged) error stop 'boundary falsely converged'
        ! Offset-only fits and intercept-only analytic mean.
        fit=glm_poisson([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp],[3,1]),link=trim(links(li)))
        call require_fit(fit)
        call check(fit%fittedvalues,[2.0_dp,2.0_dp,2.0_dp],'intercept-only mean')
        other=glm_poisson([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp],[3,1]), &
            link=trim(links(li)),offset=[-10.0_dp,-10.0_dp,-10.0_dp])
        call require_fit(other)
        call check(other%fittedvalues,fit%fittedvalues,'automatic feasible start')
        allocate(x(3,0))
        fit=glm_poisson([1.0_dp,2.0_dp,3.0_dp],x,link=trim(links(li)),offset=[1.0_dp,2.0_dp,3.0_dp])
        call require_fit(fit)
        if (li==1) then
            call check(fit%fittedvalues,[1.0_dp,2.0_dp,3.0_dp],'identity offset only')
        else
            call check(fit%fittedvalues,[1.0_dp,4.0_dp,9.0_dp],'sqrt offset only')
        end if
        deallocate(x)
    end do
    print *, 'Poisson links datasets, covariance configurations:',cases,11*cases
    print *, 'Replication, supplied starts, negative covariance diagonals:',replications,starts,negative
    print *, 'Rate/count equivalent representations:',equivalences
    print *, 'Comparisons, maximum scaled error:',checks,maxerr
contains
    function run_fit(yy,xx,oo,ff,vv,cov_type,lags,groups,correct,groups2,kern) result(r)
        real(dp), intent(in) :: yy(:),xx(:,:),oo(:),ff(:),vv(:)
        character(len=*), intent(in) :: cov_type
        integer, intent(in), optional :: lags,groups(:),groups2(:)
        logical, intent(in), optional :: correct
        character(len=*), intent(in), optional :: kern
        type(glm_results) :: r
        r=glm_poisson(yy,xx,add_intercept=add==1,offset=oo,freq_weights=ff,var_weights=vv, &
            cov_type=cov_type,hac_lags=lags,groups=groups,groups2=groups2,use_correction=correct, &
            kernel=kern,link=trim(links(li)))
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
end program test_glm_poisson_links
