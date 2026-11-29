! SPDX-License-Identifier: MIT
! Independent split-variable and high-precision normal likelihood references.
program test_probit_regularized
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: probit_fit, probit_fit_regularized, discrete_results, &
        probit_loglike_score_info, binary_marginal_effects_results
    implicit none
    integer, parameter :: dp=real64
    type(discrete_results) :: fit,other,plain
    type(binary_marginal_effects_results) :: me
    integer :: ncases,n,k,add,refit,scalar,i,c,u,checks,active,ntail
    real(dp), allocatable :: y(:),x(:,:),a(:),start(:),b(:),final(:),cov(:,:),pred(:), &
        design(:,:),g(:),err(:),score(:),info(:,:),gref(:),href(:,:),got(:)
    real(dp) :: rho,ll,obj,lf,actual_ll,maxerr,nan,eta,obs,expected(3),sg(1),hs(1,1),llonly
    logical :: valid
    character(len=512) :: path
    path='test/fixtures/probit_regularized_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) ncases
    checks=0
    maxerr=0.0_dp
    do c=1,ncases
        read(u,*) n,k,add,refit,scalar
        allocate(y(n),x(n,k),a(k),start(k),b(k),final(k),cov(k,k),pred(n), &
            g(k),err(k),score(k),info(k,k),gref(k),href(k,k))
        read(u,*) rho,ll,obj,lf
        read(u,*) a
        read(u,*) start
        do i=1,n
            read(u,*) y(i),x(i,:)
        end do
        read(u,*) b
        read(u,*) final
        read(u,*) cov
        read(u,*) pred
        read(u,*) gref
        read(u,*) href
        design=x
        if (add==1) design=x(:,2:)
        if (scalar==1) then
            fit=probit_fit_regularized(y,design,alpha=a(1),l1_wt=rho,add_intercept=add==1, &
                start_params=start,refit=refit==1)
        else
            fit=probit_fit_regularized(y,design,alpha_vector=a,l1_wt=rho,add_intercept=add==1, &
                start_params=start,refit=refit==1)
        end if
        call check(fit%status==0,trim(fit%message))
        call check(fit%converged.and.fit%nobs==n,'converged and nobs')
        call check(fit%inserted_intercept.eqv.(add==1),'inserted intercept')
        call check(fit%regularization%kkt_inf_norm<=1.0e-9_dp,'solver KKT')
        call check(fit%regularization%refitted.eqv.(refit==1),'refit status')
        call compare(fit%regularization%penalized_params,b,5.0e-7_dp,'penalized params')
        call compare(fit%params,final,5.0e-7_dp,'final params')
        call compare([fit%regularization%penalized_llf,fit%regularization%objective,fit%llf], &
            [ll,obj,lf],1.0e-8_dp,'likelihood and objective')
        call compare(fit%fittedvalues,pred,5.0e-7_dp,'probabilities')
        call compare(fit%resid_response,y-pred,5.0e-7_dp,'residuals')
        call probit_loglike_score_info(y,x,b,actual_ll,score,info,valid)
        call check(valid,'public likelihood')
        call compare([actual_ll],[ll],1.0e-11_dp,'likelihood at reference beta')
        call compare(score,gref,1.0e-10_dp,'analytic score')
        call compare(reshape(info,[k*k]),reshape(href,[k*k]),1.0e-10_dp,'analytic information')
        call probit_loglike_score_info(y,x,fit%regularization%penalized_params,actual_ll,score,valid=valid)
        call check(valid,'score only')
        g=-score/real(n,dp)+a*(1.0_dp-rho)*fit%regularization%penalized_params
        where (abs(fit%regularization%penalized_params)>0.0_dp)
            err=abs(g+a*rho*sign(1.0_dp,fit%regularization%penalized_params))
        elsewhere
            err=max(abs(g)-a*rho,0.0_dp)
        end where
        call check(maxval(err)<=1.1e-9_dp,'recomputed KKT')
        active=size(fit%regularization%selected)
        call check(active==count(abs(b)>0.0_dp.or.a*rho==0.0_dp),'active count')
        call check(fit%df_resid==n-active,'residual degrees of freedom')
        call compare([fit%aic,fit%bic],[-2.0_dp*lf+2.0_dp*active,-2.0_dp*lf+log(real(n,dp))*active], &
            1.0e-8_dp,'descriptive information criteria')
        if (refit==1) then
            call check(allocated(fit%cov_params).and.allocated(fit%bse),'refit inference allocated')
            call compare(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),5.0e-7_dp,'refit covariance')
            call compare(fit%bse,sqrt([(cov(i,i),i=1,k)]),5.0e-7_dp,'refit SE')
            do i=1,k
                if (cov(i,i)>0.0_dp) then
                    call compare([fit%zvalues(i)],[final(i)/sqrt(cov(i,i))],5.0e-7_dp,'refit z')
                    call compare([fit%pvalues(i)],[erfc(abs(final(i)/sqrt(2.0_dp*cov(i,i))))],5.0e-7_dp,'refit p')
                else
                    call check(ieee_is_nan(fit%pvalues(i)),'inactive p undefined')
                end if
            end do
        else
            call check(.not.allocated(fit%cov_params).and..not.allocated(fit%bse),'no naive penalized covariance')
        end if
        got=fit%predict(design)
        call compare(got,pred,5.0e-7_dp,'prediction')
        call compare(fit%variance(design),pred*(1.0_dp-pred),5.0e-7_dp,'variance')
        me=fit%get_margeff()
        call check(me%status==0,'marginal effects')
        call check(me%has_inference.eqv.(refit==1),'marginal-effect covariance availability')
        if (mod(c,4)==1) then
            other=probit_fit_regularized(y(n:1:-1),x(n:1:-1,:),alpha_vector=a,l1_wt=rho)
            call check(other%status==0,'reverse rows')
            call compare(other%params,b,5.0e-7_dp,'reverse and zero start')
        end if
        if (all(a==0.0_dp)) then
            plain=probit_fit(y,x)
            call check(plain%status==0,'ordinary fit')
            call compare(plain%params,final,5.0e-7_dp,'zero-penalty MLE equivalence')
            call compare(reshape(plain%cov_params,[k*k]),reshape(cov,[k*k]),5.0e-7_dp,'ordinary MLE covariance')
        end if
        if (c==41.or.c==42) then
            other=probit_fit_regularized(y,x,alpha_vector=a,l1_wt=rho,refit=.true.)
            call check(other%status==4,'singular refit rejected')
            call check(other%regularization%converged.and..not.other%regularization%refitted,'penalized fit retained')
            call compare(other%params,b,5.0e-7_dp,'retained ridge params')
            call compare(other%predict(x),pred,5.0e-7_dp,'retained ridge predictions')
        end if
        print '(a,i0,a,i0,a,es12.4)', 'Case ',c,', active ',active,', KKT ',fit%regularization%kkt_inf_norm
        deallocate(y,x,a,start,b,final,cov,pred,g,err,score,info,gref,href)
    end do
    read(u,*) ntail
    do i=1,ntail
        read(u,*) eta,obs,expected
        call probit_loglike_score_info([obs],reshape([1.0_dp],[1,1]),[eta],actual_ll,sg,hs,valid)
        call check(valid,'normal tail valid')
        call compare([actual_ll,sg(1),hs(1,1)],expected,1.0e-11_dp,'high-precision normal tail')
        call probit_loglike_score_info([obs],reshape([1.0_dp],[1,1]),[eta],llonly,sg,valid=valid)
        call check(valid.and.llonly==actual_ll,'optional information')
    end do
    close(u)
    y=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp]
    x=reshape([1.0_dp,-1.0_dp,2.0_dp,0.0_dp,3.0_dp,-2.0_dp],[6,1])
    fit=probit_fit_regularized(y,x,alpha=-1.0_dp)
    call check(fit%status==1,'negative penalty')
    fit=probit_fit_regularized(y,x,alpha=0.1_dp,alpha_vector=[0.1_dp])
    call check(fit%status==1,'ambiguous penalty')
    fit=probit_fit_regularized(y,x,alpha_vector=[0.1_dp,0.1_dp])
    call check(fit%status==1,'penalty shape')
    fit=probit_fit_regularized(y,x,start_params=[0.0_dp,0.0_dp])
    call check(fit%status==1,'start shape')
    fit=probit_fit_regularized(y,x,l1_wt=1.01_dp)
    call check(fit%status==1,'invalid l1 weight')
    fit=probit_fit_regularized(y,x,max_iter=0)
    call check(fit%status==1,'invalid iteration count')
    fit=probit_fit_regularized(y,x,tol=0.0_dp)
    call check(fit%status==1,'invalid tolerance')
    fit=probit_fit_regularized(y*2.0_dp,x,alpha=1.0_dp)
    call check(fit%status==1,'nonbinary response')
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    x(1,1)=nan
    fit=probit_fit_regularized(y,x,alpha=0.1_dp)
    call check(fit%status==1,'nonfinite design')
    call probit_loglike_score_info([1.0_dp],reshape([1.0_dp],[1,1]),[1.0e7_dp],actual_ll,sg,hs,valid)
    call check(.not.valid,'predictor domain guard')
    x=spread(spread(1.0_dp,1,6),2,1)
    fit=probit_fit_regularized(y,x,alpha=0.0_dp,refit=.true.)
    call check(fit%status==0.and.fit%regularization%refitted,'balanced unpenalized fit')
    call check(size(fit%regularization%selected)==1,'zero unpenalized intercept retained')
    call compare([fit%params(1),fit%bse(1)],[0.0_dp,sqrt(acos(-1.0_dp)/12.0_dp)], &
        1.0e-12_dp,'balanced intercept inference')
    fit=probit_fit_regularized(y,x,alpha=0.2_dp,l1_wt=0.0_dp,refit=.true.)
    call check(fit%status==0.and.fit%regularization%refitted,'balanced ridge fit')
    call check(size(fit%regularization%selected)==1,'zero ridge intercept retained')
    call compare([fit%params(1),fit%bse(1)],[0.0_dp,sqrt(acos(-1.0_dp)/12.0_dp)], &
        1.0e-12_dp,'balanced ridge inference')
    print '(a,i0,a,i0,a,i0,a,es14.6)', 'PASS ',ncases,' Probit elastic-net cases, ',ntail, &
        ' tail cases; checks=',checks,', max scaled error=',maxerr
contains
    subroutine check(ok,name)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: name
        checks=checks+1
        if (.not.ok) then
            print *, 'FAIL case ',c,': ',name
            error stop 1
        end if
    end subroutine check
    subroutine compare(a,b,tol,name)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: tol
        character(len=*), intent(in) :: name
        real(dp) :: e
        integer :: i
        call check(size(a)==size(b),name//' shape')
        do i=1,size(a)
            call check(ieee_is_finite(a(i)),name//' finite')
            e=abs(a(i)-b(i))/(1.0_dp+abs(b(i)))
            maxerr=max(maxerr,e)
            if (e>tol) print *, 'actual, reference, error: ',a(i),b(i),e
            call check(e<=tol,name)
        end do
    end subroutine compare
end program test_probit_regularized
