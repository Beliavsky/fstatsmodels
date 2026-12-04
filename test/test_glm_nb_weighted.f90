program test_glm_nb_weighted
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : glm_negative_binomial_log, glm_negative_binomial_results, glm_nb_loglike, &
        glm_poisson, glm_results
    implicit none
    type(glm_negative_binomial_results) :: fit, robust, other, bad
    type(glm_results) :: pf
    real(dp), allocatable :: y(:), x(:,:), off(:), expo(:), fw(:), vw(:), beta(:), cov(:,:), &
        se(:), z(:), pv(:), mu(:), rr(:), rp(:), rd(:), pzero(:), variance(:), cv(:,:,:), pred(:)
    integer, allocatable :: g1(:), g2(:), ids(:)
    real(dp) :: a, stats(6), errmax, nan
    integer :: u, ncase, ic, n, p, k, add, mode, i, j, c, nrep, pos, checks, repchecks, delchecks, negvar
    logical :: ok
    character(len=3), parameter :: hc(4)=[character(len=3)::'HC0','HC1','HC2','HC3']
    checks=0; repchecks=0; delchecks=0; negvar=0; errmax=0.0_dp
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    open(newunit=u,file='test/fixtures/glm_nb_weighted_reference.dat',status='old',action='read')
    read(u,*) ncase
    do ic=1,ncase
        read(u,*) n,p,k,add,mode,a
        allocate(y(n),x(n,p),off(n),expo(n),fw(n),vw(n),g1(n),g2(n),beta(k),cov(k,k), &
            se(k),z(k),pv(k),mu(n),rr(n),rp(n),rd(n),pzero(n),variance(n),cv(k,k,7))
        ! The reference writes integral metadata and cluster labels as integers.
        read(u,*) y
        read(u,*) x
        read(u,*) off
        read(u,*) expo
        read(u,*) fw
        read(u,*) vw
        read(u,*) g1
        read(u,*) g2
        read(u,*) beta
        read(u,*) cov
        read(u,*) se
        read(u,*) z
        read(u,*) pv
        read(u,*) mu
        read(u,*) rr
        read(u,*) rp
        read(u,*) rd
        read(u,*) pzero
        read(u,*) variance
        read(u,*) stats
        do j=1,7
            read(u,*) cv(:,:,j)
        end do
        fit=glm_negative_binomial_log(y,x,a,add_intercept=add==1,offset=off,exposure=expo, &
            freq_weights=fw,var_weights=vw,max_iter=500,tol=1.0e-12_dp)
        call success(fit,'nonrobust')
        call compare(fit%params,beta,'params')
        call compare(reshape(fit%cov_params,[k*k]),reshape(cov,[k*k]),'covariance')
        call compare(fit%bse,se,'standard errors')
        call compare(fit%zvalues,z,'z values')
        call compare(fit%pvalues,pv,'p values')
        call compare(fit%fittedvalues,mu,'fitted means')
        call compare(fit%resid_response,rr,'response residuals')
        call compare(fit%resid_pearson,rp,'Pearson residuals')
        call compare(fit%resid_deviance,rd,'deviance residuals')
        call compare(fit%zero_probability,pzero,'zero probabilities')
        call compare(fit%fitted_variance,variance,'fitted variance')
        call compare([fit%llf,fit%deviance,fit%pearson_chi2,fit%aic,fit%bic_llf,fit%df_resid],stats,'statistics')
        call compare([fit%nobs_effective],[sum(fw)],'effective nobs')
        call compare(fit%freq_weights,fw,'stored frequency weights')
        call compare(fit%var_weights,vw,'stored variance weights')
        call compare([glm_nb_loglike(y,fit%fittedvalues,a,fw*vw)],[fit%llf],'standalone likelihood')
        pred=fit%predict(x,offset=off,exposure=expo,valid=ok)
        if (.not.ok) error stop 'valid prediction failed'
        call compare(pred,mu,'prediction')
        other=glm_negative_binomial_log(y,x,a,add_intercept=add==1,offset=off+log(expo), &
            freq_weights=fw,var_weights=vw,start_params=beta+0.03_dp,tol=1.0e-12_dp,max_iter=500)
        call success(other,'supplied start and combined offset')
        call compare(other%params,beta,'supplied start parameters')
        call compare(reshape(other%cov_params,[k*k]),reshape(cov,[k*k]),'supplied start covariance')
        do j=1,10
            select case(j)
            case(1:4)
                c=1
                robust=glm_negative_binomial_log(y,x,a,add_intercept=add==1,offset=off,exposure=expo, &
                    freq_weights=fw,var_weights=vw,cov_type=hc(j),tol=1.0e-12_dp,max_iter=500)
            case(5:6)
                c=j-3
                if (j==5) then
                    robust=glm_negative_binomial_log(y,x,a,add_intercept=add==1,offset=off,exposure=expo, &
                        freq_weights=fw,var_weights=vw,cov_type='HAC',hac_lags=3,tol=1.0e-12_dp,max_iter=500)
                else
                    robust=glm_negative_binomial_log(y,x,a,add_intercept=add==1,offset=off,exposure=expo, &
                        freq_weights=fw,var_weights=vw,cov_type='HAC',hac_lags=3,kernel='uniform', &
                        use_correction=.true.,tol=1.0e-12_dp,max_iter=500)
                end if
            case(7:8)
                c=j-3
                robust=glm_negative_binomial_log(y,x,a,add_intercept=add==1,offset=off,exposure=expo, &
                    freq_weights=fw,var_weights=vw,cov_type='cluster',groups=g1,use_correction=j==7, &
                    tol=1.0e-12_dp,max_iter=500)
            case(9:10)
                c=j-3
                robust=glm_negative_binomial_log(y,x,a,add_intercept=add==1,offset=off,exposure=expo, &
                    freq_weights=fw,var_weights=vw,cov_type='cluster',groups=g1,groups2=g2,use_correction=j==9, &
                    tol=1.0e-12_dp,max_iter=500)
            end select
            call success(robust,'robust fit')
            call compare(robust%params,beta,'robust parameters')
            call compare(reshape(robust%cov_params,[k*k]),reshape(cv(:,:,c),[k*k]),'robust covariance')
            do i=1,k
                if (cv(i,i,c)<0.0_dp) then
                    if (.not.ieee_is_nan(robust%bse(i))) error stop 'negative covariance variance not NaN'
                    negvar=negvar+1
                else if (cv(i,i,c)>0.0_dp) then
                    call compare([robust%bse(i)],[sqrt(cv(i,i,c))],'robust standard error')
                    call compare([robust%zvalues(i)],[beta(i)/sqrt(cv(i,i,c))],'robust z value')
                    call compare([robust%pvalues(i)],[erfc(abs(beta(i))/sqrt(2.0_dp*cv(i,i,c)))],'robust p value')
                end if
            end do
        end do
        ! Exact row replication for integer frequencies, including omitted rows.
        if (mode<=4) then
            nrep=nint(sum(fw)); allocate(ids(nrep)); pos=0
            do i=1,n
                do j=1,nint(fw(i))
                    pos=pos+1; ids(pos)=i
                end do
            end do
            other=glm_negative_binomial_log(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                exposure=expo(ids),var_weights=vw(ids),tol=1.0e-12_dp,max_iter=500)
            call success(other,'replicated fit')
            call compare(other%params,fit%params,'replicated parameters')
            call compare(reshape(other%cov_params,[k*k]),reshape(cov,[k*k]),'replicated nonrobust covariance')
            call compare([other%llf,other%deviance,other%pearson_chi2,other%aic,other%bic_llf,other%df_resid], &
                stats,'replicated statistics')
            other=glm_negative_binomial_log(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                exposure=expo(ids),var_weights=vw(ids),cov_type='HC0',tol=1.0e-12_dp,max_iter=500)
            call success(other,'replicated HC0')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'replicated HC0 covariance')
            other=glm_negative_binomial_log(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                exposure=expo(ids),var_weights=vw(ids),cov_type='cluster',groups=g1(ids),groups2=g2(ids), &
                use_correction=.false.,tol=1.0e-12_dp,max_iter=500)
            call success(other,'replicated cluster')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,7),[k*k]),'replicated cluster covariance')
            repchecks=repchecks+1; deallocate(ids)
        end if
        if (any(fw==0.0_dp)) then
            ids=pack([(i,i=1,n)],fw>0.0_dp)
            other=glm_negative_binomial_log(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                exposure=expo(ids),freq_weights=fw(ids),var_weights=vw(ids),tol=1.0e-12_dp,max_iter=500)
            call success(other,'deleted zero rows')
            call compare(other%params,beta,'zero-row deletion params')
            call compare(reshape(other%cov_params,[k*k]),reshape(cov,[k*k]),'zero-row deletion covariance')
            call compare([other%llf,other%deviance,other%pearson_chi2,other%aic,other%bic_llf,other%df_resid], &
                stats,'zero-row deletion statistics')
            other=glm_negative_binomial_log(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                exposure=expo(ids),freq_weights=fw(ids),var_weights=vw(ids),cov_type='HC0',tol=1.0e-12_dp,max_iter=500)
            call success(other,'deleted zero rows HC0')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'zero-row deletion HC0')
            delchecks=delchecks+1; deallocate(ids)
        end if
        if (ic==1) then
            ! The stable log-gamma ratio and log1p formulas approach the Poisson limit.
            other=glm_negative_binomial_log(y,x,1.0e-20_dp,add_intercept=add==1,offset=off,exposure=expo, &
                freq_weights=fw,var_weights=vw,tol=1.0e-12_dp,max_iter=500)
            pf=glm_poisson(y,x,add_intercept=add==1,offset=off,exposure=expo,freq_weights=fw,var_weights=vw)
            call success(other,'Poisson limit')
            if (pf%status/=0) error stop 'Poisson comparison fit failed'
            call compare(other%params,pf%params,'Poisson limit parameters')
            call compare(reshape(other%cov_params,[k*k]),reshape(pf%cov_params,[k*k]),'Poisson limit covariance')
            call compare([other%llf,other%deviance,other%pearson_chi2],[pf%llf,pf%deviance,pf%pearson_chi2], &
                'Poisson limit diagnostics')
            bad=glm_negative_binomial_log(y,x,a,freq_weights=0.0_dp*fw)
            if (bad%status==0) error stop 'all-zero frequencies accepted'
            bad=glm_negative_binomial_log(y,x,a,freq_weights=-fw)
            if (bad%status==0) error stop 'negative frequencies accepted'
            bad=glm_negative_binomial_log(y,x,a,var_weights=0.0_dp*vw)
            if (bad%status==0) error stop 'zero variance weights accepted'
            bad=glm_negative_binomial_log(y,x,a,freq_weights=fw*0.0001_dp)
            if (bad%status==0) error stop 'insufficient effective observations accepted'
            bad=glm_negative_binomial_log(y,x,a,add_intercept=add==1,start_params=beta(1:k-1))
            if (bad%status==0) error stop 'invalid start length accepted'
            bad=glm_negative_binomial_log(y,x,a,add_intercept=add==1,start_params=beta*nan)
            if (bad%status==0) error stop 'nonfinite start accepted'
            bad=glm_negative_binomial_log(y,x,a,cov_type='HAC',hac_lags=n)
            if (bad%status/=3) error stop 'invalid HAC lags not rejected'
            bad=glm_negative_binomial_log(y,x,a,cov_type='cluster',groups=0*g1)
            if (bad%status/=3) error stop 'single cluster not rejected'
            bad=glm_negative_binomial_log(y,x,a,cov_type='unknown')
            if (bad%status/=3) error stop 'unknown covariance not rejected'
        end if
        deallocate(y,x,off,expo,fw,vw,g1,g2,beta,cov,se,z,pv,mu,rr,rp,rd,pzero,variance,cv)
    end do
    close(u)
    print *, 'Weighted NB2 datasets=',ncase,' robust configurations=',10*ncase,' numerical comparisons=',checks
    print *, 'Integer replications=',repchecks,' zero-row deletions=',delchecks,' negative variance checks=',negvar
    print *, 'Maximum scaled error=',errmax
contains
    subroutine success(res,label)
        type(glm_negative_binomial_results), intent(in) :: res
        character(len=*), intent(in) :: label
        if (res%status/=0.or..not.res%converged) then
            print *, 'Case',ic, label, res%status, trim(res%message)
            error stop 'NB GLM fit failed'
        end if
    end subroutine success
    subroutine compare(actual,expected,label)
        real(dp), intent(in) :: actual(:),expected(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'unexpected size'
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite numerical result'
        err=maxval(abs(actual-expected)/max(1.0_dp,abs(expected)))
        checks=checks+size(actual); errmax=max(errmax,err)
        if (err>2.0e-7_dp) then
            print *, 'Case',ic,label,'scaled error=',err
            print *, actual(1:min(size(actual),8))
            print *, expected(1:min(size(expected),8))
            error stop 'comparison failed'
        end if
    end subroutine compare
end program test_glm_nb_weighted
