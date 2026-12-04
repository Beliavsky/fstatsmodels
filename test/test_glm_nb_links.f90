program test_glm_nb_links
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only : glm_negative_binomial, glm_negative_binomial_log, glm_negative_binomial_results, glm_nb_loglike
    implicit none
    type(glm_negative_binomial_results) :: fit, robust, other, bad
    real(dp), allocatable :: y(:), x(:,:), off(:), expo(:), fw(:), vw(:), beta(:), cov(:,:), &
        se(:), z(:), pv(:), mu(:), rr(:), rp(:), rd(:), pzero(:), variance(:), cv(:,:,:), pred(:)
    integer, allocatable :: g1(:), g2(:), ids(:)
    real(dp) :: a, stats(6), errmax, nan, power
    real(dp), allocatable :: lp
    character(len=20) :: lnk
    integer :: lid, equivalence_checks
    real(dp) :: xb(8,1), yb(8)
    character(len=20), parameter :: links(8)=[character(len=20):: &
        "identity","cloglog","negative_binomial","power","power","power","power","power"]
    integer :: u, ncase, ic, n, p, k, add, mode, i, j, c, nrep, pos, checks, repchecks, delchecks, negvar
    logical :: ok
    character(len=3), parameter :: hc(4)=[character(len=3)::'HC0','HC1','HC2','HC3']
    equivalence_checks=0
    checks=0; repchecks=0; delchecks=0; negvar=0; errmax=0.0_dp
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    open(newunit=u,file='test/fixtures/glm_nb_links_reference.dat',status='old',action='read')
    read(u,*) ncase
    do ic=1,ncase
        read(u,*) n,p,k,add,mode,a,lid,power
        lnk=links(lid)
        if (lnk=="power") lp=power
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
        fit=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off, &
            link=lnk,link_power=lp, &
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
        pred=fit%predict(x,offset=off,valid=ok)
        if (.not.ok) error stop 'valid prediction failed'
        call compare(pred,mu,'prediction')
        other=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off, &
            link=lnk,link_power=lp, &
            freq_weights=fw,var_weights=vw,start_params=beta+0.001_dp,tol=1.0e-12_dp,max_iter=500)
        call success(other,'supplied start')
        call compare(other%params,beta,'supplied start parameters')
        call compare(reshape(other%cov_params,[k*k]),reshape(cov,[k*k]),'supplied start covariance')
        do j=1,10
            select case(j)
            case(1:4)
                c=1
                robust=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off, &
                    link=lnk,link_power=lp, &
                    freq_weights=fw,var_weights=vw,cov_type=hc(j),tol=1.0e-12_dp,max_iter=500)
            case(5:6)
                c=j-3
                if (j==5) then
                    robust=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off, &
                        link=lnk,link_power=lp, &
                        freq_weights=fw,var_weights=vw,cov_type='HAC',hac_lags=3,tol=1.0e-12_dp,max_iter=500)
                else
                    robust=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off, &
                        link=lnk,link_power=lp, &
                        freq_weights=fw,var_weights=vw,cov_type='HAC',hac_lags=3,kernel='uniform', &
                        use_correction=.true.,tol=1.0e-12_dp,max_iter=500)
                end if
            case(7:8)
                c=j-3
                robust=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off, &
                    link=lnk,link_power=lp, &
                    freq_weights=fw,var_weights=vw,cov_type='cluster',groups=g1,use_correction=j==7, &
                    tol=1.0e-12_dp,max_iter=500)
            case(9:10)
                c=j-3
                robust=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off, &
                    link=lnk,link_power=lp, &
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
            other=glm_negative_binomial(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                link=lnk,link_power=lp,var_weights=vw(ids),tol=1.0e-12_dp,max_iter=500)
            call success(other,'replicated fit')
            call compare(other%params,fit%params,'replicated parameters')
            call compare(reshape(other%cov_params,[k*k]),reshape(cov,[k*k]),'replicated nonrobust covariance')
            call compare([other%llf,other%deviance,other%pearson_chi2,other%aic,other%bic_llf,other%df_resid], &
                stats,'replicated statistics')
            other=glm_negative_binomial(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                link=lnk,link_power=lp,var_weights=vw(ids),cov_type='HC0',tol=1.0e-12_dp,max_iter=500)
            call success(other,'replicated HC0')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'replicated HC0 covariance')
            other=glm_negative_binomial(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                link=lnk,link_power=lp,var_weights=vw(ids),cov_type='cluster',groups=g1(ids),groups2=g2(ids), &
                use_correction=.false.,tol=1.0e-12_dp,max_iter=500)
            call success(other,'replicated cluster')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,7),[k*k]),'replicated cluster covariance')
            repchecks=repchecks+1; deallocate(ids)
        end if
        if (any(fw==0.0_dp)) then
            ids=pack([(i,i=1,n)],fw>0.0_dp)
            other=glm_negative_binomial(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                link=lnk,link_power=lp,freq_weights=fw(ids),var_weights=vw(ids),tol=1.0e-12_dp,max_iter=500)
            call success(other,'deleted zero rows')
            call compare(other%params,beta,'zero-row deletion params')
            call compare(reshape(other%cov_params,[k*k]),reshape(cov,[k*k]),'zero-row deletion covariance')
            call compare([other%llf,other%deviance,other%pearson_chi2,other%aic,other%bic_llf,other%df_resid], &
                stats,'zero-row deletion statistics')
            other=glm_negative_binomial(y(ids),x(ids,:),a,add_intercept=add==1,offset=off(ids), &
                link=lnk,link_power=lp,freq_weights=fw(ids),var_weights=vw(ids),cov_type='HC0',tol=1.0e-12_dp,max_iter=500)
            call success(other,'deleted zero rows HC0')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'zero-row deletion HC0')
            delchecks=delchecks+1; deallocate(ids)
        end if
        ! Link metadata, rejected exposure, out-of-domain prediction and starts.
        if (fit%link/=lnk) error stop 'link not stored'
        if (allocated(lp)) then
            if (fit%link_power/=lp) error stop 'power not stored'
        end if
        bad=glm_negative_binomial(y,x,a,add_intercept=add==1,link=lnk,link_power=lp,exposure=expo)
        if (bad%status==0) error stop 'nonlog exposure accepted'
        pred=fit%predict(x,exposure=expo,valid=ok)
        if (ok.or.size(pred)/=0) error stop 'nonlog prediction exposure accepted'
        if (lnk=='negative_binomial') then
            pred=fit%predict(x,offset=100.0_dp+off,valid=ok)
        else if (lnk=='cloglog') then
            pred=fit%predict(x,offset=100.0_dp+off,valid=ok)
        else
            pred=fit%predict(x,offset=-100.0_dp+off,valid=ok)
        end if
        if (ok.or.size(pred)/=0) error stop 'invalid predictor accepted'
        if (lnk=='negative_binomial'.or.lnk=='cloglog') then
            bad=glm_negative_binomial(y,x,a,add_intercept=add==1,link=lnk,link_power=lp, &
                start_params=0.0_dp*beta,offset=100.0_dp+off)
        else
            bad=glm_negative_binomial(y,x,a,add_intercept=add==1,link=lnk,link_power=lp, &
                start_params=0.0_dp*beta,offset=-100.0_dp+off)
        end if
        if (bad%status==0) error stop 'infeasible start accepted' 
        if (ic==1) then
            bad=glm_negative_binomial(y,x,a,link='unknown')
            if (bad%status==0) error stop 'unknown link accepted'
            bad=glm_negative_binomial(y,x,a,link='power',link_power=0.0_dp)
            if (bad%status==0) error stop 'zero exponent accepted'
            bad=glm_negative_binomial(y,x,a,link='power',link_power=nan)
            if (bad%status==0) error stop 'NaN exponent accepted'
        end if
        if (lnk=='identity') then
            other=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off, &
                link='power',link_power=1.0_dp,freq_weights=fw,var_weights=vw,cov_type='HC0', &
                max_iter=500,tol=1.0e-12_dp)
            call success(other,'power one')
            call compare(other%params,beta,'power one params')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'power one HC0')
            equivalence_checks=equivalence_checks+1
        else if (lnk=='negative_binomial') then
            other=glm_negative_binomial(y,x,a,add_intercept=add==1,offset=off,link='canonical', &
                freq_weights=fw,var_weights=vw,cov_type='HC0',max_iter=500,tol=1.0e-12_dp)
            call success(other,'canonical alias')
            call compare(other%params,beta,'canonical alias params')
            call compare(reshape(other%cov_params,[k*k]),reshape(cv(:,:,1),[k*k]),'canonical alias HC0')
            equivalence_checks=equivalence_checks+1
        end if
        if (allocated(lp)) deallocate(lp)
        deallocate(y,x,off,expo,fw,vw,g1,g2,beta,cov,se,z,pv,mu,rr,rp,rd,pzero,variance,cv)
    end do
    close(u)
    ! With constant mean and y>1, cloglog has no interior optimum.
    xb=1.0_dp; yb=2.0_dp
    bad=glm_negative_binomial(yb,xb,link='cloglog',max_iter=150)
    if (bad%status==0.or.bad%converged) error stop 'boundary optimum falsely converged'
    ! Original and new family names call the same implementation.
    yb=[1.0_dp,2.0_dp,0.0_dp,3.0_dp,1.0_dp,0.0_dp,4.0_dp,2.0_dp]
    fit=glm_negative_binomial_log(yb,xb)
    other=glm_negative_binomial(yb,xb,link='log')
    call success(fit,'old log name')
    call success(other,'new log name')
    call compare(fit%params,other%params,'log alias')
    call compare(fit%cov_params(:,1),other%cov_params(:,1),'log alias covariance')
    equivalence_checks=equivalence_checks+1
    print *, 'Equivalent link/name checks=',equivalence_checks
    print *, 'Non-log NB2 datasets=',ncase,' robust configurations=',10*ncase,' numerical comparisons=',checks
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
end program test_glm_nb_links
