! SPDX-License-Identifier: MIT
program test_oneway_ls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : oneway_ls_fit, oneway_ls, oneway_ls_results, hypothesis_results, regression_results
    implicit none
    integer, parameter :: dp=real64
    character(len=12), parameter :: covs(5)=[character(len=12)::'nonrobust','HC0','HC1','HC2','HC3']
    character(len=512) :: file
    type(oneway_ls_results) :: fit, other
    integer, allocatable :: groups(:),labels(:),counts(:),rev(:)
    real(dp), allocatable :: y(:),x(:,:),w(:),scales(:),beta(:,:),fp(:),fj(:),cov(:,:),pv(:)
    real(dp) :: ref(6),vartest(2),rtest(4),worst
    integer :: unit,ncases,ic,n,kraw,k,ng,add,i,j,mode,ct,ip,df,ndiff,casecount,a,b,gg
    file='test/fixtures/oneway_ls_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,file)
    open(newunit=unit,file=trim(file),status='old',action='read')
    read(unit,*) ncases
    worst=0.0_dp
    casecount=0
    do ic=1,ncases
        read(unit,*) n,kraw,k,ng,add
        allocate(groups(n),labels(ng),counts(ng),y(n),x(n,kraw),w(n),scales(ng),beta(k,ng),fp(n),fj(n), &
            cov(k,k),pv(k),rev(n))
        read(unit,*) groups
        read(unit,*) y
        if (kraw>0) read(unit,*) x
        read(unit,*) labels
        read(unit,*) counts
        read(unit,*) scales,beta
        read(unit,*) vartest
        df=n-ng*k
        ndiff=(ng-1)*k
        do i=1,15
            read(unit,*) mode,ct
            fit=oneway_ls_fit(y,x,groups,het=mode/=0,add_intercept=add==1,cov_type=covs(ct),legacy_weights=mode==2)
            if (fit%status/=0) then
                print *, 'case, mode, cov=',ic,mode,ct,': ',trim(fit%message)
                error stop 'oneway_ls_fit failed'
            end if
            if (fit%nobs/=n.or.fit%nvars/=k.or.fit%ngroups/=ng) error stop 'metadata'
            if (any(fit%group_labels/=labels).or.any(fit%group_nobs/=counts)) error stop 'group ordering'
            if (fit%inserted_intercept.neqv.(add==1)) error stop 'intercept flag'
            if (fit%chow_exact_reference.neqv.(mode==0)) error stop 'Chow reference flag'
            if (fit%overall_f_exact_reference.neqv.(mode==0.and.ct==1)) error stop 'F reference flag'
            call check(fit%group_scale,scales,'group scales')
            call check(reshape(fit%group_params,[ng*k]),reshape(beta,[ng*k]),'group params')
            call teststat(fit%variance_test,vartest,ng-1,0,'variance test')
            read(unit,*) w
            call check(fit%weights,w,'weights')
            call check_regression(fit%pooled,k)
            call check_regression(fit%joint,k*ng)
            read(unit,*) fp,fj
            call check(fit%pooled%fittedvalues,fp,'pooled fitted')
            call check(fit%joint%fittedvalues,fj,'joint fitted')
            read(unit,*) ref
            call check([fit%pooled%ssr,fit%joint%ssr,fit%pooled%scale,fit%joint%scale, &
                fit%pooled%llf,fit%joint%llf],ref,'fit summary')
            if (mode==1) call check([fit%joint%scale],[1.0_dp],'inverse variance joint scale')
            read(unit,*) rtest
            call teststat(fit%overall_f,rtest(:2),ndiff,df,'overall F')
            call teststat(fit%overall_wald,rtest(3:),ndiff,0,'overall Wald')
            read(unit,*) rtest
            call teststat(fit%chow,rtest(:2),ndiff,df,'Chow')
            call teststat(fit%lr_test,rtest(3:),ndiff,0,'LR')
            if (ct==1) call check([fit%chow%statistic],[fit%overall_f%statistic],'RSS and Wald F equivalence')
            if (size(fit%pairs)/=ng*(ng-1)/2) error stop 'pair count'
            ip=0
            do a=1,ng-1
                do b=a+1,ng
                    ip=ip+1
                    if (fit%pairs(ip)%group1/=labels(a).or.fit%pairs(ip)%group2/=labels(b)) error stop 'pair labels'
                    read(unit,*) rtest
                    call teststat(fit%pairs(ip)%f_test,rtest(:2),k,df,'pair F')
                    call teststat(fit%pairs(ip)%wald_test,rtest(3:),k,0,'pair Wald')
                end do
            end do
            do gg=1,ng
                read(unit,*) cov,pv
                call check(reshape(fit%by_group(gg)%cov_params,[k*k]),reshape(cov,[k*k]),'group covariance')
                call check(fit%by_group(gg)%pvalues,pv,'group pvalues')
            end do
            ! Check that original observation ordering does not affect estimates or tests.
            if (ct==5.and.mode==1) then
                rev=[(n-j+1,j=1,n)]
                other=oneway_ls(y(rev),x(rev,:),groups(rev),het=.true.,add_intercept=add==1,cov_type='HC3')
                if (other%status/=0) error stop 'permuted fit'
                call check(other%joint%params,fit%joint%params,'row permutation coefficients')
                call check(other%joint%fittedvalues,fit%joint%fittedvalues(rev),'row permutation fitted')
                call check([other%overall_f%statistic,other%lr_test%statistic], &
                    [fit%overall_f%statistic,fit%lr_test%statistic],'row permutation tests')
            end if
            casecount=casecount+1
        end do
        deallocate(groups,labels,counts,y,x,w,scales,beta,fp,fj,cov,pv,rev)
    end do
    close(unit)
    call edge_cases()
    print '(a,i0,a,es12.4)', 'PASS: ',casecount,' OneWayLS reference fits; max scaled discrepancy ',worst
contains
    subroutine check(actual,expected,what)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: what
        real(dp) :: err
        if (size(actual)/=size(expected)) error stop 'reference shape mismatch'
        if (.not.all(ieee_is_finite(actual))) then
            print *, trim(what),': nonfinite output, case',ic,mode,ct
            error stop 'nonfinite'
        end if
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        worst=max(worst,err)
        if (err>2.0e-8_dp) then
            print *, trim(what),' case, mode, cov=',ic,mode,ct,' error=',err
            print *, 'actual:',actual
            print *, 'expected:',expected
            error stop 'reference mismatch'
        end if
    end subroutine
    subroutine check_regression(m,p)
        type(regression_results), intent(in) :: m
        integer, intent(in) :: p
        real(dp) :: b(p),c(p,p),se(p),prob(p)
        read(unit,*) b,c,se,prob
        call check(m%params,b,'regression coefficients')
        call check(reshape(m%cov_params,[p*p]),reshape(c,[p*p]),'regression covariance')
        call check(m%bse,se,'regression bse')
        call check(m%pvalues,prob,'regression pvalues')
    end subroutine
    subroutine teststat(t,v,dnum,dden,what)
        type(hypothesis_results), intent(in) :: t
        real(dp), intent(in) :: v(2)
        integer, intent(in) :: dnum
        integer, intent(in) :: dden
        character(len=*), intent(in) :: what
        if (t%status/=0.or.t%df_num/=dnum.or.t%df_denom/=dden) then
            print *, trim(what),trim(t%message),t%status,t%df_num,t%df_denom,dnum,dden
            error stop 'test status or df'
        end if
        call check([t%statistic,t%pvalue],v,what)
    end subroutine
    subroutine edge_cases()
        real(dp) :: yy(12),xx(12,2),empty(12,0),zz(12)
        integer :: gg(12),j
        type(oneway_ls_results) :: t,u
        gg=[(-huge(1),j=1,6),(huge(1),j=1,6)]
        yy=[1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,7.0_dp]
        xx(:,1)=1.0_dp
        xx(:,2)=[(real(mod(j,6),dp),j=1,12)]
        t=oneway_ls_fit(yy,empty,gg,add_intercept=.true.)
        if (t%status/=0.or.t%overall_f%status/=0) error stop 'intercept-only empty design'
        call check([t%overall_f%statistic],[6.0_dp/7.0_dp],'known one-way ANOVA F')
        u=oneway_ls_fit(yy,xx(:,:1),gg,add_intercept=.true.)
        if (u%status/=0.or.u%inserted_intercept) error stop 'existing intercept'
        call check(u%joint%params,t%joint%params,'intercept already present')
        t=oneway_ls_fit(yy,xx,spread(1,1,12))
        if (t%status==0) error stop 'single group accepted'
        t=oneway_ls_fit(yy,xx,gg(:11))
        if (t%status==0) error stop 'wrong group shape accepted'
        t=oneway_ls_fit(yy,xx,gg,cov_type='HAC')
        if (t%status==0) error stop 'unknown covariance accepted'
        t=oneway_ls_fit(yy,xx,gg,legacy_weights=.true.)
        if (t%status==0) error stop 'inconsistent legacy weights accepted'
        t=oneway_ls_fit(yy,xx,[1,(2,j=1,11)])
        if (t%status==0) error stop 'small group accepted'
        xx(:,2)=xx(:,1)
        t=oneway_ls_fit(yy,xx,gg)
        if (t%status==0) error stop 'rank deficiency accepted'
        zz=yy
        zz(1)=ieee_value(0.0_dp,ieee_quiet_nan)
        t=oneway_ls_fit(zz,xx(:,:1),gg)
        if (t%status==0) error stop 'nonfinite input accepted'
        t=oneway_ls_fit(0.0_dp*yy,xx(:,:1),gg,het=.true.)
        if (t%status==0) error stop 'zero group variance accepted'
        t=oneway_ls_fit(0.0_dp*yy,xx(:,:1),gg)
        if (t%status/=0.or.t%overall_f%status==0.or.t%chow%status==0) error stop 'undefined test not flagged'
    end subroutine
end program test_oneway_ls
