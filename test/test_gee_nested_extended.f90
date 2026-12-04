program test_gee_nested_extended
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: gee_results, gee_nested_results, gee_nested_fit, gee_qic_results, gee_constrained_results, &
        gee_fit_constrained, gee_score_test_result, gee_compare_score_test
    implicit none
    integer, parameter :: dp=real64
    character(len=24), parameter :: families(0:3)=[character(len=24):: &
        'gamma','inverse_gaussian','negative_binomial','tweedie']
    character(len=16), parameter :: covtypes(3)=[character(len=16)::'robust','naive','bias_reduced']
    type(gee_nested_results) :: fit,alt
    type(gee_constrained_results) :: con
    type(gee_qic_results) :: qic
    type(gee_score_test_result) :: st
    real(dp), allocatable :: y(:),x(:,:),off(:),w(:),b(:),mu(:),rob(:,:),naive(:,:),bc(:,:),cv(:,:)
    real(dp), allocatable :: extra(:,:),full(:,:),r(:,:)
    integer, allocatable :: g(:), labels(:,:)
    integer(int64), allocatable :: pairs(:)
    real(dp), allocatable :: rho(:),raw(:),vc(:)
    integer :: u,c,ncase,n,p,f,s,i,k,nlev,proj,checks,fitchecks,qchecks,scorechecks
    real(dp) :: param,a,power,scale,pscale,floor,expected(4),score_ref(2),maxerr,factor
    character(len=512) :: filename
    call get_command_argument(1,filename)
    if (len_trim(filename)==0) filename='test/fixtures/gee_nested_extended_reference.dat'
    open(newunit=u,file=trim(filename),status='old')
    read(u,*) ncase
    checks=0; fitchecks=0; qchecks=0; scorechecks=0; maxerr=0.0_dp
    do c=1,ncase
        read(u,*) f,s,n,p,nlev,param,floor
        a=1.0_dp; power=1.5_dp
        if (f==2) a=param
        if (f==3) power=param
        allocate(x(n,p),y(n),off(n),w(n),g(n),b(p),mu(n),rob(p,p),naive(p,p),bc(p,p),cv(p,p))
        allocate(labels(n,nlev),rho(nlev),raw(nlev),vc(nlev),pairs(nlev))
        do i=1,n
            read(u,*) labels(i,:),y(i),off(i),w(i),x(i,:)
        end do
        g=labels(:,1)
        read(u,*) scale,pscale,proj
        read(u,*) b
        read(u,*) mu
        read(u,*) rho
        read(u,*) raw
        read(u,*) vc
        read(u,*) pairs
        read(u,*) rob
        read(u,*) naive
        read(u,*) bc
        do k=1,3
            if (s==0) then
                fit=gee_nested_fit(y,x,g,labels(:,2:),min_residual=floor,family=families(f),alpha=a,var_power=power,offset=off, &
                    cov_type=covtypes(k),tol=1.0e-11_dp,max_iter=1000)
            else
                fit=gee_nested_fit(y,x,g,labels(:,2:),min_residual=floor, &
                    family=families(f),alpha=a,var_power=power, &
                    offset=off,weights=w, &
                    cov_type=covtypes(k),tol=1.0e-11_dp,max_iter=1000)
            end if
            call success(fit)
            call compare_fit(fit)
            select case(k)
            case(1)
                cv=rob
            case(2)
                cv=naive
            case(3)
                cv=bc
                if (.not.fit%bias_reduced_available) error stop 'Bias-reduced covariance unavailable'
                call check(reshape(fit%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'bias-reduced covariance')
            end select
            call check(fit%bse,sqrt([(cv(i,i),i=1,p)]),'standard errors')
            call check(fit%zvalues,b/sqrt([(cv(i,i),i=1,p)]),'z statistics')
            call check(fit%pvalues,erfc(abs(b/sqrt([(cv(i,i),i=1,p)]))/sqrt(2.0_dp)),'pvalues')
            if (s==0) then
                read(u,*) expected
                qic=fit%qic(y,x,scale=scale*1.15_dp)
                call check_qic(qic,expected)
                read(u,*) expected
                qic=fit%qic(y,x,scale=scale*1.15_dp,trace_method='independence')
                call check_qic(qic,expected)
                read(u,*) expected
                qic=fit%qic(y,x,scale=scale*1.15_dp,n_step=257)
                call check_qic(qic,expected)
            end if
        end do
        if (s==0) then
            allocate(extra(n,1),full(n,p+1),r(1,p+1))
            read(u,*) extra
            read(u,*) score_ref
            st=gee_compare_score_test(fit,y,x,extra,g,dep_data=labels(:,2:))
            if (st%status/=0.or.st%df/=1) error stop 'nested score test failed'
            call check([st%statistic,st%pvalue],score_ref,'added-regressor score')
            full(:,:p)=x; full(:,p+1)=extra(:,1)
            r=0.0_dp; r(1,p+1)=1.0_dp
            con=gee_fit_constrained(y,full,g,r,[0.17_dp],family=families(f),alpha=a,var_power=power, &
                cov_struct='nested',dep_data=labels(:,2:),min_residual=floor, &
                offset=off-0.17_dp*extra(:,1),cov_type='bias_reduced', &
                tol=1.0e-11_dp,max_iter=1000)
            if (con%status/=0.or.con%restriction_test%status/=0) then
                print *, trim(con%message),trim(con%restriction_test%message)
                error stop 'Constrained nested GEE failed'
            end if
            call check(con%params,[b,0.17_dp],'constrained coefficients')
            call check(con%fittedvalues,mu,'constrained fitted means')
            call check([con%dep_params,con%scale],[rho(1),scale],'constrained association and scale')
            call check(reshape(con%cov_robust(:p,:p),[p*p]),reshape(rob,[p*p]),'constrained robust covariance')
            call check(reshape(con%cov_naive(:p,:p),[p*p]),reshape(naive,[p*p]),'constrained naive covariance')
            call check(reshape(con%cov_robust_bc(:p,:p),[p*p]),reshape(bc,[p*p]),'constrained BC covariance')
            call check(con%cov_robust(:,p+1),[(0.0_dp,i=1,p+1)],'fixed coefficient covariance')
            call check([con%restriction_test%statistic,con%restriction_test%pvalue],score_ref,'restriction test')
            qic=con%qic(y,full,scale=scale*1.15_dp)
            block
                type(gee_qic_results) :: q0
                q0=fit%qic(y,x,scale=scale*1.15_dp)
                if (q0%status/=0) error stop 'Ordinary QIC failed'
                call check_qic(qic,[q0%ql,q0%qic,q0%qicu,q0%trace_penalty])
            end block
            alt=gee_nested_fit(y,x,g,labels(:,2:),min_residual=floor, &
                    family=families(f),alpha=a,var_power=power, &
                offset=off,weights=w, &
                cov_type='bias_reduced',tol=1.0e-11_dp,max_iter=1000)
            call success(alt)
            call compare_fit(alt)
            call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'unit weight BC')
            ! Response-scale equivariance for the power-variance continuous families.
            if (f/=2) then
                factor=100.0_dp
                alt=gee_nested_fit(y*factor,x,g,labels(:,2:),min_residual=floor, &
                    family=families(f),var_power=power, &
                offset=off+log(factor), &
                    cov_type='bias_reduced',tol=1.0e-11_dp,max_iter=1000)
                call success(alt)
                call check(alt%params,b,'response scaling coefficients')
                call check(alt%fittedvalues/factor,mu,'response scaling means')
                call check(alt%correlations,rho,'response scaling correlation')
                call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'response scaling robust')
                call check(reshape(alt%cov_naive,[p*p]),reshape(naive,[p*p]),'response scaling naive')
                call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'response scaling BC')
                select case(f)
                case(0)
                    call check([alt%scale],[scale],'Gamma response scaling scale')
                case(1)
                    call check([alt%scale*factor],[scale],'IG response scaling scale')
                case(3)
                    call check([alt%scale/factor**(2.0_dp-power)],[scale],'Tweedie response scaling scale')
                end select
            end if
            scorechecks=scorechecks+1
            deallocate(extra,full,r)
        else
            ! Nested labels are invariant under row reversal.
            ! Also rescale all precision weights by a common positive factor.
            factor=1.0e10_dp
            alt=gee_nested_fit(y(n:1:-1),x(n:1:-1,:),g(n:1:-1),labels(n:1:-1,2:), &
                min_residual=floor,family=families(f),alpha=a,var_power=power, &
                offset=off(n:1:-1),weights=w(n:1:-1)*factor,cov_type='bias_reduced',tol=1.0e-11_dp,max_iter=1000)
            call success(alt)
            call check(alt%params,b,'weighted reversal coefficients')
            call check(alt%fittedvalues(n:1:-1),mu,'weighted reversal means')
            call check([alt%dep_params,alt%scale],[rho(1),scale],'weighted reversal scale and correlation')
            call check(alt%correlations,rho,'weighted reversal correlations')
            call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'weighted reversal robust')
            call check(reshape(alt%cov_naive*factor,[p*p]),reshape(naive,[p*p]),'weighted rescaling naive')
            call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'weighted reversal BC')
        end if
        alt=gee_nested_fit(y,x,[(i,i=1,n)],labels(:,2:),family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted singleton-only groups'
        y(1)=-1.0_dp
        alt=gee_nested_fit(y,x,g,labels(:,2:),min_residual=floor,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted negative response'
        y(1)=0.0_dp
        if (f<2) then
            alt=gee_nested_fit(y,x,g,labels(:,2:),min_residual=floor,family=families(f),offset=off)
        else if (f==2) then
            alt=gee_nested_fit(y,x,g,labels(:,2:),min_residual=floor,family=families(f),alpha=0.0_dp,offset=off)
        else
            alt=gee_nested_fit(y,x,g,labels(:,2:),min_residual=floor,family=families(f),var_power=2.0_dp,offset=off)
        end if
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted invalid family input'
        alt=gee_nested_fit(0.0_dp*y,x,g,labels(:,2:),family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted all-zero response'
        deallocate(x,y,off,w,g,b,mu,rob,naive,bc,cv,labels,rho,raw,vc,pairs)
    end do
    close(u)
    print *, 'PASS extended nested GEE:',ncase,'datasets;',fitchecks,'fits;',qchecks,'QIC comparisons;', &
        checks,'numerical checks; max scaled error',maxerr
    print *, 'PASS score and constrained references:',scorechecks
contains
    subroutine success(a)
        class(gee_results), intent(in) :: a
        if (a%status/=0.or..not.a%converged) then
            print *, 'case',c,'family',f,'weight flag',s,'status',a%status,trim(a%message),a%iterations
            error stop 'nested GEE fit failed'
        end if
        fitchecks=fitchecks+1
    end subroutine
    subroutine compare_fit(a)
        type(gee_nested_results), intent(in) :: a
        call check(a%params,b,'coefficients')
        call check(a%raw_components,raw,'raw components')
        call check(a%variance_components,vc,'variance components')
        call check(a%correlations,rho,'correlations')
        call check([a%pearson_scale,a%residual_variance],[pscale,pscale-sum(vc)],'Pearson/residual scale')
        if (any(a%pair_counts/=pairs)) error stop 'Incorrect pair counts'
        if (a%projected.neqv.(proj==1)) error stop 'Incorrect projection flag'
        if (f==2) call check([a%alpha],[param],'stored alpha')
        if (f==3) call check([a%var_power],[param],'stored variance power')
        call check(a%fittedvalues,mu,'fitted means')
        call check(a%predict(x,off),mu,'prediction')
        call check([a%dep_params,a%scale],[rho(1),scale],'association and scale')
        call check(reshape(a%cov_robust,[p*p]),reshape(rob,[p*p]),'robust covariance')
        call check(reshape(a%cov_naive,[p*p]),reshape(naive,[p*p]),'naive covariance')
    end subroutine
    subroutine check_qic(a,ref)
        type(gee_qic_results), intent(in) :: a
        real(dp), intent(in) :: ref(:)
        if (a%status/=0) then
            print *, trim(a%message)
            error stop 'QIC failed'
        end if
        call check([a%ql,a%qic,a%qicu,a%trace_penalty],ref,'QIC')
        qchecks=qchecks+1
    end subroutine
    subroutine check(actual,ref,label)
        real(dp), intent(in) :: actual(:),ref(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(ref)) error stop 'Shape mismatch'
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite comparison'
        err=maxval(abs(actual-ref)/(1.0_dp+abs(ref)))
        maxerr=max(maxerr,err)
        checks=checks+size(ref)
        if (err>2.0e-8_dp) then
            print *, 'case',c,'family',f,'weight flag',s,trim(label),err
            print *, 'actual',actual(:min(size(actual),8))
            print *, 'expected',ref(:min(size(ref),8))
            error stop 'nested GEE comparison failed'
        end if
    end subroutine
end program test_gee_nested_extended
