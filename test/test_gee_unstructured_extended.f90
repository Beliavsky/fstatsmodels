program test_gee_unstructured_extended
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: gee_unstructured_results, gee_unstructured_fit, gee_constrained_results, &
        gee_fit_constrained, gee_qic_results, gee_score_test_result, gee_compare_score_test
    implicit none
    integer, parameter :: dp=real64
    character(len=24), parameter :: families(0:3)=[character(len=24):: &
        'gamma','inverse_gaussian','negative_binomial','tweedie']
    character(len=16), parameter :: covtypes(3)=[character(len=16)::'robust','naive','bias_reduced']
    type(gee_unstructured_results) :: fit,alt
    type(gee_constrained_results) :: con
    type(gee_qic_results) :: qic
    type(gee_score_test_result) :: st
    real(dp), allocatable :: y(:),x(:,:),off(:),w(:),b(:),mu(:),rob(:,:),naive(:,:),bc(:,:),cv(:,:)
    real(dp), allocatable :: rho(:,:),raw(:,:),extra(:,:),full(:,:),r(:,:)
    integer, allocatable :: g(:),t(:),labels(:),pairs(:,:)
    integer :: u,c,ncase,n,p,f,s,i,k,L,ddof,checks,fitchecks,qchecks,scorechecks
    real(dp) :: param,a,power,scale,pscale,floor,shrink,expected(4),score_ref(2),maxerr,factor
    character(len=512) :: filename
    call get_command_argument(1,filename)
    if (len_trim(filename)==0) filename='test/fixtures/gee_unstructured_extended_reference.dat'
    open(newunit=u,file=trim(filename),status='old')
    read(u,*) ncase
    checks=0; fitchecks=0; qchecks=0; scorechecks=0; maxerr=0.0_dp
    do c=1,ncase
        read(u,*) f,s,n,p,L,ddof,param,floor
        a=1.0_dp; power=1.5_dp
        if (f==2) a=param
        if (f==3) power=param
        allocate(x(n,p),y(n),off(n),w(n),g(n),t(n),b(p),mu(n),rob(p,p),naive(p,p),bc(p,p),cv(p,p))
        allocate(rho(L,L),raw(L,L),pairs(L,L),labels(L))
        do i=1,n
            read(u,*) g(i),t(i),y(i),off(i),w(i),x(i,:)
        end do
        read(u,*) scale,pscale,shrink
        read(u,*) b
        read(u,*) mu
        read(u,*) raw
        read(u,*) rho
        read(u,*) pairs
        read(u,*) labels
        read(u,*) rob
        read(u,*) naive
        read(u,*) bc
        do k=1,3
            if (s==0) then
                fit=gee_unstructured_fit(y,x,g,time=t,ddof=ddof,min_eigen=floor, &
                    family=families(f),alpha=a,var_power=power,offset=off,cov_type=covtypes(k), &
                    tol=1.0e-11_dp,max_iter=1000,relaxation=0.6_dp)
            else
                fit=gee_unstructured_fit(y,x,g,time=t,ddof=ddof,min_eigen=floor, &
                    family=families(f),alpha=a,var_power=power,offset=off,weights=w,cov_type=covtypes(k), &
                    tol=1.0e-11_dp,max_iter=1000,relaxation=0.6_dp)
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
            end if
        end do
        if (s==0) then
            allocate(extra(n,1),full(n,p+1),r(1,p+1))
            read(u,*) extra
            read(u,*) score_ref
            st=gee_compare_score_test(fit,y,x,extra,g,time=t)
            if (st%status/=0.or.st%df/=1) error stop 'Unstructured score test failed'
            call check([st%statistic,st%pvalue],score_ref,'added-regressor score')
            full(:,:p)=x; full(:,p+1)=extra(:,1)
            r=0.0_dp; r(1,p+1)=1.0_dp
            con=gee_fit_constrained(y,full,g,r,[0.17_dp],family=families(f),alpha=a,var_power=power, &
                cov_struct='unstructured',time=t,ddof=ddof,min_eigen=floor, &
                offset=off-0.17_dp*extra(:,1),cov_type='bias_reduced', &
                tol=1.0e-11_dp,max_iter=1000,relaxation=0.6_dp)
            if (con%status/=0.or.con%restriction_test%status/=0) then
                print *, trim(con%message),trim(con%restriction_test%message)
                error stop 'Constrained unstructured GEE failed'
            end if
            call check(con%params,[b,0.17_dp],'constrained coefficients')
            call check(con%fittedvalues,mu,'constrained fitted means')
            call check([con%scale],[scale],'constrained scale')
            call check(reshape(con%cov_robust(:p,:p),[p*p]),reshape(rob,[p*p]),'constrained robust')
            call check(reshape(con%cov_naive(:p,:p),[p*p]),reshape(naive,[p*p]),'constrained naive')
            call check(reshape(con%cov_robust_bc(:p,:p),[p*p]),reshape(bc,[p*p]),'constrained BC')
            call check(con%cov_robust(:,p+1),[(0.0_dp,i=1,p+1)],'fixed covariance')
            call check([con%restriction_test%statistic,con%restriction_test%pvalue],score_ref,'restriction score')
            scorechecks=scorechecks+1
            deallocate(extra,full,r)
            alt=gee_unstructured_fit(y,x,g,time=t,ddof=ddof,min_eigen=floor, &
                family=families(f),alpha=a,var_power=power,offset=off,weights=w,cov_type='bias_reduced', &
                tol=1.0e-11_dp,max_iter=1000,relaxation=0.6_dp)
            call success(alt)
            call compare_fit(alt)
            if (f/=2) then
                factor=100.0_dp
                alt=gee_unstructured_fit(y*factor,x,g,time=t,ddof=ddof,min_eigen=floor, &
                    family=families(f),var_power=power,offset=off+log(factor),cov_type='bias_reduced', &
                    tol=1.0e-11_dp,max_iter=1000,relaxation=0.6_dp)
                call success(alt)
                call check(alt%params,b,'response scaling coefficients')
                call check(alt%fittedvalues/factor,mu,'response scaling means')
                call check(reshape(alt%correlation,[L*L]),reshape(rho,[L*L]),'response scaling correlation')
                call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'response scaling robust')
                call check(reshape(alt%cov_naive,[p*p]),reshape(naive,[p*p]),'response scaling naive')
                call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'response scaling BC')
            end if
        else
            factor=1.0e10_dp
            alt=gee_unstructured_fit(y(n:1:-1),x(n:1:-1,:),g(n:1:-1),time=t(n:1:-1), &
                ddof=ddof,min_eigen=floor,family=families(f),alpha=a,var_power=power, &
                offset=off(n:1:-1),weights=w(n:1:-1)*factor,cov_type='bias_reduced', &
                tol=1.0e-11_dp,max_iter=1000,relaxation=0.6_dp)
            call success(alt)
            call check(alt%params,b,'weighted reversal coefficients')
            call check(alt%fittedvalues(n:1:-1),mu,'weighted reversal means')
            call check(reshape(alt%correlation,[L*L]),reshape(rho,[L*L]),'weighted reversal correlation')
            call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'weighted reversal robust')
            call check(reshape(alt%cov_naive*factor,[p*p]),reshape(naive,[p*p]),'weighted rescaling naive')
            call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'weighted reversal BC')
        end if
        ! Duplicate occasions in the same cluster must not enter the solver.
        if (c==1) then
            i=findloc(g(2:),g(1),dim=1)+1
            if (i<=1) error stop 'Missing repeated cluster in test data'
            k=t(i)
            t(i)=t(1)
            alt=gee_unstructured_fit(y,x,g,t,family=families(f),offset=off)
            if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted duplicate occasion'
            t(i)=k
        end if
        y(1)=-1.0_dp
        alt=gee_unstructured_fit(y,x,g,time=t,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted negative response'
        y(1)=0.0_dp
        if (f<2) then
            alt=gee_unstructured_fit(y,x,g,time=t,family=families(f),offset=off)
        else if (f==2) then
            alt=gee_unstructured_fit(y,x,g,time=t,family=families(f),alpha=0.0_dp,offset=off)
        else
            alt=gee_unstructured_fit(y,x,g,time=t,family=families(f),var_power=2.0_dp,offset=off)
        end if
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted invalid family input'
        alt=gee_unstructured_fit(0.0_dp*y,x,g,time=t,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted all-zero response'
        deallocate(x,y,off,w,g,t,b,mu,rob,naive,bc,cv,rho,raw,pairs,labels)
    end do
    close(u)
    print *, 'PASS extended unstructured GEE:',ncase,'datasets;',fitchecks,'fits;',qchecks,'QIC comparisons;', &
        checks,'numerical checks; max scaled error',maxerr
    print *, 'PASS score and constrained references:',scorechecks
contains
    subroutine success(a)
        type(gee_unstructured_results), intent(in) :: a
        if (a%status/=0.or..not.a%converged) then
            print *, 'case',c,'family',f,'weight flag',s,'status',a%status,trim(a%message),a%iterations
            error stop 'Unstructured GEE fit failed'
        end if
        fitchecks=fitchecks+1
    end subroutine
    subroutine compare_fit(a)
        type(gee_unstructured_results), intent(in) :: a
        call check(a%params,b,'coefficients')
        call check(reshape(a%raw_correlation,[L*L]),reshape(raw,[L*L]),'raw correlations')
        call check(reshape(a%correlation,[L*L]),reshape(rho,[L*L]),'correlations')
        call check([a%pearson_scale,a%shrinkage,a%scale],[pscale,shrink,scale],'scale/shrinkage')
        if (any(a%pair_counts/=pairs).or.any(a%occasions/=labels)) error stop 'Incorrect pair counts'
        if (a%ddof_association/=ddof) error stop 'Incorrect association ddof'
        if (a%sparse_pairs/=sum([(count(pairs(i,:i-1)<=ddof),i=2,L)])) error stop 'Incorrect sparse-pair count'
        if (a%projected.neqv.(shrink>1.0e-12_dp)) error stop 'Incorrect projection flag'
        if (f==2) call check([a%alpha],[param],'stored alpha')
        if (f==3) call check([a%var_power],[param],'stored variance power')
        call check(a%fittedvalues,mu,'fitted means')
        call check(a%predict(x,off),mu,'prediction')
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
            error stop 'Unstructured GEE comparison failed'
        end if
    end subroutine
end program test_gee_unstructured_extended
