program test_gee_ar1_nogrid
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: gee_results, gee_ar1_fit, gee_qic_results, gee_constrained_results, &
        gee_fit_constrained, gee_score_test_result, gee_compare_score_test
    implicit none
    integer, parameter :: dp=real64
    character(len=24), parameter :: families(0:6)=[character(len=24):: &
        'gaussian','binomial','poisson','gamma','inverse_gaussian','negative_binomial','tweedie']
    character(len=16), parameter :: covtypes(3)=[character(len=16)::'robust','naive','bias_reduced']
    type(gee_results) :: fit,alt
    type(gee_constrained_results) :: con
    type(gee_qic_results) :: qic
    type(gee_score_test_result) :: st
    real(dp), allocatable :: y(:),x(:,:),off(:),w(:),b(:),mu(:),rob(:,:),naive(:,:),bc(:,:),cv(:,:)
    real(dp), allocatable :: extra(:,:),full(:,:),r(:,:),time(:),tbad(:)
    integer, allocatable :: g(:)
    integer :: u,c,ncase,n,p,f,s,m,i,j,k,checks,fitchecks,qchecks,scorechecks,positive,zero
    real(dp) :: a,power,rho,scale,expected(4,3),score_ref(2),maxerr,factor
    logical :: compat
    character(len=512) :: filename
    call get_command_argument(1,filename)
    if (len_trim(filename)==0) filename='test/fixtures/gee_ar1_nogrid_reference.dat'
    open(newunit=u,file=trim(filename),status='old')
    read(u,*) ncase
    checks=0; fitchecks=0; qchecks=0; scorechecks=0; maxerr=0.0_dp; positive=0; zero=0
    do c=1,ncase
        read(u,*) f,s,m,n,p,a,power
        compat=m==1
        allocate(x(n,p),y(n),off(n),w(n),g(n),b(p),mu(n),rob(p,p),naive(p,p),bc(p,p),cv(p,p), &
            extra(n,1),time(n),tbad(n))
        do i=1,n
            read(u,*) g(i),time(i),y(i),off(i),w(i),extra(i,1),x(i,:)
        end do
        read(u,*) rho,scale
        read(u,*) b
        read(u,*) mu
        read(u,*) rob
        read(u,*) naive
        read(u,*) bc
        read(u,*) score_ref
        do k=1,3
            read(u,*) expected(:,k)
        end do
        if (rho>0.0_dp) then
            positive=positive+1
        else
            zero=zero+1
        end if
        do k=1,3
            if (s==0) then
                fit=gee_ar1_fit(y,x,g,family=families(f),alpha=a,var_power=power,offset=off, &
                    cov_type=covtypes(k),tol=1.0e-10_dp,max_iter=1000,time=time,statsmodels_compat=compat)
            else
                fit=gee_ar1_fit(y,x,g,family=families(f),alpha=a,var_power=power,offset=off,weights=w, &
                    cov_type=covtypes(k),tol=1.0e-10_dp,max_iter=1000,time=time,statsmodels_compat=compat)
            end if
            call success(fit)
            call compare_fit(fit)
            if (.not.fit%ar1_nogrid) error stop 'Missing nongrid flag'
            if (allocated(fit%ar1_time).eqv.compat) error stop 'Incorrect covariance mode'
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
                qic=fit%qic(y,x,scale=scale*1.15_dp)
                call check_qic(qic,expected(:,k))
            end if
        end do
        if (s==0) then
            st=gee_compare_score_test(fit,y,x,extra,g)
            if (st%status/=0.or.st%df/=1) then
                print *, trim(st%message)
                error stop 'Nongrid AR1 score test failed'
            end if
            call check([st%statistic,st%pvalue],score_ref,'added-regressor score')
            allocate(full(n,p+1),r(1,p+1))
            full(:,:p)=x; full(:,p+1)=extra(:,1)
            r=0.0_dp; r(1,p+1)=1.0_dp
            con=gee_fit_constrained(y,full,g,r,[0.17_dp],family=families(f),alpha=a,var_power=power, &
                cov_struct='autoregressive',offset=off-0.17_dp*extra(:,1),cov_type='bias_reduced', &
                tol=1.0e-10_dp,max_iter=1000,ar1_time=time,statsmodels_compat=compat)
            if (con%status/=0.or.con%restriction_test%status/=0) then
                print *, trim(con%message),trim(con%restriction_test%message)
                error stop 'Constrained nongrid AR1 GEE failed'
            end if
            call check(con%params,[b,0.17_dp],'constrained coefficients')
            call check(con%fittedvalues,mu,'constrained fitted means')
            call check([con%dep_params,con%scale],[rho,scale],'constrained association and scale')
            call check(reshape(con%cov_robust(:p,:p),[p*p]),reshape(rob,[p*p]),'constrained robust covariance')
            call check(reshape(con%cov_naive(:p,:p),[p*p]),reshape(naive,[p*p]),'constrained naive covariance')
            call check(reshape(con%cov_robust_bc(:p,:p),[p*p]),reshape(bc,[p*p]),'constrained BC covariance')
            call check(con%cov_robust(:,p+1),[(0.0_dp,i=1,p+1)],'fixed coefficient covariance')
            call check([con%restriction_test%statistic,con%restriction_test%pvalue],score_ref,'restriction test')
            qic=con%qic(y,full,scale=scale*1.15_dp)
            call check_qic(qic,expected(:,3))
            scorechecks=scorechecks+2
            deallocate(full,r)
            ! Shift each cluster's time origin; all distances remain unchanged.
            alt=gee_ar1_fit(y,x,g,family=families(f),alpha=a,var_power=power,offset=off, &
                cov_type='bias_reduced',tol=1.0e-10_dp,max_iter=1000,time=time+real(g,dp),statsmodels_compat=compat)
            call success(alt)
            call compare_fit(alt)
            call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'time shift BC')
        else
            factor=1.0e6_dp
            alt=gee_ar1_fit(y,x,g,family=families(f),alpha=a,var_power=power,offset=off,weights=w*factor, &
                cov_type='bias_reduced',tol=1.0e-10_dp,max_iter=1000,time=time,statsmodels_compat=compat)
            call success(alt)
            call check(alt%params,b,'weight scaling coefficients')
            call check([alt%dep_params,alt%scale],[rho,scale],'weight scaling association and scale')
            call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'weight scaling robust')
            call check(reshape(alt%cov_naive*factor,[p*p]),reshape(naive,[p*p]),'weight scaling naive')
            call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'weight scaling BC')
        end if
        if (s==0.and..not.compat) then
            ! Omitting compatibility explicitly must select actual distances.
            alt=gee_ar1_fit(y,x,g,time=time,family=families(f),alpha=a,var_power=power,offset=off, &
                tol=1.0e-10_dp,max_iter=1000)
            call success(alt)
            call compare_fit(alt)
        end if
        alt=gee_ar1_fit(y,x,g,time=time(:n-1),family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted wrong time length'
        tbad=time
        tbad(1)=ieee_value(0.0_dp,ieee_quiet_nan)
        alt=gee_ar1_fit(y,x,g,time=tbad,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted nonfinite time'
        do i=1,n
            do j=i+1,n
                if (g(j)==g(i)) exit
            end do
            if (j<=n) exit
        end do
        tbad=time; tbad(j)=tbad(i)
        alt=gee_ar1_fit(y,x,g,time=tbad,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted duplicate time'
        tbad(j)=tbad(i)+1.0e-10_dp
        alt=gee_ar1_fit(y,x,g,time=tbad,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted near-duplicate time'
        tbad(j)=tbad(i)-0.1_dp
        alt=gee_ar1_fit(y,x,g,time=tbad,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted decreasing time'
        alt=gee_ar1_fit(y,x,g,family=families(f),alpha=a,var_power=power,offset=off,statsmodels_compat=.true.)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted compatibility without time'
        deallocate(x,y,off,w,g,b,mu,rob,naive,bc,cv,extra,time,tbad)
    end do
    close(u)
    block
        real(dp) :: xx(12,2),yy(12),tt(12)
        integer :: gg(12),j1
        xx(:,1)=1.0_dp
        xx(:,2)=[(real(j1-1,dp)/12.0_dp,j1=1,12)]
        gg=[(1+(j1-1)/4,j1=1,12)]
        tt=[(real(mod(j1-1,4),dp),j1=1,12)]
        yy=matmul(xx,[1.0_dp,0.25_dp])
        fit=gee_ar1_fit(yy,xx,gg,time=tt,cov_type='naive')
        if (fit%status/=0.or.abs(fit%dep_params)>1.0e-12_dp) error stop 'Perfect fit association'
        call check(fit%params,[1.0_dp,0.25_dp],'perfect Gaussian fit')
        yy=yy+[0.1_dp,0.2_dp,0.15_dp,0.0_dp,-0.2_dp,-0.3_dp,-0.1_dp,0.1_dp,0.0_dp,0.1_dp,0.0_dp,-0.1_dp]
        fit=gee_ar1_fit(yy,xx,gg,time=tt)
        alt=gee_ar1_fit(yy,xx,gg,time=tt,statsmodels_compat=.true.)
        if (fit%status/=0.or.alt%status/=0) error stop 'Equal-spacing nongrid mode failed'
        call check(fit%params,alt%params,'equal-spacing covariance equivalence')
        call check([fit%dep_params],[alt%dep_params],'equal-spacing association equivalence')
        call check(reshape(fit%cov_robust,[4]),reshape(alt%cov_robust,[4]),'equal-spacing robust covariance')
    end block
    print *, 'PASS nongrid AR1 GEE:',ncase,'datasets;',fitchecks,'fits;',qchecks,'QIC comparisons;', &
        checks,'numerical checks; max scaled error',maxerr
    print *, 'PASS score comparisons:',scorechecks,'; positive/zero associations',positive,zero
contains
    subroutine success(a)
        class(gee_results), intent(in) :: a
        if (a%status/=0.or..not.a%converged) then
            print *, 'case',c,'family',f,'weight flag',s,'compat',m,'status',a%status,trim(a%message),a%iterations
            error stop 'Nongrid AR1 GEE fit failed'
        end if
        fitchecks=fitchecks+1
    end subroutine
    subroutine compare_fit(a)
        class(gee_results), intent(in) :: a
        call check(a%params,b,'coefficients')
        call check(a%fittedvalues,mu,'fitted means')
        call check(a%predict(x,off),mu,'prediction')
        call check([a%dep_params,a%scale],[rho,scale],'association and scale')
        call check(reshape(a%cov_robust,[p*p]),reshape(rob,[p*p]),'robust covariance')
        call check(reshape(a%cov_naive,[p*p]),reshape(naive,[p*p]),'naive covariance')
    end subroutine
    subroutine check_qic(a,want)
        type(gee_qic_results), intent(in) :: a
        real(dp), intent(in) :: want(:)
        if (a%status/=0) then
            print *, trim(a%message)
            error stop 'QIC failed'
        end if
        call check([a%ql,a%qic,a%qicu,a%trace_penalty],want,'QIC')
        qchecks=qchecks+1
    end subroutine
    subroutine check(actual,want,label)
        real(dp), intent(in) :: actual(:),want(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        if (size(actual)/=size(want).or..not.all(ieee_is_finite(actual))) error stop 'Invalid comparison'
        err=maxval(abs(actual-want)/(1.0_dp+abs(want)))
        maxerr=max(maxerr,err)
        checks=checks+size(want)
        if (err>2.0e-7_dp) then
            print *, 'Case',c,trim(label),err
            print *, 'Actual',actual
            print *, 'Want',want
            error stop 'Numerical comparison failed'
        end if
    end subroutine
end program
