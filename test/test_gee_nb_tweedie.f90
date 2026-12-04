! SPDX-License-Identifier: MIT
program test_gee_nb_tweedie
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels, only : gee_fit, gee_weighted_fit, gee_results, gee_qic_results, &
        gee_constrained_results, gee_fit_constrained, gee_score_test_result, gee_compare_score_test
    implicit none
    integer, parameter :: dp=real64
    character(len=24), parameter :: families(0:1)=[character(len=24)::'negative_binomial','tweedie']
    character(len=16), parameter :: covtypes(3)=[character(len=16)::'robust','naive','bias_reduced']
    type(gee_results) :: fit, alt
    type(gee_qic_results) :: qic
    type(gee_constrained_results) :: con
    type(gee_score_test_result) :: st
    real(dp), allocatable :: extra(:,:),full(:,:),r(:,:)
    real(dp) :: score_ref(2)
    integer :: scorechecks
    real(dp), allocatable :: x(:,:),y(:),off(:),w(:),b(:),mu(:),rob(:,:),naive(:,:),bc(:,:),cv(:,:)
    integer, allocatable :: g(:)
    real(dp) :: rho,scale,maxerr,expected(4),factor,param,a,power
    integer :: u,ncase,c,f,s,n,p,i,k,checks,qchecks,fitchecks
    character(len=16) :: structure,mode,covtype
    character(len=512) :: path
    path='test/fixtures/gee_nb_tweedie_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old')
    read(u,*) ncase
    maxerr=0.0_dp
    checks=0
    qchecks=0
    fitchecks=0
    scorechecks=0
    do c=1,ncase
        read(u,*) f,s,n,p,param
        a=1.0_dp
        power=1.5_dp
        if (f==0) a=param
        if (f==1) power=param
        allocate(x(n,p),y(n),off(n),w(n),g(n),b(p),mu(n),rob(p,p),naive(p,p),bc(p,p),cv(p,p))
        do i=1,n
            read(u,*) g(i),y(i),off(i),w(i),x(i,:)
        end do
        read(u,*) rho,scale
        read(u,*) b
        read(u,*) mu
        read(u,*) rob
        read(u,*) naive
        read(u,*) bc
        structure='exchangeable'
        if (s==0.or.s==2) structure='independence'
        mode='precision'
        covtype='bias_reduced'
        if (s>=5) then
            mode='right'
            covtype='robust'
        end if
        if (s<2) then
            fit=gee_fit(y,x,g,family=families(f),alpha=a,var_power=power,cov_struct=structure,offset=off,cov_type=covtype, &
                tol=1.0e-11_dp,max_iter=1000)
        else if (s==2.or.s==3.or.s==5) then
            fit=gee_fit(y,x,g,family=families(f),alpha=a,var_power=power,cov_struct=structure,offset=off,weights=w, &
                weight_mode=mode,fixed_rho=rho,cov_type=covtype,tol=1.0e-11_dp,max_iter=1000)
        else
            fit=gee_weighted_fit(y,x,g,w,family=families(f),alpha=a,var_power=power,cov_struct=structure,offset=off, &
                weight_mode=mode,cov_type=covtype,tol=1.0e-11_dp,max_iter=1000)
        end if
        call success(fit)
        call compare_fit(fit)
        if (s<2) then
            ! All selected covariance types must preserve coefficients and dispersion.
            do k=1,3
                alt=gee_fit(y,x,g,family=families(f),alpha=a,var_power=power,cov_struct=structure,offset=off, &
                    cov_type=covtypes(k),tol=1.0e-11_dp,max_iter=1000)
                call success(alt)
                call check(alt%params,b,'covariance selection coefficients')
                call check([alt%scale],[scale],'covariance selection scale')
                select case(k)
                case(1)
                    cv=rob
                case(2)
                    cv=naive
                case(3)
                    cv=bc
                end select
                call check(alt%bse,sqrt([(cv(i,i),i=1,p)]),'selected standard errors')
                call check(alt%zvalues,b/sqrt([(cv(i,i),i=1,p)]),'z statistics')
                call check(alt%pvalues,erfc(abs(b/sqrt([(cv(i,i),i=1,p)]))/sqrt(2.0_dp)),'pvalues')
                read(u,*) expected
                qic=alt%qic(y,x,scale=scale*1.15_dp)
                call check_qic(qic,expected)
                read(u,*) expected
                qic=alt%qic(y,x,scale=scale*1.15_dp,trace_method='independence')
                call check_qic(qic,expected)
                read(u,*) expected
                qic=alt%qic(y,x,scale=scale*1.15_dp,n_step=257)
                call check_qic(qic,expected)
            end do
            allocate(extra(n,1),full(n,p+1),r(1,p+1))
            read(u,*) extra
            read(u,*) score_ref
            st=gee_compare_score_test(fit,y,x,extra,g)
            if (st%status/=0.or.st%df/=1) error stop 'NB2/Tweedie GEE score test failed'
            call check([st%statistic,st%pvalue],score_ref,'added regressor score')
            full(:,:p)=x
            full(:,p+1)=extra(:,1)
            r=0.0_dp
            r(1,p+1)=1.0_dp
            con=gee_fit_constrained(y,full,g,r,[0.17_dp],family=families(f),alpha=a,var_power=power,cov_struct=structure, &
                offset=off-0.17_dp*extra(:,1),cov_type='bias_reduced',tol=1.0e-11_dp,max_iter=1000)
            if (con%status/=0.or.con%restriction_test%status/=0) then
                print *, trim(con%message),trim(con%restriction_test%message)
                error stop 'NB2/Tweedie constrained GEE failed'
            end if
            call check(con%params,[b,0.17_dp],'constrained coefficients')
            call check(con%fittedvalues,mu,'constrained means')
            call check(reshape(con%cov_robust(:p,:p),[p*p]),reshape(rob,[p*p]),'constrained covariance')
            call check(reshape(con%cov_naive(:p,:p),[p*p]),reshape(naive,[p*p]),'constrained naive')
            call check(reshape(con%cov_robust_bc(:p,:p),[p*p]),reshape(bc,[p*p]),'constrained BC')
            call check([con%restriction_test%statistic,con%restriction_test%pvalue],score_ref,'restriction test')
            call check(con%cov_robust(:,p+1),[(0.0_dp,i=1,p+1)],'fixed covariance')
            scorechecks=scorechecks+1
            deallocate(extra,full,r)
            ! Unit weights must match ordinary GEE, including its estimated association.
            alt=gee_weighted_fit(y,x,g,w,family=families(f),alpha=a,var_power=power,cov_struct=structure,offset=off, &
                cov_type=covtype,tol=1.0e-11_dp,max_iter=1000)
            call success(alt)
            call compare_fit(alt)
            ! Tweedie response-unit invariance: dispersion scales by factor**(2-power).
            if (f==1) then
                factor=1.0e4_dp
                alt=gee_fit(y*factor,x,g,family=families(f),var_power=power,cov_struct=structure,offset=off, &
                    cov_type=covtype,tol=1.0e-11_dp,max_iter=1000)
                call success(alt)
                call check(alt%params-[log(factor),0.0_dp,0.0_dp],b,'response units coefficients')
                call check(alt%fittedvalues/factor,mu,'response units means')
                call check([alt%dep_params,alt%scale/factor**(2.0_dp-power)],[rho,scale],'response units scale')
                call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'response units sandwich')
                call check(reshape(alt%cov_naive,[p*p]),reshape(naive,[p*p]),'response units naive')
                call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'response units BC')
            end if
        else
            ! Reorder rows and change weights by a common factor.
            factor=1.0e12_dp
            alt=gee_weighted_fit(y(n:1:-1),x(n:1:-1,:),g(n:1:-1),w(n:1:-1)*factor, &
                family=families(f),alpha=a,var_power=power,cov_struct=structure,offset=off(n:1:-1), &
                weight_mode=mode,fixed_rho=rho,cov_type=covtype,tol=1.0e-11_dp,max_iter=1000)
            call success(alt)
            call check(alt%params,b,'weighted reorder coefficients')
            call check([alt%dep_params,alt%scale],[rho,scale],'weighted reorder scale')
            call check(reshape(alt%cov_robust,[p*p]),reshape(rob,[p*p]),'weighted reorder sandwich')
            if (s<5) then
                call check(reshape(alt%cov_naive*factor,[p*p]),reshape(naive,[p*p]),'weighted rescaled naive')
                call check(reshape(alt%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'weighted rescaled BC')
            end if
        end if
        ! Invalid responses rejected; no silent clipping of negative or zero observations.
        y(1)=-1.0_dp
        alt=gee_fit(y,x,g,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted negative response'
        alt=gee_weighted_fit(y,x,g,w,family=families(f),alpha=a,var_power=power,offset=off)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted weighted negative response'
        y(1)=0.0_dp
        if (f==0) then
            alt=gee_fit(y,x,g,family=families(f),alpha=0.0_dp)
        else
            alt=gee_fit(y,x,g,family=families(f),var_power=2.0_dp)
        end if
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted invalid family parameter'
        alt=gee_fit(0.0_dp*y,x,g,family=families(f),alpha=a,var_power=power)
        if (alt%status==0.or.allocated(alt%params)) error stop 'Accepted all-zero response'
        deallocate(x,y,off,w,g,b,mu,rob,naive,bc,cv)
    end do
    close(u)
    print *, 'PASS NB2/Tweedie GEE:',ncase,'datasets;',fitchecks,'fits;',qchecks,'QIC comparisons;', &
        checks,'numerical checks; max scaled error',maxerr
    print *, 'PASS score and constrained references:',scorechecks
contains
    subroutine success(a)
        type(gee_results), intent(in) :: a
        if (a%status/=0.or..not.a%converged) then
            print *, 'case',c,'family',f,'spec',s,'status',a%status,trim(a%message),a%iterations
            error stop 'GEE fit failed'
        end if
        fitchecks=fitchecks+1
    end subroutine
    subroutine compare_fit(a)
        type(gee_results), intent(in) :: a
        call check(a%params,b,'coefficients')
        if (f==0) then
            call check([a%alpha],[param],'stored alpha')
        else
            call check([a%var_power],[param],'stored variance power')
        end if
        call check(a%fittedvalues,mu,'means')
        call check(a%predict(x,off),mu,'predict')
        call check([a%dep_params,a%scale],[rho,scale],'association and scale')
        call check(reshape(a%cov_robust,[p*p]),reshape(rob,[p*p]),'robust covariance')
        if (s<5) then
            if (.not.a%bias_reduced_available) error stop 'BC covariance unavailable'
            call check(reshape(a%cov_naive,[p*p]),reshape(naive,[p*p]),'naive covariance')
            call check(reshape(a%cov_robust_bc,[p*p]),reshape(bc,[p*p]),'BC covariance')
            call check(a%bse,sqrt([(bc(i,i),i=1,p)]),'BC standard errors')
        else
            if (.not.all(ieee_is_nan(a%cov_naive))) error stop 'Unexpected right-weighted naive covariance'
            call check(a%bse,sqrt([(rob(i,i),i=1,p)]),'robust standard errors')
        end if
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
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite GEE comparison'
        err=maxval(abs(actual-ref)/(1.0_dp+abs(ref)))
        maxerr=max(maxerr,err)
        checks=checks+size(ref)
        if (err>2.0e-8_dp) then
            print *, 'case',c,'family',f,'spec',s,label,err
            print *, 'actual',actual
            print *, 'expected',ref
            error stop 'GEE reference mismatch'
        end if
    end subroutine
end program test_gee_nb_tweedie
