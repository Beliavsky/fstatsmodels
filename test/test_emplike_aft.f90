! SPDX-License-Identifier: MIT
program test_emplike_aft
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: el_aft_fit, el_aft_test, el_aft_ci, empirical_likelihood_aft_result, &
        empirical_likelihood_aft_test_result, empirical_likelihood_ci_result, empirical_likelihood_result, el_regression_test
    implicit none
    type(empirical_likelihood_aft_result) :: fit
    type(empirical_likelihood_aft_test_result) :: t,rev
    type(empirical_likelihood_ci_result) :: ci
    type(empirical_likelihood_result) :: ordinary
    real(dp), allocatable :: y(:),x(:,:),beta(:),kw(:),null(:),par(:),w(:)
    integer, allocatable :: event(:),idx(:),eff(:),order(:)
    real(dp) :: lr,pv,ll0,ll,alpha,lo,hi,lower,upper,maxerr=0.0_dp
    integer :: nc,nci,n,p,k,i,j,u,checks=0
    character(len=512) :: path
    path='test/fixtures/emplike_aft_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nc,nci
    do i=1,nc
        read(u,*) n,p,k
        allocate(y(n),x(n,p),event(n),idx(k),null(k),beta(p),kw(n),par(p),w(n),eff(n),order(n))
        read(u,*) y; read(u,*) x; read(u,*) event; read(u,*) idx; read(u,*) null
        read(u,*) beta; read(u,*) kw; read(u,*) par; read(u,*) w; read(u,*) eff; read(u,*) lr,pv,ll0,ll
        fit=el_aft_fit(y,x,event)
        if (fit%status/=0) then
            print *, 'fit case',i,fit%message; error stop 'AFT fit failed'
        end if
        call check(fit%params,beta,2.0e-10_dp,'WLS coefficients')
        call check(fit%weights,kw,2.0e-12_dp,'KM masses')
        call check(fit%fittedvalues,matmul(x,beta),2.0e-10_dp,'fitted values')
        call check([fit%loglike],[ll0],2.0e-12_dp,'unrestricted likelihood')
        if (any(fit%event/=eff)) error stop 'effective censor indicators'
        if (fit%n_events/=sum(eff) .or. fit%nobs/=n) error stop 'event counts'
        if (count(eff/=event)==1) then
            if (fit%forced_event<1 .or. fit%forced_event>n) error stop 'missing forced event index'
            if (eff(fit%forced_event)==event(fit%forced_event)) error stop 'wrong forced row'
            fit=el_aft_fit(y,x,event,force_last_event=.false.)
            if (fit%status==0) error stop 'terminal censor should be rejected'
        else if (fit%forced_event/=0) then
            error stop 'unexpected forced event'
        end if
        t=el_aft_test(y,x,event,null,idx)
        if (t%status/=0) then
            print *, 'test case',i,t%status,t%message; error stop 'AFT test failed'
        end if
        if (t%df/=k) error stop 'degrees of freedom'
        call check(t%params,par,5.0e-6_dp,'profile coefficients')
        call check(t%weights,w,5.0e-6_dp,'profile masses')
        call check([t%statistic,t%pvalue,t%unrestricted_loglike,t%loglike],[lr,pv,ll0,ll],2.0e-7_dp,'LR inference')
        call check(t%params(idx),null,1.0e-13_dp,'exact restrictions')
        call check([sum(t%weights)],[1.0_dp],1.0e-10_dp,'normalization')
        if (any(t%weights<0.0_dp) .or. any(abs(pack(t%weights,eff==0))>tiny(1.0_dp))) error stop 'probability support'
        call check(matmul(transpose(x),t%weights*(y-matmul(x,t%params))),spread(0.0_dp,1,p),2.0e-8_dp,'moments')
        t=el_aft_test(y,x,event,beta)
        if (t%status/=0) error stop 'unrestricted null failed'
        call check([t%statistic],[0.0_dp],1.0e-9_dp,'null at WLS')
        if (all(event==1)) then
            ordinary=el_regression_test(y,x,null,idx)
            if (ordinary%status==0) then
                rev=el_aft_test(y,x,event,null,idx)
                call check([rev%statistic],[ordinary%statistic],2.0e-7_dp,'uncensored EL equivalence')
            end if
        end if
        ! A unique terminal time makes reversal invariant even when it is forced.
        if (count(y>=maxval(y))==1 .or. all(event==1)) then
            order=[(j,j=n,1,-1)]
            rev=el_aft_test(y(order),x(order,:),event(order),null,idx)
            if (rev%status/=0) error stop 'reversed test failed'
            call check([rev%statistic],[lr],2.0e-7_dp,'row order invariance')
            call check(rev%weights,w(order),5.0e-6_dp,'weight order invariance')
        end if
        if (i==2) then
            rev=el_aft_test(10.0_dp*y,2.0_dp*x,event,5.0_dp*null,idx)
            if (rev%status/=0) error stop 'scaled test failed'
            call check([rev%statistic],[lr],2.0e-7_dp,'scale invariance')
            call check(rev%params,5.0_dp*par,5.0e-6_dp,'scaled parameters')
            rev=el_aft_test(y,x,event,null,idx,max_iter=0)
            if (rev%status/=1) error stop 'invalid iterations not detected'
        end if
        deallocate(y,x,event,idx,null,beta,kw,par,w,eff,order)
    end do
    do i=1,nci
        read(u,*) n,p,k
        allocate(y(n),x(n,p),event(n))
        read(u,*) y; read(u,*) x; read(u,*) event; read(u,*) alpha,lo,hi,lower,upper
        ci=el_aft_ci(y,x,event,k,lo,hi,alpha)
        if (ci%status/=0) then
            print *, 'CI case',i,ci%message; error stop 'AFT CI failed'
        end if
        call check([ci%lower,ci%upper],[lower,upper],3.0e-6_dp,'confidence limits')
        call check([ci%lower_lr,ci%upper_lr],[ci%critical_value,ci%critical_value],1.0e-7_dp,'CI cutoff')
        call check([sum(ci%lower_weights),sum(ci%upper_weights)],[1.0_dp,1.0_dp],1.0e-10_dp,'CI weights')
        deallocate(y,x,event)
    end do
    close(u)
    ! Invalid design, invalid event, too few events, and terminal censor policy.
    fit=el_aft_fit([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp],[3,1]),[0,0,0])
    if (fit%status==0) error stop 'too few failures'
    fit=el_aft_fit([1.0_dp,2.0_dp,3.0_dp],reshape([1.0_dp,1.0_dp,1.0_dp],[3,1]),[1,2,1])
    if (fit%status==0) error stop 'invalid event indicator'
    fit=el_aft_fit([1.0_dp,2.0_dp,3.0_dp],reshape(spread(1.0_dp,1,6),[3,2]),[1,1,1])
    if (fit%status==0) error stop 'singular design'
    allocate(y(12),x(12,2),event(12))
    x(:,1)=1.0_dp; x(:,2)=[(0.1_dp*j,j=1,12)]
    y=1.5_dp+0.3_dp*x(:,2); event=1; event(3)=0; event(8)=0
    fit=el_aft_fit(y,x,event)
    if (fit%status/=0) error stop 'exact regression fit'
    t=el_aft_test(y,x,event,[1.5_dp,0.3_dp])
    if (t%status/=0) error stop 'exact regression null'
    call check([t%statistic],[0.0_dp],1.0e-10_dp,'exact regression LR')
    t=el_aft_test(y,x,event,[1.5_dp,1.0_dp])
    if (t%status==0) error stop 'infeasible exact regression null'
    ci=el_aft_ci(y,x,event,2,1.0_dp,2.0_dp)
    if (ci%status==0) error stop 'CI bounds must straddle fitted parameter'
    deallocate(y,x,event)
    ! Larger deterministic problem: verify KM mass and moment identities.
    n=5000; allocate(y(n),x(n,2),event(n))
    x(:,1)=1.0_dp; x(:,2)=[(sin(real(j,dp)*0.713_dp),j=1,n)]
    y=0.8_dp+0.5_dp*x(:,2)+[(cos(real(j,dp)*0.173_dp),j=1,n)]
    event=1; event(3:n:4)=0
    fit=el_aft_fit(y,x,event)
    if (fit%status/=0) error stop 'large AFT fit'
    call check([sum(fit%weights)],[1.0_dp],1.0e-12_dp,'large KM normalization')
    call check(matmul(transpose(x),fit%weights*(y-matmul(x,fit%params))),[0.0_dp,0.0_dp],1.0e-11_dp,'large moments')
    t=el_aft_test(y,x,event,fit%params+[0.005_dp,-0.004_dp])
    if (t%status/=0) error stop 'large AFT test'
    call check([sum(t%weights)],[1.0_dp],1.0e-12_dp,'large profile normalization')
    call check(matmul(transpose(x),t%weights*(y-matmul(x,t%params))),[0.0_dp,0.0_dp],1.0e-9_dp,'large profile moments')
    t=el_aft_test(y,x,event,fit%params+[0.005_dp,-0.004_dp],max_iter=1)
    if (t%status/=3) error stop 'EM iteration limit'
    deallocate(y,x,event)
    print '(a,i0,a,i0,a,i0,a,es12.4)' , 'PASS: ',nc,' LR cases, ',nci,' CI cases, ',checks, &
        ' scalar comparisons, maximum scaled error ',maxerr
contains
    subroutine check(a,b,tol,label)
        real(dp), intent(in) :: a(:),b(:),tol
        character(len=*), intent(in) :: label
        real(dp) :: err
        err=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        if (err>tol) then
            print *, 'case',i,trim(label),'error',err,'tolerance',tol
            print *, 'actual',a; print *, 'expected',b
            error stop 'Reference mismatch'
        end if
        checks=checks+size(a); maxerr=max(maxerr,err)
    end subroutine check
end program test_emplike_aft
