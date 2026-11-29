program test_additive_backfit
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_is_finite
    use statsmodels, only : additive_model_fit, gam_backfit_fit, additive_backfit_results, additive_backfit_prediction, &
        backfit_success, backfit_invalid, backfit_budget, smoothing_spline_fit, smoothing_spline_results
    implicit none
    type(additive_backfit_results) :: fit,other
    type(additive_backfit_prediction) :: pred
    type(smoothing_spline_results) :: spline
    real(dp), allocatable :: x(:,:),y(:),w(:),lam(:),q(:,:),edf(:),eta(:),mu(:),f(:,:),eq(:),mq(:), &
        fq(:,:),dq(:,:),dm(:,:),part(:,:),actual(:,:)
    real(dp) :: info(5),maxerr(3),tol,inf
    real(dp) :: xx(24,2),yy(24),ww(24),l(2)
    integer :: nc,fam,n,p,m,i,j,u,checks,counts(3),status_counts(0:3)
    character(len=12), parameter :: families(0:2)=[character(len=12)::'gaussian','binomial','poisson']
    character(len=512) :: path
    path='test/fixtures/additive_backfit_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nc
    checks=0; counts=0; status_counts=0; maxerr=0.0_dp
    tol=2.0e-7_dp
    do i=1,nc
        read(u,*) fam,n,p,m
        allocate(x(n,p),y(n),w(n),lam(p),q(m,p),edf(p),eta(n),mu(n),f(n,p), &
            eq(m),mq(m),fq(m,p),dq(m,p),dm(m,p),part(n,p))
        read(u,*) x
        read(u,*) y
        read(u,*) w
        read(u,*) lam
        read(u,*) q
        read(u,*) info
        read(u,*) edf
        read(u,*) eta
        read(u,*) mu
        read(u,*) f
        read(u,*) eq
        read(u,*) mq
        read(u,*) fq
        read(u,*) dq
        read(u,*) dm
        read(u,*) part
        counts(fam+1)=counts(fam+1)+1
        fit=gam_backfit_fit(x,y,lam,family=trim(families(fam)),weights=w,tol=1.0e-10_dp, &
            backfit_tol=2.0e-12_dp,max_sweeps=3000)
        status_counts(fit%status)=status_counts(fit%status)+1
        if (fit%status/=backfit_success) print *, 'case/status/iters/sweeps=',i,fit%status,fit%iterations,fit%sweeps
        call require(fit%status==backfit_success,'convergence')
        call compare([fit%intercept,fit%deviance,fit%roughness_penalty,fit%penalized_objective,fit%approx_df],info,'info')
        call compare(fit%component_df,edf,'component df')
        call compare(fit%linear_predictor,eta,'linear predictor')
        call compare(fit%fittedvalues,mu,'mean')
        call compare(reshape(fit%components,[n*p]),reshape(f,[n*p]),'components')
        call compare(matmul(w,fit%components)/sum(w),spread(0.0_dp,1,p),'centering')
        call require(all(fit%objective_history(2:)<=fit%objective_history(:size(fit%objective_history)-1)+ &
            1.0e-12_dp*max(1.0_dp,fit%objective_history(1))),'objective monotonicity')
        pred=fit%predict(q)
        call require(pred%status==backfit_success,'prediction status')
        call compare(pred%linear_predictor,eq,'out-of-sample eta')
        call compare(pred%mean,mq,'out-of-sample mean')
        call compare(reshape(pred%components,[m*p]),reshape(fq,[m*p]),'out-of-sample components')
        call compare(reshape(pred%link_derivatives,[m*p]),reshape(dq,[m*p]),'derivatives')
        call compare(reshape(pred%marginal_effects,[m*p]),reshape(dm,[m*p]),'marginal effects')
        actual=fit%partial_residuals()
        call require(allocated(actual),'partial residuals allocated')
        call compare(reshape(actual,[n*p]),reshape(part,[n*p]),'partial residuals')
        pred=fit%predict()
        call compare(pred%mean,fit%fittedvalues,'training prediction')
        if (mod(i,8)==1) then
            other=gam_backfit_fit(x(n:1:-1,:),y(n:1:-1),lam,family=trim(families(fam)),weights=w(n:1:-1), &
                tol=1.0e-10_dp,backfit_tol=2.0e-12_dp,max_sweeps=3000)
            call require(other%status==backfit_success,'permutation fit')
            call compare(other%fittedvalues(n:1:-1),fit%fittedvalues,'permutation invariance')
            other=gam_backfit_fit(x,y,lam*7.0_dp,family=trim(families(fam)),weights=w*7.0_dp, &
                tol=1.0e-10_dp,backfit_tol=2.0e-12_dp,max_sweeps=3000)
            call require(other%status==backfit_success,'weight scaled fit')
            call compare(other%fittedvalues,fit%fittedvalues,'weight and penalty scaling')
        end if
        deallocate(x,y,w,lam,q,edf,eta,mu,f,eq,mq,fq,dq,dm,part)
    end do
    close(u)
    print *, 'Reference fits by family:',counts,' checks:',checks
    print *, 'Maximum scaled error by family:',maxerr
    print *, 'Fit status counts:',status_counts
    ! Independent algebraic and interface edge cases.
    fam=0; i=nc+1
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    do j=1,24
        xx(j,1)=real(j-12,dp)/12.0_dp
        xx(j,2)=real(mod(7*j,24),dp)/12.0_dp-1.0_dp
    end do
    yy=2.0_dp+0.7_dp*xx(:,1)-0.9_dp*xx(:,2); ww=1.0_dp
    ww(3)=0.0_dp; l=inf
    fit=additive_model_fit(xx,yy,l,weights=ww,tol=1.0e-12_dp,max_iter=1000)
    call require(fit%status==backfit_success,'linear-limit convergence')
    call compare(fit%fittedvalues,yy,'linear nullspace reproduction')
    pred=fit%predict(xx)
    call compare(pred%link_derivatives(:,1),spread(0.7_dp,1,24),'linear derivative 1')
    call compare(pred%link_derivatives(:,2),spread(-0.9_dp,1,24),'linear derivative 2')
    call compare([fit%approx_df],[3.0_dp],'linear trace')
    yy=cos(2.0_dp*xx(:,1))+0.2_dp*xx(:,2)
    l=0.04_dp
    fit=additive_model_fit(xx(:,:1),yy,l(:1),weights=ww)
    spline=smoothing_spline_fit(xx(:,1),yy,penalty=l(1),weights=ww)
    call require(fit%status==backfit_success,'single smoother convergence')
    call compare(fit%fittedvalues,spline%fittedvalues,'single smoother equivalence')
    call compare([fit%approx_df],[spline%effective_df],'single smoother trace')
    other=additive_model_fit(xx,yy,l,weights=ww,max_iter=1)
    call require(other%status==backfit_budget.and..not.other%converged,'budget warning')
    pred=other%predict()
    call require(pred%status==backfit_success,'budget prediction')
    other=gam_backfit_fit(xx,yy,l,family='invalid')
    call require(other%status==backfit_invalid,'family validation')
    other=gam_backfit_fit(xx,0.0_dp*yy,l,family='poisson')
    call require(other%status==backfit_invalid,'all zero count validation')
    other=gam_backfit_fit(xx,1.0_dp+0.0_dp*yy,l,family='binomial')
    call require(other%status==backfit_invalid,'all one binomial validation')
    other=additive_model_fit(xx,yy,-l)
    call require(other%status==backfit_invalid,'negative penalty validation')
    other=additive_model_fit(xx,yy,l(:1))
    call require(other%status==backfit_invalid,'penalty dimensions validation')
    other=additive_model_fit(xx,yy,l,weights=-ww)
    call require(other%status==backfit_invalid,'negative weights validation')
    other=additive_model_fit(0.0_dp*xx,yy,l)
    call require(other%status==backfit_invalid,'constant predictor validation')
    pred=fit%predict(xx)
    call require(pred%status==backfit_invalid,'prediction dimensions validation')
    ! A sparse, high-count cell forces Newton step halving; its exact
    ! two-cell Poisson MLE is the vector of cell means.
    xx(:,1)=0.0_dp; xx(24,1)=1.0_dp
    yy=1.0_dp; yy(24)=200.0_dp; l=inf
    fit=gam_backfit_fit(xx(:,:1),yy,l(:1),family='poisson',tol=1.0e-10_dp)
    call require(fit%status==backfit_success.and.fit%halvings>0,'Poisson step-halving convergence')
    call compare(fit%fittedvalues,yy,'two-cell Poisson MLE')
    call require(all(fit%objective_history(2:)<=fit%objective_history(:size(fit%objective_history)-1)+ &
        1.0e-12_dp),'damped objective monotonicity')
    print *, 'Poisson step halvings:',fit%halvings
    print *, 'PASS: additive backfitting reference and edge cases; total checks=',checks
contains
    subroutine require(condition,label)
        logical, intent(in) :: condition
        character(len=*), intent(in) :: label
        if (.not.condition) then
            print *, 'FAIL case ',i,': ',label
            error stop 1
        end if
    end subroutine
    subroutine compare(a,b,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        integer :: jmax
        call require(size(a)==size(b),'reference dimensions')
        call require(all(ieee_is_finite(a)),'finite results')
        err=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        maxerr(fam+1)=max(maxerr(fam+1),err)
        checks=checks+size(a)
        if (err>tol) then
            jmax=maxloc(abs(a-b)/max(1.0_dp,abs(b)),dim=1)
            print *, 'Mismatch ',label,' err=',err,' actual/ref=',a(jmax),b(jmax)
        end if
        call require(err<=tol,label)
    end subroutine
end program
