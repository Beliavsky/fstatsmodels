program test_smoothing_spline
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_positive_inf
    use statsmodels, only : smoothing_spline_fit, smoothing_spline_results, smoothing_spline_prediction, &
        spline_success, spline_invalid, spline_numerical, spline_budget
    implicit none
    type(smoothing_spline_results) :: fit,other
    type(smoothing_spline_prediction) :: pred
    real(dp), allocatable :: x(:),y(:),w(:),q(:),f(:),h(:),mu(:),der(:),der2(:),var(:),lower(:),upper(:)
    real(dp) :: args(4),info(6),tol,scalederr(3),inf,large_lambda,gcverr
    integer :: nc,mode,n,m,nk,no,i,j,u,checks,counts(3),budget_count
    character(len=512) :: path
    path='test/fixtures/smoothing_spline_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*) nc
    checks=0; counts=0; scalederr=0.0_dp; budget_count=0; gcverr=0.0_dp
    inf=ieee_value(0.0_dp,ieee_positive_inf)
    do i=1,nc
        read(u,*) mode,n,m,nk,no
        allocate(x(n),y(n),w(n),q(m),f(n),h(n),mu(m),der(m),der2(m),var(m),lower(m),upper(m))
        read(u,*) args
        read(u,*) x
        read(u,*) y
        read(u,*) w
        read(u,*) q
        read(u,*) info
        read(u,*) f
        read(u,*) h
        read(u,*) mu
        read(u,*) der
        read(u,*) der2
        read(u,*) var
        read(u,*) lower
        read(u,*) upper
        counts(mode+1)=counts(mode+1)+1
        select case(mode)
        case(0)
            fit=smoothing_spline_fit(x,y,penalty=args(1),weights=w)
            tol=2.0e-8_dp
        case(1)
            fit=smoothing_spline_fit(x,y,weights=w,target_df=args(1),tol=1.0e-10_dp)
            tol=2.0e-7_dp
        case(2)
            fit=smoothing_spline_fit(x,y,weights=w,tol=1.0e-8_dp)
            tol=2.0e-5_dp
        end select
        if (fit%status==spline_budget) budget_count=budget_count+1
        call require(fit%status==spline_success.or.(mode==2.and.fit%status==spline_budget),'fit status')
        call require(fit%nknots==nk.and.fit%nobs==no,'dimensions')
        call require(all(fit%leverage>=0.0_dp).and.all(fit%leverage<=1.0_dp),'valid leverages')
        call compare([sum(fit%leverage)],[fit%effective_df],2.0e-6_dp,'trace of leverages')
        if (mode==1) call compare([fit%effective_df],[args(1)],1.1e-10_dp,'target df')
        if (ieee_is_finite(info(5))) then
            if (mode==2) then
                gcverr=max(gcverr,max(0.0_dp,fit%gcv/args(4)-info(5))/max(1.0_dp,info(5)))
                checks=checks+1
                call require(fit%gcv/args(4)<=info(5)+2.0e-7_dp*max(1.0_dp,info(5)),'GCV minimum')
            else
                call compare([fit%gcv/args(4)],info(5:5),tol,'GCV')
            end if
        else
            call require(.not.ieee_is_finite(fit%gcv),'undefined interpolation GCV')
        end if
        ! The GCV objective can be almost flat near its limiting models;
        ! its optimizer is not uniquely determined there. Compare the
        ! objective for GCV fits, and full parameter/prediction references
        ! for all fixed and target-df cases.
        if (mode/=2) then
            call compare([fit%effective_df,fit%trace_s2,fit%df_resid,fit%weighted_rss/args(4)], &
                info(1:4),tol,'fit statistics')
            if (ieee_is_finite(info(6)).and.info(3)>1.0e-7_dp) then
                call compare([fit%sigma2/args(4)],info(6:6),3.0e-6_dp,'residual variance')
            end if
            call compare(fit%fittedvalues,f,tol,'fitted values')
            call compare(fit%leverage,h,tol,'leverage')
            pred=fit%predict(q,noise_variance=0.7_dp*args(4))
            call require(pred%status==spline_success,'prediction status')
            call compare(pred%mean,mu,tol,'prediction')
            call compare(pred%derivative*args(3),der,tol,'derivative')
            call compare((pred%second_derivative*args(3))*args(3),der2,tol,'second derivative')
            call compare(pred%variance,var,tol,'prediction variance')
            call compare(pred%lower,lower,tol,'lower confidence bound')
            call compare(pred%upper,upper,tol,'upper confidence bound')
        end if
        pred=fit%predict(inference=.false.)
        call compare(pred%mean,fit%fittedvalues,2.0e-9_dp,'training prediction')
        deallocate(x,y,w,q,f,h,mu,der,der2,var,lower,upper)
    end do
    close(u)
    print '(a,3i6)', 'Fixed, target df and GCV reference cases: ',counts
    print '(a,i0)', 'Scalar numerical checks: ',checks
    print '(a,3es14.5)', 'Max scaled discrepancy (fixed/target/GCV training): ',scalederr
    print '(a,i0)', 'GCV budget cases: ',budget_count
    print '(a,es14.5)', 'Maximum scaled GCV excess: ',gcverr
    ! Exact natural interpolation, linear extrapolation and the affine nullspace.
    allocate(x(41),y(41),w(41))
    x=[(real(j-1,dp)/40.0_dp,j=1,41)]
    y=3.0_dp-2.0_dp*x; w=1.0_dp
    mode=0
    do j=1,3
        large_lambda=10.0_dp**(j-5)
        fit=smoothing_spline_fit(x,y,large_lambda)
        call require(fit%status==spline_success,'linear nullspace')
        call compare(fit%fittedvalues,y,1.0e-12_dp,'linear reproduction')
        pred=fit%predict([-1.0_dp,0.0_dp,.35_dp,1.0_dp,2.0_dp],noise_variance=1.0_dp)
        call compare(pred%mean,[5.0_dp,3.0_dp,2.3_dp,1.0_dp,-1.0_dp],1.0e-12_dp,'linear extrapolation')
        call compare(pred%second_derivative,[0.0_dp,0.0_dp,0.0_dp,0.0_dp,0.0_dp],1.0e-10_dp,'natural curvature')
    end do
    fit=smoothing_spline_fit(x,y,penalty=0.0_dp)
    call require(ieee_is_nan(fit%sigma2),'saturated variance unavailable')
    pred=fit%predict(x)
    call require(all(ieee_is_nan(pred%variance)),'saturated intervals unavailable')
    pred=fit%predict(x,noise_variance=2.0_dp)
    call compare(pred%variance,2.0_dp*w,1.0e-12_dp,'interpolation variance')
    fit=smoothing_spline_fit(x,y,penalty=inf)
    call require(fit%effective_df==2.0_dp,'linear limit')
    other=smoothing_spline_fit(x,y,target_df=5.0_dp,max_iter=1)
    call require(other%status==spline_budget.and..not.other%converged,'target budget')
    other=smoothing_spline_fit(x,y,penalty=-1.0_dp)
    call require(other%status==spline_invalid,'negative penalty')
    other=smoothing_spline_fit(x,y,target_df=1.0_dp)
    call require(other%status==spline_invalid,'invalid df')
    other=smoothing_spline_fit(x,y,weights=-w)
    call require(other%status==spline_invalid,'negative weights')
    other=smoothing_spline_fit(w,y,penalty=0.1_dp)
    call require(other%status==spline_invalid,'single distinct knot')
    other=smoothing_spline_fit(x,y,penalty=0.1_dp,target_df=4.0_dp)
    call require(other%status==spline_invalid,'conflicting selectors')
    ! A tiny positive penalty must not be confused with exact interpolation.
    y=sin(6.0_dp*x)+0.01_dp*cos(200.0_dp*x)
    fit=smoothing_spline_fit(x,y,penalty=1.0e-24_dp)
    other=smoothing_spline_fit(x,y,penalty=1.0e-20_dp)
    call require(fit%status==spline_success.and.other%status==spline_success,'tiny positive penalties')
    call require(fit%df_resid>0.0_dp.and.ieee_is_finite(fit%sigma2),'stable residual trace')
    call compare([fit%sigma2,fit%gcv],[other%sigma2,other%gcv],1.0e-10_dp,'near-interpolation limit')
    deallocate(x,y,w)
    ! Large input: at a fixed local smoothing strength the pentadiagonal
    ! algorithm needs only linear memory. Do not request all n variances.
    n=100000
    allocate(x(n),y(n))
    x=[(real(j-1,dp)/real(n-1,dp),j=1,n)]
    y=sin(6.0_dp*x)+0.01_dp*cos(10000.0_dp*x)
    fit=smoothing_spline_fit(x,y,penalty=1.0e-20_dp)
    call require(fit%status==spline_success,'large banded fit')
    call require(fit%effective_df>2.0_dp.and.fit%effective_df<real(n,dp),'large trace')
    pred=fit%predict([0.0_dp,0.5_dp,1.0_dp],noise_variance=0.7_dp)
    call require(all(ieee_is_finite(pred%variance)),'large prediction variance')
    print '(a,i0,a)', 'Large banded fit (',n,' knots) passed.'
    print '(a)', 'PASS: smoothing spline tests'
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        if (.not.ok) then
            print '(a,i0,a,i0,2a)', 'Case ',i,' mode ',mode,': ',label
            print *, 'status, penalty, normalized penalty, df, gcv:',fit%status,fit%penalty, &
                fit%normalized_penalty,fit%effective_df,fit%gcv
            error stop 'smoothing spline check failed'
        end if
    end subroutine
    subroutine compare(a,b,t,label)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: label
        real(dp) :: err
        integer :: k
        call require(size(a)==size(b),'comparison dimensions')
        call require(all(ieee_is_finite(a)).and.all(ieee_is_finite(b)),label//' finite')
        err=maxval(abs(a-b)/max(1.0_dp,abs(b)))
        checks=checks+size(a)
        scalederr(mode+1)=max(scalederr(mode+1),err)
        if (err>t) then
            k=maxloc(abs(a-b)/max(1.0_dp,abs(b)),dim=1)
            print *, 'comparison discrepancy ',err,' at ',k,': ',a(k),b(k),' tolerance ',t
            call require(.false.,label)
        end if
    end subroutine
end program
