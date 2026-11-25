program test_nonlinear_ls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only : nonlinear_ls_fit, nonlinear_ls_results
    implicit none
    integer, parameter :: dp=real64
    integer :: u, ncases,case_id,model_id,n,k,p,weighted,analytic,i,j,checks,active_model
    real(dp), allocatable :: x(:,:),y(:),w(:),start(:),params_ref(:),cov_ref(:,:),pred_ref(:),pred(:)
    real(dp) :: ssr_ref,scale_ref,llf_ref,aic_ref,bic_ref,maxerr,nan
    character(len=500) :: filename
    type(nonlinear_ls_results) :: fit,bad

    filename='test/fixtures/nonlinear_ls_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read')
    read(u,*) ncases
    checks=0
    maxerr=0.0_dp
    do case_id=1,ncases
        read(u,*) i,model_id,n,k,p,weighted,analytic
        if (i/=case_id) error stop 'Invalid reference index'
        active_model=model_id
        allocate(x(n,k),y(n),w(n),start(p),params_ref(p),cov_ref(p,p),pred_ref(n))
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) y
        read(u,*) w
        read(u,*) start
        read(u,*) params_ref
        do i=1,p
            read(u,*) cov_ref(i,:)
        end do
        read(u,*) pred_ref
        read(u,*) ssr_ref,scale_ref,llf_ref,aic_ref,bic_ref
        if (weighted==1.and.analytic==1) then
            fit=nonlinear_ls_fit(y,x,prediction,start,weights=w,jac=jacobian,tol=2.0e-10_dp)
        else if (weighted==1) then
            fit=nonlinear_ls_fit(y,x,prediction,start,weights=w,tol=2.0e-10_dp)
        else if (analytic==1) then
            fit=nonlinear_ls_fit(y,x,prediction,start,jac=jacobian,tol=2.0e-10_dp)
        else
            fit=nonlinear_ls_fit(y,x,prediction,start,tol=2.0e-10_dp)
        end if
        if (fit%status/=0) then
            print *, 'NonlinearLS failure case=',case_id,'model=',model_id,'code=',fit%status, &
                'iterations=',fit%iterations,'gradient=',fit%gradient_inf_norm,trim(fit%message)
            error stop 'NonlinearLS fit failed'
        end if
        if (fit%nobs/=n.or.fit%nparams/=p.or.fit%nexog/=k.or.fit%df_resid/=n-p) &
            error stop 'NonlinearLS dimensions wrong'
        call check_vec(fit%params,params_ref,'coefficient',case_id,5.0e-5_dp)
        call check_mat(fit%cov_params,cov_ref,'covariance',case_id,6.0e-5_dp)
        call check_vec(fit%bse,sqrt([(cov_ref(i,i),i=1,p)]),'standard error',case_id,6.0e-5_dp)
        call check_vec(fit%fittedvalues,pred_ref,'fitted prediction',case_id,5.0e-5_dp)
        call check_vec(fit%resid_response,y-pred_ref,'residual',case_id,5.0e-5_dp)
        call check(fit%ssr,ssr_ref,'SSR',case_id,2.0e-7_dp)
        call check(fit%scale,scale_ref,'scale',case_id,2.0e-7_dp)
        call check(fit%llf,llf_ref,'log likelihood',case_id,3.0e-7_dp)
        call check(fit%aic,aic_ref,'AIC',case_id,3.0e-7_dp)
        call check(fit%bic,bic_ref,'BIC',case_id,3.0e-7_dp)
        pred=fit%predict(x,prediction)
        call check_vec(pred,pred_ref,'predict',case_id,5.0e-5_dp)
        pred=fit%predict(x(1:1,:),prediction)
        call check(pred(1),pred_ref(1),'one row',case_id,5.0e-5_dp)
        if (case_id==1) then
            bad=nonlinear_ls_fit(y(1:2),x(1:2,:),prediction,start)
            if (bad%status==0) error stop 'Nonpositive df accepted'
            bad=nonlinear_ls_fit(y,x,prediction,start,weights=-w)
            if (bad%status==0) error stop 'Negative weights accepted'
            bad=nonlinear_ls_fit(y,x,prediction,start,weights=w(:n-1))
            if (bad%status==0) error stop 'Invalid weights shape accepted'
            bad=nonlinear_ls_fit(y,x,prediction,start,max_iter=0)
            if (bad%status==0) error stop 'Invalid max iter accepted'
            bad=nonlinear_ls_fit(y,x,prediction,start,tol=-1.0_dp)
            if (bad%status==0) error stop 'Invalid tolerance accepted'
            nan=ieee_value(0.0_dp,ieee_quiet_nan)
            y(1)=nan
            bad=nonlinear_ls_fit(y,x,prediction,start)
            if (bad%status==0) error stop 'NaN y accepted'
        end if
        deallocate(x,y,w,start,params_ref,cov_ref,pred_ref)
    end do
    close(u)
    print '(a,i0,a,i0,a,es12.4)', 'PASS NonlinearLS reference cases=',ncases, &
        ', comparisons=',checks,', maximum scaled discrepancy=',maxerr
contains
    subroutine prediction(x,params,predicted)
        real(dp), intent(in) :: x(:,:)      !! Predictors (n,k)
        real(dp), intent(in) :: params(:)   !! Parameter vector (3)
        real(dp), intent(out) :: predicted(:) !! Model prediction (n)
        real(dp), allocatable :: z(:),sig(:)
        z=x(:,1)
        select case(active_model)
        case(1)
            predicted=params(1)*exp(-params(2)*z)+params(3)
        case(2)
            sig=1.0_dp/(1.0_dp+exp(-params(2)*(z-params(3))))
            predicted=params(1)*sig
        case(3)
            predicted=params(1)*z/(params(2)+z)+params(3)
        case(4)
            predicted=params(1)*exp(-params(2)*z)+params(3)*x(:,2)
        case default
            error stop 'Unknown nonlinear model'
        end select
    end subroutine prediction
    subroutine jacobian(x,params,jac)
        real(dp), intent(in) :: x(:,:)      !! Predictors (n,k)
        real(dp), intent(in) :: params(:)   !! Parameters (3)
        real(dp), intent(out) :: jac(:,:)   !! Jacobian (n,3)
        real(dp), allocatable :: z(:),s(:),e(:)
        z=x(:,1)
        select case(active_model)
        case(1,4)
            e=exp(-params(2)*z)
            jac(:,1)=e
            jac(:,2)=-params(1)*z*e
            if (active_model==1) then
                jac(:,3)=1.0_dp
            else
                jac(:,3)=x(:,2)
            end if
        case(2)
            s=1.0_dp/(1.0_dp+exp(-params(2)*(z-params(3))))
            jac(:,1)=s
            jac(:,2)=params(1)*(z-params(3))*s*(1.0_dp-s)
            jac(:,3)=-params(1)*params(2)*s*(1.0_dp-s)
        case(3)
            jac(:,1)=z/(params(2)+z)
            jac(:,2)=-params(1)*z/(params(2)+z)**2
            jac(:,3)=1.0_dp
        end select
    end subroutine jacobian
    subroutine check(a,b,what,case_no,tolerance)
        real(dp), intent(in) :: a      !! Computed value
        real(dp), intent(in) :: b      !! Reference value
        character(len=*), intent(in) :: what !! Test label
        integer, intent(in) :: case_no       !! Test index
        real(dp), intent(in) :: tolerance    !! Scaled error limit
        real(dp) :: e
        if (.not.ieee_is_finite(a).or..not.ieee_is_finite(b)) error stop 'Nonfinite comparison'
        e=abs(a-b)/max(1.0_dp,abs(a),abs(b))
        if (e>tolerance) then
            print *, trim(what),'case=',case_no,'actual=',a,'reference=',b,'scaled=',e,'tol=',tolerance
            error stop 'NonlinearLS reference mismatch'
        end if
        maxerr=max(maxerr,e)
        checks=checks+1
    end subroutine check
    subroutine check_vec(a,b,what,case_no,tolerance)
        real(dp), intent(in) :: a(:)     !! Computed vector
        real(dp), intent(in) :: b(:)     !! Reference vector
        character(len=*), intent(in) :: what !! Test label
        integer, intent(in) :: case_no       !! Test index
        real(dp), intent(in) :: tolerance    !! Scaled error limit
        integer :: q
        if (size(a)/=size(b)) error stop 'Shape error for vector'
        do q=1,size(a)
            call check(a(q),b(q),what,case_no,tolerance)
        end do
    end subroutine check_vec
    subroutine check_mat(a,b,what,case_no,tolerance)
        real(dp), intent(in) :: a(:,:)   !! Computed matrix
        real(dp), intent(in) :: b(:,:)   !! Reference matrix
        character(len=*), intent(in) :: what !! Test label
        integer, intent(in) :: case_no       !! Test index
        real(dp), intent(in) :: tolerance    !! Scaled error limit
        integer :: q,r
        if (any(shape(a)/=shape(b))) error stop 'Shape error for matrix'
        do r=1,size(a,2)
            do q=1,size(a,1)
                call check(a(q,r),b(q,r),what,case_no,tolerance)
            end do
        end do
    end subroutine check_mat
end program test_nonlinear_ls
