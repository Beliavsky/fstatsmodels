! SPDX-License-Identifier: MIT
! Independent Fortran translation of the nonlinear least-squares algorithm in
! statsmodels.miscmodels.nonlinls.NonlinearLS.  The caller provides a Fortran
! prediction callback instead of subclassing a Python model.
!
! Weights here are *inverse-variance weights*, so the objective is
! sum_i weights(i)*(y_i - f(x_i,theta))**2.  The historical Python
! NonlinearLS.sigma argument instead scales residuals by 1/sigma and has
! known result-statistics limitations.  Unweighted results are comparable.
module statsmodels_nonlinear_ls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use scifort_student_t, only : t_sf
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)

    public :: nonlinear_ls_fit, nonlinear_ls_results, nonlinear_ls_predictor, nonlinear_ls_jacobian

    abstract interface
        subroutine nonlinear_ls_predictor(x,params,prediction)
            import dp
            real(dp), intent(in) :: x(:,:)        !! New design matrix (n,k)
            real(dp), intent(in) :: params(:)     !! Nonlinear parameters (p)
            real(dp), intent(out) :: prediction(:) !! Predicted mean (n)
        end subroutine nonlinear_ls_predictor

        subroutine nonlinear_ls_jacobian(x,params,jac)
            import dp
            real(dp), intent(in) :: x(:,:)        !! Design matrix (n,k)
            real(dp), intent(in) :: params(:)     !! Model parameters (p)
            real(dp), intent(out) :: jac(:,:)     !! d predicted mean/d theta (n,p)
        end subroutine nonlinear_ls_jacobian
    end interface

    type :: nonlinear_ls_results
        real(dp), allocatable :: params(:)          !! Fitted parameter vector (p)
        real(dp), allocatable :: cov_params(:,:)   !! Estimated parameter covariance (p,p)
        real(dp), allocatable :: bse(:)            !! Standard errors (p)
        real(dp), allocatable :: tvalues(:)        !! Parameter estimates / bse (p)
        real(dp), allocatable :: pvalues(:)        !! Two-sided Student-t p-values (p)
        real(dp), allocatable :: fittedvalues(:)   !! Fitted mean (n)
        real(dp), allocatable :: resid_response(:) !! Unweighted residuals (n)
        real(dp), allocatable :: jacobian(:,:)     !! Final model Jacobian (n,p)
        real(dp) :: ssr=0.0_dp                    !! Weighted residual sum of squares
        real(dp) :: scale=0.0_dp                  !! ssr/(n-p)
        real(dp) :: llf=0.0_dp                    !! Concentrated Gaussian log likelihood
        real(dp) :: aic=0.0_dp                    !! -2 llf + 2(p+1) (includes variance)
        real(dp) :: bic=0.0_dp                    !! -2 llf + log(n)(p+1)
        real(dp) :: gradient_inf_norm=0.0_dp      !! Max absolute gradient of half SSR
        integer :: nobs=0                        !! Number of observations
        integer :: nparams=0                     !! Number of model parameters
        integer :: nexog=0                       !! Number of predictor columns
        integer :: df_resid=0                    !! n-p
        integer :: iterations=0                  !! Accepted nonlinear iterations
        integer :: status=1                      !! 0 success; 1 input, 2 convergence, 3 rank
        logical :: converged=.false.             !! LM convergence flag
        character(len=160) :: message='Not fitted' !! Status details
    contains
        procedure :: predict => nonlinear_ls_predict
    end type nonlinear_ls_results

contains
    function nonlinear_ls_fit(y,x,model,start_params,weights,jac,max_iter,tol) result(fit)
        !! Minimize weighted nonlinear residual squares via Levenberg-Marquardt.
        real(dp), intent(in) :: y(:)             !! Observed responses (n)
        real(dp), intent(in) :: x(:,:)           !! Covariates (n,k), no implicit constant
        procedure(nonlinear_ls_predictor) :: model !! User supplied f(x,theta)
        real(dp), intent(in) :: start_params(:)  !! Initial parameter vector (p)
        real(dp), intent(in), optional :: weights(:) !! Precision weights >0, length n
        procedure(nonlinear_ls_jacobian), optional :: jac !! Optional analytic d f/d theta
        integer, intent(in), optional :: max_iter !! Max iterations, default 300
        real(dp), intent(in), optional :: tol    !! Tolerance, default 1e-9
        type(nonlinear_ls_results) :: fit        !! Estimated parameters and inference
        real(dp), allocatable :: theta(:),trial(:),f(:),ftrial(:),w(:),jmat(:,:),info(:,:),grad(:),a(:,:),delta(:)
        real(dp), allocatable :: info_inverse(:,:)
        real(dp) :: obj,obj_trial,lambda,tolerance,gradnorm,stepnorm,scale,criterion
        integer :: n,p,i,iter,attempt,maxit,solve_status
        logical :: accepted,valid,done

        n=size(y);p=size(start_params)
        fit%nobs=n;fit%nparams=p;fit%nexog=size(x,2);fit%df_resid=n-p
        fit%message='Require n>p>=1, X(n,k), finite data, and positive weights'
        if (p<1.or.n<=p.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        if (.not.all(ieee_is_finite(start_params))) return
        allocate(w(n))
        w=1.0_dp
        if (present(weights)) then
            if (size(weights)/=n) return
            if (.not.all(ieee_is_finite(weights))) return
            if (any(weights<=0.0_dp)) return
            w=weights
        end if
        maxit=300
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        theta=start_params
        allocate(f(n),ftrial(n),jmat(n,p),grad(p),info(p,p),a(p,p),delta(p),trial(p))
        call model(x,theta,f)
        if (.not.all(ieee_is_finite(f))) then
            fit%message='Prediction callback returned nonfinite values at initial parameters'
            return
        end if
        obj=sum(w*(y-f)**2)
        if (.not.ieee_is_finite(obj)) return
        lambda=1.0e-3_dp
        done=.false.
        do iter=1,maxit
            call evaluate_jacobian(x,theta,model,jmat,valid,jac)
            if (.not.valid) then
                fit%message='Nonfinite derivative or invalid prediction at finite difference point'
                return
            end if
            call normal_equations(y,f,w,jmat,info,grad)
            gradnorm=maxval(abs(grad))
            fit%gradient_inf_norm=gradnorm
            criterion=tolerance*(1.0_dp+sqrt(obj))
            if (gradnorm<=criterion) then
                done=.true.
                exit
            end if
            accepted=.false.
            do attempt=1,40
                a=info
                do i=1,p
                    a(i,i)=a(i,i)+lambda*max(info(i,i),1.0e-12_dp)
                end do
                call spd_solve(a,grad,delta,solve_status)
                if (solve_status/=0) then
                    lambda=lambda*10.0_dp
                    cycle
                end if
                trial=theta+delta
                call model(x,trial,ftrial)
                if (.not.all(ieee_is_finite(ftrial))) then
                    lambda=lambda*10.0_dp
                    cycle
                end if
                obj_trial=sum(w*(y-ftrial)**2)
                if (ieee_is_finite(obj_trial)) then
                    if (obj_trial<obj) then
                        accepted=.true.
                        exit
                    end if
                end if
                lambda=lambda*10.0_dp
            end do
            if (.not.accepted) then
                ! Near the floating-point minimum a further strict SSE decrease
                ! may be impossible even though the Gauss-Newton score is tiny.
                if (gradnorm<=max(25.0_dp*criterion,2.0e-8_dp*(1.0_dp+obj))) done=.true.
                ! Raw gradients scale with the observation precision.  The
                ! unregularized Gauss-Newton step is a scale-free test.
                call spd_solve(info,grad,delta,solve_status)
                if (solve_status==0) then
                    if (maxval(abs(delta)/(1.0_dp+abs(theta)))<=2.0e-8_dp) done=.true.
                end if
                exit
            end if
            stepnorm=maxval(abs(delta)/(1.0_dp+abs(theta)))
            scale=abs(obj-obj_trial)/max(1.0_dp,obj)
            theta=trial
            f=ftrial
            obj=obj_trial
            fit%iterations=fit%iterations+1
            lambda=max(lambda/3.0_dp,1.0e-13_dp)
            if (stepnorm<=tolerance.or.scale<=tolerance*tolerance) then
                done=.true.
                exit
            end if
        end do
        fit%params=theta
        fit%fittedvalues=f
        fit%resid_response=y-f
        fit%ssr=obj
        fit%converged=done
        if (.not.done) then
            fit%status=2
            fit%message='Levenberg-Marquardt did not converge'
            return
        end if
        call evaluate_jacobian(x,theta,model,jmat,valid,jac)
        if (.not.valid) then
            fit%status=3
            fit%message='Final Jacobian evaluation failed'
            return
        end if
        call normal_equations(y,f,w,jmat,info,grad)
        fit%gradient_inf_norm=maxval(abs(grad))
        call spd_inverse(info,info_inverse,solve_status)
        if (solve_status/=0) then
            fit%status=3
            fit%message='Rank deficient final Jacobian: covariance unavailable'
            return
        end if
        fit%jacobian=jmat
        fit%scale=obj/real(n-p,dp)
        fit%cov_params=fit%scale*info_inverse
        allocate(fit%bse(p),fit%tvalues(p),fit%pvalues(p))
        do i=1,p
            fit%bse(i)=sqrt(max(0.0_dp,fit%cov_params(i,i)))
            if (fit%bse(i)>0.0_dp) then
                fit%tvalues(i)=theta(i)/fit%bse(i)
            else
                fit%tvalues(i)=ieee_value(0.0_dp,ieee_quiet_nan)
            end if
            fit%pvalues(i)=2.0_dp*t_sf(abs(fit%tvalues(i)),real(n-p,dp))
        end do
        fit%llf=-0.5_dp*real(n,dp)*(log(2.0_dp*pi)+1.0_dp+log(max(obj/real(n,dp),tiny(1.0_dp)))) &
            +0.5_dp*sum(log(w))
        fit%aic=-2.0_dp*fit%llf+2.0_dp*real(p+1,dp)
        fit%bic=-2.0_dp*fit%llf+real(p+1,dp)*log(real(n,dp))
        fit%status=0
        fit%message='Converged'
    end function nonlinear_ls_fit

    subroutine evaluate_jacobian(x,theta,model,j,valid,jac)
        !! Central five-point finite differences unless a Jacobian callback is provided.
        real(dp), intent(in) :: x(:,:)         !! Covariates (n,k)
        real(dp), intent(in) :: theta(:)       !! Parameters (p)
        procedure(nonlinear_ls_predictor) :: model !! Prediction callback
        real(dp), intent(out) :: j(:,:)        !! Jacobian (n,p)
        logical, intent(out) :: valid          !! True when every derivative is finite
        procedure(nonlinear_ls_jacobian), optional :: jac !! Analytic Jacobian callback
        real(dp), allocatable :: t(:),f1(:),f2(:),f3(:),f4(:)
        real(dp) :: h
        integer :: i,n,p
        n=size(x,1);p=size(theta)
        if (present(jac)) then
            call jac(x,theta,j)
        else
            allocate(t(p),f1(n),f2(n),f3(n),f4(n))
            do i=1,p
                h=2.0e-4_dp*max(1.0_dp,abs(theta(i)))
                t=theta;t(i)=theta(i)+2.0_dp*h
                call model(x,t,f1)
                t(i)=theta(i)+h
                call model(x,t,f2)
                t(i)=theta(i)-h
                call model(x,t,f3)
                t(i)=theta(i)-2.0_dp*h
                call model(x,t,f4)
                j(:,i)=(-f1+8.0_dp*f2-8.0_dp*f3+f4)/(12.0_dp*h)
            end do
        end if
        valid=all(ieee_is_finite(j))
    end subroutine evaluate_jacobian

    subroutine normal_equations(y,f,w,j,info,grad)
        real(dp), intent(in) :: y(:)       !! Response (n)
        real(dp), intent(in) :: f(:)       !! Predicted response (n)
        real(dp), intent(in) :: w(:)       !! Precision weights (n)
        real(dp), intent(in) :: j(:,:)     !! Jacobian (n,p)
        real(dp), intent(out) :: info(:,:) !! Gauss-Newton information (p,p)
        real(dp), intent(out) :: grad(:)   !! J' W (y-f), length p
        integer :: a,b
        grad=matmul(transpose(j),w*(y-f))
        do b=1,size(j,2)
            do a=1,b
                info(a,b)=sum(j(:,a)*w*j(:,b))
                info(b,a)=info(a,b)
            end do
        end do
    end subroutine normal_equations

    subroutine spd_solve(a,b,x,status)
        real(dp), intent(in) :: a(:,:)      !! SPD matrix (p,p)
        real(dp), intent(in) :: b(:)        !! Right side (p)
        real(dp), intent(out) :: x(:)       !! Solution (p)
        integer, intent(out) :: status     !! 0 means successful Cholesky solve
        real(dp) :: l(size(b),size(b)),u(size(b))
        integer :: i,n
        n=size(b)
        call cholesky_lower(a,l,status)
        if (status/=linalg_status_success) return
        call solve_lower(l,b,u,status)
        if (status/=linalg_status_success) return
        do i=n,1,-1
            x(i)=(u(i)-dot_product(l(i+1:n,i),x(i+1:n)))/l(i,i)
        end do
    end subroutine spd_solve

    subroutine spd_inverse(a,inv,status)
        real(dp), intent(in) :: a(:,:)             !! SPD information (p,p)
        real(dp), allocatable, intent(out) :: inv(:,:) !! Inverse information (p,p)
        integer, intent(out) :: status             !! 0 success
        real(dp) :: rhs(size(a,1)),sol(size(a,1))
        integer :: k,p
        p=size(a,1)
        allocate(inv(p,p))
        do k=1,p
            rhs=0.0_dp;rhs(k)=1.0_dp
            call spd_solve(a,rhs,sol,status)
            if (status/=0) return
            inv(:,k)=sol
        end do
        inv=0.5_dp*(inv+transpose(inv))
    end subroutine spd_inverse

    function nonlinear_ls_predict(fit,x,model) result(prediction)
        !! Predict on new design matrix with the model callback used in fitting.
        class(nonlinear_ls_results), intent(in) :: fit !! Previously fitted nonlinear model
        real(dp), intent(in) :: x(:,:)               !! New covariates (m,k)
        procedure(nonlinear_ls_predictor) :: model  !! Same callback used for fitting
        real(dp), allocatable :: prediction(:)      !! Predicted means (m)
        allocate(prediction(size(x,1)))
        prediction=ieee_value(0.0_dp,ieee_quiet_nan)
        if (fit%status/=0.or.size(x,2)/=fit%nexog) return
        if (.not.all(ieee_is_finite(x))) return
        call model(x,fit%params,prediction)
    end function nonlinear_ls_predict
end module statsmodels_nonlinear_ls
