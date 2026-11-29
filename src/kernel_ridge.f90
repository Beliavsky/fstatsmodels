! SPDX-License-Identifier: MIT
! Kernel ridge regression, independently implemented from the normal equations.
! Statsmodels GaussProcess uses exp(-||x-z||^2/(2*scale)).
module statsmodels_kernel_ridge
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    public :: kernel_ridge_fit, kernel_ridge_select, kernel_ridge_results, kernel_ridge_selection
    public :: kernel_ridge_callback

    abstract interface
        function kernel_ridge_callback(a,b,scale) result(value)
            import dp
            real(dp), intent(in) :: a(:)
            real(dp), intent(in) :: b(:)
            real(dp), intent(in) :: scale
            real(dp) :: value
        end function kernel_ridge_callback
    end interface

    type :: kernel_ridge_results
        real(dp), allocatable :: x(:,:), alpha(:), fittedvalues(:), resid(:)
        real(dp), allocatable :: leverage(:), loo_resid(:), loo_fitted(:)
        real(dp) :: scale=0.5_dp, ridge=1.0e-10_dp, coef0=1.0_dp
        real(dp) :: intercept=0.0_dp, df_model=0.0_dp
        real(dp) :: train_mse=0.0_dp, loo_mse=0.0_dp, gcv=0.0_dp
        integer :: degree=2, nobs=0, nvars=0, status=1
        logical :: fit_intercept=.false.
        character(len=16) :: kernel='rbf'
        character(len=180) :: message='Not fitted'
    contains
        procedure :: predict => ridge_predict
    end type kernel_ridge_results

    type :: kernel_ridge_selection
        type(kernel_ridge_results) :: fit
        real(dp), allocatable :: scales(:), penalties(:), scores(:,:)
        integer, allocatable :: candidate_status(:,:)
        integer :: best_scale_index=0, best_penalty_index=0, status=1
        character(len=8) :: criterion='loo'
        character(len=180) :: message='Not selected'
    end type kernel_ridge_selection

contains
    function kernel_ridge_fit(y,x,scale,ridge,kernel,degree,coef0,fit_intercept,custom_kernel) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: scale
        real(dp), intent(in), optional :: ridge
        character(len=*), intent(in), optional :: kernel
        integer, intent(in), optional :: degree
        real(dp), intent(in), optional :: coef0
        logical, intent(in), optional :: fit_intercept
        procedure(kernel_ridge_callback), optional :: custom_kernel
        type(kernel_ridge_results) :: res
        real(dp), allocatable :: gram(:,:)

        call set_options(res,y,x,kernel,degree,coef0,fit_intercept,custom_kernel)
        if (res%status/=0) return
        if (present(scale)) res%scale=scale
        if (present(ridge)) res%ridge=ridge
        call validate_parameters(res)
        if (res%status/=0) return
        call make_gram(x,res,gram,custom_kernel)
        if (res%status/=0) return
        call fit_gram(y,gram,res)
        if (res%status==0) res%x=x
    end function kernel_ridge_fit

    subroutine set_options(res,y,x,kernel,degree,coef0,fit_intercept,custom_kernel)
        type(kernel_ridge_results), intent(out) :: res
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        character(len=*), intent(in), optional :: kernel
        integer, intent(in), optional :: degree
        real(dp), intent(in), optional :: coef0
        logical, intent(in), optional :: fit_intercept
        procedure(kernel_ridge_callback), optional :: custom_kernel

        res%nobs=size(y)
        res%nvars=size(x,2)
        if (size(x,1)/=res%nobs .or. res%nobs<2 .or. res%nvars<1) then
            res%message='Require x(n,p), y(n), n>=2 and p>=1'
            return
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) then
            res%message='Nonfinite x or y'
            return
        end if
        if (present(kernel)) then
            select case(trim(kernel))
            case('rbf','gaussian')
                res%kernel='rbf'
            case('linear','polynomial','laplacian','matern32','matern52','custom')
                res%kernel=trim(kernel)
            case default
                res%message='Unknown kernel'
                return
            end select
        else if (present(custom_kernel)) then
            res%kernel='custom'
        end if
        if ((res%kernel=='custom') .neqv. present(custom_kernel)) then
            res%message='A custom kernel callback must be supplied only for the custom kernel'
            return
        end if
        if (present(degree)) res%degree=degree
        if (present(coef0)) res%coef0=coef0
        if (present(fit_intercept)) res%fit_intercept=fit_intercept
        if (res%degree<1 .or. .not.ieee_is_finite(res%coef0)) then
            res%message='Require positive polynomial degree and finite coef0'
            return
        end if
        if (res%coef0<0.0_dp) then
            res%message='Require nonnegative coef0'
            return
        end if
        res%status=0
        res%message='OK'
    end subroutine set_options

    subroutine validate_parameters(res)
        type(kernel_ridge_results), intent(inout) :: res
        res%status=1
        if (.not.ieee_is_finite(res%scale) .or. .not.ieee_is_finite(res%ridge)) then
            res%message='Nonfinite scale or ridge'
            return
        end if
        if (res%scale<=0.0_dp .or. res%ridge<0.0_dp) then
            res%message='Require scale>0 and ridge>=0'
            return
        end if
        res%status=0
        res%message='OK'
    end subroutine validate_parameters

    function kernel_value(a,b,res,custom_kernel) result(value)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        type(kernel_ridge_results), intent(in) :: res
        procedure(kernel_ridge_callback), optional :: custom_kernel
        real(dp) :: value, r
        select case(res%kernel)
        case('rbf')
            r=norm2((a-b)/sqrt(res%scale))
            value=0.0_dp
            if (r<40.0_dp) value=exp(-0.5_dp*r*r)
        case('linear')
            value=dot_product(a/sqrt(res%scale),b/sqrt(res%scale))
        case('polynomial')
            value=(res%coef0+dot_product(a/sqrt(res%scale),b/sqrt(res%scale)))**res%degree
        case('laplacian')
            r=sum(abs((a-b)/res%scale))
            value=exp(-r)
        case('matern32')
            r=sqrt(3.0_dp)*norm2((a-b)/res%scale)
            value=0.0_dp
            if (r<740.0_dp) value=(1.0_dp+r)*exp(-r)
        case('matern52')
            r=sqrt(5.0_dp)*norm2((a-b)/res%scale)
            value=0.0_dp
            if (r<740.0_dp) value=(1.0_dp+r+r*r/3.0_dp)*exp(-r)
        case('custom')
            value=custom_kernel(a,b,res%scale)
        case default
            value=ieee_value(0.0_dp,ieee_quiet_nan)
        end select
    end function kernel_value

    subroutine make_gram(x,res,gram,custom_kernel)
        real(dp), intent(in) :: x(:,:)
        type(kernel_ridge_results), intent(inout) :: res
        real(dp), allocatable, intent(out) :: gram(:,:)
        procedure(kernel_ridge_callback), optional :: custom_kernel
        integer :: n,i,j
        real(dp) :: v,w,mag
        n=size(x,1)
        allocate(gram(n,n))
        res%status=2
        res%message='Nonfinite kernel evaluation'
        do j=1,n
            do i=j,n
                v=kernel_value(x(i,:),x(j,:),res,custom_kernel)
                if (.not.ieee_is_finite(v)) return
                if (res%kernel=='custom' .and. i/=j) then
                    w=kernel_value(x(j,:),x(i,:),res,custom_kernel)
                    if (.not.ieee_is_finite(w)) return
                    mag=max(abs(v),abs(w),tiny(1.0_dp))
                    if (abs(v/mag-w/mag)>1.0e-12_dp) then
                        res%message='Custom kernel is not symmetric'
                        return
                    end if
                    v=0.5_dp*v+0.5_dp*w
                end if
                gram(i,j)=v
                gram(j,i)=v
            end do
            if (gram(j,j)<0.0_dp) then
                res%message='Negative kernel diagonal'
                return
            end if
        end do
        res%status=0
        res%message='OK'
    end subroutine make_gram

    subroutine fit_gram(y,gram,res)
        ! A=K+ridge*I, L*L^T=A. Work on A/mag to avoid scaling problems.
        ! With intercept, project L^{-1} y and L^{-1} e_i orthogonally to L^{-1} 1.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: gram(:,:)
        type(kernel_ridge_results), intent(inout) :: res
        real(dp), allocatable :: l(:,:), u(:), v(:), col(:), pdiag(:), beta(:)
        real(dp) :: mag, pivot, vnorm, ridge_scaled, dmean, q
        integer :: n,i,j
        n=size(y)
        res%status=2
        res%message='Kernel plus ridge is singular or not positive definite'
        mag=max(maxval(abs(gram)),res%ridge)
        if (mag<=0.0_dp) return
        ridge_scaled=res%ridge/mag
        allocate(l(n,n),u(n),v(n),col(n),pdiag(n),beta(n))
        l=gram/mag
        do j=1,n
            pivot=l(j,j)+ridge_scaled-dot_product(l(j,1:j-1),l(j,1:j-1))
            if (.not.ieee_is_finite(pivot)) return
            ! Reject numerical singularity rather than silently adding jitter.
            if (pivot<=epsilon(1.0_dp)*max(abs(l(j,j))+ridge_scaled,tiny(1.0_dp))) return
            l(j,j)=sqrt(pivot)
            do i=j+1,n
                l(i,j)=(l(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1)))/l(j,j)
            end do
        end do
        u=y
        call solve_lower(l,u)
        res%intercept=0.0_dp
        v=0.0_dp
        if (res%fit_intercept) then
            v=1.0_dp
            call solve_lower(l,v)
            vnorm=norm2(v)
            if (.not.ieee_is_finite(vnorm) .or. vnorm<=0.0_dp) return
            v=v/vnorm
            res%intercept=dot_product(u,v)/vnorm
            u=u-dot_product(u,v)*v
        end if
        beta=u
        call solve_upper(l,beta)
        res%alpha=beta/mag
        ! diag of inverse, or projected inverse with an unpenalized intercept.
        ! Sum squared triangular-solve entries, avoiding a dense inverse and
        ! subtraction of two nearly equal inverse diagonals.
        do i=1,n
            col=0.0_dp
            col(i)=1.0_dp
            do j=i,n
                col(j)=(col(j)-dot_product(l(j,i:j-1),col(i:j-1)))/l(j,j)
            end do
            if (res%fit_intercept) col=col-dot_product(col,v)*v
            q=norm2(col)
            pdiag(i)=q*q
        end do
        res%message='Nonfinite or undefined kernel ridge diagnostics'
        if (.not.all(ieee_is_finite(pdiag)) .or. any(pdiag<=0.0_dp)) return
        res%resid=ridge_scaled*beta
        res%fittedvalues=y-res%resid
        res%leverage=1.0_dp-ridge_scaled*pdiag
        res%loo_resid=beta/pdiag
        res%loo_fitted=y-res%loo_resid
        res%df_model=sum(res%leverage)
        dmean=sum(pdiag/real(n,dp))
        res%train_mse=(norm2(res%resid)/sqrt(real(n,dp)))**2
        res%loo_mse=(norm2(res%loo_resid)/sqrt(real(n,dp)))**2
        res%gcv=(norm2(beta/dmean)/sqrt(real(n,dp)))**2
        if (.not.all(ieee_is_finite(res%alpha)) .or. .not.all(ieee_is_finite(res%loo_fitted)) .or. &
            .not.all(ieee_is_finite(res%fittedvalues)) .or. .not.all(ieee_is_finite(res%leverage))) return
        if (.not.all(ieee_is_finite([res%intercept,res%df_model,res%train_mse,res%loo_mse,res%gcv]))) return
        res%status=0
        res%message='OK'
    end subroutine fit_gram

    subroutine solve_lower(l,b)
        real(dp), intent(in) :: l(:,:)
        real(dp), intent(inout) :: b(:)
        integer :: i
        do i=1,size(b)
            b(i)=(b(i)-dot_product(l(i,1:i-1),b(1:i-1)))/l(i,i)
        end do
    end subroutine solve_lower

    subroutine solve_upper(l,b)
        real(dp), intent(in) :: l(:,:)
        real(dp), intent(inout) :: b(:)
        integer :: i,n
        n=size(b)
        do i=n,1,-1
            b(i)=(b(i)-dot_product(l(i+1:n,i),b(i+1:n)))/l(i,i)
        end do
    end subroutine solve_upper

    subroutine ridge_predict(self,xnew,prediction,status,custom_kernel)
        class(kernel_ridge_results), intent(in) :: self
        real(dp), intent(in) :: xnew(:,:)
        real(dp), allocatable, intent(out) :: prediction(:)
        integer, intent(out) :: status
        procedure(kernel_ridge_callback), optional :: custom_kernel
        integer :: i,j
        real(dp), allocatable :: k(:)
        status=1
        allocate(prediction(0))
        if (self%status/=0 .or. .not.allocated(self%x) .or. .not.allocated(self%alpha)) return
        if (size(xnew,2)/=self%nvars .or. .not.all(ieee_is_finite(xnew))) return
        if ((self%kernel=='custom') .neqv. present(custom_kernel)) return
        deallocate(prediction)
        allocate(prediction(size(xnew,1)),k(self%nobs))
        prediction=ieee_value(0.0_dp,ieee_quiet_nan)
        status=2
        do i=1,size(xnew,1)
            do j=1,self%nobs
                k(j)=kernel_value(xnew(i,:),self%x(j,:),self,custom_kernel)
            end do
            if (.not.all(ieee_is_finite(k))) return
            prediction(i)=self%intercept+dot_product(k,self%alpha)
            if (.not.ieee_is_finite(prediction(i))) return
        end do
        status=0
    end subroutine ridge_predict

    function kernel_ridge_select(y,x,scales,penalties,kernel,degree,coef0,fit_intercept, &
                                 custom_kernel,criterion) result(sel)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: scales(:)
        real(dp), intent(in), optional :: penalties(:)
        character(len=*), intent(in), optional :: kernel
        integer, intent(in), optional :: degree
        real(dp), intent(in), optional :: coef0
        logical, intent(in), optional :: fit_intercept
        procedure(kernel_ridge_callback), optional :: custom_kernel
        character(len=*), intent(in), optional :: criterion
        type(kernel_ridge_selection) :: sel
        type(kernel_ridge_results) :: options, trial
        real(dp), allocatable :: gram(:,:), center(:)
        real(dp) :: base, score, best, rms
        integer :: i,j,k,n
        call set_options(options,y,x,kernel,degree,coef0,fit_intercept,custom_kernel)
        if (options%status/=0) then
            sel%message=options%message
            return
        end if
        if (present(criterion)) then
            select case(trim(criterion))
            case('loo','gcv')
                sel%criterion=trim(criterion)
            case default
                sel%message='criterion must be loo or gcv'
                return
            end select
        end if
        n=size(y)
        if (present(scales)) then
            sel%scales=scales
        else
            ! Data-dependent typical pairwise distance for radial kernels.
            ! Linear/polynomial scales instead use mean squared row norm.
            center=sum(x/real(n,dp),dim=1)
            select case(options%kernel)
            case('linear','polynomial')
                rms=norm2(reshape(x,[size(x)]))/sqrt(real(n,dp))
                base=rms*rms
            case('laplacian')
                base=sum(abs(x-spread(center,1,n))/real(n,dp))
            case('custom')
                base=1.0_dp
            case default
                rms=sqrt(2.0_dp)*norm2(reshape(x-spread(center,1,n),[size(x)]))/sqrt(real(n-1,dp))
                base=rms
                if (options%kernel=='rbf') base=rms*rms
            end select
            if (base<=0.0_dp .or. .not.ieee_is_finite(base)) base=1.0_dp
            sel%scales=base*[0.03125_dp,0.125_dp,0.5_dp,1.0_dp,2.0_dp,8.0_dp,32.0_dp]
        end if
        if (present(penalties)) then
            sel%penalties=penalties
        else
            sel%penalties=[(10.0_dp**k,k=-6,2)]
        end if
        if (size(sel%scales)==0 .or. size(sel%penalties)==0) then
            sel%message='Empty scale or penalty grid'
            return
        end if
        if (.not.all(ieee_is_finite(sel%scales)) .or. .not.all(ieee_is_finite(sel%penalties))) then
            sel%message='Nonfinite grid value'
            return
        end if
        if (any(sel%scales<=0.0_dp) .or. any(sel%penalties<0.0_dp)) then
            sel%message='Require positive scales and nonnegative penalties'
            return
        end if
        allocate(sel%scores(size(sel%scales),size(sel%penalties)), &
                 sel%candidate_status(size(sel%scales),size(sel%penalties)))
        sel%scores=ieee_value(0.0_dp,ieee_quiet_nan)
        sel%candidate_status=2
        best=huge(1.0_dp)
        do i=1,size(sel%scales)
            options%scale=sel%scales(i)
            call make_gram(x,options,gram,custom_kernel)
            if (options%status/=0) cycle
            do j=1,size(sel%penalties)
                trial=options
                trial%ridge=sel%penalties(j)
                call fit_gram(y,gram,trial)
                sel%candidate_status(i,j)=trial%status
                if (trial%status/=0) cycle
                score=trial%loo_mse
                if (sel%criterion=='gcv') score=trial%gcv
                sel%scores(i,j)=score
                if (sel%best_scale_index==0 .or. score<best) then
                    best=score
                    sel%best_scale_index=i
                    sel%best_penalty_index=j
                    sel%fit=trial
                end if
            end do
        end do
        if (sel%best_scale_index==0) then
            sel%status=2
            sel%message='No numerically successful candidate'
            return
        end if
        sel%fit%x=x
        sel%status=0
        sel%message='OK'
    end function kernel_ridge_select
end module statsmodels_kernel_ridge
