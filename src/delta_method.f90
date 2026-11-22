! SPDX-License-Identifier: MIT
! Delta-method inference for nonlinear functions of estimated parameters.
! Corresponds to statsmodels.stats._delta_method.NonlinearDeltaCov (0.14.6).
module statsmodels_delta_method
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_normal, only : normal_ppf
    use scifort_student_t, only : t_ppf
    use scifort_incomplete_gamma, only : gammaincc
    implicit none
    private
    integer, parameter :: dp = real64

    public :: delta_method, nonlinear_delta_method, nonlinear_delta_results
    public :: delta_transform, delta_jacobian

    abstract interface
        function delta_transform(params) result(value)
            import dp
            real(dp), intent(in) :: params(:)             !! Input parameter vector (k)
            real(dp), allocatable :: value(:)              !! Transformed estimates (m)
        end function delta_transform

        function delta_jacobian(params) result(jac)
            import dp
            real(dp), intent(in) :: params(:)             !! Input parameter vector (k)
            real(dp), allocatable :: jac(:,:)              !! Jacobian (m,k)
        end function delta_jacobian
    end interface

    type :: nonlinear_delta_results
        real(dp), allocatable :: predicted(:)              !! f(params), (m)
        real(dp), allocatable :: gradient(:,:)              !! Jacobian of f, (m,k)
        real(dp), allocatable :: covariance(:,:)            !! J cov_params J^T, (m,m)
        real(dp), allocatable :: variance(:)                !! Diagonal of covariance, (m)
        real(dp), allocatable :: std_error(:)               !! Standard errors, (m)
        real(dp), allocatable :: conf_int(:,:)              !! Confidence intervals, (m,2)
        real(dp) :: wald_statistic = 0.0_dp                 !! Joint Wald statistic when null provided
        real(dp) :: wald_pvalue = 1.0_dp                    !! Chi-square survival probability
        integer :: wald_df = 0                             !! Number of tested restrictions
        integer :: status = 1                              !! Zero means success
        character(len=160) :: message = 'Not evaluated'    !! Diagnostic if status is nonzero
    end type nonlinear_delta_results

    interface delta_method
        module procedure nonlinear_delta_method
    end interface

contains

    function nonlinear_delta_method(params, cov_params, transform, jacobian, alpha, &
                                    use_t, df, null_value, var_extra, step) result(out)
        !! Delta-method covariance, intervals and optional joint Wald inference.
        !! Returns a status rather than aborting on invalid parameter/covariance shapes.
        real(dp), intent(in) :: params(:)                   !! Estimated parameters (k)
        real(dp), intent(in) :: cov_params(:,:)              !! Their covariance (k,k)
        procedure(delta_transform) :: transform             !! f: R**k -> R**m
        procedure(delta_jacobian), optional :: jacobian     !! Analytic Jacobian, if available
        real(dp), optional, intent(in) :: alpha             !! Two-sided significance level (default 0.05)
        logical, optional, intent(in) :: use_t              !! Use Student t confidence intervals
        real(dp), optional, intent(in) :: df                !! Student t df if use_t is true
        real(dp), optional, intent(in) :: null_value(:)     !! Joint Wald null f(params)=null_value
        real(dp), optional, intent(in) :: var_extra(:)      !! Additional variance for intervals only
        real(dp), optional, intent(in) :: step              !! Numerical Jacobian relative step (default 1e-4)
        type(nonlinear_delta_results) :: out
        real(dp), allocatable :: work(:,:), null_difference(:), score(:)
        real(dp) :: significance, critical, variance_for_ci, factor
        integer :: k, m, i
        logical :: student_t, success

        k = size(params)
        if (k < 1 .or. size(cov_params,1)/=k .or. size(cov_params,2)/=k) then
            out%message = 'params must be nonempty; cov_params must be (k,k)'
            return
        end if
        if (.not.all(ieee_is_finite(params)) .or. .not.all(ieee_is_finite(cov_params))) then
            out%message = 'Input parameters and covariance must be finite'
            return
        end if
        if (maxval(abs(cov_params-transpose(cov_params))) > &
                1.0e-10_dp*max(1.0_dp,maxval(abs(cov_params)))) then
            out%message = 'Parameter covariance must be symmetric'
            return
        end if
        significance = 0.05_dp
        if (present(alpha)) significance = alpha
        if (.not.ieee_is_finite(significance) .or. significance<=0.0_dp .or. significance>=1.0_dp) then
            out%message = 'alpha must satisfy 0 < alpha < 1'
            return
        end if
        student_t = .false.
        if (present(use_t)) student_t = use_t
        if (student_t) then
            if (.not.present(df)) then
                out%message = 'Student t confidence intervals require df'
                return
            end if
            if (.not.ieee_is_finite(df) .or. df<=0.0_dp) then
                out%message = 'Student t degrees of freedom must be positive and finite'
                return
            end if
        end if
        factor=1.0e-4_dp
        if (present(step)) factor=step
        if (.not.ieee_is_finite(factor) .or. factor<=0.0_dp .or. factor>=0.01_dp) then
            out%message = 'Numerical step must be finite and in (0,0.01)'
            return
        end if

        out%predicted = transform(params)
        m = size(out%predicted)
        if (m<1) then
            out%message = 'Transformation must return at least one value'
            return
        end if
        if (.not.all(ieee_is_finite(out%predicted))) then
            out%message = 'Transformed estimates must be finite'
            return
        end if
        if (present(jacobian)) then
            out%gradient = jacobian(params)
            if (size(out%gradient,1)/=m .or. size(out%gradient,2)/=k) then
                out%message = 'Analytic Jacobian must have shape (m,k)'
                return
            end if
            if (.not.all(ieee_is_finite(out%gradient))) then
                out%message = 'Analytic Jacobian must be finite'
                return
            end if
        else
            call finite_jacobian(params,transform,m,factor,out%gradient,success)
            if (.not.success) then
                out%message = 'Numerical Jacobian returned nonfinite or inconsistent output'
                return
            end if
        end if

        work=matmul(out%gradient,cov_params)
        out%covariance=matmul(work,transpose(out%gradient))
        out%covariance=0.5_dp*(out%covariance+transpose(out%covariance))
        if (.not.all(ieee_is_finite(out%covariance))) then
            out%message = 'Transformed covariance is not finite'
            return
        end if
        allocate(out%variance(m),out%std_error(m),out%conf_int(m,2))
        do i=1,m
            if (out%covariance(i,i) < 0.0_dp) then
                out%message = 'Delta covariance has negative diagonal variance'
                return
            end if
            out%variance(i)=out%covariance(i,i)
            out%std_error(i)=sqrt(out%variance(i))
        end do
        if (present(var_extra)) then
            if (size(var_extra)/=m) then
                out%message = 'var_extra must have one value per transformed estimate'
                return
            end if
            if (.not.all(ieee_is_finite(var_extra)) .or. any(var_extra < 0.0_dp)) then
                out%message = 'var_extra must be finite and nonnegative'
                return
            end if
        end if
        critical=normal_ppf(1.0_dp-significance/2.0_dp)
        if (student_t) critical=t_ppf(1.0_dp-significance/2.0_dp,df)
        if (.not.ieee_is_finite(critical) .or. critical<=0.0_dp) then
            out%message = 'Could not compute confidence interval critical value'
            return
        end if
        do i=1,m
            variance_for_ci=out%variance(i)
            if (present(var_extra)) variance_for_ci=variance_for_ci+var_extra(i)
            if (.not.ieee_is_finite(variance_for_ci)) then
                out%message = 'Confidence interval variance overflow'
                return
            end if
            out%conf_int(i,1)=out%predicted(i)-critical*sqrt(variance_for_ci)
            out%conf_int(i,2)=out%predicted(i)+critical*sqrt(variance_for_ci)
        end do
        if (present(null_value)) then
            if (size(null_value)/=m) then
                out%message = 'null_value must have m transformed values'
                return
            end if
            if (.not.all(ieee_is_finite(null_value))) then
                out%message = 'null_value must be finite'
                return
            end if
            null_difference=out%predicted-null_value
            call positive_definite_solve(out%covariance,null_difference,score,success)
            if (.not.success) then
                out%message = 'Joint Wald test needs positive-definite transformed covariance'
                return
            end if
            out%wald_statistic=max(0.0_dp,dot_product(null_difference,score))
            out%wald_df=m
            out%wald_pvalue=gammaincc(0.5_dp*real(m,dp),0.5_dp*out%wald_statistic)
        end if
        out%message='OK'
        out%status=0
    end function nonlinear_delta_method

    subroutine finite_jacobian(params,transform,m,relative_step,jac,success)
        !! Fourth-order central differences with independent column perturbations.
        real(dp), intent(in) :: params(:)             !! Base parameter vector (k)
        procedure(delta_transform) :: transform       !! Target nonlinear function
        integer, intent(in) :: m                      !! Expected number of transformed values
        real(dp), intent(in) :: relative_step         !! Step factor times max(1,abs(param))
        real(dp), allocatable, intent(out) :: jac(:,:) !! Numerical derivative (m,k)
        logical, intent(out) :: success               !! True only when all calls were finite
        real(dp), allocatable :: plus(:),minus(:), plus2(:), minus2(:), x(:)
        real(dp) :: h
        integer :: i,k

        k=size(params)
        allocate(jac(m,k))
        success=.false.
        x=params
        do i=1,k
            h=relative_step*max(1.0_dp,abs(params(i)))
            x(i)=params(i)+h
            plus=transform(x)
            x(i)=params(i)-h
            minus=transform(x)
            x(i)=params(i)+2.0_dp*h
            plus2=transform(x)
            x(i)=params(i)-2.0_dp*h
            minus2=transform(x)
            x(i)=params(i)
            if (size(plus)/=m .or. size(minus)/=m .or. size(plus2)/=m .or. size(minus2)/=m) return
            if (.not.all(ieee_is_finite(plus)) .or. .not.all(ieee_is_finite(minus)) .or. &
                .not.all(ieee_is_finite(plus2)) .or. .not.all(ieee_is_finite(minus2))) return
            jac(:,i)=(minus2-8.0_dp*minus+8.0_dp*plus-plus2)/(12.0_dp*h)
        end do
        success=all(ieee_is_finite(jac))
    end subroutine finite_jacobian

    subroutine positive_definite_solve(a,b,x,success)
        !! Small symmetric positive-definite system via Cholesky, no LAPACK required.
        real(dp), intent(in) :: a(:,:)                !! Symmetric positive-definite matrix (m,m)
        real(dp), intent(in) :: b(:)                  !! Right-hand side (m)
        real(dp), allocatable, intent(out) :: x(:)    !! Solution of a*x=b
        logical, intent(out) :: success               !! False for singular/indefinite a
        real(dp), allocatable :: l(:,:), y(:)
        real(dp) :: v, scale
        integer :: n,i,j

        n=size(b)
        success=.false.
        allocate(l(n,n),y(n),x(n))
        l=0.0_dp
        scale=maxval(abs(a))
        if (scale<=0.0_dp) return
        do i=1,n
            do j=1,i-1
                v=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                l(i,j)=v/l(j,j)
            end do
            v=a(i,i)-dot_product(l(i,1:i-1),l(i,1:i-1))
            if (.not.ieee_is_finite(v) .or. v<=64.0_dp*epsilon(v)*scale) return
            l(i,i)=sqrt(v)
        end do
        do i=1,n
            y(i)=(b(i)-dot_product(l(i,1:i-1),y(1:i-1)))/l(i,i)
        end do
        do i=n,1,-1
            x(i)=(y(i)-dot_product(l(i+1:n,i),x(i+1:n)))/l(i,i)
        end do
        success=all(ieee_is_finite(x))
    end subroutine positive_definite_solve

end module statsmodels_delta_method
