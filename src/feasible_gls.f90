! SPDX-License-Identifier: MIT
! Independently implemented feasible heteroskedastic generalized least squares.
! Algorithm based on statsmodels.regression.feasible_gls.GLSHet (BSD-3-Clause).
! Reuses this project's own rank-aware OLS / WLS implementations.
module statsmodels_feasible_gls
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, ols, wls, add_constant
    implicit none
    private
    public :: feasible_gls_fit, gls_het_fit, feasible_gls_results

    type :: feasible_gls_results
        !! The mean_model is the final weighted least-squares regression.
        type(regression_results) :: mean_model             !! Final feasible WLS fit
        type(regression_results) :: variance_model         !! Last auxiliary OLS variance fit (unfitted if max_iter=1)
        real(dp), allocatable :: weights(:)                !! Final positive precision weights (n)
        real(dp), allocatable :: fitted_variance(:)        !! Auxiliary model's fitted variance (n)
        real(dp), allocatable :: mean_param_history(:,:)  !! Regression coefficients after each pass (p,max_iter)
        real(dp), allocatable :: variance_param_history(:,:) !! Auxiliary coefficients after each update (q,max_iter-1)
        integer :: iterations = 0                          !! Number of WLS fits performed
        integer :: nobs = 0                                !! Observations
        integer :: status = 1                              !! 0 success, 1 invalid input, 2 failed regression, 3 invalid variance
        logical :: updated_variance = .false.              !! True if auxiliary variance model estimated
        character(len=16) :: variance_link = 'identity'    !! identity or log
        character(len=160) :: message = 'Not fitted'       !! Diagnostic
    contains
        procedure :: predict => feasible_gls_predict
        procedure :: predict_variance => feasible_gls_predict_variance
    end type feasible_gls_results

    interface gls_het_fit
        module procedure feasible_gls_fit
    end interface gls_het_fit

contains

    function feasible_gls_fit(y, x, z, max_iter, variance_link, weights, add_intercept, &
                              add_variance_intercept) result(fit)
        !! Feasible GLS by iterating WLS on y~X and OLS on link(resid**2)~Z.
        !! For max_iter=1 this is ordinary WLS; max_iter=2 is two-step FGLS.
        !! This matches the GLSHet.iterative_fit algorithm, including its
        !! relative-weight normalization and clipping to 1e-14.
        real(dp), intent(in) :: y(:)                         !! Response (n)
        real(dp), intent(in) :: x(:,:)                       !! Mean regression design (n,k)
        real(dp), intent(in) :: z(:,:)                       !! Heteroskedasticity design (n,q)
        integer, intent(in), optional :: max_iter            !! WLS passes, default 3; >=1
        character(len=*), intent(in), optional :: variance_link !! 'identity' (default) or 'log'
        real(dp), intent(in), optional :: weights(:)         !! Initial positive precision weights (n), default ones
        logical, intent(in), optional :: add_intercept       !! Auto-add mean constant, default false
        logical, intent(in), optional :: add_variance_intercept !! Auto-add variance constant, default false
        type(feasible_gls_results) :: fit                   !! Mean, variance model and iteration history
        real(dp), allocatable :: w(:), variance(:), vresponse(:)
        real(dp), allocatable :: history(:,:), vhistory(:,:)
        integer :: n, k, q, it, itmax
        logical :: mean_const, var_const
        character(len=16) :: link

        n = size(y)
        fit%nobs = n
        fit%message = 'Need n>k,q with X(n,k), Z(n,q), and finite observations'
        if (n<3 .or. size(x,1)/=n .or. size(z,1)/=n) return
        if (size(x,2)<1 .or. size(z,2)<1) return
        if (.not.all(ieee_is_finite(y))) return
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(z))) return
        mean_const = .false.
        var_const = .false.
        if (present(add_intercept)) mean_const = add_intercept
        if (present(add_variance_intercept)) var_const = add_variance_intercept
        k = size(x,2)
        q = size(z,2)
        if (mean_const) k = size(add_constant(x),2)
        if (var_const) q = size(add_constant(z),2)
        if (n<=max(k,q)) return
        itmax = 3
        if (present(max_iter)) itmax = max_iter
        fit%message = 'max_iter must be >= 1'
        if (itmax<1) return
        link = 'identity'
        if (present(variance_link)) link = trim(adjustl(variance_link))
        fit%variance_link = link
        fit%message = 'variance_link must be identity or log'
        if (link/='identity' .and. link/='log') return
        if (present(weights)) then
            fit%message = 'Initial weights must have n finite positive values'
            if (size(weights)/=n) return
            if (.not.all(ieee_is_finite(weights))) return
            if (any(weights<=0.0_dp)) return
            w = weights
        else
            w = spread(1.0_dp,1,n)
        end if
        allocate(history(k,itmax),vhistory(q,itmax-1))
        do it=1,itmax
            fit%mean_model = wls(y,x,w,add_intercept=mean_const)
            if (fit%mean_model%status/=0) then
                fit%status=2
                fit%message='Mean-model weighted least squares failed'
                return
            end if
            if (fit%mean_model%rank/=size(fit%mean_model%params)) then
                fit%status=2
                fit%message='Mean-model weighted least squares failed or is singular'
                return
            end if
            history(:,it)=fit%mean_model%params
            fit%iterations=it
            if (it==itmax) exit
            vresponse=fit%mean_model%resid**2
            if (link=='log') then
                fit%message='Log-variance model requires strictly positive squared residuals'
                if (any(vresponse<=0.0_dp)) then
                    fit%status=3
                    return
                end if
                vresponse=log(vresponse)
            end if
            fit%variance_model=ols(vresponse,z,add_intercept=var_const)
            if (fit%variance_model%status/=0) then
                fit%status=2
                fit%message='Auxiliary variance regression failed'
                return
            end if
            if (fit%variance_model%rank/=size(fit%variance_model%params)) then
                fit%status=2
                fit%message='Auxiliary variance regression failed or is singular'
                return
            end if
            vhistory(:,it)=fit%variance_model%params
            variance=fit%variance_model%fittedvalues
            if (link=='log') variance=exp(variance)
            fit%message='Variance regression predicted nonpositive or nonfinite variances'
            if (.not.all(ieee_is_finite(variance))) then
                fit%status=3
                return
            end if
            if (any(variance<=0.0_dp)) then
                fit%status=3
                return
            end if
            w=1.0_dp/variance
            if (.not.all(ieee_is_finite(w))) then
                fit%status=3
                fit%message='Predicted precision weights overflowed'
                return
            end if
            w=w/maxval(w)
            where (w<1.0e-14_dp) w=1.0e-14_dp
            fit%updated_variance=.true.
        end do
        fit%weights=w
        if (fit%updated_variance) then
            fit%fitted_variance=variance
        else
            fit%fitted_variance=1.0_dp/w
        end if
        fit%mean_param_history=history
        fit%variance_param_history=vhistory
        fit%status=0
        fit%message='OK'
    end function feasible_gls_fit

    function feasible_gls_predict(self, x_new) result(pred)
        !! Predict conditional mean using the fitted WLS equation.
        class(feasible_gls_results), intent(in) :: self !! Successful feasible GLS fit
        real(dp), intent(in) :: x_new(:,:)             !! New mean-regressor rows
        real(dp), allocatable :: pred(:)                !! Conditional mean
        if (self%status/=0) error stop 'feasible_gls_predict: fit unsuccessful'
        pred=self%mean_model%predict(x_new)
    end function feasible_gls_predict

    function feasible_gls_predict_variance(self,z_new) result(variance)
        !! Predict conditional variance using final auxiliary regression.
        class(feasible_gls_results), intent(in) :: self !! Successful fitted model, max_iter>=2
        real(dp), intent(in) :: z_new(:,:)             !! New variance-model regressor rows
        real(dp), allocatable :: variance(:)           !! Predicted variances
        if (self%status/=0 .or. .not.self%updated_variance) &
            error stop 'feasible_gls_predict_variance: variance model not fitted'
        variance=self%variance_model%predict(z_new)
        if (self%variance_link=='log') variance=exp(variance)
    end function feasible_gls_predict_variance
end module statsmodels_feasible_gls
