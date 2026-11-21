! SPDX-License-Identifier: MIT
! Bayesian Gaussian multiple imputation (BayesGaussMI).
! Independently implemented from the algorithms in statsmodels 0.14.6.
module statsmodels_bayes_mi
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use statsmodels_mice, only : mice_ols, mice_ols_results, mice_pool, mice_pooled_results
    implicit none
    private
    integer, parameter :: dp = real64
    integer(int64), parameter :: modulus = 2147483647_int64
    real(dp), parameter :: two_pi = 6.283185307179586476925286766559_dp

    public :: bayes_gauss_mi, bayes_gauss_initialize, bayes_gauss_conditional_results
    public :: bayes_gauss_fit

    type :: bayes_gauss_conditional_results
        !! Conditional mean and covariance (or the posterior for the mean).
        integer, allocatable :: missing_columns(:)   !! 1-based column indices, for conditional values
        real(dp), allocatable :: mean(:)            !! conditional/posterior mean
        real(dp), allocatable :: cov(:,:)           !! conditional/posterior covariance
        integer :: status = 1
        character(len=160) :: message = 'Not computed'
    end type bayes_gauss_conditional_results

    type :: bayes_gauss_mi
        !! Stateful multivariate Gaussian imputation, n observations by p variables.
        real(dp), allocatable :: data(:,:)          !! imputed data; NaNs until first update_data
        logical, allocatable :: mask(:,:)           !! original missingness indicator
        real(dp), allocatable :: mean(:)            !! current population mean, size p
        real(dp), allocatable :: cov(:,:)           !! current population covariance, p by p
        real(dp), allocatable :: mean_prior(:,:)    !! zero-centered Gaussian prior covariance
        real(dp), allocatable :: cov_prior(:,:)     !! inverse-Wishart prior scale matrix
        real(dp) :: cov_prior_df = 1.0_dp          !! prior degrees-of-freedom contribution
        integer :: sweeps = 0                     !! full Gibbs draws performed
        integer :: status = 1
        character(len=160) :: message = 'Not initialized'
        integer(int64), private :: rng_state = 1_int64
    contains
        procedure :: update_data => bayes_update_data
        procedure :: update_mean => bayes_update_mean
        procedure :: update_cov => bayes_update_cov
        procedure :: update_all => bayes_update_all
        procedure :: conditional => bayes_conditional
        procedure :: mean_posterior => bayes_mean_posterior
        procedure :: completed => bayes_completed
    end type bayes_gauss_mi

contains
    function bayes_gauss_initialize(x, seed, mean_prior, cov_prior, cov_prior_df) result(imp)
        !! Initialize the chain; NaNs mark missing values, which are NOT filled until update_data.
        real(dp), intent(in) :: x(:,:)                 !! observations, shape (n,p)
        integer, intent(in), optional :: seed          !! positive or negative reproducible seed
        real(dp), intent(in), optional :: mean_prior(:,:) !! prior covariance, shape (p,p), SPD
        real(dp), intent(in), optional :: cov_prior(:,:)  !! covariance prior scale, shape (p,p), SPD
        real(dp), intent(in), optional :: cov_prior_df    !! positive prior degrees of freedom
        type(bayes_gauss_mi) :: imp
        integer :: n, p, j, nobs
        logical :: ok
        real(dp), allocatable :: l(:,:)
        n = size(x,1)
        p = size(x,2)
        imp%message = 'Expected >=2 rows and >=1 column'
        if (n < 2 .or. p < 1) return
        imp%message = 'Data contain an infinity (only NaNs may indicate missing values)'
        if (any((.not. ieee_is_nan(x)) .and. (.not. ieee_is_finite(x)))) return
        imp%cov_prior_df = 1.0_dp
        if (present(cov_prior_df)) imp%cov_prior_df = cov_prior_df
        imp%message = 'cov_prior_df must be finite and positive'
        if (.not. ieee_is_finite(imp%cov_prior_df)) return
        if (imp%cov_prior_df <= 0.0_dp) return
        imp%message = 'Inverse-Wishart degrees of freedom must be >= the number of variables'
        if (ceiling(real(n,dp) + imp%cov_prior_df) < p) return
        allocate(imp%data(n,p),imp%mask(n,p),imp%mean(p),imp%cov(p,p),imp%mean_prior(p,p),imp%cov_prior(p,p))
        imp%data = x
        imp%mask = ieee_is_nan(x)
        imp%cov = 0.0_dp
        imp%mean_prior = 0.0_dp
        imp%cov_prior = 0.0_dp
        do j = 1,p
            imp%cov(j,j) = 1.0_dp
            imp%mean_prior(j,j) = 1.0_dp
            imp%cov_prior(j,j) = 1.0_dp
        end do
        imp%message = 'At least one variable has no observed values'
        do j = 1,p
            nobs = count(.not. imp%mask(:,j))
            if (nobs == 0) return
            imp%mean(j) = sum(x(:,j), mask=.not. imp%mask(:,j)) / real(nobs,dp)
        end do
        if (present(mean_prior)) then
            imp%message = 'mean_prior must have shape (p,p)'
            if (size(mean_prior,1) /= p .or. size(mean_prior,2) /= p) return
            imp%mean_prior = mean_prior
        end if
        if (present(cov_prior)) then
            imp%message = 'cov_prior must have shape (p,p)'
            if (size(cov_prior,1) /= p .or. size(cov_prior,2) /= p) return
            imp%cov_prior = cov_prior
        end if
        imp%message = 'mean_prior must be symmetric positive definite'
        call cholesky(imp%mean_prior,l,ok)
        if (.not. ok) return
        imp%message = 'cov_prior must be symmetric positive definite'
        call cholesky(imp%cov_prior,l,ok)
        if (.not. ok) return
        imp%rng_state = 123456789_int64
        if (present(seed)) imp%rng_state = modulo(int(seed,int64),modulus-1_int64) + 1_int64
        imp%status = 0
        imp%message = 'OK'
    end function bayes_gauss_initialize

    function bayes_completed(imp) result(y)
        !! Return a copy; original missing cells are filled only after update_data.
        class(bayes_gauss_mi), intent(in) :: imp
        real(dp), allocatable :: y(:,:)
        if (allocated(imp%data)) y = imp%data
    end function bayes_completed

    function bayes_conditional(imp,row) result(r)
        !! Conditional Gaussian distribution for missing entries in one observation.
        class(bayes_gauss_mi), intent(in) :: imp
        integer, intent(in) :: row                    !! 1-based observation index
        type(bayes_gauss_conditional_results) :: r
        integer :: p, j, q, no
        integer, allocatable :: m(:), o(:)
        real(dp), allocatable :: coo(:,:), inv_oo(:,:), cmo(:,:), transform(:,:)
        logical :: ok
        if (imp%status /= 0) then
            r%message = 'BayesGaussMI is not initialized or encountered an error'
            return
        end if
        p = size(imp%mean)
        if (row < 1 .or. row > size(imp%data,1)) then
            r%message = 'Observation index out of range'
            return
        end if
        m = pack([(j,j=1,p)],imp%mask(row,:))
        o = pack([(j,j=1,p)],.not. imp%mask(row,:))
        q = size(m)
        no = size(o)
        r%missing_columns = m
        allocate(r%mean(q),r%cov(q,q))
        if (q == 0) then
            r%status = 0
            r%message = 'OK (no missing values)'
            return
        end if
        r%mean = imp%mean(m)
        r%cov = imp%cov(m,m)
        if (no > 0) then
            ! Conditional mean mu_m + S_mo inv(S_oo) (x_o - mu_o).
            ! Conditional covariance S_mm - S_mo inv(S_oo) S_om.
            coo = imp%cov(o,o)
            call inverse_spd(coo,inv_oo,ok)
            if (.not. ok) then
                r%message = 'Observed-variable covariance is not positive definite'
                return
            end if
            cmo = imp%cov(m,o)
            transform = matmul(cmo,inv_oo)
            r%mean = r%mean + matmul(transform,imp%data(row,o)-imp%mean(o))
            r%cov = r%cov - matmul(transform,transpose(cmo))
            r%cov = 0.5_dp*(r%cov+transpose(r%cov))
        end if
        r%status = 0
        r%message = 'OK'
    end function bayes_conditional

    subroutine bayes_update_data(imp, normal_draws)
        !! Gibbs draw of missing cells conditional on each row's observed cells.
        class(bayes_gauss_mi), intent(inout) :: imp
        real(dp), intent(in), optional :: normal_draws(:,:) !! supplied standard normals (n,p), for testing
        type(bayes_gauss_conditional_results) :: r
        integer :: n,p,i,q,j
        real(dp), allocatable :: trial(:,:), l(:,:), z(:)
        logical :: ok
        if (imp%status /= 0) return
        n = size(imp%data,1)
        p = size(imp%data,2)
        if (present(normal_draws)) then
            if (size(normal_draws,1) /= n .or. size(normal_draws,2) /= p) then
                call set_error(imp,'normal_draws for update_data must have shape (n,p)')
                return
            end if
            if (.not. all(ieee_is_finite(normal_draws))) then
                call set_error(imp,'Non-finite standard normal inputs')
                return
            end if
        end if
        trial = imp%data
        do i = 1,n
            if (.not. any(imp%mask(i,:))) cycle
            r = imp%conditional(i)
            if (r%status /= 0) then
                call set_error(imp,trim(r%message))
                return
            end if
            q = size(r%mean)
            call cholesky(r%cov,l,ok)
            if (.not. ok) then
                call set_error(imp,'Conditional covariance is not positive definite')
                return
            end if
            allocate(z(q))
            do j=1,q
                if (present(normal_draws)) then
                    z(j) = normal_draws(i,r%missing_columns(j))
                else
                    z(j) = rand_normal(imp%rng_state)
                end if
            end do
            trial(i,r%missing_columns) = r%mean + matmul(l,z)
            deallocate(z)
        end do
        imp%data = trial
    end subroutine bayes_update_data

    function bayes_mean_posterior(imp) result(r)
        !! Posterior N(m,V) with prior mean zero and prior covariance mean_prior.
        class(bayes_gauss_mi), intent(in) :: imp
        type(bayes_gauss_conditional_results) :: r
        real(dp), allocatable :: si(:,:), pi(:,:), precision(:,:), rhs(:)
        integer :: n
        logical :: ok
        if (imp%status /= 0) then
            r%message = 'BayesGaussMI is not initialized or encountered an error'
            return
        end if
        if (.not. all(ieee_is_finite(imp%data))) then
            r%message = 'Missing values must be sampled before updating the mean'
            return
        end if
        n = size(imp%data,1)
        call inverse_spd(imp%cov,si,ok)
        if (.not. ok) then
            r%message = 'Current covariance is not positive definite'
            return
        end if
        call inverse_spd(imp%mean_prior,pi,ok)
        if (.not. ok) then
            r%message = 'Mean prior covariance is not positive definite'
            return
        end if
        precision = real(n,dp)*si + pi
        call inverse_spd(precision,r%cov,ok)
        if (.not. ok) then
            r%message = 'Posterior mean precision is not positive definite'
            return
        end if
        rhs = matmul(si,sum(imp%data,dim=1))
        r%mean = matmul(r%cov,rhs)
        r%status=0
        r%message='OK'
    end function bayes_mean_posterior

    subroutine bayes_update_mean(imp, normal_draws)
        !! Gaussian Gibbs draw of population mean, conditional on completed data.
        class(bayes_gauss_mi), intent(inout) :: imp
        real(dp), intent(in), optional :: normal_draws(:) !! standard normals of length p
        type(bayes_gauss_conditional_results) :: r
        real(dp), allocatable :: l(:,:), z(:)
        integer :: p,j
        logical :: ok
        if (imp%status /= 0) return
        p = size(imp%mean)
        if (present(normal_draws)) then
            if (size(normal_draws) /= p) then
                call set_error(imp,'normal_draws for update_mean must have length p')
                return
            end if
            if (.not. all(ieee_is_finite(normal_draws))) then
                call set_error(imp,'Non-finite standard normal inputs')
                return
            end if
        end if
        r=imp%mean_posterior()
        if (r%status /= 0) then
            call set_error(imp,trim(r%message))
            return
        end if
        call cholesky(r%cov,l,ok)
        if (.not. ok) then
            call set_error(imp,'Posterior mean covariance is not positive definite')
            return
        end if
        allocate(z(p))
        do j=1,p
            if (present(normal_draws)) then
                z(j) = normal_draws(j)
            else
                z(j) = rand_normal(imp%rng_state)
            end if
        end do
        imp%mean=r%mean+matmul(l,z)
    end subroutine bayes_update_mean

    subroutine bayes_update_cov(imp, normal_draws)
        !! Inverse-Wishart Gibbs draw: S=(X-mu)'(X-mu)+prior; df=ceil(n+df_prior).
        class(bayes_gauss_mi), intent(inout) :: imp
        real(dp), intent(in), optional :: normal_draws(:,:) !! normals of shape (df,p)
        integer :: n,p,df,i,j
        real(dp), allocatable :: r(:,:), a(:,:), ai(:,:), l(:,:), z(:,:), w(:,:), inv_w(:,:)
        logical :: ok
        if (imp%status /= 0) return
        n=size(imp%data,1)
        p=size(imp%data,2)
        df=ceiling(real(n,dp)+imp%cov_prior_df)
        if (present(normal_draws)) then
            if (size(normal_draws,1) /= df .or. size(normal_draws,2) /= p) then
                call set_error(imp,'normal_draws for update_cov must have shape (df,p)')
                return
            end if
            if (.not. all(ieee_is_finite(normal_draws))) then
                call set_error(imp,'Non-finite standard normal inputs')
                return
            end if
        end if
        if (.not. all(ieee_is_finite(imp%data))) then
            call set_error(imp,'Missing values must be sampled before updating covariance')
            return
        end if
        r=imp%data-spread(imp%mean,dim=1,ncopies=n)
        a=matmul(transpose(r),r)+imp%cov_prior
        call inverse_spd(a,ai,ok)
        if (.not. ok) then
            call set_error(imp,'Inverse-Wishart scale is not positive definite')
            return
        end if
        call cholesky(ai,l,ok)
        if (.not. ok) then
            call set_error(imp,'Inverse-Wishart inverse scale is not positive definite')
            return
        end if
        allocate(z(df,p))
        do j=1,p
            do i=1,df
                if (present(normal_draws)) then
                    z(i,j)=normal_draws(i,j)
                else
                    z(i,j)=rand_normal(imp%rng_state)
                end if
            end do
        end do
        r=matmul(z,transpose(l))
        w=matmul(transpose(r),r)
        call inverse_spd(w,inv_w,ok)
        if (.not. ok) then
            call set_error(imp,'Wishart draw is numerically singular')
            return
        end if
        imp%cov=inv_w
    end subroutine bayes_update_cov

    subroutine bayes_update_all(imp, n_iter)
        !! Run the complete three-block Gibbs sampler (data, mean, covariance).
        class(bayes_gauss_mi), intent(inout) :: imp
        integer, intent(in), optional :: n_iter        !! number of full Gibbs sweeps, default 1
        integer :: j, n
        if (imp%status /= 0) return
        n=1
        if (present(n_iter)) n=n_iter
        if (n < 0) then
            call set_error(imp,'Number of iterations must be nonnegative')
            return
        end if
        do j=1,n
            call imp%update_data()
            if (imp%status /= 0) return
            call imp%update_mean()
            if (imp%status /= 0) return
            call imp%update_cov()
            if (imp%status /= 0) return
            imp%sweeps=imp%sweeps+1
        end do
    end subroutine bayes_update_all

    function bayes_gauss_fit(imp, response, predictors, n_burnin, n_imputations, n_skip, add_intercept) result(pooled)
        !! Analyze completed Gaussian-imputed data with OLS and Rubin pooling.
        type(bayes_gauss_mi), intent(inout) :: imp  !! running imputer; advanced in place
        integer, intent(in) :: response              !! dependent variable column, 1-based
        integer, intent(in) :: predictors(:)         !! regressor column indices
        integer, intent(in), optional :: n_burnin    !! Gibbs sweeps to burn, default 10
        integer, intent(in), optional :: n_imputations !! number of completed sets, default 10
        integer, intent(in), optional :: n_skip      !! sweeps skipped between fits, default 3
        logical, intent(in), optional :: add_intercept !! add constant in OLS, default true
        type(mice_pooled_results) :: pooled
        type(mice_ols_results) :: fit
        real(dp), allocatable :: pars(:,:), covs(:,:,:)
        integer :: burn, m, skip, q, j
        logical :: intercept
        if (imp%status /= 0) then
            pooled%message='BayesGaussMI is not initialized or encountered an error'
            return
        end if
        burn=10
        m=10
        skip=3
        intercept=.true.
        if (present(n_burnin)) burn=n_burnin
        if (present(n_imputations)) m=n_imputations
        if (present(n_skip)) skip=n_skip
        if (present(add_intercept)) intercept=add_intercept
        pooled%message='Require nonnegative burn-in/skip and at least two imputations'
        if (burn < 0 .or. skip < 0 .or. m < 2) return
        q=size(predictors)
        if (intercept) q=q+1
        allocate(pars(q,m),covs(q,q,m))
        call imp%update_all(burn)
        if (imp%status /= 0) then
            pooled%message=imp%message
            return
        end if
        do j=1,m
            call imp%update_all(skip+1)
            if (imp%status /= 0) then
                pooled%message=imp%message
                return
            end if
            fit=mice_ols(imp%data,response,predictors,add_intercept=intercept)
            if (fit%status /= 0) then
                pooled%message='OLS on imputed dataset: '//trim(fit%message)
                return
            end if
            pars(:,j)=fit%params
            covs(:,:,j)=fit%covariance
        end do
        pooled=mice_pool(pars,covs)
    end function bayes_gauss_fit

    subroutine set_error(imp,message)
        class(bayes_gauss_mi), intent(inout) :: imp
        character(len=*), intent(in) :: message
        imp%status=1
        imp%message=message
    end subroutine set_error

    subroutine cholesky(a,l,ok)
        !! Standard dense lower Cholesky factorization, with SPD/symmetry checks.
        real(dp), intent(in) :: a(:,:)               !! symmetric matrix
        real(dp), allocatable, intent(out) :: l(:,:) !! lower triangular factor
        logical, intent(out) :: ok                   !! true when a is SPD
        integer :: n,i,j
        real(dp) :: v, scale
        ok=.false.
        n=size(a,1)
        if (size(a,2) /= n) return
        if (.not. all(ieee_is_finite(a))) return
        if (n == 0) then
            allocate(l(0,0))
            ok=.true.
            return
        end if
        scale=max(1.0_dp,maxval(abs(a)))
        if (maxval(abs(a-transpose(a))) > 5.0e-12_dp*scale) return
        allocate(l(n,n))
        l=0.0_dp
        do i=1,n
            do j=1,i
                v=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i == j) then
                    if (.not. ieee_is_finite(v)) return
                    if (v <= 1.0e-14_dp*scale) return
                    l(i,j)=sqrt(v)
                else
                    l(i,j)=v/l(j,j)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky

    subroutine inverse_spd(a,inv,ok)
        !! SPD inverse via triangular solves (avoids explicit generic inversion).
        real(dp), intent(in) :: a(:,:)               !! input symmetric positive-definite matrix
        real(dp), allocatable, intent(out) :: inv(:,:) !! inverse
        logical, intent(out) :: ok                   !! valid SPD matrix
        integer :: n,i,j,k
        real(dp), allocatable :: l(:,:), y(:), x(:)
        call cholesky(a,l,ok)
        if (.not. ok) return
        n=size(a,1)
        allocate(inv(n,n),y(n),x(n))
        do k=1,n
            y=0.0_dp
            x=0.0_dp
            do i=1,n
                if (i == k) y(i)=1.0_dp
                do j=1,i-1
                    y(i)=y(i)-l(i,j)*y(j)
                end do
                y(i)=y(i)/l(i,i)
            end do
            do i=n,1,-1
                x(i)=y(i)
                do j=i+1,n
                    x(i)=x(i)-l(j,i)*x(j)
                end do
                x(i)=x(i)/l(i,i)
            end do
            inv(:,k)=x
        end do
        inv=0.5_dp*(inv+transpose(inv))
    end subroutine inverse_spd

    real(dp) function rand_normal(state) result(z)
        integer(int64), intent(inout) :: state       !! state of local Park-Miller generator
        real(dp) :: u,v
        state=modulo(48271_int64*state,modulus)
        if (state < 1_int64) state=1_int64
        u=real(state,dp)/real(modulus,dp)
        state=modulo(48271_int64*state,modulus)
        if (state < 1_int64) state=1_int64
        v=real(state,dp)/real(modulus,dp)
        z=sqrt(-2.0_dp*log(u))*cos(two_pi*v)
    end function rand_normal
end module statsmodels_bayes_mi
