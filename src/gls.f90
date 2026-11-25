! SPDX-License-Identifier: MIT
! Generalized least squares with a supplied arbitrary observation covariance.
! Independent Fortran implementation corresponding to
! statsmodels.regression.linear_model.GLS (statsmodels 0.14.6).
!
! A Cholesky whitening of Sigma is followed by a rank-aware SVD least-squares
! fit. Sigma is a covariance matrix (or vector of VARIANCES), not precision.
! Its overall scale is concentrated out of the Gaussian log likelihood.
module statsmodels_gls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, ols, add_constant
    use scifort_incomplete_beta, only : betainc
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)

    public :: gls_fit, gls, gls_results

    type, extends(regression_results) :: gls_results
        !! GLS-specific metadata; inherited predict/conf_int/t_test/f_test methods work.
        real(dp), allocatable :: wresid(:)         !! Sigma^(-1/2) residuals, length n
        real(dp), allocatable :: whitened_endog(:) !! Sigma^(-1/2) y, length n
        real(dp), allocatable :: whitened_exog(:,:) !! Sigma^(-1/2) X, shape (n,k)
        real(dp) :: logdet_sigma = 0.0_dp          !! Log determinant of supplied covariance
        character(len=12) :: sigma_kind = 'identity' !! full, diagonal, scalar, identity
    end type gls_results

    interface gls_fit
        module procedure gls_fit_matrix
        module procedure gls_fit_diagonal
        module procedure gls_fit_scalar
    end interface gls_fit

    interface gls
        module procedure gls_fit_matrix
        module procedure gls_fit_diagonal
        module procedure gls_fit_scalar
    end interface gls

contains

    function gls_fit_matrix(y, x, sigma, add_intercept) result(res)
        !! Fit with arbitrary SPD covariance. Omitting sigma selects identity.
        real(dp), intent(in) :: y(:)                  !! Response (n)
        real(dp), intent(in) :: x(:,:)                !! Regressors (n,k), without implicit constant
        real(dp), intent(in), optional :: sigma(:,:)  !! SPD covariance (n,n), not its inverse
        logical, intent(in), optional :: add_intercept !! Insert a constant if absent (default false)
        type(gls_results) :: res                      !! GLS estimates and inference
        real(dp), allocatable :: design(:,:), yw(:), xw(:,:), onesw(:), lower(:,:)
        real(dp) :: ld
        integer :: n, k, status, i
        logical :: inserted

        call setup_design(y,x,add_intercept,design,inserted,res)
        if (res%status /= 0) return
        res%status=1
        n=size(y); k=size(design,2)
        if (present(sigma)) then
            res%sigma_kind='full'
            res%message='Sigma must be an n by n finite symmetric positive definite matrix'
            if (size(sigma,1)/=n .or. size(sigma,2)/=n) return
            if (.not.all(ieee_is_finite(sigma))) return
            call lower_cholesky(sigma,lower,status)
            if (status/=0) then
                res%status=2
                res%message='Sigma must be symmetric and strictly positive definite'
                return
            end if
            allocate(yw(n),xw(n,k),onesw(n))
            call solve_lower_vector(lower,y,yw)
            call solve_lower_matrix(lower,design,xw)
            onesw=1.0_dp
            call solve_lower_vector(lower,spread(1.0_dp,1,n),onesw)
            ld=2.0_dp*sum(log([(lower(i,i),i=1,n)]))
        else
            res%sigma_kind='identity'
            yw=y; xw=design
            onesw=spread(1.0_dp,1,n)
            ld=0.0_dp
        end if
        call fit_whitened(y,design,yw,xw,onesw,inserted,ld,res)
    end function gls_fit_matrix

    function gls_fit_diagonal(y, x, sigma, add_intercept) result(res)
        !! Fit with a vector of diagonal covariance entries (variances).
        real(dp), intent(in) :: y(:)                   !! Response (n)
        real(dp), intent(in) :: x(:,:)                 !! Regressors (n,k)
        real(dp), intent(in) :: sigma(:)               !! Positive variances (n), NOT weights
        logical, intent(in), optional :: add_intercept !! Insert constant if absent
        type(gls_results) :: res                       !! GLS estimates
        real(dp), allocatable :: design(:,:), yw(:), xw(:,:), onesw(:), invsd(:)
        logical :: inserted
        integer :: n,k

        call setup_design(y,x,add_intercept,design,inserted,res)
        if (res%status /= 0) return
        res%status=1
        n=size(y); k=size(design,2)
        res%sigma_kind='diagonal'
        res%message='Diagonal Sigma needs n finite strictly positive variances'
        if (size(sigma)/=n) return
        if (.not.all(ieee_is_finite(sigma))) return
        if (any(sigma<=0.0_dp)) return
        invsd=1.0_dp/sqrt(sigma)
        yw=y*invsd
        xw=design*spread(invsd,2,k)
        onesw=invsd
        call fit_whitened(y,design,yw,xw,onesw,inserted,sum(log(sigma)),res)
    end function gls_fit_diagonal

    function gls_fit_scalar(y, x, sigma, add_intercept) result(res)
        !! Fit with sigma times identity; GLS equals OLS in this case.
        real(dp), intent(in) :: y(:)                   !! Response (n)
        real(dp), intent(in) :: x(:,:)                 !! Regressors (n,k)
        real(dp), intent(in) :: sigma                  !! Strictly positive common variance
        logical, intent(in), optional :: add_intercept !! Insert constant if absent
        type(gls_results) :: res                       !! GLS estimates
        real(dp), allocatable :: design(:,:), yw(:), xw(:,:), onesw(:)
        real(dp) :: invsd
        integer :: n
        logical :: inserted

        call setup_design(y,x,add_intercept,design,inserted,res)
        if (res%status /= 0) return
        res%status=1
        n=size(y)
        res%sigma_kind='scalar'
        res%message='Scalar Sigma must be finite and strictly positive'
        if (.not.ieee_is_finite(sigma)) return
        if (sigma<=0.0_dp) return
        invsd=1.0_dp/sqrt(sigma)
        yw=y*invsd
        xw=design*invsd
        onesw=spread(invsd,1,n)
        call fit_whitened(y,design,yw,xw,onesw,inserted,real(n,dp)*log(sigma),res)
    end function gls_fit_scalar

    subroutine setup_design(y,x,add_intercept,design,inserted,res)
        real(dp), intent(in) :: y(:)                     !! Response (n)
        real(dp), intent(in) :: x(:,:)                   !! Regressors (n,k)
        logical, intent(in), optional :: add_intercept   !! Include constant
        real(dp), allocatable, intent(out) :: design(:,:) !! Final design (n,p)
        logical, intent(out) :: inserted                 !! Whether column was added
        type(gls_results), intent(inout) :: res          !! Error message/status
        integer :: n
        logical :: want_intercept

        n=size(y)
        res%status=1
        res%nobs=n
        res%message='Expected n>k>=1, size(X,1)=n and finite data'
        if (size(x,1)/=n .or. size(x,2)<1 .or. n<=size(x,2)) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        want_intercept=.false.
        if (present(add_intercept)) want_intercept=add_intercept
        inserted=.false.
        if (want_intercept) then
            design=add_constant(x)
            inserted=size(design,2)>size(x,2)
        else
            design=x
        end if
        if (size(design,2)>=n) then
            res%message='Residual degrees of freedom must be positive'
            return
        end if
        res%status=0
    end subroutine setup_design

    subroutine lower_cholesky(sigma,lower,status)
        !! Unpivoted Cholesky of user-supplied SPD covariance.
        real(dp), intent(in) :: sigma(:,:)                !! Symmetric covariance (n,n)
        real(dp), allocatable, intent(out) :: lower(:,:)  !! Lower triangular Cholesky factor (n,n)
        integer, intent(out) :: status                    !! 0 success, 1 otherwise
        real(dp) :: scale, residual
        integer :: n,i,j

        n=size(sigma,1)
        status=1
        if (n<1 .or. size(sigma,2)/=n) return
        scale=maxval(abs(sigma))
        if (scale<=0.0_dp) return
        if (maxval(abs(sigma-transpose(sigma))) > 2.0e-12_dp*scale) return
        allocate(lower(n,n))
        lower=0.0_dp
        do j=1,n
            residual=sigma(j,j)-dot_product(lower(j,1:j-1),lower(j,1:j-1))
            if (.not.ieee_is_finite(residual) .or. residual<=0.0_dp) return
            lower(j,j)=sqrt(residual)
            do i=j+1,n
                lower(i,j)=(sigma(i,j)-dot_product(lower(i,1:j-1),lower(j,1:j-1)))/lower(j,j)
            end do
        end do
        status=0
    end subroutine lower_cholesky

    subroutine solve_lower_vector(lower,rhs,answer)
        !! Whiten one vector using forward triangular substitution.
        real(dp), intent(in) :: lower(:,:)              !! Lower-triangular factor (n,n)
        real(dp), intent(in) :: rhs(:)                  !! Vector (n)
        real(dp), intent(out) :: answer(:)              !! Whitened vector (n)
        integer :: i,n
        n=size(rhs)
        do i=1,n
            answer(i)=(rhs(i)-dot_product(lower(i,1:i-1),answer(1:i-1)))/lower(i,i)
        end do
    end subroutine solve_lower_vector

    subroutine solve_lower_matrix(lower,rhs,answer)
        real(dp), intent(in) :: lower(:,:)        !! Lower triangular factor (n,n)
        real(dp), intent(in) :: rhs(:,:)          !! Regressor matrix (n,k)
        real(dp), intent(out) :: answer(:,:)      !! Whitened regressors (n,k)
        integer :: i,j
        do j=1,size(rhs,2)
            do i=1,size(rhs,1)
                answer(i,j)=(rhs(i,j)-dot_product(lower(i,1:i-1),answer(1:i-1,j)))/lower(i,i)
            end do
        end do
    end subroutine solve_lower_matrix

    subroutine fit_whitened(y,design,yw,xw,onew,inserted,ld,res)
        !! Inference uses the SVD-based OLS engine after whitening.
        real(dp), intent(in) :: y(:)               !! Original response (n)
        real(dp), intent(in) :: design(:,:)        !! Original design (n,k)
        real(dp), intent(in) :: yw(:)              !! Whitened response (n)
        real(dp), intent(in) :: xw(:,:)            !! Whitened design (n,k)
        real(dp), intent(in) :: onew(:)            !! Whitened vector of ones (n)
        logical, intent(in) :: inserted            !! True if constant added
        real(dp), intent(in) :: ld                 !! log determinant of covariance
        type(gls_results), intent(inout) :: res    !! Results including inherited inference
        type(regression_results) :: fit
        real(dp) :: weighted_mean, tss, centered, nan, fnum
        integer :: n,j
        logical :: hasconst

        n=size(y)
        fit=ols(yw,xw)
        if (fit%status/=0) then
            res%status=3
            res%message='Whitened regression failed: '//trim(fit%message)
            return
        end if
        res%regression_results=fit
        res%inserted_intercept=inserted
        res%exog=design
        res%whitened_endog=yw
        res%whitened_exog=xw
        res%wresid=yw-matmul(xw,res%params)
        res%fittedvalues=matmul(design,res%params)
        res%resid=y-res%fittedvalues
        res%ssr=dot_product(res%wresid,res%wresid)
        res%scale=res%ssr/real(res%df_resid,dp)
        res%logdet_sigma=ld
        hasconst=.false.
        do j=1,size(design,2)
            if (maxval(abs(design(:,j)-design(1,j)))<= &
                32.0_dp*epsilon(1.0_dp)*maxval(abs(design(:,j)))) then
                if (abs(design(1,j)) > 32.0_dp*epsilon(1.0_dp)* &
                    maxval(abs(design(:,j)))) hasconst=.true.
            end if
        end do
        res%k_constant=merge(1,0,hasconst)
        res%df_model=res%rank-res%k_constant
        weighted_mean=dot_product(yw,onew)/dot_product(onew,onew)
        centered=dot_product(yw-weighted_mean*onew,yw-weighted_mean*onew)
        res%centered_tss=centered
        tss=dot_product(yw,yw)
        if (hasconst) tss=centered
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%rsquared=nan
        res%rsquared_adj=nan
        res%fvalue=nan
        res%f_pvalue=nan
        if (tss>0.0_dp) then
            res%rsquared=1.0_dp-res%ssr/tss
            res%rsquared_adj=1.0_dp- &
                (1.0_dp-res%rsquared)*real(n-res%k_constant,dp)/real(res%df_resid,dp)
            if (res%df_model>0 .and. res%scale>0.0_dp) then
                fnum=(tss-res%ssr)/real(res%df_model,dp)
                res%fvalue=max(0.0_dp,fnum/res%scale)
                res%f_pvalue=betainc(0.5_dp*real(res%df_resid,dp), &
                    0.5_dp*real(res%df_model,dp), &
                    real(res%df_resid,dp)/(real(res%df_resid,dp)+real(res%df_model,dp)*res%fvalue))
            end if
        end if
        res%llf=nan
        res%aic=nan
        res%bic=nan
        if (res%ssr>0.0_dp) then
            res%llf=-0.5_dp*real(n,dp)*(log(2.0_dp*pi)+1.0_dp+ &
                log(res%ssr/real(n,dp)))-0.5_dp*ld
            res%aic=-2.0_dp*res%llf+2.0_dp*real(res%rank,dp)
            res%bic=-2.0_dp*res%llf+log(real(n,dp))*real(res%rank,dp)
        end if
        res%status=0
        res%message='OK'
    end subroutine fit_whitened

end module statsmodels_gls
