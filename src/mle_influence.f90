! SPDX-License-Identifier: MIT
! General maximum-likelihood one-step influence diagnostics.
! Independently implemented from mathematical definitions used by
! statsmodels.stats.outliers_influence.MLEInfluence (BSD-3-Clause).
module statsmodels_mle_influence
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use statsmodels_power, only : f_distribution_sf
    implicit none
    private
    public :: mle_influence, mle_influence_results

    type :: mle_influence_results
        !! Approximate leave-one-out influence without refitting the model.
        integer :: nobs = 0                       !! number of independent score contributions
        integer :: k_params = 0                   !! number of fitted parameters
        integer :: df_resid = 0                   !! degrees of freedom for approximate Cook F tails
        integer :: status = 1                     !! 0 success; 1 invalid input; 2 singular/unstable
        character(len=180) :: message = 'Not evaluated' !! diagnostic
        real(dp), allocatable :: cov_params(:,:)   !! coefficient covariance used for Cook quadratic (k,k)
        real(dp), allocatable :: bse(:)            !! standard errors used for DFBETAS (k)
        real(dp), allocatable :: hat_matrix_diag(:) !! generalized leverage (n), if supplied/computable
        real(dp), allocatable :: d_params(:,:)     !! full - one-step deleted estimate (n,k)
        real(dp), allocatable :: dfbetas(:,:)      !! standardized coefficient changes (n,k)
        real(dp), allocatable :: params_one(:,:)   !! approximate case-deleted coefficients (n,k)
        real(dp), allocatable :: cooks_distance(:) !! quadratic parameter influence / k (n)
        real(dp), allocatable :: cooks_pvalue(:)   !! approximate F(k, df_resid) upper tail (n)
        real(dp), allocatable :: score_joint(:)    !! score_i' * information^-1 * score_i (n)
        real(dp), allocatable :: score_components(:,:) !! score_ij / sqrt(information_jj), (n,k)
        real(dp), allocatable :: resid_studentized(:) !! optional Pearson residual / sqrt(1-h), (n)
        real(dp), allocatable :: d_fittedvalues(:) !! derivative of fitted mean times d_params (n)
        real(dp), allocatable :: d_fittedvalues_scaled(:) !! d_fittedvalues / prediction_se (n)
    end type mle_influence_results

contains

    function mle_influence(score_obs, information, params, cov_params, leverage, &
        deriv_mean, deriv_score_endog, resid, prediction_se, bse, df_resid) result(out)
        !! Statsmodels MLEInfluence score/Hessian-based approximation.
        !! information is NEGATIVE of the full sample loglike Hessian, not its inverse.
        !! The observation scores and information must use the same full parameterization.
        !! Optional deriv_mean and deriv_score_endog give generalized leverage
        !! h_i = dmu_i/dtheta * inverse(information) * dscore_i/dy_i.
        !! If neither leverage nor both derivatives are supplied, the 1/(1-h_i)
        !! correction is omitted, as in upstream when leverage is unavailable.
        real(dp), intent(in) :: score_obs(:,:)      !! per-observation loglike scores, (n,k)
        real(dp), intent(in) :: information(:,:)    !! observed positive-definite information, (k,k)
        real(dp), intent(in) :: params(:)           !! full-fit parameters, (k)
        real(dp), intent(in), optional :: cov_params(:,:) !! optionally sandwich/robust covariance, (k,k)
        real(dp), intent(in), optional :: leverage(:) !! optionally generalized hat diagonal, (n)
        real(dp), intent(in), optional :: deriv_mean(:,:) !! dmu_i / dparams, (n,k)
        real(dp), intent(in), optional :: deriv_score_endog(:,:) !! dscore_i/dy_i, (n,k)
        real(dp), intent(in), optional :: resid(:)   !! standardized Pearson-type residual, (n)
        real(dp), intent(in), optional :: prediction_se(:) !! fitted mean prediction se, (n)
        real(dp), intent(in), optional :: bse(:)     !! full-model parameter SE for DFBETAS (k)
        integer, intent(in), optional :: df_resid   !! denominator df for Cook F approximation (default n-k)
        type(mle_influence_results) :: out          !! one-step diagnostics, status and messages
        real(dp), allocatable :: inv_info(:,:), cov(:,:), inv_cov(:,:), total_score(:), h(:)
        real(dp) :: denom, quad
        integer :: n,k,i,j,info,ndf
        logical :: has_hat

        n=size(score_obs,1)
        k=size(score_obs,2)
        out%nobs=n
        out%k_params=k
        out%df_resid=n-k
        out%message='Expect finite score_obs(n,k), information(k,k), params(k), n>k>=1'
        if (k<1 .or. n<=k .or. size(params)/=k .or. &
            size(information,1)/=k .or. size(information,2)/=k) return
        if (.not.all(ieee_is_finite(score_obs)) .or. .not.all(ieee_is_finite(information)) .or. &
            .not.all(ieee_is_finite(params))) return
        if (maxval(abs(information-transpose(information)))> &
            1.0e-9_dp*max(1.0_dp,maxval(abs(information)))) then
            out%message='Information matrix must be symmetric'
            return
        end if
        if (present(cov_params)) then
            if (size(cov_params,1)/=k .or. size(cov_params,2)/=k) then
                out%message='Coefficient covariance matrix has incorrect shape'
                return
            end if
            if (.not.all(ieee_is_finite(cov_params))) then
                out%message='Nonfinite coefficient covariance matrix'
                return
            end if
            if (maxval(abs(cov_params-transpose(cov_params)))> &
                1.0e-9_dp*max(1.0_dp,maxval(abs(cov_params)))) then
                out%message='Coefficient covariance must be symmetric'
                return
            end if
        end if
        if (present(bse)) then
            if (size(bse)/=k) then
                out%message='Coefficient SE must have length k'
                return
            end if
            if (.not.all(ieee_is_finite(bse))) then
                out%message='Nonfinite coefficient standard errors'
                return
            end if
            if (any(bse<=0.0_dp)) then
                out%message='Coefficient standard errors must be positive'
                return
            end if
        end if
        has_hat=present(leverage) .or. (present(deriv_mean).and.present(deriv_score_endog))
        if (present(leverage)) then
            if (size(leverage)/=n) then
                out%message='Generalized leverage must have length n'
                return
            end if
            if (.not.all(ieee_is_finite(leverage))) then
                out%message='Generalized leverage must be finite'
                return
            end if
        end if
        if (present(deriv_mean)) then
            if (size(deriv_mean,1)/=n .or. size(deriv_mean,2)/=k) then
                out%message='Mean derivatives must have shape (n,k)'
                return
            end if
            if (.not.all(ieee_is_finite(deriv_mean))) then
                out%message='Mean derivatives must be finite'
                return
            end if
        end if
        if (present(deriv_score_endog)) then
            if (size(deriv_score_endog,1)/=n .or. size(deriv_score_endog,2)/=k) then
                out%message='Endog score derivatives must have shape (n,k)'
                return
            end if
            if (.not.all(ieee_is_finite(deriv_score_endog))) then
                out%message='Endog score derivatives must be finite'
                return
            end if
        end if
        if (present(resid)) then
            if (size(resid)/=n) then
                out%message='Residuals must have length n'
                return
            end if
            if (.not.all(ieee_is_finite(resid))) then
                out%message='Residuals must be finite'
                return
            end if
            if (.not.has_hat) then
                out%message='Residual studentization requires generalized leverage'
                return
            end if
        end if
        if (present(prediction_se)) then
            if (.not.present(deriv_mean)) then
                out%message='Prediction SE requires mean derivatives'
                return
            end if
            if (size(prediction_se)/=n) then
                out%message='Prediction SE must have length n'
                return
            end if
            if (.not.all(ieee_is_finite(prediction_se))) then
                out%message='Prediction SE must be finite'
                return
            end if
            if (any(prediction_se<=0.0_dp)) then
                out%message='Prediction SE must be positive'
                return
            end if
        end if
        ndf=n-k
        if (present(df_resid)) ndf=df_resid
        if (ndf<=0) then
            out%message='Cook F approximation requires positive residual degrees of freedom'
            return
        end if
        out%df_resid=ndf
        allocate(inv_info(k,k),cov(k,k),inv_cov(k,k),total_score(k),h(n))
        call inverse_spd(information,inv_info,info)
        if (info/=0) then
            out%status=2
            out%message='Information matrix is not positive definite'
            return
        end if
        cov=inv_info
        if (present(cov_params)) cov=cov_params
        call inverse_spd(cov,inv_cov,info)
        if (info/=0) then
            out%status=2
            out%message='Coefficient covariance is not positive definite'
            return
        end if
        h=0.0_dp
        if (present(leverage)) then
            h=leverage
        else if (present(deriv_mean) .and. present(deriv_score_endog)) then
            do i=1,n
                h(i)=dot_product(deriv_mean(i,:),matmul(inv_info,deriv_score_endog(i,:)))
            end do
        end if
        if (has_hat) then
            if (any(h>=1.0_dp-1.0e-12_dp) .or. .not.all(ieee_is_finite(h))) then
                out%status=2
                out%message='Generalized leverage must be finite and smaller than one'
                return
            end if
            allocate(out%hat_matrix_diag(n))
            out%hat_matrix_diag=h
        end if
        total_score=sum(score_obs,dim=1)
        allocate(out%cov_params(k,k),out%bse(k),out%d_params(n,k),out%dfbetas(n,k), &
            out%params_one(n,k),out%cooks_distance(n),out%cooks_pvalue(n), &
            out%score_joint(n),out%score_components(n,k))
        out%cov_params=cov
        do j=1,k
            out%bse(j)=sqrt(cov(j,j))
        end do
        if (present(bse)) out%bse=bse
        do i=1,n
            denom=1.0_dp-h(i)
            out%d_params(i,:)=matmul(inv_info,score_obs(i,:)-total_score)/denom
            out%dfbetas(i,:)=out%d_params(i,:)/out%bse
            out%params_one(i,:)=params-out%d_params(i,:)
            quad=dot_product(out%d_params(i,:),matmul(inv_cov,out%d_params(i,:)))
            out%cooks_distance(i)=max(0.0_dp,quad/real(k,dp))
            out%cooks_pvalue(i)=f_distribution_sf(out%cooks_distance(i),real(k,dp),real(ndf,dp))
            out%score_joint(i)=dot_product(score_obs(i,:),matmul(inv_info,score_obs(i,:)))
            do j=1,k
                out%score_components(i,j)=score_obs(i,j)/sqrt(information(j,j))
            end do
        end do
        if (present(resid)) then
            allocate(out%resid_studentized(n))
            out%resid_studentized=resid/sqrt(1.0_dp-h)
        end if
        if (present(deriv_mean)) then
            allocate(out%d_fittedvalues(n))
            do i=1,n
                out%d_fittedvalues(i)=dot_product(deriv_mean(i,:),out%d_params(i,:))
            end do
            if (present(prediction_se)) then
                allocate(out%d_fittedvalues_scaled(n))
                out%d_fittedvalues_scaled=out%d_fittedvalues/prediction_se
            end if
        end if
        if (.not.all(ieee_is_finite(out%d_params)) .or. &
            .not.all(ieee_is_finite(out%cooks_distance)) .or. &
            .not.all(ieee_is_finite(out%score_joint))) then
            out%status=2
            out%message='Numerical instability in influence calculations'
            return
        end if
        out%status=0
        out%message='ok'
    end function mle_influence

    subroutine inverse_spd(a,inv,status)
        !! Invert small symmetric SPD matrix without BLAS/LAPACK dependencies.
        real(dp), intent(in) :: a(:,:)       !! SPD matrix (k,k)
        real(dp), intent(out) :: inv(:,:)     !! inverse of a (k,k)
        integer, intent(out) :: status       !! zero for success
        real(dp) :: lower(size(a,1),size(a,1)), rhs(size(a,1)), &
            tmp(size(a,1)), x(size(a,1))
        integer :: k,i,j
        k=size(a,1)
        inv=0.0_dp
        call cholesky_lower(a,lower,status)
        if (status/=linalg_status_success) return
        do j=1,k
            rhs=0.0_dp
            rhs(j)=1.0_dp
            call solve_lower(lower,rhs,tmp,status)
            if (status/=linalg_status_success) return
            x=0.0_dp
            do i=k,1,-1
                x(i)=(tmp(i)-dot_product(lower(i+1:k,i),x(i+1:k)))/lower(i,i)
            end do
            inv(:,j)=x
        end do
        inv=0.5_dp*(inv+transpose(inv))
        if (.not.all(ieee_is_finite(inv))) status=1
    end subroutine inverse_spd
end module statsmodels_mle_influence
