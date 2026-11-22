! SPDX-License-Identifier: MIT
! Non-nested linear-model comparison tests from statsmodels.stats.diagnostic.
module statsmodels_nonnested
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_linalg, only : linalg_status_success
    use scifort_linalg_svd, only : matrix_rank, svd_lstsq, svd
    use scifort_normal, only : normal_sf
    use statsmodels_regression, only : regression_results, hypothesis_results, ols
    implicit none
    private
    integer, parameter :: dp=real64
    public :: nonnested_results, compare_j, compare_cox
    public :: encompassing_direction, encompassing_results, compare_encompassing
    public :: compare_vuong, vuong, vuong_results

    type :: nonnested_results
        !! Result of a J test (Student t) or a Cox non-nested test (standard normal).
        real(dp) :: statistic=0.0_dp           !! t or z test statistic (signed)
        real(dp) :: pvalue=1.0_dp              !! two-sided p-value
        real(dp) :: c01=0.0_dp                 !! Cox log-variance contrast numerator
        real(dp) :: v01=0.0_dp                 !! Cox contrast variance
        real(dp) :: sigma2_x=0.0_dp            !! Cox first-model SSR/n
        real(dp) :: sigma2_z=0.0_dp            !! Cox second-model SSR/n
        real(dp) :: sigma2_zx=0.0_dp           !! Cox augmented expected variance
        integer :: df_resid=0                 !! J-test augmented regression residual df
        integer :: nobs=0                     !! common observation count
        integer :: status=1                   !! 0 success, 1 invalid, 2 data mismatch,
                                              !! 3 nested models, 4 auxiliary fit failure,
                                              !! 5 degenerate scale/variance
        character(len=12) :: distribution=''  !! 't' for J, 'normal' for Cox
        character(len=160) :: message='Not computed'
    end type nonnested_results

    type :: encompassing_direction
        !! One of two F tests; the null model corresponds to this direction.
        real(dp) :: statistic=0.0_dp              !! Wald F statistic
        real(dp) :: pvalue=1.0_dp                 !! F survival probability
        integer :: df_num=0                    !! count of added non-overlapping columns
        integer :: df_denom=0                  !! residual degrees of freedom
        integer :: status=1                    !! 0 success, otherwise error status
        character(len=160) :: message='Not computed'
    end type encompassing_direction

    type :: encompassing_results
        !! Two directional Davidson-MacKinnon encompassing tests, order x then z.
        type(encompassing_direction) :: x        !! tests null that X encompasses Z
        type(encompassing_direction) :: z        !! tests null that Z encompasses X
        integer :: nobs=0                    !! common observation count
        integer :: status=1                  !! 0 success; 1 invalid model; 2 data mismatch;
                                             !! 3 nested; 4 projection/OLS; 5 covariance; 6 Wald
        character(len=12) :: cov_type='nonrobust' !! covariance estimator used
        character(len=160) :: message='Not computed'
    end type encompassing_results


    type :: vuong_results
        !! Non-nested Vuong likelihood comparison; positive z favors model 1.
        real(dp) :: statistic=0.0_dp              !! signed asymptotic standard-normal z statistic
        real(dp) :: pvalue=1.0_dp                 !! p-value for alternative
        real(dp) :: mean_log_ratio=0.0_dp        !! average loglikeobs1-loglikeobs2
        real(dp) :: sd_log_ratio=0.0_dp          !! sample standard deviation (n-1 denominator)
        real(dp) :: penalty=0.0_dp               !! AIC/BIC total log-likelihood penalty, not divided by n
        integer :: nobs=0                       !! number of matched observations
        integer :: nparams1=0                   !! first model parameter count
        integer :: nparams2=0                   !! second model parameter count
        integer :: status=1                     !! 0 success; 1 shapes; 2 nonfinite; 3 options;
                                               !! 4 zero contrast variance; 5 nonfinite statistic
        character(len=12) :: correction='none'  !! none, aic, bic
        character(len=12) :: alternative='two-sided' !! larger or smaller are one-sided
        character(len=160) :: message='Not computed'
    end type vuong_results

    interface vuong
        module procedure compare_vuong
    end interface
    interface compare_encompassing
        module procedure compare_encompassing_arrays
        module procedure compare_encompassing_fits
    end interface
    interface compare_j
        module procedure compare_j_arrays
        module procedure compare_j_fits
    end interface
    interface compare_cox
        module procedure compare_cox_arrays
        module procedure compare_cox_fits
    end interface
contains
    function compare_j_arrays(y,x,z) result(test)
        !! Davidson-MacKinnon J test of first versus second linear model.
        real(dp), intent(in) :: y(:)            !! common dependent variable, n observations
        real(dp), intent(in) :: x(:,:)          !! first model design (n,kx), no auto intercept
        real(dp), intent(in) :: z(:,:)          !! second model design (n,kz), no auto intercept
        type(nonnested_results) :: test        !! two-sided t statistic and p-value or error
        type(regression_results) :: rx,rz
        test%message='Require matched y(n), x(n,kx), z(n,kz), with n>kx and n>kz+1'
        if (.not. valid_shapes(y,x,z)) return
        test%message='Nonfinite y, x or z data'
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(z))) return
        rx=ols(y,x)
        rz=ols(y,z)
        test=compare_j_fits(rx,rz)
    end function compare_j_arrays

    function compare_cox_arrays(y,x,z) result(test)
        !! Cox non-nested Gaussian regression test, oriented first versus second.
        real(dp), intent(in) :: y(:)            !! common dependent variable, n observations
        real(dp), intent(in) :: x(:,:)          !! first model design (n,kx), no auto intercept
        real(dp), intent(in) :: z(:,:)          !! second model design (n,kz), no auto intercept
        type(nonnested_results) :: test        !! two-sided normal statistic and p-value
        type(regression_results) :: rx,rz
        test%message='Require matched y(n), x(n,kx), z(n,kz), with n>kx and n>kz'
        if (.not. valid_shapes(y,x,z)) return
        test%message='Nonfinite y, x or z data'
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(z))) return
        rx=ols(y,x)
        rz=ols(y,z)
        test=compare_cox_fits(rx,rz)
    end function compare_cox_arrays

    function compare_j_fits(results_x,results_z) result(test)
        !! J test from two OLS results for the same observations.
        !! The Python compare_j(results_x,results_z) model order is preserved.
        type(regression_results), intent(in) :: results_x !! OLS(y,X) with X first
        type(regression_results), intent(in) :: results_z !! OLS(y,Z) with Z second
        type(nonnested_results) :: test       !! t statistic and its two-sided p-value
        type(regression_results) :: auxiliary
        real(dp), allocatable :: design(:,:), y(:)
        integer :: n, kz
        call validate_models(results_x,results_z,test)
        if (test%status /= 0) return
        n=results_x%nobs
        kz=size(results_z%exog,2)
        test%status=4
        test%message='J-test requires n>kz+1 for the augmented regression'
        if (n<=kz+1) return
        allocate(design(n,kz+1))
        design(:,1)=results_x%fittedvalues
        design(:,2:)=results_z%exog
        y=results_x%fittedvalues+results_x%resid
        auxiliary=ols(y,design)
        test%message='Augmented J-test OLS did not fit with positive residual degrees of freedom'
        if (auxiliary%status /= 0) return
        if (auxiliary%df_resid <= 0) return
        test%status=5
        test%message='J-test coefficient statistic or p-value is not finite'
        if (.not. ieee_is_finite(auxiliary%tvalues(1))) return
        if (.not. ieee_is_finite(auxiliary%pvalues(1))) return
        test%statistic=auxiliary%tvalues(1)
        test%pvalue=auxiliary%pvalues(1)
        test%df_resid=auxiliary%df_resid
        test%distribution='t'
        test%status=0
        test%message='OK'
    end function compare_j_fits

    function compare_cox_fits(results_x,results_z) result(test)
        !! Cox regression-model test, using the exact statsmodels/Greene moments.
        type(regression_results), intent(in) :: results_x !! OLS(y,X), null model
        type(regression_results), intent(in) :: results_z !! OLS(y,Z), non-nested rival
        type(nonnested_results) :: test       !! asymptotic z statistic and two-sided p-value
        type(regression_results) :: dx,xzx
        real(dp) :: n, ss_err_dx, ss_err_xzx
        call validate_models(results_x,results_z,test)
        if (test%status/=0) return
        test%status=4
        test%message='Cox projection OLS(yhat_x,Z) failed'
        dx=ols(results_x%fittedvalues,results_z%exog)
        if (dx%status/=0 .or. dx%df_resid<=0) return
        test%message='Cox projection OLS(residuals,X) failed'
        xzx=ols(dx%resid,results_x%exog)
        if (xzx%status/=0 .or. xzx%df_resid<=0) return
        n=real(results_x%nobs,dp)
        test%sigma2_x=results_x%ssr/n
        test%sigma2_z=results_z%ssr/n
        ss_err_dx=dot_product(dx%resid,dx%resid)
        ss_err_xzx=dot_product(xzx%resid,xzx%resid)
        test%sigma2_zx=test%sigma2_x+ss_err_dx/n
        test%status=5
        test%message='Cox test requires strictly positive finite error variances'
        if (.not. ieee_is_finite(test%sigma2_x) .or. .not. ieee_is_finite(test%sigma2_z) .or. &
            .not. ieee_is_finite(test%sigma2_zx)) return
        if (min(test%sigma2_x,test%sigma2_z,test%sigma2_zx)<=0.0_dp) return
        test%c01=0.5_dp*n*(log(test%sigma2_z)-log(test%sigma2_zx))
        test%v01=test%sigma2_x*ss_err_xzx/test%sigma2_zx**2
        test%message='Cox asymptotic variance is zero or nonfinite'
        if (.not. ieee_is_finite(test%v01)) return
        if (test%v01<=0.0_dp) return
        test%statistic=test%c01/sqrt(test%v01)
        test%pvalue=2.0_dp*normal_sf(abs(test%statistic))
        test%message='Cox result is nonfinite'
        if (.not. ieee_is_finite(test%statistic) .or. .not. ieee_is_finite(test%pvalue)) return
        test%distribution='normal'
        test%status=0
        test%message='OK'
    end function compare_cox_fits

    pure logical function valid_shapes(y,x,z)
        !! Both designs must have positive column count and common observation count.
        real(dp), intent(in) :: y(:)      !! response vector
        real(dp), intent(in) :: x(:,:)    !! first design
        real(dp), intent(in) :: z(:,:)    !! second design
        integer :: n
        n=size(y)
        valid_shapes = n>=3 .and. size(x,1)==n .and. size(z,1)==n .and. &
            size(x,2)>=1 .and. size(z,2)>=1 .and. n>size(x,2) .and. n>size(z,2)
    end function valid_shapes

    subroutine validate_models(rx,rz,test)
        !! Verify common observations, finite data and non-nested design spaces.
        type(regression_results), intent(in) :: rx  !! first OLS result
        type(regression_results), intent(in) :: rz  !! second OLS result
        type(nonnested_results), intent(out) :: test !! status, diagnostic on failure
        real(dp), allocatable :: xy(:),zy(:), joint(:,:)
        integer :: n,kx,kz,rank_x,rank_z,rank_union,code
        test%status=1
        test%message='Both input regressions must be successfully fitted OLS models'
        if (rx%status /= 0 .or. rz%status /= 0) return
        if (.not. allocated(rx%exog) .or. .not. allocated(rz%exog)) return
        if (.not. allocated(rx%resid) .or. .not. allocated(rz%resid)) return
        if (.not. allocated(rx%fittedvalues) .or. .not. allocated(rz%fittedvalues)) return
        n=rx%nobs
        test%nobs=n
        test%message='The two regressions must have the same number of observations'
        if (n<3 .or. rz%nobs/=n) return
        if (size(rx%exog,1)/=n .or. size(rz%exog,1)/=n) return
        if (size(rx%resid)/=n .or. size(rz%resid)/=n) return
        if (size(rx%fittedvalues)/=n .or. size(rz%fittedvalues)/=n) return
        kx=size(rx%exog,2)
        kz=size(rz%exog,2)
        test%message='The model designs must have positive columns and positive residual df'
        if (kx<1 .or. kz<1 .or. rx%df_resid<=0 .or. rz%df_resid<=0) return
        test%status=2
        test%message='Model response or regressors contain nonfinite values'
        if (.not. all(ieee_is_finite(rx%exog)) .or. .not. all(ieee_is_finite(rz%exog))) return
        if (.not. all(ieee_is_finite(rx%resid)) .or. .not. all(ieee_is_finite(rz%resid))) return
        if (.not. all(ieee_is_finite(rx%fittedvalues)) .or. .not. all(ieee_is_finite(rz%fittedvalues))) return
        xy=rx%fittedvalues+rx%resid
        zy=rz%fittedvalues+rz%resid
        test%message='Regressions must use the same dependent observations in the same order'
        if (any(abs(xy-zy)>1.0e-8_dp+1.0e-5_dp*abs(zy))) return
        allocate(joint(n,kx+kz))
        joint(:,1:kx)=rx%exog
        joint(:,kx+1:)=rz%exog
        test%status=4
        test%message='SVD could not determine the combined model design rank'
        call matrix_rank(rx%exog,rank_x,code)
        if (code/=linalg_status_success) return
        call matrix_rank(rz%exog,rank_z,code)
        if (code/=linalg_status_success) return
        call matrix_rank(joint,rank_union,code)
        if (code/=linalg_status_success) return
        test%status=3
        test%message='The model designs are nested; a non-nested comparison is required'
        if (rank_union<=max(rank_x,rank_z)) return
        test%status=0
        test%message='OK'
    end subroutine validate_models

    function compare_encompassing_arrays(y, x, z, cov_type, hac_lags, hac_correction) result(test)
        !! Bidirectional Davidson-MacKinnon encompassing tests from raw OLS designs.
        !! Neither X nor Z receives an implicit intercept; include one if desired.
        real(dp), intent(in) :: y(:)                       !! common response, shape (n)
        real(dp), intent(in) :: x(:,:)                     !! first design, shape (n,kx)
        real(dp), intent(in) :: z(:,:)                     !! second design, shape (n,kz)
        character(len=*), intent(in), optional :: cov_type !! nonrobust, HC0-HC3, HAC (default nonrobust)
        integer, intent(in), optional :: hac_lags         !! HAC Bartlett bandwidth (default 0)
        logical, intent(in), optional :: hac_correction   !! apply HAC finite-sample correction (default false)
        type(encompassing_results) :: test                !! two directional F tests and error diagnostics
        type(regression_results) :: rx, rz
        test%message='Require y(n), X(n,kx), Z(n,kz), n>max(kx,kz), kx,kz>=1'
        if (.not. valid_shapes(y,x,z)) return
        test%status=2
        test%message='Response or design contains a nonfinite value'
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(z))) return
        rx=ols(y,x)
        rz=ols(y,z)
        test=compare_encompassing_fits(rx,rz,cov_type,hac_lags,hac_correction)
    end function compare_encompassing_arrays

    function compare_encompassing_fits(results_x, results_z, cov_type, hac_lags, hac_correction) result(test)
        !! Encompassing F tests, ordered x then z as in Python's DataFrame rows.
        !! Null x: columns of Z outside span(X) have coefficients zero.
        !! Null z: columns of X outside span(Z) have coefficients zero.
        type(regression_results), intent(in) :: results_x !! fitted first OLS regression
        type(regression_results), intent(in) :: results_z !! fitted second OLS regression
        character(len=*), intent(in), optional :: cov_type !! covariance estimator, default nonrobust
        integer, intent(in), optional :: hac_lags         !! HAC Bartlett maximum lag
        logical, intent(in), optional :: hac_correction   !! HAC small-sample correction
        type(encompassing_results) :: test                !! directional F tests and status
        type(nonnested_results) :: validation
        real(dp), allocatable :: y(:)
        character(len=12) :: ct
        call validate_models(results_x,results_z,validation)
        test%status=validation%status
        test%message=validation%message
        test%nobs=validation%nobs
        if (test%status/=0) return
        ct='nonrobust'
        if (present(cov_type)) ct=trim(cov_type)
        test%cov_type=ct
        test%status=5
        test%message='Covariance type must be nonrobust, HC0, HC1, HC2, HC3, or HAC'
        select case (trim(ct))
        case ('nonrobust', 'HC0', 'HC1', 'HC2', 'HC3', 'HAC')
        case default
            return
        end select
        test%message='Invalid HAC bandwidth; require 0<=hac_lags<nobs'
        if (ct=='HAC' .and. present(hac_lags)) then
            if (hac_lags<0 .or. hac_lags>=results_x%nobs) return
        end if
        y=results_x%fittedvalues+results_x%resid
        test%x=one_encompassing(y, results_x%exog, results_z%exog, ct, &
                               hac_lags, hac_correction)
        if (test%x%status/=0) then
            test%status=test%x%status
            test%message='Null X: '//trim(test%x%message)
            return
        end if
        test%z=one_encompassing(y, results_z%exog, results_x%exog, ct, &
                               hac_lags, hac_correction)
        if (test%z%status/=0) then
            test%status=test%z%status
            test%message='Null Z: '//trim(test%z%message)
            return
        end if
        test%status=0
        test%message='OK'
    end function compare_encompassing_fits

    function one_encompassing(y, a, b, cov_type, hac_lags, hac_correction) result(test)
        !! Project B off A; augment A with independent residual-design columns.
        !! The right singular vectors span exactly the unshared B directions.
        real(dp), intent(in) :: y(:)                     !! dependent observations, n
        real(dp), intent(in) :: a(:,:)                   !! null-design matrix, n x ka
        real(dp), intent(in) :: b(:,:)                   !! rival-design matrix, n x kb
        character(len=*), intent(in) :: cov_type         !! passed to OLS covariance estimator
        integer, intent(in), optional :: hac_lags       !! HAC Bartlett bandwidth
        logical, intent(in), optional :: hac_correction !! HAC finite-sample correction
        type(encompassing_direction) :: test            !! F test for omitted rival directions
        type(regression_results) :: augmented
        type(hypothesis_results) :: joint_test
        real(dp), allocatable :: coefficients(:,:), residual(:,:), u(:,:), s(:), vt(:,:)
        real(dp), allocatable :: design(:,:), r(:,:)
        integer :: n, ka, kb, min_dim, q, j, code
        n=size(y)
        ka=size(a,2)
        kb=size(b,2)
        test%status=4
        test%message='Projection of the second design on the first did not converge'
        allocate(coefficients(ka,kb))
        call svd_lstsq(a,b,coefficients,code)
        if (code/=linalg_status_success) return
        residual=b-matmul(a,coefficients)
        min_dim=min(n,kb)
        allocate(u(n,min_dim),s(min_dim),vt(min_dim,kb))
        test%message='The projection residual SVD failed'
        call svd(residual,u,s,vt,code)
        if (code/=linalg_status_success) return
        test%status=3
        test%message='No additional columns: model designs are nested'
        if (s(1)<=0.0_dp) return
        q=count(s>real(max(n,kb),dp)*epsilon(1.0_dp)*s(1))
        if (q==0) return
        test%status=4
        test%message='Not enough observations for the encompassing augmented OLS fit'
        if (n<=ka+q) return
        allocate(design(n,ka+q),r(q,ka+q))
        design(:,1:ka)=a
        design(:,ka+1:)=matmul(residual,transpose(vt(1:q,:)))
        augmented=ols(y,design,cov_type=cov_type,hac_lags=hac_lags, &
                      hac_correction=hac_correction)
        test%message='Encompassing augmented OLS did not fit'
        if (augmented%status/=0) return
        if (augmented%df_resid<=0) return
        r=0.0_dp
        do j=1,q
            r(j,ka+j)=1.0_dp
        end do
        joint_test=augmented%f_test(r)
        test%status=6
        test%message='Encompassing Wald F test could not be computed'
        if (joint_test%status/=0) return
        test%message='F statistic or p-value is nonfinite'
        if (.not. ieee_is_finite(joint_test%statistic) .or. &
            .not. ieee_is_finite(joint_test%pvalue)) return
        test%statistic=joint_test%statistic
        test%pvalue=joint_test%pvalue
        test%df_num=joint_test%df_num
        test%df_denom=joint_test%df_denom
        test%status=0
        test%message='OK'
    end function one_encompassing

    function compare_vuong(llobs1, llobs2, nparams1, nparams2, correction, alternative) result(test)
        !! Vuong (1989) standard-normal non-nested likelihood comparison.
        !! Based on statsmodels 0.15.1 compare_vuong: observation-wise
        !! log-likelihood contrasts, sample (n-1) standard deviation.
        !! Align model likelihoods on the SAME observations and same outcome.
        !! Caller must establish that models are non-nested/appropriate;
        !! this test does not implement Vuong's distinguishability pretest.
        real(dp), intent(in) :: llobs1(:)            !! first model per-observation log likelihood, length n
        real(dp), intent(in) :: llobs2(:)            !! second model per-observation log likelihood, length n
        integer, intent(in), optional :: nparams1    !! number of first-model fitted parameters; needed for AIC/BIC
        integer, intent(in), optional :: nparams2    !! number of second-model fitted parameters; needed for AIC/BIC
        character(len=*), intent(in), optional :: correction !! 'none' (default), 'aic', or 'bic'
        character(len=*), intent(in), optional :: alternative !! 'two-sided' (default), 'larger', or 'smaller'
        type(vuong_results) :: test                 !! signed z, p-value, diagnostics and status
        real(dp), allocatable :: m(:)
        real(dp) :: mean_m, sd_m, center_scale, penalty, nreal, z
        integer :: n, k1, k2
        character(len=12) :: corr, alt

        n=size(llobs1)
        test%nobs=n
        test%message='Require two aligned loglikeobs vectors of equal length n>=2'
        if (n<2 .or. size(llobs2)/=n) return
        test%status=2
        test%message='Observation-wise log likelihoods must be finite'
        if (.not. all(ieee_is_finite(llobs1)) .or. .not. all(ieee_is_finite(llobs2))) return
        allocate(m(n))
        m=llobs1-llobs2
        if (.not. all(ieee_is_finite(m))) return

        corr='none'
        if (present(correction)) corr=trim(correction)
        alt='two-sided'
        if (present(alternative)) alt=trim(alternative)
        test%correction=corr
        test%alternative=alt
        test%status=3
        test%message='correction must be none, aic, or bic'
        select case (trim(corr))
        case ('none', 'aic', 'bic')
        case default
            return
        end select
        test%message='alternative must be two-sided, larger, or smaller'
        select case (trim(alt))
        case ('two-sided', 'larger', 'smaller')
        case default
            return
        end select
        test%message='AIC/BIC corrections require explicit nonnegative parameter counts'
        if ((corr/='none') .and. (.not. present(nparams1) .or. .not. present(nparams2))) return
        k1=0
        k2=0
        if (present(nparams1)) k1=nparams1
        if (present(nparams2)) k2=nparams2
        if (k1<0 .or. k2<0) return
        test%nparams1=k1
        test%nparams2=k2
        nreal=real(n,dp)
        penalty=0.0_dp
        select case (trim(corr))
        case ('aic')
            penalty=real(k1-k2,dp)
        case ('bic')
            penalty=0.5_dp*real(k1-k2,dp)*log(nreal)
        end select
        test%penalty=penalty

        ! Sample SD uses n-1, as in statsmodels compare_vuong (not Vuong's
        ! original n denominator). Center before squaring to reduce cancellation.
        mean_m=sum(m)/nreal
        center_scale=maxval(abs(m-mean_m))
        test%status=4
        test%message='Indistinguishable likelihood contributions: zero variance'
        if (center_scale<=0.0_dp) return
        sd_m=center_scale*sqrt(sum(((m-mean_m)/center_scale)**2)/real(n-1,dp))
        if (sd_m<=0.0_dp) return
        z=(sqrt(nreal)/sd_m)*(mean_m-penalty/nreal)
        test%status=5
        test%message='Vuong statistic is nonfinite'
        if (.not. ieee_is_finite(z)) return
        select case (trim(alt))
        case ('two-sided')
            test%pvalue=min(1.0_dp,2.0_dp*normal_sf(abs(z)))
        case ('larger')
            test%pvalue=normal_sf(z)
        case ('smaller')
            test%pvalue=normal_sf(-z)
        end select
        if (.not. ieee_is_finite(test%pvalue)) return
        test%statistic=z
        test%mean_log_ratio=mean_m
        test%sd_log_ratio=sd_m
        test%status=0
        test%message='OK'
    end function compare_vuong
end module statsmodels_nonnested
