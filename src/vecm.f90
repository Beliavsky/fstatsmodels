! SPDX-License-Identifier: MIT
! Selected Johansen cointegration and VECM functionality inspired by statsmodels.
! Numerical algorithms independently adapted from standard reduced-rank regression.
! The critical-value tables follow the BSD-licensed statsmodels coint_tables.py
! (MacKinnon-Haug-Michelis / LeSage); attribution in THIRD_PARTY_NOTICES.md.
module statsmodels_vecm
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only: ols, regression_results
    use scifort_linalg, only: symmetric_eigen_jacobi
    use scifort_normal, only: normal_ppf
    use scifort_incomplete_gamma, only: gammaincc
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    public :: johansen_results, coint_johansen, coint_rank_results, select_coint_rank
    public :: vecm_results, vecm_fit, vecm_wald_results
    public :: vecm_order_results, vecm_select_order
    public :: vecm_residual_test_results
    public :: vecm_lr_results, vecm_irf_bootstrap_results, vecm_lr_bootstrap_results
    public :: vecm_covariance_diagnostics, vecm_condition_results
    public :: vecm_restriction_diagnostics, vecm_restriction_condition_results
    public :: vecm_status_ok, vecm_status_invalid, vecm_status_not_spd
    public :: vecm_status_ill_conditioned, vecm_status_optimizer_failed
    integer, parameter :: vecm_status_ok = 0
    integer, parameter :: vecm_status_invalid = 1
    integer, parameter :: vecm_status_not_spd = 2
    integer, parameter :: vecm_status_ill_conditioned = 3
    integer, parameter :: vecm_status_optimizer_failed = 4
    real(dp), parameter :: vecm_default_min_rcond = 1.0e-12_dp

    type :: vecm_condition_results
        !! Covariance diagnostics. Scaled rcond is unit-independent (correlation).
        real(dp) :: correlation_rcond = 0.0_dp  !! reciprocal 1-norm condition number of correlation
        real(dp) :: covariance_rcond = 0.0_dp   !! reciprocal 1-norm condition number in original units
        real(dp) :: minimum_scaled_pivot = 0.0_dp !! smallest Cholesky pivot squared of correlation
        real(dp) :: threshold = vecm_default_min_rcond !! minimum acceptable scaled reciprocal condition
        integer :: status = vecm_status_invalid    !! 0 usable; 1 invalid; 2 non-SPD; 3 near singular
        character(len=160) :: message = 'Not checked'
    end type vecm_condition_results

    type :: vecm_restriction_condition_results
        !! Rank and QR pivot diagnostics of a matrix of linear restrictions.
        integer :: nconstraints = 0              !! number of restriction rows
        integer :: nparameters = 0               !! number of coefficient columns
        integer :: rank = 0                      !! numerical QR rank of row-normalized restrictions
        real(dp) :: pivot_ratio = 0.0_dp         !! min/max absolute diagonal QR pivot (NOT a true rcond)
        integer :: status = vecm_status_invalid  !! zero if independent; 3 when dependent/ill conditioned
        character(len=160) :: message = 'Not checked'
    end type vecm_restriction_condition_results

    type :: johansen_results
        real(dp), allocatable :: eig(:)                 !! canonical correlation squared, descending
        real(dp), allocatable :: evec(:,:)              !! canonical cointegrating vectors, columns
        real(dp), allocatable :: trace_stat(:)          !! trace statistics for rank <= 0,...,k-1
        real(dp), allocatable :: max_eig_stat(:)        !! max-eigenvalue statistics for rank <= r
        real(dp), allocatable :: trace_crit_vals(:,:)  !! (rank hypothesis, 90/95/99 percent)
        real(dp), allocatable :: max_eig_crit_vals(:,:)!! (rank hypothesis, 90/95/99 percent)
        integer :: nobs = 0                            !! effective sample size
        integer :: status = 1                          !! zero on success
        character(len=160) :: message = 'Not estimated'
    end type johansen_results

    type :: coint_rank_results
        integer :: rank = -1                           !! estimated cointegration rank 0..k
        integer :: status = 1                          !! zero on success
        real(dp), allocatable :: statistic(:)           !! test statistic per rank hypothesis
        real(dp), allocatable :: critical_values(:)     !! selected significance critical values
        character(len=160) :: message = 'Not selected'
    end type coint_rank_results

    type :: vecm_wald_results
        real(dp) :: statistic = 0.0_dp       !! Wald chi-square statistic
        real(dp) :: pvalue = 1.0_dp          !! chi-square survival probability
        integer :: df = 0                   !! number of linear restrictions
        integer :: status = 1               !! zero on success
        character(len=160) :: message = 'Not tested'
    end type vecm_wald_results

    type :: vecm_residual_test_results
        !! Multivariate residual portmanteau or joint normality chi-square test.
        real(dp) :: statistic = 0.0_dp       !! omnibus chi-square statistic
        real(dp) :: pvalue = 1.0_dp          !! chi-square survival probability
        real(dp) :: skew_stat = 0.0_dp       !! normality skewness contribution
        real(dp) :: kurt_stat = 0.0_dp       !! normality excess-kurtosis contribution
        real(dp) :: skew_pvalue = 1.0_dp    !! chi-square(k) survival probability
        real(dp) :: kurt_pvalue = 1.0_dp    !! chi-square(k) survival probability
        integer :: df = 0                   !! omnibus degrees of freedom
        integer :: nlags = 0                !! whiteness diagnostic lag count
        logical :: adjusted = .false.      !! small-sample portmanteau correction
        integer :: status = 1               !! zero on success
        character(len=160) :: message = 'Not tested'
    end type vecm_residual_test_results

    type :: vecm_lr_results
        !! Johansen likelihood-ratio test for beta = H * phi.
        real(dp) :: statistic = 0.0_dp         !! -2(log L_restricted - log L_unrestricted)
        real(dp) :: pvalue = 1.0_dp            !! asymptotic chi-square survival probability
        real(dp) :: llf_unrestricted = 0.0_dp  !! original VECM log likelihood
        real(dp) :: llf_restricted = 0.0_dp    !! restricted reduced-rank maximum likelihood
        real(dp), allocatable :: eig_unrestricted(:) !! leading r unrestricted squared canonical correlations
        real(dp), allocatable :: eig_restricted(:)   !! leading r restricted squared canonical correlations
        real(dp), allocatable :: beta_restricted(:,:) !! restricted normalized cointegration vectors, if calculated
        real(dp), allocatable :: alpha_restricted(:,:) !! restricted loading coefficients, if calculated
        integer :: iterations = 0                    !! selected local optimizer iterations
        integer :: total_iterations = 0              !! cumulative iterations across restart attempts
        integer :: starts_attempted = 0              !! optimizer starting points actually attempted
        integer :: starts_converged = 0              !! local optimizations meeting stopping criteria
        integer :: best_start = 0                    !! 1-based start yielding the selected likelihood
        real(dp) :: gradient_inf_norm = huge(1.0_dp) !! maximum absolute final free-coordinate gradient
        real(dp) :: restricted_correlation_rcond = 0.0_dp !! 1-norm rcond of standardized residual covariance
        real(dp) :: restricted_covariance_rcond = 0.0_dp !! 1-norm rcond in original units
        integer :: df = 0                     !! r*(h-dimension(H))
        integer :: status = 1                 !! zero on success
        character(len=160) :: message = 'Not tested'
    end type vecm_lr_results

    type :: vecm_irf_bootstrap_results
        !! Pointwise percentile confidence bands from a residual bootstrap.
        real(dp), allocatable :: point(:,:,:) !! response,shock,horizon+1
        real(dp), allocatable :: lower(:,:,:) !! lower percentile band
        real(dp), allocatable :: upper(:,:,:) !! upper percentile band
        real(dp) :: alpha = 0.05_dp           !! two-sided tail probability
        integer :: replications = 0          !! requested bootstrap fits
        integer :: successful = 0            !! successful refits
        integer :: status = 1                !! zero on success
        character(len=160) :: message = 'Not estimated'
    end type vecm_irf_bootstrap_results


    type :: vecm_lr_bootstrap_results
        !! Null-constrained residual-bootstrap likelihood-ratio calibration.
        type(vecm_lr_results) :: observed             !! original asymptotic LR result
        real(dp) :: pvalue = 1.0_dp                   !! finite-replication plus-one bootstrap p-value
        real(dp) :: critical_value = 0.0_dp           !! empirical (1-significance) quantile
        real(dp) :: critical_values(3) = 0.0_dp       !! 90,95,99 percent empirical quantiles
        real(dp) :: significance = 0.05_dp            !! requested significance level
        real(dp), allocatable :: statistics(:)        !! successful null-bootstrap LR statistics
        integer :: replications = 0                  !! requested draws
        integer :: successful = 0                    !! usable null simulations
        integer :: status = 1                        !! zero if successful
        character(len=160) :: message = 'Not tested'
    end type vecm_lr_bootstrap_results

    type :: vecm_order_results
        !! VECM lag-order selection based on unrestricted VAR(p+1) ICs.
        real(dp), allocatable :: aic(:)       !! ICs for k_ar_diff=0..maxlags
        real(dp), allocatable :: bic(:)       !! same common-sample comparison
        real(dp), allocatable :: hqic(:)      !! Hannan-Quinn IC
        real(dp), allocatable :: fpe(:)       !! final prediction error
        integer :: selected_lag = -1         !! selected number of lagged differences
        integer :: selected_aic = -1         !! AIC optimum
        integer :: selected_bic = -1         !! BIC optimum
        integer :: selected_hqic = -1        !! HQIC optimum
        integer :: selected_fpe = -1         !! FPE optimum
        integer :: successful = 0            !! number of candidate VARs fit
        integer :: status = 1                !! 0 on success
        real(dp) :: criterion_value = 0.0_dp !! requested criterion score
        character(len=160) :: message = 'Not selected'
    end type vecm_order_results

    type :: vecm_results
        real(dp), allocatable :: alpha(:,:)             !! loadings (k,r)
        real(dp), allocatable :: beta(:,:)              !! cointegrating vectors (k,r); first r rows = I
        real(dp), allocatable :: gamma(:,:,:)           !! lag coefficients (k,k,p)
        real(dp), allocatable :: constant(:)            !! unrestricted intercept (k)
        real(dp), allocatable :: constant_coint(:)      !! restricted intercept (r)
        real(dp), allocatable :: trend(:)               !! unrestricted time slope (k)
        real(dp), allocatable :: trend_coint(:)         !! restricted time slope (r)
        real(dp), allocatable :: seasonal(:,:)          !! centered seasonal effects (k,seasons-1)
        real(dp), allocatable :: stderr_seasonal(:,:)   !! seasonal effect standard errors
        real(dp), allocatable :: exog_coefs(:,:)        !! unrestricted exog coefficients (k,nexo)
        real(dp), allocatable :: exog_coint_coefs(:,:)  !! restricted exog coefficients (nexi,r)
        real(dp), allocatable :: exog(:,:)              !! historical unrestricted covariates (n,nexo)
        real(dp), allocatable :: exog_coint(:,:)        !! historical restricted covariates (n,nexi)
        real(dp), allocatable :: sigma_u(:,:)           !! ML residual covariance (k,k)
        real(dp), allocatable :: resid(:,:)             !! innovations (nobs,k)
        real(dp), allocatable :: fittedvalues(:,:)      !! predicted differences (nobs,k)
        real(dp), allocatable :: endog(:,:)             !! input observations (n,k)
        real(dp), allocatable :: stderr_alpha(:,:)      !! approximate ML SE of alpha (k,r)
        real(dp), allocatable :: stderr_beta(:,:)       !! approximate ML SE of beta (k,r)
        real(dp), allocatable :: stderr_gamma(:,:,:)    !! approximate ML SE of gamma (k,k,p)
        real(dp), allocatable :: stderr_constant(:)     !! SE of unrestricted intercept (k)
        real(dp), allocatable :: stderr_constant_coint(:) !! SE of restricted intercept (r)
        real(dp), allocatable :: stderr_trend(:)        !! SE of unrestricted trend (k)
        real(dp), allocatable :: stderr_trend_coint(:)  !! SE of restricted trend (r)
        real(dp), allocatable :: stderr_exog(:,:)       !! SE of exog_coefs (k,nexo)
        real(dp), allocatable :: stderr_exog_coint(:,:) !! SE of restricted exog coefficients (nexi,r)
        real(dp), allocatable :: tvalues_alpha(:,:)     !! asymptotic normal z-statistics (k,r)
        real(dp), allocatable :: pvalues_alpha(:,:)     !! two-sided asymptotic p-values (k,r)
        real(dp), allocatable :: tvalues_beta(:,:)      !! normalized beta entries undefined (k,r)
        real(dp), allocatable :: pvalues_beta(:,:)      !! normalized beta entries undefined (k,r)
        real(dp), allocatable :: tvalues_gamma(:,:,:)   !! asymptotic normal z-statistics (k,k,p)
        real(dp), allocatable :: pvalues_gamma(:,:,:)   !! two-sided asymptotic p-values (k,k,p)
        real(dp), allocatable :: alpha_cov_factor(:,:) !! alpha covariance factor (r,r)
        real(dp), allocatable :: short_run_cov_factor(:,:) !! inverse info, short-run regressors
        real(dp), allocatable :: short_run_params(:,:) !! (response, short-run regressor) coefficients
        real(dp), allocatable :: normalized_coint(:,:)  !! stacked cointegration vector (k+inside,r)
        real(dp), allocatable :: coint_free_cov_factor(:,:) !! covariance factor for free normalized rows
        real(dp), allocatable :: coint_column_cov_factor(:,:) !! covariance factor across cointegration columns
        real(dp) :: llf = 0.0_dp                        !! conditional Gaussian log likelihood
        real(dp) :: correlation_rcond = 0.0_dp         !! 1-norm condition estimate of residual correlation
        real(dp) :: covariance_rcond = 0.0_dp          !! 1-norm condition estimate of raw covariance
        integer :: k_ar_diff = 0                       !! lagged differences p >=0
        integer :: coint_rank = 0                      !! rank r in 0..k
        integer :: nobs = 0                           !! effective regression observations
        integer :: neqs = 0                           !! number of series
        integer :: seasons = 0                        !! seasons per cycle, 0 or >=2
        integer :: first_season = 0                   !! zero-based season at t=1
        integer :: status = 1                         !! zero on success
        character(len=4) :: deterministic = 'n'        !! n; co/ci; lo/li; combinations
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: forecast => vecm_forecast
        procedure :: var_rep => vecm_var_rep
        procedure :: irf => vecm_irf
        procedure :: forecast_cov => vecm_forecast_cov
        procedure :: forecast_interval => vecm_forecast_interval
        procedure :: wald_alpha => vecm_wald_alpha
        procedure :: wald_alpha_joint => vecm_wald_alpha_joint
        procedure :: wald_short_run => vecm_wald_short_run
        procedure :: wald_beta => vecm_wald_beta
        procedure :: wald_coint => vecm_wald_coint
        procedure :: test_whiteness => vecm_test_whiteness
        procedure :: test_normality => vecm_test_normality
        procedure :: lr_coint_space => vecm_lr_coint_space
        procedure :: lr_adjustment_space => vecm_lr_adjustment_space
        procedure :: lr_weak_exogeneity => vecm_lr_weak_exogeneity
        procedure :: lr_beta => vecm_lr_beta
        procedure :: lr_joint => vecm_lr_joint
        procedure :: lr_joint_bootstrap => vecm_lr_joint_bootstrap
        procedure :: wald_alpha_coefficients => vecm_wald_alpha_coefficients
        procedure :: lr_alpha => vecm_lr_alpha
        procedure :: lr_alpha_beta => vecm_lr_alpha_beta
        procedure :: lr_joint_linear => vecm_lr_joint_linear
        procedure :: lr_joint_linear_bootstrap => vecm_lr_joint_linear_bootstrap
        procedure :: lr_alpha_beta_bootstrap => vecm_lr_alpha_beta_bootstrap
        procedure :: lr_alpha_coefficients => vecm_lr_alpha_coefficients
        procedure :: lr_alpha_bootstrap => vecm_lr_alpha_bootstrap
        procedure :: lr_weak_exogeneity_bootstrap => vecm_lr_weak_exogeneity_bootstrap
        procedure :: lr_coint_space_bootstrap => vecm_lr_coint_space_bootstrap
        procedure :: irf_bootstrap => vecm_irf_bootstrap
    end type vecm_results

    real(dp), parameter :: trace_tables(3,12,3) = reshape([ &
        2.9762_dp, 4.1296_dp, 6.9406_dp, &
        10.4741_dp, 12.3212_dp, 16.3640_dp, &
        21.7781_dp, 24.2761_dp, 29.5147_dp, &
        37.0339_dp, 40.1749_dp, 46.5716_dp, &
        56.2839_dp, 60.0627_dp, 67.6367_dp, &
        79.5329_dp, 83.9383_dp, 92.7136_dp, &
        106.7351_dp, 111.7797_dp, 121.7375_dp, &
        137.9954_dp, 143.6691_dp, 154.7977_dp, &
        173.2292_dp, 179.5199_dp, 191.8122_dp, &
        212.4721_dp, 219.4051_dp, 232.8291_dp, &
        255.6732_dp, 263.2603_dp, 277.9962_dp, &
        302.9054_dp, 311.1288_dp, 326.9716_dp, &
        2.7055_dp, 3.8415_dp, 6.6349_dp, &
        13.4294_dp, 15.4943_dp, 19.9349_dp, &
        27.0669_dp, 29.7961_dp, 35.4628_dp, &
        44.4929_dp, 47.8545_dp, 54.6815_dp, &
        65.8202_dp, 69.8189_dp, 77.8202_dp, &
        91.1090_dp, 95.7542_dp, 104.9637_dp, &
        120.3673_dp, 125.6185_dp, 135.9825_dp, &
        153.6341_dp, 159.5290_dp, 171.0905_dp, &
        190.8714_dp, 197.3772_dp, 210.0366_dp, &
        232.1030_dp, 239.2468_dp, 253.2526_dp, &
        277.3740_dp, 285.1402_dp, 300.2821_dp, &
        326.5354_dp, 334.9795_dp, 351.2150_dp, &
        2.7055_dp, 3.8415_dp, 6.6349_dp, &
        16.1619_dp, 18.3985_dp, 23.1485_dp, &
        32.0645_dp, 35.0116_dp, 41.0815_dp, &
        51.6492_dp, 55.2459_dp, 62.5202_dp, &
        75.1027_dp, 79.3422_dp, 87.7748_dp, &
        102.4674_dp, 107.3429_dp, 116.9829_dp, &
        133.7852_dp, 139.2780_dp, 150.0778_dp, &
        169.0618_dp, 175.1584_dp, 187.1891_dp, &
        208.3582_dp, 215.1268_dp, 228.2226_dp, &
        251.6293_dp, 259.0267_dp, 273.3838_dp, &
        298.8836_dp, 306.8988_dp, 322.4264_dp, &
        350.1125_dp, 358.7190_dp, 375.3203_dp &
    ], [3,12,3])

    real(dp), parameter :: max_eig_tables(3,12,3) = reshape([ &
        2.9762_dp, 4.1296_dp, 6.9406_dp, &
        9.4748_dp, 11.2246_dp, 15.0923_dp, &
        15.7175_dp, 17.7961_dp, 22.2519_dp, &
        21.8370_dp, 24.1592_dp, 29.0609_dp, &
        27.9160_dp, 30.4428_dp, 35.7359_dp, &
        33.9271_dp, 36.6301_dp, 42.2333_dp, &
        39.9085_dp, 42.7679_dp, 48.6606_dp, &
        45.8930_dp, 48.8795_dp, 55.0335_dp, &
        51.8528_dp, 54.9629_dp, 61.3449_dp, &
        57.7954_dp, 61.0404_dp, 67.6415_dp, &
        63.7248_dp, 67.0756_dp, 73.8856_dp, &
        69.6513_dp, 73.0946_dp, 80.0937_dp, &
        2.7055_dp, 3.8415_dp, 6.6349_dp, &
        12.2971_dp, 14.2639_dp, 18.5200_dp, &
        18.8928_dp, 21.1314_dp, 25.8650_dp, &
        25.1236_dp, 27.5858_dp, 32.7172_dp, &
        31.2379_dp, 33.8777_dp, 39.3693_dp, &
        37.2786_dp, 40.0763_dp, 45.8662_dp, &
        43.2947_dp, 46.2299_dp, 52.3069_dp, &
        49.2855_dp, 52.3622_dp, 58.6634_dp, &
        55.2412_dp, 58.4332_dp, 64.9960_dp, &
        61.2041_dp, 64.5040_dp, 71.2525_dp, &
        67.1307_dp, 70.5392_dp, 77.4877_dp, &
        73.0563_dp, 76.5734_dp, 83.7105_dp, &
        2.7055_dp, 3.8415_dp, 6.6349_dp, &
        15.0006_dp, 17.1481_dp, 21.7465_dp, &
        21.8731_dp, 24.2522_dp, 29.2631_dp, &
        28.2398_dp, 30.8151_dp, 36.1930_dp, &
        34.4202_dp, 37.1646_dp, 42.8612_dp, &
        40.5244_dp, 43.4183_dp, 49.4095_dp, &
        46.5583_dp, 49.5875_dp, 55.8171_dp, &
        52.5858_dp, 55.7302_dp, 62.1741_dp, &
        58.5316_dp, 61.8051_dp, 68.5030_dp, &
        64.5292_dp, 67.9040_dp, 74.7434_dp, &
        70.4630_dp, 73.9355_dp, 81.0678_dp, &
        76.4081_dp, 79.9878_dp, 87.2395_dp &
    ], [3,12,3])

contains

    function coint_johansen(y, det_order, k_ar_diff) result(result)
        !! Johansen trace and maximum-eigenvalue cointegration tests.
        !! Matches statsmodels 0.14.6 detrending and presample conventions.
        real(dp), intent(in) :: y(:,:)           !! levels, (time, variables)
        integer, intent(in) :: det_order         !! -1: none, 0: constant, 1: linear trend
        integer, intent(in) :: k_ar_diff         !! lagged differences, >=0
        type(johansen_results) :: result         !! eigenvalues, vectors, statistics, critical values
        real(dp), allocatable :: yd(:,:), d(:,:), z(:,:), x0(:,:), x1(:,:)
        real(dp), allocatable :: r0(:,:), r1(:,:), eig(:), vec(:,:)
        integer :: n,k,p,m,i,j,t,stat_det
        logical :: ok

        result%message='Invalid Johansen model input'
        n=size(y,1)
        k=size(y,2)
        p=k_ar_diff
        if (k<1 .or. n<k+p+4 .or. p<0 .or. det_order< -1 .or. det_order>1) then
            result%message='Need k>=1, adequate observations, det_order=-1/0/1, and k_ar_diff>=0'
            return
        end if
        if (.not.all(ieee_is_finite(y))) then
            result%message='Johansen data must be finite'
            return
        end if
        m=n-p-1
        allocate(yd(n,k),d(n-1,k),z(m,k*p),x0(m,k),x1(m,k))
        yd=detrended(y,det_order)
        d=yd(2:n,:)-yd(1:n-1,:)
        do i=1,m
            t=p+i
            x0(i,:)=d(t,:)
            ! This follows statsmodels coint_johansen's historical level indexing.
            ! In particular, k_ar_diff=0 references the contemporaneous level.
            x1(i,:)=yd(i+1,:)
            do j=1,p
                z(i,(j-1)*k+1:j*k)=d(t-j,:)
            end do
        end do
        stat_det=-1
        if (det_order>=0) stat_det=0
        z=detrended(z,stat_det)
        x0=detrended(x0,stat_det)
        x1=detrended(x1,stat_det)
        call residualize(x0,z,r0,ok)
        if (.not.ok) then
            result%message='Johansen lagged-difference design is singular'
            return
        end if
        call residualize(x1,z,r1,ok)
        if (.not.ok) then
            result%message='Johansen level regression is singular'
            return
        end if
        call canonical_pairs(r0,r1,eig,vec,ok)
        if (.not.ok) then
            result%message='Johansen generalized eigenproblem failed (singular covariance)'
            return
        end if
        result%eig=eig
        result%evec=vec
        allocate(result%trace_stat(k),result%max_eig_stat(k), &
                 result%trace_crit_vals(k,3),result%max_eig_crit_vals(k,3))
        do i=1,k
            result%trace_stat(i)=-real(m,dp)*sum(log(1.0_dp-eig(i:k)))
            result%max_eig_stat(i)=-real(m,dp)*log(1.0_dp-eig(i))
            if (k<=12) then
                result%trace_crit_vals(i,:)=trace_tables(:,k-i+1,det_order+2)
                result%max_eig_crit_vals(i,:)=max_eig_tables(:,k-i+1,det_order+2)
            else
                result%trace_crit_vals(i,:)=ieee_value(0.0_dp,ieee_quiet_nan)
                result%max_eig_crit_vals(i,:)=ieee_value(0.0_dp,ieee_quiet_nan)
            end if
        end do
        result%nobs=m
        result%status=0
        result%message='OK'
    end function coint_johansen

    function select_coint_rank(y,det_order,k_ar_diff,method,signif) result(choice)
        !! Sequential Johansen rank selection using statsmodels-compatible critical values.
        real(dp), intent(in) :: y(:,:)          !! levels (time, variables)
        integer, intent(in) :: det_order        !! -1, 0 or 1
        integer, intent(in) :: k_ar_diff        !! lags of differences
        character(len=*), intent(in), optional :: method !! trace (default), maxeig
        real(dp), intent(in), optional :: signif !! one of 0.10, 0.05 (default), 0.01
        type(coint_rank_results) :: choice      !! selected rank and test statistics
        type(johansen_results) :: joh
        character(len=12) :: testname
        real(dp) :: sig
        integer :: k,j,col

        choice%message='Invalid Johansen rank selection parameters'
        k=size(y,2)
        if (k<1 .or. k>12) then
            choice%message='Critical-value tables support 1..12 variables'
            return
        end if
        testname='trace'
        if (present(method)) testname=trim(method)
        if (testname/='trace' .and. testname/='maxeig') then
            choice%message='method must be trace or maxeig'
            return
        end if
        sig=0.05_dp
        if (present(signif)) sig=signif
        col=0
        if (abs(sig-0.10_dp)<1.0e-10_dp) col=1
        if (abs(sig-0.05_dp)<1.0e-10_dp) col=2
        if (abs(sig-0.01_dp)<1.0e-10_dp) col=3
        if (col==0) then
            choice%message='signif must be 0.10, 0.05 or 0.01'
            return
        end if
        joh=coint_johansen(y,det_order,k_ar_diff)
        if (joh%status/=0) then
            choice%message=joh%message
            return
        end if
        allocate(choice%statistic(k),choice%critical_values(k))
        if (testname=='trace') then
            choice%statistic=joh%trace_stat
            choice%critical_values=joh%trace_crit_vals(:,col)
        else
            choice%statistic=joh%max_eig_stat
            choice%critical_values=joh%max_eig_crit_vals(:,col)
        end if
        choice%rank=0
        do j=1,k
            if (choice%statistic(j)<choice%critical_values(j)) exit
            choice%rank=choice%rank+1
        end do
        choice%status=0
        choice%message='OK'
    end function select_coint_rank

    function vecm_fit(y, k_ar_diff, coint_rank, deterministic, exog, exog_coint, seasons, first_season) result(fit)
        !! Gaussian reduced-rank VECM with deterministic and external terms.
        !! Delta y(t) = alpha[beta' y(t-1) + ci + li*(t-1) + exog_coint(t-1)*eta]
        !!            + sum_j gamma_j Delta y(t-j) + co + lo*t + exog(t)*C + u(t).
        real(dp), intent(in) :: y(:,:)                 !! observed levels (n_time,k)
        integer, intent(in) :: k_ar_diff               !! lagged differences >=0
        integer, intent(in) :: coint_rank              !! cointegrating rank 0..k
        character(len=*), intent(in), optional :: deterministic !! n,co,ci,lo,li or valid combinations
        real(dp), intent(in), optional :: exog(:,:)    !! unrestricted regressors at t, (n_time,nexo)
        real(dp), intent(in), optional :: exog_coint(:,:) !! restricted regressors at t-1, (n_time,nexi)
        integer, intent(in), optional :: seasons        !! 0 (default) or >=2 periods per cycle
        integer, intent(in), optional :: first_season   !! zero-based season at first observation
        type(vecm_results) :: fit                      !! fitted model and inference
        real(dp), allocatable :: z(:,:), levels(:,:), diff(:,:), r0(:,:), r1(:,:)
        real(dp), allocatable :: eig(:), vec(:,:), bfull(:,:), invnorm(:,:)
        real(dp), allocatable :: s11(:,:), s01(:,:), invb(:,:), beta_cov(:,:)
        real(dp), allocatable :: c(:,:), errterm(:,:), partial(:,:), chol(:,:)
        real(dp), allocatable :: effective(:,:), omega_inv(:,:), coint_stderr(:,:)
        real(dp), allocatable :: free_inverse(:,:), sigma_times_alpha(:,:), alpha_inverse(:,:)
        character(len=4) :: det
        integer :: n,k,p,r,m,i,j,t,h,short,inside,nexo,nexi,ci,li,co,lo,stat
        integer :: ns,nseason,first
        integer :: idx,row,eq,which
        logical :: ok, has_ci,has_li,has_co,has_lo
        real(dp) :: ld,se,nanvalue
        type(vecm_condition_results) :: covcheck

        n=size(y,1)
        k=size(y,2)
        p=k_ar_diff
        r=coint_rank
        nseason=0
        first=0
        if (present(seasons)) nseason=seasons
        if (present(first_season)) first=first_season
        if (nseason<0 .or. nseason==1 .or. first<0) then
            fit%message='seasons must be 0 or >=2, first_season >= 0'
            return
        end if
        if (nseason==0 .and. first/=0) then
            fit%message='first_season requires seasons >=2'
            return
        end if
        ns=max(0,nseason-1)
        fit%message='Invalid VECM model input'
        det='n'
        if (present(deterministic)) then
            if (len_trim(deterministic)>len(det)) then
                fit%message='Invalid deterministic specification'
                return
            end if
            det=trim(deterministic)
        end if
        select case (trim(det))
        case ('n','co','ci','lo','li','colo','coli','cilo','cili')
        case default
            fit%message='Use n, co, ci, lo, li, colo, coli, cilo, or cili'
            return
        end select
        has_ci=index(det,'ci')>0
        has_li=index(det,'li')>0
        has_co=index(det,'co')>0
        has_lo=index(det,'lo')>0
        if (k<1 .or. p<0 .or. r<0 .or. r>k .or. n<k*(p+2)+4) then
            fit%message='Need sufficient observations, lag>=0, rank in [0,k]'
            return
        end if
        if (.not.all(ieee_is_finite(y))) then
            fit%message='VECM observations must be finite'
            return
        end if
        nexo=0
        nexi=0
        if (present(exog)) then
            if (size(exog,1)/=n .or. .not.all(ieee_is_finite(exog))) then
                fit%message='exog must have n_time rows and finite values'
                return
            end if
            nexo=size(exog,2)
        end if
        if (present(exog_coint)) then
            if (size(exog_coint,1)/=n .or. .not.all(ieee_is_finite(exog_coint))) then
                fit%message='exog_coint must have n_time rows and finite values'
                return
            end if
            nexi=size(exog_coint,2)
        end if
        if (r==0 .and. (has_ci.or.has_li.or.nexi>0)) then
            fit%message='Restricted deterministics/exog require positive cointegration rank'
            return
        end if
        ci=0
        li=0
        co=0
        lo=0
        if (has_ci) ci=1
        if (has_li) li=1
        if (has_co) co=1
        if (has_lo) lo=1
        inside=ci+li+nexi
        short=co+ns+lo+nexo
        m=n-p-1
        h=k+inside
        allocate(diff(m,k),levels(m,h),z(m,k*p+short), &
                 fit%exog(n,nexo),fit%exog_coint(n,nexi))
        fit%exog=0.0_dp
        fit%exog_coint=0.0_dp
        if (present(exog)) fit%exog=exog
        if (present(exog_coint)) fit%exog_coint=exog_coint
        z=0.0_dp
        levels=0.0_dp
        do i=1,m
            t=p+i+1
            diff(i,:)=y(t,:)-y(t-1,:)
            levels(i,1:k)=y(t-1,:)
            idx=k
            if (has_ci) then
                idx=idx+1
                levels(i,idx)=1.0_dp
            end if
            if (has_li) then
                idx=idx+1
                levels(i,idx)=real(t-1,dp)
            end if
            if (nexi>0) levels(i,idx+1:idx+nexi)=fit%exog_coint(t-1,:)
            do j=1,p
                z(i,(j-1)*k+1:j*k)=y(t-j,:)-y(t-j-1,:)
            end do
            idx=k*p
            if (has_co) then
                idx=idx+1
                z(i,idx)=1.0_dp
            end if
            if (ns>0) then
                z(i,idx+1:idx+ns)=seasonal_row(t,nseason,first,.true.)
                idx=idx+ns
            end if
            if (has_lo) then
                idx=idx+1
                z(i,idx)=real(t,dp)
            end if
            if (nexo>0) z(i,idx+1:idx+nexo)=fit%exog(t,:)
        end do
        call residualize(diff,z,r0,ok)
        if (.not.ok) then
            fit%message='VECM short-run regressors are rank deficient'
            return
        end if
        call residualize(levels,z,r1,ok)
        if (.not.ok) then
            fit%message='VECM level residualization failed'
            return
        end if
        allocate(fit%alpha(k,r),fit%beta(k,r),fit%gamma(k,k,p), &
                 fit%constant(k),fit%constant_coint(r),fit%trend(k),fit%trend_coint(r), &
                 fit%seasonal(k,ns),fit%exog_coefs(k,nexo),fit%exog_coint_coefs(nexi,r), &
                 bfull(h,r),errterm(m,k),fit%normalized_coint(h,r))
        fit%alpha=0.0_dp
        fit%beta=0.0_dp
        fit%gamma=0.0_dp
        fit%constant=0.0_dp
        fit%constant_coint=0.0_dp
        fit%trend=0.0_dp
        fit%trend_coint=0.0_dp
        fit%seasonal=0.0_dp
        fit%exog_coefs=0.0_dp
        fit%exog_coint_coefs=0.0_dp
        fit%normalized_coint=0.0_dp
        errterm=0.0_dp
        if (r>0) then
            call canonical_pairs(r0,r1,eig,vec,ok)
            if (.not.ok) then
                fit%message='VECM generalized eigenproblem failed'
                return
            end if
            ! Normalize cointegrating vectors using beta(1:r,1:r)=I.
            ! Solve V_top^T * B^T = V^T with pivoted QR; avoid explicit inverse.
            call regression_coefficients(transpose(vec(:,1:r)), &
                transpose(vec(1:r,1:r)),invnorm,ok)
            if (.not.ok) then
                fit%message='VECM beta normalization is rank deficient'
                return
            end if
            bfull=transpose(invnorm)
            fit%normalized_coint=bfull
            fit%beta=bfull(1:k,:)
            idx=k
            if (has_ci) then
                idx=idx+1
                fit%constant_coint=bfull(idx,:)
            end if
            if (has_li) then
                idx=idx+1
                fit%trend_coint=bfull(idx,:)
            end if
            if (nexi>0) fit%exog_coint_coefs=bfull(idx+1:idx+nexi,:)
            s11=matmul(transpose(r1),r1)/real(m,dp)
            s01=matmul(transpose(r0),r1)/real(m,dp)
            beta_cov=matmul(transpose(bfull),matmul(s11,bfull))
            call spd_solve_scaled(beta_cov,transpose(matmul(s01,bfull)),invb,ok)
            if (.not.ok) then
                fit%message='VECM cointegrating covariance is singular'
                return
            end if
            fit%alpha=transpose(invb)
            errterm=matmul(matmul(levels,bfull),transpose(fit%alpha))
        end if
        partial=diff-errterm
        call regression_coefficients(partial,z,c,ok)
        if (.not.ok) then
            fit%message='VECM short-run coefficient estimation failed'
            return
        end if
        do j=1,p
            fit%gamma(:,:,j)=transpose(c((j-1)*k+1:j*k,:))
        end do
        idx=k*p
        if (has_co) then
            idx=idx+1
            fit%constant=c(idx,:)
        end if
        if (ns>0) then
            fit%seasonal=transpose(c(idx+1:idx+ns,:))
            idx=idx+ns
        end if
        if (has_lo) then
            idx=idx+1
            fit%trend=c(idx,:)
        end if
        if (nexo>0) fit%exog_coefs=transpose(c(idx+1:idx+nexo,:))
        fit%fittedvalues=errterm+matmul(z,c)
        fit%resid=diff-fit%fittedvalues
        fit%sigma_u=matmul(transpose(fit%resid),fit%resid)/real(m,dp)
        covcheck=vecm_covariance_diagnostics(fit%sigma_u)
        fit%correlation_rcond=covcheck%correlation_rcond
        fit%covariance_rcond=covcheck%covariance_rcond
        if (covcheck%status/=vecm_status_ok) then
            fit%status=covcheck%status
            fit%message='VECM innovation covariance: '//trim(covcheck%message)
            return
        end if
        allocate(chol(k,k))
        call cholesky_lower_local(fit%sigma_u,chol,ok)
        if (.not.ok) then
            fit%status=vecm_status_not_spd
            fit%message='VECM residual covariance must be positive definite'
            return
        end if
        ld=0.0_dp
        do j=1,k
            ld=ld+2.0_dp*log(chol(j,j))
        end do
        fit%llf=-0.5_dp*real(m,dp)*(real(k,dp)*(1.0_dp+log(2.0_dp*pi))+ld)

        ! Asymptotic ML covariance: inverse of the fitted reduced-rank
        ! regressor cross-product, Kronecker-multiplied by Sigma_u.
        allocate(fit%stderr_alpha(k,r),fit%stderr_beta(k,r),fit%stderr_gamma(k,k,p), &
                 fit%stderr_constant(k),fit%stderr_constant_coint(r), &
                 fit%stderr_trend(k),fit%stderr_trend_coint(r),fit%stderr_seasonal(k,ns), &
                 fit%stderr_exog(k,nexo),fit%stderr_exog_coint(nexi,r), &
                 fit%alpha_cov_factor(r,r), &
                 fit%tvalues_alpha(k,r),fit%pvalues_alpha(k,r), &
                 fit%tvalues_beta(k,r),fit%pvalues_beta(k,r), &
                 fit%tvalues_gamma(k,k,p),fit%pvalues_gamma(k,k,p))
        fit%stderr_alpha=0.0_dp
        fit%stderr_beta=0.0_dp
        fit%stderr_gamma=0.0_dp
        fit%stderr_constant=0.0_dp
        fit%stderr_constant_coint=0.0_dp
        fit%stderr_trend=0.0_dp
        fit%stderr_trend_coint=0.0_dp
        fit%stderr_seasonal=0.0_dp
        fit%stderr_exog=0.0_dp
        fit%stderr_exog_coint=0.0_dp
        fit%alpha_cov_factor=0.0_dp
        nanvalue=ieee_value(0.0_dp,ieee_quiet_nan)
        fit%tvalues_alpha=nanvalue
        fit%pvalues_alpha=nanvalue
        fit%tvalues_beta=nanvalue
        fit%pvalues_beta=nanvalue
        fit%tvalues_gamma=nanvalue
        fit%pvalues_gamma=nanvalue
        if (r+size(z,2)>0) then
            allocate(effective(m,r+size(z,2)))
            if (r>0) effective(:,1:r)=matmul(levels,bfull)
            if (size(z,2)>0) effective(:,r+1:)=z
            ! Form (X^T X)^-1 from a pivoted QR factorization of X.
            ! Unlike inverting X^T X directly, QR does not square the
            ! condition number during factorization.
            call regression_gram_inverse_qr(effective,omega_inv,ok)
            if (.not.ok) then
                fit%message='VECM parameter covariance is singular'
                return
            end if
            if (r>0) fit%alpha_cov_factor=omega_inv(1:r,1:r)
            fit%short_run_cov_factor=omega_inv(r+1:,r+1:)
            fit%short_run_params=transpose(c)
            do j=1,r
                do eq=1,k
                    se=sqrt(max(0.0_dp,fit%sigma_u(eq,eq)*omega_inv(j,j)))
                    fit%stderr_alpha(eq,j)=se
                    if (se>0.0_dp) then
                        fit%tvalues_alpha(eq,j)=fit%alpha(eq,j)/se
                        fit%pvalues_alpha(eq,j)=erfc(abs(fit%tvalues_alpha(eq,j))/sqrt(2.0_dp))
                    end if
                end do
            end do
            do j=1,p
                do row=1,k
                    which=r+(j-1)*k+row
                    do eq=1,k
                        se=sqrt(max(0.0_dp,fit%sigma_u(eq,eq)*omega_inv(which,which)))
                        fit%stderr_gamma(eq,row,j)=se
                        if (se>0.0_dp) then
                            fit%tvalues_gamma(eq,row,j)=fit%gamma(eq,row,j)/se
                            fit%pvalues_gamma(eq,row,j)=erfc(abs(fit%tvalues_gamma(eq,row,j))/sqrt(2.0_dp))
                        end if
                    end do
                end do
            end do
            idx=r+k*p
            if (has_co) then
                idx=idx+1
                do eq=1,k
                    fit%stderr_constant(eq)=sqrt(max(0.0_dp,fit%sigma_u(eq,eq)*omega_inv(idx,idx)))
                end do
            end if
            do row=1,ns
                idx=idx+1
                do eq=1,k
                    fit%stderr_seasonal(eq,row)=sqrt(max(0.0_dp, &
                        fit%sigma_u(eq,eq)*omega_inv(idx,idx)))
                end do
            end do
            if (has_lo) then
                idx=idx+1
                do eq=1,k
                    fit%stderr_trend(eq)=sqrt(max(0.0_dp,fit%sigma_u(eq,eq)*omega_inv(idx,idx)))
                end do
            end if
            do row=1,nexo
                idx=idx+1
                do eq=1,k
                    fit%stderr_exog(eq,row)=sqrt(max(0.0_dp,fit%sigma_u(eq,eq)*omega_inv(idx,idx)))
                end do
            end do
        end if
        if (r>0 .and. h>r) then
            call regression_gram_inverse_qr(r1(:,r+1:h),free_inverse,ok)
            if (.not.ok) then
                fit%message='VECM beta covariance is singular'
                return
            end if
            call spd_solve_scaled(fit%sigma_u,fit%alpha,sigma_times_alpha,ok)
            if (.not.ok) then
                fit%message='VECM innovation covariance solve failed'
                return
            end if
            call spd_inverse_scaled(matmul(transpose(fit%alpha), &
                sigma_times_alpha),alpha_inverse,ok)
            if (.not.ok) then
                fit%message='VECM beta information is singular'
                return
            end if
            fit%coint_free_cov_factor=free_inverse
            fit%coint_column_cov_factor=alpha_inverse
            allocate(coint_stderr(h,r))
            coint_stderr=0.0_dp
            do j=1,r
                do row=r+1,h
                    coint_stderr(row,j)=sqrt(max(0.0_dp, &
                        free_inverse(row-r,row-r)*alpha_inverse(j,j)))
                end do
            end do
            fit%stderr_beta=coint_stderr(1:k,:)
            idx=k
            if (has_ci) then
                idx=idx+1
                fit%stderr_constant_coint=coint_stderr(idx,:)
            end if
            if (has_li) then
                idx=idx+1
                fit%stderr_trend_coint=coint_stderr(idx,:)
            end if
            if (nexi>0) fit%stderr_exog_coint=coint_stderr(idx+1:idx+nexi,:)
            do j=1,r
                do row=r+1,k
                    se=fit%stderr_beta(row,j)
                    if (se>0.0_dp) then
                        fit%tvalues_beta(row,j)=fit%beta(row,j)/se
                        fit%pvalues_beta(row,j)=erfc(abs(fit%tvalues_beta(row,j))/sqrt(2.0_dp))
                    end if
                end do
            end do
        end if
        fit%nobs=m
        fit%neqs=k
        fit%k_ar_diff=p
        fit%coint_rank=r
        fit%deterministic=det
        fit%seasons=nseason
        fit%first_season=first
        fit%endog=y
        fit%status=0
        fit%message='OK'
    end function vecm_fit

    function vecm_forecast(self,steps,exog_future,exog_coint_future) result(pred)
        !! Conditional mean of future levels using future exogenous values when fitted.
        class(vecm_results), intent(in) :: self     !! fitted VECM
        integer, intent(in) :: steps                !! horizons >=0
        real(dp), intent(in), optional :: exog_future(:,:) !! new unrestricted values (steps,nexo)
        real(dp), intent(in), optional :: exog_coint_future(:,:) !! new restricted values (steps-1,nexi)
        real(dp), allocatable :: pred(:,:)           !! levels (steps,k); 0 x 0 on invalid input
        real(dp), allocatable :: history(:,:), dy(:), coint(:)
        integer :: n,k,p,r,h,j,t,nexo,nexi
        if (self%status/=0 .or. steps<0) then
            allocate(pred(0,0))
            return
        end if
        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        r=self%coint_rank
        nexo=size(self%exog,2)
        nexi=size(self%exog_coint,2)
        if (steps>0 .and. nexo>0) then
            if (.not.present(exog_future)) then
                allocate(pred(0,0))
                return
            end if
            if (size(exog_future,1)<steps .or. size(exog_future,2)/=nexo) then
                allocate(pred(0,0))
                return
            end if
            if (.not.all(ieee_is_finite(exog_future))) then
                allocate(pred(0,0))
                return
            end if
        end if
        if (steps>0 .and. nexi>0) then
            if (.not.present(exog_coint_future)) then
                allocate(pred(0,0))
                return
            end if
            if (size(exog_coint_future,1)<steps-1 .or. size(exog_coint_future,2)/=nexi) then
                allocate(pred(0,0))
                return
            end if
            if (.not.all(ieee_is_finite(exog_coint_future))) then
                allocate(pred(0,0))
                return
            end if
        end if
        allocate(pred(steps,k),history(n+steps,k),dy(k),coint(r))
        history(1:n,:)=self%endog
        do h=1,steps
            t=n+h
            dy=self%constant+self%trend*real(t,dp)
            if (self%seasons>0) dy=dy+matmul(self%seasonal, &
                seasonal_row(t,self%seasons,self%first_season,.true.))
            if (nexo>0) dy=dy+matmul(self%exog_coefs,exog_future(h,:))
            if (r>0) then
                coint=matmul(transpose(self%beta),history(t-1,:)) &
                    +self%constant_coint+self%trend_coint*real(t-1,dp)
                if (nexi>0) then
                    if (h==1) then
                        coint=coint+matmul(transpose(self%exog_coint_coefs),self%exog_coint(n,:))
                    else
                        coint=coint+matmul(transpose(self%exog_coint_coefs),exog_coint_future(h-1,:))
                    end if
                end if
                dy=dy+matmul(self%alpha,coint)
            end if
            do j=1,p
                dy=dy+matmul(self%gamma(:,:,j),history(t-j,:)-history(t-j-1,:))
            end do
            history(t,:)=history(t-1,:)+dy
            pred(h,:)=history(t,:)
        end do
    end function vecm_forecast

    function vecm_wald_alpha(self,equation,restrictions,q) result(test)
        !! Asymptotic Wald chi-square test R*alpha(equation,:) = q.
        class(vecm_results), intent(in) :: self !! fitted VECM
        integer, intent(in) :: equation          !! response column index (1..k)
        real(dp), intent(in) :: restrictions(:,:) !! restrictions (df,coint_rank)
        real(dp), intent(in), optional :: q(:)    !! restriction constants (df), zero if omitted
        type(vecm_wald_results) :: test           !! statistic, degrees of freedom and p-value
        real(dp), allocatable :: cov(:,:),diff(:)
        integer :: nr
        logical :: ok
        test%message='Invalid alpha Wald test'
        nr=size(restrictions,1)
        if (self%status/=0 .or. equation<1 .or. equation>self%neqs &
            .or. self%coint_rank<1 .or. nr<1 .or. nr>self%coint_rank &
            .or. size(restrictions,2)/=self%coint_rank) return
        if (.not.all(ieee_is_finite(restrictions))) return
        if (present(q)) then
            if (size(q)/=nr) return
            if (.not.all(ieee_is_finite(q))) return
        end if
        diff=matmul(restrictions,self%alpha(equation,:))
        if (present(q)) diff=diff-q
        cov=self%sigma_u(equation,equation)*matmul(restrictions, &
            matmul(self%alpha_cov_factor,transpose(restrictions)))
        call spd_quadratic_form(cov,diff,test%statistic,ok)
        if (.not.ok) then
            test%message='Alpha restriction covariance is singular or not positive definite'
            return
        end if
        test%df=nr
        test%pvalue=gammaincc(real(nr,dp)/2.0_dp,test%statistic/2.0_dp)
        test%status=0
        test%message='OK'
    end function vecm_wald_alpha

    pure function seasonal_row(t,periods,first,centered) result(row)
        !! Row of seasonal indicators; omit the final season. t is one-based.
        integer, intent(in) :: t                 !! absolute sample time index
        integer, intent(in) :: periods           !! cycle length >=2
        integer, intent(in) :: first             !! zero-based season at t=1
        logical, intent(in) :: centered          !! subtract 1/periods if true
        real(dp) :: row(periods-1)              !! centered / raw seasonal indicators
        integer :: j,phase
        row=0.0_dp
        if (centered) row=-1.0_dp/real(periods,dp)
        phase=modulo(first+t-1,periods)
        do j=1,periods-1
            if (phase==j-1) row(j)=row(j)+1.0_dp
        end do
    end function seasonal_row

    function vecm_select_order(y,maxlags,ic,deterministic,seasons,exog,exog_coint) result(choice)
        !! Match statsmodels VECM lag selection: unrestricted VAR(p) for p=1..maxlags+1.
        !! All candidate regressions have the same sample, starting after maxlags+1.
        !! Python statsmodels fits an intercept in these auxiliary VARs by default,
        !! and adds deterministic/exog columns (possibly another constant).
        real(dp), intent(in) :: y(:,:)               !! level observations (time,variables)
        integer, intent(in) :: maxlags               !! max candidate lagged differences >=0
        character(len=*), intent(in), optional :: ic !! aic(default), bic, hqic, or fpe
        character(len=*), intent(in), optional :: deterministic !! VECM det specification
        integer, intent(in), optional :: seasons     !! 0 or >=2, uncentered selection dummies
        real(dp), intent(in), optional :: exog(:,:)   !! unrestricted regressors (n,nexo)
        real(dp), intent(in), optional :: exog_coint(:,:) !! restricted regressors (n,nexi)
        type(vecm_order_results) :: choice          !! per-order criterion arrays and selections
        type(regression_results) :: reg
        real(dp), allocatable :: z(:,:),resid(:,:),sigma(:,:),chol(:,:)
        integer :: n,k,m,ns,nexo,nexi,nseason,p,d,i,t,j,idx,ncol,kreg,detc,dett,first
        real(dp) :: ld, score
        logical :: ok
        character(len=4) :: det
        character(len=8) :: criterion
        n=size(y,1)
        k=size(y,2)
        nseason=0
        if (present(seasons)) nseason=seasons
        criterion='aic'
        if (present(ic)) criterion=trim(ic)
        det='n'
        if (present(deterministic)) then
            if (len_trim(deterministic)>len(det)) then
                choice%message='Invalid deterministic specification'
                return
            end if
            det=trim(deterministic)
        end if
        select case(trim(det))
        case('n','co','ci','lo','li','colo','coli','cilo','cili')
        case default
            choice%message='Invalid deterministic specification'
            return
        end select
        select case(trim(criterion))
        case('aic','bic','hqic','fpe')
        case default
            choice%message='ic must be aic, bic, hqic or fpe'
            return
        end select
        if (k<1 .or. maxlags<0 .or. nseason<0 .or. nseason==1 .or. &
            n<=maxlags+k*(maxlags+1)+4) then
            choice%message='Invalid sample size, order range or seasonal period'
            return
        end if
        if (.not.all(ieee_is_finite(y))) then
            choice%message='Observations must be finite'
            return
        end if
        nexo=0
        nexi=0
        if (present(exog)) then
            if (size(exog,1)/=n .or. .not.all(ieee_is_finite(exog))) then
                choice%message='Invalid unrestricted exogenous matrix'
                return
            end if
            nexo=size(exog,2)
        end if
        if (present(exog_coint)) then
            if (size(exog_coint,1)/=n .or. .not.all(ieee_is_finite(exog_coint))) then
                choice%message='Invalid restricted exogenous matrix'
                return
            end if
            nexi=size(exog_coint,2)
        end if
        detc=0
        dett=0
        if (index(det,'ci')>0 .or. index(det,'co')>0) detc=1
        if (index(det,'li')>0 .or. index(det,'lo')>0) dett=1
        ns=max(0,nseason-1)
        m=n-maxlags-1
        ncol=1+detc+dett+nexi+ns+nexo
        allocate(chol(k,k))
        allocate(choice%aic(0:maxlags),choice%bic(0:maxlags), &
                 choice%hqic(0:maxlags),choice%fpe(0:maxlags))
        choice%aic=huge(1.0_dp)
        choice%bic=huge(1.0_dp)
        choice%hqic=huge(1.0_dp)
        choice%fpe=huge(1.0_dp)
        do d=0,maxlags
            p=d+1
            kreg=ncol+k*p
            if (m<=kreg) cycle
            allocate(z(m,kreg),resid(m,k),sigma(k,k))
            z=0.0_dp
            do i=1,m
                t=maxlags+1+i
                z(i,1)=1.0_dp     ! auxiliary VAR has a constant by default
                idx=1
                if (detc>0) then
                    idx=idx+1
                    z(i,idx)=1.0_dp
                end if
                if (dett>0) then
                    idx=idx+1
                    z(i,idx)=real(t,dp)
                end if
                if (nexi>0) then
                    z(i,idx+1:idx+nexi)=exog_coint(t,:)
                    idx=idx+nexi
                end if
                if (ns>0) then
                    z(i,idx+1:idx+ns)=seasonal_row(t,nseason,0,.false.)
                    idx=idx+ns
                end if
                if (nexo>0) then
                    z(i,idx+1:idx+nexo)=exog(t,:)
                    idx=idx+nexo
                end if
                do j=1,p
                    z(i,ncol+(j-1)*k+1:ncol+j*k)=y(t-j,:)
                end do
            end do
            ok=.true.
            do j=1,k
                reg=ols(y(maxlags+2:n,j),z)
                if (reg%status/=0) then
                    ok=.false.
                    exit
                end if
                resid(:,j)=reg%resid
            end do
            if (ok) then
                sigma=matmul(transpose(resid),resid)/real(m,dp)
                call cholesky_lower_local(sigma,chol,ok)
            end if
            if (ok) then
                ld=0.0_dp
                do j=1,k
                    ld=ld+2.0_dp*log(chol(j,j))
                end do
                choice%aic(d)=ld+2.0_dp*real(kreg*k,dp)/real(m,dp)
                choice%bic(d)=ld+log(real(m,dp))*real(kreg*k,dp)/real(m,dp)
                choice%hqic(d)=ld+2.0_dp*log(log(real(m,dp)))*real(kreg*k,dp)/real(m,dp)
                choice%fpe(d)=((real(m+kreg,dp)/real(m-kreg,dp))**k)*exp(ld)
                choice%successful=choice%successful+1
            end if
            deallocate(z,resid,sigma)
        end do
        if (choice%successful==0) then
            choice%message='No auxiliary VAR fit succeeded'
            return
        end if
        choice%selected_aic=minloc(choice%aic,dim=1)-1
        choice%selected_bic=minloc(choice%bic,dim=1)-1
        choice%selected_hqic=minloc(choice%hqic,dim=1)-1
        choice%selected_fpe=minloc(choice%fpe,dim=1)-1
        select case(trim(criterion))
        case('aic')
            choice%selected_lag=choice%selected_aic
            choice%criterion_value=choice%aic(choice%selected_lag)
        case('bic')
            choice%selected_lag=choice%selected_bic
            choice%criterion_value=choice%bic(choice%selected_lag)
        case('hqic')
            choice%selected_lag=choice%selected_hqic
            choice%criterion_value=choice%hqic(choice%selected_lag)
        case('fpe')
            choice%selected_lag=choice%selected_fpe
            choice%criterion_value=choice%fpe(choice%selected_lag)
        end select
        choice%message='OK'
        choice%status=0
    end function vecm_select_order

    function vecm_wald_alpha_joint(self,restrictions,q) result(test)
        !! Joint cross-equation Wald R*vec(alpha)=q, vec uses column-major order.
        class(vecm_results), intent(in) :: self       !! fitted VECM
        real(dp), intent(in) :: restrictions(:,:)     !! (nr,neqs*coint_rank)
        real(dp), intent(in), optional :: q(:)        !! restriction constants (nr)
        type(vecm_wald_results) :: test               !! Wald result
        real(dp), allocatable :: cov(:,:),a_cov(:,:),delta(:)
        integer :: nr,k,r,i,j,l,m
        logical :: ok
        test%message='Invalid joint alpha Wald restrictions'
        k=self%neqs
        r=self%coint_rank
        nr=size(restrictions,1)
        if (self%status/=0 .or. nr<1 .or. nr>k*r .or. r<1) return
        if (size(restrictions,2)/=k*r) return
        if (.not.all(ieee_is_finite(restrictions))) return
        if (present(q)) then
            if (size(q)/=nr) return
            if (.not.all(ieee_is_finite(q))) return
        end if
        allocate(a_cov(k*r,k*r))
        do i=1,r
            do j=1,r
                a_cov((i-1)*k+1:i*k,(j-1)*k+1:j*k)= &
                    self%alpha_cov_factor(i,j)*self%sigma_u
            end do
        end do
        cov=matmul(restrictions,matmul(a_cov,transpose(restrictions)))
        delta=matmul(restrictions,reshape(self%alpha,[k*r]))
        if (present(q)) delta=delta-q
        call spd_quadratic_form(cov,delta,test%statistic,ok)
        if (.not.ok) then
            test%message='Singular alpha restriction covariance'
            return
        end if
        test%df=nr
        test%pvalue=gammaincc(real(nr,dp)/2.0_dp,test%statistic/2.0_dp)
        test%status=0
        test%message='OK'
    end function vecm_wald_alpha_joint

    function vecm_wald_short_run(self,restrictions,q) result(test)
        !! Joint Wald over vec(short_run_params) (eq fastest, regressor slowest).
        !! Parameter order: gamma lag-major/predictor, co, season, lo, exog.
        class(vecm_results), intent(in) :: self      !! fitted VECM
        real(dp), intent(in) :: restrictions(:,:)    !! (nr,neqs*nshort)
        real(dp), intent(in), optional :: q(:)       !! restrictions target (nr)
        type(vecm_wald_results) :: test              !! Wald statistic/df/p-value
        real(dp), allocatable :: joint(:,:),rcov(:,:),diff(:)
        integer :: k,ns,nr,i,j
        logical :: ok
        test%message='Invalid short-run Wald restrictions'
        if (self%status/=0) return
        if (.not.allocated(self%short_run_params)) return
        k=self%neqs
        ns=size(self%short_run_params,2)
        nr=size(restrictions,1)
        if (nr<1 .or. nr>k*ns .or. ns<1 .or. size(restrictions,2)/=k*ns) return
        if (.not.all(ieee_is_finite(restrictions))) return
        if (present(q)) then
            if (size(q)/=nr) return
            if (.not.all(ieee_is_finite(q))) return
        end if
        allocate(joint(k*ns,k*ns))
        do i=1,ns
            do j=1,ns
                joint((i-1)*k+1:i*k,(j-1)*k+1:j*k)= &
                    self%short_run_cov_factor(i,j)*self%sigma_u
            end do
        end do
        rcov=matmul(restrictions,matmul(joint,transpose(restrictions)))
        diff=matmul(restrictions,reshape(self%short_run_params,[k*ns]))
        if (present(q)) diff=diff-q
        call spd_quadratic_form(rcov,diff,test%statistic,ok)
        if (.not.ok) then
            test%message='Singular short-run restriction covariance'
            return
        end if
        test%df=nr
        test%pvalue=gammaincc(real(nr,dp)/2.0_dp,test%statistic/2.0_dp)
        test%status=0
        test%message='OK'
    end function vecm_wald_short_run

    function vecm_wald_coint(self,restrictions,q) result(test)
        !! Wald test R*vec(B_free)=q over freely estimated normalized
        !! cointegration-vector entries. B_free = normalized_coint(r+1:h,:)
        !! and vec follows Fortran column-major order. The r-by-r top block
        !! is constrained to the identity and is NOT estimated.
        !! This is a large-sample Wald test, not a Johansen LR restriction test.
        class(vecm_results), intent(in) :: self        !! fitted VECM model
        real(dp), intent(in) :: restrictions(:,:)     !! linear restrictions (n_restrictions,n_free*r)
        real(dp), intent(in), optional :: q(:)        !! null targets, default zero
        type(vecm_wald_results) :: test               !! chi-square statistic, df and p-value
        real(dp), allocatable :: vcov(:,:), rcov(:,:), delta(:)
        integer :: r,nfree,nr,i,j
        logical :: ok
        test%message='Invalid normalized cointegration restrictions'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        if (.not.allocated(self%coint_free_cov_factor)) return
        if (.not.allocated(self%coint_column_cov_factor)) return
        r=self%coint_rank
        nfree=size(self%normalized_coint,1)-r
        nr=size(restrictions,1)
        if (nfree<1 .or. nr<1 .or. nr>nfree*r) return
        if (size(restrictions,2)/=nfree*r) return
        if (.not.all(ieee_is_finite(restrictions))) return
        if (present(q)) then
            if (size(q)/=nr) return
            if (.not.all(ieee_is_finite(q))) return
        end if
        allocate(vcov(nfree*r,nfree*r))
        do i=1,r
            do j=1,r
                vcov((i-1)*nfree+1:i*nfree,(j-1)*nfree+1:j*nfree)= &
                    self%coint_column_cov_factor(i,j)*self%coint_free_cov_factor
            end do
        end do
        rcov=matmul(restrictions,matmul(vcov,transpose(restrictions)))
        delta=matmul(restrictions,reshape(self%normalized_coint(r+1:,:),[nfree*r]))
        if (present(q)) delta=delta-q
        call spd_quadratic_form(rcov,delta,test%statistic,ok)
        if (.not.ok) then
            test%message='Cointegration restriction covariance is singular'
            return
        end if
        test%df=nr
        test%pvalue=gammaincc(real(nr,dp)*0.5_dp,test%statistic*0.5_dp)
        test%status=0
        test%message='OK'
    end function vecm_wald_coint

    function vecm_wald_beta(self,restrictions,q) result(test)
        !! Wald restrictions on free *level-series* beta entries only.
        !! In each cointegrating column, the free beta rows are r+1:k;
        !! normalized rows 1:r are fixed, and optional restricted intercepts,
        !! trends and exogenous beta rows are omitted from this interface.
        class(vecm_results), intent(in) :: self        !! fitted VECM model
        real(dp), intent(in) :: restrictions(:,:)     !! (n_restrictions,(neqs-r)*r)
        real(dp), intent(in), optional :: q(:)        !! null target, default 0
        type(vecm_wald_results) :: test               !! joint Wald result
        real(dp), allocatable :: expanded(:,:)
        integer :: r,nfree,nlevel,nr,j
        test%message='Invalid free beta restrictions'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        r=self%coint_rank
        nlevel=self%neqs-r
        nfree=size(self%normalized_coint,1)-r
        nr=size(restrictions,1)
        if (nlevel<1 .or. nr<1 .or. size(restrictions,2)/=nlevel*r) return
        allocate(expanded(nr,nfree*r))
        expanded=0.0_dp
        do j=1,r
            expanded(:,(j-1)*nfree+1:(j-1)*nfree+nlevel)= &
                restrictions(:,(j-1)*nlevel+1:j*nlevel)
        end do
        if (present(q)) then
            test=self%wald_coint(expanded,q)
        else
            test=self%wald_coint(expanded)
        end if
    end function vecm_wald_beta

    function vecm_test_whiteness(self,nlags,adjusted) result(test)
        !! Scale-stable Lütkepohl multivariate portmanteau statistic.
        !! With Sigma = D * L * L^T * D and lag covariance C_h, the trace
        !! tr(C_h^T Sigma^-1 C_h Sigma^-1) is the squared Frobenius norm
        !! of L^-1 (D^-1 C_h D^-1) L^-T. No covariance inverse is formed.
        class(vecm_results), intent(in) :: self       !! fitted VECM
        integer, intent(in) :: nlags                  !! positive residual lag count
        logical, intent(in), optional :: adjusted     !! n^2/(n-lag) correction
        type(vecm_residual_test_results) :: test      !! portmanteau result
        real(dp), allocatable :: demeaned(:,:),corr(:,:),chol(:,:),scales(:)
        real(dp), allocatable :: covlag(:,:),scaledlag(:,:),partial(:,:),whitened_t(:,:)
        real(dp) :: q,accum
        integer :: n,k,lag,i,j
        logical :: ok,small_sample
        type(vecm_condition_results) :: condition
        test%message='Invalid VECM residual whiteness test'
        if (self%status/=0 .or. .not.allocated(self%resid)) return
        n=self%nobs
        k=self%neqs
        if (n<3 .or. k<1 .or. nlags<1 .or. nlags>=n) return
        if (size(self%resid,1)/=n .or. size(self%resid,2)/=k) return
        if (.not.allocated(self%sigma_u)) return
        if (size(self%sigma_u,1)/=k .or. size(self%sigma_u,2)/=k) return
        test%df=k*k*(nlags-self%k_ar_diff)-k*self%coint_rank
        if (test%df<=0) then
            test%message='Require enough whiteness lags for positive degrees of freedom'
            return
        end if
        small_sample=.false.
        if (present(adjusted)) small_sample=adjusted
        condition=vecm_covariance_diagnostics(self%sigma_u)
        if (condition%status/=vecm_status_ok) then
            test%message='VECM whiteness covariance: '//trim(condition%message)
            return
        end if
        allocate(demeaned(n,k),scales(k),corr(k,k),chol(k,k))
        demeaned=self%resid-spread(sum(self%resid,dim=1)/real(n,dp),dim=1,ncopies=n)
        do i=1,k
            scales(i)=sqrt(self%sigma_u(i,i))
        end do
        do j=1,k
            do i=1,k
                corr(i,j)=(self%sigma_u(i,j)/scales(i))/scales(j)
            end do
        end do
        corr=0.5_dp*(corr+transpose(corr))
        call cholesky_lower_local(corr,chol,ok)
        if (.not.ok) then
            test%message='VECM whiteness covariance Cholesky failed'
            return
        end if
        accum=0.0_dp
        do lag=1,nlags
            covlag=matmul(transpose(demeaned(lag+1:n,:)),demeaned(1:n-lag,:))/real(n,dp)
            allocate(scaledlag(k,k))
            do j=1,k
                do i=1,k
                    scaledlag(i,j)=(covlag(i,j)/scales(i))/scales(j)
                end do
            end do
            if (.not.all(ieee_is_finite(scaledlag))) then
                test%message='Nonfinite scaled residual lag covariance'
                return
            end if
            call solve_lower_triangular(chol,scaledlag,partial,ok)
            if (.not.ok) then
                test%message='Failed to whiten VECM lag covariance'
                return
            end if
            call solve_lower_triangular(chol,transpose(partial),whitened_t,ok)
            if (.not.ok) then
                test%message='Failed to whiten VECM lag covariance'
                return
            end if
            q=sum(whitened_t**2)
            if (.not.ieee_is_finite(q)) then
                test%message='Nonfinite whitened VECM lag covariance'
                return
            end if
            if (small_sample) q=q/real(n-lag,dp)
            accum=accum+q
            deallocate(scaledlag)
        end do
        if (small_sample) then
            test%statistic=max(0.0_dp,real(n,dp)**2*accum)
        else
            test%statistic=max(0.0_dp,real(n,dp)*accum)
        end if
        if (.not.ieee_is_finite(test%statistic)) then
            test%message='Nonfinite whiteness test statistic'
            return
        end if
        test%pvalue=gammaincc(real(test%df,dp)*0.5_dp,test%statistic*0.5_dp)
        test%adjusted=small_sample
        test%nlags=nlags
        test%status=0
        test%message='OK'
    end function vecm_test_whiteness

    function vecm_test_normality(self) result(test)
        !! Multivariate Jarque-Bera test of centered, Cholesky-whitened
        !! residuals. Standardize the columns before forming covariance so
        !! positive unit changes do not destabilize the Cholesky factor.
        class(vecm_results), intent(in) :: self       !! fitted VECM
        type(vecm_residual_test_results) :: test      !! normality components
        real(dp), allocatable :: demeaned(:,:),corr(:,:),chol(:,:),standardized(:,:)
        real(dp), allocatable :: whitened(:,:),scales(:)
        real(dp) :: skew,kurt
        integer :: n,k,j
        logical :: ok
        type(vecm_condition_results) :: condition
        test%message='Invalid VECM residual normality test'
        if (self%status/=0 .or. .not.allocated(self%resid)) return
        n=self%nobs
        k=self%neqs
        if (n<4 .or. k<1) return
        if (size(self%resid,1)/=n .or. size(self%resid,2)/=k) return
        allocate(demeaned(n,k),corr(k,k),chol(k,k),standardized(n,k),scales(k))
        demeaned=self%resid-spread(sum(self%resid,dim=1)/real(n,dp),dim=1,ncopies=n)
        do j=1,k
            scales(j)=norm2(demeaned(:,j))/sqrt(real(n,dp))
            if (.not.ieee_is_finite(scales(j)) .or. scales(j)<=tiny(1.0_dp)) then
                test%message='Degenerate centered VECM residual variance'
                return
            end if
            standardized(:,j)=demeaned(:,j)/scales(j)
        end do
        corr=matmul(transpose(standardized),standardized)/real(n,dp)
        condition=vecm_covariance_diagnostics(corr)
        if (condition%status/=vecm_status_ok) then
            test%message='VECM normality covariance: '//trim(condition%message)
            return
        end if
        call cholesky_lower_local(corr,chol,ok)
        if (.not.ok) then
            test%message='Singular standardized VECM residual covariance'
            return
        end if
        call solve_lower_triangular(chol,transpose(standardized),whitened,ok)
        if (.not.ok) then
            test%message='VECM residual whitening failed'
            return
        end if
        standardized=transpose(whitened)
        do j=1,k
            skew=sum(standardized(:,j)**3)/real(n,dp)
            kurt=sum(standardized(:,j)**4)/real(n,dp)-3.0_dp
            test%skew_stat=test%skew_stat+real(n,dp)*skew**2/6.0_dp
            test%kurt_stat=test%kurt_stat+real(n,dp)*kurt**2/24.0_dp
        end do
        test%statistic=test%skew_stat+test%kurt_stat
        test%df=2*k
        test%skew_pvalue=gammaincc(real(k,dp)*0.5_dp,test%skew_stat*0.5_dp)
        test%kurt_pvalue=gammaincc(real(k,dp)*0.5_dp,test%kurt_stat*0.5_dp)
        test%pvalue=gammaincc(real(k,dp),test%statistic*0.5_dp)
        test%status=0
        test%message='OK'
    end function vecm_test_normality

    function vecm_lr_coint_space(self,hspace) result(test)
        !! Likelihood-ratio test of a common linear cointegration subspace.
        !! H0: the columns of stacked beta lie in col(H), so beta=H*phi.
        !! The stacked dimensions include any restricted intercept, trend, exog.
        !! df = rank*(size(stacked_beta,1)-size(H,2)); regular chi-square
        !! asymptotics require a valid full-column-rank H and an interior model.
        class(vecm_results), intent(in) :: self          !! unrestricted fitted VECM
        real(dp), intent(in) :: hspace(:,:)             !! allowed basis (k+inside,mh)
        type(vecm_lr_results) :: test                   !! likelihood ratio, df, p-value
        real(dp), allocatable :: diff(:,:),levels(:,:),z(:,:),r0(:,:),r1(:,:)
        real(dp), allocatable :: eig0(:),eig1(:),vec0(:,:),vec1(:,:)
        integer :: n,k,p,r,m,h,mh,ns,ci,li,co,lo,nexo,nexi,short
        integer :: i,t,j,idx,inside
        logical :: ok,has_ci,has_li,has_co,has_lo
        type(vecm_restriction_condition_results) :: basis_condition
        real(dp) :: ratio,stat
        test%message='Invalid cointegration-space restriction'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        h=size(self%normalized_coint,1)
        mh=size(hspace,2)
        r=self%coint_rank
        if (size(hspace,1)/=h .or. mh<r .or. mh>=h) return
        if (.not.all(ieee_is_finite(hspace))) return
        basis_condition=vecm_restriction_diagnostics(transpose(hspace))
        if (basis_condition%status/=vecm_status_ok) then
            test%message='Cointegration-space basis H is rank deficient or ill-conditioned'
            test%status=basis_condition%status
            return
        end if
        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        m=self%nobs
        ns=max(0,self%seasons-1)
        has_ci=index(self%deterministic,'ci')>0
        has_li=index(self%deterministic,'li')>0
        has_co=index(self%deterministic,'co')>0
        has_lo=index(self%deterministic,'lo')>0
        ci=0
        li=0
        co=0
        lo=0
        if (has_ci) ci=1
        if (has_li) li=1
        if (has_co) co=1
        if (has_lo) lo=1
        nexo=size(self%exog,2)
        nexi=size(self%exog_coint,2)
        inside=ci+li+nexi
        short=co+ns+lo+nexo
        if (h/=k+inside .or. m/=n-p-1) return
        allocate(diff(m,k),levels(m,h),z(m,k*p+short))
        z=0.0_dp
        levels=0.0_dp
        do i=1,m
            t=p+i+1
            diff(i,:)=self%endog(t,:)-self%endog(t-1,:)
            levels(i,1:k)=self%endog(t-1,:)
            idx=k
            if (has_ci) then
                idx=idx+1
                levels(i,idx)=1.0_dp
            end if
            if (has_li) then
                idx=idx+1
                levels(i,idx)=real(t-1,dp)
            end if
            if (nexi>0) levels(i,idx+1:idx+nexi)=self%exog_coint(t-1,:)
            do j=1,p
                z(i,(j-1)*k+1:j*k)=self%endog(t-j,:)-self%endog(t-j-1,:)
            end do
            idx=k*p
            if (has_co) then
                idx=idx+1
                z(i,idx)=1.0_dp
            end if
            if (ns>0) then
                z(i,idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                idx=idx+ns
            end if
            if (has_lo) then
                idx=idx+1
                z(i,idx)=real(t,dp)
            end if
            if (nexo>0) z(i,idx+1:idx+nexo)=self%exog(t,:)
        end do
        call residualize(diff,z,r0,ok)
        if (.not.ok) then
            test%message='Failed to residualize the dependent variables'
            return
        end if
        call residualize(levels,z,r1,ok)
        if (.not.ok) then
            test%message='Failed to residualize the cointegration variables'
            return
        end if
        call canonical_pairs(r0,r1,eig0,vec0,ok)
        if (.not.ok) then
            test%message='Unrestricted reduced-rank eigenproblem failed'
            return
        end if
        call canonical_pairs(r0,matmul(r1,hspace),eig1,vec1,ok)
        if (.not.ok) then
            test%message='Restricted subspace is rank deficient or singular'
            return
        end if
        stat=0.0_dp
        do j=1,r
            ratio=(1.0_dp-eig1(j))/(1.0_dp-eig0(j))
            if (ratio<=0.0_dp .or. .not.ieee_is_finite(ratio)) return
            stat=stat+log(ratio)
        end do
        ! A negative statistic larger than roundoff indicates a numerical failure.
        stat=real(m,dp)*stat
        if (stat< -1.0e-6_dp) then
            test%message='Restricted likelihood unexpectedly exceeds unrestricted likelihood'
            return
        end if
        test%statistic=max(0.0_dp,stat)
        test%df=r*(h-mh)
        test%pvalue=gammaincc(0.5_dp*real(test%df,dp),0.5_dp*test%statistic)
        test%llf_unrestricted=self%llf
        test%llf_restricted=self%llf-0.5_dp*test%statistic
        test%eig_unrestricted=eig0(1:r)
        test%eig_restricted=eig1(1:r)
        test%status=0
        test%message='OK'
    end function vecm_lr_coint_space


    function vecm_lr_coint_space_bootstrap(self, hspace, replications, significance, seed) result(boot)
        !! Residual-bootstrap calibration of a Johansen cointegration-space LR test.
        !! Simulate under H0 (not under the unrestricted VECM); hold the initial
        !! p+1 observations and all deterministic/exogenous paths fixed.
        !! The empirical p-value uses (1+#(T_b>=T_obs))/(1+#successful draws).
        class(vecm_results), intent(in) :: self          !! unrestricted fitted VECM
        real(dp), intent(in) :: hspace(:,:)             !! H0: beta_full=H*phi, dimensions (k+inside, s)
        integer, intent(in) :: replications             !! requested null draws, from 10 to 10000
        real(dp), intent(in), optional :: significance !! significance in (0,1), default .05
        integer, intent(in), optional :: seed           !! local Park-Miller RNG seed, default 12345
        type(vecm_lr_bootstrap_results) :: boot         !! test and bootstrap calibration
        type(vecm_results) :: refit
        type(vecm_lr_results) :: lr
        real(dp), allocatable :: diff(:,:), levels(:,:), z(:,:), r0(:,:), r1(:,:)
        real(dp), allocatable :: eig(:), vec(:,:), beta_null(:,:), design(:,:), coeff(:,:)
        real(dp), allocatable :: restricted_resid(:,:), centered(:,:), load(:,:), short_coef(:,:)
        real(dp), allocatable :: sim(:,:), level_row(:), short_row(:), dy(:), sorted(:)
        real(dp), allocatable :: storage(:)
        integer :: n,k,p,r,h,m,nshort,inside,ns,ne,ni,idx,t,j,b,dj,nok,exceed
        integer(int64) :: rng,seed_value
        logical :: ci,li,co,lo,ok
        real(dp) :: level

        boot%message='Invalid cointegration LR bootstrap inputs'
        if (self%status/=0 .or. replications<10 .or. replications>10000) return
        boot%observed=self%lr_coint_space(hspace)
        if (boot%observed%status/=0) then
            boot%message=boot%observed%message
            return
        end if
        level=0.05_dp
        if (present(significance)) level=significance
        if (.not.ieee_is_finite(level)) return
        if (level<=0.0_dp .or. level>=1.0_dp) return
        boot%significance=level
        boot%replications=replications
        seed_value=12345_int64
        if (present(seed)) seed_value=int(seed,int64)
        rng=modulo(seed_value,2147483646_int64)+1_int64

        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        r=self%coint_rank
        m=self%nobs
        h=size(hspace,1)
        ns=max(0,self%seasons-1)
        ne=size(self%exog,2)
        ni=size(self%exog_coint,2)
        ci=index(self%deterministic,'ci')>0
        li=index(self%deterministic,'li')>0
        co=index(self%deterministic,'co')>0
        lo=index(self%deterministic,'lo')>0
        inside=0
        if (ci) inside=inside+1
        if (li) inside=inside+1
        inside=inside+ni
        nshort=k*p+ns+ne
        if (co) nshort=nshort+1
        if (lo) nshort=nshort+1
        if (h/=k+inside .or. m/=n-p-1 .or. r<1) return
        allocate(diff(m,k),levels(m,h),z(m,nshort), &
                 sim(n,k),level_row(h),short_row(nshort),dy(k))
        z=0.0_dp
        levels=0.0_dp
        do j=1,m
            t=p+j+1
            diff(j,:)=self%endog(t,:)-self%endog(t-1,:)
            levels(j,1:k)=self%endog(t-1,:)
            idx=k
            if (ci) then
                idx=idx+1
                levels(j,idx)=1.0_dp
            end if
            if (li) then
                idx=idx+1
                levels(j,idx)=real(t-1,dp)
            end if
            if (ni>0) levels(j,idx+1:idx+ni)=self%exog_coint(t-1,:)
            do b=1,p
                z(j,(b-1)*k+1:b*k)=self%endog(t-b,:)-self%endog(t-b-1,:)
            end do
            idx=k*p
            if (co) then
                idx=idx+1
                z(j,idx)=1.0_dp
            end if
            if (ns>0) then
                z(j,idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                idx=idx+ns
            end if
            if (lo) then
                idx=idx+1
                z(j,idx)=real(t,dp)
            end if
            if (ne>0) z(j,idx+1:idx+ne)=self%exog(t,:)
        end do
        call residualize(diff,z,r0,ok)
        if (.not.ok) then
            boot%message='Failed to residualize differenced observations'
            return
        end if
        call residualize(levels,z,r1,ok)
        if (.not.ok) then
            boot%message='Failed to residualize lagged levels'
            return
        end if
        call canonical_pairs(r0,matmul(r1,hspace),eig,vec,ok)
        if (.not.ok) then
            boot%message='Failed to estimate restricted cointegration vectors'
            return
        end if
        beta_null=matmul(hspace,vec(:,1:r))
        allocate(design(m,r+nshort))
        design(:,1:r)=matmul(levels,beta_null)
        if (nshort>0) design(:,r+1:)=z
        call regression_coefficients(diff,design,coeff,ok)
        if (.not.ok) then
            boot%message='Restricted VECM regressors are singular'
            return
        end if
        load=transpose(coeff(1:r,:))
        short_coef=transpose(coeff(r+1:,:))
        restricted_resid=diff-matmul(design,coeff)
        centered=restricted_resid-spread(sum(restricted_resid,dim=1)/real(m,dp),dim=1,ncopies=m)
        allocate(storage(replications),sorted(replications))
        nok=0
        exceed=0
        do b=1,replications
            sim(1:p+1,:)=self%endog(1:p+1,:)
            do t=p+2,n
                rng=modulo(48271_int64*rng,2147483647_int64)
                dj=1+int(modulo(rng,int(m,int64)))
                level_row(1:k)=sim(t-1,:)
                idx=k
                if (ci) then
                    idx=idx+1
                    level_row(idx)=1.0_dp
                end if
                if (li) then
                    idx=idx+1
                    level_row(idx)=real(t-1,dp)
                end if
                if (ni>0) level_row(idx+1:idx+ni)=self%exog_coint(t-1,:)
                do j=1,p
                    short_row((j-1)*k+1:j*k)=sim(t-j,:)-sim(t-j-1,:)
                end do
                idx=k*p
                if (co) then
                    idx=idx+1
                    short_row(idx)=1.0_dp
                end if
                if (ns>0) then
                    short_row(idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                    idx=idx+ns
                end if
                if (lo) then
                    idx=idx+1
                    short_row(idx)=real(t,dp)
                end if
                if (ne>0) short_row(idx+1:idx+ne)=self%exog(t,:)
                dy=matmul(load,matmul(transpose(beta_null),level_row))+matmul(short_coef,short_row)
                sim(t,:)=sim(t-1,:)+dy+centered(dj,:)
            end do
            if (.not.all(ieee_is_finite(sim))) cycle
            refit=vecm_fit(sim,p,r,deterministic=trim(self%deterministic), &
                exog=self%exog,exog_coint=self%exog_coint, &
                seasons=self%seasons,first_season=self%first_season)
            if (refit%status/=0) cycle
            lr=refit%lr_coint_space(hspace)
            if (lr%status/=0) cycle
            if (.not.ieee_is_finite(lr%statistic)) cycle
            nok=nok+1
            storage(nok)=lr%statistic
            if (lr%statistic>=boot%observed%statistic) exceed=exceed+1
        end do
        boot%successful=nok
        if (nok<max(5,(replications+1)/2)) then
            boot%message='Fewer than half the restricted bootstrap fits succeeded'
            return
        end if
        boot%statistics=storage(1:nok)
        boot%pvalue=real(exceed+1,dp)/real(nok+1,dp)
        sorted(1:nok)=storage(1:nok)
        call sort_ascending(sorted(1:nok))
        boot%critical_values=[empirical_quantile(sorted(1:nok),0.9_dp), &
            empirical_quantile(sorted(1:nok),0.95_dp),empirical_quantile(sorted(1:nok),0.99_dp)]
        boot%critical_value=empirical_quantile(sorted(1:nok),1.0_dp-level)
        boot%status=0
        boot%message='OK'
    end function vecm_lr_coint_space_bootstrap

    function vecm_irf_bootstrap(self,periods,replications,alpha,orth,seed) result(band)
        !! Resample centered innovations, simulate levels under the fitted VECM,
        !! refit every replicate, and take pointwise percentile IRF quantiles.
        !! The initial p+1 level observations and exogenous paths are conditioned on.
        !! This is a residual bootstrap, NOT statsmodels' Gaussian MC IRF bands.
        class(vecm_results), intent(in) :: self           !! fitted VECM
        integer, intent(in) :: periods                    !! maximum IRF horizon, >=0
        integer, intent(in) :: replications               !! requested bootstrap draws, >=10
        real(dp), intent(in), optional :: alpha           !! tail probability in (0,1)
        logical, intent(in), optional :: orth             !! Cholesky IRFs when true
        integer, intent(in), optional :: seed             !! reproducible local RNG seed, default 12345
        type(vecm_irf_bootstrap_results) :: band          !! point and percentile bands
        type(vecm_results) :: refit
        real(dp), allocatable :: centered(:,:),sim(:,:),samples(:,:,:,:)
        real(dp), allocatable :: shock(:),dy(:),coint(:),imp(:,:,:),sorted(:)
        integer :: n,k,p,r,ne,ni,b,t,j,nok,dj,i,h,ni_boot
        integer(int64) :: rng,seed_value
        real(dp) :: tail
        logical :: cholesky_irfs
        band%message='Invalid VECM bootstrap input'
        if (self%status/=0) return
        if (periods<0 .or. replications<10 .or. replications>10000) return
        if (.not.allocated(self%resid)) return
        tail=0.05_dp
        if (present(alpha)) tail=alpha
        if (.not.ieee_is_finite(tail) .or. tail<=0.0_dp .or. tail>=1.0_dp) return
        cholesky_irfs=.false.
        if (present(orth)) cholesky_irfs=orth
        seed_value=12345_int64
        if (present(seed)) seed_value=int(seed,int64)
        rng=modulo(seed_value,2147483646_int64)+1_int64
        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        r=self%coint_rank
        ne=size(self%exog,2)
        ni=size(self%exog_coint,2)
        ni_boot=self%nobs
        allocate(centered(ni_boot,k),sim(n,k),shock(k),dy(k),coint(r))
        allocate(samples(k,k,periods+1,replications),sorted(replications))
        centered=self%resid-spread(sum(self%resid,dim=1)/real(ni_boot,dp),dim=1,ncopies=ni_boot)
        band%point=self%irf(periods,orth=cholesky_irfs)
        if (size(band%point,1)/=k) return
        nok=0
        do b=1,replications
            sim(1:p+1,:)=self%endog(1:p+1,:)
            do t=p+2,n
                rng=modulo(48271_int64*rng,2147483647_int64)
                dj=1+int(modulo(rng,int(ni_boot,int64)))
                shock=centered(dj,:)
                dy=self%constant+self%trend*real(t,dp)
                if (self%seasons>0) dy=dy+matmul(self%seasonal, &
                    seasonal_row(t,self%seasons,self%first_season,.true.))
                if (ne>0) dy=dy+matmul(self%exog_coefs,self%exog(t,:))
                if (r>0) then
                    coint=matmul(transpose(self%beta),sim(t-1,:))+self%constant_coint+ &
                        self%trend_coint*real(t-1,dp)
                    if (ni>0) coint=coint+matmul(transpose(self%exog_coint_coefs),self%exog_coint(t-1,:))
                    dy=dy+matmul(self%alpha,coint)
                end if
                do j=1,p
                    dy=dy+matmul(self%gamma(:,:,j),sim(t-j,:)-sim(t-j-1,:))
                end do
                sim(t,:)=sim(t-1,:)+dy+shock
            end do
            refit=vecm_fit(sim,self%k_ar_diff,self%coint_rank, &
                deterministic=trim(self%deterministic),exog=self%exog, &
                exog_coint=self%exog_coint,seasons=self%seasons,first_season=self%first_season)
            if (refit%status/=0) cycle
            imp=refit%irf(periods,orth=cholesky_irfs)
            if (.not.all(ieee_is_finite(imp))) cycle
            nok=nok+1
            samples(:,:,:,nok)=imp
        end do
        band%replications=replications
        band%successful=nok
        if (nok<max(5,(replications+1)/2)) then
            band%message='Fewer than half the bootstrap VECM refits succeeded'
            return
        end if
        allocate(band%lower(k,k,periods+1),band%upper(k,k,periods+1))
        do h=1,periods+1
            do j=1,k
                do i=1,k
                    sorted(1:nok)=samples(i,j,h,1:nok)
                    call sort_ascending(sorted(1:nok))
                    band%lower(i,j,h)=empirical_quantile(sorted(1:nok),0.5_dp*tail)
                    band%upper(i,j,h)=empirical_quantile(sorted(1:nok),1.0_dp-0.5_dp*tail)
                end do
            end do
        end do
        band%alpha=tail
        band%status=0
        band%message='OK'
    end function vecm_irf_bootstrap

    subroutine sort_ascending(a)
        !! Simple deterministic insertion sort for bootstrap replication quantiles.
        real(dp), intent(inout) :: a(:)            !! values, sorted in place
        real(dp) :: value
        integer :: i,j
        do i=2,size(a)
            value=a(i)
            j=i-1
            do while(j>=1)
                if (a(j)<=value) exit
                a(j+1)=a(j)
                j=j-1
            end do
            a(j+1)=value
        end do
    end subroutine sort_ascending

    pure function empirical_quantile(a,prob) result(q)
        !! NumPy's default linear percentile interpolation, assuming sorted input.
        real(dp), intent(in) :: a(:)               !! sorted observations
        real(dp), intent(in) :: prob               !! quantile in [0,1]
        real(dp) :: q                              !! interpolated quantile
        real(dp) :: rank,frac
        integer :: i,n
        n=size(a)
        rank=1.0_dp+real(n-1,dp)*prob
        i=max(1,min(n,int(floor(rank))))
        frac=rank-real(i,dp)
        if (i==n) then
            q=a(n)
        else
            q=(1.0_dp-frac)*a(i)+frac*a(i+1)
        end if
    end function empirical_quantile

    function vecm_var_rep(self) result(a)
        !! Convert VECM to level VAR(k_ar_diff+1) autoregressive matrices.
        class(vecm_results), intent(in) :: self !! fitted VECM model
        real(dp), allocatable :: a(:,:,:)       !! (response,predictor,lag)
        integer :: k,p,i,j
        if (self%status/=0) then
            allocate(a(0,0,0))
            return
        end if
        k=self%neqs
        p=self%k_ar_diff
        allocate(a(k,k,p+1))
        a=0.0_dp
        a(:,:,1)=matmul(self%alpha,transpose(self%beta))
        do i=1,k
            a(i,i,1)=a(i,i,1)+1.0_dp
        end do
        if (p>=1) then
            a(:,:,1)=a(:,:,1)+self%gamma(:,:,1)
            do j=2,p
                a(:,:,j)=self%gamma(:,:,j)-self%gamma(:,:,j-1)
            end do
            a(:,:,p+1)=-self%gamma(:,:,p)
        end if
    end function vecm_var_rep

    function vecm_irf(self,periods,orth) result(psi)
        !! MA representation for horizons 0..periods; last index h+1 denotes horizon h.
        class(vecm_results), intent(in) :: self !! fitted VECM model
        integer, intent(in) :: periods          !! nonnegative maximum horizon
        logical, intent(in), optional :: orth   !! Cholesky orthogonalization, default false
        real(dp), allocatable :: psi(:,:,:)      !! IRF (response, shock, horizon+1)
        real(dp), allocatable :: a(:,:,:),chol(:,:)
        integer :: k,p,h,j,i
        logical :: ok
        if (self%status/=0 .or. periods<0) then
            allocate(psi(0,0,0))
            return
        end if
        k=self%neqs
        p=self%k_ar_diff+1
        allocate(psi(k,k,periods+1))
        psi=0.0_dp
        do i=1,k
            psi(i,i,1)=1.0_dp
        end do
        a=self%var_rep()
        do h=1,periods
            do j=1,min(p,h)
                psi(:,:,h+1)=psi(:,:,h+1)+matmul(a(:,:,j),psi(:,:,h-j+1))
            end do
        end do
        if (present(orth)) then
            if (orth) then
                allocate(chol(k,k))
                call cholesky_lower_local(self%sigma_u,chol,ok)
                if (.not.ok) then
                    psi=0.0_dp
                    return
                end if
                do h=1,periods+1
                    psi(:,:,h)=matmul(psi(:,:,h),chol)
                end do
            end if
        end if
    end function vecm_irf

    function vecm_forecast_cov(self,steps) result(cov)
        !! Fixed-parameter level forecast covariance (horizon 1..steps).
        class(vecm_results), intent(in) :: self !! fitted VECM
        integer, intent(in) :: steps            !! forecast horizons >=0
        real(dp), allocatable :: cov(:,:,:)      !! (response,response,horizon)
        real(dp), allocatable :: psi(:,:,:)
        integer :: k,h
        if (self%status/=0 .or. steps<0) then
            allocate(cov(0,0,0))
            return
        end if
        k=self%neqs
        allocate(cov(k,k,steps))
        cov=0.0_dp
        psi=self%irf(max(0,steps-1))
        do h=1,steps
            if (h>1) cov(:,:,h)=cov(:,:,h-1)
            cov(:,:,h)=cov(:,:,h)+matmul(psi(:,:,h), &
                matmul(self%sigma_u,transpose(psi(:,:,h))))
        end do
    end function vecm_forecast_cov

    function vecm_forecast_interval(self,steps,alpha,exog_future,exog_coint_future) result(bounds)
        !! Marginal Gaussian prediction intervals, ignoring parameter uncertainty.
        class(vecm_results), intent(in) :: self !! fitted VECM
        integer, intent(in) :: steps            !! forecast horizons >=0
        real(dp), intent(in), optional :: alpha !! two-sided tail probability, default 0.05
        real(dp), intent(in), optional :: exog_future(:,:) !! future unrestricted exog (steps,nexo)
        real(dp), intent(in), optional :: exog_coint_future(:,:) !! future restricted exog (steps-1,nexi)
        real(dp), allocatable :: bounds(:,:,:)   !! (horizon,response, lower=1/upper=2)
        real(dp), allocatable :: means(:,:),cov(:,:,:)
        real(dp) :: tail,zval,se
        integer :: k,h,i
        if (self%status/=0 .or. steps<0) then
            allocate(bounds(0,0,0))
            return
        end if
        tail=0.05_dp
        if (present(alpha)) tail=alpha
        if (tail<=0.0_dp .or. tail>=1.0_dp) then
            allocate(bounds(0,0,0))
            return
        end if
        means=self%forecast(steps,exog_future,exog_coint_future)
        if (size(means,1)/=steps) then
            allocate(bounds(0,0,0))
            return
        end if
        cov=self%forecast_cov(steps)
        k=self%neqs
        allocate(bounds(steps,k,2))
        zval=normal_ppf(1.0_dp-tail/2.0_dp)
        do h=1,steps
            do i=1,k
                se=sqrt(max(0.0_dp,cov(i,i,h)))
                bounds(h,i,1)=means(h,i)-zval*se
                bounds(h,i,2)=means(h,i)+zval*se
            end do
        end do
    end function vecm_forecast_interval

    function detrended(y,order) result(out)
        !! Remove deterministic polynomial of order -1, 0 or 1 from each column.
        real(dp), intent(in) :: y(:,:)  !! observations as rows
        integer, intent(in) :: order   !! -1 none; 0 constant; 1 linear trend
        real(dp), allocatable :: out(:,:)
        real(dp), allocatable :: t(:)
        real(dp) :: denom, avg, slope
        integer :: n,k,i,j
        n=size(y,1)
        k=size(y,2)
        allocate(out(n,k))
        out=y
        if (order<0 .or. n==0) return
        if (order==0) then
            do j=1,k
                out(:,j)=y(:,j)-sum(y(:,j))/real(n,dp)
            end do
            return
        end if
        allocate(t(n))
        do i=1,n
            t(i)=real(2*i-n-1,dp)/real(max(n-1,1),dp)
        end do
        denom=dot_product(t,t)
        do j=1,k
            avg=sum(y(:,j))/real(n,dp)
            slope=0.0_dp
            if (denom>0.0_dp) slope=dot_product(t,y(:,j))/denom
            out(:,j)=y(:,j)-avg-slope*t
        end do
    end function detrended

    subroutine regression_qr_factor(z,qr,tau,piv,scales,ok,rank)
        !! Column-equilibrated Householder QR with column pivoting.
        !! z(:,piv(j))/scales(piv(j)) = Q * R(:,j) in pivoted order.
        !! The lower triangle of qr stores Householder reflector tails.
        !! Refuse deficient columns; never silently compute a truncated fit.
        real(dp), intent(in) :: z(:,:)              !! design matrix (n,p)
        real(dp), allocatable, intent(out) :: qr(:,:) !! compact pivoted QR, (n,p)
        real(dp), allocatable, intent(out) :: tau(:)  !! reflector coefficients (p)
        integer, allocatable, intent(out) :: piv(:)   !! original columns in pivoted order
        real(dp), allocatable, intent(out) :: scales(:) !! original column L2 norms
        logical, intent(out) :: ok                 !! true for numerically full column rank
        integer, optional, intent(out) :: rank    !! detected numerical QR rank (0..p)
        real(dp), allocatable :: tmp(:)
        real(dp) :: largest, cnorm, xnorm, alpha, first, proj, tolerance
        integer :: n,p,j,k,jmax,item
        n=size(z,1)
        p=size(z,2)
        ok=.false.
        if (present(rank)) rank=0
        if (n<p .or. n<1 .or. .not.all(ieee_is_finite(z))) return
        allocate(qr(n,p),tau(p),piv(p),scales(p),tmp(n))
        tau=0.0_dp
        do j=1,p
            piv(j)=j
            scales(j)=norm2(z(:,j))
            if (.not.ieee_is_finite(scales(j))) return
            if (scales(j)<=tiny(1.0_dp)) return
            qr(:,j)=z(:,j)/scales(j)
        end do
        ! Relative rank tolerance, after scaling every column to unit norm.
        tolerance=32.0_dp*epsilon(1.0_dp)*real(max(n,p),dp)
        do k=1,p
            if (present(rank)) rank=k-1
            largest=-1.0_dp
            jmax=k
            do j=k,p
                cnorm=norm2(qr(k:n,j))
                if (cnorm>largest) then
                    largest=cnorm
                    jmax=j
                end if
            end do
            if (largest<=tolerance .or. .not.ieee_is_finite(largest)) return
            if (jmax/=k) then
                tmp=qr(:,k)
                qr(:,k)=qr(:,jmax)
                qr(:,jmax)=tmp
                item=piv(k)
                piv(k)=piv(jmax)
                piv(jmax)=item
            end if
            xnorm=norm2(qr(k:n,k))
            alpha=-sign(xnorm,qr(k,k))
            first=qr(k,k)-alpha
            if (abs(first)<=tiny(1.0_dp)) return
            tau(k)=(alpha-qr(k,k))/alpha
            qr(k+1:n,k)=qr(k+1:n,k)/first
            qr(k,k)=alpha
            do j=k+1,p
                proj=tau(k)*(qr(k,j)+dot_product(qr(k+1:n,k),qr(k+1:n,j)))
                qr(k,j)=qr(k,j)-proj
                qr(k+1:n,j)=qr(k+1:n,j)-proj*qr(k+1:n,k)
            end do
        end do
        if (present(rank)) rank=p
        ok=.true.
    end subroutine regression_qr_factor

    subroutine regression_coefficients(y,z,b,ok)
        !! Multivariate least squares via scaled, column-pivoted Householder QR.
        !! No normal equations or explicit inverse are formed.
        real(dp), intent(in) :: y(:,:)             !! response matrix (n,k)
        real(dp), intent(in) :: z(:,:)             !! regressors (n,p)
        real(dp), allocatable, intent(out) :: b(:,:) !! coefficients (p,k), original column order
        logical, intent(out) :: ok
        real(dp), allocatable :: qr(:,:),tau(:),scales(:),qy(:,:),x(:,:)
        integer, allocatable :: piv(:)
        real(dp) :: proj
        integer :: n,p,k,i,j,eq
        n=size(z,1)
        p=size(z,2)
        k=size(y,2)
        ok=.false.
        if (size(y,1)/=n .or. .not.all(ieee_is_finite(y))) return
        allocate(b(p,k))
        b=0.0_dp
        if (p==0) then
            ok=.true.
            return
        end if
        call regression_qr_factor(z,qr,tau,piv,scales,ok)
        if (.not.ok) return
        qy=y
        do j=1,p
            do eq=1,k
                proj=tau(j)*(qy(j,eq)+dot_product(qr(j+1:n,j),qy(j+1:n,eq)))
                qy(j,eq)=qy(j,eq)-proj
                qy(j+1:n,eq)=qy(j+1:n,eq)-proj*qr(j+1:n,j)
            end do
        end do
        allocate(x(p,k))
        x=0.0_dp
        do eq=1,k
            do i=p,1,-1
                x(i,eq)=(qy(i,eq)-dot_product(qr(i,i+1:p),x(i+1:p,eq)))/qr(i,i)
            end do
        end do
        do j=1,p
            b(piv(j),:)=x(j,:)/scales(piv(j))
        end do
        ok=all(ieee_is_finite(b))
    end subroutine regression_coefficients

    subroutine regression_gram_inverse_qr(z,inverse,ok)
        !! Inverse of X^T X obtained from scaled pivoted QR, not the Gram matrix.
        !! For full rank X=P R with equilibrated columns, inverse=R^-1 R^-T
        !! transformed back to the original column ordering and scales.
        real(dp), intent(in) :: z(:,:)                     !! (n,p) full rank design
        real(dp), allocatable, intent(out) :: inverse(:,:)  !! (p,p) (X^T X)^-1
        logical, intent(out) :: ok
        real(dp), allocatable :: qr(:,:),tau(:),scales(:),rinv(:,:),temp(:,:)
        integer, allocatable :: piv(:)
        real(dp) :: value
        integer :: p,i,j,k
        p=size(z,2)
        call regression_qr_factor(z,qr,tau,piv,scales,ok)
        if (.not.ok) return
        allocate(inverse(p,p),rinv(p,p))
        rinv=0.0_dp
        do j=1,p
            do i=p,1,-1
                value=0.0_dp
                if (i==j) value=1.0_dp
                do k=i+1,p
                    value=value-qr(i,k)*rinv(k,j)
                end do
                rinv(i,j)=value/qr(i,i)
            end do
        end do
        temp=matmul(rinv,transpose(rinv))
        do i=1,p
            do j=1,p
                inverse(piv(i),piv(j))=temp(i,j)/scales(piv(i))/scales(piv(j))
            end do
        end do
        ok=all(ieee_is_finite(inverse))
    end subroutine regression_gram_inverse_qr

    subroutine residualize(y,z,r,ok)
        !! Residuals of each column of y after projection onto z.
        real(dp), intent(in) :: y(:,:)       !! responses
        real(dp), intent(in) :: z(:,:)       !! nuisance regressors
        real(dp), allocatable, intent(out) :: r(:,:) !! projected residuals
        logical, intent(out) :: ok
        real(dp), allocatable :: b(:,:)
        call regression_coefficients(y,z,b,ok)
        if (.not.ok) return
        r=y-matmul(z,b)
    end subroutine residualize

    subroutine canonical_pairs(r0,r1,eig,vec,ok)
        !! Stable Johansen canonical roots from scaled Cholesky whitening.
        !! Covariances are formed from unit-RMS columns. The cross-covariance
        !! is whitened with triangular solves, never by explicitly inverting
        !! S00, S11, or a Cholesky factor.
        real(dp), intent(in) :: r0(:,:)          !! innovation residuals (m,k)
        real(dp), intent(in) :: r1(:,:)          !! lagged-level residuals (m,h)
        real(dp), allocatable, intent(out) :: eig(:) !! squared canonical correlations, descending
        real(dp), allocatable, intent(out) :: vec(:,:) !! S11-normalized eigenvectors (h,h)
        logical, intent(out) :: ok               !! true for numerically identified roots
        real(dp), allocatable :: r0s(:,:),r1s(:,:),scale0(:),scale1(:)
        real(dp), allocatable :: s00(:,:),s11(:,:),s10(:,:),l0(:,:),l1(:,:)
        real(dp), allocatable :: cross(:,:),whiten(:,:),sim(:,:)
        real(dp), allocatable :: eigasc(:),evecasc(:,:),ordered(:,:)
        type(vecm_condition_results) :: info
        real(dp) :: mreal
        integer :: h,k,m,i,j,istat
        k=size(r0,2)
        h=size(r1,2)
        m=size(r0,1)
        ok=.false.
        if (k<1 .or. h<1 .or. m<k+h .or. size(r1,1)/=m) return
        if (.not.all(ieee_is_finite(r0)) .or. .not.all(ieee_is_finite(r1))) return
        mreal=real(m,dp)
        allocate(r0s(m,k),r1s(m,h),scale0(k),scale1(h))
        do i=1,k
            scale0(i)=norm2(r0(:,i))/sqrt(mreal)
            if (.not.ieee_is_finite(scale0(i)) .or. scale0(i)<=tiny(1.0_dp)) return
            r0s(:,i)=r0(:,i)/scale0(i)
        end do
        do i=1,h
            scale1(i)=norm2(r1(:,i))/sqrt(mreal)
            if (.not.ieee_is_finite(scale1(i)) .or. scale1(i)<=tiny(1.0_dp)) return
            r1s(:,i)=r1(:,i)/scale1(i)
        end do
        s00=matmul(transpose(r0s),r0s)/mreal
        s11=matmul(transpose(r1s),r1s)/mreal
        s10=matmul(transpose(r1s),r0s)/mreal
        ! Reject nearly unidentified canonical problems rather than quietly
        ! add a ridge or clip singular directions into plausible eigenvalues.
        info=vecm_covariance_diagnostics(s00)
        if (info%status/=vecm_status_ok) return
        info=vecm_covariance_diagnostics(s11)
        if (info%status/=vecm_status_ok) return
        allocate(l0(k,k),l1(h,h))
        call cholesky_lower_local(s00,l0,ok)
        if (.not.ok) return
        call cholesky_lower_local(s11,l1,ok)
        if (.not.ok) return
        ! whiten = L1^-1 S10 L0^-T
        call solve_lower_triangular(l0,transpose(s10),cross,ok)
        if (.not.ok) return
        call solve_lower_triangular(l1,transpose(cross),whiten,ok)
        if (.not.ok) return
        sim=matmul(whiten,transpose(whiten))
        sim=0.5_dp*(sim+transpose(sim))
        allocate(eigasc(h),evecasc(h,h),eig(h),vec(h,h),ordered(h,h))
        call symmetric_eigen_jacobi(sim,eigasc,evecasc,istat)
        if (istat/=0) then
            ok=.false.
            return
        end if
        if (any(eigasc>1.0_dp+1.0e-8_dp) .or. any(eigasc< -1.0e-8_dp)) then
            ok=.false.
            return
        end if
        do j=1,h
            eig(j)=eigasc(h-j+1)
            ordered(:,j)=evecasc(:,h-j+1)
        end do
        ! Back-transform each eigenvector: S11^-1/2 is L1^-T / scale1.
        call solve_upper_from_lower(l1,ordered,vec,ok)
        if (.not.ok) return
        do j=1,h
            vec(:,j)=vec(:,j)/scale1
            if (vec(1,j)<0.0_dp) vec(:,j)=-vec(:,j)
        end do
        eig=max(0.0_dp,min(1.0_dp-4.0_dp*epsilon(1.0_dp),eig))
        ok=all(ieee_is_finite(eig)) .and. all(ieee_is_finite(vec))
    end subroutine canonical_pairs

    subroutine solve_lower_triangular(l,b,x,ok)
        !! Solve L X=B for dense multiple RHS; L is lower triangular.
        real(dp), intent(in) :: l(:,:)           !! triangular factor (n,n)
        real(dp), intent(in) :: b(:,:)           !! RHS (n,nrhs)
        real(dp), allocatable, intent(out) :: x(:,:) !! solution (n,nrhs)
        logical, intent(out) :: ok               !! finite nonzero diagonal and solution
        integer :: n,i,j
        n=size(l,1)
        ok=.false.
        if (n<1 .or. size(l,2)/=n .or. size(b,1)/=n) return
        if (any([(l(i,i)==0.0_dp .or. .not.ieee_is_finite(l(i,i)),i=1,n)])) return
        allocate(x(n,size(b,2)))
        do j=1,size(b,2)
            do i=1,n
                x(i,j)=(b(i,j)-dot_product(l(i,1:i-1),x(1:i-1,j)))/l(i,i)
            end do
        end do
        ok=all(ieee_is_finite(x))
    end subroutine solve_lower_triangular

    subroutine solve_upper_from_lower(l,b,x,ok)
        !! Solve L^T X=B for dense multiple RHS without making L^T inverse.
        real(dp), intent(in) :: l(:,:)           !! lower triangular factor (n,n)
        real(dp), intent(in) :: b(:,:)           !! RHS (n,nrhs)
        real(dp), allocatable, intent(out) :: x(:,:) !! solution (n,nrhs)
        logical, intent(out) :: ok               !! finite nonzero diagonal and solution
        integer :: n,i,j
        n=size(l,1)
        ok=.false.
        if (n<1 .or. size(l,2)/=n .or. size(b,1)/=n) return
        if (any([(l(i,i)==0.0_dp .or. .not.ieee_is_finite(l(i,i)),i=1,n)])) return
        allocate(x(n,size(b,2)))
        do j=1,size(b,2)
            do i=n,1,-1
                x(i,j)=(b(i,j)-dot_product(l(i+1:n,i),x(i+1:n,j)))/l(i,i)
            end do
        end do
        ok=all(ieee_is_finite(x))
    end subroutine solve_upper_from_lower

    subroutine spd_solve_scaled(a,b,x,ok)
        !! Solve A X=B using a diagonal-equilibrated Cholesky factorization.
        !! The original SPD matrix A is not modified or regularized.
        real(dp), intent(in) :: a(:,:)            !! symmetric positive-definite (n,n)
        real(dp), intent(in) :: b(:,:)            !! RHS (n,nrhs)
        real(dp), allocatable, intent(out) :: x(:,:) !! solution (n,nrhs)
        logical, intent(out) :: ok                !! success
        real(dp), allocatable :: corr(:,:),rhs(:,:),lo(:,:),y(:,:),scaled(:,:),diag(:)
        real(dp) :: amax
        integer :: n,i,j
        n=size(a,1)
        ok=.false.
        if (n<1 .or. size(a,2)/=n .or. size(b,1)/=n) return
        if (.not.all(ieee_is_finite(a)) .or. .not.all(ieee_is_finite(b))) return
        amax=maxval(abs(a))
        if (amax==0.0_dp .or. maxval(abs(a-transpose(a)))>1.0e-10_dp*amax) return
        if (any([(a(i,i)<=0.0_dp,i=1,n)])) return
        allocate(corr(n,n),rhs(n,size(b,2)),lo(n,n),diag(n))
        do i=1,n
            diag(i)=sqrt(a(i,i))
            if (.not.ieee_is_finite(diag(i)) .or. diag(i)<=tiny(1.0_dp)) return
            rhs(i,:)=b(i,:)/diag(i)
        end do
        do j=1,n
            do i=1,n
                corr(i,j)=(a(i,j)/diag(i))/diag(j)
            end do
        end do
        corr=0.5_dp*(corr+transpose(corr))
        if (.not.all(ieee_is_finite(corr))) return
        call cholesky_lower_local(corr,lo,ok)
        if (.not.ok) return
        call solve_lower_triangular(lo,rhs,y,ok)
        if (.not.ok) return
        call solve_upper_from_lower(lo,y,scaled,ok)
        if (.not.ok) return
        allocate(x(n,size(b,2)))
        do i=1,n
            x(i,:)=scaled(i,:)/diag(i)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine spd_solve_scaled

    subroutine spd_inverse_scaled(a,ainv,ok)
        !! Obtain an SPD inverse via Cholesky solves rather than Gauss-Jordan.
        real(dp), intent(in) :: a(:,:)            !! SPD matrix (n,n)
        real(dp), allocatable, intent(out) :: ainv(:,:) !! inverse
        logical, intent(out) :: ok
        real(dp), allocatable :: identity(:,:)
        integer :: n,i
        n=size(a,1)
        ok=.false.
        if (n<1 .or. size(a,2)/=n) return
        allocate(identity(n,n))
        identity=0.0_dp
        do i=1,n
            identity(i,i)=1.0_dp
        end do
        call spd_solve_scaled(a,identity,ainv,ok)
    end subroutine spd_inverse_scaled

    subroutine spd_quadratic_form(a,d,stat,ok)
        !! Evaluate d^T A^-1 d from a solve; no covariance inverse is formed.
        real(dp), intent(in) :: a(:,:)             !! restriction covariance (n,n)
        real(dp), intent(in) :: d(:)               !! restriction error (n)
        real(dp), intent(out) :: stat              !! quadratic form, nonnegative
        logical, intent(out) :: ok                 !! SPD factorization succeeded
        real(dp), allocatable :: solution(:,:)
        stat=0.0_dp
        ok=.false.
        if (size(a,1)/=size(d)) return
        call spd_solve_scaled(a,reshape(d,[size(d),1]),solution,ok)
        if (.not.ok) return
        stat=dot_product(d,solution(:,1))
        ok=ieee_is_finite(stat) .and. stat>=-1.0e-10_dp*max(1.0_dp,dot_product(d,d))
        stat=max(0.0_dp,stat)
    end subroutine spd_quadratic_form

    subroutine cholesky_lower_local(a,l,ok)
        !! Unblocked Cholesky for a symmetric positive-definite matrix.
        real(dp), intent(in) :: a(:,:)  !! covariance matrix
        real(dp), intent(out) :: l(:,:) !! lower triangle factor
        logical, intent(out) :: ok
        integer :: k,i,j
        real(dp) :: s
        k=size(a,1)
        ok=.false.
        if (size(a,2)/=k .or. size(l,1)/=k .or. size(l,2)/=k) return
        l=0.0_dp
        do j=1,k
            s=a(j,j)-dot_product(l(j,1:j-1),l(j,1:j-1))
            if (.not.ieee_is_finite(s) .or. s<=0.0_dp) return
            l(j,j)=sqrt(s)
            do i=j+1,k
                l(i,j)=(a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1)))/l(j,j)
            end do
        end do
        ok=.true.
    end subroutine cholesky_lower_local

    function vecm_covariance_diagnostics(a, min_rcond) result(info)
        !! Diagnose SPD covariance without ridge regularization or covariance jitter.
        !! Condition numbers use the matrix 1-norm, with an additional unitless
        !! standardized condition number computed from the correlation matrix.
        real(dp), intent(in) :: a(:,:)               !! square symmetric covariance
        real(dp), intent(in), optional :: min_rcond   !! minimum correlation rcond, default 1e-12
        type(vecm_condition_results) :: info         !! condition estimates and failure category
        real(dp), allocatable :: corr(:,:), chol(:,:), inverse(:,:), y(:), scales(:)
        real(dp) :: anorm, invnorm, cornorm, icornorm, amax, pivot
        integer :: n, i, j
        logical :: ok
        n=size(a,1)
        if (present(min_rcond)) info%threshold=min_rcond
        if (n<1 .or. size(a,2)/=n) then
            info%message='Covariance must be square and nonempty'
            return
        end if
        if (.not.ieee_is_finite(info%threshold)) then
            info%message='Condition tolerance must be finite'
            return
        end if
        if (info%threshold<=0.0_dp .or. info%threshold>=1.0_dp) then
            info%message='Condition tolerance must be in (0,1)'
            return
        end if
        if (.not.all(ieee_is_finite(a))) then
            info%message='Covariance entries must be finite'
            return
        end if
        amax=maxval(abs(a))
        if (amax<=0.0_dp) then
            info%status=vecm_status_not_spd
            info%message='Covariance is singular'
            return
        end if
        if (maxval(abs(a-transpose(a)))>1.0e-10_dp*amax) then
            info%message='Covariance is not symmetric'
            return
        end if
        if (any([(a(i,i)<=0.0_dp,i=1,n)])) then
            info%status=vecm_status_not_spd
            info%message='Covariance has nonpositive variance'
            return
        end if
        allocate(corr(n,n),chol(n,n),scales(n),inverse(n,n),y(n))
        do i=1,n
            scales(i)=sqrt(a(i,i))
        end do
        do j=1,n
            do i=1,n
                corr(i,j)=(a(i,j)/scales(i))/scales(j)
            end do
        end do
        ! Symmetrize at the precision of the supplied covariance, not via a
        ! statistical ridge: this does not change any eigenvalue on purpose.
        corr=0.5_dp*(corr+transpose(corr))
        if (.not.all(ieee_is_finite(corr))) then
            info%status=vecm_status_not_spd
            info%message='Scaled covariance has nonfinite entries'
            return
        end if
        call cholesky_lower_local(corr,chol,ok)
        if (.not.ok) then
            info%status=vecm_status_not_spd
            info%message='Covariance is not positive definite'
            return
        end if
        info%minimum_scaled_pivot=huge(1.0_dp)
        do i=1,n
            info%minimum_scaled_pivot=min(info%minimum_scaled_pivot,chol(i,i)**2)
        end do
        ! Compute the inverse by triangular solves, avoiding Gauss-Jordan's
        ! absolute pivot threshold for matrices that are SPD but ill-conditioned.
        inverse=0.0_dp
        do j=1,n
            y=0.0_dp
            do i=1,n
                pivot=0.0_dp
                if (i==j) pivot=1.0_dp
                y(i)=(pivot-dot_product(chol(i,1:i-1),y(1:i-1)))/chol(i,i)
            end do
            do i=n,1,-1
                inverse(i,j)=(y(i)-dot_product(chol(i+1:n,i),inverse(i+1:n,j)))/chol(i,i)
            end do
        end do
        if (.not.all(ieee_is_finite(inverse))) then
            info%status=vecm_status_not_spd
            info%message='Inverse covariance is numerically singular'
            return
        end if
        cornorm=maxval(sum(abs(corr),dim=1))
        icornorm=maxval(sum(abs(inverse),dim=1))
        if (cornorm>0.0_dp .and. icornorm>0.0_dp) then
            info%correlation_rcond=1.0_dp/cornorm/icornorm
        end if
        ! Transform Corr^-1 back to Sigma^-1 to also report raw-units rcond.
        do j=1,n
            do i=1,n
                inverse(i,j)=(inverse(i,j)/scales(i))/scales(j)
            end do
        end do
        anorm=maxval(sum(abs(a),dim=1))
        if (all(ieee_is_finite(inverse)) .and. anorm>0.0_dp) then
            invnorm=maxval(sum(abs(inverse),dim=1))
            if (invnorm>0.0_dp) info%covariance_rcond=1.0_dp/anorm/invnorm
        end if
        if (info%correlation_rcond<info%threshold) then
            info%status=vecm_status_ill_conditioned
            info%message='Residual correlation is too ill-conditioned for inference'
            return
        end if
        info%status=vecm_status_ok
        info%message='OK'
    end function vecm_covariance_diagnostics


    subroutine vecm_restricted_condition(s00,s01,s11,alpha,beta,test,ok)
        !! Attach the final restricted innovation-covariance condition estimates.
        real(dp), intent(in) :: s00(:,:)          !! residualized dependent covariance
        real(dp), intent(in) :: s01(:,:)          !! dependent-by-level covariance
        real(dp), intent(in) :: s11(:,:)          !! residualized level covariance
        real(dp), intent(in) :: alpha(:,:)        !! restricted loading matrix
        real(dp), intent(in) :: beta(:,:)         !! restricted cointegration matrix
        type(vecm_lr_results), intent(inout) :: test !! LR result to update
        logical, intent(out) :: ok               !! usable restricted covariance
        real(dp), allocatable :: u(:,:),v(:,:),sigma(:,:)
        type(vecm_condition_results) :: info
        u=matmul(s01,beta)
        v=matmul(transpose(beta),matmul(s11,beta))
        sigma=s00-matmul(u,transpose(alpha))-matmul(alpha,transpose(u)) &
            +matmul(matmul(alpha,v),transpose(alpha))
        sigma=0.5_dp*(sigma+transpose(sigma))
        info=vecm_covariance_diagnostics(sigma)
        test%restricted_correlation_rcond=info%correlation_rcond
        test%restricted_covariance_rcond=info%covariance_rcond
        ok=info%status==vecm_status_ok
        if (.not.ok) then
            test%status=info%status
            test%message='Restricted VECM covariance: '//trim(info%message)
        end if
    end subroutine vecm_restricted_condition

    subroutine vecm_restriction_sample(self, r0, r1, ok)
        !! Rebuild the VECM's common-sample dependent and level residuals,
        !! partialling out its exact short-run nuisance regressors.
        class(vecm_results), intent(in) :: self           !! fitted model
        real(dp), allocatable, intent(out) :: r0(:,:)     !! residualized differences (m,k)
        real(dp), allocatable, intent(out) :: r1(:,:)     !! residualized levels (m,k+inside)
        logical, intent(out) :: ok                       !! whether regressions succeeded
        real(dp), allocatable :: diff(:,:), lev(:,:), z(:,:)
        integer :: n,k,p,m,h,ns,ne,ni,short,i,j,t,idx
        logical :: ci,li,co,lo
        ok=.false.
        if (self%status/=0 .or. .not.allocated(self%endog)) return
        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        m=self%nobs
        ns=max(0,self%seasons-1)
        ne=size(self%exog,2)
        ni=size(self%exog_coint,2)
        ci=index(self%deterministic,'ci')>0
        li=index(self%deterministic,'li')>0
        co=index(self%deterministic,'co')>0
        lo=index(self%deterministic,'lo')>0
        h=k+ni
        if (ci) h=h+1
        if (li) h=h+1
        short=k*p+ns+ne
        if (co) short=short+1
        if (lo) short=short+1
        if (m/=n-p-1 .or. p<0) return
        allocate(diff(m,k),lev(m,h),z(m,short))
        z=0.0_dp
        lev=0.0_dp
        do i=1,m
            t=p+i+1
            diff(i,:)=self%endog(t,:)-self%endog(t-1,:)
            lev(i,1:k)=self%endog(t-1,:)
            idx=k
            if (ci) then
                idx=idx+1
                lev(i,idx)=1.0_dp
            end if
            if (li) then
                idx=idx+1
                lev(i,idx)=real(t-1,dp)
            end if
            if (ni>0) lev(i,idx+1:idx+ni)=self%exog_coint(t-1,:)
            do j=1,p
                z(i,(j-1)*k+1:j*k)=self%endog(t-j,:)-self%endog(t-j-1,:)
            end do
            idx=k*p
            if (co) then
                idx=idx+1
                z(i,idx)=1.0_dp
            end if
            if (ns>0) then
                z(i,idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                idx=idx+ns
            end if
            if (lo) then
                idx=idx+1
                z(i,idx)=real(t,dp)
            end if
            if (ne>0) z(i,idx+1:idx+ne)=self%exog(t,:)
        end do
        call residualize(diff,z,r0,ok)
        if (.not.ok) return
        call residualize(lev,z,r1,ok)
    end subroutine vecm_restriction_sample

    function vecm_lr_adjustment_space(self, adjustment_basis) result(test)
        !! LR test H0: alpha = G * psi, where G is a k by s full-rank basis.
        !! Johansen's reduced-rank eigenvalues under adjustment-space restrictions
        !! are those of R1 and R0 * G, both partialled on R0 * G_perp.
        !! The excluded equations can be correlated with included innovations.
        !! Requires r<=s<k.
        class(vecm_results), intent(in) :: self            !! unrestricted fitted VECM
        real(dp), intent(in) :: adjustment_basis(:,:)     !! allowed loading space, (k,s)
        type(vecm_lr_results) :: test                     !! LR statistic and p-value
        real(dp), allocatable :: r0(:,:), r1(:,:)
        real(dp), allocatable :: gperp(:,:),qallowed(:,:),excluded(:,:),active(:,:),partial_levels(:,:)
        real(dp), allocatable :: eig0(:),eig1(:),vec0(:,:),vec1(:,:)
        integer :: k,r,s,j
        logical :: ok
        real(dp) :: stat
        test%message='Invalid adjustment-space restriction'
        if (self%status/=0 .or. self%coint_rank<1) return
        k=self%neqs
        r=self%coint_rank
        s=size(adjustment_basis,2)
        if (size(adjustment_basis,1)/=k .or. s<r .or. s>=k) return
        if (.not.all(ieee_is_finite(adjustment_basis))) return
        ! Orthonormalize the allowed space directly and construct its
        ! complement without forming G^T G or explicitly inverting it.
        call vecm_orthonormal_subspaces(adjustment_basis,qallowed,gperp,ok)
        if (.not.ok) then
            test%message='Adjustment basis is rank deficient or ill-conditioned'
            test%status=vecm_status_ill_conditioned
            return
        end if
        call vecm_restriction_sample(self,r0,r1,ok)
        if (.not.ok) then
            test%message='Failed to residualize VECM equations'
            return
        end if
        excluded=matmul(r0,gperp)
        call residualize(matmul(r0,adjustment_basis),excluded,active,ok)
        if (.not.ok) then
            test%message='Excluded innovation regressors are singular'
            return
        end if
        call residualize(r1,excluded,partial_levels,ok)
        if (.not.ok) then
            test%message='Could not partial out excluded equations from levels'
            return
        end if
        call canonical_pairs(r0,r1,eig0,vec0,ok)
        if (.not.ok) then
            test%message='Unrestricted eigenproblem failed'
            return
        end if
        call canonical_pairs(active,partial_levels,eig1,vec1,ok)
        if (.not.ok) then
            test%message='Restricted eigenproblem failed'
            return
        end if
        stat=0.0_dp
        do j=1,r
            stat=stat+log(1.0_dp-eig1(j))-log(1.0_dp-eig0(j))
        end do
        stat=real(self%nobs,dp)*stat
        if (stat< -1.0e-6_dp .or. .not.ieee_is_finite(stat)) then
            test%message='Restricted likelihood unexpectedly exceeds unrestricted likelihood'
            return
        end if
        test%statistic=max(0.0_dp,stat)
        test%df=r*(k-s)
        test%pvalue=gammaincc(0.5_dp*real(test%df,dp),0.5_dp*test%statistic)
        test%llf_unrestricted=self%llf
        test%llf_restricted=self%llf-0.5_dp*test%statistic
        test%eig_unrestricted=eig0(1:r)
        test%eig_restricted=eig1(1:r)
        test%status=0
        test%message='OK'
    end function vecm_lr_adjustment_space

    function vecm_lr_weak_exogeneity(self, variables) result(test)
        !! LR weak exogeneity: specified 1-based equations have zero alpha rows.
        class(vecm_results), intent(in) :: self          !! unrestricted fitted VECM
        integer, intent(in) :: variables(:)             !! unique equation indices, 1..k
        type(vecm_lr_results) :: test                    !! LR chi-square result
        real(dp), allocatable :: g(:,:)
        integer :: k,s,i,j
        test%message='Invalid weak-exogeneity equation indices'
        if (self%status/=0 .or. self%coint_rank<1) return
        k=self%neqs
        s=k-size(variables)
        if (size(variables)<1 .or. s<self%coint_rank) return
        if (any(variables<1) .or. any(variables>k)) return
        do i=1,size(variables)
            if (count(variables==variables(i))/=1) return
        end do
        allocate(g(k,s))
        g=0.0_dp
        j=0
        do i=1,k
            if (any(variables==i)) cycle
            j=j+1
            g(i,j)=1.0_dp
        end do
        test=self%lr_adjustment_space(g)
    end function vecm_lr_weak_exogeneity

    subroutine vecm_profile_moments(r0,r1,s00,s01,s11)
        !! Concentrated reduced-rank-regression sample cross-products.
        real(dp), intent(in) :: r0(:,:)                  !! residualized changes (m,k)
        real(dp), intent(in) :: r1(:,:)                  !! residualized levels (m,h)
        real(dp), allocatable, intent(out) :: s00(:,:)   !! covariance (k,k)
        real(dp), allocatable, intent(out) :: s01(:,:)   !! cross-covariance (k,h)
        real(dp), allocatable, intent(out) :: s11(:,:)   !! covariance (h,h)
        real(dp) :: scale
        scale=1.0_dp/real(size(r0,1),dp)
        s00=matmul(transpose(r0),r0)*scale
        s01=matmul(transpose(r0),r1)*scale
        s11=matmul(transpose(r1),r1)*scale
    end subroutine vecm_profile_moments

    subroutine vecm_profile_nll(beta,s00,s01,s11,m,nll,alpha,ok)
        !! Profiled Gaussian negative log likelihood, excluding constant term.
        !! For each beta, optimal loadings alpha = S01 beta (beta' S11 beta)^-1.
        real(dp), intent(in) :: beta(:,:)            !! normalized stacked vectors (h,r)
        real(dp), intent(in) :: s00(:,:)             !! S00 (k,k)
        real(dp), intent(in) :: s01(:,:)             !! S01 (k,h)
        real(dp), intent(in) :: s11(:,:)             !! S11 (h,h)
        integer, intent(in) :: m                    !! effective observations
        real(dp), intent(out) :: nll                !! m/2 * log determinant residual covariance
        real(dp), allocatable, intent(out) :: alpha(:,:) !! optimal unrestricted alpha (k,r)
        logical, intent(out) :: ok                  !! objective is defined
        real(dp), allocatable :: v(:,:),solution(:,:),a(:,:),sigma(:,:),chol(:,:)
        integer :: k,r,j
        k=size(s00,1)
        r=size(beta,2)
        ok=.false.
        nll=huge(1.0_dp)*1.0e-30_dp
        v=matmul(transpose(beta),matmul(s11,beta))
        a=matmul(s01,beta)
        call spd_solve_scaled(v,transpose(a),solution,ok)
        if (.not.ok) return
        alpha=transpose(solution)
        sigma=s00-matmul(alpha,transpose(a))
        sigma=0.5_dp*(sigma+transpose(sigma))
        allocate(chol(k,k))
        call cholesky_lower_local(sigma,chol,ok)
        if (.not.ok) return
        ! Cheap scale-independent guard in this frequently evaluated objective.
        do j=1,k
            if ((chol(j,j)/sqrt(sigma(j,j)))**2<vecm_default_min_rcond) then
                ok=.false.
                return
            end if
        end do
        nll=0.0_dp
        do j=1,k
            nll=nll+log(chol(j,j))
        end do
        nll=real(m,dp)*nll
        ok=ieee_is_finite(nll)
    end subroutine vecm_profile_nll

    subroutine vecm_beta_nll(z,xbase,basis,top,s00,s01,s11,m,f,ok)
        !! Objective in nullspace coordinates of R vec(beta_free)=q.
        real(dp), intent(in) :: z(:)               !! unconstrained parameter coordinates
        real(dp), intent(in) :: xbase(:)           !! particular feasible beta_free
        real(dp), intent(in) :: basis(:,:)         !! nullspace basis columns
        real(dp), intent(in) :: top(:,:)           !! fixed normalized upper beta rows
        real(dp), intent(in) :: s00(:,:),s01(:,:),s11(:,:) !! sample cross-products
        integer, intent(in) :: m                  !! sample size
        real(dp), intent(out) :: f                !! concentrated negative log likelihood
        logical, intent(out) :: ok                !! positive-definite residual covariance
        real(dp), allocatable :: beta(:,:),alpha(:,:), free(:)
        integer :: h,r
        h=size(s11,1)
        r=size(top,1)
        free=xbase+matmul(basis,z)
        allocate(beta(h,r))
        beta(1:r,:)=top
        beta(r+1:,:)=reshape(free,[h-r,r])
        call vecm_profile_nll(beta,s00,s01,s11,m,f,alpha,ok)
    end subroutine vecm_beta_nll

    subroutine vecm_beta_gradient(z,xbase,basis,top,s00,s01,s11,m,grad,ok)
        !! Central finite-difference score of the profiled objective.
        real(dp), intent(in) :: z(:)               !! reduced coordinates
        real(dp), intent(in) :: xbase(:)           !! feasible affine origin
        real(dp), intent(in) :: basis(:,:)         !! constraint nullspace
        real(dp), intent(in) :: top(:,:)           !! fixed normalized upper beta
        real(dp), intent(in) :: s00(:,:),s01(:,:),s11(:,:) !! moments
        integer, intent(in) :: m                  !! effective sample size
        real(dp), intent(out) :: grad(:)           !! derivative in reduced coordinates
        logical, intent(out) :: ok                !! finite-difference success
        real(dp), allocatable :: zp(:),zm(:)
        real(dp) :: eps,fplus,fminus
        integer :: i
        ok=.false.
        zp=z
        zm=z
        do i=1,size(z)
            eps=1.0e-5_dp*max(1.0_dp,abs(z(i)))
            zp(i)=z(i)+eps
            zm(i)=z(i)-eps
            call vecm_beta_nll(zp,xbase,basis,top,s00,s01,s11,m,fplus,ok)
            if (.not.ok) return
            call vecm_beta_nll(zm,xbase,basis,top,s00,s01,s11,m,fminus,ok)
            if (.not.ok) return
            grad(i)=(fplus-fminus)/(2.0_dp*eps)
            zp(i)=z(i)
            zm(i)=z(i)
        end do
        ok=all(ieee_is_finite(grad))
    end subroutine vecm_beta_gradient

    subroutine vecm_bfgs_beta(xbase,basis,top,s00,s01,s11,m,maxiter,z,iterations,ok,zinitial)
        !! Small dense BFGS with backtracking; not guaranteed global optimum.
        real(dp), intent(in) :: xbase(:)          !! affine feasible initial beta_free
        real(dp), intent(in) :: basis(:,:)        !! orthonormal nullspace
        real(dp), intent(in) :: top(:,:)          !! upper identity normalization
        real(dp), intent(in) :: s00(:,:),s01(:,:),s11(:,:) !! moments
        integer, intent(in) :: m                 !! effective sample size
        integer, intent(in) :: maxiter           !! maximum BFGS iterations
        real(dp), allocatable, intent(out) :: z(:) !! optimized nullspace coordinates
        integer, intent(out) :: iterations       !! optimization iterations
        logical, intent(out) :: ok               !! converged
        real(dp), optional, intent(in) :: zinitial(:) !! optional feasible nullspace start
        real(dp), allocatable :: hinv(:,:),g(:),gnew(:),d(:),s(:),y(:),hy(:),znew(:)
        real(dp) :: f,fnew,step,ds,ys,yy,ss,coeff
        integer :: p,j,i,it,ls
        logical :: valid,accepted
        p=size(basis,2)
        allocate(z(p))
        z=0.0_dp
        if (present(zinitial)) then
            if (size(zinitial)/=p) error stop 'Invalid internal beta BFGS start size'
            z=zinitial
        end if
        iterations=0
        ok=.false.
        if (p==0) then
            call vecm_beta_nll(z,xbase,basis,top,s00,s01,s11,m,f,valid)
            ok=valid
            return
        end if
        allocate(hinv(p,p),g(p),gnew(p),d(p),s(p),y(p),hy(p),znew(p))
        hinv=0.0_dp
        do i=1,p
            hinv(i,i)=1.0_dp/real(max(1,m),dp)
        end do
        call vecm_beta_nll(z,xbase,basis,top,s00,s01,s11,m,f,valid)
        if (.not.valid) return
        call vecm_beta_gradient(z,xbase,basis,top,s00,s01,s11,m,g,valid)
        if (.not.valid) return
        do it=1,maxiter
            iterations=it
            if (maxval(abs(g))<2.0e-5_dp) then
                ok=.true.
                exit
            end if
            d=-matmul(hinv,g)
            ds=dot_product(d,g)
            if (ds>=-epsilon(1.0_dp)) then
                d=-g/real(max(m,1),dp)
                ds=dot_product(d,g)
                hinv=0.0_dp
                do i=1,p
                    hinv(i,i)=1.0_dp/real(max(1,m),dp)
                end do
            end if
            accepted=.false.
            step=1.0_dp
            do ls=1,36
                znew=z+step*d
                call vecm_beta_nll(znew,xbase,basis,top,s00,s01,s11,m,fnew,valid)
                if (valid) then
                    if (fnew<=f+1.0e-4_dp*step*ds) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not.accepted) then
                if (maxval(abs(g))<1.0e-3_dp) ok=.true.
                exit
            end if
            call vecm_beta_gradient(znew,xbase,basis,top,s00,s01,s11,m,gnew,valid)
            if (.not.valid) exit
            s=znew-z
            y=gnew-g
            ys=dot_product(s,y)
            if (ys>1.0e-12_dp*sqrt(dot_product(s,s)*dot_product(y,y))) then
                hy=matmul(hinv,y)
                coeff=(1.0_dp+dot_product(y,hy)/ys)/ys
                do j=1,p
                    do i=1,p
                        hinv(i,j)=hinv(i,j)+coeff*s(i)*s(j) &
                            -(s(i)*hy(j)+hy(i)*s(j))/ys
                    end do
                end do
            end if
            z=znew
            g=gnew
            f=fnew
            if (maxval(abs(g))<2.0e-5_dp) then
                ok=.true.
                exit
            end if
        end do
    end subroutine vecm_bfgs_beta

    subroutine vecm_optimize_beta(xbase,basis,top,s00,s01,s11,m,maxiter,z,iterations,ok, &
                                  nstarts,starts_attempted,starts_converged,best_start, &
                                  gradient_inf_norm,total_iterations)
        !! Deterministic multistart optimizer for the legacy concentrated-beta
        !! likelihood. All perturbations occur in the *free* nullspace space:
        !! the equality restrictions remain satisfied at every evaluation.
        real(dp), intent(in) :: xbase(:)                 !! particular feasible beta-free vector
        real(dp), intent(in) :: basis(:,:)               !! constraint nullspace columns
        real(dp), intent(in) :: top(:,:)                 !! fixed normalized beta block
        real(dp), intent(in) :: s00(:,:),s01(:,:),s11(:,:) !! profiled sample moments
        integer, intent(in) :: m                        !! effective observations
        integer, intent(in) :: maxiter                  !! maximum BFGS iterations per start
        real(dp), allocatable, intent(out) :: z(:)       !! best converged free coordinates
        integer, intent(out) :: iterations              !! selected optimization steps
        logical, intent(out) :: ok                      !! at least one valid convergence
        integer, optional, intent(in) :: nstarts        !! number of local starts, 1..32
        integer, optional, intent(out) :: starts_attempted !! evaluated starts
        integer, optional, intent(out) :: starts_converged !! successful local optimizations
        integer, optional, intent(out) :: best_start    !! 1-based best starting point
        real(dp), optional, intent(out) :: gradient_inf_norm !! final free-score norm
        integer, optional, intent(out) :: total_iterations !! all restarts' steps
        real(dp), allocatable :: z0(:),zcand(:),gradient(:)
        real(dp) :: fval,fbest,gnorm,gbest,phase,amplitude
        integer :: count,idx,j,its,success,chosen,best_its,sum_its
        logical :: accepted,valid
        count=1
        if (present(nstarts)) count=nstarts
        if (size(basis,2)==0) count=1
        if (present(starts_attempted)) starts_attempted=count
        if (present(starts_converged)) starts_converged=0
        if (present(best_start)) best_start=0
        if (present(gradient_inf_norm)) gradient_inf_norm=huge(1.0_dp)
        if (present(total_iterations)) total_iterations=0
        allocate(z(size(basis,2)), z0(size(basis,2)),gradient(size(basis,2)))
        z=0.0_dp
        ok=.false.
        success=0
        chosen=0
        best_its=0
        sum_its=0
        gbest=huge(1.0_dp)
        fbest=huge(1.0_dp)
        iterations=0
        do idx=1,count
            z0=0.0_dp
            if (idx>1) then
                do j=1,size(z0)
                    phase=real(17*idx+11*j,dp)*0.7548776662466927_dp
                    amplitude=0.10_dp+0.06_dp*real(mod(idx-2,4),dp)
                    z0(j)=amplitude*0.2_dp*sin(phase)
                end do
            end if
            call vecm_bfgs_beta(xbase,basis,top,s00,s01,s11,m,maxiter,zcand,its,accepted,z0)
            sum_its=sum_its+its
            if (.not.accepted) cycle
            call vecm_beta_nll(zcand,xbase,basis,top,s00,s01,s11,m,fval,valid)
            if (.not.valid .or. .not.ieee_is_finite(fval)) cycle
            gnorm=0.0_dp
            if (size(zcand)>0) then
                call vecm_beta_gradient(zcand,xbase,basis,top,s00,s01,s11,m,gradient,valid)
                if (.not.valid) cycle
                gnorm=maxval(abs(gradient))
            end if
            success=success+1
            if (.not.ok .or. fval<fbest) then
                ok=.true.
                z=zcand
                fbest=fval
                best_its=its
                chosen=idx
                gbest=gnorm
            end if
        end do
        iterations=best_its
        if (present(starts_converged)) starts_converged=success
        if (present(best_start)) best_start=chosen
        if (present(gradient_inf_norm)) gradient_inf_norm=gbest
        if (present(total_iterations)) total_iterations=sum_its
    end subroutine vecm_optimize_beta

    function vecm_lr_beta(self, restrictions, q, maxiter, nstarts) result(test)
        !! Profile-likelihood LR of R vec(beta_free)=q, with beta(1:r,:)=I.
        !! beta_free is beta_full(r+1:h,:), flattened in Fortran column order.
        !! Constraints may involve different columns and nonzero q.
        !! This normalized parameterization requires nonsingular first r rows.
        class(vecm_results), intent(in) :: self       !! unrestricted VECM
        real(dp), intent(in) :: restrictions(:,:)     !! R, shape (nrestr,(h-r)*r)
        real(dp), intent(in) :: q(:)                  !! null restriction vector (nrestr)
        integer, intent(in), optional :: maxiter      !! maximum optimizer iterations, default 150
        integer, intent(in), optional :: nstarts      !! deterministic optimizer starts, 1..32
        type(vecm_lr_results) :: test                 !! LR chi-square; restricted beta and alpha
        real(dp), allocatable :: r0(:,:),r1(:,:),s00(:,:),s01(:,:),s11(:,:)
        real(dp), allocatable :: basis(:,:),x0(:),xhat(:)
        real(dp), allocatable :: top(:,:),x(:),z(:),alpha(:,:),bs(:,:)
        real(dp) :: f0,f1,stat
        integer :: h,k,r,n,ncon,i,iterations,limit
        logical :: ok
        test%message='Invalid normalized beta LR restrictions'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        h=size(self%normalized_coint,1)
        k=self%neqs
        r=self%coint_rank
        n=(h-r)*r
        ncon=size(restrictions,1)
        if (n<1 .or. ncon<1 .or. ncon>n) return
        if (size(restrictions,2)/=n .or. size(q)/=ncon) return
        if (.not.all(ieee_is_finite(restrictions)) .or. .not.all(ieee_is_finite(q))) return
        limit=150
        if (present(maxiter)) limit=maxiter
        if (limit<1 .or. limit>10000) return
        if (present(nstarts)) then
            if (nstarts<1 .or. nstarts>32) return
        end if
        xhat=reshape(self%normalized_coint(r+1:,:),[n])
        call vecm_affine_coordinates(restrictions,q,xhat,x0,basis,ok)
        if (.not.ok) then
            test%message='Beta restrictions are dependent or ill-conditioned'
            test%status=vecm_status_ill_conditioned
            return
        end if
        call vecm_restriction_sample(self,r0,r1,ok)
        if (.not.ok) then
            test%message='Failed to build cointegration regression matrices'
            return
        end if
        call vecm_profile_moments(r0,r1,s00,s01,s11)
        call vecm_profile_nll(self%normalized_coint,s00,s01,s11,self%nobs,f0,alpha,ok)
        if (.not.ok) then
            test%message='Unrestricted concentrated likelihood failed'
            return
        end if
        allocate(top(r,r))
        top=0.0_dp
        do i=1,r
            top(i,i)=1.0_dp
        end do
        call vecm_optimize_beta(x0,basis,top,s00,s01,s11,self%nobs,limit,z,iterations,ok, &
            nstarts=nstarts,starts_attempted=test%starts_attempted, &
            starts_converged=test%starts_converged,best_start=test%best_start, &
            gradient_inf_norm=test%gradient_inf_norm,total_iterations=test%total_iterations)
        test%iterations=iterations
        if (.not.ok) then
            test%status=vecm_status_optimizer_failed
            test%message='Constrained beta likelihood optimizer did not converge'
            return
        end if
        x=x0+matmul(basis,z)
        allocate(bs(h,r))
        bs(1:r,:)=top
        bs(r+1:,:)=reshape(x,[h-r,r])
        call vecm_profile_nll(bs,s00,s01,s11,self%nobs,f1,alpha,ok)
        if (.not.ok) then
            test%message='Restricted beta residual covariance is singular'
            return
        end if
        stat=2.0_dp*(f1-f0)
        if (.not.ieee_is_finite(stat) .or. stat< -1.0e-5_dp) then
            test%message='Restricted beta likelihood exceeds unrestricted likelihood'
            return
        end if
        test%statistic=max(0.0_dp,stat)
        test%df=ncon
        test%pvalue=gammaincc(0.5_dp*real(ncon,dp),0.5_dp*test%statistic)
        test%llf_unrestricted=self%llf
        test%llf_restricted=self%llf-0.5_dp*test%statistic
        test%beta_restricted=bs
        test%alpha_restricted=alpha
        call vecm_restricted_condition(s00,s01,s11,alpha,bs,test,ok)
        if (.not.ok) return
        test%status=0
        test%message='OK'
    end function vecm_lr_beta


    function vecm_restriction_diagnostics(restrictions) result(info)
        !! Test row independence without forming R R^T. Rows are normalized
        !! before column-pivoted Householder QR of R^T, so pivot ratios do not
        !! change when the user expresses the restrictions in different units.
        real(dp), intent(in) :: restrictions(:,:) !! (nrestr,ncoeff) linear restrictions
        type(vecm_restriction_condition_results) :: info !! QR rank and pivot diagnostic
        real(dp), allocatable :: qr(:,:),tau(:),scales(:)
        integer, allocatable :: piv(:)
        integer :: i,nr,nc
        logical :: ok
        nr=size(restrictions,1)
        nc=size(restrictions,2)
        info%nconstraints=nr
        info%nparameters=nc
        if (nr<1 .or. nc<nr) then
            info%message='Restriction dimensions must satisfy 1 <= rows <= columns'
            return
        end if
        if (.not.all(ieee_is_finite(restrictions))) then
            info%message='Restrictions must be finite'
            return
        end if
        call regression_qr_factor(transpose(restrictions),qr,tau,piv,scales,ok,info%rank)
        if (.not.ok) then
            info%status=vecm_status_ill_conditioned
            info%message='Restriction rows are numerically dependent'
            return
        end if
        info%pivot_ratio=huge(1.0_dp)
        do i=1,nr
            info%pivot_ratio=min(info%pivot_ratio,abs(qr(i,i)))
        end do
        info%pivot_ratio=info%pivot_ratio/maxval(abs([(qr(i,i),i=1,nr)]))
        if (info%pivot_ratio<1.0e-10_dp) then
            info%status=vecm_status_ill_conditioned
            info%message='Restriction rows are too nearly dependent'
            return
        end if
        info%status=vecm_status_ok
        info%message='OK'
    end function vecm_restriction_diagnostics

    subroutine vecm_affine_coordinates(restrictions,target,estimate,base,basis,ok)
        !! Numerically stable feasible origin and nullspace for R theta = q.
        !! Solve (R Q_row) t = q - R theta_hat with pivoted QR, where Q_row
        !! is an orthonormal row-space basis; do NOT form/invert R R^T.
        real(dp), intent(in) :: restrictions(:,:) !! R (m,n), full row rank
        real(dp), intent(in) :: target(:)         !! q (m)
        real(dp), intent(in) :: estimate(:)       !! unrestricted theta (n)
        real(dp), allocatable, intent(out) :: base(:)  !! minimum-distance feasible theta
        real(dp), allocatable, intent(out) :: basis(:,:) !! nullspace basis (n,n-m)
        logical, intent(out) :: ok                !! valid full-rank constraints
        real(dp), allocatable :: rowspace(:,:), solution(:,:), residual(:)
        real(dp) :: scale,rownorm
        integer :: m,n,i
        type(vecm_restriction_condition_results) :: info
        ok=.false.
        m=size(restrictions,1)
        n=size(restrictions,2)
        if (size(estimate)/=n .or. size(target)/=m) return
        if (.not.all(ieee_is_finite(target)) .or. .not.all(ieee_is_finite(estimate))) return
        info=vecm_restriction_diagnostics(restrictions)
        if (info%status/=vecm_status_ok) return
        call vecm_orthonormal_subspaces(transpose(restrictions),rowspace,basis,ok)
        if (.not.ok) return
        residual=target-matmul(restrictions,estimate)
        call regression_coefficients(reshape(residual,[m,1]), &
            matmul(restrictions,rowspace),solution,ok)
        if (.not.ok) return
        base=estimate+matmul(rowspace,solution(:,1))
        residual=matmul(restrictions,base)-target
        ok=all(ieee_is_finite(base))
        if (.not.ok) return
        ! Check feasibility in coefficient units, NOT in the raw units of
        ! each restriction row (which may vary by many orders of magnitude).
        scale=max(1.0_dp,norm2(base))
        do i=1,m
            rownorm=norm2(restrictions(i,:))
            if (rownorm<=tiny(1.0_dp)) then
                ok=.false.
                return
            end if
            if (abs(residual(i))/rownorm>1.0e-9_dp*max(scale,abs(target(i))/rownorm)) then
                ok=.false.
                return
            end if
        end do
    end subroutine vecm_affine_coordinates

    subroutine vecm_orthonormal_subspaces(g, q, qperp, ok)
        !! Orthonormalize an adjustment-space basis and construct its complement.
        real(dp), intent(in) :: g(:,:)              !! allowed alpha column space (k,s)
        real(dp), allocatable, intent(out) :: q(:,:) !! orthonormal basis (k,s)
        real(dp), allocatable, intent(out) :: qperp(:,:) !! orthogonal complement (k,k-s)
        logical, intent(out) :: ok                   !! true if input is full column rank
        real(dp), allocatable :: v(:)
        integer :: k,s,i,j,pass,nfound
        real(dp) :: mag
        k=size(g,1)
        s=size(g,2)
        ok=.false.
        if (k<1 .or. s<1 .or. s>k) return
        if (.not.all(ieee_is_finite(g))) return
        allocate(q(k,s),qperp(k,k-s),v(k))
        q=0.0_dp
        qperp=0.0_dp
        do i=1,s
            mag=norm2(g(:,i))
            if (.not.ieee_is_finite(mag) .or. mag<=tiny(1.0_dp)) return
            ! Normalize input columns first: neither small nor large units
            ! should change the rank decision for the restriction subspace.
            v=g(:,i)/mag
            do pass=1,2
                do j=1,i-1
                    v=v-dot_product(q(:,j),v)*q(:,j)
                end do
            end do
            mag=norm2(v)
            if (mag<=1.0e-10_dp) return
            q(:,i)=v/mag
        end do
        nfound=0
        do i=1,k
            if (nfound==k-s) exit
            v=0.0_dp
            v(i)=1.0_dp
            do pass=1,2
                do j=1,s
                    v=v-dot_product(q(:,j),v)*q(:,j)
                end do
                do j=1,nfound
                    v=v-dot_product(qperp(:,j),v)*qperp(:,j)
                end do
            end do
            mag=sqrt(dot_product(v,v))
            if (mag<=1.0e-9_dp) cycle
            nfound=nfound+1
            qperp(:,nfound)=v/mag
        end do
        ok=nfound==k-s
    end subroutine vecm_orthonormal_subspaces

    function vecm_lr_joint(self, adjustment_basis, restrictions, q, maxiter, nstarts) result(test)
        !! H0: alpha lies in col(G), R vec(beta_free)=q, simultaneously.
        !! For fixed beta, profile out the unrestricted covariance and short-run
        !! coefficients after conditioning allowed changes on excluded changes.
        !! Gaussian LR degrees of freedom = r*(k-dim(G)) + rank(R).
        class(vecm_results), intent(in) :: self        !! fitted unrestricted model
        real(dp), intent(in) :: adjustment_basis(:,:) !! G, (k,s), full column rank
        real(dp), intent(in) :: restrictions(:,:)    !! R, (nrestr,(h-r)*r)
        real(dp), intent(in) :: q(:)                 !! null R beta_free = q
        integer, optional, intent(in) :: maxiter      !! BFGS maximum steps, default 150
        integer, optional, intent(in) :: nstarts      !! deterministic optimizer starts, 1..32
        type(vecm_lr_results) :: test                !! joint LR and constrained estimates
        real(dp), allocatable :: g(:,:), gp(:,:), r0(:,:), r1(:,:), a(:,:), l(:,:), levels_adj(:,:)
        real(dp), allocatable :: s00(:,:),s01(:,:),s11(:,:), sa00(:,:),sa01(:,:),sa11(:,:)
        real(dp), allocatable :: cov_excl(:,:),chol(:,:),bnull(:,:)
        real(dp), allocatable :: xhat(:),x0(:),top(:,:),z(:),xfree(:),beta(:,:),alpha(:,:)
        real(dp) :: f0,f1,fextra,stat
        integer :: k,r,h,s,n,ncon,i,j,limit,its
        logical :: ok
        test%message='Invalid joint alpha/beta restrictions'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        k=self%neqs
        r=self%coint_rank
        h=size(self%normalized_coint,1)
        s=size(adjustment_basis,2)
        n=(h-r)*r
        ncon=size(restrictions,1)
        if (size(adjustment_basis,1)/=k .or. s<r .or. s>k) return
        if (n<1 .or. ncon<1 .or. ncon>n) return
        if (size(restrictions,2)/=n .or. size(q)/=ncon) return
        if (.not.all(ieee_is_finite(restrictions)) .or. .not.all(ieee_is_finite(q))) return
        limit=150
        if (present(maxiter)) limit=maxiter
        if (limit<1 .or. limit>10000) return
        if (present(nstarts)) then
            if (nstarts<1 .or. nstarts>32) return
        end if
        call vecm_orthonormal_subspaces(adjustment_basis,g,gp,ok)
        if (.not.ok) then
            test%message='Adjustment-space basis is rank deficient'
            return
        end if
        if (s==k) then
            test=self%lr_beta(restrictions,q,limit,nstarts)
            return
        end if
        xhat=reshape(self%normalized_coint(r+1:,:),[n])
        call vecm_affine_coordinates(restrictions,q,xhat,x0,bnull,ok)
        if (.not.ok) then
            test%message='Cointegration restrictions are dependent or ill-conditioned'
            test%status=vecm_status_ill_conditioned
            return
        end if
        call vecm_restriction_sample(self,r0,r1,ok)
        if (.not.ok) then
            test%message='Cannot reconstruct VECM likelihood sample'
            return
        end if
        call vecm_profile_moments(r0,r1,s00,s01,s11)
        call vecm_profile_nll(self%normalized_coint,s00,s01,s11,self%nobs,f0,alpha,ok)
        if (.not.ok) then
            test%message='Unrestricted Gaussian likelihood is singular'
            return
        end if
        l=matmul(r0,gp)
        call residualize(matmul(r0,g),l,a,ok)
        if (.not.ok) then
            test%message='Could not partial out excluded adjustment equations'
            return
        end if
        call residualize(r1,l,levels_adj,ok)
        if (.not.ok) then
            test%message='Could not partial out excluded innovation regressors'
            return
        end if
        call vecm_profile_moments(a,levels_adj,sa00,sa01,sa11)
        cov_excl=matmul(transpose(l),l)/real(self%nobs,dp)
        allocate(chol(k-s,k-s))
        call cholesky_lower_local(cov_excl,chol,ok)
        if (.not.ok) then
            test%message='Excluded innovation covariance is singular'
            return
        end if
        fextra=0.0_dp
        do j=1,k-s
            fextra=fextra+log(chol(j,j))
        end do
        fextra=fextra*real(self%nobs,dp)
        allocate(top(r,r))
        top=0.0_dp
        do i=1,r
            top(i,i)=1.0_dp
        end do
        call vecm_optimize_beta(x0,bnull,top,sa00,sa01,sa11,self%nobs,limit,z,its,ok, &
            nstarts=nstarts,starts_attempted=test%starts_attempted, &
            starts_converged=test%starts_converged,best_start=test%best_start, &
            gradient_inf_norm=test%gradient_inf_norm,total_iterations=test%total_iterations)
        test%iterations=its
        if (.not.ok) then
            test%status=vecm_status_optimizer_failed
            test%message='Joint restricted beta optimizer did not converge'
            return
        end if
        xfree=x0+matmul(bnull,z)
        allocate(beta(h,r))
        beta(1:r,:)=top
        beta(r+1:,:)=reshape(xfree,[h-r,r])
        call vecm_profile_nll(beta,sa00,sa01,sa11,self%nobs,f1,alpha,ok)
        if (.not.ok) then
            test%message='Joint restricted error covariance is singular'
            return
        end if
        stat=2.0_dp*(f1+fextra-f0)
        if (.not.ieee_is_finite(stat) .or. stat< -1.0e-5_dp) then
            test%message='Joint restrictions exceed unrestricted Gaussian likelihood'
            return
        end if
        test%statistic=max(0.0_dp,stat)
        test%df=(k-s)*r+ncon
        test%pvalue=gammaincc(0.5_dp*real(test%df,dp),0.5_dp*test%statistic)
        test%llf_unrestricted=self%llf
        test%llf_restricted=self%llf-0.5_dp*test%statistic
        test%alpha_restricted=matmul(g,alpha)
        test%beta_restricted=beta
        test%status=0
        test%message='OK'
    end function vecm_lr_joint


    function vecm_lr_weak_exogeneity_bootstrap(self, variables, replications, significance, seed) result(boot)
        !! Null-constrained residual bootstrap for alpha(variables,:)=0.
        !! Estimate the restricted Johansen VECM before resampling; simulation
        !! uses restricted alpha and beta and re-estimated nuisance regressors.
        class(vecm_results), intent(in) :: self       !! unrestricted VECM
        integer, intent(in) :: variables(:)          !! unique 1-based zero-loading rows
        integer, intent(in) :: replications           !! requested resamples, 10..10000
        real(dp), intent(in), optional :: significance !! test tail probability
        integer, intent(in), optional :: seed         !! deterministic local RNG seed
        type(vecm_lr_bootstrap_results) :: boot       !! observed LR, null distribution, quantiles
        real(dp), allocatable :: diff(:,:),levels(:,:),z(:,:),r0(:,:),r1(:,:)
        real(dp), allocatable :: excluded(:,:), active(:,:),level_adj(:,:),active_adj(:,:)
        real(dp), allocatable :: eig(:),vec(:,:),beta_null(:,:),alpha_null(:,:),design(:,:)
        real(dp), allocatable :: b_cond(:,:),b_short(:,:),restricted_resid(:,:),centered(:,:)
        real(dp), allocatable :: sim(:,:),level_row(:),short_row(:),dy(:),stats(:),sorted(:)
        integer, allocatable :: free_rows(:)
        type(vecm_results) :: refit
        type(vecm_lr_results) :: lr
        integer :: n,k,p,r,h,m,ns,ne,ni,inside,nshort,i,j,t,b,idx,dj,nok,exceed,neq
        integer(int64) :: rng,seed_value
        real(dp) :: level
        logical :: ci,li,co,lo,ok
        boot%message='Invalid weak-exogeneity bootstrap arguments'
        if (self%status/=0 .or. replications<10 .or. replications>10000) return
        boot%observed=self%lr_weak_exogeneity(variables)
        if (boot%observed%status/=0) then
            boot%message=boot%observed%message
            return
        end if
        level=0.05_dp
        if (present(significance)) level=significance
        if (.not.ieee_is_finite(level)) return
        if (level<=0.0_dp .or. level>=1.0_dp) return
        boot%significance=level
        boot%replications=replications
        seed_value=12345_int64
        if (present(seed)) seed_value=int(seed,int64)
        rng=modulo(seed_value,2147483646_int64)+1_int64

        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        r=self%coint_rank
        m=self%nobs
        neq=size(variables)
        ns=max(0,self%seasons-1)
        ne=size(self%exog,2)
        ni=size(self%exog_coint,2)
        ci=index(self%deterministic,'ci')>0
        li=index(self%deterministic,'li')>0
        co=index(self%deterministic,'co')>0
        lo=index(self%deterministic,'lo')>0
        inside=ni
        if (ci) inside=inside+1
        if (li) inside=inside+1
        h=k+inside
        nshort=k*p+ns+ne
        if (co) nshort=nshort+1
        if (lo) nshort=nshort+1
        if (r<1 .or. k-neq<r .or. m/=n-p-1) return
        allocate(free_rows(k-neq))
        j=0
        do i=1,k
            if (any(variables==i)) cycle
            j=j+1
            free_rows(j)=i
        end do
        allocate(diff(m,k),levels(m,h),z(m,nshort),sim(n,k),level_row(h),short_row(nshort),dy(k))
        levels=0.0_dp
        z=0.0_dp
        do i=1,m
            t=p+i+1
            diff(i,:)=self%endog(t,:)-self%endog(t-1,:)
            levels(i,1:k)=self%endog(t-1,:)
            idx=k
            if (ci) then
                idx=idx+1
                levels(i,idx)=1.0_dp
            end if
            if (li) then
                idx=idx+1
                levels(i,idx)=real(t-1,dp)
            end if
            if (ni>0) levels(i,idx+1:idx+ni)=self%exog_coint(t-1,:)
            do j=1,p
                z(i,(j-1)*k+1:j*k)=self%endog(t-j,:)-self%endog(t-j-1,:)
            end do
            idx=k*p
            if (co) then
                idx=idx+1
                z(i,idx)=1.0_dp
            end if
            if (ns>0) then
                z(i,idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                idx=idx+ns
            end if
            if (lo) then
                idx=idx+1
                z(i,idx)=real(t,dp)
            end if
            if (ne>0) z(i,idx+1:idx+ne)=self%exog(t,:)
        end do
        call residualize(diff,z,r0,ok)
        if (.not.ok) then
            boot%message='Could not residualize the differenced observations'
            return
        end if
        call residualize(levels,z,r1,ok)
        if (.not.ok) then
            boot%message='Could not residualize the lagged levels'
            return
        end if
        excluded=r0(:,variables)
        active=r0(:,free_rows)
        call residualize(active,excluded,active_adj,ok)
        if (.not.ok) then
            boot%message='Excluded VECM innovations are singular'
            return
        end if
        call residualize(r1,excluded,level_adj,ok)
        if (.not.ok) then
            boot%message='Could not condition lagged levels on excluded equations'
            return
        end if
        call canonical_pairs(active_adj,level_adj,eig,vec,ok)
        if (.not.ok) then
            boot%message='Restricted weak-exogeneity eigenproblem failed'
            return
        end if
        beta_null=vec(:,1:r)
        allocate(design(m,r+neq))
        design(:,1:r)=matmul(r1,beta_null)
        design(:,r+1:)=excluded
        call regression_coefficients(active,design,b_cond,ok)
        if (.not.ok) then
            boot%message='Restricted adjustment regression is singular'
            return
        end if
        allocate(alpha_null(k,r))
        alpha_null=0.0_dp
        alpha_null(free_rows,:)=transpose(b_cond(1:r,:))
        call regression_coefficients(diff-matmul(matmul(levels,beta_null),transpose(alpha_null)),z,b_short,ok)
        if (.not.ok) then
            boot%message='Restricted short-run regression is singular'
            return
        end if
        restricted_resid=diff-matmul(matmul(levels,beta_null),transpose(alpha_null))-matmul(z,b_short)
        centered=restricted_resid-spread(sum(restricted_resid,dim=1)/real(m,dp),dim=1,ncopies=m)
        allocate(stats(replications),sorted(replications))
        nok=0
        exceed=0
        do b=1,replications
            sim(1:p+1,:)=self%endog(1:p+1,:)
            do t=p+2,n
                rng=modulo(48271_int64*rng,2147483647_int64)
                dj=1+int(modulo(rng,int(m,int64)))
                level_row(1:k)=sim(t-1,:)
                idx=k
                if (ci) then
                    idx=idx+1
                    level_row(idx)=1.0_dp
                end if
                if (li) then
                    idx=idx+1
                    level_row(idx)=real(t-1,dp)
                end if
                if (ni>0) level_row(idx+1:idx+ni)=self%exog_coint(t-1,:)
                do j=1,p
                    short_row((j-1)*k+1:j*k)=sim(t-j,:)-sim(t-j-1,:)
                end do
                idx=k*p
                if (co) then
                    idx=idx+1
                    short_row(idx)=1.0_dp
                end if
                if (ns>0) then
                    short_row(idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                    idx=idx+ns
                end if
                if (lo) then
                    idx=idx+1
                    short_row(idx)=real(t,dp)
                end if
                if (ne>0) short_row(idx+1:idx+ne)=self%exog(t,:)
                dy=matmul(alpha_null,matmul(transpose(beta_null),level_row))+matmul(short_row,b_short)
                sim(t,:)=sim(t-1,:)+dy+centered(dj,:)
            end do
            if (.not.all(ieee_is_finite(sim))) cycle
            refit=vecm_fit(sim,p,r,deterministic=trim(self%deterministic), &
                exog=self%exog,exog_coint=self%exog_coint, &
                seasons=self%seasons,first_season=self%first_season)
            if (refit%status/=0) cycle
            lr=refit%lr_weak_exogeneity(variables)
            if (lr%status/=0) cycle
            if (.not.ieee_is_finite(lr%statistic)) cycle
            nok=nok+1
            stats(nok)=lr%statistic
            if (lr%statistic>=boot%observed%statistic) exceed=exceed+1
        end do
        boot%successful=nok
        if (nok<max(5,(replications+1)/2)) then
            boot%message='Fewer than half the restricted bootstrap fits succeeded'
            return
        end if
        boot%statistics=stats(1:nok)
        boot%pvalue=real(exceed+1,dp)/real(nok+1,dp)
        sorted(1:nok)=stats(1:nok)
        call sort_ascending(sorted(1:nok))
        boot%critical_values=[empirical_quantile(sorted(1:nok),.90_dp), &
            empirical_quantile(sorted(1:nok),.95_dp),empirical_quantile(sorted(1:nok),.99_dp)]
        boot%critical_value=empirical_quantile(sorted(1:nok),1.0_dp-level)
        boot%status=0
        boot%message='OK'
    end function vecm_lr_weak_exogeneity_bootstrap


    function vecm_wald_alpha_coefficients(self, equations, columns, q) result(test)
        !! Sparse coefficient restrictions alpha(equations(j),columns(j))=q(j).
        !! These restrictions use the same covariance as wald_alpha_joint;
        !! unlike lr_joint, this test is asymptotic Wald, not an LR test.
        class(vecm_results), intent(in) :: self   !! fitted unrestricted VECM
        integer, intent(in) :: equations(:)       !! 1-based dependent-variable indices
        integer, intent(in) :: columns(:)         !! 1-based cointegration columns
        real(dp), intent(in), optional :: q(:)    !! hypothesized values, default zero
        type(vecm_wald_results) :: test          !! joint chi-square Wald result
        real(dp), allocatable :: restrictions(:,:)
        integer :: j,n,k,r
        test%message='Invalid sparse alpha coefficient restrictions'
        k=self%neqs
        r=self%coint_rank
        n=size(equations)
        if (self%status/=0 .or. r<1 .or. n<1 .or. n>k*r) return
        if (size(columns)/=n) return
        if (any(equations<1) .or. any(equations>k)) return
        if (any(columns<1) .or. any(columns>r)) return
        if (present(q)) then
            if (size(q)/=n) return
            if (.not.all(ieee_is_finite(q))) return
        end if
        allocate(restrictions(n,k*r))
        restrictions=0.0_dp
        do j=1,n
            restrictions(j,(columns(j)-1)*k+equations(j))=1.0_dp
        end do
        if (present(q)) then
            test=self%wald_alpha_joint(restrictions,q)
        else
            test=self%wald_alpha_joint(restrictions)
        end if
    end function vecm_wald_alpha_coefficients

    function vecm_lr_joint_bootstrap(self, adjustment_basis, restrictions, q, &
                                     replications, significance, seed, maxiter, nstarts) result(boot)
        !! Null-constrained residual-bootstrap calibration of simultaneous alpha
        !! and normalized-beta LR restrictions. The observed test and every
        !! bootstrap refit use the SAME restrictions and profile-likelihood
        !! optimizer. Simulate from the JOINTLY restricted MLE, not from the
        !! unrestricted VECM nor from separate null fits.
        class(vecm_results), intent(in) :: self              !! unrestricted fitted VECM
        real(dp), intent(in) :: adjustment_basis(:,:)        !! alpha allowed subspace (k,s)
        real(dp), intent(in) :: restrictions(:,:)            !! beta-free restriction matrix
        real(dp), intent(in) :: q(:)                         !! beta restriction targets
        integer, intent(in) :: replications                   !! draws, 10..10000
        real(dp), intent(in), optional :: significance       !! test level (0,1); default 0.05
        integer, intent(in), optional :: seed                !! local RNG seed, default 12345
        integer, intent(in), optional :: maxiter             !! BFGS limit for each joint LR
        integer, intent(in), optional :: nstarts             !! deterministic starts per restricted fit, 1..32
        type(vecm_lr_bootstrap_results) :: boot               !! observed and calibrated test
        type(vecm_results) :: refit
        type(vecm_lr_results) :: lr
        real(dp), allocatable :: diff(:,:), levels(:,:), z(:,:), alpha_null(:,:),beta_null(:,:)
        real(dp), allocatable :: b_short(:,:), resid(:,:), centered(:,:)
        real(dp), allocatable :: sim(:,:), level_row(:), short_row(:), dy(:), stats(:), sorted(:)
        real(dp), allocatable :: cov(:,:), chol(:,:)
        integer :: n,k,p,r,h,m,nshort,ns,ne,ni,t,j,b,dj,idx,nok,exceed,limit
        integer(int64) :: rng,seed_value
        real(dp) :: level,ll_null,logdet
        logical :: ci,li,co,lo,ok

        boot%message='Invalid joint alpha/beta LR bootstrap inputs'
        if (self%status/=0 .or. replications<10 .or. replications>10000) return
        level=0.05_dp
        if (present(significance)) level=significance
        if (.not.ieee_is_finite(level)) return
        if (level<=0.0_dp .or. level>=1.0_dp) return
        limit=150
        if (present(maxiter)) limit=maxiter
        if (limit<1 .or. limit>10000) return
        if (present(nstarts)) then
            if (nstarts<1 .or. nstarts>32) return
        end if
        boot%observed=self%lr_joint(adjustment_basis,restrictions,q,limit,nstarts)
        if (boot%observed%status/=0) then
            boot%message=boot%observed%message
            return
        end if
        boot%significance=level
        boot%replications=replications
        seed_value=12345_int64
        if (present(seed)) seed_value=int(seed,int64)
        rng=modulo(seed_value,2147483646_int64)+1_int64

        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        r=self%coint_rank
        m=self%nobs
        ns=max(0,self%seasons-1)
        ne=size(self%exog,2)
        ni=size(self%exog_coint,2)
        ci=index(self%deterministic,'ci')>0
        li=index(self%deterministic,'li')>0
        co=index(self%deterministic,'co')>0
        lo=index(self%deterministic,'lo')>0
        h=k+ni
        if (ci) h=h+1
        if (li) h=h+1
        nshort=k*p+ns+ne
        if (co) nshort=nshort+1
        if (lo) nshort=nshort+1
        if (m/=n-p-1 .or. p<0 .or. r<1) return
        if (size(boot%observed%beta_restricted,1)/=h) return
        beta_null=boot%observed%beta_restricted
        alpha_null=boot%observed%alpha_restricted
        allocate(diff(m,k),levels(m,h),z(m,nshort),sim(n,k), &
                 level_row(h),short_row(nshort),dy(k))
        levels=0.0_dp
        z=0.0_dp
        do j=1,m
            t=p+j+1
            diff(j,:)=self%endog(t,:)-self%endog(t-1,:)
            levels(j,1:k)=self%endog(t-1,:)
            idx=k
            if (ci) then
                idx=idx+1
                levels(j,idx)=1.0_dp
            end if
            if (li) then
                idx=idx+1
                levels(j,idx)=real(t-1,dp)
            end if
            if (ni>0) levels(j,idx+1:idx+ni)=self%exog_coint(t-1,:)
            do b=1,p
                z(j,(b-1)*k+1:b*k)=self%endog(t-b,:)-self%endog(t-b-1,:)
            end do
            idx=k*p
            if (co) then
                idx=idx+1
                z(j,idx)=1.0_dp
            end if
            if (ns>0) then
                z(j,idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                idx=idx+ns
            end if
            if (lo) then
                idx=idx+1
                z(j,idx)=real(t,dp)
            end if
            if (ne>0) z(j,idx+1:idx+ne)=self%exog(t,:)
        end do
        call regression_coefficients(diff-matmul(matmul(levels,beta_null), &
            transpose(alpha_null)),z,b_short,ok)
        if (.not.ok) then
            boot%message='Restricted short-run regression is singular'
            return
        end if
        resid=diff-matmul(matmul(levels,beta_null),transpose(alpha_null))-matmul(z,b_short)
        cov=matmul(transpose(resid),resid)/real(m,dp)
        allocate(chol(k,k))
        call cholesky_lower_local(cov,chol,ok)
        if (.not.ok) then
            boot%message='Restricted residual covariance is singular'
            return
        end if
        logdet=0.0_dp
        do j=1,k
            logdet=logdet+2.0_dp*log(chol(j,j))
        end do
        ll_null=-0.5_dp*real(m,dp)*(real(k,dp)*(log(2.0_dp*pi)+1.0_dp)+logdet)
        if (abs(ll_null-boot%observed%llf_restricted)>1.0e-3_dp) then
            boot%message='Restricted simulation coefficients disagree with LR likelihood'
            return
        end if
        centered=resid-spread(sum(resid,dim=1)/real(m,dp),dim=1,ncopies=m)
        allocate(stats(replications),sorted(replications))
        nok=0
        exceed=0
        do b=1,replications
            sim(1:p+1,:)=self%endog(1:p+1,:)
            do t=p+2,n
                rng=modulo(48271_int64*rng,2147483647_int64)
                dj=1+int(modulo(rng,int(m,int64)))
                level_row(1:k)=sim(t-1,:)
                idx=k
                if (ci) then
                    idx=idx+1
                    level_row(idx)=1.0_dp
                end if
                if (li) then
                    idx=idx+1
                    level_row(idx)=real(t-1,dp)
                end if
                if (ni>0) level_row(idx+1:idx+ni)=self%exog_coint(t-1,:)
                do j=1,p
                    short_row((j-1)*k+1:j*k)=sim(t-j,:)-sim(t-j-1,:)
                end do
                idx=k*p
                if (co) then
                    idx=idx+1
                    short_row(idx)=1.0_dp
                end if
                if (ns>0) then
                    short_row(idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                    idx=idx+ns
                end if
                if (lo) then
                    idx=idx+1
                    short_row(idx)=real(t,dp)
                end if
                if (ne>0) short_row(idx+1:idx+ne)=self%exog(t,:)
                dy=matmul(alpha_null,matmul(transpose(beta_null),level_row))+matmul(short_row,b_short)
                sim(t,:)=sim(t-1,:)+dy+centered(dj,:)
            end do
            if (.not.all(ieee_is_finite(sim))) cycle
            refit=vecm_fit(sim,p,r,deterministic=trim(self%deterministic), &
                           exog=self%exog,exog_coint=self%exog_coint, &
                           seasons=self%seasons,first_season=self%first_season)
            if (refit%status/=0) cycle
            lr=refit%lr_joint(adjustment_basis,restrictions,q,limit,nstarts)
            if (lr%status/=0) cycle
            if (.not.ieee_is_finite(lr%statistic)) cycle
            nok=nok+1
            stats(nok)=lr%statistic
            if (lr%statistic>=boot%observed%statistic) exceed=exceed+1
        end do
        boot%successful=nok
        if (nok<max(5,(replications+1)/2)) then
            boot%message='Fewer than half of the joint restricted bootstrap fits succeeded'
            return
        end if
        boot%statistics=stats(1:nok)
        boot%pvalue=real(exceed+1,dp)/real(nok+1,dp)
        sorted(1:nok)=stats(1:nok)
        call sort_ascending(sorted(1:nok))
        boot%critical_values=[empirical_quantile(sorted(1:nok),0.90_dp), &
            empirical_quantile(sorted(1:nok),0.95_dp),empirical_quantile(sorted(1:nok),0.99_dp)]
        boot%critical_value=empirical_quantile(sorted(1:nok),1.0_dp-level)
        boot%status=0
        boot%message='OK'
    end function vecm_lr_joint_bootstrap


    subroutine vecm_alpha_beta_objective(x, alpha_base, alpha_basis, top, s00, s01, s11, m, &
                                          f, gradient, valid, beta_base, beta_basis, joint_base, joint_basis)
        !! Concentrated Gaussian likelihood after partialling out short-run terms.
        !! Simultaneously optimize alpha within an affine linear restriction and
        !! the free coefficients of normalized beta (top r rows are identity).
        !! The gradient is analytic, avoiding expensive finite differences.
        real(dp), intent(in) :: x(:)                !! free alpha coordinates, then free beta entries
        real(dp), intent(in) :: alpha_base(:)       !! feasible vectorized alpha, shape k*r
        real(dp), intent(in) :: alpha_basis(:,:)    !! orthonormal nullspace of R, (k*r,nfree)
        real(dp), intent(in) :: top(:,:)            !! normalized leading beta block, (r,r)
        real(dp), intent(in) :: s00(:,:)            !! covariance of residualized changes (k,k)
        real(dp), intent(in) :: s01(:,:)            !! cross covariance of changes and levels (k,h)
        real(dp), intent(in) :: s11(:,:)            !! covariance of residualized levels (h,h)
        integer, intent(in) :: m                    !! number of effective observations
        real(dp), intent(out) :: f                  !! profiled negative Gaussian log likelihood
        real(dp), allocatable, intent(out) :: gradient(:) !! derivatives of f w.r.t. free parameters
        logical, intent(out) :: valid              !! true if covariance is nonsingular SPD
        real(dp), optional, intent(in) :: beta_base(:)  !! feasible free beta entries, if restricted
        real(dp), optional, intent(in) :: beta_basis(:,:) !! nullspace of free beta restrictions
        real(dp), optional, intent(in) :: joint_base(:)   !! feasible vec(alpha),vec(beta_free) together
        real(dp), optional, intent(in) :: joint_basis(:,:) !! nullspace of coupled joint linear restrictions
        real(dp), allocatable :: alpha(:,:), beta(:,:), u(:,:), v(:,:), cov(:,:), chol(:,:)
        real(dp), allocatable :: da(:,:),db(:,:),tmp(:,:),theta(:),gfull(:),sol(:,:)
        type(vecm_condition_results) :: condition
        integer :: k, r, h, na, nb, j
        valid=.false.
        f=huge(1.0_dp)*1.0e-30_dp
        k=size(s00,1)
        r=size(top,1)
        h=size(s11,1)
        na=size(alpha_basis,2)
        nb=(h-r)*r
        if (present(joint_basis)) then
            if (.not.present(joint_base)) return
            if (size(joint_base)/=k*r+nb) return
            if (size(joint_basis,1)/=k*r+nb) return
            if (size(x)/=size(joint_basis,2)) return
            allocate(alpha(k,r),beta(h,r),gradient(size(x)))
            theta=joint_base+matmul(joint_basis,x)
            alpha=reshape(theta(1:k*r),[k,r])
            beta(1:r,:)=top
            if (h>r) beta(r+1:h,:)=reshape(theta(k*r+1:),[h-r,r])
        else
            if (present(beta_basis)) then
                if (.not.present(beta_base)) return
                if (size(beta_basis,1)/=(h-r)*r .or. size(beta_base)/=(h-r)*r) return
                nb=size(beta_basis,2)
            end if
            if (size(x)/=na+nb .or. size(alpha_base)/=k*r) return
            allocate(alpha(k,r),beta(h,r),gradient(na+nb))
            alpha=reshape(alpha_base+matmul(alpha_basis,x(1:na)),[k,r])
            beta(1:r,:)=top
            if (h>r) then
                if (present(beta_basis)) then
                    beta(r+1:h,:)=reshape(beta_base+matmul(beta_basis,x(na+1:)),[h-r,r])
                else
                    beta(r+1:h,:)=reshape(x(na+1:),[h-r,r])
                end if
            end if
        end if
        gradient=0.0_dp
        u=matmul(s01,beta)
        v=matmul(transpose(beta),matmul(s11,beta))
        tmp=matmul(alpha,v)
        cov=s00-matmul(u,transpose(alpha))-matmul(alpha,transpose(u))+ &
            matmul(tmp,transpose(alpha))
        cov=0.5_dp*(cov+transpose(cov))
        allocate(chol(k,k))
        call cholesky_lower_local(cov,chol,valid)
        if (.not.valid) return
        f=0.0_dp
        do j=1,k
            f=f+log(chol(j,j))
        end do
        f=real(m,dp)*f
        condition=vecm_covariance_diagnostics(cov)
        if (condition%status/=vecm_status_ok) then
            valid=.false.
            return
        end if
        call spd_solve_scaled(cov,u-tmp,da,valid)
        if (.not.valid) return
        da=-real(m,dp)*da
        if (h>r) then
            call spd_solve_scaled(cov,alpha,sol,valid)
            if (.not.valid) return
            db=-real(m,dp)*matmul(transpose(s01)- &
                matmul(s11,matmul(beta,transpose(alpha))),sol)
        end if
        if (present(joint_basis)) then
            allocate(gfull(k*r+(h-r)*r))
            gfull(1:k*r)=reshape(da,[k*r])
            if (h>r) gfull(k*r+1:)=reshape(db(r+1:h,:),[(h-r)*r])
            gradient=matmul(transpose(joint_basis),gfull)
        else
            gradient(1:na)=matmul(transpose(alpha_basis),reshape(da,[k*r]))
            if (nb>0) then
                if (present(beta_basis)) then
                    gradient(na+1:)=matmul(transpose(beta_basis),reshape(db(r+1:h,:),[(h-r)*r]))
                else
                    gradient(na+1:)=reshape(db(r+1:h,:),[nb])
                end if
            end if
        end if
        valid=ieee_is_finite(f) .and. all(ieee_is_finite(gradient))
    end subroutine vecm_alpha_beta_objective

    subroutine vecm_bfgs_alpha_beta_single(xinit, alpha_base, alpha_basis, top, s00, s01, s11, m, &
                                        maxiter, xopt, iterations, converged, beta_base, beta_basis, joint_base, joint_basis)
        !! Dense BFGS for constrained alpha and unrestricted normalized beta.
        real(dp), intent(in) :: xinit(:)            !! initial free parameter vector
        real(dp), intent(in) :: alpha_base(:)       !! particular feasible vec(alpha)
        real(dp), intent(in) :: alpha_basis(:,:)    !! nullspace of alpha constraints
        real(dp), intent(in) :: top(:,:)            !! fixed leading beta normalization
        real(dp), intent(in) :: s00(:,:), s01(:,:), s11(:,:) !! residualized covariance moments
        integer, intent(in) :: m                    !! effective observations
        integer, intent(in) :: maxiter              !! maximum BFGS iterations
        real(dp), allocatable, intent(out) :: xopt(:) !! optimized free parameters
        integer, intent(out) :: iterations         !! iterations attempted
        logical, intent(out) :: converged          !! gradient/step convergence
        real(dp), optional, intent(in) :: beta_base(:)  !! feasible normalized beta-free vector
        real(dp), optional, intent(in) :: beta_basis(:,:) !! beta-free affine nullspace
        real(dp), optional, intent(in) :: joint_base(:) !! coupled joint linear affine point
        real(dp), optional, intent(in) :: joint_basis(:,:) !! coupled nullspace
        real(dp), allocatable :: hess_inv(:,:), g(:), gnext(:), direction(:), &
                                 trial(:), stepvec(:), yvec(:), hy(:)
        real(dp) :: f, fnext, step, slope, ys, curvature, coeff, norm_g
        integer :: n, i, j, iter, ls
        logical :: valid, accepted
        n=size(xinit)
        xopt=xinit
        converged=.false.
        iterations=0
        call vecm_alpha_beta_objective(xopt,alpha_base,alpha_basis,top,s00,s01,s11,m,f,g,valid, &
            beta_base,beta_basis,joint_base,joint_basis)
        if (.not.valid) return
        if (n==0) then
            converged=.true.
            return
        end if
        allocate(hess_inv(n,n),trial(n),direction(n))
        hess_inv=0.0_dp
        do i=1,n
            hess_inv(i,i)=1.0_dp/real(max(m,1),dp)
        end do
        do iter=1,maxiter
            iterations=iter
            norm_g=maxval(abs(g))
            if (norm_g<2.0e-5_dp) then
                converged=.true.
                exit
            end if
            direction=-matmul(hess_inv,g)
            slope=dot_product(direction,g)
            if (slope>=-1.0e-14_dp) then
                direction=-g/real(max(1,m),dp)
                slope=dot_product(direction,g)
                hess_inv=0.0_dp
                do i=1,n
                    hess_inv(i,i)=1.0_dp/real(max(1,m),dp)
                end do
            end if
            step=1.0_dp
            accepted=.false.
            do ls=1,40
                trial=xopt+step*direction
                call vecm_alpha_beta_objective(trial,alpha_base,alpha_basis,top, &
                    s00,s01,s11,m,fnext,gnext,valid,beta_base,beta_basis,joint_base,joint_basis)
                if (valid) then
                    if (fnext<=f+1.0e-4_dp*step*slope) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not.accepted) then
                if (norm_g<1.0e-3_dp) converged=.true.
                exit
            end if
            stepvec=trial-xopt
            yvec=gnext-g
            ys=dot_product(yvec,stepvec)
            if (ys>1.0e-12_dp*sqrt(dot_product(yvec,yvec)*dot_product(stepvec,stepvec))) then
                hy=matmul(hess_inv,yvec)
                curvature=dot_product(yvec,hy)
                coeff=(1.0_dp+curvature/ys)/ys
                do j=1,n
                    do i=1,n
                        hess_inv(i,j)=hess_inv(i,j)+coeff*stepvec(i)*stepvec(j)- &
                            (stepvec(i)*hy(j)+hy(i)*stepvec(j))/ys
                    end do
                end do
            end if
            xopt=trial
            g=gnext
            f=fnext
            if (maxval(abs(g))<2.0e-5_dp) then
                converged=.true.
                exit
            end if
        end do
    end subroutine vecm_bfgs_alpha_beta_single

    subroutine vecm_optimize_alpha_beta(xinit, alpha_base, alpha_basis, top, s00, s01, s11, m, &
                                        maxiter, xopt, iterations, converged, beta_base, beta_basis, &
                                        joint_base, joint_basis, nstarts, starts_attempted, &
                                        starts_converged, best_start, gradient_inf_norm, total_iterations)
        !! Deterministic multiple starting points for the existing local BFGS.
        !! The FIRST start is unchanged, preserving v0.22.0 behavior when
        !! nstarts is omitted or equals one. All points remain in the affine
        !! nullspace coordinates, so linear constraints hold by construction.
        !! A successful result is the lowest objective among converged starts;
        !! incomplete local optimizations are never silently accepted.
        real(dp), intent(in) :: xinit(:)                 !! first feasible nullspace coordinates
        real(dp), intent(in) :: alpha_base(:)            !! feasible adjustment vector
        real(dp), intent(in) :: alpha_basis(:,:)         !! adjustment nullspace matrix
        real(dp), intent(in) :: top(:,:)                 !! fixed normalized beta block
        real(dp), intent(in) :: s00(:,:), s01(:,:), s11(:,:) !! sample profile moments
        integer, intent(in) :: m                        !! effective sample size
        integer, intent(in) :: maxiter                  !! maximum iterations per starting point
        real(dp), allocatable, intent(out) :: xopt(:)   !! best converged free coordinates
        integer, intent(out) :: iterations             !! BFGS iterations of selected solution
        logical, intent(out) :: converged              !! true if any start converged
        real(dp), optional, intent(in) :: beta_base(:) !! constrained beta free entries
        real(dp), optional, intent(in) :: beta_basis(:,:) !! beta free-coordinate basis
        real(dp), optional, intent(in) :: joint_base(:) !! coupled affine feasible vector
        real(dp), optional, intent(in) :: joint_basis(:,:) !! coupled nullspace basis
        integer, optional, intent(in) :: nstarts       !! number of starts, 1..32
        integer, optional, intent(out) :: starts_attempted !! attempted starting points
        integer, optional, intent(out) :: starts_converged !! converged local solutions
        integer, optional, intent(out) :: best_start  !! 1-based index of best converged start
        real(dp), optional, intent(out) :: gradient_inf_norm !! selected projected gradient norm
        integer, optional, intent(out) :: total_iterations !! total BFGS iterations
        real(dp), allocatable :: start(:), candidate(:), g(:), best_g(:)
        real(dp) :: f, fbest, angle, amplitude, gbest
        integer :: count, s, j, its, it_sum, success, chosen, best_its
        logical :: ok, valid, found
        count=1
        if (present(nstarts)) count=max(1,min(32,nstarts))
        ! No alternative starts exist for a zero-dimensional feasible space.
        if (size(xinit)==0) count=1
        if (present(starts_attempted)) starts_attempted=count
        if (present(starts_converged)) starts_converged=0
        if (present(best_start)) best_start=0
        if (present(gradient_inf_norm)) gradient_inf_norm=huge(1.0_dp)
        if (present(total_iterations)) total_iterations=0
        converged=.false.
        found=.false.
        xopt=xinit
        iterations=0
        it_sum=0
        success=0
        chosen=0
        best_its=0
        fbest=huge(1.0_dp)
        gbest=huge(1.0_dp)
        do s=1,count
            start=xinit
            if (s>1) then
                ! Quasi-periodic deterministic perturbations avoid consuming
                ! RANDOM_NUMBER state, and scale coordinates independently.
                do j=1,size(start)
                    angle=real(17*s+11*j,dp)*0.7548776662466927_dp
                    amplitude=0.10_dp+0.06_dp*real(mod(s-2,4),dp)
                    start(j)=start(j)+amplitude*(0.2_dp+abs(start(j)))*sin(angle)
                end do
            end if
            call vecm_bfgs_alpha_beta_single(start,alpha_base,alpha_basis,top,s00,s01,s11,m, &
                maxiter,candidate,its,ok,beta_base,beta_basis,joint_base,joint_basis)
            it_sum=it_sum+its
            if (.not.ok) cycle
            call vecm_alpha_beta_objective(candidate,alpha_base,alpha_basis,top,s00,s01,s11, &
                m,f,g,valid,beta_base,beta_basis,joint_base,joint_basis)
            if (.not.valid) cycle
            success=success+1
            if (.not.found .or. f<fbest) then
                xopt=candidate
                fbest=f
                best_its=its
                chosen=s
                gbest=0.0_dp
                if (size(g)>0) gbest=maxval(abs(g))
                found=.true.
            end if
        end do
        converged=found
        iterations=best_its
        if (present(starts_converged)) starts_converged=success
        if (present(best_start)) best_start=chosen
        if (present(gradient_inf_norm)) gradient_inf_norm=gbest
        if (present(total_iterations)) total_iterations=it_sum
    end subroutine vecm_optimize_alpha_beta

    function vecm_lr_alpha_beta(self, alpha_restrictions, alpha_q, &
                                beta_restrictions, beta_q, maxiter, nstarts) result(test)
        !! Gaussian LR for simultaneous affine restrictions on alpha and beta:
        !! R_alpha vec(alpha)=alpha_q, R_beta vec(beta_free)=beta_q.
        !! beta_free consists of rows r+1:h of the normalized cointegration
        !! matrix (its leading r-by-r block is the identity). Vectorization
        !! follows Fortran column-major ordering. The unrestricted nuisance
        !! regression and the full residual covariance are profiled out.
        !! Each matrix may have zero rows, but at least one restriction is needed.
        !! The constrained likelihood is a local BFGS optimum; convergence is
        !! reported explicitly rather than treating failed optimization as a test.
        class(vecm_results), intent(in) :: self          !! fitted unrestricted VECM
        real(dp), intent(in) :: alpha_restrictions(:,:) !! (na,k*r) adjustment constraints
        real(dp), intent(in) :: alpha_q(:)              !! alpha target vector, length na
        real(dp), intent(in) :: beta_restrictions(:,:)  !! (nb,(h-r)*r) free-beta constraints
        real(dp), intent(in) :: beta_q(:)               !! beta target vector, length nb
        integer, optional, intent(in) :: maxiter        !! optimizer limit, default 250
        integer, optional, intent(in) :: nstarts            !! deterministic local starts, 1..32 (default 1)
        type(vecm_lr_results) :: test                    !! LR, chi-square df, constrained fits
        real(dp), allocatable :: r0(:,:),r1(:,:),s00(:,:),s01(:,:),s11(:,:)
        real(dp), allocatable :: a_hat(:),b_hat(:),a_base(:),b_base(:),a_basis(:,:),b_basis(:,:)
        real(dp), allocatable :: a_row(:,:),b_row(:,:),gram(:,:),inverse(:,:)
        real(dp), allocatable :: x(:),xopt(:),top(:,:),alpha(:,:),beta(:,:),alpha_un(:,:),gradient(:)
        real(dp) :: f0,f1,statistic
        integer :: k,r,h,ka,kb,nra,nrb,fa,fb,i,iterations,limit
        logical :: ok
        test%message='Invalid joint linear alpha/beta restrictions'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        k=self%neqs
        r=self%coint_rank
        h=size(self%normalized_coint,1)
        ka=k*r
        kb=(h-r)*r
        nra=size(alpha_restrictions,1)
        nrb=size(beta_restrictions,1)
        if (nra+nrb<1 .or. nra>ka .or. nrb>kb) return
        if (size(alpha_restrictions,2)/=ka .or. size(beta_restrictions,2)/=kb) return
        if (size(alpha_q)/=nra .or. size(beta_q)/=nrb) return
        if (.not.all(ieee_is_finite(alpha_restrictions))) return
        if (.not.all(ieee_is_finite(beta_restrictions))) return
        if (.not.all(ieee_is_finite(alpha_q)) .or. .not.all(ieee_is_finite(beta_q))) return
        limit=250
        if (present(maxiter)) limit=maxiter
        if (limit<1 .or. limit>10000) return
        if (present(nstarts)) then
            if (nstarts<1 .or. nstarts>32) return
        end if
        a_hat=reshape(self%alpha,[ka])
        b_hat=reshape(self%normalized_coint(r+1:h,:),[kb])
        a_base=a_hat
        b_base=b_hat
        if (nra>0) then
            call vecm_orthonormal_subspaces(transpose(alpha_restrictions),a_row,a_basis,ok)
            if (.not.ok) then
                test%message='Adjustment coefficient restrictions have dependent rows'
                return
            end if
            call vecm_affine_coordinates(alpha_restrictions,alpha_q,a_hat,a_base,a_basis,ok)
            if (.not.ok) then
                test%message='Adjustment restrictions are dependent or ill-conditioned'
                test%status=vecm_status_ill_conditioned
                return
            end if
        else
            allocate(a_basis(ka,ka))
            a_basis=0.0_dp
            do i=1,ka
                a_basis(i,i)=1.0_dp
            end do
        end if
        if (nrb>0) then
            call vecm_orthonormal_subspaces(transpose(beta_restrictions),b_row,b_basis,ok)
            if (.not.ok) then
                test%message='Cointegration coefficient restrictions have dependent rows'
                return
            end if
            call vecm_affine_coordinates(beta_restrictions,beta_q,b_hat,b_base,b_basis,ok)
            if (.not.ok) then
                test%message='Cointegration restrictions are dependent or ill-conditioned'
                test%status=vecm_status_ill_conditioned
                return
            end if
        else
            allocate(b_basis(kb,kb))
            b_basis=0.0_dp
            do i=1,kb
                b_basis(i,i)=1.0_dp
            end do
        end if
        fa=size(a_basis,2)
        fb=size(b_basis,2)
        allocate(x(fa+fb),top(r,r),beta(h,r))
        top=0.0_dp
        do i=1,r
            top(i,i)=1.0_dp
        end do
        if (fa>0) x(1:fa)=matmul(transpose(a_basis),a_hat-a_base)
        if (fb>0) x(fa+1:)=matmul(transpose(b_basis),b_hat-b_base)
        call vecm_restriction_sample(self,r0,r1,ok)
        if (.not.ok) then
            test%message='Cannot reconstruct VECM likelihood sample'
            return
        end if
        call vecm_profile_moments(r0,r1,s00,s01,s11)
        call vecm_profile_nll(self%normalized_coint,s00,s01,s11,self%nobs,f0,alpha_un,ok)
        if (.not.ok) then
            test%message='Unrestricted residual covariance is singular'
            return
        end if
        call vecm_optimize_alpha_beta(x,a_base,a_basis,top,s00,s01,s11,self%nobs, &
            limit,xopt,iterations,ok,b_base,b_basis, nstarts=nstarts, &
            starts_attempted=test%starts_attempted, starts_converged=test%starts_converged, &
            best_start=test%best_start, gradient_inf_norm=test%gradient_inf_norm, &
            total_iterations=test%total_iterations)
        test%iterations=iterations
        if (.not.ok) then
            test%status=vecm_status_optimizer_failed
            test%message='Joint linear alpha/beta optimizer did not converge'
            return
        end if
        alpha=reshape(a_base+matmul(a_basis,xopt(1:fa)),[k,r])
        beta(1:r,:)=top
        if (kb>0) beta(r+1:h,:)=reshape(b_base+matmul(b_basis,xopt(fa+1:)),[h-r,r])
        call vecm_alpha_beta_objective(xopt,a_base,a_basis,top,s00,s01,s11, &
            self%nobs,f1,gradient,ok,b_base,b_basis)
        if (.not.ok) then
            test%message='Joint restricted residual covariance is singular'
            return
        end if
        statistic=2.0_dp*(f1-f0)
        if (.not.ieee_is_finite(statistic) .or. statistic< -1.0e-4_dp) then
            test%message='Joint restricted likelihood exceeds unrestricted likelihood'
            return
        end if
        test%statistic=max(0.0_dp,statistic)
        test%df=nra+nrb
        test%pvalue=gammaincc(0.5_dp*real(test%df,dp),0.5_dp*test%statistic)
        test%llf_unrestricted=self%llf
        test%llf_restricted=self%llf-0.5_dp*test%statistic
        test%alpha_restricted=alpha
        test%beta_restricted=beta
        call vecm_restricted_condition(s00,s01,s11,alpha,beta,test,ok)
        if (.not.ok) return
        test%status=0
        test%message='OK'
    end function vecm_lr_alpha_beta

    function vecm_lr_joint_linear(self, restrictions, q, maxiter, nstarts) result(test)
        !! Fully coupled affine Gaussian LR: R[vec(alpha);vec(beta_free)]=q.
        !! Allows one restriction to combine alpha and normalized free beta
        !! coefficients, unlike lr_alpha_beta (separate matrices).
        !! The first k*r columns correspond to vec(alpha) (Fortran ordering),
        !! the remainder to vec(beta(r+1:h,:)); leading beta block is I.
        !! Uses an orthogonal nullspace parameterization and analytic gradients.
        class(vecm_results), intent(in) :: self     !! fitted VECM
        real(dp), intent(in) :: restrictions(:,:)  !! (nr, k*r+(h-r)*r)
        real(dp), intent(in) :: q(:)                !! length nr
        integer, optional, intent(in) :: maxiter     !! BFGS limit, default 250
        integer, optional, intent(in) :: nstarts            !! deterministic local starts, 1..32 (default 1)
        type(vecm_lr_results) :: test               !! constrained LR result
        real(dp), allocatable :: r0(:,:),r1(:,:),s00(:,:),s01(:,:),s11(:,:)
        real(dp), allocatable :: theta_hat(:),theta_base(:),theta(:),rowspace(:,:),basis(:,:)
        real(dp), allocatable :: gram(:,:),inverse(:,:),xinit(:),xopt(:),top(:,:)
        real(dp), allocatable :: alpha_base(:),alpha_basis(:,:),alpha(:,:),beta(:,:),alpha_un(:,:),gradient(:)
        real(dp) :: f0,f1,statistic
        integer :: k,r,h,ka,kb,nt,nr,i,its,limit
        logical :: ok
        test%message='Invalid coupled adjustment/cointegration restrictions'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        k=self%neqs
        r=self%coint_rank
        h=size(self%normalized_coint,1)
        ka=k*r
        kb=(h-r)*r
        nt=ka+kb
        nr=size(restrictions,1)
        if (nr<1 .or. nr>nt .or. size(restrictions,2)/=nt .or. size(q)/=nr) return
        if (.not.all(ieee_is_finite(restrictions)) .or. .not.all(ieee_is_finite(q))) return
        limit=250
        if (present(maxiter)) limit=maxiter
        if (limit<1 .or. limit>10000) return
        if (present(nstarts)) then
            if (nstarts<1 .or. nstarts>32) return
        end if
        call vecm_orthonormal_subspaces(transpose(restrictions),rowspace,basis,ok)
        if (.not.ok) then
            test%message='Coupled restrictions have dependent rows'
            return
        end if
        theta_hat=[reshape(self%alpha,[ka]),reshape(self%normalized_coint(r+1:h,:),[kb])]
        call vecm_affine_coordinates(restrictions,q,theta_hat,theta_base,basis,ok)
        if (.not.ok) then
            test%message='Coupled restrictions are dependent or ill-conditioned'
            test%status=vecm_status_ill_conditioned
            return
        end if
        xinit=matmul(transpose(basis),theta_hat-theta_base)
        allocate(top(r,r),alpha_base(ka),alpha_basis(ka,ka))
        top=0.0_dp
        alpha_base=0.0_dp
        alpha_basis=0.0_dp
        do i=1,r
            top(i,i)=1.0_dp
        end do
        do i=1,ka
            alpha_basis(i,i)=1.0_dp
        end do
        call vecm_restriction_sample(self,r0,r1,ok)
        if (.not.ok) then
            test%message='Cannot reconstruct VECM likelihood sample'
            return
        end if
        call vecm_profile_moments(r0,r1,s00,s01,s11)
        call vecm_profile_nll(self%normalized_coint,s00,s01,s11,self%nobs,f0,alpha_un,ok)
        if (.not.ok) then
            test%message='Unrestricted residual covariance is singular'
            return
        end if
        call vecm_optimize_alpha_beta(xinit,alpha_base,alpha_basis,top,s00,s01,s11, &
            self%nobs,limit,xopt,its,ok,joint_base=theta_base,joint_basis=basis, &
            nstarts=nstarts, starts_attempted=test%starts_attempted, &
            starts_converged=test%starts_converged, best_start=test%best_start, &
            gradient_inf_norm=test%gradient_inf_norm, total_iterations=test%total_iterations)
        test%iterations=its
        if (.not.ok) then
            test%status=vecm_status_optimizer_failed
            test%message='Coupled coefficient optimizer did not converge'
            return
        end if
        theta=theta_base+matmul(basis,xopt)
        alpha=reshape(theta(1:ka),[k,r])
        allocate(beta(h,r))
        beta(1:r,:)=top
        if (kb>0) beta(r+1:h,:)=reshape(theta(ka+1:),[h-r,r])
        call vecm_alpha_beta_objective(xopt,alpha_base,alpha_basis,top,s00,s01,s11, &
            self%nobs,f1,gradient,ok,joint_base=theta_base,joint_basis=basis)
        if (.not.ok) then
            test%message='Restricted coupled covariance is singular'
            return
        end if
        statistic=2.0_dp*(f1-f0)
        if (.not.ieee_is_finite(statistic) .or. statistic< -1.0e-4_dp) then
            test%message='Coupled restricted likelihood exceeds unrestricted likelihood'
            return
        end if
        test%statistic=max(0.0_dp,statistic)
        test%df=nr
        test%pvalue=gammaincc(0.5_dp*real(nr,dp),0.5_dp*test%statistic)
        test%llf_unrestricted=self%llf
        test%llf_restricted=self%llf-0.5_dp*test%statistic
        test%alpha_restricted=alpha
        test%beta_restricted=beta
        call vecm_restricted_condition(s00,s01,s11,alpha,beta,test,ok)
        if (.not.ok) return
        test%status=0
        test%message='OK'
    end function vecm_lr_joint_linear



    function vecm_lr_joint_linear_bootstrap(self, restrictions, q, &
                                     replications, significance, seed, maxiter, nstarts) result(boot)
        !! Null-constrained residual-bootstrap calibration of fully coupled affine
        !! restrictions across alpha and normalized beta. The observed test and every
        !! bootstrap refit uses the SAME restrictions and profile-likelihood
        !! optimizer. Simulate from the COUPLED restricted MLE, not from the
        !! unrestricted VECM nor from separate null fits.
        class(vecm_results), intent(in) :: self              !! unrestricted fitted VECM
        real(dp), intent(in) :: restrictions(:,:)            !! R acting on [vec(alpha);vec(beta_free)]
        real(dp), intent(in) :: q(:)                         !! coupled linear targets
        integer, intent(in) :: replications                   !! draws, 10..10000
        real(dp), intent(in), optional :: significance       !! test level (0,1); default 0.05
        integer, intent(in), optional :: seed                !! local RNG seed, default 12345
        integer, intent(in), optional :: maxiter             !! BFGS limit for each joint LR
        integer, optional, intent(in) :: nstarts            !! deterministic local starts, 1..32 (default 1)
        type(vecm_lr_bootstrap_results) :: boot               !! observed and calibrated test
        type(vecm_results) :: refit
        type(vecm_lr_results) :: lr
        real(dp), allocatable :: diff(:,:), levels(:,:), z(:,:), alpha_null(:,:),beta_null(:,:)
        real(dp), allocatable :: b_short(:,:), resid(:,:), centered(:,:)
        real(dp), allocatable :: sim(:,:), level_row(:), short_row(:), dy(:), stats(:), sorted(:)
        real(dp), allocatable :: cov(:,:), chol(:,:)
        integer :: n,k,p,r,h,m,nshort,ns,ne,ni,t,j,b,dj,idx,nok,exceed,limit
        integer(int64) :: rng,seed_value
        real(dp) :: level,ll_null,logdet
        logical :: ci,li,co,lo,ok

        boot%message='Invalid coupled linear alpha/beta LR bootstrap inputs'
        if (self%status/=0 .or. replications<10 .or. replications>10000) return
        level=0.05_dp
        if (present(significance)) level=significance
        if (.not.ieee_is_finite(level)) return
        if (level<=0.0_dp .or. level>=1.0_dp) return
        limit=150
        if (present(maxiter)) limit=maxiter
        if (limit<1 .or. limit>10000) return
        if (present(nstarts)) then
            if (nstarts<1 .or. nstarts>32) return
        end if
        boot%observed=self%lr_joint_linear(restrictions,q,limit,nstarts)
        if (boot%observed%status/=0) then
            boot%message=boot%observed%message
            return
        end if
        boot%significance=level
        boot%replications=replications
        seed_value=12345_int64
        if (present(seed)) seed_value=int(seed,int64)
        rng=modulo(seed_value,2147483646_int64)+1_int64

        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        r=self%coint_rank
        m=self%nobs
        ns=max(0,self%seasons-1)
        ne=size(self%exog,2)
        ni=size(self%exog_coint,2)
        ci=index(self%deterministic,'ci')>0
        li=index(self%deterministic,'li')>0
        co=index(self%deterministic,'co')>0
        lo=index(self%deterministic,'lo')>0
        h=k+ni
        if (ci) h=h+1
        if (li) h=h+1
        nshort=k*p+ns+ne
        if (co) nshort=nshort+1
        if (lo) nshort=nshort+1
        if (m/=n-p-1 .or. p<0 .or. r<1) return
        if (size(boot%observed%beta_restricted,1)/=h) return
        beta_null=boot%observed%beta_restricted
        alpha_null=boot%observed%alpha_restricted
        allocate(diff(m,k),levels(m,h),z(m,nshort),sim(n,k), &
                 level_row(h),short_row(nshort),dy(k))
        levels=0.0_dp
        z=0.0_dp
        do j=1,m
            t=p+j+1
            diff(j,:)=self%endog(t,:)-self%endog(t-1,:)
            levels(j,1:k)=self%endog(t-1,:)
            idx=k
            if (ci) then
                idx=idx+1
                levels(j,idx)=1.0_dp
            end if
            if (li) then
                idx=idx+1
                levels(j,idx)=real(t-1,dp)
            end if
            if (ni>0) levels(j,idx+1:idx+ni)=self%exog_coint(t-1,:)
            do b=1,p
                z(j,(b-1)*k+1:b*k)=self%endog(t-b,:)-self%endog(t-b-1,:)
            end do
            idx=k*p
            if (co) then
                idx=idx+1
                z(j,idx)=1.0_dp
            end if
            if (ns>0) then
                z(j,idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                idx=idx+ns
            end if
            if (lo) then
                idx=idx+1
                z(j,idx)=real(t,dp)
            end if
            if (ne>0) z(j,idx+1:idx+ne)=self%exog(t,:)
        end do
        call regression_coefficients(diff-matmul(matmul(levels,beta_null), &
            transpose(alpha_null)),z,b_short,ok)
        if (.not.ok) then
            boot%message='Restricted short-run regression is singular'
            return
        end if
        resid=diff-matmul(matmul(levels,beta_null),transpose(alpha_null))-matmul(z,b_short)
        cov=matmul(transpose(resid),resid)/real(m,dp)
        allocate(chol(k,k))
        call cholesky_lower_local(cov,chol,ok)
        if (.not.ok) then
            boot%message='Restricted residual covariance is singular'
            return
        end if
        logdet=0.0_dp
        do j=1,k
            logdet=logdet+2.0_dp*log(chol(j,j))
        end do
        ll_null=-0.5_dp*real(m,dp)*(real(k,dp)*(log(2.0_dp*pi)+1.0_dp)+logdet)
        if (abs(ll_null-boot%observed%llf_restricted)>1.0e-3_dp) then
            boot%message='Restricted simulation coefficients disagree with LR likelihood'
            return
        end if
        centered=resid-spread(sum(resid,dim=1)/real(m,dp),dim=1,ncopies=m)
        allocate(stats(replications),sorted(replications))
        nok=0
        exceed=0
        do b=1,replications
            sim(1:p+1,:)=self%endog(1:p+1,:)
            do t=p+2,n
                rng=modulo(48271_int64*rng,2147483647_int64)
                dj=1+int(modulo(rng,int(m,int64)))
                level_row(1:k)=sim(t-1,:)
                idx=k
                if (ci) then
                    idx=idx+1
                    level_row(idx)=1.0_dp
                end if
                if (li) then
                    idx=idx+1
                    level_row(idx)=real(t-1,dp)
                end if
                if (ni>0) level_row(idx+1:idx+ni)=self%exog_coint(t-1,:)
                do j=1,p
                    short_row((j-1)*k+1:j*k)=sim(t-j,:)-sim(t-j-1,:)
                end do
                idx=k*p
                if (co) then
                    idx=idx+1
                    short_row(idx)=1.0_dp
                end if
                if (ns>0) then
                    short_row(idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                    idx=idx+ns
                end if
                if (lo) then
                    idx=idx+1
                    short_row(idx)=real(t,dp)
                end if
                if (ne>0) short_row(idx+1:idx+ne)=self%exog(t,:)
                dy=matmul(alpha_null,matmul(transpose(beta_null),level_row))+matmul(short_row,b_short)
                sim(t,:)=sim(t-1,:)+dy+centered(dj,:)
            end do
            if (.not.all(ieee_is_finite(sim))) cycle
            refit=vecm_fit(sim,p,r,deterministic=trim(self%deterministic), &
                           exog=self%exog,exog_coint=self%exog_coint, &
                           seasons=self%seasons,first_season=self%first_season)
            if (refit%status/=0) cycle
            lr=refit%lr_joint_linear(restrictions,q,limit,nstarts)
            if (lr%status/=0) cycle
            if (.not.ieee_is_finite(lr%statistic)) cycle
            nok=nok+1
            stats(nok)=lr%statistic
            if (lr%statistic>=boot%observed%statistic) exceed=exceed+1
        end do
        boot%successful=nok
        if (nok<max(5,(replications+1)/2)) then
            boot%message='Fewer than half of coupled-null bootstrap refits succeeded'
            return
        end if
        boot%statistics=stats(1:nok)
        boot%pvalue=real(exceed+1,dp)/real(nok+1,dp)
        sorted(1:nok)=stats(1:nok)
        call sort_ascending(sorted(1:nok))
        boot%critical_values=[empirical_quantile(sorted(1:nok),0.90_dp), &
            empirical_quantile(sorted(1:nok),0.95_dp),empirical_quantile(sorted(1:nok),0.99_dp)]
        boot%critical_value=empirical_quantile(sorted(1:nok),1.0_dp-level)
        boot%status=0
        boot%message='OK'
    end function vecm_lr_joint_linear_bootstrap

    function vecm_lr_alpha_beta_bootstrap(self, alpha_restrictions, alpha_q, &
                                          beta_restrictions, beta_q, replications, &
                                          significance, seed, maxiter, nstarts) result(boot)
        !! Convenience wrapper for independent alpha/beta restriction matrices.
        !! Construct block-diagonal rows for the fully coupled-null bootstrap.
        !! The alpha and beta restriction matrices may each have zero rows,
        !! but the null must impose at least one independent restriction.
        class(vecm_results), intent(in) :: self             !! unrestricted VECM
        real(dp), intent(in) :: alpha_restrictions(:,:)     !! (n_alpha,k*r) restrictions
        real(dp), intent(in) :: alpha_q(:)                  !! alpha restriction targets
        real(dp), intent(in) :: beta_restrictions(:,:)      !! (n_beta,(h-r)*r) restrictions
        real(dp), intent(in) :: beta_q(:)                   !! beta restriction targets
        integer, intent(in) :: replications                  !! bootstrap draws (10..10000)
        real(dp), optional, intent(in) :: significance      !! upper-tail level (0,1)
        integer, optional, intent(in) :: seed               !! deterministic Park-Miller seed
        integer, optional, intent(in) :: maxiter            !! BFGS iteration limit
        integer, optional, intent(in) :: nstarts            !! deterministic local starts, 1..32 (default 1)
        type(vecm_lr_bootstrap_results) :: boot              !! bootstrap distribution/results
        real(dp), allocatable :: joint(:,:), joint_q(:)
        integer :: k, r, h, na, nb, nra, nrb
        boot%message='Invalid separate alpha/beta bootstrap restrictions'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        k=self%neqs
        r=self%coint_rank
        h=size(self%normalized_coint,1)
        na=k*r
        nb=(h-r)*r
        nra=size(alpha_restrictions,1)
        nrb=size(beta_restrictions,1)
        if (nra+nrb<1) return
        if (size(alpha_restrictions,2)/=na .or. size(beta_restrictions,2)/=nb) return
        if (size(alpha_q)/=nra .or. size(beta_q)/=nrb) return
        allocate(joint(nra+nrb,na+nb))
        joint=0.0_dp
        if (nra>0) joint(1:nra,1:na)=alpha_restrictions
        if (nrb>0) joint(nra+1:nra+nrb,na+1:na+nb)=beta_restrictions
        joint_q=[alpha_q,beta_q]
        boot=self%lr_joint_linear_bootstrap(joint,joint_q,replications,significance,seed,maxiter,nstarts)
    end function vecm_lr_alpha_beta_bootstrap

    function vecm_lr_alpha(self, restrictions, q, maxiter, nstarts) result(test)
        !! Constrained-Gaussian LR for arbitrary linear R vec(alpha)=q.
        !! Entries are Fortran column-major: alpha(1,1)..alpha(k,1),alpha(1,2)..
        !! Optimize both alpha within this affine space and unrestricted beta.
        !! Unlike a conditional-on-beta LR this profiles the full VECM likelihood.
        class(vecm_results), intent(in) :: self        !! unrestricted VECM fit
        real(dp), intent(in) :: restrictions(:,:)    !! (nr,k*r), full row rank
        real(dp), intent(in) :: q(:)                 !! hypothesized targets, length nr
        integer, optional, intent(in) :: maxiter      !! BFGS iterations, default 250
        integer, optional, intent(in) :: nstarts            !! deterministic local starts, 1..32 (default 1)
        type(vecm_lr_results) :: test                !! LR statistic, df, restricted estimates
        real(dp), allocatable :: r0(:,:), r1(:,:), s00(:,:), s01(:,:), s11(:,:)
        real(dp), allocatable :: alpha_base(:), alpha_hat(:), gram(:,:), gram_inv(:,:)
        real(dp), allocatable :: rowspace(:,:), nullspace(:,:), top(:,:), x(:),xopt(:)
        real(dp), allocatable :: alpha(:,:), beta(:,:), alpha_unrestricted(:,:)
        real(dp) :: f0, f1, statistic
        integer :: k, r, h, nr, na, nb, i, limit, iterations
        logical :: ok
        test%message='Invalid linear adjustment-coefficient restrictions'
        if (self%status/=0 .or. self%coint_rank<1) return
        if (.not.allocated(self%normalized_coint)) return
        k=self%neqs
        r=self%coint_rank
        h=size(self%normalized_coint,1)
        nr=size(restrictions,1)
        if (nr<1 .or. nr>k*r .or. size(restrictions,2)/=k*r) return
        if (size(q)/=nr) return
        if (.not.all(ieee_is_finite(restrictions)) .or. .not.all(ieee_is_finite(q))) return
        limit=250
        if (present(maxiter)) limit=maxiter
        if (limit<1 .or. limit>10000) return
        if (present(nstarts)) then
            if (nstarts<1 .or. nstarts>32) return
        end if
        call vecm_orthonormal_subspaces(transpose(restrictions),rowspace,nullspace,ok)
        if (.not.ok) then
            test%message='Adjustment restrictions have dependent rows'
            return
        end if
        alpha_hat=reshape(self%alpha,[k*r])
        call vecm_affine_coordinates(restrictions,q,alpha_hat,alpha_base,nullspace,ok)
        if (.not.ok) then
            test%message='Adjustment restrictions are dependent or ill-conditioned'
            test%status=vecm_status_ill_conditioned
            return
        end if
        call vecm_restriction_sample(self,r0,r1,ok)
        if (.not.ok) then
            test%message='Cannot reconstruct VECM likelihood sample'
            return
        end if
        call vecm_profile_moments(r0,r1,s00,s01,s11)
        call vecm_profile_nll(self%normalized_coint,s00,s01,s11,self%nobs,f0,alpha_unrestricted,ok)
        if (.not.ok) then
            test%message='Unrestricted VECM likelihood is singular'
            return
        end if
        na=size(nullspace,2)
        nb=(h-r)*r
        allocate(top(r,r),x(na+nb))
        top=0.0_dp
        do i=1,r
            top(i,i)=1.0_dp
        end do
        if (na>0) x(1:na)=matmul(transpose(nullspace),alpha_hat-alpha_base)
        if (nb>0) x(na+1:)=reshape(self%normalized_coint(r+1:h,:),[nb])
        call vecm_optimize_alpha_beta(x,alpha_base,nullspace,top,s00,s01,s11, &
            self%nobs,limit,xopt,iterations,ok,nstarts=nstarts, &
            starts_attempted=test%starts_attempted, starts_converged=test%starts_converged, &
            best_start=test%best_start, gradient_inf_norm=test%gradient_inf_norm, &
            total_iterations=test%total_iterations)
        test%iterations=iterations
        if (.not.ok) then
            test%status=vecm_status_optimizer_failed
            test%message='Constrained adjustment LR optimizer did not converge'
            return
        end if
        alpha=reshape(alpha_base+matmul(nullspace,xopt(1:na)),[k,r])
        allocate(beta(h,r))
        beta(1:r,:)=top
        if (nb>0) beta(r+1:h,:)=reshape(xopt(na+1:),[h-r,r])
        call vecm_profile_moments(r0,r1,s00,s01,s11)
        block
            real(dp), allocatable :: grad(:)
            call vecm_alpha_beta_objective(xopt,alpha_base,nullspace,top,s00,s01,s11, &
                self%nobs,f1,grad,ok)
        end block
        if (.not.ok) then
            test%message='Restricted adjustment covariance is singular'
            return
        end if
        statistic=2.0_dp*(f1-f0)
        if (.not.ieee_is_finite(statistic) .or. statistic< -1.0e-4_dp) then
            test%message='Restricted adjustment likelihood exceeds unrestricted likelihood'
            return
        end if
        test%statistic=max(0.0_dp,statistic)
        test%df=nr
        test%pvalue=gammaincc(0.5_dp*real(nr,dp),0.5_dp*test%statistic)
        test%llf_unrestricted=self%llf
        test%llf_restricted=self%llf-0.5_dp*test%statistic
        test%alpha_restricted=alpha
        test%beta_restricted=beta
        call vecm_restricted_condition(s00,s01,s11,alpha,beta,test,ok)
        if (.not.ok) return
        test%status=0
        test%message='OK'
    end function vecm_lr_alpha

    function vecm_lr_alpha_coefficients(self, equations, columns, q, maxiter, nstarts) result(test)
        !! Convenience LR for selected individual alpha(i,j) hypotheses.
        class(vecm_results), intent(in) :: self   !! unrestricted VECM fit
        integer, intent(in) :: equations(:)        !! 1-based response equation indices
        integer, intent(in) :: columns(:)          !! 1-based cointegration column indices
        real(dp), intent(in) :: q(:)               !! target values for each coefficient
        integer, optional, intent(in) :: maxiter    !! BFGS iteration cap
        integer, optional, intent(in) :: nstarts            !! deterministic local starts, 1..32 (default 1)
        type(vecm_lr_results) :: test              !! joint LR for the coefficient selections
        real(dp), allocatable :: restrictions(:,:)
        integer :: n,i,k,r,idx
        test%message='Invalid adjustment coefficient indices or target values'
        if (self%status/=0 .or. self%coint_rank<1) return
        k=self%neqs
        r=self%coint_rank
        n=size(equations)
        if (n<1 .or. n>k*r .or. size(columns)/=n .or. size(q)/=n) return
        if (.not.all(ieee_is_finite(q))) return
        allocate(restrictions(n,k*r))
        restrictions=0.0_dp
        do i=1,n
            if (equations(i)<1 .or. equations(i)>k) return
            if (columns(i)<1 .or. columns(i)>r) return
            idx=(columns(i)-1)*k+equations(i)
            if (any(restrictions(1:i-1,idx)/=0.0_dp)) then
                test%message='Duplicate coefficient selections are not independent'
                return
            end if
            restrictions(i,idx)=1.0_dp
        end do
        test=self%lr_alpha(restrictions,q,maxiter,nstarts)
    end function vecm_lr_alpha_coefficients

    function vecm_lr_alpha_bootstrap(self, restrictions, q, &
                                     replications, significance, seed, maxiter, nstarts) result(boot)
        !! Null-constrained residual-bootstrap calibration of arbitrary linear
        !! alpha restrictions. The observed test and every bootstrap refit
        !! use the SAME restrictions and constrained Gaussian likelihood
        !! optimizer. Simulate from the LINEARLY restricted MLE, not from the
        !! unrestricted VECM nor from separate null fits.
        class(vecm_results), intent(in) :: self              !! unrestricted fitted VECM
        real(dp), intent(in) :: restrictions(:,:)            !! linear R over vec(alpha), (nr,k*r)
        real(dp), intent(in) :: q(:)                         !! target R vec(alpha) = q
        integer, intent(in) :: replications                   !! draws, 10..10000
        real(dp), intent(in), optional :: significance       !! test level (0,1); default 0.05
        integer, intent(in), optional :: seed                !! local RNG seed, default 12345
        integer, intent(in), optional :: maxiter             !! BFGS limit for each alpha LR
        integer, optional, intent(in) :: nstarts            !! deterministic local starts, 1..32 (default 1)
        type(vecm_lr_bootstrap_results) :: boot               !! observed and calibrated test
        type(vecm_results) :: refit
        type(vecm_lr_results) :: lr
        real(dp), allocatable :: diff(:,:), levels(:,:), z(:,:), alpha_null(:,:),beta_null(:,:)
        real(dp), allocatable :: b_short(:,:), resid(:,:), centered(:,:)
        real(dp), allocatable :: sim(:,:), level_row(:), short_row(:), dy(:), stats(:), sorted(:)
        real(dp), allocatable :: cov(:,:), chol(:,:)
        integer :: n,k,p,r,h,m,nshort,ns,ne,ni,t,j,b,dj,idx,nok,exceed,limit
        integer(int64) :: rng,seed_value
        real(dp) :: level,ll_null,logdet
        logical :: ci,li,co,lo,ok

        boot%message='Invalid general linear alpha LR bootstrap inputs'
        if (self%status/=0 .or. replications<10 .or. replications>10000) return
        level=0.05_dp
        if (present(significance)) level=significance
        if (.not.ieee_is_finite(level)) return
        if (level<=0.0_dp .or. level>=1.0_dp) return
        limit=150
        if (present(maxiter)) limit=maxiter
        if (limit<1 .or. limit>10000) return
        if (present(nstarts)) then
            if (nstarts<1 .or. nstarts>32) return
        end if
        boot%observed=self%lr_alpha(restrictions,q,limit,nstarts)
        if (boot%observed%status/=0) then
            boot%message=boot%observed%message
            return
        end if
        boot%significance=level
        boot%replications=replications
        seed_value=12345_int64
        if (present(seed)) seed_value=int(seed,int64)
        rng=modulo(seed_value,2147483646_int64)+1_int64

        n=size(self%endog,1)
        k=self%neqs
        p=self%k_ar_diff
        r=self%coint_rank
        m=self%nobs
        ns=max(0,self%seasons-1)
        ne=size(self%exog,2)
        ni=size(self%exog_coint,2)
        ci=index(self%deterministic,'ci')>0
        li=index(self%deterministic,'li')>0
        co=index(self%deterministic,'co')>0
        lo=index(self%deterministic,'lo')>0
        h=k+ni
        if (ci) h=h+1
        if (li) h=h+1
        nshort=k*p+ns+ne
        if (co) nshort=nshort+1
        if (lo) nshort=nshort+1
        if (m/=n-p-1 .or. p<0 .or. r<1) return
        if (size(boot%observed%beta_restricted,1)/=h) return
        beta_null=boot%observed%beta_restricted
        alpha_null=boot%observed%alpha_restricted
        allocate(diff(m,k),levels(m,h),z(m,nshort),sim(n,k), &
                 level_row(h),short_row(nshort),dy(k))
        levels=0.0_dp
        z=0.0_dp
        do j=1,m
            t=p+j+1
            diff(j,:)=self%endog(t,:)-self%endog(t-1,:)
            levels(j,1:k)=self%endog(t-1,:)
            idx=k
            if (ci) then
                idx=idx+1
                levels(j,idx)=1.0_dp
            end if
            if (li) then
                idx=idx+1
                levels(j,idx)=real(t-1,dp)
            end if
            if (ni>0) levels(j,idx+1:idx+ni)=self%exog_coint(t-1,:)
            do b=1,p
                z(j,(b-1)*k+1:b*k)=self%endog(t-b,:)-self%endog(t-b-1,:)
            end do
            idx=k*p
            if (co) then
                idx=idx+1
                z(j,idx)=1.0_dp
            end if
            if (ns>0) then
                z(j,idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                idx=idx+ns
            end if
            if (lo) then
                idx=idx+1
                z(j,idx)=real(t,dp)
            end if
            if (ne>0) z(j,idx+1:idx+ne)=self%exog(t,:)
        end do
        call regression_coefficients(diff-matmul(matmul(levels,beta_null), &
            transpose(alpha_null)),z,b_short,ok)
        if (.not.ok) then
            boot%message='Restricted short-run regression is singular'
            return
        end if
        resid=diff-matmul(matmul(levels,beta_null),transpose(alpha_null))-matmul(z,b_short)
        cov=matmul(transpose(resid),resid)/real(m,dp)
        allocate(chol(k,k))
        call cholesky_lower_local(cov,chol,ok)
        if (.not.ok) then
            boot%message='Restricted residual covariance is singular'
            return
        end if
        logdet=0.0_dp
        do j=1,k
            logdet=logdet+2.0_dp*log(chol(j,j))
        end do
        ll_null=-0.5_dp*real(m,dp)*(real(k,dp)*(log(2.0_dp*pi)+1.0_dp)+logdet)
        if (abs(ll_null-boot%observed%llf_restricted)>1.0e-3_dp) then
            boot%message='Restricted simulation coefficients disagree with LR likelihood'
            return
        end if
        centered=resid-spread(sum(resid,dim=1)/real(m,dp),dim=1,ncopies=m)
        allocate(stats(replications),sorted(replications))
        nok=0
        exceed=0
        do b=1,replications
            sim(1:p+1,:)=self%endog(1:p+1,:)
            do t=p+2,n
                rng=modulo(48271_int64*rng,2147483647_int64)
                dj=1+int(modulo(rng,int(m,int64)))
                level_row(1:k)=sim(t-1,:)
                idx=k
                if (ci) then
                    idx=idx+1
                    level_row(idx)=1.0_dp
                end if
                if (li) then
                    idx=idx+1
                    level_row(idx)=real(t-1,dp)
                end if
                if (ni>0) level_row(idx+1:idx+ni)=self%exog_coint(t-1,:)
                do j=1,p
                    short_row((j-1)*k+1:j*k)=sim(t-j,:)-sim(t-j-1,:)
                end do
                idx=k*p
                if (co) then
                    idx=idx+1
                    short_row(idx)=1.0_dp
                end if
                if (ns>0) then
                    short_row(idx+1:idx+ns)=seasonal_row(t,self%seasons,self%first_season,.true.)
                    idx=idx+ns
                end if
                if (lo) then
                    idx=idx+1
                    short_row(idx)=real(t,dp)
                end if
                if (ne>0) short_row(idx+1:idx+ne)=self%exog(t,:)
                dy=matmul(alpha_null,matmul(transpose(beta_null),level_row))+matmul(short_row,b_short)
                sim(t,:)=sim(t-1,:)+dy+centered(dj,:)
            end do
            if (.not.all(ieee_is_finite(sim))) cycle
            refit=vecm_fit(sim,p,r,deterministic=trim(self%deterministic), &
                           exog=self%exog,exog_coint=self%exog_coint, &
                           seasons=self%seasons,first_season=self%first_season)
            if (refit%status/=0) cycle
            lr=refit%lr_alpha(restrictions,q,limit,nstarts)
            if (lr%status/=0) cycle
            if (.not.ieee_is_finite(lr%statistic)) cycle
            nok=nok+1
            stats(nok)=lr%statistic
            if (lr%statistic>=boot%observed%statistic) exceed=exceed+1
        end do
        boot%successful=nok
        if (nok<max(5,(replications+1)/2)) then
            boot%message='Fewer than half of the alpha restricted bootstrap fits succeeded'
            return
        end if
        boot%statistics=stats(1:nok)
        boot%pvalue=real(exceed+1,dp)/real(nok+1,dp)
        sorted(1:nok)=stats(1:nok)
        call sort_ascending(sorted(1:nok))
        boot%critical_values=[empirical_quantile(sorted(1:nok),0.90_dp), &
            empirical_quantile(sorted(1:nok),0.95_dp),empirical_quantile(sorted(1:nok),0.99_dp)]
        boot%critical_value=empirical_quantile(sorted(1:nok),1.0_dp-level)
        boot%status=0
        boot%message='OK'
    end function vecm_lr_alpha_bootstrap

end module statsmodels_vecm
