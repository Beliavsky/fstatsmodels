! SPDX-License-Identifier: MIT
! Martingale difference divergence (Shao and Zhang, 2014) and U-centering.
! Independent implementation. Observations in rows; scalar and matrix responses.
module statsmodels_martingale_difference
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : symmetric_eigen_jacobi
    implicit none
    private
    integer, parameter :: dp = real64
    integer(int64), parameter :: modulus = 2147483647_int64
    integer, parameter, public :: mdd_success = 0, mdd_invalid = 1, mdd_degenerate = 2, mdd_budget = 3
    integer, parameter, public :: mdd_eigen_failure = 4
    public :: mdd_statistics, mdd_test, mdd_results, mdd_test_results
    public :: mdd_statistics_fast, mddm_fit, mddm_results, mdd_screen, mdd_screen_results

    type :: mddm_results
        integer :: status = mdd_invalid
        integer :: nobs = 0, ndim = 0, nresponse = 0, rank = 0, n_components = 0
        integer :: scale_exponent = 0
        logical :: units_overflow = .false., used_sort = .false.
        real(dp), allocatable :: matrix(:,:), eigenvalues(:), eigenvectors(:,:)
        real(dp), allocatable :: scaled_matrix(:,:), scaled_eigenvalues(:)
        real(dp), allocatable :: loadings(:,:), scores(:,:)
    end type mddm_results

    public :: lagged_mddm_fit, lagged_mddm_results

    type, extends(mddm_results) :: lagged_mddm_results
        integer :: max_lag = 0, nterms = 0
        logical :: joint = .false.
        integer, allocatable :: term_nobs(:)
        ! All scaled terms share the inherited scale_exponent.
        real(dp), allocatable :: term_matrices(:,:,:), scaled_term_matrices(:,:,:)
        real(dp), allocatable :: remainder_loadings(:,:), remainder_scores(:,:)
    end type lagged_mddm_results

    interface lagged_mddm_fit
        module procedure lagged_mddm_fit_1, lagged_mddm_fit_2
    end interface

    public :: mddm_select_rank, mddm_rank_selection, lagged_mddm_rank_fit, mddm_rank_results

    type :: mddm_rank_selection
        integer :: status = mdd_invalid
        integer :: dimension = 0, rank = 0, numerical_rank = 0, max_rank = 0
        character(len=11) :: method = 'ratio'
        real(dp) :: ridge = 0.0_dp, rtol = 0.0_dp, minimum_ratio = 0.0_dp
        real(dp), allocatable :: relative_eigenvalues(:), ratios(:)
        logical, allocatable :: eligible(:)
    end type mddm_rank_selection

    type :: mddm_rank_results
        integer :: status = mdd_invalid
        integer :: point_rank = 0, selected_rank = 0, bootstrap_mode = -1
        integer :: nboot = 0, completed_bootstrap = 0, block_length = 0, seed = 12345
        logical :: bootstrap_select = .false.
        type(mddm_rank_selection) :: selection
        type(lagged_mddm_results) :: fit
        integer, allocatable :: bootstrap_ranks(:), bootstrap_counts(:)
        real(dp), allocatable :: bootstrap_frequency(:)
    end type mddm_rank_results

    interface lagged_mddm_rank_fit
        module procedure lagged_mddm_rank_fit_1, lagged_mddm_rank_fit_2
    end interface

    type :: mdd_screen_results
        integer :: status = mdd_invalid
        integer :: nobs = 0, ndim = 0
        logical :: unbiased = .false.
        real(dp), allocatable :: scores(:)
        integer, allocatable :: order(:), selected(:)
    end type mdd_screen_results

    interface mddm_fit
        module procedure mddm_fit_1, mddm_fit_2
    end interface

    type :: mdd_results
        integer :: status = mdd_invalid
        integer :: nobs = 0, ndim = 0
        logical :: unbiased_available = .false., unbiased_nondegenerate = .false.
        logical :: units_overflow = .false.
        real(dp) :: mdd2 = 0.0_dp, mdd = 0.0_dp, mdc2 = 0.0_dp, mdc = 0.0_dp
        real(dp) :: mdd2_unbiased = 0.0_dp, mdc2_unbiased = 0.0_dp
        real(dp) :: distance_variance_x = 0.0_dp, variance_y = 0.0_dp
    end type mdd_results

    type :: mdd_test_results
        integer :: status = mdd_invalid
        integer :: nresamples = 0, seed = 12345, n_extreme = 0
        character(len=11) :: method = 'wild'
        character(len=10) :: wild = 'rademacher'
        type(mdd_results) :: statistics
        real(dp) :: statistic = 0.0_dp, pvalue = 0.0_dp, mcse = 0.0_dp
        real(dp), allocatable :: draws(:)
    end type mdd_test_results

    interface mdd_statistics
        module procedure mdd_statistics_1, mdd_statistics_2
    end interface
    interface mdd_test
        module procedure mdd_test_1, mdd_test_2
    end interface
    public :: partial_mdd_statistics, partial_mdd_test, partial_mdd_results, partial_mdd_test_results

    type :: partial_mdd_results
        integer :: status = mdd_invalid
        integer :: nobs = 0, ndim = 0, nresponse = 0, ncontrols = 0, scale_exponent = 0
        logical :: control_degenerate = .false., residual_degenerate = .false., joint_degenerate = .false.
        logical :: units_overflow = .false.
        real(dp) :: pmdd = 0.0_dp, pmdc = 0.0_dp, scaled_pmdd = 0.0_dp
        real(dp) :: projection_beta = 0.0_dp, scaled_projection_beta = 0.0_dp
        real(dp) :: scaled_control_norm = 0.0_dp, scaled_residual_norm = 0.0_dp, scaled_joint_norm = 0.0_dp
    end type partial_mdd_results

    type :: partial_mdd_test_results
        integer :: status = mdd_invalid
        integer :: nresamples = 0, seed = 12345, n_extreme = 0
        type(partial_mdd_results) :: statistics
        real(dp) :: statistic = 0.0_dp, pvalue = 0.0_dp, mcse = 0.0_dp
        real(dp), allocatable :: draws(:)
    end type partial_mdd_test_results

    interface partial_mdd_statistics
        module procedure partial_mdd_statistics_111
        module procedure partial_mdd_statistics_112
        module procedure partial_mdd_statistics_121
        module procedure partial_mdd_statistics_122
        module procedure partial_mdd_statistics_211
        module procedure partial_mdd_statistics_212
        module procedure partial_mdd_statistics_221
        module procedure partial_mdd_statistics_222
    end interface partial_mdd_statistics

    interface partial_mdd_test
        module procedure partial_mdd_test_111
        module procedure partial_mdd_test_112
        module procedure partial_mdd_test_121
        module procedure partial_mdd_test_122
        module procedure partial_mdd_test_211
        module procedure partial_mdd_test_212
        module procedure partial_mdd_test_221
        module procedure partial_mdd_test_222
    end interface partial_mdd_test

    public :: vmddm_fit, vmddm_results

    type, extends(mddm_results) :: vmddm_results
        ! Second moment of the actual response used in the outer products.
        ! With center=.true. this is the covariance (divisor n).
        logical :: centered = .false.
        integer :: second_moment_exponent = 0
        real(dp), allocatable :: second_moment(:,:), scaled_second_moment(:,:)
    end type vmddm_results

    interface vmddm_fit
        module procedure vmddm_fit_11, vmddm_fit_12, vmddm_fit_21, vmddm_fit_22
    end interface vmddm_fit

    public :: lagged_vmddm_fit, lagged_vmddm_results

    type, extends(lagged_mddm_results) :: lagged_vmddm_results
        logical :: centered = .false.
        character(len=11) :: rank_method = 'numerical'
        type(mddm_rank_selection) :: selection
    end type lagged_vmddm_results

    interface lagged_vmddm_fit
        module procedure lagged_vmddm_fit_1, lagged_vmddm_fit_2
    end interface lagged_vmddm_fit

    public :: vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results
    public :: cuc_fit, cuc_results, cuc_joint_diagonalize, cuc_diagonalization_results

    type :: vecvmddm_results
        integer :: status = mdd_invalid
        integer :: nobs = 0, ndim = 0, nresponse = 0, max_lag = 0, nterms = 0
        integer :: scale_exponent = 0
        logical :: centered = .false., joint = .false., used_sort = .false., units_overflow = .false.
        integer, allocatable :: term_nobs(:)
        real(dp), allocatable :: matrix(:,:), scaled_matrix(:,:)
        real(dp), allocatable :: term_matrices(:,:,:), scaled_term_matrices(:,:,:)
    end type vecvmddm_results

    interface vecvmddm_fit
        module procedure vecvmddm_fit_11, vecvmddm_fit_12, vecvmddm_fit_21, vecvmddm_fit_22
    end interface
    interface lagged_vecvmddm_fit
        module procedure lagged_vecvmddm_fit_1, lagged_vecvmddm_fit_2
    end interface

    type :: cuc_diagonalization_results
        integer :: status = mdd_invalid, sweeps = 0, scale_exponent = 0
        logical :: converged = .false., units_overflow = .false.
        real(dp) :: initial_objective = 0.0_dp, objective = 0.0_dp
        real(dp) :: scaled_initial_objective = 0.0_dp, scaled_objective = 0.0_dp
        real(dp) :: offdiag_fraction = 0.0_dp
        real(dp), allocatable :: rotation(:,:), diagonalized(:,:,:), scaled_diagonalized(:,:,:)
    end type cuc_diagonalization_results

    type :: cuc_results
        integer :: status = mdd_invalid, nobs = 0, nseries = 0, covariance_rank = 0
        integer :: data_exponent = 0
        logical :: centered = .true., converged = .false., units_overflow = .false.
        real(dp) :: initial_objective = 0.0_dp, objective = 0.0_dp
        real(dp) :: scaled_initial_objective = 0.0_dp, scaled_objective = 0.0_dp
        real(dp) :: offdiag_fraction = 0.0_dp
        real(dp), allocatable :: location(:), covariance_eigenvalues(:), scaled_covariance_eigenvalues(:)
        real(dp), allocatable :: whitening(:,:), unmixing(:,:), mixing(:,:), rotation(:,:)
        real(dp), allocatable :: scaled_whitening(:,:), scaled_unmixing(:,:), scaled_mixing(:,:)
        real(dp), allocatable :: whitened(:,:), scores(:,:)
        type(vecvmddm_results) :: divergence
        type(cuc_diagonalization_results) :: diagonalization
    end type cuc_results

    public :: mddm_test, mddm_test_results

    type :: mddm_test_results
        integer :: status = mdd_invalid
        integer :: nobs = 0, ndim = 0, nresponse = 0, nresamples = 0, seed = 12345
        integer :: scale_exponent = 0, completed_resamples = 0
        character(len=10) :: wild = 'rademacher'
        logical :: used_sort = .false., units_overflow = .false.
        ! Entries are ordered trace, Frobenius norm, largest eigenvalue.
        real(dp) :: statistic(3) = 0.0_dp, scaled_statistic(3) = 0.0_dp
        real(dp) :: pvalue(3) = 0.0_dp, mcse(3) = 0.0_dp
        integer :: n_extreme(3) = 0
        real(dp), allocatable :: matrix(:,:), scaled_matrix(:,:), scaled_draws(:,:)
    end type mddm_test_results

    interface mddm_test
        module procedure mddm_test_11, mddm_test_12, mddm_test_21, mddm_test_22
    end interface mddm_test

    public :: linmdd_test, linmdd_test_results

    type :: linmdd_test_results
        integer :: status = mdd_invalid
        integer :: nobs = 0, ndim = 0, nresponse = 0, ncontrols = 0
        integer :: control_rank = 0, residual_df = 0
        integer :: nresamples = 0, seed = 12345, completed_resamples = 0, n_extreme = 0
        integer :: scale_exponent = 0, residual_exponent = 0
        logical :: rank_deficient = .false., units_overflow = .false.
        real(dp) :: rank_rtol = 0.0_dp, max_leverage = 0.0_dp
        character(len=11) :: method = 'wild'
        character(len=10) :: wild = 'rademacher'
        real(dp) :: statistic = 0.0_dp, scaled_statistic = 0.0_dp
        real(dp) :: pvalue = 0.0_dp, mcse = 0.0_dp
        real(dp), allocatable :: residuals(:,:), scaled_residuals(:,:), scaled_draws(:)
    end type linmdd_test_results

    interface linmdd_test
        module procedure linmdd_test_111
        module procedure linmdd_test_112
        module procedure linmdd_test_121
        module procedure linmdd_test_122
        module procedure linmdd_test_211
        module procedure linmdd_test_212
        module procedure linmdd_test_221
        module procedure linmdd_test_222
    end interface linmdd_test

    public :: lagged_mddm_test, lagged_mddm_test_results

    type :: lagged_mddm_test_results
        integer :: status = mdd_invalid
        integer :: nobs = 0, nseries = 0, nresponse = 0, max_lag = 0, first = 0
        integer :: scale_exponent = 0, nresamples = 0, completed_resamples = 0, seed = 12345
        logical :: joint = .true., known_mean = .false., units_overflow = .false.
        character(len=10) :: wild = 'rademacher'
        ! Pairwise Frobenius, pairwise spectral, joint Frobenius, joint spectral.
        real(dp) :: statistic(4) = 0.0_dp, scaled_statistic(4) = 0.0_dp
        real(dp) :: pvalue(4) = 0.0_dp, mcse(4) = 0.0_dp
        integer :: n_extreme(4) = 0
        real(dp), allocatable :: lag_weights(:), lag_statistic(:,:), scaled_lag_statistic(:,:)
        real(dp), allocatable :: lag_pvalue(:,:), lag_mcse(:,:)
        integer, allocatable :: lag_n_extreme(:,:)
        real(dp), allocatable :: lag_matrices(:,:,:), scaled_lag_matrices(:,:,:)
        real(dp), allocatable :: joint_matrix(:,:), scaled_joint_matrix(:,:)
        real(dp), allocatable :: scaled_draws(:,:), scaled_lag_draws(:,:,:)
    end type lagged_mddm_test_results

    interface lagged_mddm_test
        module procedure lagged_mddm_test_11, lagged_mddm_test_12
        module procedure lagged_mddm_test_21, lagged_mddm_test_22
    end interface lagged_mddm_test

    public :: mddm_select_lag, mddm_lag_selection

    type :: mddm_lag_selection
        integer :: status = mdd_invalid
        integer :: nobs = 0, first = 0, nresamples = 0, scale_exponent = 0
        integer :: selected_lag = 0, selected_norm = 0, global_n_extreme = 0
        logical :: units_overflow = .false.
        real(dp) :: global_pvalue = 0.0_dp
        integer, allocatable :: lags(:), norms(:)
        real(dp), allocatable :: statistic(:,:), scaled_statistic(:,:)
        real(dp), allocatable :: pvalue(:,:), adjusted_pvalue(:,:), null_min_pvalue(:)
    end type mddm_lag_selection

    public :: var_mddm_test, mddm_refit_test, mddm_refit_results, mddm_mean_refit, mdd_refit_failure
    integer, parameter :: mdd_refit_failure = 5

    type, extends(lagged_mddm_test_results) :: mddm_refit_results
        integer :: fit_nobs = 0, fit_first = 0, design_rank = -1, design_columns = 0
        integer :: residual_df = -1, completed_refits = 0, callback_status = 0, failed_draw = -1
        integer :: var_lags = -1, residual_exponent = 0
        logical :: custom_model = .false., rank_deficient = .false., residuals_overflow = .false.
        character(len=3) :: trend = ''
        real(dp) :: rank_rtol = 0.0_dp
        real(dp), allocatable :: residuals(:,:), scaled_residuals(:,:)
    end type mddm_refit_results

    abstract interface
        subroutine mddm_mean_refit(design, response, residuals, status)
            import dp
            real(dp), intent(in) :: design(:,:)
            real(dp), intent(in) :: response(:,:)
            real(dp), intent(out) :: residuals(:,:)
            integer, intent(out) :: status
        end subroutine mddm_mean_refit
    end interface

    interface var_mddm_test
        module procedure var_mddm_test_1, var_mddm_test_2
    end interface

    interface mddm_refit_test
        module procedure mddm_refit_test_1, mddm_refit_test_2
    end interface

contains
    function mddm_select_lag(fit,candidates,norm) result(out)
        ! Pooled-rank minP calibration over cumulative weighted pairwise
        ! MDDM tests on the SAME diagnostic sample and bootstrap draws.
        class(lagged_mddm_test_results), intent(in) :: fit
        integer, intent(in), optional :: candidates(:)
        character(len=*), intent(in), optional :: norm
        type(mddm_lag_selection) :: out
        real(dp), allocatable :: accum(:,:), vals(:)
        integer, allocatable :: ord(:), ranks(:), minrank(:), obsrank(:,:)
        integer :: nb, nt, k, nc, h, j, i, r, nn, pos, best, low
        real(dp) :: denom, threshold
        character(len=:), allocatable :: method
        out%global_pvalue = ieee_value(0.0_dp,ieee_quiet_nan)
        if (fit%status /= mdd_success) then
            out%status = fit%status
            return
        end if
        nb = fit%completed_resamples
        k = fit%max_lag
        if (nb < 1 .or. nb /= fit%nresamples .or. k < 1 .or. nb > 1000000) return
        if (.not.allocated(fit%scaled_lag_draws) .or. .not.allocated(fit%scaled_lag_statistic) .or. &
            .not.allocated(fit%lag_weights)) return
        if (any(shape(fit%scaled_lag_draws) /= [2,k,nb])) return
        if (any(shape(fit%scaled_lag_statistic) /= [2,k])) return
        if (size(fit%lag_weights) /= k) return
        if (.not.all(ieee_is_finite(fit%scaled_lag_draws)) .or. &
            .not.all(ieee_is_finite(fit%scaled_lag_statistic)) .or. &
            .not.all(ieee_is_finite(fit%lag_weights))) return
        if (any(fit%scaled_lag_draws < 0.0_dp) .or. any(fit%scaled_lag_statistic < 0.0_dp) .or. &
            any(fit%lag_weights < 0.0_dp) .or. any(fit%lag_weights > 1.0_dp)) return
        nt = nb+1
        method = 'both'
        if (present(norm)) method = trim(adjustl(norm))
        select case (method)
        case ('both')
            out%norms = [1,2]
        case ('frobenius')
            out%norms = [1]
        case ('spectral')
            out%norms = [2]
        case default
            return
        end select
        nn = size(out%norms)
        if (present(candidates)) then
            nc = size(candidates)
            if (nc < 1 .or. nc > k) return
            if (any(candidates < 1) .or. any(candidates > k)) return
            if (any(candidates(2:) <= candidates(:nc-1))) return
            out%lags = candidates
        else
            nc = k
            out%lags = [(i,i=1,k)]
        end if
        if (real(nt,dp)*real(nc,dp)*real(nn,dp) > 10000000.0_dp .or. &
            real(nt,dp)*real(k,dp)*real(nn,dp) > 20000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        out%nresamples = nb
        out%nobs = fit%nobs
        out%first = fit%first
        out%scale_exponent = fit%scale_exponent
        allocate(accum(nn,nt),vals(nt),ord(nt),ranks(nt),minrank(nt),obsrank(nn,nc))
        allocate(out%scaled_statistic(nn,nc),out%statistic(nn,nc),out%pvalue(nn,nc), &
            out%adjusted_pvalue(nn,nc),out%null_min_pvalue(nb))
        accum = 0.0_dp
        minrank = nt
        best = nt+1
        pos = 1
        denom = real(nt,dp)
        do h = 1,out%lags(nc)
            do j = 1,nn
                r = out%norms(j)
                accum(j,1) = accum(j,1)+fit%lag_weights(h)*fit%scaled_lag_statistic(r,h)
                accum(j,2:) = accum(j,2:)+fit%lag_weights(h)*fit%scaled_lag_draws(r,h,:)
            end do
            if (h /= out%lags(pos)) cycle
            if (.not.all(ieee_is_finite(accum))) return
            do j = 1,nn
                vals = accum(j,:)
                call mdd_order(vals,ord)
                ! Conservative upper ranks including the observed row. The
                ! monotone lower pointer counts near ties as exceedances.
                low = 1
                do i = 1,nt
                    threshold = vals(ord(i))*(1.0_dp-512.0_dp*epsilon(1.0_dp))
                    do while (low < i)
                        if (vals(ord(low)) >= threshold) exit
                        low = low+1
                    end do
                    ranks(ord(i)) = nt-low+1
                end do
                minrank = min(minrank,ranks)
                obsrank(j,pos) = ranks(1)
                out%scaled_statistic(j,pos) = vals(1)
                out%statistic(j,pos) = restore_units(vals(1),fit%scale_exponent,out%units_overflow)
                if (ranks(1) < best) then
                    best = ranks(1)
                    out%selected_lag = h
                    out%selected_norm = out%norms(j)
                end if
            end do
            pos = pos+1
        end do
        out%pvalue = real(obsrank,dp)/denom
        do i = 1,nc
            do j = 1,nn
                out%adjusted_pvalue(j,i) = real(count(minrank <= obsrank(j,i)),dp)/denom
            end do
        end do
        out%global_n_extreme = count(minrank(2:) <= minrank(1))
        out%global_pvalue = real(out%global_n_extreme+1,dp)/denom
        out%null_min_pvalue = real(minrank(2:),dp)/denom
        out%status = mdd_success
    end function mddm_select_lag

    function var_mddm_test_1(y,lags,max_lag,trend,hold_back,first,joint,nresamples,seed,wild,rtol) result(out)
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: lags
        integer, intent(in) :: max_lag
        character(len=*), intent(in), optional :: trend
        integer, intent(in), optional :: hold_back
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(mddm_refit_results) :: out
        out = var_mddm_test_2(reshape(y,[size(y),1]),lags,max_lag,trend,hold_back,first,joint,nresamples,seed,wild,rtol)
    end function var_mddm_test_1

    function var_mddm_test_2(y,lags,max_lag,trend,hold_back,first,joint,nresamples,seed,wild,rtol) result(out)
        ! Fixed original lag regressors, not a recursively simulated VAR.
        real(dp), intent(in) :: y(:,:)
        integer, intent(in) :: lags
        integer, intent(in) :: max_lag
        character(len=*), intent(in), optional :: trend
        integer, intent(in), optional :: hold_back
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(mddm_refit_results) :: out
        real(dp), allocatable :: design(:,:)
        character(len=:), allocatable :: tr
        integer :: nt,p,drop,n,kdet,k,j,i
        call mdh_refit_init(out)
        nt = size(y,1)
        p = size(y,2)
        if (p < 1 .or. lags < 0 .or. lags >= nt) return
        tr = 'c'
        if (present(trend)) tr = trim(adjustl(trend))
        select case(tr)
        case('n')
            kdet = 0
        case('c')
            kdet = 1
        case('ct')
            kdet = 2
        case('ctt')
            kdet = 3
        case default
            return
        end select
        drop = lags
        if (present(hold_back)) drop = hold_back
        if (drop < lags .or. drop >= nt) return
        n = nt-drop
        if (real(n,dp)*(real(p,dp)*real(lags,dp)+real(kdet,dp)) > 10000000.0_dp .or. &
            real(p,dp)*real(lags,dp)+real(kdet,dp) > 1000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        k = kdet+p*lags
        allocate(design(n,k))
        if (kdet >= 1) design(:,1) = 1.0_dp
        if (kdet >= 2) then
            do i = 1,n
                design(i,2) = real(drop+i,dp)
            end do
        end if
        if (kdet >= 3) design(:,3) = design(:,2)**2
        do j = 1,lags
            design(:,kdet+(j-1)*p+1:kdet+j*p) = y(drop-j+1:nt-j,:)
        end do
        out = mddm_refit_test_2(y,design,max_lag,first=first,joint=joint,nresamples=nresamples, &
            seed=seed,wild=wild,rtol=rtol)
        out%var_lags = lags
        out%trend = tr
    end function var_mddm_test_2

    function mddm_refit_test_1(y,design,max_lag,refit,first,joint,nresamples,seed,wild,rtol) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: design(:,:)
        integer, intent(in) :: max_lag
        procedure(mddm_mean_refit), optional :: refit
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(mddm_refit_results) :: out
        out = mddm_refit_test_2(reshape(y,[size(y),1]),design,max_lag,refit,first,joint,nresamples,seed,wild,rtol)
    end function mddm_refit_test_1

    function mddm_refit_test_2(y,design,max_lag,refit,first,joint,nresamples,seed,wild,rtol) result(out)
        ! Fit on all design rows, then diagnose a common trailing subset.
        ! The callback must fit response on the supplied fixed design and
        ! return raw residuals; it must not rebuild lags from pseudo-data.
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: design(:,:)
        integer, intent(in) :: max_lag
        procedure(mddm_mean_refit), optional :: refit
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(mddm_refit_results) :: out
        real(dp), allocatable :: q(:,:), r(:,:), v(:,:), response(:,:), sy(:,:), w(:), draws(:,:,:)
        real(dp) :: tol, rn,rp,rk,base,dense,work,mag,a
        integer :: nt,p,nfit,k,lo,n,offset,nb,sd,nr,e,i,j,b,rc,ce
        integer(int64) :: state
        logical :: jnt, intercept, overflow
        character(len=:), allocatable :: mult
        call mdh_refit_init(out)
        nt = size(y,1)
        p = size(y,2)
        nfit = size(design,1)
        k = size(design,2)
        out%custom_model = present(refit)
        out%fit_nobs = nfit
        out%design_columns = k
        if (p < 1 .or. nfit < 4 .or. nfit > nt .or. max_lag < 1 .or. max_lag >= nt) return
        out%fit_first = nt-nfit+1
        lo = max(max_lag+1,out%fit_first)
        if (present(first)) then
            if (first < lo .or. first > nt) return
            lo = first
        end if
        n = nt-lo+1
        offset = nfit-n
        if (n < max(4,max_lag)) return
        nb = 999
        if (present(nresamples)) nb = nresamples
        sd = 12345
        if (present(seed)) sd = seed
        jnt = .true.
        if (present(joint)) jnt = joint
        mult = 'rademacher'
        if (present(wild)) mult = trim(adjustl(wild))
        if (nb < 0 .or. sd <= 0 .or. int(sd,int64) >= modulus) return
        if (mult /= 'rademacher' .and. mult /= 'mammen' .and. mult /= 'normal') return
        tol = 64.0_dp*epsilon(1.0_dp)*real(max(nfit,k),dp)
        if (present(rtol)) tol = rtol
        if (.not. ieee_is_finite(tol)) return
        if (tol < 0.0_dp .or. tol >= 1.0_dp) return
        ! Bound both the refitted-residual cache and work before invoking callbacks.
        rn = real(n,dp)
        rp = real(p,dp)
        rk = real(k,dp)
        base = rn*rp*rp+rp**3
        dense = rn*rn*rp
        work = real(max_lag,dp)*(real(nb,dp)+1.0_dp)*base
        if (p > 1) work = work+real(max_lag,dp)*((real(nb,dp)+1.0_dp)*dense+rn*rn*rp/2.0_dp)
        if (jnt .and. max_lag > 1) work = work+(real(nb,dp)+1.0_dp)*(base+dense)+ &
            rn*rn*rp*real(max_lag,dp)/2.0_dp
        if (.not.present(refit)) work = work+real(nfit,dp)*(rk*rk+rk*rp*(real(nb,dp)+1.0_dp))
        if (nb > 1000000 .or. p > 128 .or. work > 400000000.0_dp .or. &
            real(nfit,dp)*(rp+rk) > 10000000.0_dp .or. &
            rn*rp*real(nb,dp) > 10000000.0_dp .or. &
            real(n+max_lag,dp)*rp+rn*rp > 10000000.0_dp .or. &
            rp*rp*real(max_lag,dp) > 10000000.0_dp .or. &
            2.0_dp*real(max_lag,dp)*real(nb,dp) > 10000000.0_dp .or. &
            (jnt .and. rn*rp*real(max_lag,dp) > 10000000.0_dp) .or. &
            ((p > 1 .or. (jnt .and. max_lag > 1)) .and. rn*rn > 10000000.0_dp)) then
            out%status = mdd_budget
            return
        end if
        if (.not.all(ieee_is_finite(y(min(lo-max_lag,out%fit_first):,:))) .or. &
            .not.all(ieee_is_finite(design))) return
        out%rank_rtol = tol
        allocate(response(nfit,p),r(nfit,p),v(nfit,p),w(nfit))
        response = y(out%fit_first:,:)
        e = 0
        if (present(refit)) then
            call refit(design,response,r,rc)
            if (rc /= 0) then
                out%status = mdd_refit_failure
                out%callback_status = rc
                out%failed_draw = 0
                return
            end if
            if (.not.all(ieee_is_finite(r))) then
                out%status = mdd_refit_failure
                out%failed_draw = 0
                return
            end if
        else
            ! Exact fixed-design OLS refitting is projection onto the
            ! complement of the same rank-revealed regression space.
            intercept = .false.
            do j = 1,k
                if (design(1,j) /= 0.0_dp .and. all(design(:,j) == design(1,j))) intercept = .true.
            end do
            if (intercept) then
                call linmdd_control_basis(design,tol,q,nr)
                call normalize_columns(response,sy,e)
                r = transpose(sy)
            else
                call mdh_design_basis(design,tol,q,nr)
                mag = maxval(abs(response))
                if (mag /= 0.0_dp) e = exponent(mag)
                r = scale(response,-e)
            end if
            out%design_rank = nr
            out%rank_deficient = nr < k
            out%residual_df = nfit-nr
            if (nr >= nfit) then
                out%status = mdd_degenerate
                return
            end if
            call linmdd_project(q(:,:nr),r)
        end if
        out%residual_exponent = e
        out%scaled_residuals = r
        allocate(out%residuals(nfit,p))
        do j = 1,p
            do i = 1,nfit
                out%residuals(i,j) = restore_units(r(i,j),e,out%residuals_overflow)
            end do
        end do
        allocate(draws(p,n,nb))
        state = int(sd,int64)
        do b = 1,nb
            call weights(w,mult,state)
            if (present(refit)) then
                ! Form pseudo responses in scaled arithmetic, including for
                ! large but finite inputs. The callback sees physical units.
                overflow = .false.
                do j = 1,p
                    do i = 1,nfit
                        mag = max(abs(response(i,j)),abs(r(i,j)))
                        ce = 0
                        if (mag /= 0.0_dp) ce = exponent(mag)
                        a = scale(response(i,j),-ce)+(w(i)-1.0_dp)*scale(r(i,j),-ce)
                        v(i,j) = restore_units(a,ce,overflow)
                    end do
                end do
                if (overflow) then
                    out%status = mdd_refit_failure
                    out%failed_draw = b
                    return
                end if
                call refit(design,v,response,rc)
                ! Restore original responses after using response as output.
                if (rc /= 0) then
                    out%status = mdd_refit_failure
                    out%callback_status = rc
                    out%failed_draw = b
                    return
                end if
                if (.not.all(ieee_is_finite(response))) then
                    out%status = mdd_refit_failure
                    out%failed_draw = b
                    return
                end if
                draws(:,:,b) = transpose(response(offset+1:,:))
                response = y(out%fit_first:,:)
            else
                v = r*spread(w,2,p)
                call linmdd_project(q(:,:nr),v)
                draws(:,:,b) = transpose(v(offset+1:,:))
            end if
            out%completed_refits = b
        end do
        ! Draws are already refitted, not raw weighted residuals. The core
        ! uses the same original lag kernels and common binary scaling.
        out%lagged_mddm_test_results = lagged_mddm_test_core(y,r,max_lag,lo,jnt,nb,sd,mult, &
            refitted=draws,residual_units=e)
    end function mddm_refit_test_2

    subroutine mdh_refit_init(out)
        type(mddm_refit_results), intent(out) :: out
        real(dp) :: nan
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out%statistic = nan
        out%scaled_statistic = nan
        out%pvalue = nan
        out%mcse = nan
    end subroutine mdh_refit_init

    subroutine mdh_design_basis(design,tol,q,nr)
        ! No implicit intercept: normalize each nonzero column, then pivot
        ! and reorthogonalize. Constant columns are handled by the caller.
        real(dp), intent(in) :: design(:,:)
        real(dp), intent(in) :: tol
        real(dp), allocatable, intent(out) :: q(:,:)
        integer, intent(out) :: nr
        real(dp), allocatable :: a(:,:), norms(:), v(:)
        real(dp) :: mag
        integer :: n,k,j,i,pivot,pass,e
        n = size(design,1)
        k = size(design,2)
        allocate(q(n,min(n,k)),a(n,k),norms(k),v(n))
        q = 0.0_dp
        nr = 0
        do j = 1,k
            mag = maxval(abs(design(:,j)))
            a(:,j) = 0.0_dp
            if (mag /= 0.0_dp) then
                e = exponent(mag)
                a(:,j) = scale(design(:,j),-e)
                mag = norm2(a(:,j))
                a(:,j) = a(:,j)/mag
            end if
            norms(j) = norm2(a(:,j))
        end do
        do while (nr < size(q,2))
            pivot = maxloc(norms,dim=1)
            if (norms(pivot) <= tol) exit
            v = a(:,pivot)
            do pass = 1,2
                do i = 1,nr
                    v = v-q(:,i)*dot_product(q(:,i),v)
                end do
            end do
            mag = norm2(v)
            a(:,pivot) = 0.0_dp
            norms(pivot) = 0.0_dp
            if (mag <= tol) cycle
            nr = nr+1
            q(:,nr) = v/mag
            do j = 1,k
                if (norms(j) <= tol) cycle
                do pass = 1,2
                    a(:,j) = a(:,j)-q(:,nr)*dot_product(q(:,nr),a(:,j))
                end do
                norms(j) = norm2(a(:,j))
            end do
        end do
    end subroutine mdh_design_basis

    function lagged_mddm_test_11(y, residuals, max_lag, first, joint, nresamples, seed, wild, known_mean) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: residuals(:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        logical, intent(in), optional :: known_mean
        type(lagged_mddm_test_results) :: out
        out = lagged_mddm_test_22(reshape(y,[size(y),1]), reshape(residuals,[size(residuals),1]), max_lag, &
            first, joint, nresamples, seed, wild, known_mean)
    end function lagged_mddm_test_11

    function lagged_mddm_test_12(y, residuals, max_lag, first, joint, nresamples, seed, wild, known_mean) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: residuals(:,:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        logical, intent(in), optional :: known_mean
        type(lagged_mddm_test_results) :: out
        out = lagged_mddm_test_22(reshape(y,[size(y),1]), residuals, max_lag, &
            first, joint, nresamples, seed, wild, known_mean)
    end function lagged_mddm_test_12

    function lagged_mddm_test_21(y, residuals, max_lag, first, joint, nresamples, seed, wild, known_mean) result(out)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: residuals(:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        logical, intent(in), optional :: known_mean
        type(lagged_mddm_test_results) :: out
        out = lagged_mddm_test_22(y, reshape(residuals,[size(residuals),1]), max_lag, &
            first, joint, nresamples, seed, wild, known_mean)
    end function lagged_mddm_test_21

    function lagged_mddm_test_22(y,residuals,max_lag,first,joint,nresamples,seed,wild,known_mean) result(out)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: residuals(:,:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        logical, intent(in), optional :: known_mean
        type(lagged_mddm_test_results) :: out
        out = lagged_mddm_test_core(y,residuals,max_lag,first,joint,nresamples,seed,wild,known_mean)
    end function lagged_mddm_test_22

    function lagged_mddm_test_core(y, residuals, max_lag, first, joint, nresamples, seed, wild, known_mean, &
            refitted, residual_units) result(out)
        ! Wang, Zhu and Shao (2022), equations (2.4)-(2.5). The residual
        ! array is right-aligned with y. All lag terms use a common sample.
        ! Optional fixed-design bootstrap is restricted to a known mean model.
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: residuals(:,:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: first
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        logical, intent(in), optional :: known_mean
        real(dp), intent(in), optional :: refitted(:,:,:)
        integer, intent(in), optional :: residual_units
        type(lagged_mddm_test_results) :: out
        real(dp), allocatable :: z(:,:), r(:,:), a(:,:), sdraw(:,:), stack(:,:)
        real(dp), allocatable :: draw_r(:,:,:), tmp_r(:,:)
        integer, allocatable :: draw_exponents(:)
        integer :: common, eu, de
        real(dp) :: nan, rn, rp, rm, work, base, dense, s(2), tol(4)
        integer :: nt, ne, p, m, n, lo, j, i, h, b, nb, sd, ex, ey, rc, active
        character(len=:), allocatable :: mult
        nt = size(y,1)
        ne = size(residuals,1)
        p = size(y,2)
        m = size(residuals,2)
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out%statistic = nan
        out%scaled_statistic = nan
        out%pvalue = nan
        out%mcse = nan
        out%nseries = p
        out%nresponse = m
        out%max_lag = max_lag
        if (present(joint)) out%joint = joint
        if (present(known_mean)) out%known_mean = known_mean
        nb = 0
        if (present(nresamples)) nb = nresamples
        sd = 12345
        if (present(seed)) sd = seed
        mult = 'rademacher'
        if (present(wild)) mult = trim(adjustl(wild))
        if (p < 1 .or. m < 1 .or. ne > nt .or. ne < 4) return
        if (max_lag < 1 .or. max_lag >= nt) return
        if (nb < 0 .or. sd <= 0 .or. int(sd,int64) >= modulus) return
        if (nb > 0 .and. .not. out%known_mean .and. .not.present(refitted)) return
        if (mult /= 'rademacher' .and. mult /= 'mammen' .and. mult /= 'normal') return
        lo = max(max_lag+1, nt-ne+1)
        if (present(first)) then
            if (first < lo .or. first > nt) return
            lo = first
        end if
        n = nt-lo+1
        if (n < max(4,max_lag)) return
        out%first = lo
        out%nobs = n
        out%nresamples = nb
        out%seed = sd
        out%wild = mult
        rn = real(n,dp)
        rp = real(p,dp)
        rm = real(m,dp)
        base = rn*rm*rm+rm**3
        dense = rn*rn*rm
        work = real(max_lag,dp)*(real(nb,dp)+1.0_dp)*base
        if (p > 1) work = work+real(max_lag,dp)*((real(nb,dp)+1.0_dp)*dense+rn*rn*rp/2.0_dp)
        if (out%joint .and. max_lag > 1) work = work+(real(nb,dp)+1.0_dp)*(base+dense)+ &
            rn*rn*rp*real(max_lag,dp)/2.0_dp
        if (nb > 1000000 .or. m > 128 .or. work > 400000000.0_dp .or. &
            real(n+max_lag,dp)*rp+rn*rm > 10000000.0_dp .or. &
            rm*rm*real(max_lag,dp) > 10000000.0_dp .or. &
            2.0_dp*real(max_lag,dp)*real(nb,dp) > 10000000.0_dp .or. &
            (out%joint .and. rn*rp*real(max_lag,dp) > 10000000.0_dp) .or. &
            ((p > 1 .or. (out%joint .and. max_lag > 1)) .and. rn*rn > 10000000.0_dp)) then
            out%status = mdd_budget
            return
        end if
        if (.not. all(ieee_is_finite(y(lo-max_lag:nt-1,:))) .or. &
            .not. all(ieee_is_finite(residuals(lo-(nt-ne):,:)))) return
        call normalize_columns(y(lo-max_lag:nt-1,:),z,ex)
        call normalize_columns(residuals(lo-(nt-ne):,:),r,ey)
        ! Refitted draws share a common exponent, even when their raw
        ! magnitudes differ from the observed residuals. Avoid using a
        ! zero array's arbitrary exponent in the common scaling.
        if (present(refitted)) then
            if (any(shape(refitted) /= [m,n,nb])) return
            if (.not.all(ieee_is_finite(refitted))) return
            allocate(draw_r(m,n,nb),draw_exponents(nb))
            common = -huge(0)
            if (any(r /= 0.0_dp)) common = ey
            do b = 1,nb
                call normalize_columns(transpose(refitted(:,:,b)),tmp_r,de)
                draw_r(:,:,b) = tmp_r
                draw_exponents(b) = de
                if (any(tmp_r /= 0.0_dp)) common = max(common,de)
            end do
            if (common == -huge(0)) common = 0
            if (any(r /= 0.0_dp)) r = scale(r,ey-common)
            ey = common
            do b = 1,nb
                if (any(draw_r(:,:,b) /= 0.0_dp)) draw_r(:,:,b) = scale(draw_r(:,:,b),draw_exponents(b)-common)
                do i = 1,m
                    draw_r(i,:,b) = draw_r(i,:,b)-sum(draw_r(i,:,b))/rn
                end do
            end do
        end if
        eu = 0
        if (present(residual_units)) eu = residual_units
        out%scale_exponent = ex+2*(ey+eu)
        do i = 1,m
            r(i,:) = r(i,:)-sum(r(i,:))/rn
        end do
        allocate(out%lag_weights(max_lag),out%lag_statistic(2,max_lag),out%scaled_lag_statistic(2,max_lag), &
            out%lag_matrices(m,m,max_lag),out%scaled_lag_matrices(m,m,max_lag), &
            out%lag_pvalue(2,max_lag),out%lag_mcse(2,max_lag),out%lag_n_extreme(2,max_lag), &
            a(m,m),sdraw(2,nb))
        out%lag_pvalue = nan
        out%lag_mcse = nan
        out%lag_n_extreme = 0
        out%scaled_statistic(1:2) = 0.0_dp
        if (nb > 0) then
            allocate(out%scaled_draws(4,nb),out%scaled_lag_draws(2,max_lag,nb))
            out%scaled_draws = nan
            out%scaled_draws(1:2,:) = 0.0_dp
        end if
        do j = 1,max_lag
            ! n_j=N-j+1 is the weight numerator in the paper, not a
            ! different sample size for the empirical matrix at each lag.
            out%lag_weights(j) = real(n-j+1,dp)/rn/real(j,dp)**2
            h = max_lag-j+1
            call mdh_term(z(:,h:h+n-1),r,nb,sd,mult,a,s,sdraw,rc,draw_r)
            if (rc /= mdd_success) then
                out%status = rc
                return
            end if
            out%scaled_lag_matrices(:,:,j) = a
            out%scaled_lag_statistic(:,j) = s
            out%scaled_statistic(1:2) = out%scaled_statistic(1:2)+out%lag_weights(j)*s
            if (nb > 0) then
                out%scaled_lag_draws(:,j,:) = sdraw
                out%scaled_draws(1:2,:) = out%scaled_draws(1:2,:)+out%lag_weights(j)*sdraw
                do b = 1,nb
                    where (sdraw(:,b) >= s-512.0_dp*epsilon(1.0_dp)*max(abs(s),abs(sdraw(:,b)))) &
                        out%lag_n_extreme(:,j) = out%lag_n_extreme(:,j)+1
                end do
            end if
        end do
        active = 2
        if (out%joint) then
            active = 4
            if (max_lag == 1) then
                a = out%scaled_lag_matrices(:,:,1)
                s = out%scaled_lag_statistic(:,1)
                if (nb > 0) sdraw = out%scaled_lag_draws(:,1,:)
            else
                allocate(stack(p*max_lag,n))
                do j = 1,max_lag
                    h = max_lag-j+1
                    stack((j-1)*p+1:j*p,:) = z(:,h:h+n-1)
                end do
                call mdh_term(stack,r,nb,sd,mult,a,s,sdraw,rc,draw_r)
                if (rc /= mdd_success) then
                    out%status = rc
                    return
                end if
            end if
            out%scaled_joint_matrix = a
            allocate(out%joint_matrix(m,m))
            do i = 1,m
                do j = 1,m
                    out%joint_matrix(i,j) = restore_units(a(i,j),out%scale_exponent,out%units_overflow)
                end do
            end do
            out%scaled_statistic(3:4) = s
            if (nb > 0) out%scaled_draws(3:4,:) = sdraw
        end if
        do h = 1,max_lag
            do i = 1,m
                do j = 1,m
                    out%lag_matrices(i,j,h) = restore_units(out%scaled_lag_matrices(i,j,h), &
                        out%scale_exponent,out%units_overflow)
                end do
            end do
            do j = 1,2
                out%lag_statistic(j,h) = restore_units(out%scaled_lag_statistic(j,h), &
                    out%scale_exponent,out%units_overflow)
            end do
        end do
        do j = 1,active
            out%statistic(j) = restore_units(out%scaled_statistic(j),out%scale_exponent,out%units_overflow)
        end do
        if (nb > 0) then
            do b = 1,nb
                tol(:active) = 512.0_dp*epsilon(1.0_dp)*max(abs(out%scaled_draws(:active,b)), &
                    abs(out%scaled_statistic(:active)))
                where (out%scaled_draws(:active,b) >= out%scaled_statistic(:active)-tol(:active)) &
                    out%n_extreme(:active) = out%n_extreme(:active)+1
            end do
            out%completed_resamples = nb
            out%pvalue(:active) = (real(out%n_extreme(:active),dp)+1.0_dp)/(real(nb,dp)+1.0_dp)
            out%mcse(:active) = sqrt(out%pvalue(:active)*(1.0_dp-out%pvalue(:active))/(real(nb,dp)+1.0_dp))
            out%lag_pvalue = (real(out%lag_n_extreme,dp)+1.0_dp)/(real(nb,dp)+1.0_dp)
            out%lag_mcse = sqrt(out%lag_pvalue*(1.0_dp-out%lag_pvalue)/(real(nb,dp)+1.0_dp))
        end if
        out%status = mdd_success
    end function lagged_mddm_test_core

    subroutine mdh_term(z,r,nb,sd,mult,a,s,draws,status,refitted)
        ! Replay a local multiplier stream at every lag, sharing exactly
        ! the same observation weights across all lag and joint statistics.
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: r(:,:)
        integer, intent(in) :: nb
        integer, intent(in) :: sd
        character(len=*), intent(in) :: mult
        real(dp), intent(out) :: a(:,:)
        real(dp), intent(out) :: s(:)
        real(dp), intent(out) :: draws(:,:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: refitted(:,:,:)
        real(dp), allocatable :: kernel(:,:), gaps(:), v(:,:), w(:), tmp(:,:)
        integer, allocatable :: ord(:)
        integer :: n, m, i, j, b
        integer(int64) :: state
        real(dp) :: rn, bound, norms(3)
        n = size(r,2)
        m = size(r,1)
        rn = real(n,dp)
        status = mdd_success
        a = 0.0_dp
        s = 0.0_dp
        draws = 0.0_dp
        if (all(r == 0.0_dp) .and. .not.present(refitted)) return
        if (all(z == spread(z(:,1),2,n))) return
        allocate(v(m,n),w(n),tmp(m,m))
        if (size(z,1) == 1) then
            allocate(ord(n),gaps(n-1),kernel(0,0))
            call mdd_order(z(1,:),ord)
            gaps = z(1,ord(2:))-z(1,ord(:n-1))
            bound = sum(gaps)
        else
            allocate(kernel(n,n),ord(0),gaps(0))
            kernel = 0.0_dp
            do i = 1,n-1
                do j = i+1,n
                    kernel(i,j) = -norm2(z(:,i)-z(:,j))
                    kernel(j,i) = kernel(i,j)
                end do
            end do
            bound = maxval(abs(kernel))
        end if
        v = r/rn
        call mddm_boot_matrix(v,kernel,ord,gaps,a)
        call mddm_norms(a,bound*sum(abs(v))**2,norms,status)
        if (status /= mdd_success) return
        s = rn*norms(2:3)
        state = int(sd,int64)
        do b = 1,nb
            if (present(refitted)) then
                v = refitted(:,:,b)/rn
            else
                call weights(w,mult,state)
                do i = 1,n
                    v(:,i) = r(:,i)*w(i)
                end do
                do i = 1,m
                    v(i,:) = (v(i,:)-sum(v(i,:))/rn)/rn
                end do
            end if
            call mddm_boot_matrix(v,kernel,ord,gaps,tmp)
            call mddm_norms(tmp,bound*sum(abs(v))**2,norms,status)
            if (status /= mdd_success) return
            draws(:,b) = rn*norms(2:3)
        end do
    end subroutine mdh_term

    function linmdd_test_111(x, y, z, nresamples, seed, method, wild, rtol) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(linmdd_test_results) :: out
        out = linmdd_test_222(reshape(x,[size(x),1]), reshape(y,[size(y),1]), reshape(z,[size(z),1]), &
            nresamples, seed, method, wild, rtol)
    end function linmdd_test_111

    function linmdd_test_112(x, y, z, nresamples, seed, method, wild, rtol) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(linmdd_test_results) :: out
        out = linmdd_test_222(reshape(x,[size(x),1]), reshape(y,[size(y),1]), z, &
            nresamples, seed, method, wild, rtol)
    end function linmdd_test_112

    function linmdd_test_121(x, y, z, nresamples, seed, method, wild, rtol) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(linmdd_test_results) :: out
        out = linmdd_test_222(reshape(x,[size(x),1]), y, reshape(z,[size(z),1]), &
            nresamples, seed, method, wild, rtol)
    end function linmdd_test_121

    function linmdd_test_122(x, y, z, nresamples, seed, method, wild, rtol) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(linmdd_test_results) :: out
        out = linmdd_test_222(reshape(x,[size(x),1]), y, z, &
            nresamples, seed, method, wild, rtol)
    end function linmdd_test_122

    function linmdd_test_211(x, y, z, nresamples, seed, method, wild, rtol) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(linmdd_test_results) :: out
        out = linmdd_test_222(x, reshape(y,[size(y),1]), reshape(z,[size(z),1]), &
            nresamples, seed, method, wild, rtol)
    end function linmdd_test_211

    function linmdd_test_212(x, y, z, nresamples, seed, method, wild, rtol) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(linmdd_test_results) :: out
        out = linmdd_test_222(x, reshape(y,[size(y),1]), z, &
            nresamples, seed, method, wild, rtol)
    end function linmdd_test_212

    function linmdd_test_221(x, y, z, nresamples, seed, method, wild, rtol) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(linmdd_test_results) :: out
        out = linmdd_test_222(x, y, reshape(z,[size(z),1]), &
            nresamples, seed, method, wild, rtol)
    end function linmdd_test_221

    function linmdd_test_222(x, y, z, nresamples, seed, method, wild, rtol) result(out)
        ! Linear control adjustment (LinMDD, Jin, Yan and Matteson 2018).
        ! The default fixed-design wild bootstrap refits the null regression.
        ! The optional X-only permutation follows the paper, with the usual
        ! exchangeability caveat (not generally exact for conditional nulls).
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        real(dp), intent(in), optional :: rtol
        type(linmdd_test_results) :: out
        real(dp), allocatable :: xx(:,:), yy(:,:), zz(:,:), q(:,:), r(:,:), v(:,:), w(:)
        real(dp), allocatable :: dist(:), px(:), pz(:)
        integer, allocatable :: perm(:)
        integer :: n, p, m, k, nb, sd, ex, ey, ez, eu, nr, i, j, b, h, t, idx, rc
        integer(int64) :: npair, state
        real(dp) :: rn, rp, rm, rk, work, ranktol, dx, dz, val, acc, corr, term, nan, tie
        real(dp) :: refnorm, obs_bound, draw_bound, absum
        character(len=:), allocatable :: meth, mult
        logical :: permute
        n = size(x,1)
        p = size(x,2)
        m = size(y,2)
        k = size(z,2)
        out%nobs = n
        out%ndim = p
        out%nresponse = m
        out%ncontrols = k
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out%statistic = nan
        out%scaled_statistic = nan
        out%pvalue = nan
        out%mcse = nan
        nb = 999
        if (present(nresamples)) nb = nresamples
        sd = 12345
        if (present(seed)) sd = seed
        meth = 'wild'
        if (present(method)) meth = trim(adjustl(method))
        mult = 'rademacher'
        if (present(wild)) mult = trim(adjustl(wild))
        if (n < 4 .or. p < 1 .or. m < 1 .or. k < 1) return
        if (size(y,1) /= n .or. size(z,1) /= n) return
        if (nb < 0 .or. sd <= 0 .or. int(sd,int64) >= modulus) return
        if (meth /= 'wild' .and. meth /= 'permutation') return
        if (mult /= 'rademacher' .and. mult /= 'mammen' .and. mult /= 'normal') return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y)) .or. &
            .not. all(ieee_is_finite(z))) return
        ranktol = real(max(n,k),dp)*epsilon(1.0_dp)
        if (present(rtol)) ranktol = rtol
        if (.not. ieee_is_finite(ranktol)) return
        if (ranktol <= 0.0_dp .or. ranktol >= 1.0_dp) return
        out%rank_rtol = ranktol
        out%nresamples = nb
        out%seed = sd
        out%method = meth
        out%wild = mult
        permute = meth == 'permutation'
        rn = real(n,dp)
        rp = real(p,dp)
        rm = real(m,dp)
        rk = real(k,dp)
        npair = int(n,int64)*int(n-1,int64)/2_int64
        work = rn*(rk*rk*4.0_dp+rk*rm*4.0_dp) + real(npair,dp)*(rp+rk+rm+3.0_dp)
        if (permute) then
            work = work+real(nb,dp)*real(npair,dp)*4.0_dp
        else
            work = work+real(nb,dp)*(rn*(rk+1.0_dp)*rm*4.0_dp+real(npair,dp)*(rm+2.0_dp))
        end if
        if (nb > 1000000 .or. k > 256 .or. rn*(rp+rm+rk) > 10000000.0_dp .or. &
            npair > 4000000_int64 .or. work > 400000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        call normalize_columns(x,xx,ex)
        call normalize_columns(z,zz,ez)
        call normalize_columns(y,yy,ey)
        if (all(xx == 0.0_dp) .or. all(yy == 0.0_dp)) then
            out%status = mdd_degenerate
            return
        end if
        eu = max(ex,ez)
        if (all(zz == 0.0_dp)) eu = ex
        out%scale_exponent = eu+2*ey
        out%residual_exponent = ey
        ! Per-column scaling is used ONLY for the regression basis. Joint
        ! predictor/control distances retain their original relative units.
        call linmdd_control_basis(z,ranktol,q,nr)
        out%control_rank = nr
        out%residual_df = n-nr
        out%rank_deficient = nr-1 < k
        out%max_leverage = maxval(sum(q(:,:nr)**2,dim=2))
        if (nr >= n) then
            out%status = mdd_degenerate
            return
        end if
        r = transpose(yy)
        do j = 1,m
            r(:,j) = r(:,j)-sum(r(:,j))/rn
        end do
        refnorm = norm2(r)
        call linmdd_project(q(:,:nr),r)
        if (norm2(r) <= 128.0_dp*epsilon(1.0_dp)*refnorm) then
            out%status = mdd_degenerate
            return
        end if
        out%scaled_residuals = r
        allocate(out%residuals(n,m))
        do j = 1,m
            do i = 1,n
                out%residuals(i,j) = restore_units(r(i,j),ey,out%units_overflow)
            end do
        end do
        xx = scale(xx,ex-eu)
        if (any(zz /= 0.0_dp)) zz = scale(zz,ez-eu)
        allocate(dist(int(npair)),stat=rc)
        if (rc /= 0) then
            out%status = mdd_budget
            return
        end if
        if (permute .and. nb > 0) then
            allocate(px(int(npair)),pz(int(npair)),perm(n),stat=rc)
            if (rc /= 0) then
                out%status = mdd_budget
                return
            end if
        end if
        idx = 0
        do j = 1,n-1
            do i = j+1,n
                idx = idx+1
                dx = norm2(xx(:,i)-xx(:,j))
                dz = norm2(zz(:,i)-zz(:,j))
                dist(idx) = norm2([dx,dz])
                if (allocated(px)) then
                    px(idx) = dx
                    pz(idx) = dz
                end if
            end do
        end do
        call linmdd_trace(dist,r,out%scaled_statistic,obs_bound)
        out%statistic = restore_units(out%scaled_statistic,out%scale_exponent,out%units_overflow)
        if (nb == 0) then
            out%status = mdd_success
            return
        end if
        allocate(out%scaled_draws(nb),v(n,m),w(n),stat=rc)
        if (rc /= 0) then
            out%status = mdd_budget
            return
        end if
        out%scaled_draws = nan
        if (permute) then
            ! Reuse the distance storage for fixed response inner products.
            idx = 0
            do j = 1,n-1
                do i = j+1,n
                    idx = idx+1
                    dist(idx) = -2.0_dp*dot_product(r(i,:),r(j,:))/rn
                end do
            end do
        end if
        state = int(sd,int64)
        do b = 1,nb
            if (permute) then
                do i = 1,n
                    perm(i) = i
                end do
                do i = n,2,-1
                    h = 1+int(uniform(state)*real(i,dp))
                    t = perm(i)
                    perm(i) = perm(h)
                    perm(h) = t
                end do
                acc = 0.0_dp
                corr = 0.0_dp
                absum = 0.0_dp
                idx = 0
                do j = 1,n-1
                    do i = j+1,n
                        idx = idx+1
                        h = min(perm(i),perm(j))
                        t = max(perm(i),perm(j))
                        dx = px((h-1)*(2*n-h)/2+t-h)
                        term = dist(idx)*norm2([dx,pz(idx)])
                        call linmdd_add(acc,corr,term)
                        absum = absum+abs(term)
                    end do
                end do
                val = max(0.0_dp,acc)
                draw_bound = absum
            else
                call weights(w,mult,state)
                do i = 1,n
                    v(i,:) = r(i,:)*w(i)
                end do
                ! Y* = fitted(Y|Z) + w*r. Its OLS residual is exactly
                ! (I-QQ^T)(w*r); no new factorization is needed.
                call linmdd_project(q(:,:nr),v)
                call linmdd_trace(dist,v,val,draw_bound)
            end if
            out%scaled_draws(b) = val
            ! A cancellation-aware allowance protects mathematical ties, e.g.
            ! when the distance kernel is entirely in the control span.
            tie = epsilon(1.0_dp)*max(512.0_dp*max(val,out%scaled_statistic), &
                128.0_dp*max(obs_bound,draw_bound))
            if (val >= out%scaled_statistic-tie) out%n_extreme = out%n_extreme+1
            out%completed_resamples = b
        end do
        out%pvalue = (real(out%n_extreme,dp)+1.0_dp)/(real(nb,dp)+1.0_dp)
        out%mcse = sqrt(out%pvalue*(1.0_dp-out%pvalue)/(real(nb,dp)+1.0_dp))
        out%status = mdd_success
    end function linmdd_test_222

    subroutine linmdd_control_basis(z,rtol,q,nr)
        ! Rank-revealing twice-reorthogonalized modified Gram-Schmidt with
        ! column pivoting. Centered, separately scaled columns avoid loss
        ! of rank when control variables have very different units.
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: rtol
        real(dp), allocatable, intent(out) :: q(:,:)
        integer, intent(out) :: nr
        real(dp), allocatable :: a(:,:), col(:,:)
        real(dp) :: norms(size(z,2)), v(size(z,1)), rn, mag
        integer :: n, k, j, i, e, pivot, pass
        n = size(z,1)
        k = size(z,2)
        rn = real(n,dp)
        allocate(q(n,min(n,k+1)),a(n,k))
        q = 0.0_dp
        q(:,1) = 1.0_dp/sqrt(rn)
        nr = 1
        do j = 1,k
            call normalize_columns(z(:,j:j),col,e)
            a(:,j) = col(1,:)-sum(col(1,:))/rn
            mag = norm2(a(:,j))
            if (mag > 0.0_dp) a(:,j) = a(:,j)/mag
            norms(j) = norm2(a(:,j))
        end do
        do while (nr < size(q,2))
            pivot = maxloc(norms,dim=1)
            if (norms(pivot) <= rtol) exit
            v = a(:,pivot)
            do pass = 1,2
                do i = 1,nr
                    v = v-q(:,i)*dot_product(q(:,i),v)
                end do
            end do
            mag = norm2(v)
            norms(pivot) = 0.0_dp
            a(:,pivot) = 0.0_dp
            if (mag <= rtol) cycle
            nr = nr+1
            q(:,nr) = v/mag
            do j = 1,k
                if (norms(j) <= rtol) cycle
                do pass = 1,2
                    a(:,j) = a(:,j)-q(:,nr)*dot_product(q(:,nr),a(:,j))
                end do
                norms(j) = norm2(a(:,j))
            end do
        end do
    end subroutine linmdd_control_basis

    subroutine linmdd_project(q,r)
        real(dp), intent(in) :: q(:,:)
        real(dp), intent(inout) :: r(:,:)
        integer :: i, j, pass
        do pass = 1,2
            do j = 1,size(r,2)
                do i = 1,size(q,2)
                    r(:,j) = r(:,j)-q(:,i)*dot_product(q(:,i),r(:,j))
                end do
            end do
        end do
    end subroutine linmdd_project

    subroutine linmdd_add(acc,corr,term)
        real(dp), intent(inout) :: acc
        real(dp), intent(inout) :: corr
        real(dp), intent(in) :: term
        real(dp) :: y, t
        y = term-corr
        t = acc+y
        corr = (t-acc)-y
        acc = t
    end subroutine linmdd_add

    subroutine linmdd_trace(dist,r,val,bound)
        ! n times the biased squared MDD (trace of the MDD matrix),
        ! evaluated without explicitly double-centering the distance matrix.
        real(dp), intent(in) :: dist(:)
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(out) :: val
        real(dp), intent(out) :: bound
        real(dp) :: acc, corr, rn, term
        integer :: n, i, j, idx
        n = size(r,1)
        rn = real(n,dp)
        acc = 0.0_dp
        corr = 0.0_dp
        bound = 0.0_dp
        idx = 0
        do j = 1,n-1
            do i = j+1,n
                idx = idx+1
                term = -dist(idx)*dot_product(r(i,:),r(j,:))
                call linmdd_add(acc,corr,term)
                bound = bound+abs(term)
            end do
        end do
        val = max(0.0_dp,2.0_dp*acc/rn)
        bound = 2.0_dp*bound/rn
    end subroutine linmdd_trace

    function mddm_test_11(x, y, nresamples, seed, wild) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        type(mddm_test_results) :: out
        out = mddm_test_22(reshape(x,[size(x),1]),reshape(y,[size(y),1]),nresamples,seed,wild)
    end function mddm_test_11

    function mddm_test_12(x, y, nresamples, seed, wild) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        type(mddm_test_results) :: out
        out = mddm_test_22(reshape(x,[size(x),1]),y,nresamples,seed,wild)
    end function mddm_test_12

    function mddm_test_21(x, y, nresamples, seed, wild) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        type(mddm_test_results) :: out
        out = mddm_test_22(x,reshape(y,[size(y),1]),nresamples,seed,wild)
    end function mddm_test_21

    function mddm_test_22(x, y, nresamples, seed, wild) result(out)
        ! Fixed-design wild bootstrap for E(Y|X)=E(Y), independent pairs.
        ! A shared multiplier per observation preserves cross-response dependence.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: wild
        type(mddm_test_results) :: out
        real(dp), allocatable :: z(:,:), r(:,:), v(:,:), kernel(:,:), gaps(:), w(:), a(:,:)
        integer, allocatable :: ord(:)
        integer :: n, p, m, nb, sd, ex, ey, i, j, b, rc
        integer(int64) :: state
        real(dp) :: rn, rp, rm, work, tol(3), s(3), nan, bound
        character(len=:), allocatable :: mult
        n = size(x,1)
        p = size(x,2)
        m = size(y,2)
        out%nobs = n
        out%ndim = p
        out%nresponse = m
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out%pvalue = nan
        out%mcse = nan
        nb = 999
        if (present(nresamples)) nb = nresamples
        sd = 12345
        if (present(seed)) sd = seed
        mult = 'rademacher'
        if (present(wild)) mult = trim(adjustl(wild))
        if (n < 4 .or. p < 1 .or. m < 1 .or. size(y,1) /= n) return
        if (nb < 0 .or. sd <= 0 .or. int(sd,int64) >= modulus) return
        if (mult /= 'rademacher' .and. mult /= 'mammen' .and. mult /= 'normal') return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        out%nresamples = nb
        out%seed = sd
        out%wild = mult
        rn = real(n,dp)
        rp = real(p,dp)
        rm = real(m,dp)
        work = rn*rm*rm+rm**3
        if (p > 1) work = work+rn*rn*rm
        work = (real(nb,dp)+1.0_dp)*work
        if (p > 1) work = work+rn*rn*rp/2.0_dp
        if (nb > 1000000 .or. m > 128 .or. rn*(rp+rm) > 10000000.0_dp .or. &
            work > 400000000.0_dp .or. (p > 1 .and. rn*rn > 10000000.0_dp)) then
            out%status = mdd_budget
            return
        end if
        call normalize_columns(x,z,ex)
        call normalize_columns(y,r,ey)
        out%scale_exponent = ex+2*ey
        out%used_sort = p == 1
        if (all(z == 0.0_dp) .or. all(r == 0.0_dp)) then
            out%status = mdd_degenerate
            return
        end if
        do i = 1,m
            r(i,:) = r(i,:)-sum(r(i,:))/rn
        end do
        allocate(v(m,n),w(n),a(m,m))
        if (p == 1) then
            allocate(ord(n),gaps(n-1),kernel(0,0))
            call mdd_order(z(1,:),ord)
            gaps = z(1,ord(2:))-z(1,ord(:n-1))
            bound = sum(gaps)
        else
            allocate(kernel(n,n),ord(0),gaps(0))
            kernel = 0.0_dp
            do i = 1,n-1
                do j = i+1,n
                    kernel(i,j) = -norm2(z(:,i)-z(:,j))
                    kernel(j,i) = kernel(i,j)
                end do
            end do
            bound = maxval(abs(kernel))
        end if
        ! Distances are fixed; recenter every weighted response. This is
        ! equivalent to using the doubly centered negative distance kernel.
        v = r/rn
        call mddm_boot_matrix(v,kernel,ord,gaps,a)
        call mddm_norms(a,bound*sum(abs(v))**2,s,rc)
        if (rc /= mdd_success) then
            out%status = rc
            return
        end if
        out%scaled_matrix = a
        out%scaled_statistic = rn*s
        allocate(out%matrix(m,m))
        do i = 1,m
            do j = 1,m
                out%matrix(i,j) = restore_units(a(i,j),out%scale_exponent,out%units_overflow)
            end do
        end do
        do i = 1,3
            out%statistic(i) = restore_units(out%scaled_statistic(i),out%scale_exponent,out%units_overflow)
        end do
        if (nb > 0) then
            allocate(out%scaled_draws(3,nb))
            out%scaled_draws = nan
            state = int(sd,int64)
            do b = 1,nb
                call weights(w,mult,state)
                do i = 1,n
                    v(:,i) = r(:,i)*w(i)
                end do
                do i = 1,m
                    v(i,:) = (v(i,:)-sum(v(i,:))/rn)/rn
                end do
                call mddm_boot_matrix(v,kernel,ord,gaps,a)
                call mddm_norms(a,bound*sum(abs(v))**2,s,rc)
                if (rc /= mdd_success) then
                    out%status = rc
                    return
                end if
                s = rn*s
                out%scaled_draws(:,b) = s
                tol = 512.0_dp*epsilon(1.0_dp)*max(abs(s),abs(out%scaled_statistic))
                where (s >= out%scaled_statistic-tol) out%n_extreme = out%n_extreme+1
                out%completed_resamples = b
            end do
            out%pvalue = (real(out%n_extreme,dp)+1.0_dp)/(real(nb,dp)+1.0_dp)
            out%mcse = sqrt(out%pvalue*(1.0_dp-out%pvalue)/(real(nb,dp)+1.0_dp))
        end if
        out%status = mdd_success
    end function mddm_test_22

    subroutine mddm_boot_matrix(v,kernel,ord,gaps,a)
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(in) :: kernel(:,:)
        integer, intent(in) :: ord(:)
        real(dp), intent(in) :: gaps(:)
        real(dp), intent(out) :: a(:,:)
        real(dp) :: c(size(v,1)), delta
        integer :: i, j, n, m
        n = size(v,2)
        m = size(v,1)
        if (size(ord) == 0) then
            a = matmul(matmul(v,kernel),transpose(v))
        else
            ! Exact one-dimensional distance identity, using the closer
            ! endpoint for each prefix to reduce cancellation.
            a = 0.0_dp
            c = 0.0_dp
            do i = 1,n/2
                c = c+v(:,ord(i))
                delta = 2.0_dp*gaps(i)
                if (delta == 0.0_dp) cycle
                do j = 1,m
                    a(:,j) = a(:,j)+delta*c*c(j)
                end do
            end do
            c = 0.0_dp
            do i = n,n/2+2,-1
                c = c+v(:,ord(i))
                delta = 2.0_dp*gaps(i-1)
                if (delta == 0.0_dp) cycle
                do j = 1,m
                    a(:,j) = a(:,j)+delta*c*c(j)
                end do
            end do
        end if
        a = 0.5_dp*(a+transpose(a))
    end subroutine mddm_boot_matrix

    subroutine mddm_norms(a,bound,s,status)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: bound
        real(dp), intent(out) :: s(3)
        integer, intent(out) :: status
        real(dp) :: eig(size(a,1)), vectors(size(a,1),size(a,1)), mag, tol
        integer :: rc, m
        m = size(a,1)
        s = 0.0_dp
        status = mdd_success
        mag = maxval(abs(a))
        if (mag == 0.0_dp) return
        ! Numerical PSD safeguard. In exact arithmetic the MDD matrix is
        ! PSD. An absolute allowance handles cancellation in dense products.
        tol = 128.0_dp*epsilon(1.0_dp)*bound
        if (m == 1) then
            if (a(1,1) < -tol) status = mdd_eigen_failure
            s = max(0.0_dp,a(1,1))
            return
        end if
        call symmetric_eigen_jacobi(a/mag,eig,vectors,rc)
        if (rc /= 0) then
            status = mdd_eigen_failure
            return
        end if
        if (minval(eig)*mag < -max(tol,1.0e-11_dp*mag)) then
            status = mdd_eigen_failure
            return
        end if
        eig = max(eig,0.0_dp)
        s = mag*[sum(eig),norm2(eig),maxval(eig)]
    end subroutine mddm_norms

    function vecvmddm_fit_11(x,y,center) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        logical, intent(in), optional :: center
        type(vecvmddm_results) :: out
        out = vecvmddm_fit_22(reshape(x,[size(x),1]),reshape(y,[size(y),1]),center)
    end function vecvmddm_fit_11

    function vecvmddm_fit_12(x,y,center) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        logical, intent(in), optional :: center
        type(vecvmddm_results) :: out
        out = vecvmddm_fit_22(reshape(x,[size(x),1]),y,center)
    end function vecvmddm_fit_12

    function vecvmddm_fit_21(x,y,center) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        logical, intent(in), optional :: center
        type(vecvmddm_results) :: out
        out = vecvmddm_fit_22(x,reshape(y,[size(y),1]),center)
    end function vecvmddm_fit_21

    function vecvmddm_fit_22(x,y,center) result(out)
        ! MDDM(vec(YY^T)|X), using column-major vectorization.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        logical, intent(in), optional :: center
        type(vecvmddm_results) :: out
        real(dp), allocatable :: a(:,:), r(:,:)
        integer :: n,p,q,e,ey
        n = size(y,1)
        p = size(y,2)
        q = size(x,2)
        out%nobs = n
        out%nresponse = p
        out%ndim = q
        if (present(center)) out%centered = center
        if (n < 2 .or. p < 1 .or. q < 1 .or. size(x,1) /= n) return
        if (p > 16 .or. vec_work(n,q,p) > 2.0e8_dp .or. &
            real(n,dp)*(real(p,dp)**2+real(q,dp)+p) > 1.0e7_dp) then
            out%status = mdd_budget
            return
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) return
        call vec_residuals(y,out%centered,r,ey)
        call vec_matrix(x,r,a,e,out%used_sort)
        e = e+4*ey
        call vec_store_single(a,e,n,out)
        out%status = mdd_success
    end function vecvmddm_fit_22

    subroutine vec_residuals(y,center,r,e)
        real(dp), intent(in) :: y(:,:)
        logical, intent(in) :: center
        real(dp), allocatable, intent(out) :: r(:,:)
        integer, intent(out) :: e
        integer :: i
        real(dp) :: magnitude
        if (center) then
            call normalize_columns(y,r,e)
            do i=1,size(y,2)
                r(i,:) = r(i,:)-sum(r(i,:))/real(size(y,1),dp)
            end do
        else
            magnitude = maxval(abs(y))
            e = 0
            if (magnitude > 0.0_dp) e = exponent(magnitude)
            r = transpose(scale(y,-e))
        end if
    end subroutine vec_residuals

    real(dp) function vec_work(n,q,p) result(work)
        integer, intent(in) :: n
        integer, intent(in) :: q
        integer, intent(in) :: p
        real(dp) :: rn,m
        rn = real(n,dp)
        m = real(p,dp)**2
        work = rn*m*m
        if (q > 1) work = work+rn*(rn-1.0_dp)/2.0_dp*(real(q,dp)+m)
    end function vec_work

    subroutine vec_matrix(x,r,a,e,used_sort)
        ! r is p by n, already scaled. Center outer-product differences
        ! relative to the first observation to preserve small variations.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: r(:,:)
        real(dp), allocatable, intent(out) :: a(:,:)
        integer, intent(out) :: e
        logical, intent(out) :: used_sort
        real(dp), allocatable :: z(:,:), b(:,:), c(:), v(:,:), d(:), mean_b(:), comp(:,:), delta(:,:)
        integer, allocatable :: ord(:)
        integer :: n,p,m,i,j,k,idx,ex,eb
        real(dp) :: rn,w,mag,bound
        n = size(r,2)
        p = size(r,1)
        m = p*p
        rn = real(n,dp)
        call normalize_columns(x,z,ex)
        allocate(a(m,m),b(m,n),c(m),v(m,m),d(p),mean_b(m),comp(m,m),delta(m,m))
        do i=1,n
            d = r(:,i)-r(:,1)
            do j=1,p
                do k=1,j
                    idx = (j-1)*p+k
                    b(idx,i) = d(k)*r(j,i)+r(k,1)*d(j)
                    b((k-1)*p+j,i) = b(idx,i)
                end do
            end do
        end do
        mean_b = sum(b,dim=2)/rn
        do i=1,n
            b(:,i) = b(:,i)-mean_b
        end do
        mag = maxval(abs(b))
        eb = 0
        if (mag > 0.0_dp) eb = exponent(mag)
        e = ex+2*eb
        a = 0.0_dp
        comp = 0.0_dp
        used_sort = size(x,2) == 1
        if (mag == 0.0_dp .or. all(z == 0.0_dp)) return
        b = scale(b,-eb)/rn
        if (used_sort) then
            allocate(ord(n))
            call mdd_order(z(1,:),ord)
            c = 0.0_dp
            do i=1,n/2
                c = c+b(:,ord(i))
                w = 2.0_dp*(z(1,ord(i+1))-z(1,ord(i)))
                if (w == 0.0_dp) cycle
                do j=1,m
                    v(:,j) = w*c*c(j)
                end do
                call vec_accumulate(a,comp,v,delta)
            end do
            c = 0.0_dp
            do i=n,n/2+2,-1
                c = c+b(:,ord(i))
                w = 2.0_dp*(z(1,ord(i))-z(1,ord(i-1)))
                if (w == 0.0_dp) cycle
                do j=1,m
                    v(:,j) = w*c*c(j)
                end do
                call vec_accumulate(a,comp,v,delta)
            end do
        else
            ! Factor the pairwise sum: one outer product per observation.
            bound = 0.0_dp
            do i=1,n-1
                c = 0.0_dp
                do j=i+1,n
                    w = norm2(z(:,i)-z(:,j))
                    c = c+w*b(:,j)
                end do
                bound = bound+2.0_dp*maxval(abs(b(:,i)))*maxval(abs(c))
                do k=1,m
                    v(:,k) = -(b(:,i)*c(k)+c*b(k,i))
                end do
                call vec_accumulate(a,comp,v,delta)
            end do
            if (maxval(abs(a)) <= 64.0_dp*epsilon(1.0_dp)*bound) a = 0.0_dp
        end if
        a = 0.5_dp*(a+transpose(a))
    end subroutine vec_matrix

    subroutine vec_accumulate(a,comp,v,delta)
        real(dp), intent(inout) :: a(:,:)
        real(dp), intent(inout) :: comp(:,:)
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(out) :: delta(:,:)
        delta = v-comp
        comp = (a+delta-a)-delta
        a = a+delta
    end subroutine vec_accumulate

    subroutine vec_store_single(a,e,n,out)
        real(dp), intent(in) :: a(:,:)
        integer, intent(in) :: e
        integer, intent(in) :: n
        type(vecvmddm_results), intent(inout) :: out
        integer :: i,j,m,shift
        real(dp) :: mag
        m = size(a,1)
        mag = maxval(abs(a))
        shift = 0
        if (mag > 0.0_dp) shift = exponent(mag)
        out%scale_exponent = e+shift
        if (mag == 0.0_dp) out%scale_exponent = 0
        out%nterms = 1
        allocate(out%matrix(m,m),out%scaled_term_matrices(m,m,1),out%term_matrices(m,m,1))
        out%term_nobs = [n]
        out%scaled_matrix = scale(a,-shift)
        out%scaled_term_matrices(:,:,1) = out%scaled_matrix
        do j=1,m
            do i=1,m
                out%matrix(i,j) = restore_units(a(i,j),e,out%units_overflow)
            end do
        end do
        out%term_matrices(:,:,1) = out%matrix
    end subroutine vec_store_single

    function lagged_vecvmddm_fit_1(y,max_lag,joint,center) result(out)
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: max_lag
        logical, intent(in), optional :: joint
        logical, intent(in), optional :: center
        type(vecvmddm_results) :: out
        out = lagged_vecvmddm_fit_2(reshape(y,[size(y),1]),max_lag,joint,center)
    end function lagged_vecvmddm_fit_1

    function lagged_vecvmddm_fit_2(y,max_lag,joint,center) result(out)
        real(dp), intent(in) :: y(:,:)
        integer, intent(in) :: max_lag
        logical, intent(in), optional :: joint
        logical, intent(in), optional :: center
        type(vecvmddm_results) :: out
        real(dp), allocatable :: r(:,:), x(:,:), a(:,:)
        integer, allocatable :: es(:)
        integer :: n,p,k,m,q,nt,ns,i,j,l,b,ey,e,shift,emax
        real(dp) :: work,mag
        n = size(y,1)
        p = size(y,2)
        k = max_lag
        out%nobs = n
        out%nresponse = p
        out%max_lag = k
        if (present(joint)) out%joint = joint
        if (present(center)) out%centered = center
        if (n < 3 .or. p < 1 .or. k < 1 .or. k > n-2) return
        if (p > 16 .or. real(k,dp)*p > 1.0e7_dp) then
            out%status = mdd_budget
            return
        end if
        m = p*p
        nt = k
        q = p
        work = 0.0_dp
        if (out%joint) then
            nt = 1
            q = k*p
            work = vec_work(n-k,q,p)
        else
            do j=1,k
                work = work+vec_work(n-j,p,p)
                if (work > 2.0e8_dp) exit
            end do
        end if
        if (work > 2.0e8_dp .or. real(n,dp)*(real(m,dp)+q+p) > 1.0e7_dp .or. &
            real(nt,dp)*m*m > 1.0e7_dp) then
            out%status = mdd_budget
            return
        end if
        if (.not.all(ieee_is_finite(y))) return
        out%nterms = nt
        out%ndim = q
        call vec_residuals(y,out%centered,r,ey)
        allocate(out%term_nobs(nt),out%scaled_term_matrices(m,m,nt),out%term_matrices(m,m,nt),es(nt))
        allocate(out%matrix(m,m),out%scaled_matrix(m,m))
        emax = -huge(0)
        do j=1,nt
            if (out%joint) then
                ns = n-k
                allocate(x(ns,q))
                do l=1,k
                    x(:,(l-1)*p+1:l*p) = transpose(r(:,k+1-l:n-l))
                end do
                call vec_matrix(x,r(:,k+1:n),a,e,out%used_sort)
                deallocate(x)
            else
                ns = n-j
                call vec_matrix(transpose(r(:,:ns)),r(:,j+1:n),a,e,out%used_sort)
            end if
            e = e+5*ey
            out%term_nobs(j) = ns
            mag = maxval(abs(a))
            es(j) = -huge(0)
            out%scaled_term_matrices(:,:,j) = 0.0_dp
            if (mag > 0.0_dp) then
                shift = exponent(mag)
                es(j) = e+shift
                emax = max(emax,es(j))
                out%scaled_term_matrices(:,:,j) = scale(a,-shift)
            end if
            do b=1,m
                do i=1,m
                    out%term_matrices(i,b,j) = restore_units(a(i,b),e,out%units_overflow)
                end do
            end do
        end do
        if (emax == -huge(0)) emax = 0
        out%scale_exponent = emax
        out%scaled_matrix = 0.0_dp
        do j=1,nt
            if (es(j) /= -huge(0)) out%scaled_term_matrices(:,:,j) = scale(out%scaled_term_matrices(:,:,j),es(j)-emax)
            out%scaled_matrix = out%scaled_matrix+out%scaled_term_matrices(:,:,j)
        end do
        do b=1,m
            do i=1,m
                out%matrix(i,b) = restore_units(out%scaled_matrix(i,b),emax,out%units_overflow)
            end do
        end do
        out%status = mdd_success
    end function lagged_vecvmddm_fit_2

    function cuc_joint_diagonalize(matrices,max_sweeps,tol) result(out)
        ! Orthogonal approximate joint diagonalization. Each plane rotation
        ! exactly minimizes the upper-triangle squared norm in that plane.
        real(dp), intent(in) :: matrices(:,:,:)
        integer, intent(in), optional :: max_sweeps
        real(dp), intent(in), optional :: tol
        type(cuc_diagonalization_results) :: out
        real(dp), allocatable :: a(:,:,:), b(:), d(:), u(:), v(:), col(:)
        integer :: p,m,limit,e,i,j,k,l,sweep
        real(dp) :: tolerance,mag,total,bb,dd,bd,theta,c,s,maxangle,old_obj,obj,h,ai,aj,ab
        p = size(matrices,1)
        m = size(matrices,3)
        if (p < 1 .or. size(matrices,2) /= p .or. m < 1) return
        limit = 100
        tolerance = 1.0e-8_dp
        if (present(max_sweeps)) limit = max_sweeps
        if (present(tol)) tolerance = tol
        if (limit < 1 .or. limit > 1000 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance <= 0.0_dp .or. tolerance >= 1.0_dp) return
        if (real(p,dp)**2*m > 1.0e7_dp .or. real(p,dp)**3*m*limit > 2.0e9_dp) then
            out%status = mdd_budget
            return
        end if
        if (.not.all(ieee_is_finite(matrices))) return
        mag = maxval(abs(matrices))
        e = 0
        if (mag > 0.0_dp) e = exponent(mag)
        a = scale(matrices,-e)
        do k=1,m
            if (maxval(abs(a(:,:,k)-transpose(a(:,:,k)))) > 64.0_dp*epsilon(1.0_dp)*maxval(abs(a(:,:,k)))) return
            a(:,:,k) = 0.5_dp*(a(:,:,k)+transpose(a(:,:,k)))
        end do
        allocate(out%rotation(p,p),b(m),d(m),u(m),v(m),col(p))
        out%rotation = 0.0_dp
        do i=1,p
            out%rotation(i,i) = 1.0_dp
        end do
        total = sum(a*a)
        obj = cuc_offdiag(a)
        out%scaled_initial_objective = obj
        old_obj = obj
        out%scale_exponent = 2*e
        if (obj == 0.0_dp) out%converged = .true.
        if (.not.out%converged) then
            do sweep=1,limit
                maxangle = 0.0_dp
                do i=1,p-1
                    do j=i+1,p
                        b = a(i,j,:)
                        d = 0.5_dp*(a(j,j,:)-a(i,i,:))
                        bb = dot_product(b,b)
                        dd = dot_product(d,d)
                        bd = dot_product(b,d)
                        ! In the rotated frame b'=cos(2theta)b+sin(2theta)d.
                        ! The minimizing angle in [-pi/4,pi/4] is analytic.
                        h = norm2([dd-bb,2.0_dp*bd])
                        if (h <= 64.0_dp*epsilon(1.0_dp)*(bb+dd)) cycle
                        theta = 0.25_dp*atan2(-2.0_dp*bd,dd-bb)
                        if (abs(theta) <= tolerance) cycle
                        maxangle = max(maxangle,abs(theta))
                        c = cos(theta)
                        s = sin(theta)
                        do l=1,p
                            if (l == i .or. l == j) cycle
                            u = a(l,i,:)
                            v = a(l,j,:)
                            a(l,i,:) = c*u+s*v
                            a(i,l,:) = a(l,i,:)
                            a(l,j,:) = -s*u+c*v
                            a(j,l,:) = a(l,j,:)
                        end do
                        do k=1,m
                            ai = a(i,i,k)
                            aj = a(j,j,k)
                            ab = a(i,j,k)
                            a(i,i,k) = c*c*ai+s*s*aj+2.0_dp*c*s*ab
                            a(j,j,k) = s*s*ai+c*c*aj-2.0_dp*c*s*ab
                            a(i,j,k) = (c*c-s*s)*ab+c*s*(aj-ai)
                            a(j,i,k) = a(i,j,k)
                        end do
                        col = out%rotation(:,i)
                        out%rotation(:,i) = c*col+s*out%rotation(:,j)
                        out%rotation(:,j) = -s*col+c*out%rotation(:,j)
                    end do
                end do
                obj = cuc_offdiag(a)
                out%sweeps = sweep
                if (maxangle <= tolerance .or. obj <= tolerance**2*total .or. &
                    abs(old_obj-obj) <= tolerance**2*total) then
                    out%converged = .true.
                    exit
                end if
                old_obj = obj
            end do
        end if
        out%scaled_objective = obj
        out%initial_objective = restore_units(out%scaled_initial_objective,2*e,out%units_overflow)
        out%objective = restore_units(obj,2*e,out%units_overflow)
        if (total > 0.0_dp) out%offdiag_fraction = 2.0_dp*obj/total
        out%scaled_diagonalized = a
        allocate(out%diagonalized(p,p,m))
        do k=1,m
            do j=1,p
                do i=1,p
                    out%diagonalized(i,j,k) = restore_units(a(i,j,k),e,out%units_overflow)
                end do
            end do
        end do
        out%status = mdd_success
    end function cuc_joint_diagonalize

    real(dp) function cuc_offdiag(a) result(obj)
        real(dp), intent(in) :: a(:,:,:)
        integer :: i,j
        obj = 0.0_dp
        do j=2,size(a,2)
            do i=1,j-1
                obj = obj+sum(a(i,j,:)**2)
            end do
        end do
    end function cuc_offdiag

    function cuc_fit(y,max_lag,joint,center,rtol,max_sweeps,tol) result(out)
        ! Whiten observations, construct cumulative vecVMDDM, and minimize
        ! the Lee-Shao objective by orthogonal joint diagonalization of its
        ! symmetric spectral factors. The optimizer is local, not global.
        real(dp), intent(in) :: y(:,:)
        integer, intent(in) :: max_lag
        logical, intent(in), optional :: joint
        logical, intent(in), optional :: center
        real(dp), intent(in), optional :: rtol
        integer, intent(in), optional :: max_sweeps
        real(dp), intent(in), optional :: tol
        type(cuc_results) :: out
        real(dp), allocatable :: r(:,:), cov(:,:), eig(:), ev(:,:), w(:,:), invw(:,:), g(:,:), factors(:,:,:), mat(:,:)
        integer :: n,p,m,ey,i,j,k,rc,nf,ex,limit
        real(dp) :: threshold,mag,relative,gm,trace_g,location_scale,tolerance
        n = size(y,1)
        p = size(y,2)
        out%nobs = n
        out%nseries = p
        if (present(center)) out%centered = center
        if (n < 3 .or. p < 1 .or. max_lag < 1 .or. max_lag > n-2) return
        if (p > 16 .or. real(n,dp)*p > 1.0e7_dp) then
            out%status = mdd_budget
            return
        end if
        relative = 1.0e-10_dp
        if (present(rtol)) relative = rtol
        if (.not.ieee_is_finite(relative) .or. relative < 0.0_dp .or. relative >= 1.0_dp) return
        limit = 100
        tolerance = 1.0e-8_dp
        if (present(max_sweeps)) limit = max_sweeps
        if (present(tol)) tolerance = tol
        if (limit < 1 .or. limit > 1000 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance <= 0.0_dp .or. tolerance >= 1.0_dp) return
        if (.not.all(ieee_is_finite(y))) return
        call vec_residuals(y,out%centered,r,ey)
        out%data_exponent = ey
        allocate(cov(p,p),eig(p),ev(p,p),w(p,p),invw(p,p),out%location(p),out%covariance_eigenvalues(p))
        out%location = 0.0_dp
        if (out%centered) then
            do i=1,p
                location_scale = maxval(abs(y(:,i)))
                if (location_scale == 0.0_dp) cycle
                ex = exponent(location_scale)
                out%location(i) = restore_units(sum(scale(y(:,i),-ex))/real(n,dp),ex,out%units_overflow)
            end do
        end if
        cov = matmul(r,transpose(r))/real(n,dp)
        mag = maxval(abs(cov))
        if (mag == 0.0_dp) then
            out%status = mdd_degenerate
            return
        end if
        call symmetric_eigen_jacobi(cov/mag,eig,ev,rc)
        if (rc /= 0) then
            out%status = mdd_eigen_failure
            return
        end if
        eig = eig(p:1:-1)*mag
        ev = ev(:,p:1:-1)
        threshold = max(relative,64.0_dp*epsilon(1.0_dp)*p)*eig(1)
        out%covariance_rank = count(eig > threshold)
        out%scaled_covariance_eigenvalues = eig
        do i=1,p
            out%covariance_eigenvalues(i) = restore_units(eig(i),2*ey,out%units_overflow)
        end do
        if (out%covariance_rank < p) then
            out%status = mdd_degenerate
            return
        end if
        do j=1,p
            k = maxloc(abs(ev(:,j)),dim=1)
            if (ev(k,j) < 0.0_dp) ev(:,j) = -ev(:,j)
            w(:,j) = ev(:,j)/sqrt(eig(j))
            invw(j,:) = sqrt(eig(j))*ev(:,j)
        end do
        out%whitened = matmul(transpose(r),w)
        out%divergence = lagged_vecvmddm_fit_2(out%whitened,max_lag,joint,.false.)
        out%status = out%divergence%status
        if (out%status /= mdd_success) return
        out%units_overflow = out%units_overflow .or. out%divergence%units_overflow
        g = out%divergence%scaled_matrix
        m = p*p
        gm = maxval(abs(g))
        deallocate(eig,ev)
        allocate(eig(m),ev(m,m),mat(p,p))
        if (gm == 0.0_dp) then
            allocate(factors(p,p,1))
            factors = 0.0_dp
        else
            call symmetric_eigen_jacobi(g/gm,eig,ev,rc)
            if (rc /= 0 .or. minval(eig) < -1.0e-10_dp*max(1.0_dp,maxval(eig))) then
                out%status = mdd_eigen_failure
                return
            end if
            threshold = 64.0_dp*epsilon(1.0_dp)*m*maxval(eig)
            nf = max(1,count(eig > threshold))
            allocate(factors(p,p,nf))
            factors = 0.0_dp
            k = 0
            do i=1,m
                if (eig(i) <= threshold) cycle
                k = k+1
                mat = reshape(ev(:,i),[p,p])
                factors(:,:,k) = sqrt(eig(i)*gm)*0.5_dp*(mat+transpose(mat))
            end do
        end if
        out%diagonalization = cuc_joint_diagonalize(factors,limit,tolerance)
        out%status = out%diagonalization%status
        if (out%status /= mdd_success) return
        out%converged = out%diagonalization%converged
        out%rotation = out%diagonalization%rotation
        out%scaled_whitening = w
        out%scaled_unmixing = matmul(w,out%rotation)
        out%scaled_mixing = matmul(transpose(out%rotation),invw)
        out%scores = matmul(out%whitened,out%rotation)
        allocate(out%whitening(p,p),out%unmixing(p,p),out%mixing(p,p))
        do j=1,p
            do i=1,p
                out%whitening(i,j) = restore_units(w(i,j),-ey,out%units_overflow)
                out%unmixing(i,j) = restore_units(out%scaled_unmixing(i,j),-ey,out%units_overflow)
                out%mixing(i,j) = restore_units(out%scaled_mixing(i,j),ey,out%units_overflow)
            end do
        end do
        ! Report the exact quadratic objective from G, not its truncated
        ! spectral factorization (which is only used for optimization).
        out%scaled_initial_objective = 0.0_dp
        do j=2,p
            do i=1,j-1
                k = (j-1)*p+i
                out%scaled_initial_objective = out%scaled_initial_objective+g(k,k)
            end do
        end do
        out%scaled_objective = cuc_objective(g,out%rotation)
        out%scaled_initial_objective = max(0.0_dp,out%scaled_initial_objective)
        out%scaled_objective = max(0.0_dp,out%scaled_objective)
        ex = out%divergence%scale_exponent
        out%initial_objective = restore_units(out%scaled_initial_objective,ex,out%units_overflow)
        out%objective = restore_units(out%scaled_objective,ex,out%units_overflow)
        trace_g = 0.0_dp
        do i=1,m
            trace_g = trace_g+g(i,i)
        end do
        if (trace_g > 0.0_dp) out%offdiag_fraction = max(0.0_dp,min(1.0_dp,2.0_dp*out%scaled_objective/trace_g))
    end function cuc_fit

    real(dp) function cuc_objective(g,q) result(obj)
        real(dp), intent(in) :: g(:,:)
        real(dp), intent(in) :: q(:,:)
        real(dp) :: v(size(q,1)**2)
        integer :: p,i,j,k
        p = size(q,1)
        obj = 0.0_dp
        do j=2,p
            do i=1,j-1
                do k=1,p
                    v((k-1)*p+1:k*p) = q(:,i)*q(k,j)
                end do
                obj = obj+dot_product(v,matmul(g,v))
            end do
        end do
    end function cuc_objective

    function lagged_vmddm_fit_1(y, max_lag, n_components, joint, center, rank_method, max_rank, ridge, rtol) result(out)
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: n_components
        logical, intent(in), optional :: joint
        logical, intent(in), optional :: center
        character(len=*), intent(in), optional :: rank_method
        integer, intent(in), optional :: max_rank
        real(dp), intent(in), optional :: ridge
        real(dp), intent(in), optional :: rtol
        type(lagged_vmddm_results) :: out
        out = lagged_vmddm_fit_2(reshape(y,[size(y),1]),max_lag,n_components,joint,center, &
                                 rank_method,max_rank,ridge,rtol)
    end function lagged_vmddm_fit_1

    function lagged_vmddm_fit_2(y, max_lag, n_components, joint, center, rank_method, max_rank, ridge, rtol) result(out)
        ! Cumulative pairwise VMDDM (Lee and Shao, 2020), or a joint-lag extension.
        ! Center the full series once if requested. Each term centers its own
        ! outer products and uses its own aligned sample size.
        real(dp), intent(in) :: y(:,:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: n_components
        logical, intent(in), optional :: joint
        logical, intent(in), optional :: center
        character(len=*), intent(in), optional :: rank_method
        integer, intent(in), optional :: max_rank
        real(dp), intent(in), optional :: ridge
        real(dp), intent(in), optional :: rtol
        type(lagged_vmddm_results) :: out
        real(dp), allocatable :: a(:,:), r(:,:), x(:,:), series(:,:), moment(:,:), total(:,:), kept(:,:)
        integer, allocatable :: exponents(:)
        integer :: n, p, k, j, l, i, b, nt, ns, px, ey, eunit, e, emax, nc, es
        real(dp) :: tol, work, magnitude, rn, memory
        logical :: sorted
        character(len=:), allocatable :: meth
        n = size(y,1)
        p = size(y,2)
        k = max_lag
        out%nobs = n
        out%nresponse = p
        out%max_lag = k
        if (present(joint)) out%joint = joint
        if (present(center)) out%centered = center
        if (n < 3 .or. p < 1 .or. k < 1 .or. k > n-2) return
        tol = 64.0_dp*epsilon(1.0_dp)*real(p,dp)
        if (present(rtol)) tol = rtol
        if (.not.ieee_is_finite(tol) .or. tol < 0.0_dp .or. tol >= 1.0_dp) return
        meth = 'numerical'
        if (present(n_components)) meth = 'fixed'
        if (present(rank_method)) meth = trim(adjustl(rank_method))
        select case (meth)
        case ('fixed')
            if (.not.present(n_components)) return
            if (n_components < 0 .or. n_components > p) return
        case ('numerical','ratio','regularized')
            if (present(n_components)) return
        case default
            return
        end select
        if (meth == 'fixed' .or. meth == 'numerical') then
            if (present(max_rank) .or. present(ridge)) return
        end if
        out%rank_method = meth
        rn = real(n,dp)
        if (p > 128 .or. rn*real(p,dp)*3.0_dp > 10000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        ! Validate ratio parameters before doing expensive matrix work.
        if (meth == 'ratio' .or. meth == 'regularized') then
            out%selection = mddm_select_rank(spread(0.0_dp,1,p),max_rank,meth,ridge,tol)
            if (out%selection%status /= mdd_success) return
        end if
        nt = k
        px = p
        if (out%joint) then
            nt = 1
            memory = real(n-k,dp)*(real(p,dp)*real(k,dp)+real(p,dp)**2+real(p,dp))
            if (memory > 10000000.0_dp) then
                out%status = mdd_budget
                return
            end if
            px = p*k
            work = vmdd_matrix_work(n-k,px,p)
        else
            memory = real(n-1,dp)*(real(p,dp)**2+2.0_dp*real(p,dp))
            work = 0.0_dp
            do j = 1,k
                work = work+vmdd_matrix_work(n-j,p,p)
                if (work > 200000000.0_dp) exit
            end do
        end if
        if (work > 200000000.0_dp .or. memory > 10000000.0_dp .or. &
            real(nt,dp)*real(p,dp)**2 > 10000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        if (.not.all(ieee_is_finite(y))) return
        out%ndim = px
        out%nterms = nt
        ! Center in scaled units to retain small variations near large offsets.
        ! For known-zero-mean mode keep the original values for each lag term,
        ! so the individual terms can scale independently.
        es = 0
        if (out%centered) then
            call normalize_columns(y,r,es)
            do i = 1,p
                r(i,:) = r(i,:)-sum(r(i,:))/rn
            end do
            series = transpose(r)
            deallocate(r)
        else
            series = y
        end if
        allocate(out%term_nobs(nt),out%scaled_term_matrices(p,p,nt),exponents(nt),total(p,p))
        allocate(out%term_matrices(p,p,nt))
        emax = -huge(0)
        do j = 1,nt
            if (out%joint) then
                ns = n-k
                allocate(x(ns,px))
                do l = 1,k
                    x(:,(l-1)*p+1:l*p) = series(k+1-l:n-l,:)
                end do
                call vmdd_matrix(x,series(k+1:n,:),.false.,a,r,moment,eunit,ey,sorted)
                deallocate(x)
            else
                ns = n-j
                call vmdd_matrix(series(:ns,:),series(j+1:n,:),.false.,a,r,moment,eunit,ey,sorted)
            end if
            out%term_nobs(j) = ns
            out%used_sort = sorted
            ! VMDDM has degree one in X and degree four in Y. Both were
            ! scaled by 2**es in centered mode; restore degree five.
            eunit = eunit+5*es
            do b = 1,p
                do i = 1,p
                    out%term_matrices(i,b,j) = restore_units(a(i,b),eunit,out%units_overflow)
                end do
            end do
            magnitude = maxval(abs(a))
            if (magnitude > 0.0_dp) then
                e = exponent(magnitude)
                exponents(j) = eunit+e
                emax = max(emax,exponents(j))
                out%scaled_term_matrices(:,:,j) = scale(a,-e)
            else
                exponents(j) = -huge(0)
                out%scaled_term_matrices(:,:,j) = 0.0_dp
            end if
        end do
        if (emax == -huge(0)) emax = 0
        total = 0.0_dp
        do j = 1,nt
            if (exponents(j) /= -huge(0)) then
                out%scaled_term_matrices(:,:,j) = scale(out%scaled_term_matrices(:,:,j),exponents(j)-emax)
            end if
            total = total+out%scaled_term_matrices(:,:,j)
        end do
        ! Scores for all observations, in the same residual convention as
        ! the matrix calculation. A full orthogonal decomposition permits
        ! partitioning after eigenvalue-ratio selection without a second fit.
        if (out%centered) then
            r = transpose(series)
            ey = es
        else
            magnitude = maxval(abs(y))
            ey = 0
            if (magnitude > 0.0_dp) ey = exponent(magnitude)
            r = transpose(scale(y,-ey))
        end if
        call mdd_matrix_eigen(total,r,emax,ey,tol,p,out)
        if (out%status /= mdd_success) return
        select case (meth)
        case ('fixed')
            nc = n_components
        case ('numerical')
            nc = out%rank
        case default
            out%selection = mddm_select_rank(out%scaled_eigenvalues,max_rank,meth,ridge,tol)
            out%status = out%selection%status
            if (out%status /= mdd_success) return
            nc = out%selection%rank
        end select
        out%n_components = nc
        out%remainder_loadings = out%eigenvectors(:,nc+1:p)
        out%loadings = out%eigenvectors(:,:nc)
        out%remainder_scores = out%scores(:,nc+1:p)
        kept = out%scores(:,:nc)
        call move_alloc(kept,out%scores)
    end function lagged_vmddm_fit_2

    function vmddm_fit_11(x, y, n_components, center, rtol) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: n_components
        logical, intent(in), optional :: center
        real(dp), intent(in), optional :: rtol
        type(vmddm_results) :: out
        out = vmddm_fit_22(reshape(x,[size(x),1]), reshape(y,[size(y),1]),n_components,center,rtol)
    end function vmddm_fit_11

    function vmddm_fit_12(x, y, n_components, center, rtol) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        integer, intent(in), optional :: n_components
        logical, intent(in), optional :: center
        real(dp), intent(in), optional :: rtol
        type(vmddm_results) :: out
        out = vmddm_fit_22(reshape(x,[size(x),1]), y,n_components,center,rtol)
    end function vmddm_fit_12

    function vmddm_fit_21(x, y, n_components, center, rtol) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: n_components
        logical, intent(in), optional :: center
        real(dp), intent(in), optional :: rtol
        type(vmddm_results) :: out
        out = vmddm_fit_22(x, reshape(y,[size(y),1]),n_components,center,rtol)
    end function vmddm_fit_21

    function vmddm_fit_22(x, y, n_components, center, rtol) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        integer, intent(in), optional :: n_components
        logical, intent(in), optional :: center
        real(dp), intent(in), optional :: rtol
        type(vmddm_results) :: out
        real(dp), allocatable :: a(:,:), r(:,:), moment(:,:)
        real(dp) :: tol, rn
        integer :: n, p, m, ey, eunit, i, j
        n = size(x,1)
        p = size(x,2)
        m = size(y,2)
        out%nobs = n
        out%ndim = p
        out%nresponse = m
        if (present(center)) out%centered = center
        if (n < 2 .or. p < 1 .or. m < 1 .or. size(y,1) /= n) return
        if (present(n_components)) then
            if (n_components < 0 .or. n_components > m) return
        end if
        tol = 64.0_dp*epsilon(1.0_dp)*real(m,dp)
        if (present(rtol)) tol = rtol
        if (.not. ieee_is_finite(tol) .or. tol < 0.0_dp .or. tol >= 1.0_dp) return
        rn = real(n,dp)
        if (m > 128 .or. rn*(real(p,dp)+real(m,dp)**2+real(m,dp)) > 10000000.0_dp .or. &
            vmdd_matrix_work(n,p,m) > 200000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        call vmdd_matrix(x,y,out%centered,a,r,moment,eunit,ey,out%used_sort)
        out%second_moment_exponent = 2*ey
        out%scaled_second_moment = moment
        allocate(out%second_moment(m,m))
        do j = 1,m
            do i = 1,m
                out%second_moment(i,j) = restore_units(moment(i,j),2*ey,out%units_overflow)
            end do
        end do
        call mdd_matrix_eigen(a,r,eunit,ey,tol,n_components,out)
    end function vmddm_fit_22

    real(dp) function vmdd_matrix_work(n,p,m) result(work)
        integer, intent(in) :: n
        integer, intent(in) :: p
        integer, intent(in) :: m
        real(dp) :: rn, rm
        rn = real(n,dp)
        rm = real(m,dp)
        ! A matrix product for each observation, plus the distance sweep.
        work = rn*(rm**3+rm**2)
        if (p > 1) work = work+rn*(rn-1.0_dp)/2.0_dp*(real(p,dp)+rm**2)
    end function vmdd_matrix_work

    subroutine vmdd_matrix(x,y,center,a,r,moment,eunit,ey,used_sort)
        ! Lee and Shao (2020): -sum_ij |x_i-x_j| B_i B_j^T / n^2,
        ! B_i = r_i r_i^T - average(r_i r_i^T), r_i optionally centered.
        ! A scalar conditioning variable allows a sorted matrix-prefix identity.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        logical, intent(in) :: center
        real(dp), allocatable, intent(out) :: a(:,:)
        real(dp), allocatable, intent(out) :: r(:,:)
        real(dp), allocatable, intent(out) :: moment(:,:)
        integer, intent(out) :: eunit
        integer, intent(out) :: ey
        logical, intent(out) :: used_sort
        real(dp), allocatable :: z(:,:), b(:,:,:), c(:,:), v(:,:), compensation(:,:), delta(:,:)
        real(dp), allocatable :: mean_delta(:,:), d(:)
        integer, allocatable :: ord(:)
        integer :: n, p, m, i, j, k, ex, eb
        real(dp) :: rn, mag, w, bound
        n = size(x,1)
        p = size(x,2)
        m = size(y,2)
        rn = real(n,dp)
        call normalize_columns(x,z,ex)
        if (center) then
            call normalize_columns(y,r,ey)
            do j = 1,m
                r(j,:) = r(j,:)-sum(r(j,:))/rn
            end do
        else
            ! A translation would change the known-zero-mean second moments.
            mag = maxval(abs(y))
            ey = 0
            if (mag > 0.0_dp) ey = exponent(mag)
            r = transpose(scale(y,-ey))
        end if
        allocate(a(m,m),moment(m,m),b(m,m,n),mean_delta(m,m),d(m))
        allocate(c(m,m),v(m,m),compensation(m,m),delta(m,m))
        ! Form differences relative to the first outer product, rather than
        ! subtracting nearly equal second moments. Preserve symmetry exactly.
        do i = 1,n
            d = r(:,i)-r(:,1)
            do j = 1,m
                do k = 1,j
                    b(k,j,i) = d(k)*r(j,i)+r(k,1)*d(j)
                    b(j,k,i) = b(k,j,i)
                end do
            end do
        end do
        mean_delta = sum(b,dim=3)/rn
        ! Direct product for the reported second moment.
        moment = matmul(r,transpose(r))/rn
        do i = 1,n
            b(:,:,i) = b(:,:,i)-mean_delta
        end do
        mag = maxval(abs(b))
        eb = 0
        if (mag > 0.0_dp) eb = exponent(mag)
        eunit = ex+4*ey+2*eb
        a = 0.0_dp
        used_sort = p == 1
        if (mag == 0.0_dp .or. all(z == 0.0_dp)) return
        b = scale(b,-eb)/rn
        compensation = 0.0_dp
        if (used_sort) then
            allocate(ord(n))
            call mdd_order(z(1,:),ord)
            ! Use short prefixes/suffixes to avoid cancellation at the ends.
            c = 0.0_dp
            do i = 1,n/2
                c = c+b(:,:,ord(i))
                w = 2.0_dp*(z(1,ord(i+1))-z(1,ord(i)))
                if (w == 0.0_dp) cycle
                delta = w*matmul(c,transpose(c))-compensation
                v = a+delta
                compensation = (v-a)-delta
                a = v
            end do
            c = 0.0_dp
            do i = n,n/2+2,-1
                c = c+b(:,:,ord(i))
                w = 2.0_dp*(z(1,ord(i))-z(1,ord(i-1)))
                if (w == 0.0_dp) cycle
                delta = w*matmul(c,transpose(c))-compensation
                v = a+delta
                compensation = (v-a)-delta
                a = v
            end do
        else
            ! Factor the double sum: only one matrix multiplication per i.
            ! This costs O(n^2*(p+m^2)+n*m^3), not O(n^2*m^3).
            bound = 0.0_dp
            do i = 1,n-1
                c = 0.0_dp
                do j = i+1,n
                    w = norm2(z(:,i)-z(:,j))
                    c = c+w*b(:,:,j)
                end do
                v = matmul(b(:,:,i),transpose(c))
                bound = bound+2.0_dp*maxval(abs(b(:,:,i)))*sum(abs(c))
                delta = -(v+transpose(v))-compensation
                v = a+delta
                compensation = (v-a)-delta
                a = v
            end do
            ! An exactly zero matrix can acquire roundoff from cancelling
            ! pair contributions. Do not attempt to resolve a sub-roundoff
            ! signal using relative eigenvalue tolerances on that residue.
            if (maxval(abs(a)) <= 64.0_dp*epsilon(1.0_dp)*bound) a = 0.0_dp
        end if
        a = 0.5_dp*(a+transpose(a))
    end subroutine vmdd_matrix

    function partial_mdd_statistics_111(x, y, z) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:)
        type(partial_mdd_results) :: out
        out = partial_mdd_statistics_222( &
            reshape(x, [size(x),1]), reshape(y, [size(y),1]), reshape(z, [size(z),1]))
    end function partial_mdd_statistics_111

    function partial_mdd_statistics_112(x, y, z) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:,:)
        type(partial_mdd_results) :: out
        out = partial_mdd_statistics_222( &
            reshape(x, [size(x),1]), reshape(y, [size(y),1]), z)
    end function partial_mdd_statistics_112

    function partial_mdd_statistics_121(x, y, z) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:)
        type(partial_mdd_results) :: out
        out = partial_mdd_statistics_222( &
            reshape(x, [size(x),1]), y, reshape(z, [size(z),1]))
    end function partial_mdd_statistics_121

    function partial_mdd_statistics_122(x, y, z) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:,:)
        type(partial_mdd_results) :: out
        out = partial_mdd_statistics_222( &
            reshape(x, [size(x),1]), y, z)
    end function partial_mdd_statistics_122

    function partial_mdd_statistics_211(x, y, z) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:)
        type(partial_mdd_results) :: out
        out = partial_mdd_statistics_222( &
            x, reshape(y, [size(y),1]), reshape(z, [size(z),1]))
    end function partial_mdd_statistics_211

    function partial_mdd_statistics_212(x, y, z) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:,:)
        type(partial_mdd_results) :: out
        out = partial_mdd_statistics_222( &
            x, reshape(y, [size(y),1]), z)
    end function partial_mdd_statistics_212

    function partial_mdd_statistics_221(x, y, z) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:)
        type(partial_mdd_results) :: out
        out = partial_mdd_statistics_222( &
            x, y, reshape(z, [size(z),1]))
    end function partial_mdd_statistics_221

    function partial_mdd_statistics_222(x, y, z) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:,:)
        type(partial_mdd_results) :: out
        type(partial_mdd_test_results) :: work
        call partial_mdd_core(x, y, z, work, 0, 12345, .false.)
        out = work%statistics
    end function partial_mdd_statistics_222

    function partial_mdd_test_111(x, y, z, nresamples, seed) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        type(partial_mdd_test_results) :: out
        out = partial_mdd_test_222( &
            reshape(x, [size(x),1]), reshape(y, [size(y),1]), reshape(z, [size(z),1]), nresamples, seed)
    end function partial_mdd_test_111

    function partial_mdd_test_112(x, y, z, nresamples, seed) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        type(partial_mdd_test_results) :: out
        out = partial_mdd_test_222( &
            reshape(x, [size(x),1]), reshape(y, [size(y),1]), z, nresamples, seed)
    end function partial_mdd_test_112

    function partial_mdd_test_121(x, y, z, nresamples, seed) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        type(partial_mdd_test_results) :: out
        out = partial_mdd_test_222( &
            reshape(x, [size(x),1]), y, reshape(z, [size(z),1]), nresamples, seed)
    end function partial_mdd_test_121

    function partial_mdd_test_122(x, y, z, nresamples, seed) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        type(partial_mdd_test_results) :: out
        out = partial_mdd_test_222( &
            reshape(x, [size(x),1]), y, z, nresamples, seed)
    end function partial_mdd_test_122

    function partial_mdd_test_211(x, y, z, nresamples, seed) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        type(partial_mdd_test_results) :: out
        out = partial_mdd_test_222( &
            x, reshape(y, [size(y),1]), reshape(z, [size(z),1]), nresamples, seed)
    end function partial_mdd_test_211

    function partial_mdd_test_212(x, y, z, nresamples, seed) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        type(partial_mdd_test_results) :: out
        out = partial_mdd_test_222( &
            x, reshape(y, [size(y),1]), z, nresamples, seed)
    end function partial_mdd_test_212

    function partial_mdd_test_221(x, y, z, nresamples, seed) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        type(partial_mdd_test_results) :: out
        out = partial_mdd_test_222( &
            x, y, reshape(z, [size(z),1]), nresamples, seed)
    end function partial_mdd_test_221

    function partial_mdd_test_222(x, y, z, nresamples, seed) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        type(partial_mdd_test_results) :: out
        integer :: nb, sd
        nb = 199
        sd = 12345
        if (present(nresamples)) nb = nresamples
        if (present(seed)) sd = seed
        call partial_mdd_core(x, y, z, out, nb, sd, .true.)
    end function partial_mdd_test_222

    ! U-centered partial MDD of Park, Shao and Yao (2015), Definition 4.2.
    ! Project only the response matrix, then correlate with joint X,Z distances.
    subroutine partial_mdd_core(x, y, z, out, nb, seed, inference)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: z(:,:)
        type(partial_mdd_test_results), intent(out) :: out
        integer, intent(in) :: nb
        integer, intent(in) :: seed
        logical, intent(in) :: inference
        real(dp), allocatable :: xx(:,:), yy(:,:), zz(:,:), rb(:), rc(:), rd(:), re(:)
        real(dp), allocatable :: px(:), pz(:), pr(:), pd(:)
        integer, allocatable :: perm(:)
        real(dp) :: rn, du, nm2, factor, gb, gc, gd, ge, b, c, d, dx, dz, bu, cu, dv, r, gap
        real(dp) :: bc, cc, beta, rr, dd, cross, maxb, maxc, maxd, nan, tol, val, tmpnorm, maxker, obs_kernel
        integer :: n, p, q, m, ex, ey, ez, ew, i, j, k, h, t, it, stat
        integer(int64) :: npair, state
        logical :: cache, xconstant, zconstant, adjust
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out%pvalue = nan
        out%mcse = nan
        out%statistic = nan
        n = size(x,1)
        p = size(x,2)
        q = size(y,2)
        m = size(z,2)
        associate(s => out%statistics)
            s%nobs = n
            s%ndim = p
            s%nresponse = q
            s%ncontrols = m
            s%pmdd = nan
            s%pmdc = nan
            s%scaled_pmdd = nan
        end associate
        if (n < 4 .or. size(y,1) /= n .or. size(z,1) /= n) return
        if (p < 1 .or. q < 1 .or. m < 1) return
        if (nb < 0 .or. seed < 1 .or. int(seed,int64) >= modulus) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y)) .or. &
            .not. all(ieee_is_finite(z))) return
        out%nresamples = nb
        out%seed = seed
        cache = inference .and. nb > 0
        rn = real(n,dp)
        npair = int(n,int64)*int(n-1,int64)/2_int64
        if (rn*(real(p,dp)+real(q,dp)+real(m,dp)) > 10000000.0_dp .or. &
            real(npair,dp)*(3.0_dp*(real(p,dp)+real(q,dp)+real(m,dp))+ &
            3.0_dp*real(nb,dp)+5.0_dp) > 200000000.0_dp .or. &
            (cache .and. npair > 4000000_int64) .or. nb > 1000000) then
            out%status = mdd_budget
            out%statistics%status = mdd_budget
            return
        end if
        call normalize_columns(x,xx,ex)
        call normalize_columns(y,yy,ey)
        call normalize_columns(z,zz,ez)
        xconstant = all(xx == 0.0_dp)
        zconstant = all(zz == 0.0_dp)
        ! A common joint-distance scale preserves the relative X and Z units.
        ! Keep the control matrix in its own scale for a stable projection.
        ew = max(ex,ez)
        if (xconstant) ew = ez
        if (zconstant) ew = ex
        if (.not. xconstant) xx = scale(xx,ex-ew)
        allocate(rb(n),rc(n),rd(n),re(n))
        if (cache) then
            allocate(px(int(npair)),pz(int(npair)),pr(int(npair)),pd(int(npair)), &
                perm(n),out%draws(nb),stat=stat)
            if (stat /= 0) then
                out%status = mdd_budget
                out%statistics%status = mdd_budget
                if (allocated(out%draws)) deallocate(out%draws)
                return
            end if
        end if
        du = rn*(rn-3.0_dp)
        nm2 = rn-2.0_dp
        factor = 1.0_dp/((rn-1.0_dp)*nm2)
        rb = 0.0_dp
        rc = 0.0_dp
        rd = 0.0_dp
        re = 0.0_dp
        maxb = 0.0_dp
        maxc = 0.0_dp
        maxd = 0.0_dp
        k = 0
        do j = 1,n-1
            do i = j+1,n
                b = 0.5_dp*sum((yy(:,i)-yy(:,j))**2)
                c = norm2(zz(:,i)-zz(:,j))
                dx = norm2(xx(:,i)-xx(:,j))
                dz = 0.0_dp
                if (.not. zconstant) dz = scale(c,ez-ew)
                d = norm2([dx,dz])
                gap = partial_distance_gap(dx,dz,d)
                re(i) = re(i)+gap
                re(j) = re(j)+gap
                rb(i) = rb(i)+b
                rb(j) = rb(j)+b
                rc(i) = rc(i)+c
                rc(j) = rc(j)+c
                rd(i) = rd(i)+d
                rd(j) = rd(j)+d
                maxb = max(maxb,b)
                maxc = max(maxc,c)
                maxd = max(maxd,d)
                if (cache) then
                    k = k+1
                    px(k) = dx
                    pz(k) = dz
                    pd(k) = d
                end if
            end do
        end do
        gb = sum(rb)*factor
        gc = sum(rc)*factor
        gd = sum(rd)*factor
        ge = sum(re)*factor
        re = re/nm2
        rb = rb/nm2
        rc = rc/nm2
        rd = rd/nm2
        bc = 0.0_dp
        cc = 0.0_dp
        do j = 1,n-1
            do i = j+1,n
                b = 0.5_dp*sum((yy(:,i)-yy(:,j))**2)
                c = norm2(zz(:,i)-zz(:,j))
                bu = b-rb(i)-rb(j)+gb
                cu = c-rc(i)-rc(j)+gc
                bc = bc+bu*cu
                cc = cc+cu*cu
            end do
        end do
        tol = 128.0_dp*epsilon(1.0_dp)
        associate(s => out%statistics)
            s%scaled_control_norm = sqrt(2.0_dp*cc/du)
            s%control_degenerate = s%scaled_control_norm <= tol*maxc
            beta = 0.0_dp
            adjust = .not. s%control_degenerate
            if (adjust) beta = bc/cc
            s%scaled_projection_beta = beta
            s%projection_beta = restore_units(beta,2*ey-ez,s%units_overflow)
            s%scale_exponent = ew+2*ey
        end associate
        ! Evaluate the projected response directly, not by subtracting squared
        ! norms; this avoids severe cancellation for almost collinear matrices.
        rr = 0.0_dp
        dd = 0.0_dp
        cross = 0.0_dp
        maxker = 0.0_dp
        k = 0
        do j = 1,n-1
            do i = j+1,n
                b = 0.5_dp*sum((yy(:,i)-yy(:,j))**2)
                c = norm2(zz(:,i)-zz(:,j))
                if (cache) then
                    k = k+1
                    d = pd(k)
                    dx = px(k)
                    dz = pz(k)
                else
                    dx = norm2(xx(:,i)-xx(:,j))
                    dz = 0.0_dp
                    if (.not. zconstant) dz = scale(c,ez-ew)
                    d = norm2([dx,dz])
                end if
                r = b-rb(i)-rb(j)+gb-beta*(c-rc(i)-rc(j)+gc)
                dv = d-rd(i)-rd(j)+gd
                rr = rr+r*r
                dd = dd+dv*dv
                ! R is orthogonal to the centered control matrix. Subtract
                ! the control distance before centering to evaluate the same
                ! inner product without cancellation when X is small.
                if (adjust) then
                    gap = partial_distance_gap(dx,dz,d)-re(i)-re(j)+ge
                    cross = cross+r*gap
                    maxker = max(maxker,abs(gap))
                else
                    cross = cross+r*dv
                    maxker = max(maxker,abs(dv))
                end if
                if (cache) pr(k) = r
            end do
        end do
        associate(s => out%statistics)
            s%scaled_residual_norm = sqrt(2.0_dp*rr/du)
            s%scaled_joint_norm = sqrt(2.0_dp*dd/du)
            s%residual_degenerate = s%scaled_residual_norm <= tol*max(maxb,abs(beta)*maxc)
            s%joint_degenerate = s%scaled_joint_norm <= tol*maxd
            s%scaled_pmdd = 0.0_dp
            s%pmdc = 0.0_dp
            if (.not. s%residual_degenerate .and. .not. s%joint_degenerate) then
                s%scaled_pmdd = 2.0_dp*cross/du
                s%pmdc = max(-1.0_dp,min(1.0_dp,s%scaled_pmdd/s%scaled_residual_norm/s%scaled_joint_norm))
            end if
            s%pmdd = restore_units(s%scaled_pmdd,s%scale_exponent,s%units_overflow)
            s%status = mdd_success
        end associate
        out%status = mdd_success
        if (.not. inference) return
        if (out%statistics%residual_degenerate .or. out%statistics%joint_degenerate) then
            out%status = mdd_degenerate
            if (allocated(out%draws)) deallocate(out%draws)
            return
        end if
        out%statistic = out%statistics%scaled_pmdd
        if (.not. cache) return
        obs_kernel = maxker
        state = int(seed,int64)
        do it = 1,nb
            do i = 1,n
                perm(i) = i
            end do
            do i = n,2,-1
                h = 1+int(uniform(state)*real(i,dp))
                t = perm(i)
                perm(i) = perm(h)
                perm(h) = t
            end do
            ! Permute X alone, keeping Y and Z paired. Joint distances must
            ! be recomputed and U-centered, not merely permuted as a matrix.
            rd = 0.0_dp
            re = 0.0_dp
            maxd = 0.0_dp
            k = 0
            do j = 1,n-1
                do i = j+1,n
                    k = k+1
                    h = min(perm(i),perm(j))
                    t = max(perm(i),perm(j))
                    dx = px((h-1)*(2*n-h)/2+t-h)
                    d = norm2([dx,pz(k)])
                    if (adjust) then
                        gap = partial_distance_gap(dx,pz(k),d)
                        re(i) = re(i)+gap
                        re(j) = re(j)+gap
                    end if
                    pd(k) = d
                    rd(i) = rd(i)+d
                    rd(j) = rd(j)+d
                    maxd = max(maxd,d)
                end do
            end do
            gd = sum(rd)*factor
            ge = sum(re)*factor
            re = re/nm2
            rd = rd/nm2
            k = 0
            cross = 0.0_dp
            maxker = 0.0_dp
            dd = 0.0_dp
            do j = 1,n-1
                do i = j+1,n
                    k = k+1
                    dv = pd(k)-rd(i)-rd(j)+gd
                    if (adjust) then
                        h = min(perm(i),perm(j))
                        t = max(perm(i),perm(j))
                        dx = px((h-1)*(2*n-h)/2+t-h)
                        gap = partial_distance_gap(dx,pz(k),pd(k))-re(i)-re(j)+ge
                        cross = cross+pr(k)*gap
                        maxker = max(maxker,abs(gap))
                    else
                        cross = cross+pr(k)*dv
                        maxker = max(maxker,abs(dv))
                    end if
                    dd = dd+dv*dv
                end do
            end do
            tmpnorm = sqrt(2.0_dp*dd/du)
            val = 2.0_dp*cross/du
            if (tmpnorm <= tol*maxd) val = 0.0_dp
            out%draws(it) = val
            if (val >= out%statistic-256.0_dp*epsilon(1.0_dp)*max(abs(val),abs(out%statistic), &
                out%statistics%scaled_residual_norm*max(maxker,obs_kernel))) &
                out%n_extreme = out%n_extreme+1
        end do
        out%pvalue = real(out%n_extreme+1,dp)/real(nb+1,dp)
        out%mcse = sqrt(out%pvalue*(1.0_dp-out%pvalue)/real(nb+1,dp))
    end subroutine partial_mdd_core

    pure real(dp) function partial_distance_gap(dx, dz, d) result(gap)
        ! hypot(dx,dz)-dz, rationalized to avoid subtractive cancellation.
        real(dp), intent(in) :: dx
        real(dp), intent(in) :: dz
        real(dp), intent(in) :: d
        gap = 0.0_dp
        if (d > 0.0_dp) gap = dx*(dx/(d+dz))
    end function partial_distance_gap


    function mdd_statistics_1(x, y) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        type(mdd_results) :: res
        res = mdd_statistics_2(reshape(x, [size(x),1]), y)
    end function mdd_statistics_1

    function mdd_statistics_2(x, y) result(res)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        type(mdd_results) :: res
        type(mdd_test_results) :: work
        call mdd_core(x, y, work, 0, 12345, 'wild', 'rademacher', .false.)
        res = work%statistics
    end function mdd_statistics_2

    function mdd_test_1(x, y, nresamples, seed, method, wild) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        type(mdd_test_results) :: res
        res = mdd_test_2(reshape(x, [size(x),1]), y, nresamples, seed, method, wild)
    end function mdd_test_1

    function mdd_test_2(x, y, nresamples, seed, method, wild) result(res)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: nresamples
        integer, intent(in), optional :: seed
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: wild
        type(mdd_test_results) :: res
        integer :: nb, sd
        character(len=:), allocatable :: meth, mult
        nb = 199
        sd = 12345
        meth = 'wild'
        mult = 'rademacher'
        if (present(nresamples)) nb = nresamples
        if (present(seed)) sd = seed
        if (present(method)) meth = trim(adjustl(method))
        if (present(wild)) mult = trim(adjustl(wild))
        call mdd_core(x, y, res, nb, sd, meth, mult, .true.)
    end function mdd_test_2

    subroutine normalize_columns(x, z, e)
        ! Shift and scale by a common power of two, while avoiding overflow
        ! in differences and preserving small variation on large offsets.
        ! Store observations contiguously for distance calculations.
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable, intent(out) :: z(:,:)
        integer, intent(out) :: e
        integer :: j, ex, p
        integer :: exponents(size(x,2))
        real(dp) :: a, b
        p = size(x,2)
        allocate(z(p,size(x,1)))
        e = -huge(0)
        exponents = -huge(0)
        do j = 1, p
            a = maxval(abs(x(:,j)))
            if (a == 0.0_dp .or. all(x(:,j) == x(1,j))) then
                z(j,:) = 0.0_dp
                cycle
            end if
            ex = exponent(a)
            z(j,:) = scale(x(:,j), -ex) - scale(x(1,j), -ex)
            b = maxval(abs(z(j,:)))
            if (b == 0.0_dp) cycle
            exponents(j) = ex + exponent(b)
            z(j,:) = scale(z(j,:), -exponent(b))
            e = max(e, exponents(j))
        end do
        if (e == -huge(0)) then
            e = 0
            return
        end if
        do j = 1, p
            if (exponents(j) /= -huge(0)) z(j,:) = scale(z(j,:), exponents(j)-e)
        end do
    end subroutine normalize_columns

    real(dp) function restore_units(x, e, overflow) result(y)
        real(dp), intent(in) :: x
        integer, intent(in) :: e
        logical, intent(inout) :: overflow
        integer :: ex
        y = 0.0_dp
        if (x == 0.0_dp) return
        ex = exponent(x) + e
        if (ex > maxexponent(x)) then
            y = ieee_value(0.0_dp, ieee_quiet_nan)
            overflow = .true.
        else if (ex >= minexponent(x)-digits(x)) then
            y = scale(fraction(x), ex)
        end if
    end function restore_units

    real(dp) function uniform(state) result(u)
        integer(int64), intent(inout) :: state
        state = mod(16807_int64*state, modulus)
        u = real(state,dp)/real(modulus,dp)
    end function uniform

    subroutine weights(w, method, state)
        real(dp), intent(out) :: w(:)
        character(len=*), intent(in) :: method
        integer(int64), intent(inout) :: state
        real(dp) :: u, v, rad, theta, s5
        integer :: i
        s5 = sqrt(5.0_dp)
        do i = 1, size(w)
            u = uniform(state)
            select case (method)
            case ('rademacher')
                w(i) = merge(-1.0_dp, 1.0_dp, u < 0.5_dp)
            case ('mammen')
                w(i) = merge((1.0_dp-s5)/2.0_dp, (1.0_dp+s5)/2.0_dp, u < (s5+1.0_dp)/(2.0_dp*s5))
            case ('normal')
                v = uniform(state)
                rad = sqrt(-2.0_dp*log(u))
                theta = 2.0_dp*acos(-1.0_dp)*v
                w(i) = rad*cos(theta)
            end select
        end do
    end subroutine weights

    subroutine mdd_core(x, y, out, nb, seed, method, wild, inference)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        type(mdd_test_results), intent(out) :: out
        integer, intent(in) :: nb
        integer, intent(in) :: seed
        character(len=*), intent(in) :: method
        character(len=*), intent(in) :: wild
        logical, intent(in) :: inference
        real(dp), allocatable :: z(:,:), yy(:,:), r(:), ra(:), rb(:), packed(:), w(:)
        integer, allocatable :: perm(:)
        real(dp) :: a, b, ad, bd, au, bu, ga, gb, rn, dd, du, den, cross, ax, by, uc, ux, uy
        real(dp) :: total, val, tol, nan, root, vx, vy
        integer :: n, p, i, j, k, t, h, ex, ey, e, q, stat
        integer(int64) :: state, npair
        logical :: unbiased, cache, wild_test
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out%pvalue = nan
        out%mcse = nan
        out%statistic = nan
        out%statistics%mdd2_unbiased = nan
        out%statistics%mdc2_unbiased = nan
        n = size(x,1)
        p = size(x,2)
        out%statistics%nobs = n
        out%statistics%ndim = p
        if (n < 2 .or. size(y) /= n .or. p < 1) return
        if (inference .and. n < 4) return
        if (nb < 0 .or. seed < 1 .or. int(seed,int64) >= modulus) return
        if (method /= 'wild' .and. method /= 'permutation') return
        if (wild /= 'rademacher' .and. wild /= 'mammen' .and. wild /= 'normal') return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        out%nresamples = nb
        out%seed = seed
        out%method = method
        out%wild = wild
        rn = real(n,dp)
        npair = int(n,int64)*int(n-1,int64)/2_int64
        ! Bound preprocessing, bootstrap work and packed storage separately.
        if (rn*real(p,dp) > 10000000.0_dp .or. &
            real(npair,dp)*(2.0_dp*real(p,dp)+real(nb,dp)+2.0_dp) > 200000000.0_dp .or. &
            (nb > 0 .and. npair > 8000000_int64) .or. nb > 1000000) then
            out%status = mdd_budget
            out%statistics%status = mdd_budget
            return
        end if
        unbiased = n >= 4
        cache = inference .and. nb > 0
        wild_test = method == 'wild'
        call normalize_columns(x,z,ex)
        call normalize_columns(reshape(y,[n,1]),yy,ey)
        r = yy(1,:)
        allocate(ra(n),rb(n))
        ra = 0.0_dp
        rb = 0.0_dp
        do j = 1, n-1
            do i = j+1, n
                a = norm2(z(:,i)-z(:,j))
                b = 0.5_dp*(r(i)-r(j))**2
                ra(i) = ra(i)+a
                ra(j) = ra(j)+a
                rb(i) = rb(i)+b
                rb(j) = rb(j)+b
            end do
        end do
        ga = sum(ra)
        gb = sum(rb)
        if (cache) then
            allocate(packed(int(npair)), w(n), perm(n), out%draws(nb), stat=stat)
            if (stat /= 0) then
                out%status = mdd_budget
                out%statistics%status = mdd_budget
                if (allocated(out%draws)) deallocate(out%draws)
                return
            end if
        end if
        dd = rn*rn
        du = rn*(rn-3.0_dp)
        cross = 0.0_dp
        ax = 0.0_dp
        by = 0.0_dp
        uc = 0.0_dp
        ux = 0.0_dp
        uy = 0.0_dp
        k = 0
        ! Biased inner products include diagonals. U-centering excludes them.
        do j = 1, n
            ad = -2.0_dp*ra(j)/rn+ga/dd
            bd = -2.0_dp*rb(j)/rn+gb/dd
            cross = cross+ad*bd
            ax = ax+ad*ad
            by = by+bd*bd
            do i = j+1, n
                a = norm2(z(:,i)-z(:,j))
                b = 0.5_dp*(r(i)-r(j))**2
                ad = a-(ra(i)+ra(j))/rn+ga/dd
                bd = b-(rb(i)+rb(j))/rn+gb/dd
                cross = cross+2.0_dp*ad*bd
                ax = ax+2.0_dp*ad*ad
                by = by+2.0_dp*bd*bd
                if (unbiased) then
                    au = a-(ra(i)+ra(j))/(rn-2.0_dp)+ga/((rn-1.0_dp)*(rn-2.0_dp))
                    bu = b-(rb(i)+rb(j))/(rn-2.0_dp)+gb/((rn-1.0_dp)*(rn-2.0_dp))
                    uc = uc+2.0_dp*au*bu
                    ux = ux+2.0_dp*au*au
                    uy = uy+2.0_dp*bu*bu
                    if (cache) then
                        k = k+1
                        packed(k) = au
                        if (wild_test) packed(k) = au*bu
                    end if
                end if
            end do
        end do
        cross = max(0.0_dp,cross/dd)
        vx = sqrt(ax/dd)
        vy = sqrt(by/dd)
        e = ex+2*ey
        associate(s => out%statistics)
            s%status = mdd_success
            s%mdd2 = restore_units(cross,e,s%units_overflow)
            ! sqrt of a potentially unrepresentable square, computed in scaled units.
            q = e/2
            root = sqrt(scale(cross,e-2*q))
            s%mdd = restore_units(root,q,s%units_overflow)
            s%distance_variance_x = restore_units(vx,ex,s%units_overflow)
            s%variance_y = restore_units(vy,2*ey,s%units_overflow)
            if (vx > 0.0_dp .and. vy > 0.0_dp) s%mdc2 = min(1.0_dp,cross/vx/vy)
            s%mdc = sqrt(s%mdc2)
            s%unbiased_available = unbiased
            if (unbiased) then
                uc = uc/du
                ux = sqrt(ux/du)
                uy = sqrt(uy/du)
                s%mdd2_unbiased = restore_units(uc,e,s%units_overflow)
                ! Near-zero centered norms can arise even with nonconstant samples.
                s%unbiased_nondegenerate = ux > 64*epsilon(1.0_dp)*vx .and. &
                    uy > 64*epsilon(1.0_dp)*vy
                s%mdc2_unbiased = 0.0_dp
                if (s%unbiased_nondegenerate) s%mdc2_unbiased = max(-1.0_dp,min(1.0_dp,uc/ux/uy))
            end if
        end associate
        out%status = mdd_success
        if (.not. inference) return
        if (.not. out%statistics%unbiased_nondegenerate) then
            out%status = mdd_degenerate
            if (allocated(out%draws)) deallocate(out%draws)
            return
        end if
        out%statistic = rn*out%statistics%mdc2_unbiased
        if (.not. cache) return
        den = ux*uy
        state = int(seed,int64)
        do t = 1, nb
            if (wild_test) then
                call weights(w,wild,state)
            else
                do i = 1,n
                    perm(i) = i
                end do
                do i = n,2,-1
                    h = 1+int(uniform(state)*real(i,dp))
                    q = perm(i)
                    perm(i) = perm(h)
                    perm(h) = q
                end do
            end if
            total = 0.0_dp
            k = 0
            do j = 1,n-1
                do i = j+1,n
                    k = k+1
                    if (wild_test) then
                        total = total+packed(k)*w(i)*w(j)
                    else
                        h = perm(i)
                        q = perm(j)
                        bu = 0.5_dp*(r(h)-r(q))**2-(rb(h)+rb(q))/(rn-2.0_dp)+ &
                            gb/((rn-1.0_dp)*(rn-2.0_dp))
                        total = total+packed(k)*bu
                    end if
                end do
            end do
            val = 2.0_dp*total/du/den*rn
            out%draws(t) = val
            tol = 256.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(val),abs(out%statistic))
            if (val >= out%statistic-tol) out%n_extreme = out%n_extreme+1
        end do
        out%pvalue = real(out%n_extreme+1,dp)/real(nb+1,dp)
        out%mcse = sqrt(out%pvalue*(1.0_dp-out%pvalue)/real(nb+1,dp))
    end subroutine mdd_core
    ! Stable index sort, including ties, with bounded O(n log n) work.
    subroutine mdd_order(x, order)
        real(dp), intent(in) :: x(:)
        integer, intent(out) :: order(:)
        integer :: n, i, j, k, lo, mid, hi, width
        integer, allocatable :: work(:)
        n = size(x)
        allocate(work(n))
        order = [(i, i=1,n)]
        width = 1
        do while (width < n)
            lo = 1
            do while (lo <= n)
                mid = min(n, lo+width-1)
                hi = min(n, lo+2*width-1)
                i = lo
                j = mid+1
                do k = lo, hi
                    if (i > mid) then
                        work(k) = order(j)
                        j = j+1
                    else if (j > hi) then
                        work(k) = order(i)
                        i = i+1
                    else if (x(order(i)) <= x(order(j))) then
                        work(k) = order(i)
                        i = i+1
                    else
                        work(k) = order(j)
                        j = j+1
                    end if
                end do
                lo = hi+1
            end do
            order = work
            if (width > n/2) exit
            width = 2*width
        end do
    end subroutine mdd_order

    function mdd_statistics_fast(x, y) result(s)
        ! Exact sorted-gap algorithm for one-dimensional conditioning.
        ! Use the direct estimator for tiny samples to avoid small-n cancellation.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        type(mdd_results) :: s
        real(dp), allocatable :: xx(:,:), yy(:,:), xs(:), r(:), w(:), sr(:), pr(:), rr(:)
        integer, allocatable :: ord(:)
        real(dp) :: rn, dn, du, gap, f, l, h, al, ar, ac, cp, up, cs, ps, ds, bs, &
            ax, ux, uc, by, uy, qsum, raw, rowsq, grand, wi, row, t, other, nan, vx, vy
        integer :: n, i, j, ix, ex, ey, e, q
        n = size(x)
        s%nobs = n
        s%ndim = 1
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        s%mdd2_unbiased = nan
        s%mdc2_unbiased = nan
        if (n < 2 .or. size(y) /= n) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        if (n <= 32) then
            s = mdd_statistics_1(x,y)
            return
        end if
        if (n > 2000000) then
            s%status = mdd_budget
            return
        end if
        rn = real(n,dp)
        dn = (rn-1.0_dp)*(rn-2.0_dp)
        du = rn*(rn-3.0_dp)
        call normalize_columns(reshape(x,[n,1]),xx,ex)
        call normalize_columns(reshape(y,[n,1]),yy,ey)
        allocate(ord(n),xs(n),r(n),w(n),sr(n+1),pr(n+1),rr(n+1))
        call mdd_order(xx(1,:),ord)
        xs = xx(1,ord)
        r = yy(1,ord)
        r = r-sum(r)/rn
        by = sum(r*r)/rn
        ! U-centering kills additive row/column terms. Shift by the mean
        ! excluding the most extreme response to stabilize near-singletons.
        w = yy(1,ord)
        ix = maxloc(abs(r),dim=1)
        j = 1
        if (ix == 1) j = 2
        w = w-w(j)
        other = (sum(w(:ix-1))+sum(w(ix+1:)))/(rn-1.0_dp)
        w = w-other
        other = sum(w(:ix-1))+sum(w(ix+1:))
        ! Norm of the U-centered response matrix, via C_ij=-w_i*w_j,
        ! C_ii=0. This avoids subtracting nearly equal fourth moments.
        qsum = 0.0_dp
        raw = 0.0_dp
        rowsq = 0.0_dp
        grand = 0.0_dp
        do i = 1,n
            wi = w(i)*w(i)
            raw = raw+2.0_dp*wi*qsum
            qsum = qsum+wi
            if (i == ix) then
                row = -w(i)*other
            else
                row = -w(i)*(w(ix)+(other-w(i)))
            end if
            rowsq = rowsq+row*row
            grand = grand+row
        end do
        uy = sqrt(max(0.0_dp,raw-2.0_dp*rowsq/(rn-2.0_dp)+grand*grand/dn)/du)
        ! Suffix sums of w and pair products, and of centered responses r.
        sr(n+1) = 0.0_dp
        pr(n+1) = 0.0_dp
        rr(n+1) = 0.0_dp
        do i = n,1,-1
            sr(i) = sr(i+1)+w(i)
            pr(i) = pr(i+1)+w(i)*sr(i+1)
            rr(i) = rr(i+1)+r(i)
        end do
        cp = 0.0_dp
        up = 0.0_dp
        cs = 0.0_dp
        ps = 0.0_dp
        ds = 0.0_dp
        bs = 0.0_dp
        ax = 0.0_dp
        ux = 0.0_dp
        uc = 0.0_dp
        do i = 1,n-1
            ps = ps+w(i)*cs
            cs = cs+w(i)
            ds = ds+r(i)
            gap = xs(i+1)-xs(i)
            if (gap == 0.0_dp) cycle
            l = real(i,dp)
            h = rn-l
            f = l/rn
            t = ds/rn
            if (i > n/2) t = rr(i+1)/rn
            bs = bs+2.0_dp*gap*t*t
            ! Nested threshold distance matrices have closed-form centered
            ! inner products; accumulate all earlier gaps in a prefix.
            ax = ax+4.0_dp*gap*(h/rn)**2*(gap*f*f+2.0_dp*cp)
            cp = cp+gap*f*f
            if (i == 1 .or. i == n-1) cycle ! U-centered singleton splits vanish.
            al = -2.0_dp*h*(h-1.0_dp)/dn
            ar = -2.0_dp*l*(l-1.0_dp)/dn
            ac = 2.0_dp*(l-1.0_dp)*(h-1.0_dp)/dn
            uc = uc-2.0_dp*gap*(al*ps+ar*pr(i+1)+ac*cs*sr(i+1))/du
            ux = ux+4.0_dp*gap*h*(h-1.0_dp)*(gap*l*(l-1.0_dp)+2.0_dp*up)/(dn*du)
            up = up+gap*l*(l-1.0_dp)
        end do
        vx = sqrt(max(0.0_dp,ax))
        vy = by
        ux = sqrt(max(0.0_dp,ux))
        s%status = mdd_success
        e = ex+2*ey
        s%mdd2 = restore_units(bs,e,s%units_overflow)
        q = e/2
        s%mdd = restore_units(sqrt(scale(bs,e-2*q)),q,s%units_overflow)
        s%distance_variance_x = restore_units(vx,ex,s%units_overflow)
        s%variance_y = restore_units(vy,2*ey,s%units_overflow)
        if (vx > 0.0_dp .and. vy > 0.0_dp) s%mdc2 = min(1.0_dp,bs/vx/vy)
        s%mdc = sqrt(s%mdc2)
        s%unbiased_available = .true.
        s%mdd2_unbiased = restore_units(uc,e,s%units_overflow)
        s%unbiased_nondegenerate = ux > 64*epsilon(1.0_dp)*vx .and. uy > 64*epsilon(1.0_dp)*vy
        s%mdc2_unbiased = 0.0_dp
        if (s%unbiased_nondegenerate) s%mdc2_unbiased = max(-1.0_dp,min(1.0_dp,uc/ux/uy))
    end function mdd_statistics_fast

    function mddm_fit_1(x, y, n_components, rtol) result(out)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:,:)
        integer, intent(in), optional :: n_components
        real(dp), intent(in), optional :: rtol
        type(mddm_results) :: out
        out = mddm_fit_2(reshape(x,[size(x),1]),y,n_components,rtol)
    end function mddm_fit_1

    function mddm_fit_2(x, y, n_components, rtol) result(out)
        ! Biased sample divergence matrix and its response-side eigenspace.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        integer, intent(in), optional :: n_components
        real(dp), intent(in), optional :: rtol
        type(mddm_results) :: out
        real(dp), allocatable :: a(:,:), r(:,:)
        integer :: n, p, m, ex, ey
        real(dp) :: tol, rn
        n = size(x,1)
        p = size(x,2)
        m = size(y,2)
        out%nobs = n
        out%ndim = p
        out%nresponse = m
        if (n < 2 .or. p < 1 .or. m < 1 .or. size(y,1) /= n) return
        if (present(n_components)) then
            if (n_components < 0 .or. n_components > m) return
        end if
        tol = 64.0_dp*epsilon(1.0_dp)*real(m,dp)
        if (present(rtol)) tol = rtol
        if (.not. ieee_is_finite(tol) .or. tol < 0.0_dp .or. tol >= 1.0_dp) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        rn = real(n,dp)
        if (rn*(real(p,dp)+real(m,dp)) > 10000000.0_dp .or. m > 128 .or. &
            mdd_matrix_work(n,p,m) > 200000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        call mdd_matrix(x,y,a,r,ex,ey,out%used_sort)
        call mdd_matrix_eigen(a,r,ex+2*ey,ey,tol,n_components,out)
    end function mddm_fit_2

    real(dp) function mdd_matrix_work(n,p,m) result(work)
        integer, intent(in) :: n
        integer, intent(in) :: p
        integer, intent(in) :: m
        real(dp) :: rn
        rn = real(n,dp)
        if (p == 1) then
            work = rn*real(m,dp)**2
        else
            work = rn*(rn-1.0_dp)/2.0_dp*(real(p,dp)+real(m,dp)**2)
        end if
    end function mdd_matrix_work

    subroutine mdd_matrix(x,y,a,r,ex,ey,used_sort)
        ! Compute the scaled MDD matrix without decomposing it.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:,:)
        real(dp), allocatable, intent(out) :: a(:,:)
        real(dp), allocatable, intent(out) :: r(:,:)
        integer, intent(out) :: ex
        integer, intent(out) :: ey
        logical, intent(out) :: used_sort
        real(dp), allocatable :: z(:,:), v(:), c(:)
        integer, allocatable :: ord(:)
        integer :: n, p, m, i, j, k
        real(dp) :: rn, weight
        n = size(x,1)
        p = size(x,2)
        m = size(y,2)
        rn = real(n,dp)
        call normalize_columns(x,z,ex)
        call normalize_columns(y,r,ey)
        do k = 1,m
            r(k,:) = r(k,:)-sum(r(k,:))/rn
        end do
        allocate(a(m,m),v(m),c(m))
        a = 0.0_dp
        used_sort = .false.
        if (p == 1) then
            allocate(ord(n))
            call mdd_order(z(1,:),ord)
            c = 0.0_dp
            do i = 1,n/2
                c = c+r(:,ord(i))/rn
                weight = 2.0_dp*(z(1,ord(i+1))-z(1,ord(i)))
                if (weight == 0.0_dp) cycle
                do j = 1,m
                    a(:,j) = a(:,j)+weight*c*c(j)
                end do
            end do
            c = 0.0_dp
            do i = n,n/2+2,-1
                c = c+r(:,ord(i))/rn
                weight = 2.0_dp*(z(1,ord(i))-z(1,ord(i-1)))
                if (weight == 0.0_dp) cycle
                do j = 1,m
                    a(:,j) = a(:,j)+weight*c*c(j)
                end do
            end do
            used_sort = .true.
        else
            do i = 1,n-1
                c = r(:,i)/rn
                do j = i+1,n
                    weight = norm2(z(:,i)-z(:,j))
                    if (weight == 0.0_dp) cycle
                    v = r(:,j)/rn
                    do k = 1,m
                        a(:,k) = a(:,k)-weight*(c*v(k)+v*c(k))
                    end do
                end do
            end do
        end if
        a = 0.5_dp*(a+transpose(a))
    end subroutine mdd_matrix

    subroutine mdd_matrix_eigen(a,r,eunit,ey,tol,n_components,out)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: r(:,:)
        integer, intent(in) :: eunit
        integer, intent(in) :: ey
        real(dp), intent(in) :: tol
        integer, intent(in), optional :: n_components
        class(mddm_results), intent(inout) :: out
        real(dp), allocatable :: tmp(:,:), eig(:)
        integer :: n, m, i, j, k, l, rc, nc
        real(dp) :: magnitude, threshold, weight
        n = size(r,2)
        m = size(r,1)
        allocate(tmp(m,m),eig(m))
        magnitude = maxval(abs(a))
        out%scaled_matrix = a
        out%scale_exponent = eunit
        if (magnitude == 0.0_dp) then
            eig = 0.0_dp
            tmp = 0.0_dp
            do i = 1,m
                tmp(i,i) = 1.0_dp
            end do
        else
            ! The shared Jacobi solver uses an absolute floor for tolerance.
            ! Normalize to unit maximum entry before decomposing.
            call symmetric_eigen_jacobi(a/magnitude,eig,tmp,rc)
            if (rc /= 0) then
                out%status = mdd_eigen_failure
                return
            end if
            eig = eig*magnitude
        end if
        ! Descending eigenvalue order; clamp tiny numerical negatives only.
        eig = eig(m:1:-1)
        if (minval(eig) < -max(1.0e-11_dp,tol)*magnitude) then
            out%status = mdd_eigen_failure
            return
        end if
        eig = max(0.0_dp,eig)
        out%eigenvectors = tmp(:,m:1:-1)
        do j = 1,m
            k = maxloc(abs(out%eigenvectors(:,j)),dim=1)
            if (out%eigenvectors(k,j) < 0.0_dp) out%eigenvectors(:,j) = -out%eigenvectors(:,j)
        end do
        out%scaled_eigenvalues = eig
        threshold = tol*maxval(eig)
        out%rank = count(eig > threshold)
        nc = out%rank
        if (present(n_components)) nc = n_components
        out%n_components = nc
        allocate(out%matrix(m,m),out%eigenvalues(m),out%loadings(m,nc),out%scores(n,nc))
        do i = 1,m
            out%eigenvalues(i) = restore_units(eig(i),out%scale_exponent,out%units_overflow)
            do j = 1,m
                out%matrix(i,j) = restore_units(a(i,j),out%scale_exponent,out%units_overflow)
            end do
        end do
        out%loadings = out%eigenvectors(:,:nc)
        do k = 1,nc
            do l = 1,n
                weight = dot_product(r(:,l),out%loadings(:,k))
                out%scores(l,k) = restore_units(weight,ey,out%units_overflow)
            end do
        end do
        out%status = mdd_success
    end subroutine mdd_matrix_eigen

    function lagged_mddm_fit_1(y,max_lag,n_components,joint,rtol) result(out)
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: n_components
        logical, intent(in), optional :: joint
        real(dp), intent(in), optional :: rtol
        type(lagged_mddm_results) :: out
        out = lagged_mddm_fit_2(reshape(y,[size(y),1]),max_lag,n_components,joint,rtol)
    end function lagged_mddm_fit_1

    function lagged_mddm_fit_2(y,max_lag,n_components,joint,rtol) result(out)
        ! Pairwise cumulative or joint-lag MDDM (Lee and Shao, 2018).
        ! Each term uses its own aligned sample mean and sample size.
        real(dp), intent(in) :: y(:,:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: n_components
        logical, intent(in), optional :: joint
        real(dp), intent(in), optional :: rtol
        type(lagged_mddm_results) :: out
        real(dp), allocatable :: a(:,:), r(:,:), x(:,:), total(:,:)
        integer, allocatable :: exponents(:)
        integer :: n, p, k, j, l, i, b, nt, ns, px, ex, ey, e, emax, nc
        real(dp) :: tol, work, magnitude, rn
        logical :: sorted
        n = size(y,1)
        p = size(y,2)
        k = max_lag
        out%nobs = n
        out%nresponse = p
        out%max_lag = k
        if (present(joint)) out%joint = joint
        if (n < 3 .or. p < 1 .or. k < 1 .or. k > n-2) return
        if (present(n_components)) then
            if (n_components < 0 .or. n_components > p) return
        end if
        tol = 64.0_dp*epsilon(1.0_dp)*real(p,dp)
        if (present(rtol)) tol = rtol
        if (.not.ieee_is_finite(tol) .or. tol < 0.0_dp .or. tol >= 1.0_dp) return
        rn = real(n,dp)
        if (p > 128 .or. rn*2.0_dp*real(p,dp) > 10000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        nt = k
        px = p
        if (out%joint) then
            nt = 1
            if (real(n-k,dp)*real(p,dp)*(real(k,dp)+1.0_dp) > 10000000.0_dp) then
                out%status = mdd_budget
                return
            end if
            px = p*k
            work = mdd_matrix_work(n-k,px,p)
        else
            work = 0.0_dp
            do j = 1,k
                work = work+mdd_matrix_work(n-j,p,p)
                if (work > 200000000.0_dp) exit
            end do
        end if
        if (work > 200000000.0_dp .or. real(nt,dp)*real(p,dp)**2 > 10000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        if (.not.all(ieee_is_finite(y))) return
        out%ndim = px
        out%nterms = nt
        allocate(out%term_nobs(nt),out%scaled_term_matrices(p,p,nt),exponents(nt),total(p,p))
        allocate(out%term_matrices(p,p,nt))
        emax = -huge(0)
        do j = 1,nt
            if (out%joint) then
                ns = n-k
                allocate(x(ns,px))
                do l = 1,k
                    x(:,(l-1)*p+1:l*p) = y(k+1-l:n-l,:)
                end do
                call mdd_matrix(x,y(k+1:n,:),a,r,ex,ey,sorted)
                deallocate(x)
            else
                ns = n-j
                call mdd_matrix(y(:ns,:),y(j+1:n,:),a,r,ex,ey,sorted)
            end if
            out%term_nobs(j) = ns
            out%used_sort = sorted
            do b = 1,p
                do i = 1,p
                    out%term_matrices(i,b,j) = restore_units(a(i,b),ex+2*ey,out%units_overflow)
                end do
            end do
            ! Normalize every nonzero term to its actual magnitude, not just
            ! to the input scales. A zero term must not set the common scale.
            magnitude = maxval(abs(a))
            if (magnitude > 0.0_dp) then
                e = exponent(magnitude)
                exponents(j) = ex+2*ey+e
                emax = max(emax,exponents(j))
                out%scaled_term_matrices(:,:,j) = scale(a,-e)
            else
                exponents(j) = -huge(0)
                out%scaled_term_matrices(:,:,j) = 0.0_dp
            end if
        end do
        if (emax == -huge(0)) emax = 0
        total = 0.0_dp
        do j = 1,nt
            if (exponents(j) /= -huge(0)) then
                out%scaled_term_matrices(:,:,j) = scale(out%scaled_term_matrices(:,:,j),exponents(j)-emax)
            end if
            total = total+out%scaled_term_matrices(:,:,j)
        end do
        ! Full-series centered scores, independent of the lag alignment.
        call normalize_columns(y,r,ey)
        do i = 1,p
            r(i,:) = r(i,:)-sum(r(i,:))/rn
        end do
        call mdd_matrix_eigen(total,r,emax,ey,tol,n_components,out)
        if (out%status /= mdd_success) return
        nc = out%n_components
        out%remainder_loadings = out%eigenvectors(:,nc+1:p)
        allocate(out%remainder_scores(n,p-nc))
        do b = 1,p-nc
            do i = 1,n
                out%remainder_scores(i,b) = restore_units(dot_product(r(:,i),out%remainder_loadings(:,b)), &
                    ey,out%units_overflow)
            end do
        end do
    end function lagged_mddm_fit_2

    function mddm_select_rank(eigenvalues,max_rank,method,ridge,rtol) result(out)
        ! The Lee--Shao adjacent eigenvalue-ratio rule, with an optional
        ! relative ridge. A positive spectrum cannot identify rank zero or
        ! full rank using interior ratios alone.
        real(dp), intent(in) :: eigenvalues(:)
        integer, intent(in), optional :: max_rank
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: ridge
        real(dp), intent(in), optional :: rtol
        type(mddm_rank_selection) :: out
        real(dp) :: tol, delta, best, q, top
        real(dp), allocatable :: lambda(:)
        integer :: p, i, rmax
        p = size(eigenvalues)
        out%dimension = p
        if (p < 1) return
        if (present(method)) then
            select case (trim(adjustl(method)))
            case ('ratio','regularized')
                out%method = trim(adjustl(method))
            case default
                return
            end select
        end if
        delta = 0.0_dp
        if (out%method == 'regularized') delta = 1.0e-3_dp
        if (present(ridge)) then
            delta = ridge
            if (out%method == 'ratio' .and. delta /= 0.0_dp) return
        end if
        if (.not.ieee_is_finite(delta)) return
        if (delta < 0.0_dp .or. delta > 1.0_dp) return
        if (out%method == 'regularized' .and. delta == 0.0_dp) return
        out%ridge = delta
        tol = 64.0_dp*epsilon(1.0_dp)*real(p,dp)
        if (present(rtol)) tol = rtol
        if (.not.ieee_is_finite(tol)) return
        if (tol < 0.0_dp .or. tol >= 1.0_dp) return
        out%rtol = tol
        rmax = max(1,p-1)
        if (present(max_rank)) rmax = max_rank
        if (rmax < 1 .or. rmax > max(1,p-1)) return
        out%max_rank = rmax
        if (.not.all(ieee_is_finite(eigenvalues))) return
        if (any(eigenvalues < 0.0_dp)) return
        if (p > 1) then
            if (any(eigenvalues(2:p) > eigenvalues(:p-1))) return
        end if
        top = eigenvalues(1)
        allocate(out%relative_eigenvalues(p),out%ratios(max(0,p-1)),out%eligible(max(0,p-1)))
        out%relative_eigenvalues = 0.0_dp
        out%ratios = ieee_value(0.0_dp,ieee_quiet_nan)
        out%minimum_ratio = ieee_value(0.0_dp,ieee_quiet_nan)
        out%eligible = .false.
        if (top == 0.0_dp) then
            out%status = mdd_success
            return
        end if
        lambda = eigenvalues/top
        out%relative_eigenvalues = lambda
        out%numerical_rank = count(lambda > tol)
        if (p == 1) then
            out%rank = 1
            out%status = mdd_success
            return
        end if
        best = huge(1.0_dp)
        do i = 1,rmax
            ! Do not compare ratios of numerically null tail eigenvalues.
            if (lambda(i) <= tol) cycle
            out%eligible(i) = .true.
            q = (lambda(i+1)+delta)/(lambda(i)+delta)
            out%ratios(i) = q
            if (q < best) then
                best = q
                out%rank = i
            end if
        end do
        out%minimum_ratio = best
        out%status = mdd_success
    end function mddm_select_rank

    function lagged_mddm_rank_fit_1(y,max_lag,max_rank,method,ridge,rtol,joint,nboot,block_length,seed, &
                                    bootstrap_select) result(out)
        real(dp), intent(in) :: y(:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: max_rank
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: ridge
        real(dp), intent(in), optional :: rtol
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nboot
        integer, intent(in), optional :: block_length
        integer, intent(in), optional :: seed
        logical, intent(in), optional :: bootstrap_select
        type(mddm_rank_results) :: out
        out = lagged_mddm_rank_fit_2(reshape(y,[size(y),1]),max_lag,max_rank,method,ridge,rtol,joint, &
                                    nboot,block_length,seed,bootstrap_select)
    end function lagged_mddm_rank_fit_1

    function lagged_mddm_rank_fit_2(y,max_lag,max_rank,method,ridge,rtol,joint,nboot,block_length,seed, &
                                    bootstrap_select) result(out)
        ! Re-estimate the complete lagged matrix on circular block resamples
        ! of the original vector series. These are rank stability diagnostics,
        ! not a bootstrap test of a composite rank null hypothesis.
        real(dp), intent(in) :: y(:,:)
        integer, intent(in) :: max_lag
        integer, intent(in), optional :: max_rank
        character(len=*), intent(in), optional :: method
        real(dp), intent(in), optional :: ridge
        real(dp), intent(in), optional :: rtol
        logical, intent(in), optional :: joint
        integer, intent(in), optional :: nboot
        integer, intent(in), optional :: block_length
        integer, intent(in), optional :: seed
        logical, intent(in), optional :: bootstrap_select
        type(mddm_rank_results) :: out
        type(lagged_mddm_results) :: bootfit
        type(mddm_rank_selection) :: bootrank
        real(dp), allocatable :: sample(:,:), spectrum(:), selected_scores(:,:)
        real(dp) :: delta, work, rn
        integer :: n, p, k, b, i, j, start, take, bl, nc, nb, sd
        integer(int64) :: state
        logical :: use_mode, is_joint
        n = size(y,1)
        p = size(y,2)
        k = max_lag
        if (n < 3 .or. p < 1 .or. k < 1 .or. k > n-2) return
        if (p > 128 .or. real(n,dp)*2.0_dp*real(p,dp) > 10000000.0_dp) then
            out%status = mdd_budget
            return
        end if
        nb = 0
        sd = 12345
        is_joint = .false.
        use_mode = .false.
        if (present(nboot)) nb = nboot
        if (present(seed)) sd = seed
        if (present(joint)) is_joint = joint
        if (present(bootstrap_select)) use_mode = bootstrap_select
        if (nb < 0 .or. sd < 1 .or. int(sd,int64) >= modulus) return
        if (nb == 0 .and. (use_mode .or. present(block_length))) return
        if (nb > 100000) then
            out%status = mdd_budget
            return
        end if
        out%nboot = nb
        out%seed = sd
        out%bootstrap_select = use_mode
        ! Validate selection controls before an expensive matrix fit.
        ! Use a synthetic zero spectrum; the lagged default ridge depends on n.
        allocate(spectrum(p),source=0.0_dp)
        delta = 0.0_dp
        if (present(method)) then
            if (trim(adjustl(method)) == 'regularized') delta = 1.0_dp/sqrt(real(n-k,dp))
        end if
        if (present(ridge)) delta = ridge
        out%selection = mddm_select_rank(spectrum,max_rank,method,delta,rtol)
        if (out%selection%status /= mdd_success) return
        if (nb > 0) then
            bl = min(n-1,max(2*k+1,ceiling(real(n,dp)**(1.0_dp/3.0_dp))))
            if (present(block_length)) bl = block_length
            if (bl <= k .or. bl >= n) return
            out%block_length = bl
            ! Bound total work, including recomputing full eigensystems.
            rn = real(n,dp)
            work = rn*real(p,dp)**2+real(p,dp)**3
            if (is_joint) then
                if (real(n-k,dp)*real(p,dp)*(real(k,dp)+1.0_dp) > 10000000.0_dp) then
                    out%status = mdd_budget
                    return
                end if
                work = work+mdd_matrix_work(n-k,p*k,p)
            else
                do j = 1,k
                    work = work+mdd_matrix_work(n-j,p,p)
                    if (work > 300000000.0_dp) exit
                end do
            end if
            if (work*(real(nb,dp)+1.0_dp) > 300000000.0_dp) then
                out%status = mdd_budget
                return
            end if
        end if
        ! Keep the full score decomposition, and partition it after selection.
        out%fit = lagged_mddm_fit_2(y,k,n_components=p,joint=is_joint,rtol=rtol)
        out%status = out%fit%status
        if (out%status /= mdd_success) return
        out%selection = mddm_select_rank(out%fit%scaled_eigenvalues,max_rank,method,delta,rtol)
        out%status = out%selection%status
        if (out%status /= mdd_success) return
        out%point_rank = out%selection%rank
        out%selected_rank = out%point_rank
        if (nb > 0) then
            allocate(sample(n,p),out%bootstrap_ranks(nb),out%bootstrap_counts(0:p),out%bootstrap_frequency(0:p))
            out%bootstrap_counts = 0
            state = int(sd,int64)
            do b = 1,nb
                i = 1
                do while (i <= n)
                    start = 1+int(uniform(state)*real(n,dp))
                    take = min(bl,n-i+1)
                    do j = 0,take-1
                        sample(i+j,:) = y(1+modulo(start-1+j,n),:)
                    end do
                    i = i+take
                end do
                bootfit = lagged_mddm_fit_2(sample,k,n_components=0,joint=is_joint,rtol=rtol)
                if (bootfit%status /= mdd_success) then
                    out%status = bootfit%status
                    return
                end if
                bootrank = mddm_select_rank(bootfit%scaled_eigenvalues,max_rank,method,delta,rtol)
                if (bootrank%status /= mdd_success) then
                    out%status = bootrank%status
                    return
                end if
                out%bootstrap_ranks(b) = bootrank%rank
                out%bootstrap_counts(bootrank%rank) = out%bootstrap_counts(bootrank%rank)+1
                out%completed_bootstrap = b
            end do
            out%bootstrap_frequency = real(out%bootstrap_counts,dp)/real(nb,dp)
            out%bootstrap_mode = maxloc(out%bootstrap_counts,dim=1)-1
            if (use_mode) out%selected_rank = out%bootstrap_mode
        end if
        nc = out%selected_rank
        out%fit%n_components = nc
        out%fit%remainder_loadings = out%fit%eigenvectors(:,nc+1:p)
        out%fit%loadings = out%fit%eigenvectors(:,:nc)
        out%fit%remainder_scores = out%fit%scores(:,nc+1:p)
        selected_scores = out%fit%scores(:,:nc)
        call move_alloc(selected_scores,out%fit%scores)
        out%status = mdd_success
    end function lagged_mddm_rank_fit_2

    function mdd_screen(x, y, top, unbiased) result(out)
        ! Marginal, scale-invariant variable screening. No inference or FDR claim.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        integer, intent(in), optional :: top
        logical, intent(in), optional :: unbiased
        type(mdd_screen_results) :: out
        type(mdd_results) :: s
        integer :: n, p, k, j
        logical :: u
        n = size(x,1)
        p = size(x,2)
        out%nobs = n
        out%ndim = p
        if (n < 2 .or. size(y) /= n .or. p < 1) return
        k = p
        if (present(top)) k = top
        if (k < 0 .or. k > p) return
        u = .false.
        if (present(unbiased)) u = unbiased
        if (u .and. n < 4) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        if (real(n,dp)*real(p,dp) > 20000000.0_dp .or. n > 2000000) then
            out%status = mdd_budget
            return
        end if
        out%unbiased = u
        allocate(out%scores(p),out%order(p),out%selected(k))
        do j = 1,p
            s = mdd_statistics_fast(x(:,j),y)
            if (s%status /= mdd_success) then
                out%status = s%status
                return
            end if
            out%scores(j) = s%mdc2
            if (u) out%scores(j) = s%mdc2_unbiased
        end do
        call mdd_order(-out%scores,out%order)
        out%selected = out%order(:k)
        out%status = mdd_success
    end function mdd_screen
end module statsmodels_martingale_difference
