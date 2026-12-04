! SPDX-License-Identifier: MIT
! Distance covariance, correlation, and permutation/asymptotic independence tests.
! Independent Fortran 2008 implementation of the conventions in
! statsmodels.stats.dist_dependence_measures (Székely, Rizzo & Bakirov, 2007).
! Observations occupy rows; vector dimensions occupy columns.
module statsmodels_dist_dependence
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_quiet_nan, ieee_value
    use statsmodels_martingale_difference, only : mdd_statistics, mdd_test, mdd_results, mdd_test_results, &
        mdd_success, mdd_invalid, mdd_degenerate, mdd_budget, &
        mdd_statistics_fast, mddm_fit, mddm_results, mdd_screen, mdd_screen_results, mdd_eigen_failure, &
        lagged_mddm_fit, lagged_mddm_results, &
        mddm_select_rank, mddm_rank_selection, lagged_mddm_rank_fit, mddm_rank_results, &
        partial_mdd_statistics, partial_mdd_test, partial_mdd_results, partial_mdd_test_results, &
        vmddm_fit, vmddm_results, lagged_vmddm_fit, lagged_vmddm_results, &
        vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results, cuc_fit, cuc_results, &
        cuc_joint_diagonalize, cuc_diagonalization_results, mddm_test, mddm_test_results, &
        linmdd_test, linmdd_test_results, lagged_mddm_test, lagged_mddm_test_results, &
        var_mddm_test, mddm_refit_test, mddm_refit_results, mddm_mean_refit, mdd_refit_failure, &
        mddm_select_lag, mddm_lag_selection
    implicit none
    private
    integer, parameter :: dp = real64
    integer(int64), parameter :: rng_modulus = 2147483647_int64
    integer(int64), parameter :: rng_multiplier = 16807_int64

    public :: mdd_statistics, mdd_test, mdd_results, mdd_test_results
    public :: mdd_success, mdd_invalid, mdd_degenerate, mdd_budget
    public :: mdd_statistics_fast, mddm_fit, mddm_results, mdd_screen, mdd_screen_results, mdd_eigen_failure
    public :: lagged_mddm_fit, lagged_mddm_results
    public :: mddm_select_rank, mddm_rank_selection, lagged_mddm_rank_fit, mddm_rank_results
    public :: partial_mdd_statistics, partial_mdd_test, partial_mdd_results, partial_mdd_test_results
    public :: vmddm_fit, vmddm_results, lagged_vmddm_fit, lagged_vmddm_results, &
        vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results, cuc_fit, cuc_results, &
        cuc_joint_diagonalize, cuc_diagonalization_results, mddm_test, mddm_test_results, &
        linmdd_test, linmdd_test_results, lagged_mddm_test, lagged_mddm_test_results, &
        var_mddm_test, mddm_refit_test, mddm_refit_results, mddm_mean_refit, mdd_refit_failure, &
        mddm_select_lag, mddm_lag_selection
    public :: distance_statistics, distance_covariance, distance_correlation
    public :: distance_variance, distance_covariance_test
    public :: distance_dependence_results, distance_independence_test_results

    type :: distance_dependence_results
        !! Statsmodels DistDependStat, plus status and diagnostics.
        real(dp) :: test_statistic = 0.0_dp        !! n times squared distance covariance
        real(dp) :: distance_correlation = 0.0_dp !! sqrt(dCov^2 / sqrt(dVarX^2*dVarY^2))
        real(dp) :: distance_covariance = 0.0_dp  !! sqrt(mean centered-distance product)
        real(dp) :: dvar_x = 0.0_dp               !! empirical distance variance of X
        real(dp) :: dvar_y = 0.0_dp               !! empirical distance variance of Y
        real(dp) :: s = 0.0_dp                    !! mean raw X distance * mean raw Y distance
        integer :: status = 1                    !! 0 good, 1 bad input, 2 degenerate variance
        character(len=160) :: message = 'Not calculated'
    end type distance_dependence_results

    type :: distance_independence_test_results
        !! dCov independence test, with test statistic chosen by method.
        type(distance_dependence_results) :: statistics !! basic population-sample statistics
        real(dp) :: test_statistic = 0.0_dp      !! n*dCov^2 for emp; sqrt(n*dCov^2/S) for asym
        real(dp) :: pvalue = 0.0_dp              !! empirical or asymptotic two-sided p-value
        real(dp) :: empirical_pvalue = 0.0_dp    !! raw permutation fraction (may be 0 or 1)
        integer :: n_permutations = 0           !! number of random permutations evaluated
        integer :: n_extreme = 0                !! permuted statistics >= observed statistic
        integer :: status = 1                   !! 0 good, 1 invalid, 2 constant/degenerate data
        logical :: used_asymptotic_fallback = .false. !! empirical 0/1 p-value fallback
        character(len=4) :: method = 'auto'     !! 'emp' or 'asym' upon success
        character(len=160) :: message = 'Not calculated'
    end type distance_independence_test_results

    interface distance_statistics
        module procedure distance_statistics_11, distance_statistics_12
        module procedure distance_statistics_21, distance_statistics_22
    end interface distance_statistics
    interface distance_covariance
        module procedure distance_covariance_11, distance_covariance_12
        module procedure distance_covariance_21, distance_covariance_22
    end interface distance_covariance
    interface distance_correlation
        module procedure distance_correlation_11, distance_correlation_12
        module procedure distance_correlation_21, distance_correlation_22
    end interface distance_correlation
    interface distance_variance
        module procedure distance_variance_1, distance_variance_2
    end interface distance_variance
    interface distance_covariance_test
        module procedure distance_covariance_test_11, distance_covariance_test_12
        module procedure distance_covariance_test_21, distance_covariance_test_22
    end interface distance_covariance_test

contains

    subroutine distance_statistics_core(x,y,out,x_dist,y_dist,center_x,center_y)
        !! Calculate statsmodels' biased V-statistic using doubly centered
        !! Euclidean distances. Optional precomputed distance matrices are
        !! validated and reused instead of recomputing pairwise distances.
        real(dp), intent(in) :: x(:,:) !! observations by X vector components
        real(dp), intent(in) :: y(:,:) !! observations by Y vector components
        type(distance_dependence_results), intent(out) :: out !! statistics and diagnostics
        real(dp), optional, intent(in) :: x_dist(:,:) !! precomputed n by n Euclidean distances
        real(dp), optional, intent(in) :: y_dist(:,:) !! precomputed n by n Euclidean distances
        real(dp), allocatable, optional, intent(out) :: center_x(:,:) !! centered X distances
        real(dp), allocatable, optional, intent(out) :: center_y(:,:) !! centered Y distances
        real(dp), allocatable :: a(:,:), b(:,:)
        real(dp) :: mean_x, mean_y, ax2, ay2, ab, denom
        integer :: n
        logical :: valid
        character(len=160) :: why

        n = size(x,1)
        if (n < 2 .or. size(y,1) /= n .or. size(x,2) < 1 .or. size(y,2) < 1) then
            out%message = 'X and Y must have >=2 observations, matching rows and >=1 column'
            return
        end if
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) then
            out%message = 'X and Y must contain only finite values'
            return
        end if
        call centered_distances(x,x_dist,a,mean_x,valid,why)
        if (.not. valid) then
            out%message = 'Invalid X distances: '//trim(why)
            return
        end if
        call centered_distances(y,y_dist,b,mean_y,valid,why)
        if (.not. valid) then
            out%message = 'Invalid Y distances: '//trim(why)
            return
        end if
        denom = real(n,dp)**2
        ab = sum(a*b)/denom
        ax2 = sum(a*a)/denom
        ay2 = sum(b*b)/denom
        ! Nonnegativity follows from the Euclidean distance kernels, up to
        ! floating-point roundoff; never take the square root of a negative.
        out%distance_covariance = sqrt(max(0.0_dp,ab))
        out%dvar_x = sqrt(max(0.0_dp,ax2))
        out%dvar_y = sqrt(max(0.0_dp,ay2))
        out%test_statistic = real(n,dp)*max(0.0_dp,ab)
        out%s = mean_x*mean_y
        out%status = 0
        out%message = 'OK'
        if (out%dvar_x <= 0.0_dp .or. out%dvar_y <= 0.0_dp) then
            out%distance_correlation = ieee_value(0.0_dp,ieee_quiet_nan)
            out%status = 2
            out%message = 'Distance correlation undefined when one distance variance is zero'
        else
            out%distance_correlation = min(1.0_dp, &
                out%distance_covariance/sqrt(out%dvar_x*out%dvar_y))
        end if
        if (present(center_x)) center_x = a
        if (present(center_y)) center_y = b
    end subroutine distance_statistics_core

    subroutine centered_distances(x,precomputed,d,grand_mean,valid,message)
        !! Compute or accept a symmetric matrix of Euclidean distances, then
        !! double center. This routine deliberately avoids a BLAS dependency.
        real(dp), intent(in) :: x(:,:) !! n observations in rows
        real(dp), optional, intent(in) :: precomputed(:,:) !! validated pairwise distance matrix
        real(dp), allocatable, intent(out) :: d(:,:) !! centered pairwise distances
        real(dp), intent(out) :: grand_mean !! mean of original pairwise distances
        logical, intent(out) :: valid !! output is meaningful
        character(len=*), intent(out) :: message !! validation diagnostic
        real(dp), allocatable :: row_means(:)
        real(dp) :: tolerance, value
        integer :: i,j,n
        valid = .false.
        message = 'Invalid distance matrix'
        grand_mean = 0.0_dp
        n = size(x,1)
        if (present(precomputed)) then
            if (size(precomputed,1) /= n .or. size(precomputed,2) /= n) then
                message = 'Precomputed distances must have shape (n,n)'
                return
            end if
            if (.not. all(ieee_is_finite(precomputed))) then
                message = 'Distances must be finite'
                return
            end if
            tolerance = 1.0e-10_dp*max(1.0_dp,maxval(abs(precomputed)))
            if (minval(precomputed) < 0.0_dp) then
                message = 'Distances must be nonnegative'
                return
            end if
            if (maxval(abs(precomputed-transpose(precomputed))) > tolerance) then
                message = 'Distances must be symmetric'
                return
            end if
            do i=1,n
                if (abs(precomputed(i,i)) > tolerance) then
                    message = 'Diagonal entries of distances must be zero'
                    return
                end if
            end do
            d = precomputed
        else
            allocate(d(n,n))
            d = 0.0_dp
            do i=1,n-1
                do j=i+1,n
                    value = norm2(x(i,:)-x(j,:))
                    if (.not. ieee_is_finite(value)) then
                        message = 'Pairwise distance overflowed'
                        return
                    end if
                    d(i,j) = value
                    d(j,i) = value
                end do
            end do
        end if
        grand_mean = sum(d)/real(n,dp)**2
        row_means = sum(d,dim=2)/real(n,dp)
        do j=1,n
            do i=1,n
                d(i,j) = d(i,j)-row_means(i)-row_means(j)+grand_mean
            end do
        end do
        valid = .true.
        message = 'OK'
    end subroutine centered_distances

    function distance_statistics_22(x,y,x_dist,y_dist) result(out)
        real(dp), intent(in) :: x(:,:) !! X observations by variables
        real(dp), intent(in) :: y(:,:) !! Y observations by variables
        real(dp), optional, intent(in) :: x_dist(:,:) !! optional precomputed X distances
        real(dp), optional, intent(in) :: y_dist(:,:) !! optional precomputed Y distances
        type(distance_dependence_results) :: out !! six summary statistics and status
        call distance_statistics_core(x,y,out,x_dist,y_dist)
    end function distance_statistics_22

    function distance_covariance_test_22(x,y,b,method,seed) result(out)
        !! Two independent samples of multivariate random vectors, aligned by row.
        !! 'auto' uses the permutation test for n<=500 and asymptotic otherwise.
        !! Permutation p is # {T_perm >= T_obs}/B, as in statsmodels.
        !! The extra seed argument specifies a reproducible Park-Miller stream;
        !! this is not NumPy's random shuffle stream.
        real(dp), intent(in) :: x(:,:) !! X observations by variables
        real(dp), intent(in) :: y(:,:) !! Y observations by variables
        integer, optional, intent(in) :: b !! permutation count, default floor(200+5000/n)
        character(len=*), optional, intent(in) :: method !! 'auto', 'emp', 'asym'
        integer, optional, intent(in) :: seed !! Park-Miller state in [1,2147483646]
        type(distance_independence_test_results) :: out !! test statistic, p-value and status
        real(dp), allocatable :: a(:,:), c(:,:)
        real(dp) :: perm_stat
        integer, allocatable :: index(:)
        integer :: n, draws, rep, i, j, swap, k, nhits, seed_value
        integer(int64) :: rng
        character(len=4) :: chosen

        n = size(x,1)
        call distance_statistics_core(x,y,out%statistics,center_x=a,center_y=c)
        if (out%statistics%status /= 0) then
            out%status = out%statistics%status
            out%message = out%statistics%message
            out%pvalue = ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        chosen = 'auto'
        if (present(method)) chosen = trim(adjustl(method))
        select case(chosen)
        case('auto','AUTO')
            if (n<=500) then
                chosen='emp'
            else
                chosen='asym'
            end if
        case('emp','EMP')
            chosen='emp'
        case('asym','ASYM')
            chosen='asym'
        case default
            out%message = 'method must be auto, emp, or asym'
            out%pvalue = ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end select
        out%method = chosen
        if (out%statistics%s <= 0.0_dp) then
            out%status = 2
            out%message = 'Asymptotic test undefined for constant data (S=0)'
            out%pvalue = ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        if (chosen=='asym') then
            out%test_statistic = sqrt(out%statistics%test_statistic/out%statistics%s)
            out%pvalue = erfc(out%test_statistic/sqrt(2.0_dp))
            out%status = 0
            out%message = 'OK (asymptotic normal approximation)'
            return
        end if
        draws = int(floor(200.0_dp+5000.0_dp/real(n,dp)))
        if (present(b)) draws = b
        if (draws < 1) then
            out%message = 'B (permutation count) must be positive'
            out%pvalue = ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        seed_value = 20261116
        if (present(seed)) seed_value = seed
        if (seed_value < 1 .or. int(seed_value,int64) >= rng_modulus) then
            out%message = 'seed must be in [1,2147483646]'
            out%pvalue = ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        rng = int(seed_value,int64)
        allocate(index(n))
        index = [(i,i=1,n)]
        nhits = 0
        out%test_statistic = out%statistics%test_statistic
        do rep=1,draws
            ! Shuffle in place, matching the sequence-of-permutations design
            ! of statsmodels. Compute using already centered matrices.
            do i=n,2,-1
                rng = mod(rng_multiplier*rng,rng_modulus)
                j = 1 + int(mod(rng,int(i,int64)))
                swap = index(i)
                index(i) = index(j)
                index(j) = swap
            end do
            perm_stat = 0.0_dp
            do k=1,n
                perm_stat = perm_stat + sum(a(k,:)*c(index(k),index))
            end do
            perm_stat = perm_stat/real(n,dp)
            ! Roundoff can make the identity permutation a few ulps less
            ! than the observed statistic when the centered matrices are
            ! accumulated in a different order. Count numerical ties as
            ! ties, as required for a valid permutation upper tail.
            if (perm_stat >= out%test_statistic - &
                16.0_dp*epsilon(perm_stat)*max(1.0_dp,abs(out%test_statistic))) nhits = nhits+1
        end do
        out%n_permutations = draws
        out%n_extreme = nhits
        out%empirical_pvalue = real(nhits,dp)/real(draws,dp)
        out%pvalue = out%empirical_pvalue
        if (nhits == 0 .or. nhits == draws) then
            ! statsmodels substitutes the asymptotic p-value if empirical
            ! resampling has probability 0 or 1. Keep method='emp'.
            perm_stat = sqrt(out%test_statistic/out%statistics%s)
            out%pvalue = erfc(perm_stat/sqrt(2.0_dp))
            out%used_asymptotic_fallback = .true.
            out%message = 'OK (empirical p was 0 or 1; asymptotic p-value used)'
        else
            out%message = 'OK (empirical permutation distribution)'
        end if
        out%status = 0
    end function distance_covariance_test_22

    function distance_statistics_11(x,y,x_dist,y_dist) result(out)
        real(dp), intent(in) :: x(:) !! X observations (one variable)
        real(dp), intent(in) :: y(:) !! Y observations (one variable)
        real(dp), optional, intent(in) :: x_dist(:,:) !! optional pairwise X distances
        real(dp), optional, intent(in) :: y_dist(:,:) !! optional pairwise Y distances
        type(distance_dependence_results) :: out !! distance statistics and status
        out = distance_statistics_22(reshape(x,[size(x),1]),reshape(y,[size(y),1]),x_dist,y_dist)
    end function distance_statistics_11

    function distance_statistics_12(x,y,x_dist,y_dist) result(out)
        real(dp), intent(in) :: x(:) !! X observations (one variable)
        real(dp), intent(in) :: y(:,:) !! Y observations by variables
        real(dp), optional, intent(in) :: x_dist(:,:) !! optional pairwise X distances
        real(dp), optional, intent(in) :: y_dist(:,:) !! optional pairwise Y distances
        type(distance_dependence_results) :: out !! distance statistics and status
        out = distance_statistics_22(reshape(x,[size(x),1]),y,x_dist,y_dist)
    end function distance_statistics_12

    function distance_statistics_21(x,y,x_dist,y_dist) result(out)
        real(dp), intent(in) :: x(:,:) !! X observations by variables
        real(dp), intent(in) :: y(:) !! Y observations (one variable)
        real(dp), optional, intent(in) :: x_dist(:,:) !! optional pairwise X distances
        real(dp), optional, intent(in) :: y_dist(:,:) !! optional pairwise Y distances
        type(distance_dependence_results) :: out !! distance statistics and status
        out = distance_statistics_22(x,reshape(y,[size(y),1]),x_dist,y_dist)
    end function distance_statistics_21

    function distance_covariance_11(x,y) result(value)
        real(dp), intent(in) :: x(:) !! X observations
        real(dp), intent(in) :: y(:) !! Y observations
        real(dp) :: value !! empirical distance covariance
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,y)
        value = stats%distance_covariance
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_covariance_11

    function distance_covariance_12(x,y) result(value)
        real(dp), intent(in) :: x(:) !! X observations
        real(dp), intent(in) :: y(:,:) !! Y observations
        real(dp) :: value !! empirical distance covariance
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,y)
        value = stats%distance_covariance
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_covariance_12

    function distance_covariance_21(x,y) result(value)
        real(dp), intent(in) :: x(:,:) !! X observations
        real(dp), intent(in) :: y(:) !! Y observations
        real(dp) :: value !! empirical distance covariance
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,y)
        value = stats%distance_covariance
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_covariance_21

    function distance_covariance_22(x,y) result(value)
        real(dp), intent(in) :: x(:,:) !! X observations
        real(dp), intent(in) :: y(:,:) !! Y observations
        real(dp) :: value !! empirical distance covariance
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,y)
        value = stats%distance_covariance
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_covariance_22

    function distance_correlation_11(x,y) result(value)
        real(dp), intent(in) :: x(:) !! X observations
        real(dp), intent(in) :: y(:) !! Y observations
        real(dp) :: value !! empirical distance correlation
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,y)
        value = stats%distance_correlation
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_correlation_11

    function distance_correlation_12(x,y) result(value)
        real(dp), intent(in) :: x(:) !! X observations
        real(dp), intent(in) :: y(:,:) !! Y observations
        real(dp) :: value !! empirical distance correlation
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,y)
        value = stats%distance_correlation
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_correlation_12

    function distance_correlation_21(x,y) result(value)
        real(dp), intent(in) :: x(:,:) !! X observations
        real(dp), intent(in) :: y(:) !! Y observations
        real(dp) :: value !! empirical distance correlation
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,y)
        value = stats%distance_correlation
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_correlation_21

    function distance_correlation_22(x,y) result(value)
        real(dp), intent(in) :: x(:,:) !! X observations
        real(dp), intent(in) :: y(:,:) !! Y observations
        real(dp) :: value !! empirical distance correlation
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,y)
        value = stats%distance_correlation
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_correlation_22

    function distance_variance_1(x) result(value)
        real(dp), intent(in) :: x(:) !! observations (one or several variables)
        real(dp) :: value !! empirical distance variance
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,x)
        value = stats%dvar_x
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_variance_1

    function distance_variance_2(x) result(value)
        real(dp), intent(in) :: x(:,:) !! observations (one or several variables)
        real(dp) :: value !! empirical distance variance
        type(distance_dependence_results) :: stats
        stats = distance_statistics(x,x)
        value = stats%dvar_x
        if (stats%status == 1) value = ieee_value(0.0_dp,ieee_quiet_nan)
    end function distance_variance_2

    function distance_covariance_test_11(x,y,b,method,seed) result(out)
        real(dp), intent(in) :: x(:) !! X observations
        real(dp), intent(in) :: y(:) !! Y observations
        integer, optional, intent(in) :: b !! number of random permutations
        character(len=*), optional, intent(in) :: method !! auto, emp, or asym
        integer, optional, intent(in) :: seed !! reproducible Park-Miller state
        type(distance_independence_test_results) :: out !! test result and status
        out = distance_covariance_test_22(reshape(x,[size(x),1]),reshape(y,[size(y),1]),b,method,seed)
    end function distance_covariance_test_11

    function distance_covariance_test_12(x,y,b,method,seed) result(out)
        real(dp), intent(in) :: x(:) !! X observations
        real(dp), intent(in) :: y(:,:) !! Y observations
        integer, optional, intent(in) :: b !! number of random permutations
        character(len=*), optional, intent(in) :: method !! auto, emp, or asym
        integer, optional, intent(in) :: seed !! reproducible Park-Miller state
        type(distance_independence_test_results) :: out !! test result and status
        out = distance_covariance_test_22(reshape(x,[size(x),1]),y,b,method,seed)
    end function distance_covariance_test_12

    function distance_covariance_test_21(x,y,b,method,seed) result(out)
        real(dp), intent(in) :: x(:,:) !! X observations
        real(dp), intent(in) :: y(:) !! Y observations
        integer, optional, intent(in) :: b !! number of random permutations
        character(len=*), optional, intent(in) :: method !! auto, emp, or asym
        integer, optional, intent(in) :: seed !! reproducible Park-Miller state
        type(distance_independence_test_results) :: out !! test result and status
        out = distance_covariance_test_22(x,reshape(y,[size(y),1]),b,method,seed)
    end function distance_covariance_test_21

end module statsmodels_dist_dependence
