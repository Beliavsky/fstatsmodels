! SPDX-License-Identifier: MIT
! Multiple imputation by chained equations (MICE) for continuous variables.
! Based on the algorithms described for statsmodels.imputation.mice (0.14.6),
! implemented independently in standard Fortran 2008.
module statsmodels_mice
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    integer(int64), parameter :: random_modulus = 2147483647_int64
    real(dp), parameter :: twopi = 6.28318530717958647692528676655900577_dp

    public :: mice_data, mice_ols_results, mice_pooled_results
    public :: mice_initialize, mice_ols, mice_pool, mice_fit

    type :: mice_data
        !! Stateful MICE imputations; rows are observations and columns variables.
        real(dp), allocatable :: values(:,:)       !! completed data (n,p)
        logical, allocatable :: missing(:,:)       !! original missing entries (n,p)
        logical, allocatable :: predictors(:,:)    !! predictor i used for target column j
        integer, allocatable :: update_order(:)    !! increasing missingness, stable ties
        integer :: k_pmm = 20                    !! nearest observed donors to consider
        integer :: sweeps = 0                    !! completed MICE iterations
        integer :: status = 1                    !! zero after success
        character(len=16) :: perturbation = 'gaussian' !! gaussian, bootstrap, fixed
        character(len=160) :: message = 'Not initialized'
        integer(int64), private :: rng_state = 1_int64 !! Park-Miller RNG state
    contains
        procedure :: update_all => mice_update_all
        procedure :: update_column => mice_update_column
        procedure :: set_predictors => mice_set_predictors
        procedure :: completed => mice_completed
    end type mice_data

    type :: mice_ols_results
        real(dp), allocatable :: params(:)      !! OLS analysis coefficients
        real(dp), allocatable :: covariance(:,:)!! estimated within-imputation covariance
        real(dp) :: scale = 0.0_dp              !! SSR / (n-k)
        integer :: df_resid = 0                 !! n-k
        integer :: status = 1
        character(len=160) :: message = 'Not fitted'
    end type mice_ols_results

    type :: mice_pooled_results
        real(dp), allocatable :: params(:)          !! pooled coefficients (k)
        real(dp), allocatable :: within_cov(:,:)    !! U-bar (k,k)
        real(dp), allocatable :: between_cov(:,:)   !! B (k,k)
        real(dp), allocatable :: covariance(:,:)    !! T = U + (1+1/m)B
        real(dp), allocatable :: std_errors(:)      !! sqrt(diag(T))
        real(dp), allocatable :: fraction_missing(:) !! (1+1/m) diag(B)/diag(T)
        real(dp), allocatable :: zvalues(:)        !! normal Wald statistics
        real(dp), allocatable :: pvalues(:)        !! two-sided normal p-values
        real(dp), allocatable :: ci95(:,:)         !! 95% normal intervals (k,2)
        real(dp), allocatable :: imputation_params(:,:) !! k by m, for audit
        real(dp), allocatable :: imputation_cov(:,:,:) !! k by k by m
        integer :: n_imputations = 0
        integer :: status = 1
        character(len=160) :: message = 'Not pooled'
    end type mice_pooled_results

contains
    function mice_initialize(x, seed, k_pmm, perturbation) result(imp)
        !! Initialize missing entries with observed donors nearest to column mean.
        real(dp), intent(in) :: x(:,:)                 !! observed matrix, NaN means missing
        integer, intent(in), optional :: seed          !! positive/reproducible RNG seed
        integer, intent(in), optional :: k_pmm         !! nearest donors, default 20
        character(len=*), intent(in), optional :: perturbation !! gaussian/bootstrap/fixed
        type(mice_data) :: imp
        integer :: n, p, i, j, h, nvalid, nobs, best_row, tmp
        integer, allocatable :: counts(:)
        logical, allocatable :: keep(:)
        real(dp) :: avg, dist, best_dist
        n = size(x,1)
        p = size(x,2)
        imp%message = 'Expected at least 3 rows and 2 columns'
        if (n < 3 .or. p < 2) return
        imp%k_pmm = 20
        if (present(k_pmm)) imp%k_pmm = k_pmm
        if (imp%k_pmm < 1) then
            imp%message = 'k_pmm must be positive'
            return
        end if
        if (present(perturbation)) imp%perturbation = trim(perturbation)
        select case (trim(imp%perturbation))
        case ('gaussian', 'bootstrap', 'fixed')
        case default
            imp%message = 'perturbation must be gaussian, bootstrap, or fixed'
            return
        end select
        if (any((.not. ieee_is_nan(x)) .and. (.not. ieee_is_finite(x)))) then
            imp%message = 'Infinite inputs are not allowed; use NaNs for missing values'
            return
        end if
        allocate(keep(n))
        do i = 1, n
            keep(i) = any(.not. ieee_is_nan(x(i,:)))
        end do
        nvalid = count(keep)
        imp%message = 'Too few rows remain after removing all-missing rows'
        if (nvalid < 3) return
        allocate(imp%values(nvalid,p), imp%missing(nvalid,p), counts(p))
        h = 0
        do i = 1, n
            if (.not. keep(i)) cycle
            h = h + 1
            imp%values(h,:) = x(i,:)
        end do
        imp%missing = ieee_is_nan(imp%values)
        allocate(imp%predictors(p,p))
        imp%predictors = .true.
        do j = 1, p
            imp%predictors(j,j) = .false.
        end do
        imp%message = 'At least one column is entirely missing'
        do j = 1, p
            nobs = count(.not. imp%missing(:,j))
            if (nobs == 0) return
            counts(j) = count(imp%missing(:,j))
            avg = sum(imp%values(:,j), mask=.not. imp%missing(:,j)) / real(nobs, dp)
            best_dist = huge(0.0_dp)
            best_row = 0
            do i = 1, nvalid
                if (imp%missing(i,j)) cycle
                dist = abs(imp%values(i,j) - avg)
                if (dist < best_dist) then
                    best_dist = dist
                    best_row = i
                end if
            end do
            do i = 1, nvalid
                if (imp%missing(i,j)) imp%values(i,j) = imp%values(best_row,j)
            end do
        end do
        allocate(imp%update_order(count(counts > 0)))
        h = 0
        do j = 1, p
            if (counts(j) == 0) cycle
            h = h + 1
            imp%update_order(h) = j
        end do
        do i = 2, size(imp%update_order)
            tmp = imp%update_order(i)
            h = i - 1
            do while (h >= 1)
                if (counts(imp%update_order(h)) <= counts(tmp)) exit
                imp%update_order(h+1) = imp%update_order(h)
                h = h - 1
            end do
            imp%update_order(h+1) = tmp
        end do
        imp%rng_state = 14021991_int64
        if (present(seed)) imp%rng_state = modulo(int(seed,int64),random_modulus-1_int64)+1_int64
        imp%status = 0
        imp%message = 'OK'
    end function mice_initialize

    function mice_completed(imp) result(y)
        class(mice_data), intent(in) :: imp             !! fitted MICE state
        real(dp), allocatable :: y(:,:)                !! current complete matrix
        if (allocated(imp%values) .and. imp%status == 0) then
            y = imp%values
        else
            allocate(y(0,0))
        end if
    end function mice_completed

    subroutine mice_update_all(imp, n_iter)
        class(mice_data), intent(inout) :: imp          !! updates to the imputed dataset
        integer, intent(in), optional :: n_iter        !! MICE sweeps; default one
        integer :: i, j, loops
        if (imp%status /= 0) return
        loops = 1
        if (present(n_iter)) loops = n_iter
        if (loops < 0) then
            imp%status = 1
            imp%message = 'n_iter must be nonnegative'
            return
        end if
        do i = 1, loops
            do j = 1, size(imp%update_order)
                call imp%update_column(imp%update_order(j))
                if (imp%status /= 0) return
            end do
            imp%sweeps = imp%sweeps + 1
        end do
    end subroutine mice_update_all

    subroutine mice_set_predictors(imp,column,predictors)
        !! Select an OLS conditional model for one imputed variable.
        class(mice_data), intent(inout) :: imp       !! mutable imputation model
        integer, intent(in) :: column               !! target column, 1-based
        integer, intent(in) :: predictors(:)        !! chosen other columns; [] = intercept only
        integer :: j, p
        if (imp%status /= 0) return
        p = size(imp%predictors,1)
        if (column < 1 .or. column > p) then
            imp%status = 1
            imp%message = 'Target column for imputation is out of range'
            return
        end if
        do j = 1, size(predictors)
            if (predictors(j) < 1 .or. predictors(j) > p) then
                imp%status = 1
                imp%message = 'An imputation predictor is out of range'
                return
            end if
            if (predictors(j) == column .or. count(predictors == predictors(j)) > 1) then
                imp%status = 1
                imp%message = 'An imputation predictor is duplicated or is the target'
                return
            end if
        end do
        imp%predictors(:,column) = .false.
        do j = 1, size(predictors)
            imp%predictors(predictors(j),column) = .true.
        end do
    end subroutine mice_set_predictors

    subroutine mice_update_column(imp, column)
        !! Regress a column on the others, perturb params, then PMM donor sample.
        class(mice_data), intent(inout) :: imp          !! MICE state modified in place
        integer, intent(in) :: column                  !! 1-based variable index
        integer :: n, q, nobs, nmiss, i, j, a, b, idx, rank, attempt, pick
        integer, allocatable :: obs(:), miss(:), donors(:)
        real(dp), allocatable :: design(:,:), y(:), beta(:), covariance(:,:), r(:,:)
        real(dp), allocatable :: boot_x(:,:), boot_y(:), z(:)
        real(dp), allocatable :: predictions(:), donor_dist(:), missing_design(:), shift(:)
        real(dp) :: scale, pred_miss
        integer :: nchoose
        if (imp%status /= 0) return
        n = size(imp%values,1)
        if (column < 1 .or. column > size(imp%values,2)) then
            imp%status = 1
            imp%message = 'Column index out of range'
            return
        end if
        nmiss = count(imp%missing(:,column))
        if (nmiss == 0) return
        nobs = n - nmiss
        q = 1+count(imp%predictors(:,column)) ! intercept + selected covariates
        if (nobs <= q) then
            imp%status = 2
            imp%message = 'Too few observed values for conditional OLS'
            return
        end if
        allocate(obs(nobs),miss(nmiss), design(nobs,q),y(nobs))
        a = 0
        b = 0
        do i = 1, n
            if (imp%missing(i,column)) then
                b = b + 1
                miss(b) = i
            else
                a = a + 1
                obs(a) = i
            end if
        end do
        do i = 1, nobs
            call design_row(imp%values(obs(i),:),imp%predictors(:,column),design(i,:))
            y(i) = imp%values(obs(i),column)
        end do
        call qr_fit(design,y,beta,covariance,r,scale,rank)
        if (rank /= q) then
            imp%status = 2
            imp%message = 'Conditional regression is rank deficient'
            return
        end if
        select case (trim(imp%perturbation))
        case ('gaussian')
            allocate(z(q))
            do j = 1, q
                z(j) = rng_normal(imp%rng_state)
            end do
            allocate(shift(q))
            call solve_upper_plain(r,z,shift)
            beta = beta + sqrt(scale)*shift
            ! Gaussian parameter draw: beta + sigma inv(R) N(0,I).
        case ('bootstrap')
            allocate(boot_x(nobs,q),boot_y(nobs))
            do attempt = 1, 30
                do i = 1, nobs
                    idx = 1+int(rng_uniform(imp%rng_state)*real(nobs,dp))
                    boot_x(i,:) = design(idx,:)
                    boot_y(i) = y(idx)
                end do
                call qr_fit(boot_x,boot_y,beta,covariance,r,scale,rank)
                if (rank == q) exit
            end do
            if (rank /= q) then
                imp%status = 2
                imp%message = 'Bootstrap conditional regression rank deficient'
                return
            end if
        case ('fixed')
            ! Deterministic PMM uses fitted conditional regression parameters.
        end select
        nchoose = min(imp%k_pmm,nobs)
        allocate(predictions(nobs),donor_dist(nobs),donors(nchoose),missing_design(q))
        predictions = matmul(design,beta)
        do a = 1, nmiss
            i = miss(a)
            call design_row(imp%values(i,:),imp%predictors(:,column),missing_design)
            pred_miss = dot_product(missing_design,beta)
            donor_dist = abs(predictions - pred_miss)
            do b = 1, nchoose
                idx = minloc(donor_dist,dim=1)
                donors(b) = idx
                donor_dist(idx) = huge(0.0_dp)
            end do
            pick = 1 + int(rng_uniform(imp%rng_state)*real(nchoose,dp))
            imp%values(i,column) = y(donors(pick))
        end do
        imp%status = 0
        imp%message = 'OK'
    end subroutine mice_update_column

    function mice_ols(x,response,predictors,add_intercept) result(res)
        !! OLS on a completed dataset, for an analysis model in a MICE run.
        real(dp), intent(in) :: x(:,:)             !! completed observations (n,p)
        integer, intent(in) :: response            !! 1-based response column
        integer, intent(in) :: predictors(:)       !! chosen predictor columns
        logical, intent(in), optional :: add_intercept !! default true
        type(mice_ols_results) :: res
        real(dp), allocatable :: design(:,:),beta(:),cov(:,:),r(:,:)
        real(dp) :: scale
        logical :: has_intercept
        integer :: i,k,j,n,p,rank
        n = size(x,1)
        p = size(x,2)
        has_intercept = .true.
        if (present(add_intercept)) has_intercept = add_intercept
        k = size(predictors)
        res%message = 'Invalid regression dimensions or variables'
        if (n < 3 .or. p < 2 .or. response < 1 .or. response > p .or. k < 1) return
        if (any(predictors < 1) .or. any(predictors > p)) return
        if (any(predictors == response)) return
        do i = 1, k
            if (count(predictors == predictors(i)) > 1) return
        end do
        j = k
        if (has_intercept) j = j+1
        res%message = 'Insufficient observations for OLS residual variance'
        if (n <= j) return
        res%message = 'Nonfinite data in the completed matrix'
        if (.not. all(ieee_is_finite(x))) return
        allocate(design(n,j))
        if (has_intercept) design(:,1) = 1.0_dp
        do i = 1, k
            if (has_intercept) then
                design(:,i+1) = x(:,predictors(i))
            else
                design(:,i) = x(:,predictors(i))
            end if
        end do
        call qr_fit(design,x(:,response),beta,cov,r,scale,rank)
        res%message = 'OLS analysis design is rank deficient'
        if (rank /= j) return
        res%params = beta
        res%covariance = cov
        res%scale = scale
        res%df_resid = n-j
        res%status = 0
        res%message = 'OK'
    end function mice_ols

    function mice_pool(params,covariances) result(res)
        !! Rubin's rules, agreeing with the covariance implementation in
        !! statsmodels.imputation.mice.MICE.combine (m>=2).
        real(dp), intent(in) :: params(:,:)      !! k coefficients by m imputations
        real(dp), intent(in) :: covariances(:,:,:) !! k-by-k covariance, each m
        type(mice_pooled_results) :: res
        real(dp), allocatable :: deviation(:)
        integer :: k,m,i,j
        k = size(params,1)
        m = size(params,2)
        res%message = 'At least two imputations and one parameter are required'
        if (m < 2 .or. k < 1) return
        res%message = 'Pooled covariance arrays have incompatible shapes'
        if (size(covariances,1) /= k .or. size(covariances,2) /= k .or. &
            size(covariances,3) /= m) return
        res%message = 'Nonfinite estimates or covariances'
        if (.not. all(ieee_is_finite(params)) .or. &
            .not. all(ieee_is_finite(covariances))) return
        allocate(res%params(k), res%within_cov(k,k),res%between_cov(k,k), &
            res%covariance(k,k),res%std_errors(k),res%fraction_missing(k), &
            res%zvalues(k),res%pvalues(k),res%ci95(k,2),deviation(k))
        res%params = sum(params,dim=2)/real(m,dp)
        res%within_cov = sum(covariances,dim=3)/real(m,dp)
        res%between_cov = 0.0_dp
        do i = 1, m
            deviation = params(:,i)-res%params
            do j = 1, k
                res%between_cov(:,j) = res%between_cov(:,j)+deviation*deviation(j)
            end do
        end do
        res%between_cov = res%between_cov / real(m-1,dp)
        res%covariance = res%within_cov + &
            (1.0_dp + 1.0_dp/real(m,dp))*res%between_cov
        res%message = 'Pooled covariance has negative or zero diagonal'
        if (any([(res%covariance(j,j) <= 0.0_dp,j=1,k)])) return
        do j = 1, k
            res%std_errors(j) = sqrt(res%covariance(j,j))
            res%fraction_missing(j) = (1.0_dp+1.0_dp/real(m,dp))* &
                res%between_cov(j,j)/res%covariance(j,j)
            res%zvalues(j) = res%params(j)/res%std_errors(j)
            res%pvalues(j) = erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            res%ci95(j,1) = res%params(j)-1.959963984540054_dp*res%std_errors(j)
            res%ci95(j,2) = res%params(j)+1.959963984540054_dp*res%std_errors(j)
        end do
        res%n_imputations = m
        res%imputation_params = params
        res%imputation_cov = covariances
        res%status = 0
        res%message = 'OK'
    end function mice_pool

    function mice_fit(imp,response,predictors,n_burnin,n_imputations,n_skip,add_intercept) result(res)
        !! Burn-in, spaced chained imputations, OLS analysis, Rubin pooling.
        type(mice_data), intent(inout) :: imp      !! initialized MICE state
        integer, intent(in) :: response            !! response variable column
        integer, intent(in) :: predictors(:)       !! predictor column indices
        integer, intent(in), optional :: n_burnin  !! initial sweeps, default 10
        integer, intent(in), optional :: n_imputations !! pooled datasets, default 10
        integer, intent(in), optional :: n_skip    !! extra sweeps between fits, default 3
        logical, intent(in), optional :: add_intercept !! default true
        type(mice_pooled_results) :: res
        type(mice_ols_results) :: fit
        real(dp), allocatable :: params(:,:),cov(:,:,:)
        integer :: burn,m,skip,j,k,p
        res%message = 'MICE data must be successfully initialized'
        if (imp%status /= 0) return
        burn=10
        m=10
        skip=3
        if (present(n_burnin)) burn=n_burnin
        if (present(n_imputations)) m=n_imputations
        if (present(n_skip)) skip=n_skip
        res%message = 'Invalid burn-in, n_imputations, or n_skip'
        if (burn < 0 .or. m < 2 .or. skip < 0) return
        res%message = 'Invalid analysis-model response or predictors'
        p = size(imp%values,2)
        if (response < 1 .or. response > p .or. size(predictors) < 1) return
        if (any(predictors < 1) .or. any(predictors > p)) return
        if (any(predictors == response)) return
        do j=1,size(predictors)
            if (count(predictors == predictors(j)) > 1) return
        end do
        k=size(predictors)
        if (present(add_intercept)) then
            if (add_intercept) k=k+1
        else
            k=k+1
        end if
        allocate(params(k,m),cov(k,k,m))
        call imp%update_all(burn)
        if (imp%status /= 0) then
            res%message = imp%message
            return
        end if
        do j = 1,m
            call imp%update_all(skip+1)
            if (imp%status /= 0) then
                res%message = imp%message
                return
            end if
            fit = mice_ols(imp%values,response,predictors,add_intercept)
            if (fit%status /= 0) then
                res%message = fit%message
                return
            end if
            params(:,j)=fit%params
            cov(:,:,j)=fit%covariance
        end do
        res = mice_pool(params,cov)
    end function mice_fit

    subroutine design_row(values, predictors, design)
        real(dp), intent(in) :: values(:)      !! current complete observation
        logical, intent(in) :: predictors(:)  !! columns included in the conditional model
        real(dp), intent(out) :: design(:)     !! intercept and selected predictors
        integer :: j, k
        design(1) = 1.0_dp
        k = 1
        do j = 1, size(values)
            if (.not. predictors(j)) cycle
            k = k + 1
            design(k) = values(j)
        end do
    end subroutine design_row

    subroutine qr_fit(x,y,beta,covariance,r,scale,rank)
        !! Stable twice-reorthogonalized QR for a full-rank, n>p OLS regression.
        real(dp), intent(in) :: x(:,:)           !! observed n-by-p design matrix
        real(dp), intent(in) :: y(:)             !! dependent vector, n
        real(dp), allocatable, intent(out) :: beta(:) !! estimated parameters, p
        real(dp), allocatable, intent(out) :: covariance(:,:) !! OLS covariance, p-by-p
        real(dp), allocatable, intent(out) :: r(:,:) !! upper triangular R
        real(dp), intent(out) :: scale           !! estimated residual variance
        integer, intent(out) :: rank             !! p on success, less otherwise
        integer :: n, p, i, j, iter
        real(dp) :: normx, proj, rr, ssr
        real(dp), allocatable :: q(:,:), v(:), rhs(:), rinv(:,:)
        n = size(x,1)
        p = size(x,2)
        rank = 0
        scale = 0.0_dp
        allocate(beta(p), covariance(p,p),r(p,p))
        beta = 0.0_dp
        covariance = 0.0_dp
        r = 0.0_dp
        if (n <= p .or. size(y) /= n .or. p < 1) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        allocate(q(n,p), v(n), rhs(p),rinv(p,p))
        normx = max(1.0_dp,maxval(sqrt(sum(x*x,dim=1))))
        do j = 1, p
            v = x(:,j)
            do iter = 1, 2
                do i = 1, j-1
                    proj = dot_product(q(:,i),v)
                    r(i,j) = r(i,j) + proj
                    v = v - proj*q(:,i)
                end do
            end do
            rr = sqrt(sum(v*v))
            if (rr <= 1.0e-11_dp*normx) return
            r(j,j) = rr
            q(:,j) = v / rr
            rank = j
        end do
        rhs = matmul(transpose(q),y)
        call solve_upper_plain(r,rhs,beta)
        ssr = sum((y-matmul(x,beta))**2)
        scale = ssr/real(n-p,dp)
        scale = max(0.0_dp,scale)
        rinv = 0.0_dp
        do j = 1, p
            rhs = 0.0_dp
            rhs(j) = 1.0_dp
            call solve_upper_plain(r,rhs,rinv(:,j))
        end do
        covariance = scale*matmul(rinv,transpose(rinv))
    end subroutine qr_fit

    subroutine solve_upper_plain(r, rhs, answer)
        real(dp), intent(in) :: r(:,:)           !! upper triangular, nonsingular
        real(dp), intent(in) :: rhs(:)           !! right-hand side
        real(dp), intent(out) :: answer(:)       !! solved vector
        integer :: j, p
        p = size(rhs)
        answer = rhs
        do j = p, 1, -1
            if (j < p) answer(j) = answer(j) - dot_product(r(j,j+1:p),answer(j+1:p))
            answer(j) = answer(j) / r(j,j)
        end do
    end subroutine solve_upper_plain

    real(dp) function rng_uniform(state) result(u)
        integer(int64), intent(inout) :: state   !! Park-Miller state, in [1,2^31-2]
        integer(int64) :: k
        k = state/44488_int64
        state = 48271_int64*(state-44488_int64*k) - 3399_int64*k
        if (state <= 0) state = state+random_modulus
        u = real(state,dp)/real(random_modulus,dp)
    end function rng_uniform

    real(dp) function rng_normal(state) result(z)
        integer(int64), intent(inout) :: state  !! RNG state
        real(dp) :: u1, u2
        u1 = rng_uniform(state)
        u2 = rng_uniform(state)
        z = sqrt(-2.0_dp*log(u1))*cos(twopi*u2)
    end function rng_normal

end module statsmodels_mice
