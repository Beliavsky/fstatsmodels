! SPDX-License-Identifier: MIT
! General linear-model Type I/II/III ANOVA, based on statsmodels.stats.anova.anova_lm.
module statsmodels_anova_lm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : ols, regression_results, hypothesis_results
    use statsmodels_power, only : f_distribution_sf
    use scifort_linalg, only : linalg_status_success
    use scifort_linalg_svd, only : pinv
    implicit none
    private
    integer, parameter :: dp = real64
    public :: anova_lm, anova_lm_results, anova_lm_compare, anova_lm_compare_results

    ! Like Python statsmodels.stats.anova.anova_lm: the name accepts either
    ! a response/design for a single model, or an array of fitted OLS models.
    interface anova_lm
        module procedure anova_lm_single
        module procedure anova_lm_compare
    end interface anova_lm

    type :: anova_lm_results
        !! ANOVA for a single, explicitly encoded full-rank linear model.
        !! One row per term (and, for Type III, a possible intercept row).
        integer :: status = 1                         !! 0 success; 1 invalid input or fit; 2 no residual df/variance
        character(len=180) :: message = 'Not fitted'    !! diagnostic text
        integer :: typ = 1                            !! 1 sequential; 2 marginal; 3 conditional
        integer :: nobs = 0                           !! number of observations
        integer :: rank = 0                           !! numerical design rank
        integer :: nterms = 0                         !! number of non-intercept terms
        integer :: df_resid = 0                       !! full-model residual degrees of freedom
        real(dp) :: ss_resid = 0.0_dp                  !! full-model residual sum of squares
        real(dp) :: mse_resid = 0.0_dp                 !! full-model mean square error
        integer, allocatable :: term_id(:)             !! 1..nterms; 0 for Type III intercept row
        character(len=80), allocatable :: term_name(:) !! supplied or synthesized term names
        real(dp), allocatable :: df(:)                 !! numerator degrees of freedom per term
        real(dp), allocatable :: sum_sq(:)             !! (possibly robust) term sum of squares
        real(dp), allocatable :: mean_sq(:)            !! term mean squares
        real(dp), allocatable :: f_value(:)            !! F test statistic
        real(dp), allocatable :: p_value(:)            !! upper-tail F probability
    end type anova_lm_results

    type :: anova_lm_compare_results
        !! Nested-model Type I ANOVA, one row per fitted OLS model.
        !! The first row is the baseline model and has no F test.
        integer :: status = 1                        !! 0 successful, 1 invalid model/input, 2 non-nested model
        character(len=180) :: message = 'Not compared' !! diagnostic or OK
        integer :: nmodels = 0                       !! number of fitted models
        integer :: nobs = 0                          !! common number of observations
        real(dp) :: scale = 0.0_dp                    !! fixed test denominator, default last model MSE
        integer, allocatable :: df_resid(:)            !! residual degrees of freedom per model
        real(dp), allocatable :: ssr(:)                !! residual sum of squares per model
        real(dp), allocatable :: df_diff(:)            !! increase in model rank, zero in first row
        real(dp), allocatable :: ss_diff(:)            !! SSR reduction, NaN in first row
        real(dp), allocatable :: f_value(:)            !! F statistic, NaN in first row
        real(dp), allocatable :: p_value(:)            !! upper-tail F probability, NaN in first row
    end type anova_lm_compare_results

contains

    function anova_lm_single(y, x, column_term, typ, term_factor_mask, term_names, cov_type) result(out)
        !! Type I, II or III ANOVA for one fitted linear model, like anova_lm(OLS(...)).
        !! X must ALREADY contain the desired factor/interaction contrast columns.
        !! In contrast to Python, formula parsing/contrast construction is not implicit.
        !! No intercept is added: include a nonzero constant column in X and tag it 0.
        !! The non-intercept terms are numbered in desired reporting order 1..nterms.
        !! For Type II, term_factor_mask holds unique bitwise ORs of base-factor
        !! identifiers; masks of higher interactions are supersets of term masks.
        !! A factor can be continuous or categorical; each has one distinct bit.
        !! Full column rank is required so term tests are unambiguously estimable.
        real(dp), intent(in) :: y(:)                  !! response values, shape (nobs)
        real(dp), intent(in) :: x(:,:)                !! complete design matrix, (nobs,ncols)
        integer, intent(in) :: column_term(:)         !! term 0 (intercept) or 1..nterms for each column
        integer, intent(in), optional :: typ          !! ANOVA type 1 (default), 2, or 3
        integer, intent(in), optional :: term_factor_mask(:) !! factor bitmasks for each term, required for Type II
        character(len=*), intent(in), optional :: term_names(:) !! optional term names, shape (nterms)
        character(len=*), intent(in), optional :: cov_type !! nonrobust or HC0,HC1,HC2,HC3 (II/III)
        type(anova_lm_results) :: out
        type(regression_results) :: fit, reduced_fit
        type(hypothesis_results) :: test
        integer, allocatable :: higher(:), cols(:), idx(:)
        logical, allocatable :: select_higher(:)
        real(dp), allocatable :: restrictions(:,:), cov_high(:,:), cov_th(:,:), inv_high(:,:)
        integer :: n, k, nterms, nr, typ_local, t, j, h, m, c, row, info
        real(dp) :: nan, ss_prev, ss_next, ss
        character(len=12) :: covariance
        character(len=80) :: name
        n = size(y)
        k = size(x,2)
        out%nobs = n
        out%message = 'Expected nobs>ncols>=1 and correct column_term length'
        if (n <= k .or. k < 1 .or. size(x,1) /= n .or. size(column_term) /= k) return
        out%message = 'All response and design entries must be finite'
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) return
        out%message = 'column_term identifiers must be nonnegative'
        if (any(column_term < 0)) return
        out%message = 'Only one intercept column is supported'
        if (count(column_term==0)>1) return
        if (any(column_term==0)) then
            j = find_first(column_term,0)
            out%message = 'The column with term ID 0 must be a nonzero constant'
            if (x(1,j) == 0.0_dp) return
            if (any(x(:,j) /= x(1,j))) return
        end if
        nterms = maxval(column_term)
        out%nterms = nterms
        out%message = 'At least one non-intercept term required'
        if (nterms < 1) return
        out%message = 'Non-intercept term identifiers must be consecutive from 1'
        do t=1,nterms
            if (count(column_term==t)<1) return
        end do
        typ_local = 1
        if (present(typ)) typ_local = typ
        out%typ = typ_local
        out%message = 'ANOVA typ must be 1, 2 or 3'
        if (typ_local<1 .or. typ_local>3) return
        if (present(term_names)) then
            out%message = 'term_names must contain one name per non-intercept term'
            if (size(term_names)/=nterms) return
        end if
        if (typ_local==2) then
            out%message = 'Type II requires term_factor_mask for each term'
            if (.not. present(term_factor_mask)) return
            out%message = 'Type II factor masks must be positive and unique'
            if (size(term_factor_mask)/=nterms) return
            if (any(term_factor_mask<=0)) return
            do t=1,nterms
                if (count(term_factor_mask==term_factor_mask(t))>1) return
            end do
        end if
        covariance = 'nonrobust'
        if (present(cov_type)) covariance = trim(cov_type)
        out%message = 'cov_type must be nonrobust or HC0, HC1, HC2, HC3'
        select case(trim(covariance))
        case('nonrobust','HC0','HC1','HC2','HC3')
        case default
            return
        end select
        if (typ_local==1) then
            ! Python's sequential ANOVA uses residual sums of squares and ignores
            ! the robust option. Avoid useless robust covariance computation.
            fit=ols(y,x)
        else
            fit=ols(y,x,cov_type=covariance)
        end if
        out%message = 'OLS fit failed: '//trim(fit%message)
        if (fit%status/=0) return
        out%rank = fit%rank
        out%df_resid = fit%df_resid
        out%ss_resid = fit%ssr
        out%mse_resid = fit%scale
        out%message = 'ANOVA requires a full-column-rank design'
        if (fit%rank/=k) return
        out%message = 'ANOVA requires positive residual degrees of freedom and MSE'
        if (fit%df_resid<1 .or. fit%scale<=0.0_dp) then
            out%status=2
            return
        end if
        nr=nterms
        if (typ_local==3 .and. any(column_term==0)) nr=nr+1
        allocate(out%term_id(nr),out%term_name(nr),out%df(nr),out%sum_sq(nr), &
            out%mean_sq(nr),out%f_value(nr),out%p_value(nr))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out%df=nan
        out%sum_sq=nan
        out%mean_sq=nan
        out%f_value=nan
        out%p_value=nan
        do row=1,nr
            t=row
            if (typ_local==3 .and. any(column_term==0)) t=row-1
            out%term_id(row)=t
            if (t==0) then
                out%term_name(row)='Intercept'
            else if (present(term_names)) then
                out%term_name(row)=term_names(t)
            else
                write(name,'(a,i0)') 'Term ',t
                out%term_name(row)=name
            end if
        end do

        if (typ_local==1) then
            ss_prev=dot_product(y,y)
            if (any(column_term==0)) then
                idx=pack([(j,j=1,k)],column_term==0)
                reduced_fit=ols(y,x(:,idx))
                if (reduced_fit%status/=0) then
                    out%message = 'Intercept-only regression failed'
                    return
                end if
                ss_prev=reduced_fit%ssr
            end if
            do row=1,nr
                t=out%term_id(row)
                idx=pack([(j,j=1,k)],column_term==0 .or. &
                    (column_term>=1 .and. column_term<=t))
                reduced_fit=ols(y,x(:,idx))
                if (reduced_fit%status/=0) then
                    out%message = 'Sequential reduced regression failed'
                    return
                end if
                ss_next=reduced_fit%ssr
                ss=max(0.0_dp,ss_prev-ss_next)
                out%df(row)=real(count(column_term==t),dp)
                out%sum_sq(row)=ss
                out%mean_sq(row)=ss/out%df(row)
                out%f_value(row)=out%mean_sq(row)/fit%scale
                out%p_value(row)=f_distribution_sf(out%f_value(row),out%df(row),real(fit%df_resid,dp))
                ss_prev=ss_next
            end do
        else
            do row=1,nr
                t=out%term_id(row)
                cols=pack([(j,j=1,k)],column_term==t)
                m=size(cols)
                allocate(restrictions(m,k))
                restrictions=0.0_dp
                do j=1,m
                    restrictions(j,cols(j))=1.0_dp
                end do
                if (typ_local==2) then
                    ! Type II: eliminate coefficient hypotheses corresponding to
                    ! higher-order terms containing this factor. The nuisance
                    ! restrictions are conditionally orthogonal in the OLS
                    ! covariance metric, as in statsmodels.anova2_lm_single.
                    allocate(select_higher(k))
                    select_higher=.false.
                    do j=1,k
                        c=column_term(j)
                        if (c<1 .or. c==t) cycle
                        if (iand(term_factor_mask(c),term_factor_mask(t))==term_factor_mask(t)) then
                            select_higher(j)=.true.
                        end if
                    end do
                    higher=pack([(j,j=1,k)],select_higher)
                    h=size(higher)
                    if (h>0) then
                        cov_high=fit%cov_params(higher,higher)
                        cov_th=fit%cov_params(cols,higher)
                        allocate(inv_high(h,h))
                        call pinv(cov_high,inv_high,info)
                        if (info/=linalg_status_success) then
                            out%message='Type II interaction covariance inversion failed'
                            return
                        end if
                        cov_th=matmul(cov_th,inv_high)
                        do j=1,h
                            restrictions(:,higher(j))=-cov_th(:,j)
                        end do
                        deallocate(inv_high,cov_high,cov_th)
                    end if
                    deallocate(select_higher,higher)
                end if
                test=fit%f_test(restrictions)
                if (test%status/=0) then
                    out%message='F test failed: '//trim(test%message)
                    return
                end if
                out%df(row)=real(test%df_num,dp)
                out%f_value(row)=test%statistic
                out%p_value(row)=test%pvalue
                out%sum_sq(row)=test%statistic*out%df(row)*fit%scale
                out%mean_sq(row)=out%sum_sq(row)/out%df(row)
                deallocate(restrictions)
            end do
        end if
        out%status=0
        out%message='OK'
    end function anova_lm_single

    function anova_lm_compare(models, scale) result(out)
        !! Type I nested-model ANOVA as in statsmodels.stats.anova.anova_lm(m1,m2,...).
        !! The input models must be OLS fits to the SAME ordered response vector.
        !! Each successive design must contain the preceding column space, with
        !! a strictly larger rank. Cross-model tests use a common denominator:
        !! scale if supplied, or the largest (last) model's residual MSE.
        !! Unlike Python, non-nested or incomparable fits are rejected explicitly.
        type(regression_results), intent(in) :: models(:) !! OLS fits in increasing complexity, (nmodels)
        real(dp), intent(in), optional :: scale             !! common positive residual variance, default last fit scale
        type(anova_lm_compare_results) :: out
        real(dp), allocatable :: pseudoinverse(:,:), projection(:,:)
        real(dp) :: nan, yscale, xscale, ss_reduction, tolerance
        integer :: i, n, nmodels, k, info, projection_rank

        nmodels = size(models)
        out%nmodels = nmodels
        out%message = 'At least two fitted OLS models are required'
        if (nmodels < 2) return
        n = models(1)%nobs
        out%nobs = n
        out%message = 'All models must have at least two observations'
        if (n < 2) return

        do i = 1, nmodels
            out%message = 'All regression models must have status zero'
            if (models(i)%status /= 0) return
            out%message = 'All models must use the same observations'
            if (models(i)%nobs /= n) return
            out%message = 'Model fitted values, residuals and design must be stored'
            if (.not. allocated(models(i)%fittedvalues)) return
            if (.not. allocated(models(i)%resid)) return
            if (.not. allocated(models(i)%exog)) return
            out%message = 'Inconsistent regression result shapes or degrees of freedom'
            if (size(models(i)%fittedvalues) /= n) return
            if (size(models(i)%resid) /= n) return
            if (size(models(i)%exog, 1) /= n) return
            if (size(models(i)%exog, 2) < models(i)%rank) return
            if (models(i)%rank < 1) return
            if (models(i)%df_resid /= n-models(i)%rank) return
            if (models(i)%df_resid < 1) return
            out%message = 'Nonfinite regression results cannot be compared'
            if (.not. all(ieee_is_finite(models(i)%fittedvalues))) return
            if (.not. all(ieee_is_finite(models(i)%resid))) return
            if (.not. all(ieee_is_finite(models(i)%exog))) return
            if (.not. ieee_is_finite(models(i)%ssr)) return
            out%message = 'Comparison requires OLS residual sums of squares'
            if (models(i)%ssr < 0.0_dp) return
            ! Weighted or GLS residual sums of squares are not comparable to
            ! unweighted OLS without matching weights; reject such results.
            tolerance = 1.0e-9_dp * max(1.0_dp, models(i)%ssr, sum(models(i)%resid**2))
            if (abs(models(i)%ssr-sum(models(i)%resid**2)) > tolerance) return
        end do

        out%scale = models(nmodels)%scale
        if (present(scale)) out%scale = scale
        out%message = 'The reference variance scale must be positive and finite'
        if (.not. ieee_is_finite(out%scale)) return
        if (out%scale <= 0.0_dp) return

        allocate(out%df_resid(nmodels), out%ssr(nmodels), out%df_diff(nmodels), &
            out%ss_diff(nmodels), out%f_value(nmodels), out%p_value(nmodels))
        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out%df_diff = 0.0_dp
        out%ss_diff = nan
        out%f_value = nan
        out%p_value = nan
        do i = 1, nmodels
            out%df_resid(i) = models(i)%df_resid
            out%ssr(i) = models(i)%ssr
        end do
        do i = 2, nmodels
            out%message = 'Models must fit the same response in the same row order'
            yscale = max(1.0_dp, maxval(abs(models(i-1)%fittedvalues + models(i-1)%resid)), &
                maxval(abs(models(i)%fittedvalues + models(i)%resid)))
            if (maxval(abs((models(i-1)%fittedvalues + models(i-1)%resid) - &
                (models(i)%fittedvalues + models(i)%resid))) > 1.0e-9_dp*yscale) return

            out%message = 'Nested comparison requires strictly increasing design rank'
            if (models(i)%rank <= models(i-1)%rank) return

            ! Verify that the previous model's complete column space lies in
            ! the new model's, including reparameterized categorical contrasts.
            k = size(models(i)%exog, 2)
            allocate(pseudoinverse(k,n))
            call pinv(models(i)%exog, pseudoinverse, info, rank=projection_rank)
            out%message = 'Could not determine the new model design column space'
            if (info /= linalg_status_success) return
            if (projection_rank /= models(i)%rank) return
            projection = matmul(models(i)%exog, matmul(pseudoinverse, models(i-1)%exog))
            deallocate(pseudoinverse)
            xscale = max(1.0_dp, maxval(abs(models(i-1)%exog)))
            out%message = 'Design column spaces are not nested'
            if (maxval(abs(projection-models(i-1)%exog)) > 1.0e-8_dp*xscale) then
                out%status = 2
                return
            end if
            deallocate(projection)
            out%df_diff(i) = real(models(i)%rank-models(i-1)%rank, dp)

            ss_reduction = models(i-1)%ssr-models(i)%ssr
            tolerance = 1.0e-9_dp*max(1.0_dp, models(i-1)%ssr, models(i)%ssr)
            out%message = 'Nested OLS models have inconsistent residual sums of squares'
            if (ss_reduction < -tolerance) return
            out%ss_diff(i) = max(0.0_dp,ss_reduction)
            out%f_value(i) = out%ss_diff(i)/out%df_diff(i)/out%scale
            out%p_value(i) = f_distribution_sf(out%f_value(i),out%df_diff(i), &
                real(out%df_resid(i),dp))
        end do
        out%status = 0
        out%message = 'OK'
    end function anova_lm_compare

    pure integer function find_first(vector,target) result(index)
        integer, intent(in) :: vector(:) !! input integer vector
        integer, intent(in) :: target !! value to locate
        integer :: j
        index=0
        do j=1,size(vector)
            if (vector(j)==target) then
                index=j
                return
            end if
        end do
    end function find_first
end module statsmodels_anova_lm
