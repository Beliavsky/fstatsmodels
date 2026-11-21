! SPDX-License-Identifier: MIT
! Regression diagnostic tests paralleling selected statsmodels.stats routines.
module statsmodels_diagnostic
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_incomplete_beta, only : betainc
    use statsmodels_pesaran_timmermann, only : pesaran_timmermann, &
        pesaran_timmermann_test, pesaran_timmermann_results
    use statsmodels_regression, only : regression_results, hypothesis_results, ols
    use statsmodels_stability, only : recursive_ols_results, &
        recursive_olsresiduals, recursive_olsresiduals_from_data
    use statsmodels_nonnested, only : compare_j, compare_cox, nonnested_results, &
        compare_encompassing, encompassing_results, encompassing_direction, &
        compare_vuong, vuong, vuong_results
    implicit none
    private
    integer, parameter :: dp = real64
    public :: diagnostic_results, normality_results, goldfeldquandt_results
    public :: het_breuschpagan, het_white, acorr_breusch_godfrey, jarque_bera, het_arch
    public :: het_goldfeldquandt, linear_lm, acorr_lm
    public :: recursive_ols_results, recursive_olsresiduals, recursive_olsresiduals_from_data
    public :: compare_j, compare_cox, nonnested_results
    public :: compare_encompassing, encompassing_results, encompassing_direction
    public :: compare_vuong, vuong, vuong_results
    public :: pesaran_timmermann, pesaran_timmermann_test, pesaran_timmermann_results

    type :: diagnostic_results
        !! Auxiliary-regression tests: LM/chi-square and alternative F tests.
        real(dp) :: lm = 0.0_dp                   !! Lagrange multiplier statistic
        real(dp) :: lm_pvalue = 0.0_dp            !! chi-square tail probability
        real(dp) :: fvalue = 0.0_dp              !! auxiliary regression F statistic
        real(dp) :: f_pvalue = 0.0_dp             !! F-distribution tail probability
        integer :: df = 0                      !! number of restrictions for LM
        integer :: df_resid = 0                !! denominator degrees of freedom for F
        integer :: status = 1                  !! zero on success
        character(len=160) :: message = 'Not tested'
    end type diagnostic_results

    abstract interface
        function linear_lm_transform(x) result(z)
            !! Nonlinear alternative: transform all exogenous columns except the first.
            import dp
            real(dp), intent(in) :: x(:,:)    !! predictors (n,k-1), without first column
            real(dp), allocatable :: z(:,:)   !! transformed regressors (n,k-1)
        end function linear_lm_transform
    end interface

    type :: normality_results
        !! Jarque-Bera moment-based normality test.
        real(dp) :: statistic = 0.0_dp          !! Jarque-Bera statistic
        real(dp) :: pvalue = 0.0_dp             !! asymptotic chi-square(2) probability
        real(dp) :: skew = 0.0_dp               !! third standardized central moment
        real(dp) :: kurtosis = 0.0_dp           !! fourth standardized central moment
        integer :: status = 1                  !! zero on success
        character(len=160) :: message = 'Not tested'
    end type normality_results


    type :: goldfeldquandt_results
        !! Goldfeld-Quandt F test of a variance difference between two OLS subsets.
        real(dp) :: fvalue = 0.0_dp                 !! MSE(second)/MSE(first)
        real(dp) :: pvalue = 0.0_dp                 !! one- or two-sided F-test probability
        real(dp) :: mse_first = 0.0_dp              !! residual mean-square in first subset
        real(dp) :: mse_second = 0.0_dp             !! residual mean-square in second subset
        integer :: df_first = 0                    !! first regression residual degrees of freedom
        integer :: df_second = 0                   !! second regression residual degrees of freedom
        integer :: n_first = 0                     !! size of first subset
        integer :: n_second = 0                    !! size of second subset
        integer :: split = 0                       !! first subsample count
        integer :: drop = 0                        !! omitted middle count
        character(len=12) :: ordering = 'increasing' !! alternative hypothesis
        integer :: status = 1                      !! 0 success; otherwise diagnostic code
        character(len=160) :: message = 'Not tested' !! human-readable diagnostic
    end type goldfeldquandt_results

contains


    function linear_lm(resid, exog, func, transformed) result(test)
        !! Lagrange multiplier/F tests for a linear mean against transformed predictors.
        !! Matches statsmodels.stats.diagnostic.linear_lm(resid,exog,func=None).
        !! A constant first column is recommended for asymptotic chi-square inference;
        !! it is neither added nor enforced (matching statsmodels' auxiliary design).
        real(dp), intent(in) :: resid(:)              !! residual observations, shape (n)
        real(dp), intent(in) :: exog(:,:)              !! original design (n,k), k>=2; first col excluded from transform
        procedure(linear_lm_transform), optional :: func !! transform exog(:,2:), returning allocatable (n,k-1)
        real(dp), intent(in), optional :: transformed(:,:) !! precomputed nonlinear design (n,k-1); alternative to func
        type(diagnostic_results) :: test              !! LM, chi-square p, F statistic/p, dfs, status
        type(regression_results) :: aux
        type(hypothesis_results) :: ft
        real(dp), allocatable :: nonlinear(:,:), design(:,:), restrictions(:,:)
        integer :: n, k, q, j

        n=size(resid)
        k=size(exog,2)
        test%message='Require residuals(n), exog(n,k), k>=2, n>2*k-1'
        if (k<2 .or. size(exog,1)/=n) return
        if (n<=2*k-1) return
        test%status=2
        test%message='Nonfinite residual or original predictor'
        if (.not. all(ieee_is_finite(resid)) .or. .not. all(ieee_is_finite(exog))) return

        test%status=3
        test%message='Specify func or transformed, but not both'
        if (present(func) .and. present(transformed)) return
        if (present(func)) then
            nonlinear=func(exog(:,2:k))
        else if (present(transformed)) then
            nonlinear=transformed
        else
            nonlinear=exog(:,2:k)**2
        end if
        q=k-1
        test%message='Transformation must return n rows and k-1 columns'
        if (size(nonlinear,1)/=n .or. size(nonlinear,2)/=q) return
        test%message='Nonfinite transformed predictor (or overflow in square)'
        if (.not. all(ieee_is_finite(nonlinear))) return

        allocate(design(n,k+q),restrictions(q,k+q))
        design(:,1:k)=exog
        design(:,k+1:k+q)=nonlinear
        aux=ols(resid,design)
        test%status=4
        test%message='Auxiliary OLS failed or has no residual degrees of freedom'
        if (aux%status/=0) return
        if (aux%df_resid<=0) return
        test%message='Original and transformed regressors are not jointly full rank'
        if (aux%rank/=k+q) return
        restrictions=0.0_dp
        do j=1,q
            restrictions(j,k+j)=1.0_dp
        end do
        ft=aux%f_test(restrictions)
        test%status=5
        test%message='Joint F test could not be computed'
        if (ft%status/=0) return
        test%message='Auxiliary R-squared or F statistic is not finite'
        if (.not. ieee_is_finite(aux%rsquared) .or. &
            .not. ieee_is_finite(ft%statistic) .or. .not. ieee_is_finite(ft%pvalue)) return
        if (aux%rsquared<0.0_dp) return
        test%df=q
        test%df_resid=ft%df_denom
        test%lm=real(n,dp)*aux%rsquared
        test%lm_pvalue=gammaincc(0.5_dp*real(q,dp),0.5_dp*test%lm)
        test%fvalue=ft%statistic
        test%f_pvalue=ft%pvalue
        test%status=0
        test%message='OK'
    end function linear_lm

    function acorr_lm(resid, nlags, period, ddof, cov_type, hac_lags, hac_correction, auxiliary) result(test)
        !! Raw-series serial-correlation LM and companion F tests.
        !! Mirrors statsmodels.stats.diagnostic.acorr_lm, including the
        !! default and seasonal lag rules and optional HC0-HC3 covariance.
        !! The auxiliary OLS regresses resid(nlags+1:n) on an intercept and
        !! nlags own lags; the first nlags observations are excluded.
        real(dp), intent(in) :: resid(:)                  !! finite series of length n
        integer, intent(in), optional :: nlags           !! lags tested, 1..(n-2)/2; default min(10,n/5)
        integer, intent(in), optional :: period          !! seasonal period >=2; default lags min(2*period,n/5)
        integer, intent(in), optional :: ddof            !! nonrobust LM degrees-of-freedom adjustment, 0..n-nlags-1
        character(len=*), intent(in), optional :: cov_type !! nonrobust (default), HC0, HC1, HC2, HC3, HAC
        integer, intent(in), optional :: hac_lags        !! HAC Bartlett maximum lag, default 0
        logical, intent(in), optional :: hac_correction  !! HAC n/(n-rank) covariance correction, default false
        type(regression_results), intent(out), optional :: auxiliary !! optionally retain fitted lagged OLS results
        type(diagnostic_results) :: test                 !! LM/F tests, p-values and status
        type(regression_results) :: aux
        type(hypothesis_results) :: wt
        real(dp), allocatable :: design(:,:), restrictions(:,:)
        integer :: n, lags, m, correction, i, j, bandwidth
        character(len=12) :: ct

        n = size(resid)
        test%message = 'Require n>=5 and at least one lag'
        if (n < 5) return
        lags = min(10, n/5)
        test%message = 'Seasonal period must be >=2'
        if (present(period)) then
            if (period < 2) return
            ! Avoid overflow in 2*period without changing its minimum with n/5.
            lags = min(n/5, 2*min(period,n))
        end if
        if (present(nlags)) lags = nlags
        test%message = 'Require 1 <= nlags and n-nlags > nlags+1'
        if (lags < 1 .or. lags >= n) return
        m = n-lags
        if (m <= lags+1) return
        correction = 0
        if (present(ddof)) correction = ddof
        test%message = 'ddof must be nonnegative and smaller than n-nlags'
        if (correction < 0 .or. correction >= m) return
        test%status = 2
        test%message = 'Residual series contains nonfinite values'
        if (.not. all(ieee_is_finite(resid))) return

        ct = 'nonrobust'
        if (present(cov_type)) ct = trim(cov_type)
        test%status = 3
        test%message = 'Unknown covariance type; use nonrobust, HC0-HC3 or HAC'
        select case (trim(ct))
        case ('nonrobust','HC0','HC1','HC2','HC3','HAC')
        case default
            return
        end select
        bandwidth = 0
        if (present(hac_lags)) bandwidth = hac_lags
        test%message = 'HAC bandwidth must be between 0 and n-nlags-1'
        if (bandwidth < 0 .or. bandwidth >= m) return
        allocate(design(m,lags+1))
        design(:,1) = 1.0_dp
        do j = 1,lags
            do i = 1,m
                design(i,j+1) = resid(lags+i-j)
            end do
        end do
        aux = ols(resid(lags+1:n), design, cov_type=ct, &
                  hac_lags=bandwidth, hac_correction=hac_correction)
        test%status = 4
        test%message = 'Auxiliary lagged OLS failed: '//trim(aux%message)
        if (aux%status /= 0) return
        if (aux%rank /= lags+1 .or. aux%df_resid <= 0) then
            test%message = 'Auxiliary lagged design must be full rank with positive residual df'
            return
        end if
        test%status = 5
        test%message = 'Auxiliary F statistic or p-value is not finite'
        if (.not. ieee_is_finite(aux%fvalue) .or. .not. ieee_is_finite(aux%f_pvalue)) return
        test%df = lags
        test%df_resid = aux%df_resid
        test%fvalue = aux%fvalue
        test%f_pvalue = aux%f_pvalue
        if (trim(ct) == 'nonrobust') then
            test%message = 'Auxiliary R-squared is not finite'
            if (.not. ieee_is_finite(aux%rsquared)) return
            test%lm = real(m-correction,dp)*max(0.0_dp,aux%rsquared)
            test%lm_pvalue = gammaincc(0.5_dp*real(lags,dp),0.5_dp*test%lm)
        else
            allocate(restrictions(lags,lags+1))
            restrictions = 0.0_dp
            do j = 1,lags
                restrictions(j,j+1) = 1.0_dp
            end do
            wt = aux%wald_test(restrictions)
            test%message = 'Robust lag restriction Wald test failed: '//trim(wt%message)
            if (wt%status /= 0) return
            test%lm = wt%statistic
            test%lm_pvalue = wt%pvalue
        end if
        test%message = 'LM or chi-square p-value is not finite'
        if (.not. ieee_is_finite(test%lm) .or. .not. ieee_is_finite(test%lm_pvalue)) return
        test%status = 0
        test%message = 'OK'
        if (present(auxiliary)) auxiliary = aux
    end function acorr_lm

    function het_goldfeldquandt(y, exog, idx, split, drop, alternative, split_fraction, drop_fraction) result(test)
        !! Goldfeld-Quandt test for a change in regression-error variance.
        !! Fits two OLS models (no intercept added), omitting a middle block.
        !! The returned F statistic is MSE(second)/MSE(first).
        real(dp), intent(in) :: y(:)                      !! dependent observations (n)
        real(dp), intent(in) :: exog(:,:)                !! regression design (n,k); include intercept if wanted
        integer, intent(in), optional :: idx            !! 1-based column for ascending sorting (default: input order)
        integer, intent(in), optional :: split          !! number of observations in first group (default: n/2)
        integer, intent(in), optional :: drop           !! observations excluded after first group (default: 0)
        character(len=*), intent(in), optional :: alternative !! increasing (default), decreasing, two-sided
        real(dp), intent(in), optional :: split_fraction !! first-group fraction strictly between 0 and 1
        real(dp), intent(in), optional :: drop_fraction !! fraction of entire sample dropped from middle [0,1)
        type(goldfeldquandt_results) :: test             !! F statistic, p, degrees of freedom and error status
        type(regression_results) :: first, second
        integer, allocatable :: order(:), buffer(:)
        real(dp), allocatable :: yy(:), xx(:,:)
        integer :: n, k, first_count, excluded, j, col
        real(dp) :: fval, f_tail, f_cdf
        character(len=12) :: alt

        n = size(y)
        k = size(exog,2)
        test%message = 'Require y(n) and exog(n,k) with n>=4 and k>=1'
        if (n < 4 .or. k < 1 .or. size(exog,1) /= n) return
        test%status = 2
        test%message = 'Nonfinite dependent or exogenous observation'
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(exog))) return

        test%status = 3
        test%message = 'Cannot supply both split and split_fraction'
        if (present(split) .and. present(split_fraction)) return
        test%message = 'Cannot supply both drop and drop_fraction'
        if (present(drop) .and. present(drop_fraction)) return
        first_count = n/2
        if (present(split)) first_count = split
        if (present(split_fraction)) then
            test%message = 'split_fraction must be finite and in (0,1)'
            if (.not. ieee_is_finite(split_fraction)) return
            if (split_fraction <= 0.0_dp .or. split_fraction >= 1.0_dp) return
            first_count = int(real(n,dp)*split_fraction) ! statsmodels uses int(n * fraction)
        end if
        excluded = 0
        if (present(drop)) excluded = drop
        if (present(drop_fraction)) then
            test%message = 'drop_fraction must be finite and in [0,1)'
            if (.not. ieee_is_finite(drop_fraction)) return
            if (drop_fraction < 0.0_dp .or. drop_fraction >= 1.0_dp) return
            excluded = int(real(n,dp)*drop_fraction)
        end if
        test%message = 'Split and dropped-middle sample must leave two nonempty groups'
        if (first_count < 1 .or. first_count >= n .or. excluded < 0) return
        if (excluded >= n-first_count) return
        col = 0
        if (present(idx)) col=idx
        test%message = 'idx must be a 1-based design-column index'
        if (col < 0 .or. col > k) return
        alt='increasing'
        if (present(alternative)) then
            select case (trim(adjustl(alternative)))
            case ('increasing', 'inc', 'i', 'INCREASING')
                alt='increasing'
            case ('decreasing', 'dec', 'd', 'DECREASING')
                alt='decreasing'
            case ('two-sided', '2-sided', '2', 'TWO-SIDED')
                alt='two-sided'
            case default
                test%message = 'alternative must be increasing, decreasing, or two-sided'
                return
            end select
        end if
        test%ordering=alt
        test%split=first_count
        test%drop=excluded
        test%n_first=first_count
        test%n_second=n-first_count-excluded
        allocate(yy(n),xx(n,k))
        if (col /= 0) then
            ! Stable bottom-up mergesort by X(:,col), O(n log n), O(n) workspace.
            allocate(order(n),buffer(n))
            order=[(j,j=1,n)]
            call stable_sort_indices(exog(:,col),order,buffer)
            yy=y(order)
            xx=exog(order,:)
        else
            yy=y
            xx=exog
        end if
        first=ols(yy(1:first_count),xx(1:first_count,:))
        second=ols(yy(first_count+excluded+1:n),xx(first_count+excluded+1:n,:))
        test%status=4
        test%message = 'OLS failed or a subsample has no residual degrees of freedom'
        if (first%status /= 0 .or. second%status /= 0) return
        if (first%df_resid <= 0 .or. second%df_resid <= 0) return
        test%df_first=first%df_resid
        test%df_second=second%df_resid
        test%mse_first=first%scale
        test%mse_second=second%scale
        test%status=5
        test%message = 'Both subsamples have zero residual variance or a nonfinite scale'
        if (.not. ieee_is_finite(first%scale) .or. .not. ieee_is_finite(second%scale)) return
        if (first%scale < 0.0_dp .or. second%scale < 0.0_dp) return
        if (first%scale == 0.0_dp .and. second%scale == 0.0_dp) return
        if (first%scale == 0.0_dp) then
            fval=huge(0.0_dp) ! Finite proxy for an infinite F ratio.
        else
            fval=second%scale/first%scale
        end if
        if (.not. ieee_is_finite(fval)) fval=huge(0.0_dp)
        test%fvalue=fval
        select case (alt)
        case ('increasing')
            ! Match statsmodels 0.14.6: the one-sided df order is intentionally
            ! reversed relative to the ratio's conventional numerator/denominator.
            test%pvalue = gq_f_sf(fval, first%df_resid, second%df_resid)
        case ('decreasing')
            if (fval == 0.0_dp) then
                test%pvalue=0.0_dp
            else
                test%pvalue=gq_f_sf(1.0_dp/fval, second%df_resid, first%df_resid)
            end if
        case ('two-sided')
            f_tail=gq_f_sf(fval,second%df_resid,first%df_resid)
            f_cdf=gq_f_cdf(fval,second%df_resid,first%df_resid)
            test%pvalue=min(1.0_dp,2.0_dp*min(f_cdf,f_tail))
        end select
        test%status=0
        test%message='OK'
    end function het_goldfeldquandt

    function gq_f_sf(fval,df_num,df_den) result(p)
        !! Survival probability of the central F distribution via incomplete beta.
        real(dp), intent(in) :: fval                 !! nonnegative F statistic
        integer, intent(in) :: df_num                !! numerator degrees of freedom (>0)
        integer, intent(in) :: df_den                !! denominator degrees of freedom (>0)
        real(dp) :: p
        real(dp) :: a,b,z
        if (fval<=0.0_dp) then
            p=1.0_dp
            return
        end if
        a=real(df_num,dp)
        b=real(df_den,dp)
        ! Calculate z safely if a*fval might overflow.
        z=1.0_dp/(1.0_dp+(a/b)*fval)
        p=betainc(0.5_dp*b,0.5_dp*a,z)
    end function gq_f_sf

    function gq_f_cdf(fval,df_num,df_den) result(p)
        !! Lower-tail F probability, not 1-sf (prevents cancellation near 0).
        real(dp), intent(in) :: fval                !! nonnegative F statistic
        integer, intent(in) :: df_num               !! numerator degrees of freedom
        integer, intent(in) :: df_den               !! denominator degrees of freedom
        real(dp) :: p
        real(dp) :: a,b,z
        if (fval<=0.0_dp) then
            p=0.0_dp
            return
        end if
        a=real(df_num,dp)
        b=real(df_den,dp)
        z=1.0_dp/(1.0_dp+(b/a)/fval)
        p=betainc(0.5_dp*a,0.5_dp*b,z)
    end function gq_f_cdf

    subroutine stable_sort_indices(values,order,work)
        !! Stable bottom-up mergesort of integer observation indices by a key.
        real(dp), intent(in) :: values(:)           !! finite sorting keys
        integer, intent(inout) :: order(:)          !! sorted indices, 1-based
        integer, intent(inout) :: work(:)           !! scratch storage, length n
        integer :: n, width, start, middle, last, i, j, out
        n=size(order)
        width=1
        do while (width<n)
            start=1
            do while (start<=n)
                middle=min(start+width-1,n)
                last=min(middle+width,n)
                i=start
                j=middle+1
                do out=start,last
                    if (i>middle) then
                        work(out)=order(j); j=j+1
                    else if (j>last) then
                        work(out)=order(i); i=i+1
                    else if (values(order(i))<=values(order(j))) then
                        work(out)=order(i); i=i+1
                    else
                        work(out)=order(j); j=j+1
                    end if
                end do
                start=last+1
            end do
            order=work
            if (width>n/2) exit
            width=2*width
        end do
    end subroutine stable_sort_indices

    function het_breuschpagan(resid, exog_het, robust) result(test)
        !! Koenker (default) or original Breusch-Pagan heteroskedasticity LM test.
        !! Supply residuals (not original y) and x with a nonzero constant column.
        real(dp), intent(in) :: resid(:)                  !! OLS residuals, length n
        real(dp), intent(in) :: exog_het(:,:)             !! variance regressors, (n,k), including a constant
        logical, intent(in), optional :: robust          !! Koenker N*R^2 (default true) or original ESS/2
        type(diagnostic_results) :: test                  !! LM/F statistics and p-values
        type(regression_results) :: aux
        real(dp), allocatable :: squared(:)
        logical :: koenker
        integer :: n, k
        n=size(resid)
        k=size(exog_het,2)
        if (n < 3 .or. size(exog_het,1) /= n .or. k < 2 .or. k >= n) then
            test%message='Need residuals(n) and exog_het(n,k) with 2<=k<n'
            return
        end if
        if (.not. all(ieee_is_finite(resid)) .or. .not. all(ieee_is_finite(exog_het))) then
            test%message='Nonfinite residual or exogenous value'
            return
        end if
        squared=resid*resid
        if (sum(squared) <= 0.0_dp) then
            test%message='Residual variance must be positive'
            return
        end if
        koenker=.true.
        if (present(robust)) koenker=robust
        if (.not. koenker) squared=squared/(sum(squared)/real(n,dp))
        aux=ols(squared,exog_het)
        if (aux%status /= 0) then
            test%message='Auxiliary regression failed: '//trim(aux%message)
            return
        end if
        if (aux%k_constant /= 1 .or. aux%rank /= k) then
            test%message='exog_het must contain an intercept and have full column rank'
            return
        end if
        test%df=aux%df_model
        if (koenker) then
            test%lm=real(n,dp)*aux%rsquared
        else
            test%lm=0.5_dp*max(0.0_dp,aux%centered_tss-aux%ssr)
        end if
        test%lm_pvalue=gammaincc(0.5_dp*real(test%df,dp),0.5_dp*test%lm)
        test%fvalue=aux%fvalue
        test%f_pvalue=aux%f_pvalue
        test%status=0
        test%message='OK'
    end function het_breuschpagan

    function het_white(resid, exog) result(test)
        !! White LM test: cross products and squares of every exog column.
        !! The constant column in x generates original linear regressors too.
        real(dp), intent(in) :: resid(:)                  !! residual series, n
        real(dp), intent(in) :: exog(:,:)                 !! design (n,k), with constant
        type(diagnostic_results) :: test                  !! LM/F output and status
        type(regression_results) :: aux
        real(dp), allocatable :: expanded(:,:)
        integer :: n, k, i, j, p
        n=size(resid)
        k=size(exog,2)
        if (n < 3 .or. size(exog,1) /= n .or. k < 2) then
            test%message='Need residuals(n), exog(n,k), k>=2 and n>=3'
            return
        end if
        if (.not. all(ieee_is_finite(resid)) .or. .not. all(ieee_is_finite(exog))) then
            test%message='Nonfinite input'
            return
        end if
        p=k*(k+1)/2
        if (p>=n) then
            test%message='Too many expanded polynomial regressors for observations'
            return
        end if
        allocate(expanded(n,p))
        p=0
        do i=1,k
            do j=i,k
                p=p+1
                expanded(:,p)=exog(:,i)*exog(:,j)
            end do
        end do
        if (.not. all(ieee_is_finite(expanded))) then
            test%message='Polynomial regressors overflowed'
            return
        end if
        aux=ols(resid**2,expanded)
        if (aux%status /= 0) then
            test%message='Auxiliary regression failed: '//trim(aux%message)
            return
        end if
        if (aux%k_constant /= 1 .or. aux%rank /= p) then
            test%message='Expanded regressors need intercept and full rank'
            return
        end if
        test%df=aux%df_model
        test%lm=real(n,dp)*aux%rsquared
        test%lm_pvalue=gammaincc(0.5_dp*real(test%df,dp),0.5_dp*test%lm)
        test%fvalue=aux%fvalue
        test%f_pvalue=aux%f_pvalue
        test%status=0
        test%message='OK'
    end function het_white

    function acorr_breusch_godfrey(fit, nlags) result(test)
        !! Breusch-Godfrey serial-correlation LM and F tests.
        !! Uses n observations and zero-prefilled past residuals, as statsmodels.
        type(regression_results), intent(in) :: fit      !! fitted OLS or AutoReg regression
        integer, intent(in) :: nlags                      !! largest tested lag, 1..n-1
        type(diagnostic_results) :: test                  !! LM/F test results
        type(regression_results) :: aux
        real(dp), allocatable :: exog(:,:)
        integer :: n, k, offset, t, j
        if (fit%status /= 0 .or. .not. allocated(fit%exog)) then
            test%message='Model was not fitted or did not retain exog'
            return
        end if
        n=fit%nobs
        if (nlags < 1 .or. nlags >= n) then
            test%message='Require 1 <= nlags < number of observations'
            return
        end if
        k=size(fit%exog,2)
        offset=1-fit%k_constant
        if (n <= k+offset+nlags) then
            test%message='Insufficient observations for augmented regression'
            return
        end if
        allocate(exog(n,k+offset+nlags))
        exog(:,1:k)=fit%exog
        if (offset == 1) exog(:,k+1)=1.0_dp
        exog(:,k+offset+1:)=0.0_dp
        do j=1,nlags
            do t=j+1,n
                exog(t,k+offset+j)=fit%resid(t-j)
            end do
        end do
        aux=ols(fit%resid,exog)
        if (aux%status /= 0) then
            test%message='Auxiliary regression failed: '//trim(aux%message)
            return
        end if
        if (aux%rank /= size(exog,2)) then
            test%message='Augmented regressors are not full rank'
            return
        end if
        test%df=nlags
        test%lm=real(n,dp)*aux%rsquared
        test%lm_pvalue=gammaincc(0.5_dp*real(nlags,dp),0.5_dp*test%lm)
        ! Test only the appended residual lags, not all auxiliary slopes.
        block
            real(dp), allocatable :: restrictions(:,:)
            type(hypothesis_results) :: ftest
            allocate(restrictions(nlags,size(exog,2)))
            restrictions=0.0_dp
            do j=1,nlags
                restrictions(j,k+offset+j)=1.0_dp
            end do
            ftest=aux%f_test(restrictions)
            if (ftest%status /= 0) then
                test%message='Lag restriction F test failed: '//trim(ftest%message)
                return
            end if
            test%fvalue=ftest%statistic
            test%f_pvalue=ftest%pvalue
        end block
        test%status=0
        test%message='OK'
    end function acorr_breusch_godfrey

    function het_arch(resid,nlags) result(test)
        !! Engle's ARCH LM test based on a regression of squared residuals
        !! against an intercept and nlags lagged squared residuals.
        !! Corresponds to statsmodels.stats.diagnostic.het_arch(ddof=0).
        real(dp), intent(in) :: resid(:)    !! finite innovations, n
        integer, intent(in) :: nlags      !! strictly positive ARCH lag order
        type(diagnostic_results) :: test  !! LM/F tests with chi-square and F p-values
        type(regression_results) :: aux
        real(dp), allocatable :: squared(:), x(:,:)
        integer :: n,t,j,m
        n=size(resid)
        test%message='Need finite residuals and 1 <= nlags < n-2'
        if (nlags<1 .or. nlags>=n-2) return
        if (.not.all(ieee_is_finite(resid))) return
        squared=resid**2
        if (sum(squared)<=0.0_dp) return
        m=n-nlags
        allocate(x(m,nlags))
        do j=1,nlags
            do t=1,m
                x(t,j)=squared(nlags+t-j)
            end do
        end do
        aux=ols(squared(nlags+1:n),x,add_intercept=.true.)
        if (aux%status/=0) then
            test%message='ARCH auxiliary regression failed'
            return
        end if
        if (aux%rank/=nlags+1) then
            test%message='ARCH squared-lag regressors are rank deficient'
            return
        end if
        test%df=nlags
        test%lm=real(m,dp)*aux%rsquared
        test%lm_pvalue=gammaincc(0.5_dp*real(nlags,dp),0.5_dp*test%lm)
        test%fvalue=aux%fvalue
        test%f_pvalue=aux%f_pvalue
        test%status=0
        test%message='OK'
    end function het_arch

    function jarque_bera(resid) result(test)
        !! Jarque-Bera test with unadjusted central moments, as in statsmodels.
        real(dp), intent(in) :: resid(:)                  !! residuals or sampled observations
        type(normality_results) :: test                  !! JB, p, skew and kurtosis
        real(dp), allocatable :: centered(:)
        real(dp) :: m2, m3, m4
        integer :: n
        n=size(resid)
        if (n < 2 .or. .not. all(ieee_is_finite(resid))) then
            test%message='Require at least two finite observations'
            return
        end if
        centered=resid-sum(resid)/real(n,dp)
        m2=sum(centered**2)/real(n,dp)
        if (m2 <= 0.0_dp) then
            test%message='Sample variance must be positive'
            return
        end if
        m3=sum(centered**3)/real(n,dp)
        m4=sum(centered**4)/real(n,dp)
        test%skew=m3/m2**1.5_dp
        test%kurtosis=m4/m2**2
        test%statistic=real(n,dp)/6.0_dp*(test%skew**2+ &
                                0.25_dp*(test%kurtosis-3.0_dp)**2)
        test%pvalue=exp(-0.5_dp*test%statistic)
        test%status=0
        test%message='OK'
    end function jarque_bera

end module statsmodels_diagnostic
