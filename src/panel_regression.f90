! SPDX-License-Identifier: MIT
! Independent implementation inspired by statsmodels.sandbox.panel.panelmod.
module statsmodels_panel_regression
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, ols, add_constant
    use statsmodels_sandwich_covariance, only : cov_cluster, cov_cluster_2groups, &
        sandwich_covariance_result, two_way_cluster_covariance_result
    use scifort_linalg_svd, only : svdvals
    use scifort_linalg, only : linalg_status_success
    use scifort_normal, only : normal_sf, normal_ppf
    use scifort_student_t, only : t_sf, t_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    public :: panel_fit, panel_regression_fit, panel_regression_results, repanel_cov
    type :: panel_regression_results
        real(dp), allocatable :: params(:), bse(:), tvalues(:), pvalues(:), cov_params(:,:)
        real(dp), allocatable :: fittedvalues(:), resid(:), transformed_resid(:), normalized_cov_params(:,:)
        real(dp), allocatable :: absorbed_effect(:), theta(:)
        integer, allocatable :: column_index(:), absorbed_columns(:), entity_labels(:), time_labels(:)
        integer, allocatable :: entity_counts(:), time_counts(:), estimation_labels(:)
        integer :: nobs = 0, nobs_fit = 0, rank = 0, rank_effects = 0, df_resid = 0, df_inference = 0
        integer :: nentity = 0, ntime = 0, ncomponents = 0, nclusters = 0, iterations = 0, status = 1
        real(dp) :: ssr = 0.0_dp, scale = 0.0_dp, rsquared = 0.0_dp
        real(dp) :: variance_effect = 0.0_dp, variance_error = 0.0_dp
        logical :: inserted_intercept = .false., use_t = .false., variance_truncated = .false.
        character(len=12) :: model = 'pooled', effects = 'entity'
        character(len=20) :: cov_type = 'nonrobust'
        character(len=200) :: message = 'Not fitted'
    contains
        procedure :: conf_int => panel_conf_int
    end type panel_regression_results
    interface panel_fit
        module procedure panel_regression_fit
    end interface
contains
    function panel_regression_fit(y,x,entity,time,model,effects,cov_type,add_intercept, &
                                  between_weighted,cluster_correction,use_t,tolerance,maxiter, &
                                  variance_effect,variance_error) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: entity(:)
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: model
        character(len=*), intent(in), optional :: effects
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: add_intercept
        logical, intent(in), optional :: between_weighted
        logical, intent(in), optional :: cluster_correction
        logical, intent(in), optional :: use_t
        real(dp), intent(in), optional :: tolerance
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: variance_effect
        real(dp), intent(in), optional :: variance_error
        type(panel_regression_results) :: res
        type(regression_results) :: fit, scorefit
        type(sandwich_covariance_result) :: cl
        type(two_way_cluster_covariance_result) :: cl2
        real(dp), allocatable :: design(:,:), z(:,:), a(:,:), b(:), xs(:), scales(:), means(:,:), &
            w(:), factors(:), original_a(:,:), original_b(:), scores(:,:), meat(:,:), bread(:,:), v(:,:), singular(:)
        integer, allocatable :: gi(:), ti(:), g(:), counts(:), idx(:)
        integer :: n,k,ng,nt,p,i,j,lim,m,df,st
        real(dp) :: tol,nan,yscale,denom,ratio
        logical :: intercept,weighted,corrected,ok,known

        n = size(y)
        res%nobs = n
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        res%rsquared = nan
        res%scale = nan
        res%ssr = nan
        res%variance_effect = nan
        res%variance_error = nan
        if (n < 2 .or. size(x,1) /= n .or. size(entity) /= n) then
            res%message = 'Expected conformable y, X and entity labels with n>=2'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) then
            res%message = 'Nonfinite observations'
            return
        end if
        if (present(model)) then
            select case (trim(model))
            case ('pooled','between','fixed','random')
                res%model = trim(model)
            case default
                res%message = 'model must be pooled, between, fixed or random'
                return
            end select
        end if
        if (present(effects)) then
            select case (trim(effects))
            case ('entity','oneway')
                res%effects = 'entity'
            case ('time')
                res%effects = 'time'
            case ('twoway','twoways')
                res%effects = 'twoway'
            case default
                res%message = 'effects must be entity, time or twoway'
                return
            end select
        end if
        if (present(cov_type)) then
            select case (trim(cov_type))
            case ('nonrobust','HC0','HC1','cluster_entity','cluster_time','cluster_twoway')
                res%cov_type = trim(cov_type)
            case ('cluster')
                res%cov_type = 'cluster_entity'
            case default
                res%message = 'Unknown covariance type'
                return
            end select
        end if
        if (res%model == 'between' .and. index(res%cov_type,'cluster') == 1) then
            res%message = 'Between regression supports nonrobust, HC0 and HC1 covariance only'
            return
        end if
        if (res%model == 'between' .or. res%model == 'random') then
            if (res%effects == 'twoway') then
                res%message = 'Between and random-effects estimators require one effect dimension'
                return
            end if
        end if
        if (present(time)) then
            if (size(time) /= n) then
                res%message = 'Time labels must have one entry per observation'
                return
            end if
        else if (res%effects /= 'entity' .or. res%cov_type == 'cluster_time' .or. &
                 res%cov_type == 'cluster_twoway') then
            res%message = 'Requested effects/covariance require time labels'
            return
        end if
        known = present(variance_effect) .and. present(variance_error)
        if (present(variance_effect) .neqv. present(variance_error)) then
            res%message = 'Supply both variance components or neither'
            return
        end if
        if (known) then
            if (res%model /= 'random') then
                res%message = 'Variance components are only used by the random-effects model'
                return
            end if
            if (.not.ieee_is_finite(variance_effect) .or. .not.ieee_is_finite(variance_error) .or. &
                variance_effect < 0.0_dp .or. variance_error <= 0.0_dp) then
                res%message = 'Require finite nonnegative effect variance and positive error variance'
                return
            end if
        end if
        tol = 1.0e-12_dp
        if (present(tolerance)) tol = tolerance
        lim = 10000
        if (present(maxiter)) lim = maxiter
        if (.not.ieee_is_finite(tol) .or. tol < epsilon(1.0_dp) .or. tol >= 1.0e-2_dp .or. lim < 1) then
            res%message = 'Invalid projection tolerance or iteration limit'
            return
        end if
        intercept = .false.
        if (present(add_intercept)) intercept = add_intercept
        weighted = .false.
        if (present(between_weighted)) weighted = between_weighted
        if (weighted .and. res%model /= 'between') then
            res%message = 'between_weighted only applies to between regression'
            return
        end if
        corrected = .true.
        if (present(cluster_correction)) corrected = cluster_correction
        res%use_t = res%cov_type == 'nonrobust' .or. index(res%cov_type,'cluster') == 1
        if (present(use_t)) res%use_t = use_t

        call compact_groups(entity,gi,res%entity_labels,res%entity_counts)
        res%nentity = size(res%entity_labels)
        if (present(time)) then
            call compact_groups(time,ti,res%time_labels,res%time_counts)
            res%ntime = size(res%time_labels)
        end if
        if (res%effects == 'time') then
            g = ti
            counts = res%time_counts
        else
            g = gi
            counts = res%entity_counts
        end if
        ng = size(counts)
        nt = res%ntime
        if (intercept) then
            design = add_constant(x)
        else
            design = x
        end if
        k = size(design,2)
        res%inserted_intercept = k > size(x,2)
        if (k < 1) then
            res%message = 'Supply at least one design column or request an intercept'
            return
        end if
        ! Column scaling stabilizes rank checks, projection and least squares.
        allocate(xs(k),z(n,k+1))
        do j = 1,k
            xs(j) = maxval(abs(design(:,j)))
            if (xs(j) == 0.0_dp) xs(j) = 1.0_dp
            z(:,j+1) = design(:,j)/xs(j)
        end do
        yscale = maxval(abs(y))
        if (yscale == 0.0_dp) yscale = 1.0_dp
        z(:,1) = y/yscale
        idx = [(j,j=1,k)]
        m = n
        select case (res%model)
        case ('fixed')
            if (res%effects == 'twoway') then
                res%ncomponents = connected_components(gi,ti,res%nentity,nt)
                res%rank_effects = res%nentity + nt - res%ncomponents
                call project_two(z,gi,ti,res%entity_counts,res%time_counts,tol,lim,res%iterations,ok)
                if (.not.ok) then
                    res%status = 3
                    res%message = 'Two-way demeaning did not reach the requested tolerance'
                    return
                end if
            else
                res%rank_effects = ng
                res%iterations = 1
                call demean(z,g,counts)
            end if
            res%column_index = active_columns(z(:,2:),tol)
            res%absorbed_columns = pack(idx,maxval(abs(z(:,2:)),dim=1) <= 10.0_dp*tol)
            a = z(:,res%column_index+1)
            b = z(:,1)*yscale
        case ('between')
            call group_means(z,g,counts,means)
            m = ng
            a = means(:,2:)
            b = means(:,1)*yscale
            original_a = a
            original_b = b
            if (res%effects == 'time') then
                res%estimation_labels = res%time_labels
            else
                res%estimation_labels = res%entity_labels
            end if
            if (weighted) then
                w = sqrt(real(counts,dp))
                a = a*spread(w,2,k)
                b = b*w
            end if
        case ('random')
            if (known) then
                res%variance_effect = variance_effect
                res%variance_error = variance_error
            else
                call estimate_components(z,g,counts,yscale,tol,res%variance_effect, &
                    res%variance_error,res%variance_truncated,st)
                if (st /= 0) then
                    res%status = 2
                    res%message = 'Variance-component estimation failed; check within/between rank and degrees of freedom'
                    return
                end if
            end if
            ! W = I - theta P, W'W = sigma_e^2 Omega^(-1).
            ! sqrt formulation avoids overflow from T*variance_effect/variance_error.
            allocate(factors(ng),res%theta(ng))
            do i = 1,ng
                if (res%variance_effect == 0.0_dp) then
                    factors(i) = 1.0_dp
                else
                    ratio = (sqrt(res%variance_error)/sqrt(res%variance_effect))/sqrt(real(counts(i),dp))
                    if (ratio > 1.0_dp) then
                        factors(i) = 1.0_dp/sqrt(1.0_dp+(1.0_dp/ratio)**2)
                    else
                        factors(i) = ratio/sqrt(1.0_dp+ratio**2)
                    end if
                end if
            end do
            res%theta = 1.0_dp-factors
            call group_means(z,g,counts,means)
            a = z(:,2:) - means(g,2:) + means(g,2:)*spread(factors(g),2,k)
            b = (z(:,1)-means(g,1)+means(g,1)*factors(g))*yscale
        case default
            a = z(:,2:)
            b = y
        end select
        if (.not.allocated(res%column_index)) then
            res%column_index = idx
            allocate(res%absorbed_columns(0))
        end if
        p = size(res%column_index)
        res%nobs_fit = m
        df = m - res%rank_effects - p
        res%df_resid = df
        if (p < 1 .or. df < 1) then
            res%status = 2
            res%message = 'No identified regressors or insufficient residual degrees of freedom'
            return
        end if
        if (res%model == 'fixed') then
            allocate(singular(p))
            call svdvals(a,singular,st)
            if (st /= linalg_status_success .or. minval(singular) <= 10.0_dp*tol*sqrt(real(n,dp))) then
                res%status = 2
                res%message = 'Regressors jointly collinear or numerically unidentified after absorption'
                return
            end if
        end if
        fit = ols(b,a)
        if (fit%status /= 0 .or. fit%rank /= p) then
            res%status = 2
            res%message = 'Rank-deficient or numerically singular design after transformation'
            return
        end if
        res%rank = p
        scales = xs(res%column_index)
        res%params = fit%params/scales
        bread = fit%normalized_cov_params
        res%ssr = fit%ssr
        res%scale = fit%ssr/real(df,dp)
        res%transformed_resid = fit%resid
        res%df_inference = df
        select case (res%model)
        case ('fixed')
            res%resid = fit%resid
            res%fittedvalues = y-res%resid
            res%absorbed_effect = res%fittedvalues-matmul(design(:,res%column_index),res%params)
        case ('between')
            res%fittedvalues = matmul(original_a,fit%params)
            res%resid = original_b-res%fittedvalues
        case default
            res%fittedvalues = matmul(design,res%params)
            res%resid = y-res%fittedvalues
        end select
        if (res%model == 'random') res%scale = res%variance_error
        if (res%model == 'pooled') then
            res%rsquared = fit%rsquared
        else if (res%model == 'between') then
            ! Weighted centered R^2 if the original between design includes a constant.
            if (.not.allocated(w)) w = spread(1.0_dp,1,m)
            denom = sum((original_b*w)**2)
            do j = 1,k
                if (original_a(1,j) == 0.0_dp) cycle
                if (all(original_a(:,j) == original_a(1,j))) then
                    ratio = sum(w**2*original_b)/sum(w**2)
                    denom = sum((w*(original_b-ratio))**2)
                    exit
                end if
            end do
            if (denom > 0.0_dp) res%rsquared = 1.0_dp-fit%ssr/denom
        else
            denom = sum(b*b)
            if (denom > 0.0_dp) res%rsquared = 1.0_dp-fit%ssr/denom
        end if

        scorefit = fit
        if (res%model == 'random') then
            ! GLS estimating-function contributions in original observation coordinates.
            scorefit%exog = z(:,2:) - means(g,2:) + means(g,2:)*spread(factors(g)**2,2,k)
            scorefit%resid = res%resid
            scorefit%ssr = sum(res%resid**2)
        end if
        select case (res%cov_type)
        case ('nonrobust')
            v = res%scale*bread
        case ('HC0','HC1')
            scores = scorefit%exog*spread(scorefit%resid,2,p)
            meat = matmul(transpose(scores),scores)
            v = matmul(bread,matmul(meat,bread))
            if (res%cov_type == 'HC1') v = v*real(m,dp)/real(df,dp)
        case ('cluster_entity','cluster_time')
            if (res%cov_type == 'cluster_entity') then
                cl = cov_cluster(scorefit,gi,corrected)
            else
                cl = cov_cluster(scorefit,ti,corrected)
            end if
            if (cl%status /= 0) then
                res%status = 4
                res%message = cl%message
                return
            end if
            v = cl%cov
            res%nclusters = cl%n_clusters
            res%df_inference = res%nclusters-1
            if (corrected) v = v*real(m-p,dp)/real(df,dp)
        case ('cluster_twoway')
            cl2 = cov_cluster_2groups(scorefit,gi,ti,corrected)
            if (cl2%status /= 0) then
                res%status = 4
                res%message = cl2%message
                return
            end if
            v = cl2%cov
            res%nclusters = min(cl2%n_group1,cl2%n_group2)
            res%df_inference = res%nclusters-1
            if (corrected) v = v*real(m-p,dp)/real(df,dp)
        end select
        do j = 1,p
            bread(:,j) = (bread(:,j)/scales)/scales(j)
            v(:,j) = (v(:,j)/scales)/scales(j)
        end do
        res%normalized_cov_params = 0.5_dp*(bread+transpose(bread))
        res%cov_params = 0.5_dp*(v+transpose(v))
        if (.not.all(ieee_is_finite(res%params)) .or. .not.all(ieee_is_finite(res%cov_params)) .or. &
            .not.all(ieee_is_finite(res%resid)) .or. .not.ieee_is_finite(res%scale)) then
            res%status = 2
            res%message = 'Nonfinite fitted result'
            return
        end if
        allocate(res%bse(p),res%tvalues(p),res%pvalues(p))
        res%bse = nan
        res%tvalues = nan
        res%pvalues = nan
        do j = 1,p
            if (res%cov_params(j,j) < 0.0_dp) cycle
            res%bse(j) = sqrt(res%cov_params(j,j))
            if (res%bse(j) <= 0.0_dp) cycle
            res%tvalues(j) = res%params(j)/res%bse(j)
            if (res%use_t) then
                res%pvalues(j) = 2.0_dp*t_sf(abs(res%tvalues(j)),real(res%df_inference,dp))
            else
                res%pvalues(j) = 2.0_dp*normal_sf(abs(res%tvalues(j)))
            end if
        end do
        res%status = 0
        res%message = 'OK'
        if (any([(res%cov_params(j,j)<0.0_dp,j=1,p)])) &
            res%message = 'OK; negative covariance diagonal: corresponding standard errors undefined'
    end function panel_regression_fit

    function panel_conf_int(self,alpha) result(ci)
        class(panel_regression_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        real(dp), allocatable :: ci(:,:)
        real(dp) :: a,q
        allocate(ci(0,2))
        if (self%status /= 0) return
        a = 0.05_dp
        if (present(alpha)) a = alpha
        if (.not.ieee_is_finite(a) .or. a <= 0.0_dp .or. a >= 1.0_dp) return
        if (self%use_t) then
            q = -t_ppf(a/2.0_dp,real(self%df_inference,dp))
        else
            q = -normal_ppf(a/2.0_dp)
        end if
        deallocate(ci)
        allocate(ci(size(self%params),2))
        ci(:,1) = self%params-q*self%bse
        ci(:,2) = self%params+q*self%bse
    end function panel_conf_int

    function active_columns(a,tol) result(idx)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: tol
        integer, allocatable :: idx(:)
        integer :: j
        idx = pack([(j,j=1,size(a,2))],maxval(abs(a),dim=1)>10.0_dp*tol)
    end function active_columns

    subroutine estimate_components(z,g,counts,yscale,tol,ve,vu,truncated,status)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in) :: g(:)
        integer, intent(in) :: counts(:)
        real(dp), intent(in) :: yscale
        real(dp), intent(in) :: tol
        real(dp), intent(out) :: ve
        real(dp), intent(out) :: vu
        logical, intent(out) :: truncated
        integer, intent(out) :: status
        type(regression_results) :: f,b
        real(dp), allocatable :: d(:,:), means(:,:)
        integer, allocatable :: ix(:)
        real(dp) :: trace_m,h,sse,trace_b
        integer :: n,ng,k,i,df
        status = 1
        truncated = .false.
        ve = 0.0_dp
        vu = 0.0_dp
        n = size(z,1)
        ng = size(counts)
        k = size(z,2)-1
        d = z
        call demean(d,g,counts)
        ix = active_columns(d(:,2:),tol)
        df = n-ng
        if (df < 1 .or. ng <= k) return
        if (size(ix) > 0) then
            ! The within residual is unique even if some combinations of
            ! regressors are time-invariant. Count the actual within rank.
            f = ols(d(:,1)*yscale,d(:,ix+1))
            if (f%status /= 0) return
            df = df-f%rank
            sse = f%ssr
        else
            sse = sum((d(:,1)*yscale)**2)
        end if
        if (df < 1) return
        vu = sse/real(df,dp)
        if (.not.ieee_is_finite(vu) .or. vu <= 0.0_dp) return
        call group_means(z,g,counts,means)
        b = ols(means(:,1)*yscale,means(:,2:))
        if (b%status /= 0 .or. b%rank /= k) return
        ! E[SSR_between] = sigma_u^2*(G-k) + sigma_e^2*tr(M_B diag(1/T_g)).
        trace_m = 0.0_dp
        do i = 1,ng
            h = dot_product(means(i,2:),matmul(b%normalized_cov_params,means(i,2:)))
            trace_m = trace_m+(1.0_dp-h)/real(counts(i),dp)
        end do
        trace_b = real(ng-k,dp)
        ve = (b%ssr-vu*trace_m)/trace_b
        if (.not.ieee_is_finite(ve)) return
        truncated = ve < 0.0_dp
        ve = max(0.0_dp,ve)
        status = 0
    end subroutine estimate_components

    subroutine group_means(z,g,counts,means)
        real(dp), intent(in) :: z(:,:)
        integer, intent(in) :: g(:)
        integer, intent(in) :: counts(:)
        real(dp), allocatable, intent(out) :: means(:,:)
        integer :: i,j
        allocate(means(size(counts),size(z,2)),source=0.0_dp)
        do j = 1,size(z,2)
            do i = 1,size(g)
                means(g(i),j) = means(g(i),j)+z(i,j)
            end do
            means(:,j) = means(:,j)/real(counts,dp)
        end do
    end subroutine group_means

    subroutine demean(z,g,counts)
        real(dp), intent(inout) :: z(:,:)
        integer, intent(in) :: g(:)
        integer, intent(in) :: counts(:)
        real(dp), allocatable :: means(:,:)
        call group_means(z,g,counts,means)
        z = z-means(g,:)
    end subroutine demean

    subroutine project_two(z,g,t,gcounts,tcounts,tol,lim,iterations,ok)
        real(dp), intent(inout) :: z(:,:)
        integer, intent(in) :: g(:)
        integer, intent(in) :: t(:)
        integer, intent(in) :: gcounts(:)
        integer, intent(in) :: tcounts(:)
        real(dp), intent(in) :: tol
        integer, intent(in) :: lim
        integer, intent(out) :: iterations
        logical, intent(out) :: ok
        real(dp), allocatable :: gm(:,:),tm(:,:)
        integer :: i
        ok = .false.
        do i = 1,lim
            call group_means(z,g,gcounts,gm)
            z = z-gm(g,:)
            call group_means(z,t,tcounts,tm)
            z = z-tm(t,:)
            iterations = i
            if (max(maxval(abs(gm)),maxval(abs(tm))) <= tol) then
                ok = .true.
                exit
            end if
        end do
    end subroutine project_two

    subroutine compact_groups(labels,g,unique,counts)
        integer, intent(in) :: labels(:)
        integer, allocatable, intent(out) :: g(:)
        integer, allocatable, intent(out) :: unique(:)
        integer, allocatable, intent(out) :: counts(:)
        integer, allocatable :: order(:),work(:),vals(:),cnt(:)
        integer :: i,n,ng
        n = size(labels)
        order = [(i,i=1,n)]
        allocate(work(n),vals(n),cnt(n),g(n))
        call merge_sort(order,work,labels,1,n)
        ng = 1
        vals(1) = labels(order(1))
        cnt(1) = 1
        g(order(1)) = 1
        do i = 2,n
            if (labels(order(i)) /= vals(ng)) then
                ng = ng+1
                vals(ng) = labels(order(i))
                cnt(ng) = 0
            end if
            cnt(ng) = cnt(ng)+1
            g(order(i)) = ng
        end do
        unique = vals(:ng)
        counts = cnt(:ng)
    end subroutine compact_groups

    recursive subroutine merge_sort(order,work,labels,l,r)
        integer, intent(inout) :: order(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: labels(:)
        integer, intent(in) :: l
        integer, intent(in) :: r
        integer :: m,i,j,k
        if (l >= r) return
        m = l+(r-l)/2
        call merge_sort(order,work,labels,l,m)
        call merge_sort(order,work,labels,m+1,r)
        i = l
        j = m+1
        do k = l,r
            if (i > m) then
                work(k) = order(j)
                j = j+1
            else if (j > r) then
                work(k) = order(i)
                i = i+1
            else if (labels(order(i)) <= labels(order(j))) then
                work(k) = order(i)
                i = i+1
            else
                work(k) = order(j)
                j = j+1
            end if
        end do
        order(l:r) = work(l:r)
    end subroutine merge_sort

    integer function connected_components(g,t,ng,nt) result(nc)
        integer, intent(in) :: g(:)
        integer, intent(in) :: t(:)
        integer, intent(in) :: ng
        integer, intent(in) :: nt
        integer, allocatable :: parent(:),sz(:)
        integer :: i,a,b
        parent = [(i,i=1,ng+nt)]
        allocate(sz(ng+nt),source=1)
        nc = ng+nt
        do i = 1,size(g)
            a = root(parent,g(i))
            b = root(parent,ng+t(i))
            if (a == b) cycle
            if (sz(a) < sz(b)) then
                parent(a) = b
                sz(b) = sz(b)+sz(a)
            else
                parent(b) = a
                sz(a) = sz(a)+sz(b)
            end if
            nc = nc-1
        end do
    end function connected_components

    integer function root(parent,i) result(r)
        integer, intent(inout) :: parent(:)
        integer, intent(in) :: i
        r = i
        do while (parent(r) /= r)
            parent(r) = parent(parent(r))
            r = parent(r)
        end do
    end function root

    function repanel_cov(groups,variances,status) result(omega)
        !! Dense additive random-intercept covariance. Variances, not SDs.
        real(dp), intent(in) :: variances(:)
        integer, intent(in) :: groups(:,:)
        integer, intent(out), optional :: status
        real(dp), allocatable :: omega(:,:)
        integer :: n,k,i,j,l
        n = size(groups,1)
        k = size(groups,2)
        allocate(omega(0,0))
        if (present(status)) status = 1
        if (n < 1 .or. size(variances) /= k+1) return
        if (.not.all(ieee_is_finite(variances)) .or. any(variances < 0.0_dp)) return
        if (variances(k+1) <= 0.0_dp) return
        if (.not.ieee_is_finite(sum(variances))) return
        deallocate(omega)
        allocate(omega(n,n),source=0.0_dp)
        do i = 1,n
            omega(i,i) = sum(variances)
            do j = 1,i-1
                do l = 1,k
                    if (groups(i,l) == groups(j,l)) omega(i,j) = omega(i,j)+variances(l)
                end do
                omega(j,i) = omega(i,j)
            end do
        end do
        if (present(status)) status = 0
    end function repanel_cov
end module statsmodels_panel_regression
