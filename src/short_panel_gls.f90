! SPDX-License-Identifier: MIT
! Short-panel feasible GLS with unrestricted common within-entity covariance.
! Motivated by statsmodels.sandbox.panel.panel_short.ShortPanelGLS and ShortPanelGLS2.
module statsmodels_short_panel_gls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_regression, only : add_constant
    use scifort_linalg_svd, only : svd
    use scifort_linalg, only : linalg_status_success
    use scifort_normal, only : normal_sf, normal_ppf
    use scifort_student_t, only : t_sf, t_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    public :: short_panel_gls_fit, short_panel_gls2_fit, short_panel_gls_results

    type :: short_panel_gls_results
        real(dp), allocatable :: params(:), normalized_cov_params(:,:), cov_params(:,:), bse(:), tvalues(:), pvalues(:)
        real(dp), allocatable :: fittedvalues(:), resid(:), whitened_resid(:), sigma_i(:,:), params_history(:,:)
        real(dp), allocatable :: loglike_history(:)
        integer, allocatable :: time_labels(:), entity_labels(:), pair_counts(:,:), row_index(:)
        integer :: nobs = 0, nentity = 0, ntime = 0, df_resid = 0, df_inference = 0, rank = 0, niter = 0, status = 1
        real(dp) :: ssr = 0.0_dp, scale = 0.0_dp, loglike = 0.0_dp, shrinkage = 0.0_dp, ridge = 0.0_dp
        real(dp) :: parameter_change = 0.0_dp, covariance_change = 0.0_dp
        logical :: converged = .false., covariance_estimated = .false., complete_pair_coverage = .false.
        logical :: balanced = .false., use_t = .true.
        character(len=16) :: cov_type = 'nonrobust'
        character(len=200) :: message = 'Not fitted'
    contains
        procedure :: conf_int => short_panel_conf_int
    end type short_panel_gls_results

    interface short_panel_gls2_fit
        module procedure short_panel_gls_fit
    end interface short_panel_gls2_fit
contains
    function short_panel_gls_fit(y,x,entity,time,sigma_i,maxiter,tolerance,shrinkage,ridge, &
                                 add_intercept,cov_type,cluster_correction,use_t) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: entity(:)
        integer, intent(in), optional :: time(:)
        real(dp), intent(in), optional :: sigma_i(:,:)
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tolerance
        real(dp), intent(in), optional :: shrinkage
        real(dp), intent(in), optional :: ridge
        logical, intent(in), optional :: add_intercept
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: cluster_correction
        logical, intent(in), optional :: use_t
        type(short_panel_gls_results) :: res
        real(dp), allocatable :: design(:,:), z(:,:), w(:,:), a(:,:), b(:), col_scale(:), &
            beta(:), previous_beta(:), bread(:,:), u(:,:), s(:), vt(:,:), err(:), &
            sigma(:,:), previous_sigma(:,:), next_sigma(:,:), l(:,:), sub_l(:,:), cross(:,:), mu(:), &
            score(:), meat(:,:), ph(:,:), lh(:)
        integer, allocatable :: order(:), work(:), times(:), torder(:), tmap(:), labels(:), &
            starts(:), time_labels(:), idx(:), zero(:)
        integer :: n,p,ng,nt,mi,iteration,i,j,h,g,lo,hi,m,st
        real(dp) :: tol, nan, ld, ss, yscale, d, fac, vscale, delta_p, delta_s, se, em_scale
        logical :: corrected, ok, intercept

        n = size(y)
        res%nobs = n
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        res%ssr = nan
        res%scale = nan
        res%loglike = nan
        res%parameter_change = nan
        res%covariance_change = nan
        if (n < 2 .or. size(x,1) /= n .or. size(entity) /= n) then
            res%message = 'Expected conformable y, x and entity with n>=2'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) then
            res%message = 'Nonfinite observations'
            return
        end if
        mi = 2
        if (present(maxiter)) mi = maxiter
        tol = 1.0e-8_dp
        if (present(tolerance)) tol = tolerance
        if (present(shrinkage)) res%shrinkage = shrinkage
        if (present(ridge)) res%ridge = ridge
        if (.not.all(ieee_is_finite([tol,res%shrinkage,res%ridge]))) then
            res%message = 'Nonfinite iteration or regularization option'
            return
        end if
        if (mi < 1 .or. mi > 10000 .or. tol < 0.0_dp .or. res%shrinkage < 0.0_dp .or. &
            res%shrinkage > 1.0_dp .or. res%ridge < 0.0_dp) then
            res%message = 'Invalid iteration or regularization option'
            return
        end if
        if (present(cov_type)) then
            select case (cov_type)
            case ('nonrobust','HC0','HC1','cluster')
                res%cov_type = cov_type
            case ('cluster_entity')
                res%cov_type = 'cluster'
            case default
                res%message = 'Unknown covariance estimator'
                return
            end select
        end if
        res%use_t = res%cov_type == 'nonrobust' .or. res%cov_type == 'cluster'
        if (present(use_t)) res%use_t = use_t
        corrected = .true.
        if (present(cluster_correction)) corrected = cluster_correction
        intercept = .false.
        if (present(add_intercept)) intercept = add_intercept
        if (intercept) then
            design = add_constant(x)
        else
            design = x
        end if
        p = size(design,2)
        if (p < 1 .or. p >= n) then
            res%message = 'Need at least one regressor and positive residual degrees of freedom'
            return
        end if
        res%df_resid = n-p
        res%df_inference = n-p
        allocate(order(n),work(n),times(n),torder(n),tmap(n),labels(n),starts(n+1),time_labels(n),zero(n))
        order = [(i,i=1,n)]
        times = order
        if (present(time)) then
            if (size(time) /= n) then
                res%message = 'Time labels must have one entry per observation'
                return
            end if
            times = time
        end if
        call sort_indices(order,work,entity,times,1,n)
        ng = 0
        do i = 1,n
            h = order(i)
            ok = i == 1
            if (i > 1) ok = entity(h) /= entity(order(i-1))
            if (ok) then
                ng = ng+1
                starts(ng) = i
                labels(ng) = entity(h)
            else if (present(time)) then
                if (times(h) == times(order(i-1))) then
                    res%message = 'Duplicate time labels within an entity'
                    return
                end if
            end if
            if (.not.present(time)) times(h) = i-starts(ng)+1
        end do
        starts(ng+1) = n+1
        res%nentity = ng
        res%entity_labels = labels(:ng)
        res%row_index = order
        if (res%cov_type == 'cluster') then
            if (ng < 2) then
                res%message = 'Cluster covariance requires at least two entities'
                return
            end if
            res%df_inference = ng-1
        end if
        zero = 0
        torder = [(i,i=1,n)]
        call sort_indices(torder,work,zero,times,1,n)
        nt = 0
        do i = 1,n
            h = torder(i)
            ok = i == 1
            if (i > 1) ok = times(h) /= times(torder(i-1))
            if (ok) then
                nt = nt+1
                time_labels(nt) = times(h)
            end if
            tmap(h) = nt
        end do
        res%ntime = nt
        res%time_labels = time_labels(:nt)
        res%balanced = all(starts(2:ng+1)-starts(:ng) == nt)
        allocate(res%pair_counts(nt,nt),sigma(nt,nt),previous_sigma(nt,nt),next_sigma(nt,nt),l(nt,nt))
        res%pair_counts = 0
        do g = 1,ng
            idx = tmap(order(starts(g):starts(g+1)-1))
            do j = 1,size(idx)
                do i = 1,size(idx)
                    res%pair_counts(idx(i),idx(j)) = res%pair_counts(idx(i),idx(j))+1
                end do
            end do
        end do
        res%complete_pair_coverage = all(res%pair_counts > 0)
        sigma = 0.0_dp
        do i = 1,nt
            sigma(i,i) = 1.0_dp
        end do
        if (present(sigma_i)) then
            if (size(sigma_i,1) /= nt .or. size(sigma_i,2) /= nt) then
                res%message = 'sigma_i must be ntime by ntime, in sorted time-label order'
                return
            end if
            if (.not.all(ieee_is_finite(sigma_i))) then
                res%message = 'Nonfinite initial covariance'
                return
            end if
            vscale = maxval(abs(sigma_i))
            if (maxval(abs(sigma_i-transpose(sigma_i))) > 1.0e-12_dp*vscale) then
                res%message = 'Initial covariance must be symmetric'
                return
            end if
            sigma = 0.5_dp*sigma_i+0.5_dp*transpose(sigma_i)
        end if
        allocate(z(n,p+1),w(n,p+1),a(n,p),b(n),col_scale(p),beta(p),previous_beta(p), &
                 bread(p,p),err(n),meat(p,p),score(p),ph(p,mi),lh(mi),u(n,p),s(p),vt(p,p))
        z(:,1) = y(order)
        z(:,2:) = design(order,:)
        do iteration = 1,mi
            call cholesky(sigma,l,ok)
            if (.not.ok) then
                res%message = 'Non-positive-definite or numerically singular within covariance; try shrinkage or ridge'
                return
            end if
            ld = 0.0_dp
            do g = 1,ng
                lo = starts(g)
                hi = starts(g+1)-1
                m = hi-lo+1
                idx = tmap(order(lo:hi))
                if (m == nt) then
                    sub_l = l
                else
                    if (allocated(sub_l)) deallocate(sub_l)
                    allocate(sub_l(m,m))
                    call cholesky(sigma(idx,idx),sub_l,ok)
                    if (.not.ok) then
                        res%message = 'Non-positive-definite observed covariance block'
                        return
                    end if
                end if
                w(lo:hi,:) = z(lo:hi,:)
                call forward_solve(sub_l,w(lo:hi,:))
                do i = 1,m
                    ld = ld+log(sub_l(i,i))
                end do
            end do
            if (.not.all(ieee_is_finite(w))) then
                res%message = 'Nonfinite whitened data'
                return
            end if
            col_scale = maxval(abs(w(:,2:)),dim=1)
            if (any(col_scale <= 0.0_dp)) then
                res%message = 'Rank-deficient design'
                return
            end if
            yscale = maxval(abs(w(:,1)))
            if (yscale == 0.0_dp) yscale = 1.0_dp
            do j = 1,p
                a(:,j) = w(:,j+1)/col_scale(j)
            end do
            b = w(:,1)/yscale
            call svd(a,u,s,vt,st)
            if (st /= linalg_status_success) then
                res%message = 'SVD did not converge'
                return
            end if
            res%rank = count(s > s(1)*epsilon(1.0_dp)*real(max(n,p),dp)*16.0_dp)
            if (res%rank /= p) then
                res%message = 'Rank-deficient design'
                return
            end if
            beta = 0.0_dp
            bread = 0.0_dp
            do j = 1,p
                beta = beta+vt(j,:)*dot_product(u(:,j),b)/s(j)
                do i = 1,p
                    bread(:,i) = bread(:,i)+(vt(j,:)/s(j))*(vt(j,i)/s(j))
                end do
            end do
            beta = (beta/col_scale)*yscale
            do j = 1,p
                bread(:,j) = (bread(:,j)/col_scale)/col_scale(j)
            end do
            err = w(:,1)-matmul(w(:,2:),beta)
            ss = sum(err**2)
            if (.not.all(ieee_is_finite(beta)) .or. .not.all(ieee_is_finite(bread)) .or. &
                .not.ieee_is_finite(ss)) then
                res%message = 'Nonfinite GLS solution'
                return
            end if
            ph(:,iteration) = beta
            lh(iteration) = ieee_value(0.0_dp,ieee_positive_inf)
            if (ss > 0.0_dp) lh(iteration) = -ld-real(n,dp)/2.0_dp*(log(2.0_dp*pi)+log(ss/real(n,dp))+1.0_dp)
            res%niter = iteration
            if (iteration > 1) then
                delta_p = maxval(abs(beta-previous_beta))/max(1.0_dp,maxval(abs(beta)),maxval(abs(previous_beta)))
                delta_s = maxval(abs(sigma-previous_sigma))/max(tiny(1.0_dp),maxval(abs(sigma)),maxval(abs(previous_sigma)))
                res%parameter_change = delta_p
                res%covariance_change = delta_s
                if (tol > 0.0_dp .and. max(delta_p,delta_s) <= tol) then
                    res%converged = .true.
                    exit
                end if
            end if
            if (iteration == mi) exit
            ! Balanced: exact observed residual second moment. Unbalanced: Gaussian EM conditional second moment.
            next_sigma = 0.0_dp
            ! With an implicit identity start, use the pooled ML residual variance
            ! for the first missing-data conditional covariance (response-unit invariant).
            em_scale = 1.0_dp
            if (iteration == 1 .and. .not.present(sigma_i) .and. .not.res%balanced) &
                em_scale = ss/real(n,dp)
            do g = 1,ng
                lo = starts(g)
                hi = starts(g+1)-1
                m = hi-lo+1
                idx = tmap(order(lo:hi))
                if (m == nt) then
                    mu = z(lo:hi,1)-matmul(z(lo:hi,2:),beta)
                else
                    if (allocated(sub_l)) deallocate(sub_l)
                    allocate(sub_l(m,m))
                    call cholesky(sigma(idx,idx),sub_l,ok)
                    if (.not.ok) then
                        res%message = 'Invalid covariance block during EM update'
                        return
                    end if
                    cross = sigma(idx,:)
                    call forward_solve(sub_l,cross)
                    mu = matmul(transpose(cross),err(lo:hi))
                    ! The conditional covariance vanishes exactly in observed rows/columns.
                    do j = 1,nt
                        if (any(idx == j)) cycle
                        do i = 1,nt
                            if (any(idx == i)) cycle
                            next_sigma(i,j) = next_sigma(i,j)+em_scale* &
                                (sigma(i,j)-dot_product(cross(:,i),cross(:,j)))
                        end do
                    end do
                    mu(idx) = z(lo:hi,1)-matmul(z(lo:hi,2:),beta)
                end if
                do j = 1,nt
                    next_sigma(:,j) = next_sigma(:,j)+mu*mu(j)
                end do
            end do
            next_sigma = next_sigma/real(ng,dp)
            next_sigma = 0.5_dp*next_sigma+0.5_dp*transpose(next_sigma)
            d = 0.0_dp
            do i = 1,nt
                d = d+next_sigma(i,i)/real(nt,dp)
            end do
            if (.not.ieee_is_finite(d) .or. d <= 0.0_dp .or. .not.all(ieee_is_finite(next_sigma))) then
                res%message = 'Invalid estimated within covariance'
                return
            end if
            next_sigma = (1.0_dp-res%shrinkage)*next_sigma
            do i = 1,nt
                next_sigma(i,i) = next_sigma(i,i)+(res%shrinkage+res%ridge)*d
            end do
            previous_beta = beta
            previous_sigma = sigma*em_scale
            sigma = next_sigma
        end do
        res%covariance_estimated = res%niter > 1
        if (mi == 1) res%converged = .true.
        res%sigma_i = sigma
        res%params = beta
        res%params_history = ph(:,:res%niter)
        res%loglike_history = lh(:res%niter)
        res%ssr = ss
        res%scale = ss/real(res%df_resid,dp)
        res%loglike = lh(res%niter)
        res%normalized_cov_params = bread
        res%fittedvalues = matmul(design,beta)
        res%resid = y-res%fittedvalues
        allocate(res%whitened_resid(n))
        res%whitened_resid(order) = err
        select case (res%cov_type)
        case ('nonrobust')
            res%cov_params = bread*res%scale
        case ('HC0','HC1','cluster')
            meat = 0.0_dp
            if (res%cov_type == 'cluster') then
                do g = 1,ng
                    lo = starts(g)
                    hi = starts(g+1)-1
                    score = matmul(transpose(w(lo:hi,2:)),err(lo:hi))
                    do j = 1,p
                        meat(:,j) = meat(:,j)+score*score(j)
                    end do
                end do
            else
                do i = 1,n
                    score = w(i,2:)*err(i)
                    do j = 1,p
                        meat(:,j) = meat(:,j)+score*score(j)
                    end do
                end do
            end if
            fac = 1.0_dp
            if (res%cov_type == 'HC1') fac = real(n,dp)/real(n-p,dp)
            if (res%cov_type == 'cluster' .and. corrected) fac = real(ng,dp)/real(ng-1,dp)*real(n-1,dp)/real(n-p,dp)
            res%cov_params = matmul(bread,matmul(meat,bread))*fac
        end select
        res%cov_params = 0.5_dp*res%cov_params+0.5_dp*transpose(res%cov_params)
        if (.not.all(ieee_is_finite(res%cov_params))) then
            res%message = 'Nonfinite parameter covariance'
            return
        end if
        allocate(res%bse(p),res%tvalues(p),res%pvalues(p))
        res%bse = nan
        res%tvalues = nan
        res%pvalues = nan
        do i = 1,p
            if (res%cov_params(i,i) < 0.0_dp) cycle
            se = sqrt(res%cov_params(i,i))
            res%bse(i) = se
            if (se == 0.0_dp) cycle
            res%tvalues(i) = beta(i)/se
            if (res%use_t) then
                res%pvalues(i) = 2.0_dp*t_sf(abs(res%tvalues(i)),real(res%df_inference,dp))
            else
                res%pvalues(i) = 2.0_dp*normal_sf(abs(res%tvalues(i)))
            end if
        end do
        res%status = 0
        res%message = 'Success'
        if (mi > 1 .and. tol > 0.0_dp .and. .not.res%converged) res%message = 'Iteration budget reached'
        if (mi > 1 .and. tol == 0.0_dp) res%message = 'Requested number of fits completed'
        if (res%covariance_estimated .and. .not.res%complete_pair_coverage) &
            res%message = trim(res%message)//'; some time pairs never observed together'
    end function short_panel_gls_fit

    subroutine cholesky(a,l,ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(out) :: l(:,:)
        logical, intent(out) :: ok
        real(dp) :: d, scale
        integer :: i,j,n
        n = size(a,1)
        l = 0.0_dp
        ok = .false.
        if (.not.all(ieee_is_finite(a))) return
        scale = maxval(abs(a))
        if (scale <= 0.0_dp) return
        do j = 1,n
            d = a(j,j)/scale-dot_product(l(j,:j-1),l(j,:j-1))
            if (d <= 16.0_dp*epsilon(1.0_dp) .or. .not.ieee_is_finite(d)) return
            l(j,j) = sqrt(d)
            do i = j+1,n
                l(i,j) = (a(i,j)/scale-dot_product(l(i,:j-1),l(j,:j-1)))/l(j,j)
            end do
        end do
        l = l*sqrt(scale)
        ok = all(ieee_is_finite(l))
    end subroutine cholesky

    subroutine forward_solve(l,b)
        real(dp), intent(in) :: l(:,:)
        real(dp), intent(inout) :: b(:,:)
        integer :: i,j
        do j = 1,size(b,2)
            do i = 1,size(b,1)
                b(i,j) = (b(i,j)-dot_product(l(i,:i-1),b(:i-1,j)))/l(i,i)
            end do
        end do
    end subroutine forward_solve

    recursive subroutine sort_indices(order,work,entity,time,left,right)
        integer, intent(inout) :: order(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: entity(:)
        integer, intent(in) :: time(:)
        integer, intent(in) :: left
        integer, intent(in) :: right
        integer :: mid,i,j,k,a,b
        logical :: take_left
        if (left >= right) return
        mid = left+(right-left)/2
        call sort_indices(order,work,entity,time,left,mid)
        call sort_indices(order,work,entity,time,mid+1,right)
        i = left
        j = mid+1
        do k = left,right
            if (i > mid) then
                take_left = .false.
            else if (j > right) then
                take_left = .true.
            else
                a = order(i)
                b = order(j)
                take_left = entity(a) < entity(b) .or. (entity(a) == entity(b) .and. time(a) <= time(b))
            end if
            if (take_left) then
                work(k) = order(i)
                i = i+1
            else
                work(k) = order(j)
                j = j+1
            end if
        end do
        order(left:right) = work(left:right)
    end subroutine sort_indices
    function short_panel_conf_int(self,alpha) result(ci)
        class(short_panel_gls_results), intent(in) :: self
        real(dp), intent(in), optional :: alpha
        real(dp), allocatable :: ci(:,:)
        real(dp) :: a,q
        if (.not.allocated(self%params) .or. .not.allocated(self%bse)) then
            allocate(ci(0,2))
            return
        end if
        allocate(ci(size(self%params),2))
        a = 0.05_dp
        if (present(alpha)) a = alpha
        if (.not.ieee_is_finite(a) .or. a <= 0.0_dp .or. a >= 1.0_dp) then
            ci = ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        if (self%use_t) then
            q = -t_ppf(a/2.0_dp,real(self%df_inference,dp))
        else
            q = -normal_ppf(a/2.0_dp)
        end if
        ci(:,1) = self%params-q*self%bse
        ci(:,2) = self%params+q*self%bse
    end function short_panel_conf_int
end module statsmodels_short_panel_gls
