! SPDX-License-Identifier: MIT
! Panel AR(1) regression, motivated by statsmodels.sandbox.regression.ar_panel.PanelAR1.
module statsmodels_panel_ar1
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : add_constant
    use scifort_linalg_svd, only : svd
    use scifort_linalg, only : linalg_status_success
    use scifort_normal, only : normal_sf, normal_ppf
    use scifort_student_t, only : t_sf, t_ppf
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp), bad = huge(1.0_dp)
    public :: panel_ar1_fit, panel_ar1_results
    type :: panel_ar1_results
        real(dp), allocatable :: params(:), cov_params(:,:), normalized_cov_params(:,:), bse(:), tvalues(:), pvalues(:)
        real(dp), allocatable :: resid(:), fittedvalues(:), transformed_resid(:), entity_effects(:)
        integer, allocatable :: entity_labels(:), column_index(:), absorbed_columns(:), row_index(:)
        integer :: nobs = 0, nobs_fit = 0, nentity = 0, nclusters = 0, rank = 0, rank_effects = 0
        integer :: df_resid = 0, df_inference = 0, evaluations = 0, status = 1
        real(dp) :: rho = 0.0_dp, ssr = 0.0_dp, scale = 0.0_dp, loglike = 0.0_dp, criterion = 0.0_dp
        logical :: fixed_effects = .false., use_t = .true., rho_estimated = .true., boundary = .false.
        character(len=20) :: method = 'prais-winsten', cov_type = 'nonrobust'
        character(len=8) :: objective = 'ml'
        character(len=200) :: message = 'Not fitted'
    contains
        procedure :: conf_int => panel_ar1_conf_int
    end type panel_ar1_results
contains
    function panel_ar1_fit(y,x,entity,time,method,objective,rho,fixed_effects,add_intercept,cov_type, &
                           cluster_correction,use_t,rho_bounds,grid_size,tolerance) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: entity(:)
        integer, intent(in), optional :: time(:)
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: objective
        real(dp), intent(in), optional :: rho
        logical, intent(in), optional :: fixed_effects
        logical, intent(in), optional :: add_intercept
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: cluster_correction
        logical, intent(in), optional :: use_t
        real(dp), intent(in), optional :: rho_bounds(2)
        integer, intent(in), optional :: grid_size
        real(dp), intent(in), optional :: tolerance
        type(panel_ar1_results) :: res
        real(dp), allocatable :: design(:,:), z(:,:), scales(:), a(:,:), b(:), weights(:), &
            offsets(:,:), norms(:), beta(:), bread(:,:), u(:,:), s(:), vt(:,:), err(:), v(:,:), &
            scores(:,:), grid(:), values(:), effects(:), transformed(:,:)
        integer, allocatable :: order(:), work(:), times(:), group(:), labels(:), counts(:), &
            rows(:), prev(:), g(:), cols(:)
        integer(int64), allocatable :: gaps(:)
        integer :: n,k,p,ng,m,i,j,h,l,ngrid,df,st,rank_effects,active_groups,first,idx
        real(dp) :: nan,yscale,lo,hi,tol,best,best_r,val,ss,ld,fac,se
        logical :: intercept,corrected,stationary,ok

        n = size(y)
        res%nobs = n
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        res%ssr = nan
        res%scale = nan
        res%loglike = nan
        res%criterion = nan
        if (n < 2 .or. size(x,1) /= n .or. size(entity) /= n) then
            res%message = 'Expected conformable y, X and entity with n>=2'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) then
            res%message = 'Nonfinite observations'
            return
        end if
        if (present(method)) then
            select case (method)
            case ('prais-winsten','stationary')
                res%method = 'prais-winsten'
            case ('cochrane-orcutt','conditional')
                res%method = 'cochrane-orcutt'
                res%objective = 'ssr'
            case default
                res%message = 'Unknown AR(1) transformation method'
                return
            end select
        end if
        stationary = res%method == 'prais-winsten'
        if (present(objective)) then
            select case (objective)
            case ('ml','ssr')
                res%objective = objective
            case default
                res%message = 'objective must be ml or ssr'
                return
            end select
        end if
        if (present(fixed_effects)) res%fixed_effects = fixed_effects
        if (present(cov_type)) then
            select case (cov_type)
            case ('nonrobust','HC0','HC1','cluster')
                res%cov_type = cov_type
            case ('cluster_entity')
                res%cov_type = 'cluster'
            case default
                res%message = 'Unknown covariance type'
                return
            end select
        end if
        res%use_t = res%cov_type == 'nonrobust' .or. res%cov_type == 'cluster'
        if (present(use_t)) res%use_t = use_t
        corrected = .true.
        if (present(cluster_correction)) corrected = cluster_correction
        intercept = .false.
        if (present(add_intercept)) intercept = add_intercept
        res%rho_estimated = .not.present(rho)
        lo = -0.99_dp
        hi = 0.99_dp
        if (present(rho_bounds)) then
            lo = rho_bounds(1)
            hi = rho_bounds(2)
        end if
        if (.not.ieee_is_finite(lo) .or. .not.ieee_is_finite(hi)) return
        if (lo <= -1.0_dp .or. hi >= 1.0_dp .or. lo >= hi) then
            res%message = 'Require -1 < lower rho bound < upper rho bound < 1'
            return
        end if
        if (present(rho)) then
            if (.not.ieee_is_finite(rho)) return
            if (abs(rho) >= 1.0_dp) then
                res%message = 'Known rho must have absolute value below one'
                return
            end if
        end if
        ngrid = 41
        if (present(grid_size)) ngrid = grid_size
        tol = 1.0e-9_dp
        if (present(tolerance)) tol = tolerance
        if (.not.ieee_is_finite(tol)) return
        if (ngrid < 3 .or. ngrid > 10001 .or. tol <= 0.0_dp .or. tol >= 0.1_dp) then
            res%message = 'Invalid profile search grid or tolerance'
            return
        end if
        allocate(order(n),work(n),times(n),group(n),labels(n),counts(n),rows(n),prev(n),g(n),gaps(n))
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
        m = 0
        counts = 0
        first = 0
        do i = 1,n
            idx = order(i)
            if (i == 1) then
                first = 1
            else if (entity(idx) /= entity(order(i-1))) then
                first = i
            end if
            if (first == i) then
                ng = ng+1
                labels(ng) = entity(idx)
            end if
            group(idx) = ng
            if (first == i .and. .not.stationary) cycle
            m = m+1
            rows(m) = idx
            g(m) = ng
            counts(ng) = counts(ng)+1
            prev(m) = 0
            gaps(m) = 0_int64
            if (first /= i) then
                prev(m) = order(i-1)
                gaps(m) = 1_int64
                if (present(time)) gaps(m) = int(times(idx),int64)-int(times(prev(m)),int64)
                if (gaps(m) <= 0_int64) then
                    res%message = 'Duplicate entity/time observations are not allowed'
                    return
                end if
            end if
        end do
        res%nentity = ng
        res%nobs_fit = m
        res%entity_labels = labels(:ng)
        res%row_index = rows(:m)
        active_groups = count(counts(:ng)>0)
        res%nclusters = active_groups
        rank_effects = 0
        if (res%fixed_effects) rank_effects = active_groups
        res%rank_effects = rank_effects
        if (m < 2) then
            res%message = 'Too few transformed observations'
            return
        end if
        if (res%rho_estimated .and. all(prev(:m) == 0)) then
            res%status = 2
            res%message = 'No within-entity transitions to identify rho'
            return
        end if
        if (res%cov_type == 'cluster' .and. active_groups < 2) then
            res%message = 'Cluster inference needs at least two contributing entities'
            return
        end if
        if (intercept) then
            design = add_constant(x)
        else
            design = x
        end if
        k = size(design,2)
        allocate(scales(k),z(n,k+1),cols(k),transformed(m,k+1),weights(m),offsets(ng,k+1),norms(ng))
        yscale = maxval(abs(y))
        if (yscale == 0.0_dp) yscale = 1.0_dp
        z(:,1) = y/yscale
        do j = 1,k
            scales(j) = maxval(abs(design(:,j)))
            if (scales(j) == 0.0_dp) scales(j) = 1.0_dp
            z(:,j+1) = design(:,j)/scales(j)
        end do
        ! For conditional estimation the first row is omitted; identify absorptions using
        ! within-entity variation in ALL original rows of contributing groups,
        ! not just rho=0 (a first-row-only regressor may be identified at rho/=0).
        p = 0
        do j = 1,k
            ok = .true.
            if (res%fixed_effects) then
                ok = .false.
                first = 1
                do i = 2,n
                    if (group(order(i)) /= group(order(first))) first = i
                    if (counts(group(order(i))) == 0) cycle
                    if (abs(z(order(i),j+1)-z(order(first),j+1)) > 1.0e-12_dp) ok = .true.
                end do
            end if
            if (ok) then
                p = p+1
                cols(p) = j
            end if
        end do
        res%column_index = cols(:p)
        res%absorbed_columns = pack([(j,j=1,k)],[(.not.any(cols(:p)==j),j=1,k)])
        res%rank = p
        df = m-rank_effects-p
        res%df_resid = df
        res%df_inference = df
        if (res%cov_type == 'cluster') res%df_inference = active_groups-1
        if (df < 1 .or. (p == 0 .and. .not.res%fixed_effects)) then
            res%status = 2
            res%message = 'No regressors or insufficient residual degrees of freedom'
            return
        end if
        allocate(a(m,p),b(m),beta(p),bread(p,p),err(m),effects(ng))
        if (p > 0) allocate(u(m,p),s(p),vt(p,p))
        if (present(rho)) then
            best_r = rho
            best = profile(best_r)
        else
            allocate(grid(ngrid),values(ngrid))
            best = bad
            best_r = lo
            do i = 1,ngrid
                grid(i) = lo+(hi-lo)*real(i-1,dp)/real(ngrid-1,dp)
                values(i) = profile(grid(i))
                call consider(grid(i),values(i))
            end do
            if (all(values < bad)) then
                fac = max(abs(maxval(values)),abs(minval(values)),tiny(1.0_dp))
                if (res%objective == 'ml') fac = max(1.0_dp,fac)
                if (maxval(values)-minval(values) <= 256.0_dp*epsilon(1.0_dp)*fac) then
                    res%status = 2
                    res%message = 'Numerically flat profile; rho is not identified on the search grid'
                    return
                end if
            end if
            do i = 1,ngrid
                l = max(1,i-1)
                h = min(ngrid,i+1)
                if (values(i) == bad) cycle
                if (values(i) > values(l) .or. values(i) > values(h)) cycle
                ! Avoid refining a completely flat plateau.
                if (values(l) == values(i) .and. values(h) == values(i)) cycle
                call refine(grid(l),grid(h))
            end do
            res%boundary = abs(best_r-lo) <= 2.0_dp*tol .or. abs(best_r-hi) <= 2.0_dp*tol
        end if
        if (best == bad) then
            res%status = 2
            res%message = 'No full-rank feasible AR(1) profile fit'
            return
        end if
        val = profile(best_r)
        if (val == bad) then
            res%status = 2
            res%message = 'Final profile evaluation failed'
            return
        end if
        res%rho = best_r
        res%params = beta*yscale/scales(cols(:p))
        res%ssr = ss*yscale**2
        res%scale = res%ssr/real(df,dp)
        res%loglike = ld-0.5_dp*real(m,dp)*(log(2.0_dp*pi)+1.0_dp+log(ss/real(m,dp))+2.0_dp*log(yscale))
        res%criterion = res%ssr
        if (res%objective == 'ml') res%criterion = -res%loglike
        res%transformed_resid = err*yscale
        res%fittedvalues = matmul(z(:,cols(:p)+1),beta)*yscale
        if (res%fixed_effects) then
            res%entity_effects = effects*yscale
            where (counts(:ng) == 0) res%entity_effects = nan
            res%fittedvalues = res%fittedvalues+res%entity_effects(group)
        else
            allocate(res%entity_effects(0))
        end if
        res%resid = y-res%fittedvalues
        allocate(v(p,p))
        select case (res%cov_type)
        case ('nonrobust')
            v = bread*res%scale
        case ('HC0','HC1')
            scores = a*spread(res%transformed_resid,2,p)
            v = matmul(bread,matmul(matmul(transpose(scores),scores),bread))
            if (res%cov_type == 'HC1') v = v*real(m,dp)/real(df,dp)
        case ('cluster')
            allocate(scores(ng,p))
            scores = 0.0_dp
            do i = 1,m
                scores(g(i),:) = scores(g(i),:)+a(i,:)*res%transformed_resid(i)
            end do
            v = matmul(bread,matmul(matmul(transpose(scores),scores),bread))
            if (corrected) then
                fac = real(active_groups,dp)/real(active_groups-1,dp)*real(m-1,dp)/real(df,dp)
                v = v*fac
            end if
        end select
        do j = 1,p
            do i = 1,p
                v(i,j) = v(i,j)/scales(cols(i))/scales(cols(j))
                bread(i,j) = bread(i,j)/scales(cols(i))/scales(cols(j))
            end do
        end do
        res%normalized_cov_params = bread
        res%cov_params = 0.5_dp*(v+transpose(v))
        allocate(res%bse(p),res%tvalues(p),res%pvalues(p))
        do j = 1,p
            se = sqrt(max(0.0_dp,v(j,j)))
            res%bse(j) = se
            res%tvalues(j) = nan
            res%pvalues(j) = nan
            if (se <= 0.0_dp) cycle
            res%tvalues(j) = res%params(j)/se
            if (res%use_t) then
                res%pvalues(j) = 2.0_dp*t_sf(abs(res%tvalues(j)),real(res%df_inference,dp))
            else
                res%pvalues(j) = 2.0_dp*normal_sf(abs(res%tvalues(j)))
            end if
        end do
        res%status = 0
        res%message = 'OK'
        if (res%boundary) res%message = 'OK; rho estimate at search boundary'
    contains
        function profile(rho_trial) result(f)
            real(dp), intent(in) :: rho_trial
            real(dp) :: f,q,w,dummy,base
            integer :: ii,jj,gg
            res%evaluations = res%evaluations+1
            f = bad
            ld = 0.0_dp
            base = (1.0_dp-rho_trial)*(1.0_dp+rho_trial)
            if (base <= 0.0_dp) return
            offsets = 0.0_dp
            norms = 0.0_dp
            do ii = 1,m
                if (prev(ii) == 0) then
                    w = sqrt(base)
                    transformed(ii,:) = w*z(rows(ii),:)
                    dummy = w
                else
                    q = rho_trial**gaps(ii)
                    w = sqrt(base/((1.0_dp-q)*(1.0_dp+q)))
                    transformed(ii,:) = w*(z(rows(ii),:)-q*z(prev(ii),:))
                    dummy = w*(1.0_dp-q)
                end if
                weights(ii) = dummy
                ld = ld+log(w)
                if (res%fixed_effects) then
                    gg = g(ii)
                    offsets(gg,:) = offsets(gg,:)+dummy*transformed(ii,:)
                    norms(gg) = norms(gg)+dummy**2
                end if
            end do
            if (res%fixed_effects) then
                do gg = 1,ng
                    if (norms(gg) > 0.0_dp) offsets(gg,:) = offsets(gg,:)/norms(gg)
                end do
                do ii = 1,m
                    transformed(ii,:) = transformed(ii,:)-weights(ii)*offsets(g(ii),:)
                end do
            end if
            a = transformed(:,cols(:p)+1)
            b = transformed(:,1)
            beta = 0.0_dp
            bread = 0.0_dp
            if (p > 0) then
                call svd(a,u,s,vt,st)
                if (st /= linalg_status_success) return
                if (s(p) <= max(1.0_dp,s(1))*epsilon(1.0_dp)*real(max(m,p),dp)*16.0_dp) return
                do jj = 1,p
                    beta = beta+vt(jj,:)*dot_product(u(:,jj),b)/s(jj)
                    do ii = 1,p
                        bread(:,ii) = bread(:,ii)+vt(jj,:)*vt(jj,ii)/s(jj)**2
                    end do
                end do
            end if
            err = b-matmul(a,beta)
            ss = sum(err**2)
            if (.not.ieee_is_finite(ss) .or. ss <= tiny(1.0_dp)) return
            effects = offsets(:,1)-matmul(offsets(:,cols(:p)+1),beta)
            f = ss
            if (res%objective == 'ml') f = log(ss/real(m,dp))-2.0_dp*ld/real(m,dp)
            if (.not.ieee_is_finite(f)) f = bad
        end function profile

        subroutine consider(rho_trial,f)
            real(dp), intent(in) :: rho_trial
            real(dp), intent(in) :: f
            if (f < best) then
                best = f
                best_r = rho_trial
            end if
        end subroutine consider

        subroutine refine(left,right)
            real(dp), intent(in) :: left
            real(dp), intent(in) :: right
            real(dp), parameter :: ratio = (sqrt(5.0_dp)-1.0_dp)/2.0_dp
            real(dp) :: aa,bb,c,d,fc,fd
            integer :: ii
            aa = left
            bb = right
            c = bb-ratio*(bb-aa)
            d = aa+ratio*(bb-aa)
            fc = profile(c)
            fd = profile(d)
            call consider(c,fc)
            call consider(d,fd)
            do ii = 1,200
                if (bb-aa <= max(tol,8.0_dp*epsilon(1.0_dp))) exit
                if (fc <= fd) then
                    bb = d
                    d = c
                    fd = fc
                    c = bb-ratio*(bb-aa)
                    fc = profile(c)
                    call consider(c,fc)
                else
                    aa = c
                    c = d
                    fc = fd
                    d = aa+ratio*(bb-aa)
                    fd = profile(d)
                    call consider(d,fd)
                end if
            end do
        end subroutine refine
    end function panel_ar1_fit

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

    function panel_ar1_conf_int(self,alpha) result(ci)
        class(panel_ar1_results), intent(in) :: self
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
    end function panel_ar1_conf_int
end module statsmodels_panel_ar1
