! SPDX-License-Identifier: MIT
! Continuous dependence measures motivated by statsmodels.sandbox.distributions.mv_measures.
! Independent full-covariance Gaussian KDE implementation, plus histogram estimators.
module statsmodels_mv_measures
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, &
        ieee_quiet_nan, ieee_negative_inf
    use scifort_linalg, only : cholesky_lower, solve_lower
    use scifort_math, only : expm1_safe
    use statsmodels_infotheo, only : discretize, mutualinfo
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: log2pi = log(2.0_dp*acos(-1.0_dp))
    real(dp), parameter :: default_grid(9) = [0.35_dp,0.5_dp,0.7_dp,0.85_dp,1.0_dp,1.2_dp,1.5_dp,2.0_dp,2.8_dp]
    public :: gaussian_kde_fit, gaussian_kde_results, kde_information_results, binned_information_results
    public :: mutualinfo_kde, mutualinfo_kde_fit, mutualinfo_kde_2sample, mutualinfo_kde_2sample_fit
    public :: mutualinfo_binned, mutualinfo_binned_fit

    type :: gaussian_kde_results
        real(dp), allocatable :: anchor(:), scale(:), center(:), lower(:,:), whitened(:,:)
        real(dp), allocatable :: cv_factors(:), cv_scores(:)
        real(dp) :: factor = 0.0_dp, log_normalizer = 0.0_dp
        integer :: nobs = 0, ndim = 0, status = 1
        logical :: cv_at_boundary = .false.
        character(len=120) :: message = 'Not fitted'
    contains
        procedure :: logpdf => gaussian_logpdf
        procedure :: pdf => gaussian_pdf
        procedure :: training_logpdf
    end type gaussian_kde_results

    type :: kde_information_results
        real(dp) :: estimate = 0.0_dp, normalized = 0.0_dp
        real(dp), allocatable :: local(:)
        real(dp) :: bandwidths(3) = 0.0_dp ! x, y, joint (unused for two samples)
        logical :: cv_at_boundary(3) = .false.
        integer :: status = 1
        character(len=120) :: message = 'Not computed'
    end type kde_information_results

    type :: binned_information_results
        real(dp) :: estimate = 0.0_dp, normalized = 0.0_dp
        real(dp), allocatable :: joint(:,:), px(:), py(:), local(:,:)
        integer, allocatable :: counts(:,:), xbins(:), ybins(:)
        integer :: nx = 0, ny = 0, status = 1
        character(len=120) :: message = 'Not computed'
    end type binned_information_results

    interface gaussian_kde_fit
        module procedure gaussian_fit_matrix, gaussian_fit_vector
    end interface
    interface mutualinfo_kde_2sample_fit
        module procedure two_sample_fit_matrix, two_sample_fit_vector
    end interface
    interface mutualinfo_kde_2sample
        module procedure two_sample_matrix, two_sample_vector
    end interface
contains
    pure real(dp) function nan_value() result(v)
        v = ieee_value(0.0_dp,ieee_quiet_nan)
    end function nan_value

    pure real(dp) function normalized_information(v) result(r)
        real(dp), intent(in) :: v
        r = sqrt(max(0.0_dp,-expm1_safe(-2.0_dp*max(0.0_dp,v))))
    end function normalized_information

    function gaussian_fit_vector(sample,bw_method,bw_multiplier,cv_grid) result(fit)
        real(dp), intent(in) :: sample(:)
        character(len=*), intent(in), optional :: bw_method
        real(dp), intent(in), optional :: bw_multiplier
        real(dp), intent(in), optional :: cv_grid(:)
        type(gaussian_kde_results) :: fit
        fit = gaussian_fit_matrix(reshape(sample,[size(sample),1]),bw_method,bw_multiplier,cv_grid)
    end function gaussian_fit_vector

    function gaussian_fit_matrix(sample,bw_method,bw_multiplier,cv_grid) result(fit)
        real(dp), intent(in) :: sample(:,:) ! rows are observations
        character(len=*), intent(in), optional :: bw_method
        real(dp), intent(in), optional :: bw_multiplier
        real(dp), intent(in), optional :: cv_grid(:)
        type(gaussian_kde_results) :: fit
        real(dp), allocatable :: z(:,:), cov(:,:), distances(:), grid(:)
        real(dp) :: base, mult, logdet, spread, f, term
        integer :: n,d,i,j,k,st,best
        character(len=:), allocatable :: method
        n = size(sample,1)
        d = size(sample,2)
        fit%message = 'KDE requires finite data and more observations than dimensions'
        if (d < 1 .or. n <= d .or. .not. all(ieee_is_finite(sample))) return
        method = 'scott'
        if (present(bw_method)) method = trim(bw_method)
        mult = 1.0_dp
        if (present(bw_multiplier)) mult = bw_multiplier
        fit%message = 'Invalid bandwidth configuration'
        if (.not. ieee_is_finite(mult) .or. mult <= 0.0_dp) return
        base = real(n,dp)**(-1.0_dp/(real(d,dp)+4.0_dp))
        select case(method)
        case('scott','cv_ml')
        case('silverman')
            base = base*(4.0_dp/(real(d,dp)+2.0_dp))**(1.0_dp/(real(d,dp)+4.0_dp))
        case default
            return
        end select
        if (present(cv_grid) .and. method /= 'cv_ml') return
        if (method == 'cv_ml') then
            grid = default_grid
            if (present(cv_grid)) grid = cv_grid
            if (size(grid) < 1 .or. .not. all(ieee_is_finite(grid))) return
            if (any(grid <= 0.0_dp)) return
            if (any(grid(2:) <= grid(:size(grid)-1))) return
        else
            grid = [1.0_dp]
        end if
        grid = grid*(base*mult)
        if (.not. all(ieee_is_finite(grid))) return
        if (any(grid < sqrt(tiny(1.0_dp))) .or. any(grid > sqrt(huge(1.0_dp)))) return
        fit%nobs = n
        fit%ndim = d
        allocate(fit%anchor(d),fit%scale(d),fit%center(d),fit%lower(d,d),fit%whitened(d,n))
        allocate(z(n,d),cov(d,d))
        ! Affine rescaling per column prevents overflow/underflow of covariance
        ! and retains small differences around a large common offset.
        fit%message = 'Singular or numerically rank-deficient sample covariance'
        do j = 1,d
            spread = maxval(abs(sample(:,j)))
            fit%anchor(j) = sample(1,j)
            if (spread > huge(1.0_dp)*0.25_dp) fit%anchor(j) = 0.0_dp
            z(:,j) = sample(:,j)-fit%anchor(j)
            fit%scale(j) = maxval(abs(z(:,j)))
            if (fit%scale(j) <= 0.0_dp) return
            z(:,j) = z(:,j)/fit%scale(j)
            fit%center(j) = sum(z(:,j))/real(n,dp)
            z(:,j) = z(:,j)-fit%center(j)
        end do
        cov = matmul(transpose(z),z)/real(n-1,dp)
        call cholesky_lower(cov,fit%lower,st)
        if (st /= 0) return
        do j = 1,d
            if (fit%lower(j,j) <= sqrt(64.0_dp*epsilon(1.0_dp)*cov(j,j))) return
        end do
        logdet = sum(log(fit%scale))
        do j = 1,d
            logdet = logdet+log(fit%lower(j,j))
        end do
        fit%log_normalizer = -0.5_dp*real(d,dp)*log2pi-logdet
        do i = 1,n
            call solve_lower(fit%lower,z(i,:),fit%whitened(:,i),st)
            if (st /= 0 .or. .not. all(ieee_is_finite(fit%whitened(:,i)))) return
        end do
        best = 1
        if (method == 'cv_ml') then
            fit%cv_factors = grid
            allocate(fit%cv_scores(size(grid)),distances(n))
            fit%cv_scores = 0.0_dp
            do i = 1,n
                call squared_distances(fit,fit%whitened(:,i),distances)
                do k = 1,size(grid)
                    f = grid(k)
                    term = log_mixture(distances,f,i)+fit%log_normalizer-real(d,dp)*log(f)
                    fit%cv_scores(k) = fit%cv_scores(k)+term/real(n,dp)
                end do
            end do
            fit%message = 'All candidate bandwidths have nonfinite cross-validation scores'
            if (.not. any(ieee_is_finite(fit%cv_scores))) return
            best = maxloc(fit%cv_scores,dim=1,mask=ieee_is_finite(fit%cv_scores))
            fit%cv_at_boundary = best == 1 .or. best == size(grid)
        end if
        fit%factor = grid(best)
        fit%status = 0
        fit%message = 'OK'
    end function gaussian_fit_matrix

    pure subroutine squared_distances(fit,q,distances)
        class(gaussian_kde_results), intent(in) :: fit
        real(dp), intent(in) :: q(:)
        real(dp), intent(out) :: distances(:)
        integer :: j
        do j = 1,fit%nobs
            distances(j) = sum((q-fit%whitened(:,j))**2)
        end do
    end subroutine squared_distances

    pure real(dp) function log_mixture(distances,factor,skip) result(v)
        real(dp), intent(in) :: distances(:)
        real(dp), intent(in) :: factor
        integer, intent(in) :: skip
        real(dp) :: logs(size(distances)), largest
        integer :: n
        n = size(distances)
        logs = -0.5_dp*(distances/factor)/factor
        if (skip /= 0) then
            logs(skip) = ieee_value(0.0_dp,ieee_negative_inf)
            n = n-1
        end if
        largest = maxval(logs)
        v = largest
        if (.not. ieee_is_finite(largest)) return
        v = largest+log(sum(exp(logs-largest)))-log(real(n,dp))
    end function log_mixture

    function gaussian_logpdf(self,query,leave_out) result(v)
        class(gaussian_kde_results), intent(in) :: self
        real(dp), intent(in) :: query(:,:)
        integer, intent(in), optional :: leave_out(:) ! zero or index of omitted training row
        real(dp), allocatable :: v(:), z(:), q(:), distances(:)
        real(dp) :: lognorm
        integer :: i,skip,st
        allocate(v(size(query,1)))
        v = nan_value()
        if (self%status /= 0 .or. size(query,2) /= self%ndim) return
        if (present(leave_out)) then
            if (size(leave_out) /= size(query,1)) return
            if (any(leave_out < 0) .or. any(leave_out > self%nobs)) return
        end if
        allocate(z(self%ndim),q(self%ndim),distances(self%nobs))
        lognorm = self%log_normalizer-real(self%ndim,dp)*log(self%factor)
        do i = 1,size(query,1)
            if (.not. all(ieee_is_finite(query(i,:)))) cycle
            skip = 0
            if (present(leave_out)) skip = leave_out(i)
            z = (query(i,:)-self%anchor)/self%scale-self%center
            if (.not. all(ieee_is_finite(z))) cycle
            call solve_lower(self%lower,z,q,st)
            if (st /= 0 .or. .not. all(ieee_is_finite(q))) cycle
            call squared_distances(self,q,distances)
            v(i) = lognorm+log_mixture(distances,self%factor,skip)
        end do
    end function gaussian_logpdf

    function gaussian_pdf(self,query,leave_out) result(v)
        class(gaussian_kde_results), intent(in) :: self
        real(dp), intent(in) :: query(:,:)
        integer, intent(in), optional :: leave_out(:)
        real(dp), allocatable :: v(:)
        v = exp(self%logpdf(query,leave_out))
    end function gaussian_pdf

    function training_logpdf(self,leave_one_out) result(v)
        class(gaussian_kde_results), intent(in) :: self
        logical, intent(in), optional :: leave_one_out
        real(dp), allocatable :: v(:), distances(:)
        logical :: loo
        real(dp) :: lognorm
        integer :: i
        allocate(v(self%nobs))
        v = nan_value()
        if (self%status /= 0) return
        loo = .false.
        if (present(leave_one_out)) loo = leave_one_out
        allocate(distances(self%nobs))
        lognorm = self%log_normalizer-real(self%ndim,dp)*log(self%factor)
        do i = 1,self%nobs
            call squared_distances(self,self%whitened(:,i),distances)
            v(i) = lognorm+log_mixture(distances,self%factor,merge(i,0,loo))
        end do
    end function training_logpdf

    function mutualinfo_kde_fit(y,x,leave_one_out,bw_method,bw_multiplier,cv_grid) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:)
        logical, intent(in), optional :: leave_one_out
        character(len=*), intent(in), optional :: bw_method
        real(dp), intent(in), optional :: bw_multiplier
        real(dp), intent(in), optional :: cv_grid(:)
        type(kde_information_results) :: res
        type(gaussian_kde_results) :: kx,ky,kxy
        real(dp), allocatable :: xy(:,:)
        res%estimate = nan_value()
        res%normalized = nan_value()
        res%message = 'Paired observations must have equal length'
        if (size(x) /= size(y)) return
        kx = gaussian_kde_fit(x,bw_method,bw_multiplier,cv_grid)
        ky = gaussian_kde_fit(y,bw_method,bw_multiplier,cv_grid)
        allocate(xy(size(x),2))
        xy(:,1) = x
        xy(:,2) = y
        kxy = gaussian_kde_fit(xy,bw_method,bw_multiplier,cv_grid)
        if (kx%status /= 0) then
            res%message = 'X: '//kx%message
        else if (ky%status /= 0) then
            res%message = 'Y: '//ky%message
        else if (kxy%status /= 0) then
            res%message = 'Joint: '//kxy%message
        else
            res%bandwidths = [kx%factor,ky%factor,kxy%factor]
            res%cv_at_boundary = [kx%cv_at_boundary,ky%cv_at_boundary,kxy%cv_at_boundary]
            res%local = kxy%training_logpdf(leave_one_out)-kx%training_logpdf(leave_one_out) &
                -ky%training_logpdf(leave_one_out)
            call finish_information(res)
        end if
    end function mutualinfo_kde_fit

    subroutine finish_information(res)
        type(kde_information_results), intent(inout) :: res
        res%message = 'Nonfinite log density ratio'
        if (.not. all(ieee_is_finite(res%local))) return
        res%estimate = sum(res%local/real(size(res%local),dp))
        if (.not. ieee_is_finite(res%estimate)) return
        res%normalized = normalized_information(res%estimate)
        res%status = 0
        res%message = 'OK'
    end subroutine finish_information

    real(dp) function mutualinfo_kde(y,x,normed,leave_one_out,bw_method,bw_multiplier,cv_grid) result(v)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:)
        logical, intent(in), optional :: normed
        logical, intent(in), optional :: leave_one_out
        character(len=*), intent(in), optional :: bw_method
        real(dp), intent(in), optional :: bw_multiplier
        real(dp), intent(in), optional :: cv_grid(:)
        type(kde_information_results) :: res
        res = mutualinfo_kde_fit(y,x,leave_one_out,bw_method,bw_multiplier,cv_grid)
        v = res%normalized
        if (present(normed)) then
            if (.not. normed) v = res%estimate
        end if
    end function mutualinfo_kde

    function two_sample_fit_matrix(y,x,leave_one_out,bw_method,bw_multiplier,cv_grid) result(res)
        real(dp), intent(in) :: y(:,:) ! reference density Q
        real(dp), intent(in) :: x(:,:) ! evaluation sample P
        logical, intent(in), optional :: leave_one_out
        character(len=*), intent(in), optional :: bw_method
        real(dp), intent(in), optional :: bw_multiplier
        real(dp), intent(in), optional :: cv_grid(:)
        type(kde_information_results) :: res
        type(gaussian_kde_results) :: kx,ky
        res%estimate = nan_value()
        res%normalized = nan_value()
        res%message = 'Samples must have the same dimension'
        if (size(x,2) /= size(y,2)) return
        kx = gaussian_kde_fit(x,bw_method,bw_multiplier,cv_grid)
        ky = gaussian_kde_fit(y,bw_method,bw_multiplier,cv_grid)
        if (kx%status /= 0) then
            res%message = 'X: '//kx%message
        else if (ky%status /= 0) then
            res%message = 'Y: '//ky%message
        else
            res%bandwidths(1:2) = [kx%factor,ky%factor]
            res%cv_at_boundary(1:2) = [kx%cv_at_boundary,ky%cv_at_boundary]
            res%local = kx%training_logpdf(leave_one_out)-ky%logpdf(x)
            call finish_information(res)
        end if
    end function two_sample_fit_matrix

    function two_sample_fit_vector(y,x,leave_one_out,bw_method,bw_multiplier,cv_grid) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:)
        logical, intent(in), optional :: leave_one_out
        character(len=*), intent(in), optional :: bw_method
        real(dp), intent(in), optional :: bw_multiplier
        real(dp), intent(in), optional :: cv_grid(:)
        type(kde_information_results) :: res
        res = two_sample_fit_matrix(reshape(y,[size(y),1]),reshape(x,[size(x),1]), &
            leave_one_out,bw_method,bw_multiplier,cv_grid)
    end function two_sample_fit_vector

    real(dp) function two_sample_matrix(y,x,normed,leave_one_out,bw_method,bw_multiplier,cv_grid) result(v)
        real(dp), intent(in) :: y(:,:)
        real(dp), intent(in) :: x(:,:)
        logical, intent(in), optional :: normed
        logical, intent(in), optional :: leave_one_out
        character(len=*), intent(in), optional :: bw_method
        real(dp), intent(in), optional :: bw_multiplier
        real(dp), intent(in), optional :: cv_grid(:)
        type(kde_information_results) :: res
        res = two_sample_fit_matrix(y,x,leave_one_out,bw_method,bw_multiplier,cv_grid)
        v = res%normalized
        if (present(normed)) then
            if (.not. normed) v = res%estimate
        end if
    end function two_sample_matrix

    real(dp) function two_sample_vector(y,x,normed,leave_one_out,bw_method,bw_multiplier,cv_grid) result(v)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:)
        logical, intent(in), optional :: normed
        logical, intent(in), optional :: leave_one_out
        character(len=*), intent(in), optional :: bw_method
        real(dp), intent(in), optional :: bw_multiplier
        real(dp), intent(in), optional :: cv_grid(:)
        v = two_sample_matrix(reshape(y,[size(y),1]),reshape(x,[size(x),1]),normed, &
            leave_one_out,bw_method,bw_multiplier,cv_grid)
    end function two_sample_vector

    recursive subroutine sort_real(x,work,lo,hi)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (lo >= hi) return
        mid = lo+(hi-lo)/2
        call sort_real(x,work,lo,mid)
        call sort_real(x,work,mid+1,hi)
        i = lo
        j = mid+1
        do k = lo,hi
            if (i > mid) then
                work(k) = x(j)
                j = j+1
            else if (j > hi) then
                work(k) = x(i)
                i = i+1
            else if (x(i) <= x(j)) then
                work(k) = x(i)
                i = i+1
            else
                work(k) = x(j)
                j = j+1
            end if
        end do
        x(lo:hi) = work(lo:hi)
    end subroutine sort_real

    pure real(dp) function linear_quantile(x,p) result(q)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: p
        real(dp) :: h,f
        integer :: i
        h = 1.0_dp+real(size(x)-1,dp)*p
        i = int(h)
        f = h-real(i,dp)
        q = (1.0_dp-f)*x(i)+f*x(min(size(x),i+1))
    end function linear_quantile

    integer function fd_bins(x) result(k)
        real(dp), intent(in) :: x(:)
        real(dp), allocatable :: z(:),work(:)
        real(dp) :: s,iqr,h,r
        integer :: n
        n = size(x)
        k = 1
        if (maxval(x) == minval(x)) return
        s = maxval(abs(x))
        z = x/s
        allocate(work(n))
        call sort_real(z,work,1,n)
        iqr = linear_quantile(z,0.75_dp)-linear_quantile(z,0.25_dp)
        h = 2.0_dp*iqr*real(n,dp)**(-1.0_dp/3.0_dp)
        k = max(1,int(sqrt(real(n,dp))))
        if (h > 0.0_dp) then
            r = (z(n)-z(1))/h
            ! Cap at n to prevent tiny IQRs from creating huge empty tables.
            k = max(1,ceiling(min(real(n,dp),r)))
        end if
    end function fd_bins

    function edge_bins(x,edges) result(b)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: edges(:)
        integer, allocatable :: b(:)
        integer :: n,k,i,lo,hi,mid
        allocate(b(0))
        n = size(x)
        k = size(edges)-1
        if (k < 1 .or. any(ieee_is_nan(edges))) return
        if (any(edges(2:) <= edges(:k))) return
        if (any(x < edges(1)) .or. any(x > edges(k+1))) return
        deallocate(b)
        allocate(b(n))
        do i = 1,n
            lo = 1
            hi = k+1
            do while (hi-lo > 1)
                mid = lo+(hi-lo)/2
                if (x(i) >= edges(mid)) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            b(i) = lo
        end do
    end function edge_bins

    function mutualinfo_binned_fit(y,x,bins,method,bins_x,bins_y,edges_x,edges_y) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: bins
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: bins_x
        integer, intent(in), optional :: bins_y
        real(dp), intent(in), optional :: edges_x(:)
        real(dp), intent(in), optional :: edges_y(:)
        type(binned_information_results) :: res
        integer :: n,nx,ny,i,j
        character(len=:), allocatable :: m
        real(dp) :: p
        res%estimate = nan_value()
        res%normalized = nan_value()
        res%message = 'Paired observations must be finite, nonempty and have equal length'
        n = size(x)
        if (n < 1 .or. size(y) /= n) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        res%message = 'Invalid bin specification or data outside specified edges'
        m = 'equal-frequency'
        if (present(bins) .or. present(bins_x) .or. present(bins_y)) m = 'equal-width'
        if (present(method)) m = trim(method)
        nx = max(1,int(sqrt(real(n,dp)/5.0_dp)))
        ny = nx
        if (present(bins)) then
            if (present(bins_x) .or. present(bins_y) .or. present(edges_x) .or. present(edges_y)) return
            nx = bins
            ny = bins
        end if
        if (present(bins_x)) nx = bins_x
        if (present(bins_y)) ny = bins_y
        if (present(edges_x) .and. present(bins_x)) return
        if (present(edges_y) .and. present(bins_y)) return
        select case(m)
        case('auto','equal-frequency','ef')
            m = 'ef'
        case('equal-width','ew')
            m = 'ew'
        case('fd')
            if (present(bins) .or. present(bins_x) .or. present(bins_y)) return
            if (.not. present(edges_x)) nx = fd_bins(x)
            if (.not. present(edges_y)) ny = fd_bins(y)
            m = 'ew'
        case default
            return
        end select
        if (present(edges_x)) nx = size(edges_x)-1
        if (present(edges_y)) ny = size(edges_y)-1
        if (nx < 1 .or. ny < 1) return
        if (int(nx,int64)*int(ny,int64) > 10000000_int64) then
            res%message = 'Requested histogram exceeds ten million cells'
            return
        end if
        if (present(edges_x)) then
            res%xbins = edge_bins(x,edges_x)
        else
            res%xbins = discretize(x,m,nx)
        end if
        if (present(edges_y)) then
            res%ybins = edge_bins(y,edges_y)
        else
            res%ybins = discretize(y,m,ny)
        end if
        if (size(res%xbins) /= n .or. size(res%ybins) /= n) return
        res%nx = nx
        res%ny = ny
        allocate(res%counts(ny,nx),res%joint(ny,nx),res%local(ny,nx))
        res%counts = 0
        do i = 1,n
            res%counts(res%ybins(i),res%xbins(i)) = res%counts(res%ybins(i),res%xbins(i))+1
        end do
        res%joint = real(res%counts,dp)/real(n,dp)
        res%px = sum(res%joint,dim=1)
        res%py = sum(res%joint,dim=2)
        res%local = 0.0_dp
        do j = 1,nx
            do i = 1,ny
                p = res%joint(i,j)
                if (p > 0.0_dp) res%local(i,j) = p*(log(p)-log(res%px(j))-log(res%py(i)))
            end do
        end do
        res%estimate = mutualinfo(res%joint,logbase=exp(1.0_dp))
        res%normalized = normalized_information(res%estimate)
        res%status = 0
        res%message = 'OK'
    end function mutualinfo_binned_fit

    real(dp) function mutualinfo_binned(y,x,bins,normed,method,bins_x,bins_y,edges_x,edges_y) result(v)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: bins
        logical, intent(in), optional :: normed
        character(len=*), intent(in), optional :: method
        integer, intent(in), optional :: bins_x
        integer, intent(in), optional :: bins_y
        real(dp), intent(in), optional :: edges_x(:)
        real(dp), intent(in), optional :: edges_y(:)
        type(binned_information_results) :: res
        res = mutualinfo_binned_fit(y,x,bins,method,bins_x,bins_y,edges_x,edges_y)
        v = res%normalized
        if (present(normed)) then
            if (.not. normed) v = res%estimate
        end if
    end function mutualinfo_binned
end module statsmodels_mv_measures
