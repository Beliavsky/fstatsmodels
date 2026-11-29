! SPDX-License-Identifier: MIT
! Grouped kernel covariance, based on statsmodels.stats.correlation_tools.
! Factor the within-group pair sums into two weighted first moments.
module statsmodels_kernel_covariance
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: no_weight = -huge(1.0_dp)/16.0_dp
    public :: kernel_covariance, kernel_covariance_model, kernel_covariance_result

    type :: kernel_covariance_result
        real(dp), allocatable :: covariance(:,:)
        real(dp) :: log_weight = no_weight
        real(dp) :: effective_groups = 0.0_dp
        integer :: contributing_groups = 0
        integer :: status = 1
        character(len=160) :: message = 'Not computed'
    end type kernel_covariance_result

    type :: kernel_covariance_model
        integer :: status = 1
        character(len=160) :: message = 'Not fitted'
        integer :: nobs = 0, nvars = 0, ndim = 0, ngroups = 0
        real(dp), allocatable :: bandwidth(:)
        logical, allocatable :: bandwidth_fallback(:)
        character(len=8) :: kernel = 'additive'
        real(dp) :: min_weight = 1.0e-10_dp
        integer, allocatable, private :: starts(:)
        real(dp), allocatable, private :: data(:,:), locations(:,:), scales(:)
    contains
        procedure, private :: evaluate_vector
        procedure, private :: evaluate_scalar
        generic :: evaluate => evaluate_vector, evaluate_scalar
    end type kernel_covariance_model

    interface kernel_covariance
        module procedure prepare_matrix, prepare_vector
    end interface kernel_covariance
contains
    function prepare_vector(exog, loc, groups, bw, bw_factor, kernel, min_weight) result(fit)
        real(dp), intent(in) :: exog(:,:)
        real(dp), intent(in) :: loc(:)
        integer, intent(in) :: groups(:)
        real(dp), intent(in), optional :: bw(:)
        real(dp), intent(in), optional :: bw_factor
        character(len=*), intent(in), optional :: kernel
        real(dp), intent(in), optional :: min_weight
        type(kernel_covariance_model) :: fit

        fit = prepare_matrix(exog, reshape(loc,[size(loc),1]), groups, bw, bw_factor, kernel, min_weight)
    end function prepare_vector

    function prepare_matrix(exog, loc, groups, bw, bw_factor, kernel, min_weight) result(fit)
        real(dp), intent(in) :: exog(:,:)
        real(dp), intent(in) :: loc(:,:)
        integer, intent(in) :: groups(:)
        real(dp), intent(in), optional :: bw(:)
        real(dp), intent(in), optional :: bw_factor
        character(len=*), intent(in), optional :: kernel
        real(dp), intent(in), optional :: min_weight
        type(kernel_covariance_model) :: fit
        integer :: n, p, d, i, j, g
        integer, allocatable :: ix(:)
        real(dp), allocatable :: v(:)
        real(dp) :: scale, sd, iq, q25, q75, h, factor, lv

        n = size(exog,1)
        p = size(exog,2)
        d = size(loc,2)
        fit%message = 'Incompatible or empty input arrays'
        if (min(n,p,d) < 1 .or. size(loc,1) /= n .or. size(groups) /= n) return
        fit%message = 'Nonfinite data or locations'
        if (.not. all(ieee_is_finite(exog)) .or. .not. all(ieee_is_finite(loc))) return
        if (present(kernel)) then
            fit%message = 'Kernel must be additive or product'
            select case (trim(kernel))
            case ('additive', 'gaussian')
                fit%kernel = 'additive'
            case ('product')
                fit%kernel = 'product'
            case default
                return
            end select
        end if
        if (present(min_weight)) then
            fit%message = 'min_weight must be finite and nonnegative'
            if (.not. ieee_is_finite(min_weight)) return
            if (min_weight < 0.0_dp) return
            fit%min_weight = min_weight
        end if
        fit%message = 'Specify bandwidth vector or multiplier, not both'
        if (present(bw) .and. present(bw_factor)) return
        allocate(fit%bandwidth(d), fit%bandwidth_fallback(d))
        fit%bandwidth_fallback = .false.
        if (present(bw)) then
            fit%message = 'Bandwidth must contain one positive finite value per location dimension'
            if (size(bw) /= d) return
            if (.not. all(ieee_is_finite(bw))) return
            if (any(bw <= 0.0_dp)) return
            fit%bandwidth = bw
        else
            factor = 1.0_dp
            if (present(bw_factor)) factor = bw_factor
            fit%message = 'Bandwidth multiplier must be finite and positive'
            if (.not. ieee_is_finite(factor)) return
            if (factor <= 0.0_dp) return
            allocate(v(n))
            do j = 1,d
                fit%message = 'Constant location coordinate requires explicit positive bandwidth'
                scale = maxval(abs(loc(:,j)))
                if (scale <= 0.0_dp) return
                ! Difference before scaling when it cannot overflow; retain small spreads.
                if (scale <= huge(scale)/2.0_dp) then
                    v = (loc(:,j)-loc(1,j))/scale
                else
                    v = loc(:,j)/scale
                    v = v-v(1)
                end if
                sd = sqrt(sum((v-sum(v)/real(n,dp))**2)/real(n,dp))
                if (sd <= 0.0_dp) return
                call sort_real(v)
                q25 = percentile_sorted(v,0.25_dp)
                q75 = percentile_sorted(v,0.75_dp)
                iq = (q75-q25)/1.349_dp
                if (iq <= 0.0_dp) then
                    ! Upstream returns zero bandwidth for zero IQR, even if SD > 0.
                    iq = sd
                    fit%bandwidth_fallback(j) = .true.
                end if
                h = 0.9_dp*min(sd,iq)/real(n,dp)**0.2_dp
                fit%message = 'Default bandwidth outside representable range'
                if (h <= 0.0_dp) return
                lv = log(h)+log(scale)+log(factor)
                if (lv >= log(huge(h)) .or. lv < log(tiny(h))) return
                fit%bandwidth(j) = exp(lv)
            end do
        end if
        allocate(ix(n))
        call group_order(groups,ix)
        g = 1
        do i = 2,n
            if (groups(ix(i)) /= groups(ix(i-1))) g = g+1
        end do
        allocate(fit%starts(g+1),fit%scales(p),fit%data(n,p),fit%locations(n,d))
        fit%starts(1) = 1
        g = 1
        do i = 2,n
            if (groups(ix(i)) /= groups(ix(i-1))) then
                g = g+1
                fit%starts(g) = i
            end if
        end do
        fit%starts(g+1) = n+1
        fit%locations = loc(ix,:)
        do j = 1,p
            scale = maxval(abs(exog(:,j)))
            if (scale <= 0.0_dp) scale = 1.0_dp
            fit%scales(j) = scale
            fit%data(:,j) = exog(ix,j)/scale
        end do
        fit%nobs = n
        fit%nvars = p
        fit%ndim = d
        fit%ngroups = g
        fit%status = 0
        fit%message = 'OK'
    end function prepare_matrix

    function evaluate_scalar(self, x, y) result(res)
        class(kernel_covariance_model), intent(in) :: self
        real(dp), intent(in) :: x
        real(dp), intent(in) :: y
        type(kernel_covariance_result) :: res

        res = self%evaluate_vector([x],[y])
    end function evaluate_scalar

    function evaluate_vector(self, x, y) result(res)
        class(kernel_covariance_model), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        type(kernel_covariance_result) :: res
        real(dp), allocatable :: lx(:), ly(:), wx(:), wy(:), logg(:), gx(:,:), gy(:,:), c(:,:)
        real(dp) :: ax, ay, sx, sy, a, total, v, lv
        integer :: n,p,g,i,j,k,l,r

        p = self%nvars
        allocate(res%covariance(p,p))
        res%covariance = ieee_value(0.0_dp,ieee_quiet_nan)
        res%message = 'Model is not fitted'
        if (self%status /= 0) return
        res%message = 'Query dimension mismatch or nonfinite query'
        if (size(x) /= self%ndim .or. size(y) /= self%ndim) return
        if (.not. all(ieee_is_finite(x)) .or. .not. all(ieee_is_finite(y))) return
        n = self%nobs
        g = self%ngroups
        allocate(lx(n),ly(n),wx(n),wy(n),logg(g),gx(p,g),gy(p,g),c(p,p))
        call log_weights(self,x,lx)
        call log_weights(self,y,ly)
        logg = no_weight
        gx = 0.0_dp
        gy = 0.0_dp
        do k = 1,g
            l = self%starts(k)
            r = self%starts(k+1)-1
            ax = maxval(lx(l:r))
            ay = maxval(ly(l:r))
            if (min(ax,ay) <= no_weight) cycle
            wx(l:r) = exp(lx(l:r)-ax)
            wy(l:r) = exp(ly(l:r)-ay)
            sx = sum(wx(l:r))
            sy = sum(wy(l:r))
            logg(k) = ax+ay+log(sx)+log(sy)
            gx(:,k) = matmul(wx(l:r)/sx,self%data(l:r,:))
            gy(:,k) = matmul(wy(l:r)/sy,self%data(l:r,:))
        end do
        ! The sentinel must not be confused with a valid, very small pair weight.
        res%status = 2
        res%message = 'No representable shared-group kernel weight'
        if (.not. any(logg > no_weight)) return
        a = maxval(logg)
        do k = 1,g
            if (logg(k) <= no_weight) then
                logg(k) = 0.0_dp
            else
                logg(k) = exp(logg(k)-a)
            end if
        end do
        total = sum(logg)
        logg = logg/total
        res%log_weight = a+log(total)-2.0_dp*sum(log(self%bandwidth))
        res%contributing_groups = count(logg > 0.0_dp)
        res%effective_groups = 1.0_dp/sum(logg**2)
        if (self%min_weight > 0.0_dp) then
            res%message = 'Effective kernel weight below min_weight'
            if (res%log_weight < log(self%min_weight)) return
        end if
        c = 0.0_dp
        do k = 1,g
            do j = 1,p
                c(:,j) = c(:,j)+logg(k)*gy(j,k)*gx(:,k)
            end do
        end do
        ! Restore response scales without forming potentially overflowing products.
        do j = 1,p
            do i = 1,p
                v = c(i,j)
                if (abs(v) <= 0.0_dp) cycle
                lv = log(abs(v))+log(self%scales(i))+log(self%scales(j))
                if (lv >= log(huge(v))) then
                    res%status = 3
                    res%message = 'Covariance outside representable range'
                    return
                end if
                if (lv < log(tiny(v))+log(epsilon(v))) then
                    c(i,j) = 0.0_dp
                else
                    ! Direct arithmetic for usual scales retains accuracy.
                    if (abs(log(self%scales(i)))+abs(log(self%scales(j))) < 300.0_dp .and. &
                        log(abs(v))+log(self%scales(i)) > log(tiny(v))) then
                        c(i,j) = (v*self%scales(i))*self%scales(j)
                    else
                        c(i,j) = sign(exp(lv),v)
                    end if
                end if
            end do
        end do
        res%covariance = c
        res%status = 0
        res%message = 'OK'
    end function evaluate_vector

    subroutine log_weights(self,x,lw)
        class(kernel_covariance_model), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: lw(:)
        real(dp) :: terms(self%ndim), maxlog, cap
        integer :: i,j

        cap = sqrt(huge(1.0_dp)/(128.0_dp*real(self%ndim,dp)))
        do i = 1,self%nobs
            do j = 1,self%ndim
                terms(j) = gaussian_log(x(j),self%locations(i,j),self%bandwidth(j),cap)
            end do
            if (self%kernel == 'product') then
                lw(i) = no_weight
                if (all(terms > no_weight)) lw(i) = sum(terms)
            else
                maxlog = maxval(terms)
                lw(i) = no_weight
                if (maxlog > no_weight) lw(i) = maxlog+log(sum(exp(terms-maxlog)))
            end if
        end do
    end subroutine log_weights

    function gaussian_log(a,b,h,cap) result(v)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: h
        real(dp), intent(in) :: cap
        real(dp) :: v, delta, ld, m

        ! Ordinary differences use direct arithmetic; the logarithmic path
        ! is only needed when the unscaled difference itself may overflow.
        v = no_weight
        if ((a > 0.0_dp .and. b < 0.0_dp) .or. (a < 0.0_dp .and. b > 0.0_dp)) then
            m = max(abs(a),abs(b))
            if (m > huge(m)/2.0_dp) then
                ld = log(m)+log(1.0_dp+min(abs(a),abs(b))/m)-log(h)
                if (ld >= log(cap)) return
                v = -0.5_dp*exp(2.0_dp*ld)
                return
            end if
        end if
        delta = abs(a-b)
        if (h < 1.0_dp) then
            if (delta >= h*cap) return
        end if
        delta = delta/h
        if (delta >= cap) return
        v = -0.5_dp*delta*delta
    end function gaussian_log

    function percentile_sorted(v,q) result(a)
        real(dp), intent(in) :: v(:)
        real(dp), intent(in) :: q
        real(dp) :: a, t
        integer :: i

        t = real(size(v)-1,dp)*q
        i = floor(t)+1
        a = v(i)
        if (i < size(v)) a = a+(t-real(i-1,dp))*(v(i+1)-a)
    end function percentile_sorted

    subroutine sort_real(v)
        real(dp), intent(inout) :: v(:)
        real(dp) :: temp(size(v))
        integer :: n,w,l,m,r,i,j,k

        n = size(v)
        w = 1
        do while (w < n)
            do l = 1,n,2*w
                m = min(l+w,n+1)
                r = min(l+2*w,n+1)
                i = l
                j = m
                do k = l,r-1
                    if (i >= m) then
                        temp(k) = v(j)
                        j = j+1
                    else if (j >= r) then
                        temp(k) = v(i)
                        i = i+1
                    else if (v(i) <= v(j)) then
                        temp(k) = v(i)
                        i = i+1
                    else
                        temp(k) = v(j)
                        j = j+1
                    end if
                end do
            end do
            v = temp
            if (w > n/2) exit
            w = 2*w
        end do
    end subroutine sort_real

    subroutine group_order(groups,ix)
        integer, intent(in) :: groups(:)
        integer, intent(out) :: ix(:)
        integer :: temp(size(ix)), n,w,l,m,r,i,j,k

        n = size(ix)
        ix = [(i,i=1,n)]
        w = 1
        do while (w < n)
            do l = 1,n,2*w
                m = min(l+w,n+1)
                r = min(l+2*w,n+1)
                i = l
                j = m
                do k = l,r-1
                    if (i >= m) then
                        temp(k) = ix(j)
                        j = j+1
                    else if (j >= r) then
                        temp(k) = ix(i)
                        i = i+1
                    else if (groups(ix(i)) <= groups(ix(j))) then
                        temp(k) = ix(i)
                        i = i+1
                    else
                        temp(k) = ix(j)
                        j = j+1
                    end if
                end do
            end do
            ix = temp
            if (w > n/2) exit
            w = 2*w
        end do
    end subroutine group_order
end module statsmodels_kernel_covariance
