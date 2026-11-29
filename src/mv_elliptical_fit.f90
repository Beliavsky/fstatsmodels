! SPDX-License-Identifier: MIT
! Gaussian MLE and Student-t EM/ECME fitting: independent implementation of
! the normal-gamma latent scale representation. Observations are in rows.
module statsmodels_mv_elliptical_fit
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : quiet_nan, positive_infinity, negative_infinity, log1p_safe
    use scifort_linalg, only : cholesky_lower, solve_lower
    use statsmodels_mv_elliptical, only : mv_elliptical_distribution
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: log2pi = log(2.0_dp*acos(-1.0_dp))
    integer, parameter, public :: mv_fit_success = 0, mv_fit_budget = 1, mv_fit_invalid = 2, mv_fit_singular = 3
    public :: mv_elliptical_fit_results, mvnormal_fit, mvt_fit, mv_elliptical_fit

    type :: mv_elliptical_fit_results
        type(mv_elliptical_distribution) :: model
        integer :: status = mv_fit_invalid, iterations = 0, nobs = 0, npositive = 0, nparams = 0
        logical :: converged = .false., estimated_df = .false., df_at_bound = .false.
        real(dp) :: df = 0.0_dp, weight_sum = 0.0_dp, regularization = 0.0_dp
        real(dp) :: loglike = 0.0_dp, aic = 0.0_dp, bic = 0.0_dp
        ! Expected latent precisions, excluding zero-weight observations (set to zero).
        real(dp), allocatable :: posterior_weights(:), location(:), shape(:,:)
        ! Histories contain initialization followed by each accepted iteration.
        real(dp), allocatable :: loglike_history(:), objective_history(:), df_history(:)
    end type mv_elliptical_fit_results
contains
    function mvnormal_fit(x, weights, regularization) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: regularization
        type(mv_elliptical_fit_results) :: out
        out = mv_elliptical_fit(x, weights=weights, regularization=regularization)
    end function mvnormal_fit

    function mvt_fit(x, df, estimate_df, weights, regularization, maxiter, tol, df_bounds) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: df
        logical, intent(in), optional :: estimate_df
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: regularization
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: df_bounds(2)
        type(mv_elliptical_fit_results) :: out
        real(dp) :: nu
        logical :: estimate
        nu = 8.0_dp
        if (present(df)) nu = df
        estimate = .not. present(df)
        if (present(estimate_df)) estimate = estimate_df
        out = mv_elliptical_fit(x, nu, estimate, weights, regularization, maxiter, tol, df_bounds)
    end function mvt_fit

    function mv_elliptical_fit(x, df, estimate_df, weights, regularization, maxiter, tol, df_bounds) result(out)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: df
        logical, intent(in), optional :: estimate_df
        real(dp), intent(in), optional :: weights(:)
        real(dp), intent(in), optional :: regularization
        integer, intent(in), optional :: maxiter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: df_bounds(2)
        type(mv_elliptical_fit_results) :: out
        real(dp), allocatable :: w(:), raw_w(:), z(:,:), tau(:), u(:), u1(:), s(:,:), s1(:,:), delta(:), delta1(:)
        real(dp), allocatable :: anchor(:), base(:), center(:), spread(:), unit(:), v(:), wt(:)
        real(dp), allocatable :: history(:), llhist(:), dfhist(:)
        integer, allocatable :: rows(:)
        real(dp) :: nu, nu1, bounds(2), r, threshold, total, wmax, jac, ll, ll1, obj, obj1, change
        real(dp) :: ld, ld1, trace, trace1, diff, denom, rawdiff
        integer :: n, p, m, i, j, k, it, limit, info
        logical :: estimate, normal, ok

        out%loglike = quiet_nan(0.0_dp)
        out%aic = quiet_nan(0.0_dp)
        out%bic = quiet_nan(0.0_dp)
        n = size(x,1)
        p = size(x,2)
        out%nobs = n
        if (n < 1 .or. p < 1) return
        r = 0.0_dp
        if (present(regularization)) r = regularization
        if (.not. ieee_is_finite(r) .or. r < 0.0_dp .or. r >= 1.0_dp) return
        out%regularization = r
        nu = positive_infinity(0.0_dp)
        if (present(df)) nu = df
        if (ieee_is_nan(nu) .or. nu <= 0.0_dp) return
        estimate = .false.
        if (present(estimate_df)) estimate = estimate_df
        normal = .not. ieee_is_finite(nu) .and. .not. estimate
        bounds = [0.2_dp, 200.0_dp]
        if (present(df_bounds)) bounds = df_bounds
        ! Limit fitted degrees of freedom to a representable and numerically meaningful range.
        if (estimate) then
            if (.not. all(ieee_is_finite(bounds))) return
            if (bounds(1) < 1.0e-6_dp .or. bounds(2) > 1.0e6_dp .or. bounds(2) <= bounds(1)) return
            if (.not. ieee_is_finite(nu)) nu = 8.0_dp
            nu = max(bounds(1), min(bounds(2),nu))
        else if (.not. normal) then
            if (nu < 1.0e-6_dp) return
        end if
        out%estimated_df = estimate
        limit = 1000
        if (present(maxiter)) limit = maxiter
        threshold = 1.0e-8_dp
        if (present(tol)) threshold = tol
        if (limit < 1 .or. limit > 1000000) return
        if (.not. ieee_is_finite(threshold) .or. threshold <= 0.0_dp) return
        allocate(raw_w(n))
        raw_w = 1.0_dp
        if (present(weights)) then
            if (size(weights) /= n) return
            if (.not. all(ieee_is_finite(weights)) .or. any(weights < 0.0_dp)) return
            raw_w = weights
        end if
        m = count(raw_w > 0.0_dp)
        out%npositive = m
        if (m == 0) return
        if (r == 0.0_dp .and. m <= p) then
            out%status = mv_fit_singular
            return
        end if
        rows = pack([(i,i=1,n)], raw_w > 0.0_dp)
        if (.not. all(ieee_is_finite(x(rows,:)))) return
        wmax = maxval(raw_w)
        w = raw_w(rows)/wmax
        total = sum(w)
        if (wmax > huge(1.0_dp)/total) return
        out%weight_sum = wmax*total
        w = w/total

        ! Center and scale each coordinate before forming cross-products. Ignore
        ! zero-weight observations completely, including during preprocessing.
        allocate(z(m,p),anchor(p),base(p),center(p),spread(p),unit(p),v(p),wt(m))
        do j=1,p
            anchor(j) = x(rows(1),j)
            base(j) = maxval(abs(x(rows,j)))
            if (base(j) == 0.0_dp) base(j) = 1.0_dp
            do i=1,m
                rawdiff = x(rows(i),j)-anchor(j)
                if (ieee_is_finite(rawdiff)) then
                    z(i,j) = rawdiff/base(j)
                else
                    z(i,j) = x(rows(i),j)/base(j)-anchor(j)/base(j)
                end if
            end do
            center(j) = dot_product(w,z(:,j))
            z(:,j) = z(:,j)-center(j)
            spread(j) = norm2(sqrt(w)*z(:,j))
            if (spread(j) == 0.0_dp) then
                if (r == 0.0_dp) then
                    out%status = mv_fit_singular
                    return
                end if
                ! Constant coordinate: use its absolute scale, or one for zero.
                spread(j) = 1.0_dp
            end if
            z(:,j) = z(:,j)/spread(j)
            unit(j) = base(j)*spread(j)
        end do
        if (any(unit <= 0.0_dp) .or. .not. all(ieee_is_finite(unit))) return
        if (.not. all(ieee_is_finite(z))) return
        jac = sum(log(unit))
        allocate(u(p),u1(p),s(p,p),s1(p,p),delta(m),delta1(m),tau(m))
        allocate(history(0:limit),llhist(0:limit),dfhist(0:limit))
        u = matmul(w,z)
        call update_shape(z,u,w,r,s)
        call diagnostics(z,u,s,r,delta,ld,trace,ok)
        if (.not. ok) then
            out%status = mv_fit_singular
            return
        end if
        ll = average_ll(delta,w,ld,nu,p)
        obj = (1.0_dp-r)*ll-0.5_dp*r*(ld+trace)
        if (.not. ieee_is_finite(obj)) return
        history(0) = obj
        llhist(0) = out%weight_sum*(ll-jac)
        dfhist(0) = nu
        out%converged = normal
        out%status = mv_fit_budget
        if (.not. normal) then
            do it=1,limit
                ! E step: E[precision | x]. Avoid addition overflow for large df.
                tau = (1.0_dp+real(p,dp)/nu)/(1.0_dp+delta/nu)
                if (.not. all(ieee_is_finite(tau))) exit
                wt = w*tau
                denom = sum(wt)
                if (.not. ieee_is_finite(denom) .or. denom <= 0.0_dp) exit
                ! M step: the location denominator is sum(w*tau), but the
                ! shape denominator is sum(w)=1, not sum(w*tau).
                u1 = matmul(wt/denom,z)
                call update_shape(z,u1,wt,r,s1)
                call diagnostics(z,u1,s1,r,delta1,ld1,trace1,ok)
                if (.not. ok) then
                    out%status = mv_fit_singular
                    exit
                end if
                nu1 = nu
                if (estimate) call update_df(delta1,w,p,bounds,nu1)
                ll1 = average_ll(delta1,w,ld1,nu1,p)
                obj1 = (1.0_dp-r)*ll1-0.5_dp*r*(ld1+trace1)
                if (.not. ieee_is_finite(obj1)) exit
                ! Refuse an objective decrease larger than roundoff. Preserve
                ! the last valid iterate, but do not claim convergence.
                if (obj1 < obj-128.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(obj))) exit
                change = max(maxval(abs(u1-u)), maxval(abs(s1-s))/max(1.0_dp,maxval(abs(s))), &
                    abs(log(nu1)-log(nu)))
                diff = abs(obj1-obj)/max(1.0_dp,abs(obj))
                u = u1
                s = s1
                delta = delta1
                ld = ld1
                trace = trace1
                nu = nu1
                ll = ll1
                obj = obj1
                out%iterations = it
                history(it) = obj
                llhist(it) = out%weight_sum*(ll-jac)
                dfhist(it) = nu
                if (change <= threshold .and. diff <= threshold) then
                    out%converged = .true.
                    exit
                end if
            end do
        end if
        k = out%iterations
        out%df = nu
        out%df_at_bound = .false.
        if (estimate) out%df_at_bound = abs(log(nu/bounds(1))) < 1.0e-7_dp .or. &
            abs(log(nu/bounds(2))) < 1.0e-7_dp
        out%location = anchor+base*(center+spread*u)
        do j=1,p
            if (.not. ieee_is_finite(out%location(j))) &
                out%location(j) = base(j)*(anchor(j)/base(j)+center(j)+spread(j)*u(j))
        end do
        allocate(out%shape(p,p))
        do j=1,p
            do i=1,j
                out%shape(i,j) = (s(i,j)*min(unit(i),unit(j)))*max(unit(i),unit(j))
                out%shape(j,i) = out%shape(i,j)
            end do
        end do
        call out%model%init(out%location,out%shape,nu,info)
        if (info /= 0) then
            out%status = mv_fit_singular
            out%converged = .false.
            return
        end if
        allocate(out%posterior_weights(n))
        out%posterior_weights = 0.0_dp
        if (normal) then
            out%posterior_weights(rows) = 1.0_dp
        else
            out%posterior_weights(rows) = (1.0_dp+real(p,dp)/nu)/(1.0_dp+delta/nu)
        end if
        out%loglike_history = llhist(0:k)
        out%objective_history = history(0:k)
        out%df_history = dfhist(0:k)
        out%loglike = llhist(k)
        out%nparams = p+p*(p+1)/2
        if (estimate) out%nparams = out%nparams+1
        if (r == 0.0_dp .and. ieee_is_finite(out%loglike)) then
            out%aic = 2.0_dp*real(out%nparams,dp)-2.0_dp*out%loglike
            out%bic = log(out%weight_sum)*real(out%nparams,dp)-2.0_dp*out%loglike
        end if
        if (out%converged) out%status = mv_fit_success
    end function mv_elliptical_fit

    ! Objective: (1-r)*average loglik - r/2*(log det(S)+tr(S^-1)).
    ! The prior target is identity in standardized coordinates, giving
    ! a scale-equivariant diagonal target in the original coordinates.
    pure subroutine update_shape(z,u,wt,r,s)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: u(:)
        real(dp), intent(in) :: wt(:)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: s(:,:)
        real(dp) :: d(size(u))
        integer :: i,j,k
        s = 0.0_dp
        do i=1,size(wt)
            d = sqrt(wt(i))*(z(i,:)-u)
            do k=1,size(u)
                do j=1,k
                    s(j,k) = s(j,k)+d(j)*d(k)
                end do
            end do
        end do
        s = (1.0_dp-r)*s
        do k=1,size(u)
            s(k,k) = s(k,k)+r
            s(k,:k-1) = s(:k-1,k)
        end do
    end subroutine update_shape

    pure subroutine diagnostics(z,u,s,r,delta,ld,trace,ok)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: u(:)
        real(dp), intent(in) :: s(:,:)
        real(dp), intent(in) :: r
        real(dp), intent(out) :: delta(:)
        real(dp), intent(out) :: ld
        real(dp), intent(out) :: trace
        logical, intent(out) :: ok
        real(dp) :: l(size(u),size(u)), v(size(u)), e(size(u)), piv(size(u))
        integer :: i,info,p
        ok = .false.
        p = size(u)
        call cholesky_lower(s,l,info)
        if (info /= 0) return
        piv = [(l(i,i),i=1,p)]
        if (minval(piv) <= sqrt(epsilon(1.0_dp))*maxval(piv)) return
        ld = 2.0_dp*sum(log(piv))
        do i=1,size(delta)
            call solve_lower(l,z(i,:)-u,v,info)
            if (info /= 0) return
            delta(i) = dot_product(v,v)
        end do
        trace = 0.0_dp
        if (r > 0.0_dp) then
            do i=1,p
                e = 0.0_dp
                e(i) = 1.0_dp
                call solve_lower(l,e,v,info)
                if (info /= 0) return
                trace = trace+dot_product(v,v)
            end do
        end if
        ok = all(ieee_is_finite(delta)) .and. ieee_is_finite(ld) .and. ieee_is_finite(trace)
    end subroutine diagnostics

    ! Stable log Gamma ratio with a half-integer increment, as in the
    ! elliptical density module. Avoid subtracting large log gamma values.
    pure real(dp) function t_adjust(nu,p) result(a)
        real(dp), intent(in) :: nu
        integer, intent(in) :: p
        real(dp) :: z,h,inv
        integer :: j
        z = nu/2.0_dp
        h = 0.0_dp
        a = 0.0_dp
        if (mod(p,2) == 1) then
            h = 0.5_dp
            if (z >= 32.0_dp) then
                inv = 1.0_dp/z
                a = -inv/8.0_dp+inv**3/192.0_dp-inv**5/640.0_dp+17.0_dp*inv**7/14336.0_dp
            else
                a = log_gamma(z+h)-log_gamma(z)-h*log(z)
            end if
        end if
        do j=0,p/2-1
            if (real(j,dp)+h == 0.0_dp) cycle
            a = a+log1p_safe((real(j,dp)+h)/z)
        end do
    end function t_adjust

    pure real(dp) function average_ll(delta,w,ld,nu,p) result(ll)
        real(dp), intent(in) :: delta(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(in) :: ld
        real(dp), intent(in) :: nu
        integer, intent(in) :: p
        real(dp) :: q,logq,term
        integer :: i
        ll = -0.5_dp*(real(p,dp)*log2pi+ld)
        if (.not. ieee_is_finite(nu)) then
            ll = ll-0.5_dp*dot_product(w,delta)
        else
            ll = ll+t_adjust(nu,p)
            do i=1,size(w)
                if (w(i) == 0.0_dp .or. delta(i) == 0.0_dp) cycle
                q = delta(i)/nu
                if (.not. ieee_is_finite(q)) then
                    logq = log(delta(i))-log(nu)
                    term = (0.5_dp*nu+0.5_dp*real(p,dp))*logq
                else if (q < 1.0e-8_dp) then
                    term = 0.5_dp*delta(i)*(1.0_dp+real(p,dp)/nu)*(1.0_dp-0.5_dp*q+q*q/3.0_dp)
                else
                    term = (0.5_dp*nu+0.5_dp*real(p,dp))*log1p_safe(q)
                end if
                ll = ll-w(i)*term
            end do
        end if
    end function average_ll

    ! Digamma for positive arguments, recurrence and Bernoulli expansion.
    pure real(dp) function psi(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: z,b
        z = x
        v = 0.0_dp
        do while (z < 16.0_dp)
            v = v-1.0_dp/z
            z = z+1.0_dp
        end do
        b = 1.0_dp/(z*z)
        v = v+log(z)-0.5_dp/z-b*(1.0_dp/12.0_dp-b*(1.0_dp/120.0_dp- &
            b*(1.0_dp/252.0_dp-b*(1.0_dp/240.0_dp-b/132.0_dp))))
    end function psi

    ! Derivative of the adjusted log Gamma ratio with respect to log(df).
    pure real(dp) function adjust_score(nu,p) result(a)
        real(dp), intent(in) :: nu
        integer, intent(in) :: p
        real(dp) :: z,h,inv,c
        integer :: j
        z = nu/2.0_dp
        h = 0.0_dp
        a = 0.0_dp
        if (mod(p,2) == 1) then
            h = 0.5_dp
            if (z >= 32.0_dp) then
                inv = 1.0_dp/z
                a = inv/8.0_dp-inv**3/64.0_dp+inv**5/128.0_dp-119.0_dp*inv**7/14336.0_dp
            else
                a = z*(psi(z+h)-psi(z))-h
            end if
        end if
        do j=0,p/2-1
            c = real(j,dp)+h
            a = a-c/(z+c)
        end do
    end function adjust_score

    pure real(dp) function df_score(delta,w,nu,p) result(v)
        real(dp), intent(in) :: delta(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(in) :: nu
        integer, intent(in) :: p
        real(dp) :: q,d,part,frac
        integer :: i
        v = adjust_score(nu,p)
        do i=1,size(w)
            q = delta(i)/nu
            if (q < 1.0e-3_dp) then
                ! q/(1+q)-log1p(q), avoiding cancellation at large df.
                d = q*q*(-0.5_dp+q*(2.0_dp/3.0_dp+q*(-0.75_dp+q*(0.8_dp+ &
                    q*(-5.0_dp/6.0_dp+q*6.0_dp/7.0_dp)))))
                frac = q/(1.0_dp+q)
            else if (ieee_is_finite(q)) then
                frac = q/(1.0_dp+q)
                d = frac-log1p_safe(q)
            else
                frac = 1.0_dp
                d = 1.0_dp-log(delta(i))+log(nu)
            end if
            part = 0.5_dp*(real(p,dp)*frac+nu*d)
            v = v+w(i)*part
        end do
    end function df_score

    ! ECME: maximize observed likelihood over df conditional on the updated
    ! location and shape. Scan log(df) for positive-to-negative score roots,
    ! compare stationary candidates and both endpoints. A finite grid cannot
    ! guarantee finding all roots; never accept a material likelihood decrease.
    pure subroutine update_df(delta,w,p,bounds,nu)
        real(dp), intent(in) :: delta(:)
        real(dp), intent(in) :: w(:)
        integer, intent(in) :: p
        real(dp), intent(in) :: bounds(2)
        real(dp), intent(inout) :: nu
        integer, parameter :: grids = 24
        real(dp) :: a,b,c,prev,cur,fa,fb,fc,best,trial,ft,old,oldll
        integer :: i,j
        old = nu
        oldll = average_ll(delta,w,0.0_dp,nu,p)
        nu = bounds(1)
        best = average_ll(delta,w,0.0_dp,nu,p)
        trial = bounds(2)
        ft = average_ll(delta,w,0.0_dp,trial,p)
        if (ft > best) then
            best = ft
            nu = trial
        end if
        prev = log(bounds(1))
        fa = df_score(delta,w,bounds(1),p)
        do i=1,grids
            cur = log(bounds(1))+(log(bounds(2))-log(bounds(1)))*real(i,dp)/real(grids,dp)
            fb = df_score(delta,w,exp(cur),p)
            if (fa >= 0.0_dp .and. fb <= 0.0_dp) then
                a = prev
                b = cur
                do j=1,45
                    c = 0.5_dp*(a+b)
                    fc = df_score(delta,w,exp(c),p)
                    if (fc > 0.0_dp) then
                        a = c
                    else
                        b = c
                    end if
                end do
                trial = max(bounds(1),min(bounds(2),exp(0.5_dp*(a+b))))
                ft = average_ll(delta,w,0.0_dp,trial,p)
                if (ft > best) then
                    best = ft
                    nu = trial
                end if
            end if
            prev = cur
            fa = fb
        end do
        if (best < oldll-64.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(oldll))) nu = old
    end subroutine update_df
end module statsmodels_mv_elliptical_fit
