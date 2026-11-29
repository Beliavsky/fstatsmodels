! SPDX-License-Identifier: MIT
! Orthogonal-series density estimation, independent implementation of the
! projection estimator used by statsmodels DensityOrthoPoly (sandbox).
module statsmodels_density_orthopoly
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64, max_terms = 256
    real(dp), parameter :: pi = acos(-1.0_dp), sqrt2 = sqrt(2.0_dp)
    ! Positive nodes and weights of the eight-point Gauss-Legendre rule.
    real(dp), parameter :: nodes(4) = [0.1834346424956498_dp, 0.5255324099163290_dp, &
        0.7966664774136267_dp, 0.9602898564975363_dp]
    real(dp), parameter :: weights(4) = [0.3626837833783620_dp, 0.3137066458778873_dp, &
        0.2223810344533745_dp, 0.1012285362903763_dp]
    public :: density_orthopoly_fit, density_orthopoly_select, orthopoly_vander
    public :: density_orthopoly_results, density_orthopoly_selection

    type :: density_orthopoly_results
        integer :: status = 1, nobs = 0, order = 0
        character(len=180) :: message = 'Not fitted'
        character(len=16) :: basis = 'fourier'
        real(dp) :: limits(2) = 0.0_dp, domain(2) = 0.0_dp, jacobian = 0.0_dp
        real(dp), allocatable :: coeffs(:)
        logical :: nonnegative = .false., normalize = .true.
        real(dp) :: raw_mass = 0.0_dp, mass_before_normalization = 0.0_dp
        real(dp) :: normalization_factor = 1.0_dp, integral = 0.0_dp
        real(dp) :: lscv = 0.0_dp
    contains
        procedure :: evaluate => density_evaluate
    end type density_orthopoly_results

    type :: density_orthopoly_selection
        integer :: status = 1, best_order = 0
        character(len=180) :: message = 'Not selected'
        integer, allocatable :: orders(:)
        real(dp), allocatable :: scores(:)
        type(density_orthopoly_results) :: fit
    end type density_orthopoly_selection
contains
    function density_orthopoly_fit(x,order,basis,limits,offsetfactor,nonnegative,normalize) result(res)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: order
        character(len=*), intent(in), optional :: basis
        real(dp), intent(in), optional :: limits(2)
        real(dp), intent(in), optional :: offsetfactor
        logical, intent(in), optional :: nonnegative
        logical, intent(in), optional :: normalize
        type(density_orthopoly_results) :: res
        real(dp), allocatable :: scores(:)
        integer :: m

        m = 5
        if (present(order)) m = order
        call projection(x,m,res,scores,basis,limits,offsetfactor,nonnegative,normalize)
        if (res%status /= 0) return
        res%lscv = scores(m)
        call finish_fit(res)
    end function density_orthopoly_fit

    function density_orthopoly_select(x,max_order,min_order,basis,limits,offsetfactor,nonnegative,normalize) result(sel)
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: max_order
        integer, intent(in), optional :: min_order
        character(len=*), intent(in), optional :: basis
        real(dp), intent(in), optional :: limits(2)
        real(dp), intent(in), optional :: offsetfactor
        logical, intent(in), optional :: nonnegative
        logical, intent(in), optional :: normalize
        type(density_orthopoly_selection) :: sel
        real(dp), allocatable :: allscores(:), coeff(:)
        integer :: lo, hi, j

        lo = 1
        hi = 30
        if (present(min_order)) lo = min_order
        if (present(max_order)) hi = max_order
        if (lo < 1 .or. hi < lo .or. hi > max_terms) then
            sel%message = 'Require 1 <= min_order <= max_order <= 256'
            return
        end if
        call projection(x,hi,sel%fit,allscores,basis,limits,offsetfactor,nonnegative,normalize)
        if (sel%fit%status /= 0) then
            sel%status = sel%fit%status
            sel%message = sel%fit%message
            return
        end if
        sel%orders = [(j,j=lo,hi)]
        sel%scores = allscores(lo:hi)
        sel%best_order = lo - 1 + minloc(sel%scores,dim=1)
        j = sel%best_order
        coeff = sel%fit%coeffs(:j)
        call move_alloc(coeff,sel%fit%coeffs)
        sel%fit%order = j
        sel%fit%lscv = allscores(j)
        call finish_fit(sel%fit)
        sel%status = sel%fit%status
        sel%message = sel%fit%message
    end function density_orthopoly_select

    subroutine basis_options(basis,name,domain,padding,status)
        character(len=*), intent(in) :: basis
        character(len=*), intent(out) :: name
        real(dp), intent(out) :: domain(2)
        real(dp), intent(out) :: padding
        integer, intent(out) :: status

        status = 0
        padding = 0.0_dp
        domain = [-1.0_dp,1.0_dp]
        name = trim(basis)
        select case(trim(basis))
        case('fourier','fpoly')
            name = 'fourier'
            domain = [0.0_dp,1.0_dp]
        case('fourier2','f2poly')
            name = 'fourier2'
            domain = [0.0_dp,pi]
        case('legendre')
        case('chebyshev','chebyt')
            name = 'chebyshev'
            padding = 0.01_dp
        case('hermite','hpoly')
            name = 'hermite'
            domain = [-6.0_dp,6.0_dp]
            padding = 0.5_dp
        case default
            status = 1
        end select
    end subroutine basis_options

    ! Orthonormal functions with respect to Lebesgue measure, not the usual
    ! weighted Chebyshev/Hermite polynomials. Stable normalized recurrences.
    subroutine basis_row(t,basis,v)
        real(dp), intent(in) :: t
        character(len=*), intent(in) :: basis
        real(dp), intent(out) :: v(:)
        real(dp) :: a, b, c, r, theta
        integer :: j, k, m

        m = size(v)
        select case(basis)
        case('fourier','fourier2')
            theta = t
            r = 1.0_dp
            if (basis == 'fourier') theta = pi*t
            if (basis == 'fourier2') r = 1.0_dp/sqrt(pi)
            v(1) = r
            do j = 2,m
                v(j) = r*sqrt2*cos(real(j-1,dp)*theta)
            end do
        case('legendre')
            a = 1.0_dp
            v(1) = a/sqrt2
            b = t
            if (m >= 2) v(2) = sqrt(1.5_dp)*b
            do j = 3,m
                k = j-1
                c = (real(2*k-1,dp)*t*b-real(k-1,dp)*a)/real(k,dp)
                v(j) = sqrt(real(2*k+1,dp)/2.0_dp)*c
                a = b
                b = c
            end do
        case('chebyshev')
            r = 1.0_dp/(sqrt(pi)*sqrt(sqrt((1.0_dp-t)*(1.0_dp+t))))
            theta = acos(t)
            v(1) = r
            do j = 2,m
                v(j) = r*sqrt2*cos(real(j-1,dp)*theta)
            end do
        case('hermite')
            v(1) = exp(-0.5_dp*t*t)/sqrt(sqrt(pi))
            if (m >= 2) v(2) = sqrt2*t*v(1)
            do j = 3,m
                k = j-1
                v(j) = sqrt(2.0_dp/real(k,dp))*t*v(j-1)-sqrt(real(k-1,dp)/real(k,dp))*v(j-2)
            end do
        end select
    end subroutine basis_row

    subroutine orthopoly_vander(x,order,basis,values,status)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: order
        character(len=*), intent(in) :: basis
        real(dp), allocatable, intent(out) :: values(:,:)
        integer, intent(out) :: status
        character(len=16) :: name
        real(dp) :: domain(2), padding
        integer :: i

        call basis_options(basis,name,domain,padding,status)
        if (status /= 0) return
        status = 1
        if (order < 1 .or. order > max_terms) return
        if (.not.all(ieee_is_finite(x))) return
        if (any(x < domain(1)) .or. any(x > domain(2))) return
        if (name == 'chebyshev') then
            if (any(x <= domain(1)) .or. any(x >= domain(2))) return
        end if
        allocate(values(size(x),order))
        do i = 1,size(x)
            call basis_row(x(i),name,values(i,:))
        end do
        if (.not.all(ieee_is_finite(values))) then
            deallocate(values)
            status = 2
            return
        end if
        status = 0
    end subroutine orthopoly_vander

    subroutine projection(x,m,res,scores,basis,limits,offsetfactor,nonnegative,normalize)
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: m
        type(density_orthopoly_results), intent(out) :: res
        real(dp), allocatable, intent(out) :: scores(:)
        character(len=*), intent(in), optional :: basis
        real(dp), intent(in), optional :: limits(2)
        real(dp), intent(in), optional :: offsetfactor
        logical, intent(in), optional :: nonnegative
        logical, intent(in), optional :: normalize
        real(dp) :: pad, xmin, xmax, width, dwidth, t, n, loo, ise
        real(dp) :: v(max(1,min(m,max_terms))), means(max(1,min(m,max_terms)))
        real(dp) :: squares(max(1,min(m,max_terms))), norms(max(1,min(m,max_terms)))
        integer :: i, j, st
        character(len=16) :: name

        res%nobs = size(x)
        res%order = m
        if (size(x) < 2 .or. m < 1 .or. m > max_terms) then
            res%message = 'Require at least two observations and 1 <= order <= 256'
            return
        end if
        if (.not.all(ieee_is_finite(x))) then
            res%message = 'Nonfinite observations'
            return
        end if
        name = 'fourier'
        if (present(basis)) then
            call basis_options(basis,name,res%domain,pad,st)
        else
            call basis_options('fourier',name,res%domain,pad,st)
        end if
        if (st /= 0) then
            res%message = 'Unknown basis'
            return
        end if
        res%basis = name
        if (present(nonnegative)) res%nonnegative = nonnegative
        if (present(normalize)) res%normalize = normalize
        if (present(offsetfactor)) pad = offsetfactor
        if (.not.ieee_is_finite(pad) .or. pad < 0.0_dp) then
            res%message = 'Require finite nonnegative offsetfactor'
            return
        end if
        xmin = minval(x)
        xmax = maxval(x)
        if (present(limits)) then
            res%limits = limits
        else
            width = xmax-xmin
            if (width <= 0.0_dp .or. .not.ieee_is_finite(width)) then
                res%message = 'Automatic limits require a finite, positive sample range'
                return
            end if
            res%limits = [xmin-pad*width,xmax+pad*width]
        end if
        if (.not.all(ieee_is_finite(res%limits))) then
            res%message = 'Nonfinite limits'
            return
        end if
        width = res%limits(2)-res%limits(1)
        if (width <= 0.0_dp .or. .not.ieee_is_finite(width)) then
            res%message = 'Limits must have finite positive width'
            return
        end if
        if (xmin < res%limits(1) .or. xmax > res%limits(2)) then
            res%message = 'Observations lie outside limits'
            return
        end if
        dwidth = res%domain(2)-res%domain(1)
        res%jacobian = dwidth/width
        if (res%jacobian <= 0.0_dp .or. .not.ieee_is_finite(res%jacobian)) then
            res%message = 'Invalid transformation Jacobian'
            return
        end if
        n = real(size(x),dp)
        means = 0.0_dp
        squares = 0.0_dp
        do i = 1,size(x)
            t = transform(x(i),res)
            if (name == 'chebyshev') then
                if (abs(t) >= 1.0_dp) then
                    res%message = 'Chebyshev observations must transform strictly inside (-1,1)'
                    return
                end if
            end if
            call basis_row(t,name,v)
            means = means+v/n
            squares = squares+(v*v)/n
        end do
        res%coeffs = means
        if (name == 'hermite') then
            call hermite_prefix_norms(means,norms)
        else
            ! All other bases are orthonormal on their entire finite domain.
            ise = 0.0_dp
            do j = 1,m
                ise = ise+means(j)**2
                norms(j) = ise
            end do
        end if
        allocate(scores(m))
        loo = 0.0_dp
        do j = 1,m
            ! Mean of the deleted-point predictions for each prefix, using
            ! (sum_i phi_i)^2 - sum_i phi_i^2, without n separate refits.
            loo = loo+means(j)**2+(means(j)**2-squares(j))/(n-1.0_dp)
            scores(j) = res%jacobian*(norms(j)-2.0_dp*loo)
        end do
        if (.not.all(ieee_is_finite(scores)) .or. .not.all(ieee_is_finite(means))) then
            res%status = 2
            res%message = 'Nonfinite projection or cross-validation score'
            return
        end if
        res%status = 0
        res%message = 'OK'
    end subroutine projection

    real(dp) function transform(x,res) result(t)
        real(dp), intent(in) :: x
        type(density_orthopoly_results), intent(in) :: res
        real(dp) :: frac
        frac = (x-res%limits(1))/(res%limits(2)-res%limits(1))
        t = res%domain(1)+(res%domain(2)-res%domain(1))*frac
        t = max(res%domain(1),min(res%domain(2),t))
    end function transform

    ! Hermite functions are orthonormal on R, not [-6,6]. Compute the
    ! squared norm of every prefix on the actual finite support together.
    subroutine hermite_prefix_norms(c,norms)
        real(dp), intent(in) :: c(:)
        real(dp), intent(out) :: norms(:)
        integer :: panels, i, j, k, sign
        real(dp) :: h, mid, t, v(size(c)), accum

        panels = max(32,2*size(c))
        h = 12.0_dp/real(panels,dp)
        norms = 0.0_dp
        do i = 1,panels
            mid = -6.0_dp+(real(i,dp)-0.5_dp)*h
            do j = 1,4
                do sign = -1,1,2
                    t = mid+real(sign,dp)*0.5_dp*h*nodes(j)
                    call basis_row(t,'hermite',v)
                    accum = 0.0_dp
                    do k = 1,size(c)
                        accum = accum+c(k)*v(k)
                        norms(k) = norms(k)+weights(j)*0.5_dp*h*accum**2
                    end do
                end do
            end do
        end do
    end subroutine hermite_prefix_norms

    subroutine finish_fit(res)
        type(density_orthopoly_results), intent(inout) :: res
        logical :: ok
        call masses(res%coeffs,res%basis,res%domain,res%nonnegative,res%raw_mass,res%mass_before_normalization,ok)
        if (.not.ok) then
            res%status = 2
            res%message = 'Density mass quadrature did not converge'
            return
        end if
        res%normalization_factor = 1.0_dp
        if (res%normalize) then
            if (res%mass_before_normalization <= 0.0_dp) then
                res%status = 2
                res%message = 'Cannot normalize a nonpositive integral'
                return
            end if
            res%normalization_factor = 1.0_dp/res%mass_before_normalization
        end if
        res%integral = res%mass_before_normalization*res%normalization_factor
        if (.not.ieee_is_finite(res%normalization_factor) .or. .not.ieee_is_finite(res%integral)) then
            res%status = 2
            res%message = 'Nonfinite normalization'
        end if
    end subroutine finish_fit

    subroutine masses(c,basis,domain,clip,raw,mass,ok)
        real(dp), intent(in) :: c(:)
        character(len=*), intent(in) :: basis
        real(dp), intent(in) :: domain(2)
        logical, intent(in) :: clip
        real(dp), intent(out) :: raw
        real(dp), intent(out) :: mass
        logical, intent(out) :: ok
        real(dp) :: a,b,mid,whole(2),parts(2),total(2),tol,fa,fb,fm,jac,q1(2),q2(2)
        integer :: i,panels
        logical :: good,good2

        ok = .true.
        ! The constant basis integrates to sqrt(domain width); all other
        ! Fourier and Legendre terms integrate to zero exactly.
        if (.not.clip .and. (basis == 'fourier' .or. basis == 'fourier2' .or. basis == 'legendre')) then
            raw = c(1)*sqrt(domain(2)-domain(1))
            mass = raw
            ok = ieee_is_finite(raw)
            return
        end if
        panels = max(32,4*size(c))
        if (clip) panels = max(128,16*size(c))
        total = 0.0_dp
        tol = 2.0e-10_dp/real(panels,dp)
        do i = 1,panels
            a = real(i-1,dp)/real(panels,dp)
            b = real(i,dp)/real(panels,dp)
            if (clip) then
                ! Explicitly bracket crossings on a dense mesh before
                ! quadrature. Gauss rules alone can miss a small lobe near
                ! a panel edge when both sets of nodes miss the crossing.
                mid = 0.5_dp*(a+b)
                call mass_point(a,c,basis,domain,fa,jac)
                call mass_point(mid,c,basis,domain,fm,jac)
                call mass_point(b,c,basis,domain,fb,jac)
                call mass_segment(a,mid,fa,fm,c,basis,domain,0.5_dp*tol,q1,good)
                call mass_segment(mid,b,fm,fb,c,basis,domain,0.5_dp*tol,q2,good2)
                parts = q1+q2
                good = good .and. good2
            else
                call mass_rule(a,b,c,basis,domain,clip,whole)
                call mass_adapt(a,b,c,basis,domain,clip,whole,tol,0,parts,good)
            end if
            if (.not.good) ok = .false.
            total = total+parts
        end do
        raw = total(1)
        mass = total(2)
        if (basis == 'fourier' .or. basis == 'fourier2' .or. basis == 'legendre') then
            raw = c(1)*sqrt(domain(2)-domain(1))
        end if
        ok = ok .and. all(ieee_is_finite(total))
    end subroutine masses

    subroutine mass_point(s,c,basis,domain,f,jac)
        real(dp), intent(in) :: s
        real(dp), intent(in) :: c(:)
        character(len=*), intent(in) :: basis
        real(dp), intent(in) :: domain(2)
        real(dp), intent(out) :: f
        real(dp), intent(out) :: jac
        real(dp) :: t,theta,angle,sine,v(size(c))
        integer :: k

        if (basis == 'chebyshev') then
            ! t = cos(theta), theta = pi*s^2*(3-2*s). In this
            ! variable phi*dt is regular at both endpoints. Evaluate
            ! directly, avoiding cos(theta) rounding to +/-1.
            t = min(s,1.0_dp-s)
            angle = pi*t*t*(3.0_dp-2.0_dp*t)
            sine = sin(angle)
            theta = angle
            if (s > 0.5_dp) theta = pi-angle
            v(1) = 1.0_dp/sqrt(pi)
            do k = 2,size(c)
                v(k) = sqrt2*cos(real(k-1,dp)*theta)/sqrt(pi)
            end do
            jac = sqrt(sine)*6.0_dp*pi*s*(1.0_dp-s)
        else
            jac = domain(2)-domain(1)
            t = domain(1)+jac*s
            call basis_row(t,basis,v)
        end if
        f = dot_product(c,v)
    end subroutine mass_point

    subroutine mass_segment(a,b,fa,fb,c,basis,domain,tol,val,ok)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: fa
        real(dp), intent(in) :: fb
        real(dp), intent(in) :: c(:)
        character(len=*), intent(in) :: basis
        real(dp), intent(in) :: domain(2)
        real(dp), intent(in) :: tol
        real(dp), intent(out) :: val(2)
        logical, intent(out) :: ok
        real(dp) :: l,r,root,f,jac,whole(2),q1(2),q2(2)
        logical :: ok1,ok2
        integer :: i

        if ((fa < 0.0_dp .and. fb > 0.0_dp) .or. (fa > 0.0_dp .and. fb < 0.0_dp)) then
            l = a
            r = b
            do i = 1,60
                root = 0.5_dp*(l+r)
                if (root <= l .or. root >= r) exit
                call mass_point(root,c,basis,domain,f,jac)
                if (f == 0.0_dp) exit
                if ((f < 0.0_dp) .eqv. (fa < 0.0_dp)) then
                    l = root
                else
                    r = root
                end if
                if (r-l <= 8.0_dp*epsilon(1.0_dp)) exit
            end do
            root = 0.5_dp*(l+r)
            ! If we landed exactly on a zero, preserve that root.
            ! The interval has negligible width at ordinary convergence.
            call mass_rule(a,root,c,basis,domain,.true.,whole)
            call mass_adapt(a,root,c,basis,domain,.true.,whole,0.5_dp*tol,0,q1,ok1)
            call mass_rule(root,b,c,basis,domain,.true.,whole)
            call mass_adapt(root,b,c,basis,domain,.true.,whole,0.5_dp*tol,0,q2,ok2)
            val = q1+q2
            ok = ok1 .and. ok2
        else
            call mass_rule(a,b,c,basis,domain,.true.,whole)
            call mass_adapt(a,b,c,basis,domain,.true.,whole,tol,0,val,ok)
        end if
    end subroutine mass_segment

    subroutine mass_rule(a,b,c,basis,domain,clip,val)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: c(:)
        character(len=*), intent(in) :: basis
        real(dp), intent(in) :: domain(2)
        logical, intent(in) :: clip
        real(dp), intent(out) :: val(2)
        real(dp) :: s,h,mid,jac,f
        integer :: j,sgn

        h = 0.5_dp*(b-a)
        mid = 0.5_dp*(a+b)
        val = 0.0_dp
        do j = 1,4
            do sgn = -1,1,2
                s = mid+real(sgn,dp)*h*nodes(j)
                call mass_point(s,c,basis,domain,f,jac)
                f = f*jac
                val(1) = val(1)+weights(j)*f
                if (clip) f = max(0.0_dp,f)
                val(2) = val(2)+weights(j)*f
            end do
        end do
        val = h*val
    end subroutine mass_rule

    recursive subroutine mass_adapt(a,b,c,basis,domain,clip,whole,tol,depth,val,ok)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: c(:)
        character(len=*), intent(in) :: basis
        real(dp), intent(in) :: domain(2)
        logical, intent(in) :: clip
        real(dp), intent(in) :: whole(2)
        real(dp), intent(in) :: tol
        integer, intent(in) :: depth
        real(dp), intent(out) :: val(2)
        logical, intent(out) :: ok
        real(dp) :: mid,left(2),right(2),q1(2),q2(2)
        logical :: ok1,ok2

        mid = 0.5_dp*(a+b)
        call mass_rule(a,mid,c,basis,domain,clip,left)
        call mass_rule(mid,b,c,basis,domain,clip,right)
        val = left+right
        ok = all(ieee_is_finite(val))
        if (.not.ok) return
        if (all(abs(val-whole) <= max(tol,5.0e-14_dp)*(1.0_dp+abs(val)))) return
        if (depth >= 24) then
            ok = .false.
            return
        end if
        call mass_adapt(a,mid,c,basis,domain,clip,left,0.5_dp*tol,depth+1,q1,ok1)
        call mass_adapt(mid,b,c,basis,domain,clip,right,0.5_dp*tol,depth+1,q2,ok2)
        val = q1+q2
        ok = ok1 .and. ok2
    end subroutine mass_adapt

    subroutine density_evaluate(self,x,density,status,order)
        class(density_orthopoly_results), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp), allocatable, intent(out) :: density(:)
        integer, intent(out) :: status
        integer, intent(in), optional :: order
        integer :: m,i
        real(dp) :: t,f,raw,mass,factor
        real(dp), allocatable :: v(:)
        logical :: ok

        status = 1
        if (self%status /= 0 .or. .not.allocated(self%coeffs)) return
        if (.not.all(ieee_is_finite(x))) return
        m = self%order
        if (present(order)) m = order
        if (m < 1 .or. m > self%order) return
        factor = self%normalization_factor
        if (m /= self%order .and. self%normalize) then
            call masses(self%coeffs(:m),self%basis,self%domain,self%nonnegative,raw,mass,ok)
            if (.not.ok .or. mass <= 0.0_dp) then
                status = 2
                return
            end if
            factor = 1.0_dp/mass
        end if
        allocate(v(m),density(size(x)))
        density = 0.0_dp
        do i = 1,size(x)
            if (x(i) < self%limits(1) .or. x(i) > self%limits(2)) cycle
            t = transform(x(i),self)
            ! The Chebyshev functions are singular at +/-1. Assign zero
            ! exactly at those measure-zero points; interior limits can diverge.
            if (self%basis == 'chebyshev' .and. abs(t) >= 1.0_dp) cycle
            call basis_row(t,self%basis,v)
            f = dot_product(self%coeffs(:m),v)
            if (self%nonnegative) f = max(0.0_dp,f)
            density(i) = (f*factor)*self%jacobian
        end do
        if (.not.all(ieee_is_finite(density))) then
            status = 2
            deallocate(density)
            return
        end if
        status = 0
    end subroutine density_evaluate
end module statsmodels_density_orthopoly
