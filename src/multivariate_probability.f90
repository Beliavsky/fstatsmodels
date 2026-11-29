! SPDX-License-Identifier: MIT
! Rectangular normal and Student-t probabilities. Independent implementation
! of conditional-normal separation of variables (Genz) with shifted Halton
! quadrature; the Student-t uses the normal/chi-square scale mixture.
module statsmodels_multivariate_probability
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : quiet_nan, negative_infinity, positive_infinity, expm1_safe
    use scifort_normal, only : normal_cdf, normal_sf, normal_logcdf, normal_ppf
    use scifort_student_t, only : t_sf, t_logcdf, t_pdf
    use scifort_incomplete_beta, only : betainc
    use scifort_incomplete_gamma, only : gammaincinv
    use scifort_linalg, only : cholesky_lower
    implicit none
    private
    integer, parameter :: dp = real64, nrep = 8
    real(dp), parameter :: pi = acos(-1.0_dp), sqrt2 = sqrt(2.0_dp)
    integer, parameter, public :: mv_prob_success = 0, mv_prob_budget = 1, mv_prob_invalid = 2
    public :: mv_probability_result, mv_rectangle_probability, mvstdnormcdf, mvstdtprob, mvnormcdf
    public :: multivariate_t_rvs

    type :: mv_probability_result
        real(dp) :: probability = 0.0_dp
        real(dp) :: error = 0.0_dp ! three times the between-replicate standard error
        integer :: evaluations = 0
        integer :: status = mv_prob_invalid
        logical :: converged = .false.
    end type mv_probability_result

    interface mvstdnormcdf
        module procedure mvstdnormcdf_matrix, mvstdnormcdf_packed, mvstdnormcdf_scalar
    end interface
    interface mvstdtprob
        module procedure mvstdtprob_matrix, mvstdtprob_packed, mvstdtprob_scalar
    end interface
contains
    pure function invalid_result() result(out)
        type(mv_probability_result) :: out
        out%probability = quiet_nan(0.0_dp)
        out%error = out%probability
        out%status = mv_prob_invalid
        out%converged = .false.
        out%evaluations = 0
    end function invalid_result

    pure function exact_result(p) result(out)
        real(dp), intent(in) :: p
        type(mv_probability_result) :: out
        out%probability = max(0.0_dp,min(1.0_dp,p))
        out%error = 0.0_dp
        out%status = mv_prob_success
        out%converged = .true.
        out%evaluations = 0
    end function exact_result

    ! Central t probability from zero to x, avoiding subtraction near zero.
    pure real(dp) function t_half_central(x,df) result(p)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: df
        real(dp) :: q
        if (x <= 0.0_dp) then
            p = 0.0_dp
        else if (.not. ieee_is_finite(x)) then
            p = 0.5_dp
        else if (x < 0.5_dp*min(1.0_dp,sqrt(df))) then
            q = (x/hypot(x,sqrt(df)))**2
            if (q <= tiny(q)) then
                p = x*t_pdf(0.0_dp,df)
            else
                p = 0.5_dp*betainc(0.5_dp,df/2.0_dp,q)
            end if
        else
            p = 0.5_dp-t_sf(x,df)
        end if
    end function t_half_central

    pure real(dp) function interval_mass(a,b,df) result(p)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: df
        real(dp) :: lo,hi
        logical :: norm
        p = 0.0_dp
        if (a >= b) return
        norm = .not. ieee_is_finite(df)
        if (norm .and. max(abs(a),abs(b)) < 0.5_dp) then
            p = 0.5_dp*(erf(b/sqrt2)-erf(a/sqrt2))
        else if (.not. norm .and. max(abs(a),abs(b)) < 0.5_dp*min(1.0_dp,sqrt(df))) then
            p = sign(t_half_central(abs(b),df),b)-sign(t_half_central(abs(a),df),a)
        else if (a >= 0.0_dp .or. b <= 0.0_dp) then
            if (norm) then
                if (a >= 0.0_dp) then
                    hi = normal_logcdf(-a)
                    lo = normal_logcdf(-b)
                else
                    hi = normal_logcdf(b)
                    lo = normal_logcdf(a)
                end if
            else
                if (a >= 0.0_dp) then
                    hi = t_logcdf(-a,df)
                    lo = t_logcdf(-b,df)
                else
                    hi = t_logcdf(b,df)
                    lo = t_logcdf(a,df)
                end if
            end if
            if (.not. ieee_is_finite(hi)) return
            if (.not. ieee_is_finite(lo)) then
                p = exp(hi)
            else
                p = exp(hi)*(-expm1_safe(min(0.0_dp,lo-hi)))
            end if
        else if (norm) then
            p = 0.5_dp*(erf(b/sqrt2)-erf(a/sqrt2))
        else
            p = t_half_central(-a,df)+t_half_central(b,df)
        end if
    end function interval_mass

    ! Inverse conditional normal interval, using the smaller tail for
    ! one-sided extreme intervals. Clamp away from probability endpoints.
    pure real(dp) function truncated_normal(a,b,mass,u) result(z)
        real(dp), intent(in) :: a
        real(dp), intent(in) :: b
        real(dp), intent(in) :: mass
        real(dp), intent(in) :: u
        real(dp) :: p
        if (a >= 0.0_dp) then
            p = normal_sf(b)+(1.0_dp-u)*mass
            p = max(nearest(0.0_dp,1.0_dp),min(nearest(1.0_dp,-1.0_dp),p))
            z = -normal_ppf(p)
        else
            p = normal_cdf(a)+u*mass
            p = max(nearest(0.0_dp,1.0_dp),min(nearest(1.0_dp,-1.0_dp),p))
            z = normal_ppf(p)
        end if
        z = min(b,max(a,z))
    end function truncated_normal

    pure real(dp) function scale_bound(x,s) result(y)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: s
        y = x
        if (ieee_is_finite(x)) y = x*s
    end function scale_bound

    pure real(dp) function integrand(a,b,l,u,df,independent) result(p)
        real(dp), intent(in) :: a(:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(in) :: l(:,:)
        real(dp), intent(in) :: u(:)
        real(dp), intent(in) :: df
        logical, intent(in) :: independent
        real(dp) :: z(size(a)),scale,mu,low,high,mass,g,halfdf
        integer :: i,offset
        p = 1.0_dp
        scale = 1.0_dp
        offset = 0
        if (ieee_is_finite(df)) then
            ! W = chi-square(df)/df. Conditional on W the bounds for
            ! the correlated normal vector are a*sqrt(W), b*sqrt(W).
            halfdf = df/2.0_dp
            g = gammaincinv(halfdf,u(1))
            if (g <= tiny(g)) then
                ! Small-x leading term of the regularized gamma CDF.
                scale = exp(0.5_dp*((log(u(1))+log_gamma(1.0_dp+halfdf))/halfdf-log(halfdf)))
            else
                scale = sqrt(g/halfdf)
            end if
            if (.not. ieee_is_finite(scale)) then
                p = quiet_nan(scale)
                return
            end if
            offset = 1
        end if
        do i = 1,size(a)
            mu = 0.0_dp
            if (.not. independent) mu = dot_product(l(i,:i-1),z(:i-1))
            low = (scale_bound(a(i),scale)-mu)/l(i,i)
            high = (scale_bound(b(i),scale)-mu)/l(i,i)
            mass = interval_mass(low,high,positive_infinity(0.0_dp))
            p = p*mass
            if (p <= 0.0_dp) return
            if (i < size(a) .and. .not. independent) z(i) = truncated_normal(low,high,mass,u(i+offset))
        end do
    end function integrand

    pure subroutine prime_bases(bases)
        integer, intent(out) :: bases(:)
        integer :: n,j,c
        logical :: prime
        n = 0
        c = 2
        do while (n < size(bases))
            prime = .true.
            do j = 2,int(sqrt(real(c,dp)))
                if (mod(c,j) /= 0) cycle
                prime = .false.
                exit
            end do
            if (prime) then
                n = n+1
                bases(n) = c
            end if
            c = c+1
        end do
    end subroutine prime_bases

    pure real(dp) function radical_inverse(index,base) result(x)
        integer, intent(in) :: index
        integer, intent(in) :: base
        integer :: k
        real(dp) :: inv,factor
        k = index
        inv = 1.0_dp/real(base,dp)
        factor = inv
        x = 0.0_dp
        do while (k > 0)
            x = x+factor*real(mod(k,base),dp)
            k = k/base
            factor = factor*inv
        end do
    end function radical_inverse

    ! Local Park-Miller state: shifts reproducible and independent of
    ! the caller's intrinsic Fortran random_number stream.
    real(dp) function next_uniform(state) result(u)
        integer(int64), intent(inout) :: state
        state = modulo(48271_int64*state,2147483647_int64)
        u = real(state,dp)/2147483647.0_dp
    end function next_uniform

    function mv_rectangle_probability(lower,upper,corrcoef,df,maxpts,abseps,releps,seed) result(out)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        real(dp), intent(in) :: corrcoef(:,:)
        real(dp), intent(in), optional :: df ! +infinity or omitted: normal
        integer, intent(in), optional :: maxpts ! total across 8 replicates
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result) :: out
        real(dp), allocatable :: a(:),b(:),r(:,:),l(:,:),marg(:),shift(:,:),u(:),h(:)
        integer, allocatable :: idx(:),bases(:)
        real(dp) :: nu,atol,rtol,sums(nrep),means(nrep),value,sgn(size(lower)),tol,spread
        integer :: n,m,i,j,k,istat,limit,used,target,perrep,ndim,key
        integer(int64) :: state
        logical :: norm,orthant,independent
        out = invalid_result()
        n = size(lower)
        if (n < 1 .or. size(upper) /= n) return
        if (size(corrcoef,1) /= n .or. size(corrcoef,2) /= n) return
        if (any(ieee_is_nan(lower)) .or. any(ieee_is_nan(upper))) return
        if (any(lower > upper)) return
        if (.not. all(ieee_is_finite(corrcoef))) return
        tol = 64.0_dp*epsilon(1.0_dp)
        if (maxval(abs(corrcoef-transpose(corrcoef))) > tol) return
        do i = 1,n
            if (abs(corrcoef(i,i)-1.0_dp) > tol) return
        end do
        nu = positive_infinity(0.0_dp)
        if (present(df)) nu = df
        if (ieee_is_nan(nu) .or. nu <= 0.0_dp) return
        if (ieee_is_finite(nu)) then
            if (nu/2.0_dp <= 0.0_dp) return
        end if
        norm = .not. ieee_is_finite(nu)
        limit = 131072
        atol = 1.0e-6_dp
        rtol = 1.0e-4_dp
        if (present(maxpts)) limit = maxpts
        if (present(abseps)) atol = abseps
        if (present(releps)) rtol = releps
        if (limit < nrep .or. .not. ieee_is_finite(atol) .or. .not. ieee_is_finite(rtol)) return
        if (atol < 0.0_dp .or. rtol < 0.0_dp) return
        allocate(l(n,n),idx(n),marg(n))
        ! Validate the complete correlation matrix before removing free dimensions.
        call cholesky_lower(corrcoef,l,istat)
        if (istat /= 0) return
        if (any(lower == upper)) then
            out = exact_result(0.0_dp)
            return
        end if
        m = 0
        do i = 1,n
            if (.not. ieee_is_finite(lower(i)) .and. .not. ieee_is_finite(upper(i))) cycle
            m = m+1
            idx(m) = i
            marg(i) = interval_mass(lower(i),upper(i),nu)
        end do
        if (m == 0) then
            out = exact_result(1.0_dp)
            return
        else if (m == 1) then
            out = exact_result(marg(idx(1)))
            return
        end if
        ! Static marginal-probability ordering reduces difficult early truncations.
        do i = 2,m
            key = idx(i)
            j = i-1
            do while (j >= 1)
                if (marg(idx(j)) <= marg(key)) exit
                idx(j+1) = idx(j)
                j = j-1
            end do
            idx(j+1) = key
        end do
        a = lower(idx(:m))
        b = upper(idx(:m))
        r = corrcoef(idx(:m),idx(:m))
        independent = .true.
        orthant = .true.
        do i = 1,m
            do j = 1,i-1
                if (r(i,j) /= 0.0_dp) independent = .false.
            end do
            if (a(i) == 0.0_dp .and. .not. ieee_is_finite(b(i))) then
                sgn(i) = 1.0_dp
            else if (b(i) == 0.0_dp .and. .not. ieee_is_finite(a(i))) then
                sgn(i) = -1.0_dp
            else
                orthant = .false.
            end if
        end do
        if (independent .and. (norm .or. orthant)) then
            out = exact_result(product(marg(idx(:m))))
            return
        end if
        if (orthant .and. m <= 3) then
            value = 0.0_dp
            do i = 1,m
                do j = 1,i-1
                    value = value+asin(max(-1.0_dp,min(1.0_dp,sgn(i)*sgn(j)*r(i,j))))
                end do
            end do
            out = exact_result((1.0_dp+2.0_dp*value/pi)/2.0_dp**m)
            return
        end if
        ! Zero-threshold signs are unaffected by the positive t scale;
        ! diagonal t rectangles need only the single common scale coordinate.
        if (orthant) then
            norm = .true.
            nu = positive_infinity(0.0_dp)
        end if
        deallocate(l)
        allocate(l(m,m))
        call cholesky_lower(r,l,istat)
        if (istat /= 0) return
        ndim = m-1
        if (.not. norm) ndim = ndim+1
        if (independent) ndim = 1
        allocate(shift(ndim,nrep),bases(ndim),h(ndim),u(ndim))
        call prime_bases(bases)
        state = 1234567_int64
        if (present(seed)) state = modulo(int(seed,int64),2147483646_int64)+1_int64
        do k = 1,nrep
            do j = 1,ndim
                shift(j,k) = next_uniform(state)
            end do
        end do
        perrep = limit/nrep
        target = min(128,perrep)
        used = 0
        sums = 0.0_dp
        do
            do i = used+1,target
                do j = 1,ndim
                    h(j) = radical_inverse(i,bases(j))
                end do
                do k = 1,nrep
                    u = modulo(h+shift(:,k),1.0_dp)
                    u = max(epsilon(1.0_dp)/2.0_dp,min(nearest(1.0_dp,-1.0_dp),u))
                    value = integrand(a,b,l,u,nu,independent)
                    if (.not. ieee_is_finite(value)) then
                        out = invalid_result()
                        return
                    end if
                    sums(k) = sums(k)+value
                end do
            end do
            used = target
            means = sums/real(used,dp)
            out%probability = sum(means)/nrep
            spread = maxval(abs(means-out%probability))
            out%error = 0.0_dp
            if (spread > 0.0_dp) out%error = spread*3.0_dp* &
                sqrt(sum(((means-out%probability)/spread)**2)/real(nrep*(nrep-1),dp))
            out%evaluations = nrep*used
            ! Do not report convergence from an all-zero sample or from
            ! fewer than 128 points per replicate. Error is heuristic.
            out%converged = used >= 128 .and. out%probability > 0.0_dp .and. &
                out%error <= max(atol,rtol*out%probability)
            out%status = mv_prob_budget
            if (out%converged) then
                out%status = mv_prob_success
                exit
            end if
            if (used >= perrep) exit
            target = used+min(used,perrep-used)
        end do
    end function mv_rectangle_probability

    pure function unpack_corr(n,packed) result(r)
        integer, intent(in) :: n
        real(dp), intent(in) :: packed(:)
        real(dp) :: r(n,n)
        integer :: i,j,k
        r = quiet_nan(0.0_dp)
        if (size(packed,kind=int64) /= int(n,int64)*(n-1)/2) return
        r = 0.0_dp
        k = 0
        do i = 1,n
            r(i,i) = 1.0_dp
            do j = 1,i-1
                k = k+1
                r(i,j) = packed(k)
                r(j,i) = packed(k)
            end do
        end do
    end function unpack_corr

    function mvstdnormcdf_matrix(lower,upper,corrcoef,maxpts,abseps,releps,seed,info) result(p)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        real(dp), intent(in) :: corrcoef(:,:)
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p
        type(mv_probability_result) :: out
        out = mv_rectangle_probability(lower,upper,corrcoef, &
            maxpts=maxpts,abseps=abseps,releps=releps,seed=seed)
        p = out%probability
        if (present(info)) info = out
    end function mvstdnormcdf_matrix

    function mvstdnormcdf_packed(lower,upper,corrcoef,maxpts,abseps,releps,seed,info) result(p)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        real(dp), intent(in) :: corrcoef(:)
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p
        type(mv_probability_result) :: out
        out = mv_rectangle_probability(lower,upper,unpack_corr(size(lower),corrcoef), &
            maxpts=maxpts,abseps=abseps,releps=releps,seed=seed)
        p = out%probability
        if (present(info)) info = out
    end function mvstdnormcdf_packed

    function mvstdnormcdf_scalar(lower,upper,corrcoef,maxpts,abseps,releps,seed,info) result(p)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        real(dp), intent(in) :: corrcoef
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p
        type(mv_probability_result) :: out
        out = invalid_result()
        if (size(lower) == 2) &
            out = mv_rectangle_probability(lower,upper,unpack_corr(size(lower),[corrcoef]), &
            maxpts=maxpts,abseps=abseps,releps=releps,seed=seed)
        p = out%probability
        if (present(info)) info = out
    end function mvstdnormcdf_scalar

    function mvstdtprob_matrix(lower,upper,corrcoef,df,maxpts,abseps,releps,seed,info) result(p)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        real(dp), intent(in) :: corrcoef(:,:)
        real(dp), intent(in) :: df
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p
        type(mv_probability_result) :: out
        out = mv_rectangle_probability(lower,upper,corrcoef,df=df, &
            maxpts=maxpts,abseps=abseps,releps=releps,seed=seed)
        p = out%probability
        if (present(info)) info = out
    end function mvstdtprob_matrix

    function mvstdtprob_packed(lower,upper,corrcoef,df,maxpts,abseps,releps,seed,info) result(p)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        real(dp), intent(in) :: corrcoef(:)
        real(dp), intent(in) :: df
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p
        type(mv_probability_result) :: out
        out = mv_rectangle_probability(lower,upper,unpack_corr(size(lower),corrcoef),df=df, &
            maxpts=maxpts,abseps=abseps,releps=releps,seed=seed)
        p = out%probability
        if (present(info)) info = out
    end function mvstdtprob_packed

    function mvstdtprob_scalar(lower,upper,corrcoef,df,maxpts,abseps,releps,seed,info) result(p)
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        real(dp), intent(in) :: corrcoef
        real(dp), intent(in) :: df
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p
        type(mv_probability_result) :: out
        out = invalid_result()
        if (size(lower) == 2) &
            out = mv_rectangle_probability(lower,upper,unpack_corr(size(lower),[corrcoef]),df=df, &
            maxpts=maxpts,abseps=abseps,releps=releps,seed=seed)
        p = out%probability
        if (present(info)) info = out
    end function mvstdtprob_scalar

    function mvnormcdf(upper,mu,cov,lower,maxpts,abseps,releps,seed,info) result(p)
        real(dp), intent(in) :: upper(:)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: cov(:,:)
        real(dp), intent(in), optional :: lower(:)
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p
        type(mv_probability_result) :: out
        real(dp) :: s(size(mu)),r(size(mu),size(mu)),a(size(mu)),b(size(mu))
        integer :: i,n
        n = size(mu)
        out = invalid_result()
        valid: block
            if (n < 1 .or. size(upper) /= n .or. any(shape(cov) /= n)) exit valid
            if (.not. all(ieee_is_finite(mu)) .or. .not. all(ieee_is_finite(cov))) exit valid
            do i = 1,n
                if (cov(i,i) <= 0.0_dp) exit valid
                s(i) = sqrt(cov(i,i))
            end do
            do i = 1,n
                r(:,i) = (cov(:,i)/s(i))/s
            end do
            a = negative_infinity(0.0_dp)
            if (present(lower)) then
                if (size(lower) /= n) exit valid
                a = (lower-mu)/s
            end if
            b = (upper-mu)/s
            out = mv_rectangle_probability(a,b,r,maxpts=maxpts,abseps=abseps,releps=releps,seed=seed)
        end block valid
        p = out%probability
        if (present(info)) info = out
    end function mvnormcdf

    real(dp) function gaussian_draw() result(x)
        real(dp) :: u(2)
        call random_number(u)
        x = sqrt(-2.0_dp*log(max(u(1),tiny(1.0_dp))))*cos(2.0_dp*pi*u(2))
    end function gaussian_draw

    ! Marsaglia-Tsang gamma sampler; logarithm avoids small-shape underflow.
    recursive real(dp) function log_gamma_draw(a) result(x)
        real(dp), intent(in) :: a
        real(dp) :: d,c,z,v,u
        if (a < 1.0_dp) then
            call random_number(u)
            x = log_gamma_draw(a+1.0_dp)+log(max(u,tiny(u)))/a
            return
        end if
        d = a-1.0_dp/3.0_dp
        c = (1.0_dp/3.0_dp)/sqrt(d)
        do
            z = gaussian_draw()
            v = 1.0_dp+c*z
            if (v <= 0.0_dp) cycle
            v = v**3
            call random_number(u)
            if (u < 1.0_dp-0.0331_dp*z**4) exit
            if (log(max(u,tiny(u))) < 0.5_dp*z*z+d*(1.0_dp-v+log(v))) exit
        end do
        x = log(d)+log(v)
    end function log_gamma_draw

    subroutine multivariate_t_rvs(mu,shape,df,draws,status)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: shape(:,:) ! scale matrix, not covariance
        real(dp), intent(in) :: df
        real(dp), intent(out) :: draws(:,:) ! (number of draws, dimension)
        integer, intent(out) :: status
        real(dp) :: l(size(mu),size(mu)),z(size(mu)),x(size(mu)),lg,scale
        integer :: n,i,j,istat
        status = mv_prob_invalid
        draws = quiet_nan(0.0_dp)
        n = size(mu)
        if (n < 1 .or. size(draws,2) /= n) return
        if (size(shape,1) /= n .or. size(shape,2) /= n) return
        if (.not. all(ieee_is_finite(mu)) .or. .not. all(ieee_is_finite(shape))) return
        if (ieee_is_nan(df) .or. df <= 0.0_dp) return
        if (ieee_is_finite(df)) then
            if (df/2.0_dp <= 0.0_dp) return
        end if
        scale = maxval(abs(shape))
        if (scale <= 0.0_dp) return
        if (maxval(abs(shape/scale-transpose(shape)/scale)) > 64.0_dp*epsilon(scale)) return
        call cholesky_lower(shape,l,istat)
        if (istat /= 0) return
        do i = 1,size(draws,1)
            do j = 1,n
                z(j) = gaussian_draw()
            end do
            x = matmul(l,z)
            if (ieee_is_finite(df)) then
                lg = 0.5_dp*(log(df/2.0_dp)-log_gamma_draw(df/2.0_dp))
                do j = 1,n
                    if (x(j) /= 0.0_dp) x(j) = sign(exp(log(abs(x(j)))+lg),x(j))
                end do
            end if
            draws(i,:) = mu+x
        end do
        status = mv_prob_success
    end subroutine multivariate_t_rvs
end module statsmodels_multivariate_probability
