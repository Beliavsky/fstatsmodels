! SPDX-License-Identifier: MIT
! Based on the distribution interfaces in statsmodels.sandbox.distributions.mv_normal.
! Independent implementation using a scaled Cholesky factor and conditional t formulas.
module statsmodels_mv_elliptical
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    use scifort_math, only : quiet_nan, positive_infinity, negative_infinity, log1pexp
    use scifort_linalg, only : cholesky_lower, solve_lower
    use statsmodels_multivariate_probability, only : mv_rectangle_probability, mv_probability_result, &
        multivariate_t_rvs, mv_prob_success, mv_prob_invalid
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: log2pi = log(2.0_dp*acos(-1.0_dp))
    public :: mv_elliptical_distribution, mvnormal, mvt

    type :: mv_elliptical_distribution
        private
        real(dp), allocatable :: mu(:), sigma(:,:), scales(:), correlation(:,:), chol(:,:)
        real(dp) :: nu = 0.0_dp, logdet = 0.0_dp
        integer :: n = 0
    contains
        procedure :: init => elliptical_init
        procedure :: valid => elliptical_valid
        procedure :: dimension => elliptical_dimension
        procedure :: df => elliptical_df
        procedure :: location => elliptical_location
        procedure :: shape => elliptical_shape
        procedure :: mean => elliptical_mean
        procedure :: cov => elliptical_cov
        procedure :: corr => elliptical_corr
        procedure :: std => elliptical_std
        procedure :: std_sigma => elliptical_std_sigma
        procedure :: logdet_shape => elliptical_logdet
        procedure, private :: logpdf_one, logpdf_batch
        generic :: logpdf => logpdf_one, logpdf_batch
        procedure, private :: pdf_one, pdf_batch
        generic :: pdf => pdf_one, pdf_batch
        procedure :: mahalanobis2
        procedure :: whiten
        procedure :: standardize
        procedure :: normalize
        procedure :: standardized
        procedure :: normalized
        procedure :: marginal
        procedure :: conditional
        procedure :: affine_transformed
        procedure :: rectangle_probability
        procedure :: cdf
        procedure :: sf
        procedure :: rvs
    end type mv_elliptical_distribution
contains
    pure subroutine elliptical_init(self, location, shape, df, status)
        class(mv_elliptical_distribution), intent(inout) :: self
        real(dp), intent(in) :: location(:)
        real(dp), intent(in) :: shape(:,:)
        real(dp), intent(in), optional :: df
        integer, intent(out), optional :: status
        integer :: n,i,j,info
        real(dp) :: nu,a,b,v
        real(dp), allocatable :: s(:),c(:,:),l(:,:)
        self%n = 0
        self%nu = 0.0_dp
        self%logdet = 0.0_dp
        if (allocated(self%mu)) deallocate(self%mu,self%sigma,self%scales,self%correlation,self%chol)
        if (present(status)) status = mv_prob_invalid
        n = size(location)
        if (n < 1 .or. size(shape,1) /= n .or. size(shape,2) /= n) return
        if (.not. all(ieee_is_finite(location)) .or. .not. all(ieee_is_finite(shape))) return
        nu = positive_infinity(0.0_dp)
        if (present(df)) nu = df
        if (ieee_is_nan(nu) .or. nu <= 0.0_dp) return
        if (nu/2.0_dp <= 0.0_dp) return
        allocate(s(n),c(n,n),l(n,n))
        do i=1,n
            if (shape(i,i) <= 0.0_dp) return
            s(i) = sqrt(shape(i,i))
        end do
        do i=1,n
            c(i,i) = 1.0_dp
            do j=1,i-1
                ! Divide by the larger scale first, avoiding overflow in the product.
                a = (shape(i,j)/max(s(i),s(j)))/min(s(i),s(j))
                b = (shape(j,i)/max(s(i),s(j)))/min(s(i),s(j))
                if (.not. ieee_is_finite(a) .or. .not. ieee_is_finite(b)) return
                if (abs(a)>1.0_dp .or. abs(b)>1.0_dp) return
                if (abs(a-b)>64.0_dp*epsilon(1.0_dp)) return
                v = 0.5_dp*a+0.5_dp*b
                c(i,j) = v
                c(j,i) = v
            end do
        end do
        call cholesky_lower(c,l,info)
        if (info /= 0) return
        self%mu = location
        self%sigma = 0.5_dp*shape+0.5_dp*transpose(shape)
        ! Preserve even the smallest representable diagonal values.
        do i=1,n
            self%sigma(i,i) = shape(i,i)
        end do
        self%scales = s
        self%correlation = c
        self%chol = l
        self%nu = nu
        self%logdet = 2.0_dp*(sum(log(s))+sum([(log(l(i,i)),i=1,n)]))
        self%n = n
        if (present(status)) status = mv_prob_success
    end subroutine elliptical_init

    pure function mvnormal(location,shape) result(out)
        real(dp), intent(in) :: location(:)
        real(dp), intent(in) :: shape(:,:)
        type(mv_elliptical_distribution) :: out
        call out%init(location,shape)
    end function mvnormal

    pure function mvt(location,shape,df) result(out)
        real(dp), intent(in) :: location(:)
        real(dp), intent(in) :: shape(:,:)
        real(dp), intent(in) :: df
        type(mv_elliptical_distribution) :: out
        call out%init(location,shape,df)
    end function mvt

    pure logical function elliptical_valid(self) result(ok)
        class(mv_elliptical_distribution), intent(in) :: self
        ok = self%n > 0
    end function elliptical_valid

    pure integer function elliptical_dimension(self) result(n)
        class(mv_elliptical_distribution), intent(in) :: self
        n = self%n
    end function elliptical_dimension

    pure real(dp) function elliptical_df(self) result(nu)
        class(mv_elliptical_distribution), intent(in) :: self
        nu = self%nu
        if (.not. self%valid()) nu = quiet_nan(0.0_dp)
    end function elliptical_df

    pure function elliptical_location(self) result(mu)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp) :: mu(self%n)
        if (self%valid()) mu = self%mu
    end function elliptical_location

    pure function elliptical_shape(self) result(sigma)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp) :: sigma(self%n,self%n)
        if (self%valid()) sigma = self%sigma
    end function elliptical_shape

    pure function elliptical_mean(self) result(mu)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp) :: mu(self%n)
        if (self%valid()) then
            mu = self%mu
            if (self%nu <= 1.0_dp) mu = quiet_nan(0.0_dp)
        end if
    end function elliptical_mean

    pure function elliptical_cov(self) result(sigma)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp) :: sigma(self%n,self%n)
        if (.not. self%valid()) return
        sigma = self%sigma
        if (self%nu <= 2.0_dp) then
            sigma = quiet_nan(0.0_dp)
        else if (ieee_is_finite(self%nu)) then
            sigma = sigma*(1.0_dp+2.0_dp/(self%nu-2.0_dp))
        end if
    end function elliptical_cov

    pure function elliptical_corr(self) result(c)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp) :: c(self%n,self%n)
        if (self%valid()) c = self%correlation
    end function elliptical_corr

    pure function elliptical_std_sigma(self) result(s)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp) :: s(self%n)
        if (self%valid()) s = self%scales
    end function elliptical_std_sigma

    pure function elliptical_std(self) result(s)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp) :: s(self%n)
        if (.not. self%valid()) return
        s = self%scales
        if (self%nu <= 2.0_dp) then
            s = quiet_nan(0.0_dp)
        else if (ieee_is_finite(self%nu)) then
            s = s*sqrt(1.0_dp+2.0_dp/(self%nu-2.0_dp))
        end if
    end function elliptical_std

    pure real(dp) function elliptical_logdet(self) result(d)
        class(mv_elliptical_distribution), intent(in) :: self
        d = self%logdet
        if (.not. self%valid()) d = quiet_nan(0.0_dp)
    end function elliptical_logdet

    ! Scale both coordinates before subtracting only if the unscaled subtraction overflows.
    pure elemental real(dp) function centered(x,mu,s) result(z)
        real(dp), intent(in) :: x
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: s
        z = x-mu
        if (.not. ieee_is_finite(z) .and. ieee_is_finite(x)) then
            z = x/s-mu/s
        else
            z = z/s
        end if
    end function centered

    pure function whiten(self,x) result(z)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp) :: z(self%n)
        integer :: info
        z = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x)/=self%n) return
        call solve_lower(self%chol,x/self%scales,z,info)
        if (info/=0) z = quiet_nan(0.0_dp)
    end function whiten

    pure function normalize(self,x) result(z)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp) :: z(self%n)
        z = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x)/=self%n) return
        z = centered(x,self%mu,self%scales)
    end function normalize

    pure function standardize(self,x) result(z)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp) :: z(self%n)
        integer :: info
        z = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x)/=self%n) return
        call solve_lower(self%chol,self%normalize(x),z,info)
        if (info/=0) z = quiet_nan(0.0_dp)
    end function standardize

    ! Log squared norm of a triangularly whitened vector. Scaling the RHS first
    ! avoids overflow in the squared norm of extremely heavy-tailed observations.
    pure real(dp) function log_radius(l,z) result(v)
        real(dp), intent(in) :: l(:,:)
        real(dp), intent(in) :: z(:)
        real(dp) :: w(size(z)),s,r
        integer :: info
        v = quiet_nan(0.0_dp)
        if (any(ieee_is_nan(z))) return
        s = maxval(abs(z))
        if (s==0.0_dp) then
            v = negative_infinity(0.0_dp)
        else if (.not. ieee_is_finite(s)) then
            v = positive_infinity(0.0_dp)
        else
            call solve_lower(l,z/s,w,info)
            if (info/=0) return
            r = norm2(w)
            v = 2.0_dp*(log(s)+log(r))
        end if
    end function log_radius

    ! For finite coordinates whose standardized values overflow (or all
    ! underflow), work with signed logarithms before triangular whitening.
    pure real(dp) function log_observation_radius(self,x) result(v)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp) :: z(self%n),lg(self%n),sgn(self%n),d,b,top
        integer :: i
        z = self%normalize(x)
        if (all(ieee_is_finite(z)) .and. (any(z/=0.0_dp) .or. all(x==self%mu))) then
            v = log_radius(self%chol,z)
            return
        end if
        lg = negative_infinity(0.0_dp)
        sgn = 0.0_dp
        do i=1,self%n
            if (x(i)==self%mu(i)) cycle
            d = x(i)-self%mu(i)
            sgn(i) = sign(1.0_dp,d)
            if (ieee_is_finite(d)) then
                lg(i) = log(abs(d))-log(self%scales(i))
            else
                b = max(abs(x(i)),abs(self%mu(i)))
                lg(i) = log(b)+log(abs(x(i)/b-self%mu(i)/b))-log(self%scales(i))
            end if
        end do
        top = maxval(lg)
        z = sgn*exp(lg-top)
        v = 2.0_dp*top+log_radius(self%chol,z)
    end function log_observation_radius

    pure real(dp) function mahalanobis2(self,x) result(v)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        v = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x)/=self%n) return
        if (any(ieee_is_nan(x))) return
        if (.not. all(ieee_is_finite(x))) then
            v = positive_infinity(0.0_dp)
            return
        end if
        v = exp(log_observation_radius(self,x))
    end function mahalanobis2

    ! log Gamma(z+n/2)/Gamma(z) - (n/2)*log(z), using recurrence
    ! for integer increments and a half-increment asymptotic at large z.
    pure real(dp) function t_norm_adjust(z,n) result(v)
        real(dp), intent(in) :: z
        integer, intent(in) :: n
        real(dp) :: h,inv,logz
        integer :: i
        h = 0.0_dp
        v = 0.0_dp
        logz = log(z)
        if (mod(n,2)==1) then
            h = 0.5_dp
            if (z>=32.0_dp) then
                inv = 1.0_dp/z
                v = -inv/8.0_dp+inv**3/192.0_dp-inv**5/640.0_dp+17.0_dp*inv**7/14336.0_dp
            else
                v = log_gamma(z+h)-log_gamma(z)-h*logz
            end if
        end if
        do i=0,n/2-1
            if (real(i,dp)+h==0.0_dp) cycle
            v = v+log1pexp(log(real(i,dp)+h)-logz)
        end do
    end function t_norm_adjust

    pure real(dp) function logpdf_one(self,x) result(v)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        real(dp) :: lq,u,penalty,p
        v = quiet_nan(0.0_dp)
        if (.not. self%valid() .or. size(x)/=self%n) return
        if (any(ieee_is_nan(x))) return
        if (.not. all(ieee_is_finite(x))) then
            v = negative_infinity(0.0_dp)
            return
        end if
        lq = log_observation_radius(self,x)
        if (ieee_is_nan(lq)) return
        p = real(self%n,dp)
        v = -0.5_dp*(p*log2pi+self%logdet)
        if (.not. ieee_is_finite(self%nu)) then
            v = v-0.5_dp*exp(lq)
        else
            u = lq-log(self%nu)
            if (u < -36.0_dp) then
                ! Avoid underflow in q/nu at extremely large degrees of freedom.
                penalty = exp(lq+log1pexp(log(p)-log(self%nu)))
            else
                penalty = self%nu*log1pexp(u)+p*log1pexp(u)
            end if
            v = v+t_norm_adjust(self%nu/2.0_dp,self%n)-0.5_dp*penalty
        end if
    end function logpdf_one

    pure function logpdf_batch(self,x) result(v)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:,:) ! observations in rows
        real(dp) :: v(size(x,1))
        integer :: i
        do i=1,size(x,1)
            v(i) = self%logpdf(x(i,:))
        end do
    end function logpdf_batch

    pure real(dp) function pdf_one(self,x) result(v)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        v = exp(self%logpdf(x))
    end function pdf_one

    pure function pdf_batch(self,x) result(v)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp) :: v(size(x,1))
        v = exp(self%logpdf(x))
    end function pdf_batch

    pure logical function indices_valid(idx,n) result(ok)
        integer, intent(in) :: idx(:)
        integer, intent(in) :: n
        integer :: i
        ok = .false.
        if (size(idx)<1 .or. size(idx)>n) return
        if (any(idx<1) .or. any(idx>n)) return
        do i=1,size(idx)
            if (any(idx(:i-1)==idx(i))) return
        end do
        ok = .true.
    end function indices_valid

    pure function marginal(self,indices) result(out)
        class(mv_elliptical_distribution), intent(in) :: self
        integer, intent(in) :: indices(:)
        type(mv_elliptical_distribution) :: out
        if (.not. indices_valid(indices,self%n)) return
        call out%init(self%mu(indices),self%sigma(indices,indices),self%nu)
    end function marginal

    pure function conditional(self,indices,values) result(out)
        class(mv_elliptical_distribution), intent(in) :: self
        integer, intent(in) :: indices(:) ! retained coordinates, in requested order
        real(dp), intent(in) :: values(:) ! excluded coordinates, in ascending order
        type(mv_elliptical_distribution) :: out
        integer :: m,g,i,j,k,info,perm(self%n)
        real(dp), allocatable :: l(:,:),z(:),w(:),mu(:),factor(:,:),s(:)
        real(dp) :: nu,logfactor
        if (.not. indices_valid(indices,self%n)) return
        m = size(indices)
        g = self%n-m
        if (size(values)/=g .or. .not. all(ieee_is_finite(values))) return
        if (g==0) then
            out = self%marginal(indices)
            return
        end if
        j = 0
        do i=1,self%n
            if (any(indices==i)) cycle
            j = j+1
            perm(j) = i
        end do
        perm(g+1:) = indices
        allocate(l(self%n,self%n),z(g),w(g),mu(m),factor(m,m),s(m))
        ! Reordered Cholesky gives the Schur complement as a triangular factor,
        ! without forming an inverse or subtracting two nearly equal matrices.
        call cholesky_lower(self%correlation(perm,perm),l,info)
        if (info/=0) return
        z = centered(values,self%mu(perm(:g)),self%scales(perm(:g)))
        call solve_lower(l(:g,:g),z,w,info)
        if (info/=0) return
        mu = self%mu(indices)+self%scales(indices)*matmul(l(g+1:,:g),w)
        nu = self%nu
        s = self%scales(indices)
        if (ieee_is_finite(nu)) then
            ! Conditional t scale = Schur complement * (nu+delta)/(nu+g).
            logfactor = log(nu)-log(nu+real(g,dp))+log1pexp(log_radius(l(:g,:g),z)-log(nu))
            s = exp(log(s)+0.5_dp*logfactor)
            nu = nu+real(g,dp)
        end if
        do k=1,m
            factor(k,:) = s(k)*l(g+k,g+1:)
        end do
        call out%init(mu,matmul(factor,transpose(factor)),nu)
    end function conditional

    pure function affine_transformed(self,shift,scale_matrix) result(out)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: shift(:)
        real(dp), intent(in) :: scale_matrix(:,:)
        type(mv_elliptical_distribution) :: out
        real(dp) :: b(size(shift),self%n),f(size(shift),self%n),q(size(shift),self%n),v(self%n),r
        integer :: j,m,i,k
        m = size(shift)
        if (.not. self%valid() .or. m<1 .or. m>self%n) return
        if (size(scale_matrix,1)/=m .or. size(scale_matrix,2)/=self%n) return
        if (.not. all(ieee_is_finite(shift)) .or. .not. all(ieee_is_finite(scale_matrix))) return
        do j=1,self%n
            b(:,j) = scale_matrix(:,j)*self%scales(j)
        end do
        f = matmul(b,self%chol)
        if (.not. all(ieee_is_finite(f))) return
        ! Check numerical row rank before constructing the Gram matrix.
        do i=1,m
            r = maxval(abs(f(i,:)))
            if (r<=0.0_dp) return
            v = f(i,:)/r
            v = v/norm2(v)
            do k=1,2
                do j=1,i-1
                    v = v-dot_product(v,q(j,:))*q(j,:)
                end do
            end do
            r = norm2(v)
            if (r<=64.0_dp*epsilon(1.0_dp)*real(self%n,dp)) return
            q(i,:) = v/r
        end do
        call out%init(shift+matmul(scale_matrix,self%mu),matmul(f,transpose(f)),self%nu)
    end function affine_transformed

    pure function standardized(self) result(out)
        class(mv_elliptical_distribution), intent(in) :: self
        type(mv_elliptical_distribution) :: out
        real(dp) :: a(self%n,self%n),mu(self%n)
        integer :: i
        if (.not. self%valid()) return
        a = 0.0_dp
        mu = 0.0_dp
        do i=1,self%n
            a(i,i) = 1.0_dp
        end do
        call out%init(mu,a,self%nu)
    end function standardized

    pure function normalized(self,demeaned) result(out)
        class(mv_elliptical_distribution), intent(in) :: self
        logical, intent(in), optional :: demeaned
        type(mv_elliptical_distribution) :: out
        real(dp) :: mu(self%n)
        if (.not. self%valid()) return
        mu = 0.0_dp
        if (present(demeaned)) then
            if (.not. demeaned) mu = self%mu/self%scales
        end if
        call out%init(mu,self%correlation,self%nu)
    end function normalized

    function rectangle_probability(self,lower,upper,maxpts,abseps,releps,seed) result(out)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: lower(:)
        real(dp), intent(in) :: upper(:)
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result) :: out
        out%probability = quiet_nan(0.0_dp)
        out%error = out%probability
        if (.not. self%valid() .or. size(lower)/=self%n .or. size(upper)/=self%n) return
        out = mv_rectangle_probability(self%normalize(lower),self%normalize(upper),self%correlation, &
            self%nu,maxpts,abseps,releps,seed)
    end function rectangle_probability

    function cdf(self,x,maxpts,abseps,releps,seed,info) result(p)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p,lo(self%n)
        type(mv_probability_result) :: out
        lo = negative_infinity(0.0_dp)
        out = self%rectangle_probability(lo,x,maxpts,abseps,releps,seed)
        p = out%probability
        if (present(info)) info = out
    end function cdf

    function sf(self,x,maxpts,abseps,releps,seed,info) result(p)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(in) :: x(:)
        integer, intent(in), optional :: maxpts
        real(dp), intent(in), optional :: abseps
        real(dp), intent(in), optional :: releps
        integer, intent(in), optional :: seed
        type(mv_probability_result), intent(out), optional :: info
        real(dp) :: p,hi(self%n)
        type(mv_probability_result) :: out
        hi = positive_infinity(0.0_dp)
        out = self%rectangle_probability(x,hi,maxpts,abseps,releps,seed)
        p = out%probability
        if (present(info)) info = out
    end function sf

    subroutine rvs(self,draws,status)
        class(mv_elliptical_distribution), intent(in) :: self
        real(dp), intent(out) :: draws(:,:) ! observations in rows
        integer, intent(out) :: status
        real(dp) :: zero(self%n)
        integer :: j
        draws = quiet_nan(0.0_dp)
        status = mv_prob_invalid
        if (.not. self%valid() .or. size(draws,2)/=self%n) return
        zero = 0.0_dp
        call multivariate_t_rvs(zero,self%correlation,self%nu,draws,status)
        if (status/=mv_prob_success) return
        do j=1,self%n
            draws(:,j) = self%mu(j)+self%scales(j)*draws(:,j)
        end do
    end subroutine rvs
end module statsmodels_mv_elliptical
