! SPDX-License-Identifier: MIT
! Copula dependence models: statsmodels.distributions.copula compatible subset.
! Bivariate CDF, density, conditional CDF/inverse, sampling, rank and ML fitting.
! Multivariate Gaussian and Student-t density and sampling.
module statsmodels_copula
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter :: gaussian_id=1, student_id=2, clayton_id=3, frank_id=4, gumbel_id=5
    real(dp), parameter :: pi=3.1415926535897932384626433832795_dp
    real(dp), parameter :: tiny_u=1.0e-14_dp
    real(dp), parameter :: huge_cost=1.0e90_dp
    public :: copula_model, copula_fit_results, gaussian_copula, student_t_copula
    public :: clayton_copula, frank_copula, gumbel_copula, copula_fit_tau, copula_fit_mle
    public :: copula_sample_tau

    interface gaussian_copula
        module procedure gaussian_copula_scalar, gaussian_copula_matrix
    end interface
    interface student_t_copula
        module procedure student_t_copula_scalar, student_t_copula_matrix
    end interface

    type :: copula_model
        !! A validated copula model, with unit-hypercube margins.
        integer :: kind=0                   !! internal family identifier
        integer :: k_dim=2                  !! dimension of random variable
        real(dp) :: rho=0.0_dp              !! bivariate elliptical correlation
        real(dp) :: theta=0.0_dp            !! Archimedean dependence parameter
        real(dp) :: df=4.0_dp               !! Student-t degrees of freedom
        real(dp), allocatable :: corr(:,:)   !! elliptical correlation (k,k)
        real(dp), allocatable :: chol(:,:)   !! lower Cholesky factor (k,k)
        real(dp) :: logdet=0.0_dp            !! log determinant of correlation matrix
        integer :: status=1                 !! 0 valid; otherwise invalid parameters
        character(len=160) :: message='Model is not initialized'
    contains
        procedure :: logpdf => copula_logpdf
        procedure :: pdf => copula_pdf
        procedure :: cdf => copula_cdf
        procedure :: loglik => copula_loglik
        procedure :: rvs => copula_rvs
        procedure :: conditional_cdf => copula_conditional_cdf
        procedure :: conditional_ppf => copula_conditional_ppf
        procedure :: tau => copula_tau
        procedure :: tail_dependence => copula_tail_dependence
    end type copula_model

    type :: copula_fit_results
        !! Dependence estimate from Kendall's tau or pseudo-maximum likelihood.
        type(copula_model) :: model          !! fitted model
        real(dp) :: sample_tau=0.0_dp       !! Kendall's tau-b without tie correction
        real(dp) :: loglik=-huge_cost       !! copula pseudo log likelihood
        integer :: iterations=0            !! golden-section iterations for ML
        integer :: status=1                !! 0 successful fit
        character(len=160) :: message='Not fitted'
    end type copula_fit_results

contains

    function gaussian_copula_scalar(rho) result(model)
        real(dp), intent(in) :: rho       !! bivariate correlation (-1,1)
        type(copula_model) :: model        !! Gaussian copula
        real(dp) :: corr(2,2)
        corr(1,:)=[1.0_dp,rho]
        corr(2,:)=[rho,1.0_dp]
        model=gaussian_copula_matrix(corr)
    end function gaussian_copula_scalar

    function gaussian_copula_matrix(corr) result(model)
        real(dp), intent(in) :: corr(:,:) !! symmetric positive definite correlation matrix
        type(copula_model) :: model        !! Gaussian copula
        model%kind=gaussian_id
        call initialize_elliptical(model,corr)
    end function gaussian_copula_matrix

    function student_t_copula_scalar(rho,df) result(model)
        real(dp), intent(in) :: rho       !! bivariate correlation (-1,1)
        real(dp), intent(in) :: df        !! degrees of freedom >0
        type(copula_model) :: model        !! Student-t copula
        real(dp) :: corr(2,2)
        corr(1,:)=[1.0_dp,rho]
        corr(2,:)=[rho,1.0_dp]
        model=student_t_copula_matrix(corr,df)
    end function student_t_copula_scalar

    function student_t_copula_matrix(corr,df) result(model)
        real(dp), intent(in) :: corr(:,:) !! symmetric positive definite correlation matrix
        real(dp), intent(in) :: df        !! degrees of freedom >0
        type(copula_model) :: model        !! Student-t copula
        model%kind=student_id
        model%df=df
        if (.not.ieee_is_finite(df) .or. df<=0.0_dp) then
            model%message='Student-t df must be finite and positive'
            return
        end if
        call initialize_elliptical(model,corr)
    end function student_t_copula_matrix

    function clayton_copula(theta) result(model)
        real(dp), intent(in) :: theta     !! bivariate Clayton parameter (-1,infinity), nonzero
        type(copula_model) :: model        !! Clayton copula
        model%kind=clayton_id
        model%theta=theta
        model%k_dim=2
        if (.not.ieee_is_finite(theta) .or. theta<=-1.0_dp) then
            model%message='Clayton theta must be greater than -1'
        else
            model%status=0
            model%message='OK'
        end if
    end function clayton_copula

    function frank_copula(theta) result(model)
        real(dp), intent(in) :: theta     !! bivariate Frank parameter, real (0 means independence)
        type(copula_model) :: model        !! Frank copula
        model%kind=frank_id
        model%theta=theta
        if (.not.ieee_is_finite(theta)) then
            model%message='Frank theta must be finite'
        else
            model%status=0
            model%message='OK'
        end if
    end function frank_copula

    function gumbel_copula(theta) result(model)
        real(dp), intent(in) :: theta     !! Gumbel parameter >=1
        type(copula_model) :: model        !! Gumbel copula
        model%kind=gumbel_id
        model%theta=theta
        if (.not.ieee_is_finite(theta) .or. theta<1.0_dp) then
            model%message='Gumbel theta must be at least 1'
        else
            model%status=0
            model%message='OK'
        end if
    end function gumbel_copula

    subroutine initialize_elliptical(model,corr)
        type(copula_model), intent(inout) :: model  !! elliptical model to initialize
        real(dp), intent(in) :: corr(:,:)          !! correlation matrix
        integer :: k,j
        logical :: ok
        model%status=1
        k=size(corr,1)
        if (k<2 .or. size(corr,2)/=k) then
            model%message='Correlation matrix must be square and at least 2 by 2'
            return
        end if
        if (.not.all(ieee_is_finite(corr))) then
            model%message='Correlation matrix must be finite'
            return
        end if
        do j=1,k
            if (abs(corr(j,j)-1.0_dp)>1.0e-10_dp) then
                model%message='Correlation matrix must have unit diagonal'
                return
            end if
        end do
        if (maxval(abs(corr-transpose(corr)))>1.0e-10_dp) then
            model%message='Correlation matrix must be symmetric'
            return
        end if
        model%k_dim=k
        model%rho=corr(1,2)
        model%corr=corr
        allocate(model%chol(k,k))
        call cholesky_lower(corr,model%chol,ok)
        if (.not.ok) then
            model%message='Correlation matrix must be positive definite'
            return
        end if
        model%logdet=2.0_dp*sum(log(diagonal_of(model%chol)))
        model%status=0
        model%message='OK'
    end subroutine initialize_elliptical

    pure function diagonal_of(a) result(d)
        real(dp), intent(in) :: a(:,:)     !! square matrix
        real(dp) :: d(size(a,1))          !! diagonal vector
        integer :: i
        do i=1,size(a,1)
            d(i)=a(i,i)
        end do
    end function diagonal_of

    pure subroutine cholesky_lower(a,l,ok)
        real(dp), intent(in) :: a(:,:)     !! symmetric positive definite matrix (n,n)
        real(dp), intent(out) :: l(:,:)    !! Cholesky lower factor (n,n)
        logical, intent(out) :: ok         !! whether matrix is positive definite
        integer :: i,j,k,n
        real(dp) :: s
        n=size(a,1)
        l=0.0_dp
        ok=.false.
        do i=1,n
            do j=1,i
                s=a(i,j)
                do k=1,j-1
                    s=s-l(i,k)*l(j,k)
                end do
                if (i==j) then
                    if (s<=1.0e-13_dp .or. .not.ieee_is_finite(s)) return
                    l(i,j)=sqrt(s)
                else
                    l(i,j)=s/l(j,j)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky_lower

    pure real(dp) function copula_logpdf(self,u) result(value)
        class(copula_model), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)            !! unit-hypercube point, (k_dim)
        real(dp) :: x,y,s,t,z(size(u)),w(size(u)),q,th,den,a,b,d
        integer :: i,j,k
        value=-huge_cost
        k=self%k_dim
        if (self%status/=0 .or. size(u)/=k) return
        if (.not.all(ieee_is_finite(u))) return
        if (any(u<=0.0_dp) .or. any(u>=1.0_dp)) return
        th=self%theta
        select case(self%kind)
        case(gaussian_id,student_id)
            if (self%kind==gaussian_id) then
                do i=1,k
                    z(i)=norm_ppf(u(i))
                end do
            else
                do i=1,k
                    z(i)=t_ppf(u(i),self%df)
                end do
            end if
            do i=1,k
                w(i)=z(i)
                do j=1,i-1
                    w(i)=w(i)-self%chol(i,j)*w(j)
                end do
                w(i)=w(i)/self%chol(i,i)
            end do
            q=sum(w*w)
            if (self%kind==gaussian_id) then
                value=-0.5_dp*(self%logdet+q-sum(z*z))
            else
                d=self%df
                value=log_gamma((d+real(k,dp))/2.0_dp)-log_gamma(d/2.0_dp)- &
                    0.5_dp*real(k,dp)*log(d*pi)-0.5_dp*self%logdet- &
                    0.5_dp*(d+real(k,dp))*log1p_safe(q/d)
                value=value-real(k,dp)*(log_gamma((d+1.0_dp)/2.0_dp)- &
                    log_gamma(d/2.0_dp)-0.5_dp*log(d*pi))
                value=value+0.5_dp*(d+1.0_dp)*sum(log(1.0_dp+z*z/d))
            end if
        case(clayton_id)
            if (abs(th)<1.0e-7_dp) then
                value=0.0_dp
                return
            end if
            x=u(1); y=u(2)
            s=x**(-th)+y**(-th)-1.0_dp
            if (s<=0.0_dp) return
            value=log1p_safe(th)-(1.0_dp+th)*(log(x)+log(y))-(2.0_dp+1.0_dp/th)*log(s)
        case(frank_id)
            if (abs(th)<1.0e-7_dp) then
                value=0.0_dp
                return
            end if
            x=u(1); y=u(2)
            d=-expm1_safe(-th)
            a=-expm1_safe(-th*x)
            b=-expm1_safe(-th*y)
            if (th>0.0_dp) then
                den=exp(-th*x)*b+exp(-th*y)*(-expm1_safe(-th*(1.0_dp-y)))
            else
                den=d-a*b
            end if
            if (den==0.0_dp) return
            value=log(abs(th*d))-th*(x+y)-2.0_dp*log(abs(den))
        case(gumbel_id)
            if (th==1.0_dp) then
                value=0.0_dp
                return
            end if
            x=-log(u(1)); y=-log(u(2))
            s=x**th+y**th
            t=s**(1.0_dp/th)
            value=-t+log(t+th-1.0_dp)+(1.0_dp/th-2.0_dp)*log(s)+ &
                (th-1.0_dp)*(log(x)+log(y))-log(u(1))-log(u(2))
        end select
    end function copula_logpdf

    pure real(dp) function copula_pdf(self,u) result(value)
        class(copula_model), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)            !! unit-hypercube point
        real(dp) :: ll
        ll=self%logpdf(u)
        value=0.0_dp
        if (ll>log(tiny(1.0_dp)) .and. ll<log(huge(1.0_dp))) value=exp(ll)
    end function copula_pdf

    pure real(dp) function copula_cdf(self,u) result(value)
        class(copula_model), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: u(:)            !! bivariate unit-hypercube point
        real(dp) :: x,y,th,s,d,a,b
        value=ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status/=0 .or. self%k_dim/=2 .or. size(u)/=2) return
        if (.not.all(ieee_is_finite(u))) return
        x=u(1); y=u(2)
        if (x<=0.0_dp .or. y<=0.0_dp) then
            value=0.0_dp
            return
        end if
        if (x>=1.0_dp .and. y>=1.0_dp) then
            value=1.0_dp
            return
        else if (x>=1.0_dp) then
            value=min(y,1.0_dp)
            return
        else if (y>=1.0_dp) then
            value=min(x,1.0_dp)
            return
        end if
        th=self%theta
        select case(self%kind)
        case(gaussian_id)
            value=gaussian_cdf2(norm_ppf(x),norm_ppf(y),self%rho)
        case(student_id)
            value=student_cdf2(self,x,y)
        case(clayton_id)
            if (abs(th)<1.0e-7_dp) then
                value=x*y
            else
                s=x**(-th)+y**(-th)-1.0_dp
                if (s<=0.0_dp) then
                    value=0.0_dp
                else
                    value=s**(-1.0_dp/th)
                end if
            end if
        case(frank_id)
            if (abs(th)<1.0e-7_dp) then
                value=x*y
            else
                d=-expm1_safe(-th)
                a=-expm1_safe(-th*x)
                b=-expm1_safe(-th*y)
                if (th>0.0_dp) then
                    s=exp(-th*x)*b+exp(-th*y)*(-expm1_safe(-th*(1.0_dp-y)))
                    value=-log(s/d)/th
                else
                    value=-log1p_safe(-a*b/d)/th
                end if
            end if
        case(gumbel_id)
            s=(-log(x))**th+(-log(y))**th
            value=exp(-s**(1.0_dp/th))
        end select
        value=min(max(value,0.0_dp),min(x,y))
    end function copula_cdf

    pure real(dp) function copula_loglik(self,data) result(ll)
        class(copula_model), intent(in) :: self !! initialized copula
        real(dp), intent(in) :: data(:,:)      !! (nobs,k_dim) pseudo-observations
        integer :: i
        real(dp) :: term
        ll=-huge_cost
        if (self%status/=0 .or. size(data,2)/=self%k_dim .or. size(data,1)<1) return
        ll=0.0_dp
        do i=1,size(data,1)
            term=self%logpdf(data(i,:))
            if (.not.ieee_is_finite(term) .or. term<=-huge_cost*0.5_dp) then
                ll=-huge_cost
                return
            end if
            ll=ll+term
        end do
    end function copula_loglik

    pure real(dp) function copula_conditional_cdf(self,u2,u1) result(p)
        !! Conditional distribution P(U2<=u2 | U1=u1), only for bivariate copulas.
        class(copula_model), intent(in) :: self !! initialized bivariate copula
        real(dp), intent(in) :: u2             !! second uniform variate
        real(dp), intent(in) :: u1             !! first uniform variate, strictly inside (0,1)
        real(dp) :: th,d,a,b,s,x,y,den
        p=ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status/=0 .or. self%k_dim/=2) return
        if (u1<=0.0_dp .or. u1>=1.0_dp .or. .not.ieee_is_finite(u1)) return
        if (u2<=0.0_dp) then
            p=0.0_dp
            return
        end if
        if (u2>=1.0_dp) then
            p=1.0_dp
            return
        end if
        th=self%theta
        select case(self%kind)
        case(gaussian_id)
            p=norm_cdf((norm_ppf(u2)-self%rho*norm_ppf(u1))/sqrt(1.0_dp-self%rho**2))
        case(student_id)
            x=t_ppf(u1,self%df)
            y=t_ppf(u2,self%df)
            s=sqrt((self%df+x*x)*(1.0_dp-self%rho**2)/(self%df+1.0_dp))
            p=t_cdf((y-self%rho*x)/s,self%df+1.0_dp)
        case(clayton_id)
            if (abs(th)<1.0e-7_dp) then
                p=u2
            else
                s=u1**(-th)+u2**(-th)-1.0_dp
                if (s<=0.0_dp) then
                    p=0.0_dp
                else
                    p=u1**(-th-1.0_dp)*s**(-1.0_dp-1.0_dp/th)
                end if
            end if
        case(frank_id)
            if (abs(th)<1.0e-7_dp) then
                p=u2
            else
                d=-expm1_safe(-th)
                a=-expm1_safe(-th*u1)
                b=-expm1_safe(-th*u2)
                if (th>0.0_dp) then
                    den=exp(-th*u1)*b+exp(-th*u2)*(-expm1_safe(-th*(1.0_dp-u2)))
                else
                    den=d-a*b
                end if
                p=exp(-th*u1)*b/den
            end if
        case(gumbel_id)
            x=-log(u1); y=-log(u2)
            s=x**th+y**th
            d=s**(1.0_dp/th)
            p=exp(-d)*s**(1.0_dp/th-1.0_dp)*x**(th-1.0_dp)/u1
        end select
        p=min(max(p,0.0_dp),1.0_dp)
    end function copula_conditional_cdf

    pure real(dp) function copula_conditional_ppf(self,q,u1) result(u2)
        !! Invert P(U2<=u2 | U1=u1) by analytic expression or bisection.
        class(copula_model), intent(in) :: self !! initialized bivariate copula
        real(dp), intent(in) :: q              !! conditional quantile in [0,1]
        real(dp), intent(in) :: u1             !! first uniform variate in (0,1)
        real(dp) :: x,s,th,d,a,b,lo,hi,mid
        integer :: j
        u2=ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status/=0 .or. self%k_dim/=2) return
        if (u1<=0.0_dp .or. u1>=1.0_dp .or. q<0.0_dp .or. q>1.0_dp) return
        if (q==0.0_dp) then
            u2=0.0_dp
            return
        else if (q==1.0_dp) then
            u2=1.0_dp
            return
        end if
        th=self%theta
        select case(self%kind)
        case(gaussian_id)
            u2=norm_cdf(self%rho*norm_ppf(u1)+sqrt(1.0_dp-self%rho**2)*norm_ppf(q))
        case(student_id)
            x=t_ppf(u1,self%df)
            s=sqrt((self%df+x*x)*(1.0_dp-self%rho**2)/(self%df+1.0_dp))
            u2=t_cdf(self%rho*x+s*t_ppf(q,self%df+1.0_dp),self%df)
        case(clayton_id)
            if (abs(th)<1.0e-7_dp) then
                u2=q
            else
                s=(q*u1**(1.0_dp+th))**(-th/(1.0_dp+th))
                b=s-u1**(-th)+1.0_dp
                if (b<=0.0_dp) then
                    u2=0.0_dp
                else
                    u2=b**(-1.0_dp/th)
                end if
            end if
        case(frank_id)
            if (abs(th)<1.0e-7_dp) then
                u2=q
            else
                d=-expm1_safe(-th)
                a=-expm1_safe(-th*u1)
                b=q*d/(exp(-th*u1)+q*a)
                u2=-log1p_safe(-b)/th
            end if
        case(gumbel_id)
            lo=0.0_dp; hi=1.0_dp
            do j=1,58
                mid=0.5_dp*(lo+hi)
                if (self%conditional_cdf(mid,u1)<q) then
                    lo=mid
                else
                    hi=mid
                end if
            end do
            u2=0.5_dp*(lo+hi)
        end select
        u2=max(0.0_dp,min(1.0_dp,u2))
    end function copula_conditional_ppf

    pure real(dp) function copula_tau(self) result(tau)
        class(copula_model), intent(in) :: self !! initialized copula
        tau=ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status/=0 .or. self%k_dim/=2) return
        select case(self%kind)
        case(gaussian_id,student_id)
            tau=2.0_dp/pi*asin(self%rho)
        case(clayton_id)
            tau=self%theta/(self%theta+2.0_dp)
        case(frank_id)
            tau=frank_tau(self%theta)
        case(gumbel_id)
            tau=1.0_dp-1.0_dp/self%theta
        end select
    end function copula_tau

    pure function copula_tail_dependence(self) result(tail)
        class(copula_model), intent(in) :: self !! initialized bivariate copula
        real(dp) :: tail(2)                   !! [lower, upper] tail-dependence coefficients
        real(dp) :: rho,df
        tail=[0.0_dp,0.0_dp]
        if (self%status/=0 .or. self%k_dim/=2) return
        select case(self%kind)
        case(student_id)
            rho=self%rho; df=self%df
            tail=2.0_dp*t_cdf(-sqrt((df+1.0_dp)*(1.0_dp-rho)/(1.0_dp+rho)),df+1.0_dp)
        case(clayton_id)
            if (self%theta>0.0_dp) tail(1)=2.0_dp**(-1.0_dp/self%theta)
        case(gumbel_id)
            tail(2)=2.0_dp-2.0_dp**(1.0_dp/self%theta)
        end select
    end function copula_tail_dependence

    function copula_rvs(self,nobs,seed) result(samples)
        !! Draw copula samples using Fortran's intrinsic pseudorandom generator.
        class(copula_model), intent(in) :: self !! initialized model
        integer, intent(in) :: nobs              !! number of samples, >=0
        integer, intent(in), optional :: seed    !! deterministic seed; changes global RNG state
        real(dp), allocatable :: samples(:,:)   !! uniforms (nobs,k_dim)
        real(dp), allocatable :: z(:),y(:)
        real(dp) :: u,v,s
        integer :: i,j,k,nseed
        integer, allocatable :: seedval(:)
        if (self%status/=0 .or. nobs<0) then
            allocate(samples(0,0))
            return
        end if
        k=self%k_dim
        allocate(samples(nobs,k))
        if (present(seed)) then
            call random_seed(size=nseed)
            allocate(seedval(nseed))
            do i=1,nseed
                seedval(i)=int(modulo(int(seed,int64)+104729_int64*int(i,int64), &
                    int(huge(1),int64)))
            end do
            call random_seed(put=seedval)
        end if
        if (self%kind==gaussian_id .or. self%kind==student_id) then
            allocate(z(k),y(k))
            do i=1,nobs
                do j=1,k
                    z(j)=normal_random()
                end do
                y=matmul(self%chol,z)
                if (self%kind==student_id) then
                    s=2.0_dp*gamma_random(self%df/2.0_dp)
                    y=y*sqrt(self%df/s)
                    do j=1,k
                        samples(i,j)=t_cdf(y(j),self%df)
                    end do
                else
                    do j=1,k
                        samples(i,j)=norm_cdf(y(j))
                    end do
                end if
            end do
        else
            do i=1,nobs
                call random_number(u)
                call random_number(v)
                u=max(tiny_u,min(1.0_dp-tiny_u,u))
                v=max(tiny_u,min(1.0_dp-tiny_u,v))
                samples(i,1)=u
                samples(i,2)=self%conditional_ppf(v,u)
            end do
        end if
        samples=max(tiny_u,min(1.0_dp-tiny_u,samples))
    end function copula_rvs

    pure real(dp) function copula_sample_tau(data) result(tau)
        !! Sample Kendall tau-b, with exact tie correction in either margin.
        real(dp), intent(in) :: data(:,:)      !! bivariate observations (n,2)
        integer :: i,j,n,nc,nd,tx,ty
        real(dp) :: s,den
        tau=ieee_value(0.0_dp,ieee_quiet_nan)
        n=size(data,1)
        if (size(data,2)/=2 .or. n<2) return
        if (.not.all(ieee_is_finite(data))) return
        nc=0; nd=0; tx=0; ty=0
        do i=1,n-1
            do j=i+1,n
                if (data(i,1)==data(j,1)) tx=tx+1
                if (data(i,2)==data(j,2)) ty=ty+1
                s=(data(i,1)-data(j,1))*(data(i,2)-data(j,2))
                if (s>0.0_dp) nc=nc+1
                if (s<0.0_dp) nd=nd+1
            end do
        end do
        den=sqrt(real(n*(n-1)/2-tx,dp)*real(n*(n-1)/2-ty,dp))
        if (den<=0.0_dp) return
        tau=real(nc-nd,dp)/den
    end function copula_sample_tau

    function copula_fit_tau(data,family,df) result(fit)
        !! Match the bivariate sample Kendall tau, similarly to fit_corr_param.
        real(dp), intent(in) :: data(:,:)       !! (n,2) observed or rank-transformed data
        character(len=*), intent(in) :: family !! gaussian/student_t/clayton/frank/gumbel
        real(dp), intent(in), optional :: df   !! fixed degrees of freedom for Student-t
        type(copula_fit_results) :: fit        !! fitted model and diagnostic status
        real(dp) :: tau,d,lo,hi,mid
        integer :: j
        tau=copula_sample_tau(data)
        if (.not.ieee_is_finite(tau) .or. abs(tau)>=1.0_dp) then
            fit%message='Kendall tau requires nondegenerate bivariate observations'
            return
        end if
        fit%sample_tau=tau
        d=4.0_dp
        if (present(df)) d=df
        select case(trim(adjustl(family)))
        case('gaussian','Gaussian')
            fit%model=gaussian_copula(sin(0.5_dp*pi*tau))
        case('student_t','Student-t','student','t')
            fit%model=student_t_copula(sin(0.5_dp*pi*tau),d)
        case('clayton','Clayton')
            fit%model=clayton_copula(2.0_dp*tau/(1.0_dp-tau))
        case('frank','Frank')
            lo=-80.0_dp; hi=80.0_dp
            do j=1,90
                mid=0.5_dp*(lo+hi)
                if (frank_tau(mid)<tau) then
                    lo=mid
                else
                    hi=mid
                end if
            end do
            fit%model=frank_copula(0.5_dp*(lo+hi))
        case('gumbel','Gumbel')
            if (tau<0.0_dp) then
                fit%message='Gumbel copula cannot model negative Kendall tau'
                return
            end if
            fit%model=gumbel_copula(1.0_dp/(1.0_dp-tau))
        case default
            fit%message='Unknown copula family'
            return
        end select
        if (fit%model%status/=0) then
            fit%message=fit%model%message
            return
        end if
        fit%status=0
        fit%message='OK'
        if (all(data>0.0_dp) .and. all(data<1.0_dp)) fit%loglik=fit%model%loglik(data)
    end function copula_fit_tau

    function copula_fit_mle(data,family,df) result(fit)
        !! Bivariate maximum pseudo-likelihood for one dependence parameter.
        !! df is held fixed when fitting a Student-t copula.
        real(dp), intent(in) :: data(:,:)       !! pseudo-observations in (0,1), (n,2)
        character(len=*), intent(in) :: family !! family name
        real(dp), intent(in), optional :: df   !! fixed Student-t degrees of freedom
        type(copula_fit_results) :: fit        !! maximum pseudo-likelihood estimate
        character(len=20) :: name
        real(dp) :: d,best,besttheta,val,theta,lo(2),hi(2)
        integer :: j,it,nranges,iterations
        fit%message='Expected at least two bivariate pseudo-observations in (0,1)'
        if (size(data,2)/=2 .or. size(data,1)<2) return
        if (.not.all(ieee_is_finite(data))) return
        if (any(data<=0.0_dp) .or. any(data>=1.0_dp)) return
        fit%sample_tau=copula_sample_tau(data)
        d=4.0_dp
        if (present(df)) d=df
        name=trim(adjustl(family))
        nranges=1
        select case(name)
        case('gaussian','Gaussian','student_t','Student-t','student','t')
            lo(1)=-0.985_dp; hi(1)=0.985_dp
        case('clayton','Clayton')
            nranges=2
            lo=[-0.975_dp,1.0e-7_dp]; hi=[-1.0e-7_dp,60.0_dp]
        case('frank','Frank')
            nranges=2
            lo=[-40.0_dp,1.0e-7_dp]; hi=[-1.0e-7_dp,40.0_dp]
        case('gumbel','Gumbel')
            lo(1)=1.0_dp; hi(1)=60.0_dp
        case default
            fit%message='Unknown copula family'
            return
        end select
        if ((name=='student_t' .or. name=='Student-t' .or. name=='student' .or. name=='t') .and. d<=0.0_dp) then
            fit%message='Student-t df must be positive'
            return
        end if
        best=huge_cost
        besttheta=0.0_dp
        iterations=0
        do j=1,nranges
            call golden_minimum(lo(j),hi(j),name,d,data,theta,val,it)
            iterations=iterations+it
            if (val<best) then
                best=val
                besttheta=theta
            end if
        end do
        if (name/='gumbel' .and. name/='Gumbel') then
            val=objective_at(0.0_dp,name,d,data)
            if (val<best) then
                best=val
                besttheta=0.0_dp
            end if
        end if
        fit%model=model_for_parameter(besttheta,name,d)
        if (fit%model%status/=0 .or. best>=huge_cost*0.1_dp) then
            fit%message='No valid parameter likelihood was found'
            return
        end if
        fit%loglik=fit%model%loglik(data)
        fit%iterations=iterations
        fit%status=0
        fit%message='OK'
    end function copula_fit_mle

    function model_for_parameter(p,family,df) result(model)
        real(dp), intent(in) :: p              !! dependence parameter
        character(len=*), intent(in) :: family !! copula family
        real(dp), intent(in) :: df             !! degrees of freedom
        type(copula_model) :: model            !! candidate copula model
        select case(family)
        case('gaussian','Gaussian')
            model=gaussian_copula(p)
        case('student_t','Student-t','student','t')
            model=student_t_copula(p,df)
        case('clayton','Clayton')
            model=clayton_copula(p)
        case('frank','Frank')
            model=frank_copula(p)
        case('gumbel','Gumbel')
            model=gumbel_copula(p)
        end select
    end function model_for_parameter

    real(dp) function objective_at(p,family,df,data) result(value)
        real(dp), intent(in) :: p              !! trial dependence parameter
        character(len=*), intent(in) :: family !! family name
        real(dp), intent(in) :: df             !! Student-t degrees of freedom
        real(dp), intent(in) :: data(:,:)      !! pseudo-observations
        type(copula_model) :: model
        model=model_for_parameter(p,family,df)
        value=huge_cost
        if (model%status==0) value=-model%loglik(data)/real(size(data,1),dp)
    end function objective_at

    subroutine golden_minimum(left,right,family,df,data,theta,cost,iterations)
        real(dp), intent(in) :: left            !! lower bound
        real(dp), intent(in) :: right           !! upper bound
        character(len=*), intent(in) :: family !! copula family
        real(dp), intent(in) :: df              !! Student-t degrees of freedom
        real(dp), intent(in) :: data(:,:)       !! pseudo-observations
        real(dp), intent(out) :: theta          !! fitted scalar parameter
        real(dp), intent(out) :: cost           !! objective per observation
        integer, intent(out) :: iterations     !! iteration count
        real(dp), parameter :: g=0.618033988749894848_dp
        real(dp) :: a,b,c,d,fc,fd,fl,fr
        integer :: i
        a=left; b=right
        c=b-g*(b-a); d=a+g*(b-a)
        fc=objective_at(c,family,df,data)
        fd=objective_at(d,family,df,data)
        do i=1,140
            if (b-a<=1.0e-8_dp*(1.0_dp+abs(a)+abs(b))) exit
            if (fc<=fd) then
                b=d; d=c; fd=fc
                c=b-g*(b-a)
                fc=objective_at(c,family,df,data)
            else
                a=c; c=d; fc=fd
                d=a+g*(b-a)
                fd=objective_at(d,family,df,data)
            end if
        end do
        iterations=i-1
        theta=0.5_dp*(a+b)
        cost=objective_at(theta,family,df,data)
        fl=objective_at(left,family,df,data)
        fr=objective_at(right,family,df,data)
        if (fl<cost) then
            theta=left; cost=fl
        end if
        if (fr<cost) then
            theta=right; cost=fr
        end if
    end subroutine golden_minimum

    pure real(dp) function norm_cdf(x) result(p)
        real(dp), intent(in) :: x          !! standard normal variate
        p=0.5_dp*erfc(-x/sqrt(2.0_dp))
    end function norm_cdf

    pure real(dp) function norm_ppf(p) result(x)
        !! Acklam inverse-normal approximation with one Newton correction.
        real(dp), intent(in) :: p           !! probability in (0,1)
        real(dp), parameter :: a(6)=[-39.69683028665376_dp,220.9460984245205_dp, &
            -275.9285104469687_dp,138.3577518672690_dp,-30.66479806614716_dp,2.506628277459239_dp]
        real(dp), parameter :: b(5)=[-54.47609879822406_dp,161.5858368580409_dp, &
            -155.6989798598866_dp,66.80131188771972_dp,-13.28068155288572_dp]
        real(dp), parameter :: c(6)=[-0.007784894002430293_dp,-0.3223964580411365_dp, &
            -2.400758277161838_dp,-2.549732539343734_dp,4.374664141464968_dp,2.938163982698783_dp]
        real(dp), parameter :: d(4)=[0.007784695709041462_dp,0.3224671290700398_dp, &
            2.445134137142996_dp,3.754408661907416_dp]
        real(dp) :: q,r
        if (p<=0.0_dp) then
            x=-huge(1.0_dp)
            return
        else if (p>=1.0_dp) then
            x=huge(1.0_dp)
            return
        end if
        if (p<0.02425_dp) then
            q=sqrt(-2.0_dp*log(p))
            x=(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/ &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else if (p>0.97575_dp) then
            q=sqrt(-2.0_dp*log(1.0_dp-p))
            x=-(((((c(1)*q+c(2))*q+c(3))*q+c(4))*q+c(5))*q+c(6))/ &
                ((((d(1)*q+d(2))*q+d(3))*q+d(4))*q+1.0_dp)
        else
            q=p-0.5_dp
            r=q*q
            x=(((((a(1)*r+a(2))*r+a(3))*r+a(4))*r+a(5))*r+a(6))*q/ &
                (((((b(1)*r+b(2))*r+b(3))*r+b(4))*r+b(5))*r+1.0_dp)
        end if
        x=x-(norm_cdf(x)-p)*sqrt(2.0_dp*pi)*exp(0.5_dp*x*x)
    end function norm_ppf

    pure real(dp) function betacf(a,b,x) result(h)
        !! Continued fraction for regularized incomplete beta, Numerical Recipes method.
        real(dp), intent(in) :: a,b,x       !! beta arguments a,b and x in (0,1)
        real(dp), parameter :: eps=1.0e-14_dp, fpmin=1.0e-300_dp
        real(dp) :: aa,c,d,del,qab,qam,qap
        integer :: m,m2
        qab=a+b; qap=a+1.0_dp; qam=a-1.0_dp
        c=1.0_dp; d=1.0_dp-qab*x/qap
        if (abs(d)<fpmin) d=fpmin
        d=1.0_dp/d; h=d
        do m=1,400
            m2=2*m
            aa=real(m,dp)*(b-real(m,dp))*x/((qam+real(m2,dp))*(a+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<fpmin) d=fpmin
            c=1.0_dp+aa/c
            if (abs(c)<fpmin) c=fpmin
            d=1.0_dp/d
            h=h*d*c
            aa=-(a+real(m,dp))*(qab+real(m,dp))*x/((a+real(m2,dp))*(qap+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<fpmin) d=fpmin
            c=1.0_dp+aa/c
            if (abs(c)<fpmin) c=fpmin
            d=1.0_dp/d
            del=d*c
            h=h*del
            if (abs(del-1.0_dp)<eps) exit
        end do
    end function betacf

    pure real(dp) function beta_inc(a,b,x) result(p)
        !! Regularized incomplete beta I_x(a,b).
        real(dp), intent(in) :: a,b,x       !! positive a,b; x in [0,1]
        real(dp) :: bt
        if (x<=0.0_dp) then
            p=0.0_dp
        else if (x>=1.0_dp) then
            p=1.0_dp
        else
            bt=exp(log_gamma(a+b)-log_gamma(a)-log_gamma(b)+a*log(x)+b*log(1.0_dp-x))
            if (x<(a+1.0_dp)/(a+b+2.0_dp)) then
                p=bt*betacf(a,b,x)/a
            else
                p=1.0_dp-bt*betacf(b,a,1.0_dp-x)/b
            end if
        end if
        p=max(0.0_dp,min(1.0_dp,p))
    end function beta_inc

    pure real(dp) function t_cdf(x,df) result(p)
        real(dp), intent(in) :: x          !! Student-t variate
        real(dp), intent(in) :: df         !! degrees of freedom >0
        real(dp) :: tail
        tail=0.5_dp*beta_inc(df/2.0_dp,0.5_dp,df/(df+x*x))
        if (x<0.0_dp) then
            p=tail
        else
            p=1.0_dp-tail
        end if
    end function t_cdf

    pure real(dp) function t_ppf(p,df) result(x)
        !! Bracketed inversion of regularized incomplete beta Student-t CDF.
        real(dp), intent(in) :: p          !! probability in (0,1)
        real(dp), intent(in) :: df         !! degrees of freedom >0
        real(dp) :: lo,hi,mid,target
        integer :: i
        if (p==0.5_dp) then
            x=0.0_dp
            return
        end if
        target=min(p,1.0_dp-p)
        hi=1.0_dp
        do i=1,100
            if (t_cdf(-hi,df)<=target) exit
            hi=hi*2.0_dp
        end do
        lo=0.0_dp
        do i=1,55
            mid=0.5_dp*(lo+hi)
            if (t_cdf(-mid,df)>target) then
                lo=mid
            else
                hi=mid
            end if
        end do
        x=0.5_dp*(lo+hi)
        if (p<0.5_dp) x=-x
    end function t_ppf

    pure real(dp) function gaussian_cdf2(x,y,rho) result(c)
        !! Deterministic Plackett integral of bivariate normal CDF.
        real(dp), intent(in) :: x,y,rho   !! normal quantiles and correlation
        integer, parameter :: n=48
        real(dp) :: s,theta,t,w,poly,prev,next,den,integral
        integer :: i,j
        c=norm_cdf(x)*norm_cdf(y)
        if (rho==0.0_dp) return
        integral=0.0_dp
        do i=1,n
            t=cos(pi*(real(i,dp)-0.25_dp)/(real(n,dp)+0.5_dp))
            do j=1,25
                poly=1.0_dp; prev=0.0_dp
                block
                    integer :: k
                    do k=1,n
                        next=((2*k-1)*t*poly-(k-1)*prev)/real(k,dp)
                        prev=poly; poly=next
                    end do
                end block
                s=real(n,dp)*(t*poly-prev)/(t*t-1.0_dp)
                theta=t-poly/s
                if (abs(theta-t)<1.0e-15_dp) exit
                t=theta
            end do
            w=2.0_dp/((1.0_dp-t*t)*s*s)
            theta=0.5_dp*rho*(t+1.0_dp)
            den=1.0_dp-theta*theta
            integral=integral+w*exp(-(x*x-2.0_dp*theta*x*y+y*y)/(2.0_dp*den))/sqrt(den)
        end do
        c=c+0.5_dp*rho*integral/(2.0_dp*pi)
        c=max(0.0_dp,min(1.0_dp,c))
    end function gaussian_cdf2

    pure real(dp) function student_cdf2(self,u1,u2) result(c)
        !! Integrate t conditional CDF over first marginal on [0,u1].
        class(copula_model), intent(in) :: self !! bivariate Student-t model
        real(dp), intent(in) :: u1,u2       !! marginal cumulative probabilities
        integer, parameter :: n=96
        real(dp) :: t,p,prev,poly,next,deriv,w,v,integral
        integer :: i,j,k
        integral=0.0_dp
        do i=1,n
            t=cos(pi*(real(i,dp)-0.25_dp)/(real(n,dp)+0.5_dp))
            do j=1,25
                poly=1.0_dp; prev=0.0_dp
                do k=1,n
                    next=((2*k-1)*t*poly-(k-1)*prev)/real(k,dp)
                    prev=poly; poly=next
                end do
                deriv=real(n,dp)*(t*poly-prev)/(t*t-1.0_dp)
                p=t-poly/deriv
                if (abs(p-t)<1.0e-15_dp) exit
                t=p
            end do
            w=2.0_dp/((1.0_dp-t*t)*deriv*deriv)
            v=0.5_dp*u1*(t+1.0_dp)
            integral=integral+w*self%conditional_cdf(u2,v)
        end do
        c=0.5_dp*u1*integral
        c=max(0.0_dp,min(u1,u2,c))
    end function student_cdf2

    pure real(dp) function expm1_safe(x) result(v)
        real(dp), intent(in) :: x          !! exponential argument
        if (abs(x)<1.0e-5_dp) then
            v=x*(1.0_dp+x*(0.5_dp+x*(1.0_dp/6.0_dp+x*(1.0_dp/24.0_dp+x/120.0_dp))))
        else
            v=exp(x)-1.0_dp
        end if
    end function expm1_safe

    pure real(dp) function log1p_safe(x) result(v)
        real(dp), intent(in) :: x          !! logarithm increment
        if (abs(x)<1.0e-5_dp) then
            v=x*(1.0_dp+x*(-0.5_dp+x*(1.0_dp/3.0_dp+x*(-0.25_dp+x/5.0_dp))))
        else
            v=log(1.0_dp+x)
        end if
    end function log1p_safe

    pure real(dp) function frank_tau(theta) result(tau)
        !! Kendall tau=1-4/theta+4 D_1(theta)/theta, Debye D1.
        real(dp), intent(in) :: theta     !! Frank parameter
        real(dp) :: x,y,debye,term
        integer, parameter :: n=240
        integer :: i
        if (abs(theta)<1.0e-3_dp) then
            tau=theta/9.0_dp-theta**3/900.0_dp+theta**5/52920.0_dp
            return
        end if
        debye=0.0_dp
        do i=0,n
            x=real(i,dp)/real(n,dp)
            y=theta*x
            if (abs(y)<1.0e-5_dp) then
                term=1.0_dp-y/2.0_dp+y*y/12.0_dp-y**4/720.0_dp
            else
                term=y/expm1_safe(y)
            end if
            if (i==0 .or. i==n) then
                debye=debye+term
            else if (mod(i,2)==0) then
                debye=debye+2.0_dp*term
            else
                debye=debye+4.0_dp*term
            end if
        end do
        debye=debye/(3.0_dp*real(n,dp))
        tau=1.0_dp-4.0_dp/theta+4.0_dp*debye/theta
    end function frank_tau

    real(dp) function normal_random() result(x)
        real(dp) :: u,v
        call random_number(u)
        call random_number(v)
        x=sqrt(-2.0_dp*log(max(u,tiny_u)))*cos(2.0_dp*pi*v)
    end function normal_random

    recursive real(dp) function gamma_random(shape) result(g)
        !! Marsaglia-Tsang Gamma(shape,scale=1) variates.
        real(dp), intent(in) :: shape     !! positive gamma shape
        real(dp) :: d,c,z,v,u
        if (shape<1.0_dp) then
            call random_number(u)
            g=gamma_random(shape+1.0_dp)*max(u,tiny_u)**(1.0_dp/shape)
            return
        end if
        d=shape-1.0_dp/3.0_dp
        c=1.0_dp/sqrt(9.0_dp*d)
        do
            z=normal_random()
            v=1.0_dp+c*z
            if (v<=0.0_dp) cycle
            v=v**3
            call random_number(u)
            if (u<1.0_dp-0.0331_dp*z**4) exit
            if (log(max(u,tiny_u))<0.5_dp*z*z+d*(1.0_dp-v+log(v))) exit
        end do
        g=d*v
    end function gamma_random

end module statsmodels_copula
