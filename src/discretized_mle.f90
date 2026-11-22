! SPDX-License-Identifier: MIT
! statsmodels.distributions.discrete.DiscretizedModel: maximum-likelihood
! estimation of the shape and (optionally) scale of a discretized continuous
! distribution.  Each integer k contributes log(S(k+d)-S(k+1+d)).
module statsmodels_discretized_mle
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_negative_inf
    use statsmodels_discretized_count, only : discretized_count_model
    use statsmodels_discrete_distributions, only : count_distribution_results
    implicit none
    private

    integer, parameter :: dp=real64
    real(dp), parameter :: invalid_objective=1.0e100_dp

    type :: discretized_model_fit_results
        real(dp), allocatable :: params(:)       !! Estimated shape parameters and optional scale
        real(dp), allocatable :: covariance(:,:) !! Optional inverse observed information matrix
        real(dp), allocatable :: bse(:)          !! Optional approximate parameter standard errors
        real(dp) :: llf=0.0_dp                  !! Maximized log-likelihood
        real(dp) :: aic=0.0_dp                  !! -2*llf+2*k
        real(dp) :: bic=0.0_dp                  !! -2*llf+k*log(n)
        integer :: nobs=0                      !! Number of observations
        integer :: iterations=0                !! Nelder-Mead iterations
        integer :: evaluations=0               !! Objective function evaluations
        integer :: status=1                    !! Zero for a valid fitted solution
        logical :: converged=.false.           !! Nelder-Mead convergence flag
        logical :: estimated_scale=.true.      !! Whether the scale was estimated
        logical :: has_covariance=.false.      !! Whether information inversion succeeded
        character(len=200) :: message='Not fitted' !! Status message
        type(discretized_count_model) :: distribution !! Fitted discrete distribution
    contains
        procedure :: predict => discretized_fit_predict
        procedure :: get_distr => discretized_fit_get_distribution
    end type discretized_model_fit_results

    public :: discretized_model_fit_results, discretized_model_fit
    public :: discretized_model_loglike

contains

    function discretized_model_fit(y, distribution, start_params, estimate_scale, &
                                   maxiter, xatol, fatol, compute_covariance) result(fit)
        !! Fit the discretized distribution to nonnegative integer observations.
        !! The default 0.5 initial parameter values and the original-parameter
        !! Nelder-Mead simplex match statsmodels DiscretizedModel 0.14.6.
        integer, intent(in) :: y(:)                         !! Observed integer counts, shape (n)
        type(discretized_count_model), intent(in) :: distribution !! Base discrete distribution
        real(dp), intent(in), optional :: start_params(:)    !! Initial free parameters
        logical, intent(in), optional :: estimate_scale     !! Fit scale, default true
        integer, intent(in), optional :: maxiter             !! Maximum iterations, default 500
        real(dp), intent(in), optional :: xatol              !! Parameter convergence tolerance
        real(dp), intent(in), optional :: fatol              !! Likelihood convergence tolerance
        logical, intent(in), optional :: compute_covariance !! Numerical Hessian inversion, default true
        type(discretized_model_fit_results) :: fit
        integer, allocatable :: distinct(:), freq(:)
        real(dp), allocatable :: theta(:), simplex(:,:), f(:), center(:), xr(:), xe(:), xc(:)
        real(dp) :: tolx,tolf,fr,fe,fc, best
        integer :: k,i,j,niter,nmax,neval
        logical :: estscale,shrink,want_cov

        fit%message='An initialized discretized distribution is required'
        if (distribution%status/=0) return
        fit%message='At least two count observations are required'
        if (size(y)<2) return
        fit%message='Count observations must be nonnegative'
        if (any(y<0)) return

        estscale=.true.
        if (present(estimate_scale)) estscale=estimate_scale
        fit%estimated_scale=estscale
        k=size(distribution%shape)
        if (estscale) k=k+1
        fit%message='The parameter vector must contain one value per free parameter'
        if (present(start_params)) then
            if (size(start_params)/=k) return
            theta=start_params
        else
            allocate(theta(k))
            theta=0.5_dp
        end if
        fit%message='All starting values must be finite'
        if (.not.all(ieee_is_finite(theta))) return
        fit%message='Starting shape and scale parameters are outside their supported domains'
        if (.not.valid_params(distribution,theta,estscale)) return

        nmax=500
        if (present(maxiter)) nmax=maxiter
        fit%message='maxiter must be positive'
        if (nmax<1) return
        tolx=1.0e-8_dp
        tolf=1.0e-8_dp
        if (present(xatol)) tolx=xatol
        if (present(fatol)) tolf=fatol
        fit%message='Optimizer tolerances must be finite and positive'
        if (.not.ieee_is_finite(tolx) .or. .not.ieee_is_finite(tolf)) return
        if (tolx<=0.0_dp .or. tolf<=0.0_dp) return
        want_cov=.true.
        if (present(compute_covariance)) want_cov=compute_covariance

        call count_histogram(y,distinct,freq)
        fit%nobs=size(y)
        if (k==0) then
            fit%params=theta
            fit%llf=-negative_loglike(distinct,freq,distribution,theta,estscale)
            fit%message='Log-likelihood is not finite for these observations'
            if (.not.ieee_is_finite(fit%llf) .or. fit%llf<=-invalid_objective/2.0_dp) return
            fit%distribution=distribution
            fit%aic=-2.0_dp*fit%llf
            fit%bic=fit%aic
            fit%status=0
            fit%converged=.true.
            fit%message='OK; no parameters to optimize'
            return
        end if

        allocate(simplex(k,k+1),f(k+1),center(k),xr(k),xe(k),xc(k))
        simplex(:,1)=theta
        do j=1,k
            simplex(:,j+1)=theta
            if (theta(j)/=0.0_dp) then
                simplex(j,j+1)=1.05_dp*theta(j)
            else
                simplex(j,j+1)=0.00025_dp
            end if
        end do
        do j=1,k+1
            f(j)=negative_loglike(distinct,freq,distribution,simplex(:,j),estscale)
        end do
        neval=k+1
        niter=0
        do while (niter<nmax)
            call sort_simplex(simplex,f)
            if (maxval(abs(simplex(:,2:k+1)-spread(simplex(:,1),2,k)))<=tolx .and. &
                maxval(abs(f(2:k+1)-f(1)))<=tolf) then
                fit%converged=.true.
                exit
            end if
            center=sum(simplex(:,1:k),dim=2)/real(k,dp)
            xr=2.0_dp*center-simplex(:,k+1)
            fr=negative_loglike(distinct,freq,distribution,xr,estscale)
            neval=neval+1
            if (fr<f(1)) then
                xe=center+2.0_dp*(xr-center)
                fe=negative_loglike(distinct,freq,distribution,xe,estscale)
                neval=neval+1
                if (fe<fr) then
                    simplex(:,k+1)=xe
                    f(k+1)=fe
                else
                    simplex(:,k+1)=xr
                    f(k+1)=fr
                end if
            else if (fr<f(k)) then
                simplex(:,k+1)=xr
                f(k+1)=fr
            else
                if (fr<f(k+1)) then
                    xc=center+0.5_dp*(xr-center)
                else
                    xc=center+0.5_dp*(simplex(:,k+1)-center)
                end if
                fc=negative_loglike(distinct,freq,distribution,xc,estscale)
                neval=neval+1
                shrink=.false.
                if (fr<f(k+1)) then
                    if (fc<=fr) then
                        simplex(:,k+1)=xc
                        f(k+1)=fc
                    else
                        shrink=.true.
                    end if
                else
                    if (fc<f(k+1)) then
                        simplex(:,k+1)=xc
                        f(k+1)=fc
                    else
                        shrink=.true.
                    end if
                end if
                if (shrink) then
                    do j=2,k+1
                        simplex(:,j)=simplex(:,1)+0.5_dp*(simplex(:,j)-simplex(:,1))
                        f(j)=negative_loglike(distinct,freq,distribution,simplex(:,j),estscale)
                        neval=neval+1
                    end do
                end if
            end if
            niter=niter+1
        end do
        call sort_simplex(simplex,f)
        best=f(1)
        fit%iterations=niter
        fit%evaluations=neval
        fit%message='No finite likelihood found'
        if (best>=invalid_objective/2.0_dp) return
        fit%params=simplex(:,1)
        fit%llf=-best
        fit%aic=2.0_dp*real(k,dp)-2.0_dp*fit%llf
        fit%bic=log(real(size(y),dp))*real(k,dp)-2.0_dp*fit%llf
        fit%distribution=with_params(distribution,fit%params,estscale)
        fit%status=0
        if (fit%converged) then
            fit%message='OK'
        else
            fit%message='Best finite fit returned; maximum iterations reached'
        end if
        if (want_cov .and. fit%converged) then
            call estimate_covariance(distinct,freq,distribution,fit%params, &
                                     estscale,fit%covariance,fit%bse,fit%has_covariance)
        end if
    end function discretized_model_fit

    function discretized_model_loglike(y,distribution,params,estimate_scale) result(value)
        !! Calculate observed-data log-likelihood for a parameter vector.
        !! An invalid observation or parameter yields negative infinity.
        integer, intent(in) :: y(:)                         !! Observations, shape (n)
        type(discretized_count_model), intent(in) :: distribution !! Distribution template
        real(dp), intent(in) :: params(:)                    !! Free shape and scale parameters
        logical, intent(in), optional :: estimate_scale     !! Fit-scale flag, default true
        real(dp) :: value
        logical :: estscale
        integer, allocatable :: distinct(:), freq(:)
        value=ieee_value(0.0_dp,ieee_negative_inf)
        if (distribution%status/=0 .or. size(y)==0) return
        if (any(y<0)) return
        estscale=.true.
        if (present(estimate_scale)) estscale=estimate_scale
        if (.not.valid_params(distribution,params,estscale)) return
        call count_histogram(y,distinct,freq)
        value=-negative_loglike(distinct,freq,distribution,params,estscale)
        if (value<=-invalid_objective/2.0_dp) value=ieee_value(0.0_dp,ieee_negative_inf)
    end function discretized_model_loglike

    function discretized_fit_predict(self,k_max) result(out)
        !! Predict PMF, log-PMF, CDF and SF for counts 0,...,k_max-1.
        class(discretized_model_fit_results), intent(in) :: self !! Fitted MLE results
        integer, intent(in) :: k_max !! Exclusive upper endpoint (statsmodels convention)
        type(count_distribution_results) :: out
        integer, allocatable :: counts(:)
        integer :: j
        out%message='A valid fitted model and positive k_max are required'
        if (self%status/=0 .or. k_max<=0) return
        counts=[(j,j=0,k_max-1)]
        out=self%distribution%evaluate(counts)
    end function discretized_fit_predict

    function discretized_fit_get_distribution(self) result(out)
        !! Get the fitted distribution, including callback association.
        class(discretized_model_fit_results), intent(in) :: self !! Fitted results
        type(discretized_count_model) :: out
        out=self%distribution
    end function discretized_fit_get_distribution

    logical function valid_params(base,params,estimate_scale) result(valid)
        type(discretized_count_model), intent(in) :: base !! Distribution template
        real(dp), intent(in) :: params(:) !! Candidate parameters
        logical, intent(in) :: estimate_scale !! Whether final entry is scale
        integer :: nsh
        nsh=size(base%shape)
        valid=.false.
        if (size(params)/=nsh+merge(1,0,estimate_scale)) return
        if (.not.all(ieee_is_finite(params))) return
        if (estimate_scale) then
            if (params(nsh+1)<=0.0_dp) return
        end if
        if (trim(base%family)/='callback') then
            if (any(params(1:nsh)<=0.0_dp)) return
        end if
        valid=.true.
    end function valid_params

    function with_params(base,params,estimate_scale) result(current)
        type(discretized_count_model), intent(in) :: base !! Original distribution
        real(dp), intent(in) :: params(:) !! Candidate parameters
        logical, intent(in) :: estimate_scale !! True if scale is estimated
        type(discretized_count_model) :: current
        integer :: nsh
        current=base
        nsh=size(base%shape)
        current%shape=params(:nsh)
        if (estimate_scale) current%scale=params(nsh+1)
    end function with_params

    real(dp) function negative_loglike(distinct,freq,base,params,estimate_scale) result(value)
        integer, intent(in) :: distinct(:) !! Sorted distinct observed counts
        integer, intent(in) :: freq(:) !! Frequency of each count
        type(discretized_count_model), intent(in) :: base !! Distribution template
        real(dp), intent(in) :: params(:) !! Free parameters
        logical, intent(in) :: estimate_scale !! Whether scale is free
        type(discretized_count_model) :: current
        type(count_distribution_results) :: probabilities
        value=invalid_objective
        if (.not.valid_params(base,params,estimate_scale)) return
        current=with_params(base,params,estimate_scale)
        probabilities=current%evaluate(distinct)
        if (probabilities%status/=0) return
        if (any(probabilities%pmf<=0.0_dp)) return
        if (.not.all(ieee_is_finite(probabilities%logpmf))) return
        value=-sum(real(freq,dp)*probabilities%logpmf)
        if (.not.ieee_is_finite(value)) value=invalid_objective
    end function negative_loglike

    subroutine sort_simplex(simplex,values)
        real(dp), intent(inout) :: simplex(:,:) !! Vertices, shape (k,k+1)
        real(dp), intent(inout) :: values(:) !! Objective values per vertex
        real(dp) :: v, row(size(simplex,1))
        integer :: i,j
        do i=2,size(values)
            v=values(i)
            row=simplex(:,i)
            j=i-1
            do while (j>=1)
                if (values(j)<=v) exit
                simplex(:,j+1)=simplex(:,j)
                values(j+1)=values(j)
                j=j-1
            end do
            simplex(:,j+1)=row
            values(j+1)=v
        end do
    end subroutine sort_simplex

    subroutine count_histogram(y,distinct,frequencies)
        integer, intent(in) :: y(:) !! Original observations
        integer, allocatable, intent(out) :: distinct(:) !! Unique counts, sorted
        integer, allocatable, intent(out) :: frequencies(:) !! Counts per distinct value
        integer, allocatable :: sorted(:)
        integer :: j,k,nunique
        sorted=y
        call sort_integers(sorted,1,size(sorted))
        nunique=1
        do j=2,size(sorted)
            if (sorted(j)/=sorted(j-1)) nunique=nunique+1
        end do
        allocate(distinct(nunique),frequencies(nunique))
        k=1
        distinct(1)=sorted(1)
        frequencies(1)=1
        do j=2,size(sorted)
            if (sorted(j)==distinct(k)) then
                frequencies(k)=frequencies(k)+1
            else
                k=k+1
                distinct(k)=sorted(j)
                frequencies(k)=1
            end if
        end do
    end subroutine count_histogram

    recursive subroutine sort_integers(a,lo,hi)
        integer, intent(inout) :: a(:) !! Array sorted in place
        integer, intent(in) :: lo !! First inclusive position
        integer, intent(in) :: hi !! Last inclusive position
        integer :: i,j,pivot,tmp
        if (lo>=hi) return
        pivot=a(lo+(hi-lo)/2)
        i=lo
        j=hi
        do
            do while(a(i)<pivot)
                i=i+1
            end do
            do while(a(j)>pivot)
                j=j-1
            end do
            if (i>j) exit
            tmp=a(i)
            a(i)=a(j)
            a(j)=tmp
            i=i+1
            j=j-1
            if (i>j) exit
        end do
        if (lo<j) call sort_integers(a,lo,j)
        if (i<hi) call sort_integers(a,i,hi)
    end subroutine sort_integers

    subroutine estimate_covariance(distinct,freq,base,params,estimate_scale,covariance,bse,success)
        !! Invert the centered numerical Hessian of negative log-likelihood.
        integer, intent(in) :: distinct(:) !! Unique counts
        integer, intent(in) :: freq(:) !! Multiplicities
        type(discretized_count_model), intent(in) :: base !! Distribution template
        real(dp), intent(in) :: params(:) !! Fitted parameter vector
        logical, intent(in) :: estimate_scale !! Free scale indicator
        real(dp), allocatable, intent(out) :: covariance(:,:) !! Approximate inverse information
        real(dp), allocatable, intent(out) :: bse(:) !! Estimated standard errors
        logical, intent(out) :: success !! True for positive definite information
        real(dp), allocatable :: h(:),hes(:,:),p(:),p1(:),p2(:)
        real(dp) :: f0,fplus,fminus,fpp,fpm,fmp,fmm
        integer :: i,j,k
        success=.false.
        k=size(params)
        if (k==0) return
        allocate(h(k),hes(k,k),p(k),p1(k),p2(k))
        h=max(1.0e-4_dp,1.0e-3_dp*abs(params))
        do i=1,k
            if (i==k .and. estimate_scale) h(i)=min(h(i),0.25_dp*params(i))
            if (trim(base%family)/='callback' .and. i<=size(base%shape)) &
                h(i)=min(h(i),0.25_dp*params(i))
            if (h(i)<=tiny(0.0_dp)) return
        end do
        f0=negative_loglike(distinct,freq,base,params,estimate_scale)
        if (f0>=invalid_objective/2.0_dp) return
        hes=0.0_dp
        do i=1,k
            p=params
            p(i)=params(i)+h(i)
            fplus=negative_loglike(distinct,freq,base,p,estimate_scale)
            p(i)=params(i)-h(i)
            fminus=negative_loglike(distinct,freq,base,p,estimate_scale)
            if (max(fplus,fminus)>=invalid_objective/2.0_dp) return
            hes(i,i)=(fplus-2.0_dp*f0+fminus)/(h(i)*h(i))
            do j=i+1,k
                p1=params
                p1(i)=params(i)+h(i)
                p1(j)=params(j)+h(j)
                fpp=negative_loglike(distinct,freq,base,p1,estimate_scale)
                p1(j)=params(j)-h(j)
                fpm=negative_loglike(distinct,freq,base,p1,estimate_scale)
                p2=params
                p2(i)=params(i)-h(i)
                p2(j)=params(j)+h(j)
                fmp=negative_loglike(distinct,freq,base,p2,estimate_scale)
                p2(j)=params(j)-h(j)
                fmm=negative_loglike(distinct,freq,base,p2,estimate_scale)
                if (max(fpp,fpm,fmp,fmm)>=invalid_objective/2.0_dp) return
                hes(i,j)=(fpp-fpm-fmp+fmm)/(4.0_dp*h(i)*h(j))
                hes(j,i)=hes(i,j)
            end do
        end do
        if (.not.all(ieee_is_finite(hes))) return
        call invert_spd(hes,covariance,success)
        if (.not.success) return
        allocate(bse(k))
        do i=1,k
            bse(i)=sqrt(max(0.0_dp,covariance(i,i)))
        end do
    end subroutine estimate_covariance

    subroutine invert_spd(matrix,inverse,success)
        !! Cholesky factorization followed by triangular solves, no BLAS dependency.
        real(dp), intent(in) :: matrix(:,:) !! Symmetric positive-definite matrix
        real(dp), allocatable, intent(out) :: inverse(:,:) !! Inverse, when factorization succeeds
        logical, intent(out) :: success !! True iff positive definite and nonsingular
        real(dp), allocatable :: lower(:,:),z(:),x(:)
        real(dp) :: s
        integer :: k,i,j,c
        success=.false.
        k=size(matrix,1)
        allocate(lower(k,k),z(k),x(k),inverse(k,k))
        lower=0.0_dp
        do i=1,k
            do j=1,i
                s=matrix(i,j)-sum(lower(i,1:j-1)*lower(j,1:j-1))
                if (i==j) then
                    if (.not.ieee_is_finite(s) .or. s<=1.0e-12_dp) then
                        deallocate(inverse)
                        return
                    end if
                    lower(i,j)=sqrt(s)
                else
                    lower(i,j)=s/lower(j,j)
                end if
            end do
        end do
        do c=1,k
            z=0.0_dp
            x=0.0_dp
            do i=1,k
                s=0.0_dp
                if (i==c) s=1.0_dp
                z(i)=(s-sum(lower(i,1:i-1)*z(1:i-1)))/lower(i,i)
            end do
            do i=k,1,-1
                x(i)=(z(i)-sum(lower(i+1:k,i)*x(i+1:k)))/lower(i,i)
            end do
            inverse(:,c)=x
        end do
        inverse=0.5_dp*(inverse+transpose(inverse))
        success=.true.
    end subroutine invert_spd

end module statsmodels_discretized_mle
