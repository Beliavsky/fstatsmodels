! SPDX-License-Identifier: MIT
! Elastic-net-regularized Gaussian, binomial-logit and Poisson-log regression.
! Independent implementation of statsmodels.base.elastic_net.fit_elasticnet
! objective, using coordinate descent (Gaussian) and proximal IRLS (GLMs).
module statsmodels_elastic_net
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: elastic_net_fit, elastic_net_results

    type :: elastic_net_results
        real(dp), allocatable :: params(:)           !! Fitted coefficients (p)
        real(dp), allocatable :: fittedvalues(:)     !! Fitted response means (n)
        real(dp), allocatable :: linear_predictor(:) !! Linear predictors incl. offset (n)
        real(dp) :: objective = huge(1.0_dp)         !! Negative log likelihood/n (without constant) + penalty
        real(dp) :: llf = -huge(1.0_dp)              !! Full unpenalized log likelihood
        real(dp) :: penalty = 0.0_dp                 !! Elastic-net penalty at optimum
        integer :: iterations = 0                   !! Outer iterations (Gaussian: coordinate sweeps)
        integer :: inner_sweeps = 0                 !! Total coordinate sweeps across iterations
        integer :: status = 1                       !! 0 success, 1 input, 2 no convergence, 3 numerical
        logical :: converged = .false.              !! Stationarity/convergence achieved
        character(len=12) :: family = ''             !! gaussian, binomial, poisson
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: predict => elastic_net_predict
    end type elastic_net_results

contains

    function elastic_net_fit(y, x, family, alpha, l1_wt, alpha_vector, offset, exposure, &
                             start_params, max_iter, max_cd_iter, tol) result(res)
        !! Minimize -loglike/n + sum_j alpha_j*(l1_wt*abs(beta_j) + (1-l1_wt)*beta_j**2/2).
        !! Design matrix includes any intercept, whose penalty may be set to zero using alpha_vector.
        real(dp), intent(in) :: y(:)                      !! Response (n), Bernoulli 0/1 or nonnegative integer Poisson
        real(dp), intent(in) :: x(:,:)                    !! Design matrix (n,p), including any desired intercept
        character(len=*), intent(in) :: family           !! gaussian, binomial, or poisson
        real(dp), intent(in), optional :: alpha          !! Scalar nonnegative penalty, default 0.05
        real(dp), intent(in), optional :: l1_wt          !! L1 proportion, in [0,1], default 1
        real(dp), intent(in), optional :: alpha_vector(:) !! Coefficient penalties (p); alternative to alpha
        real(dp), intent(in), optional :: offset(:)      !! Additive linear-predictor offsets (n)
        real(dp), intent(in), optional :: exposure(:)    !! Positive exposure (n), Poisson only; adds log(exposure)
        real(dp), intent(in), optional :: start_params(:)!! Initial coefficients (p), default zero
        integer, intent(in), optional :: max_iter        !! Maximum outer sweeps/IRLS iterations, default 300
        integer, intent(in), optional :: max_cd_iter     !! Maximum inner coordinate sweeps, default 3000
        real(dp), intent(in), optional :: tol            !! Coefficient convergence tolerance, default 1e-9
        type(elastic_net_results) :: res
        real(dp), allocatable :: avec(:), b(:), candidate(:), proposal(:), base(:), eta(:)
        real(dp), allocatable :: mu(:), w(:), pseudo_y(:), trial(:), neweta(:), scratch(:)
        real(dp) :: l1, lambda, tolerance, oldobj, newobj, step, difference
        integer :: n, p, it, outer_limit, cd_limit, nsweeps, ls
        logical :: inner_ok, accepted

        n=size(y)
        p=size(x,2)
        res%family=family
        if (n<2 .or. p<1 .or. size(x,1)/=n) then
            res%message='Require y(n) and x(n,p), n>=2, p>=1'
            return
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) then
            res%message='Nonfinite response or design'
            return
        end if
        select case (family)
        case ('gaussian')
        case ('binomial')
            if (any(y/=0.0_dp .and. y/=1.0_dp)) then
                res%message='Binomial family requires zero-one observations'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(y/=anint(y))) then
                res%message='Poisson family requires nonnegative integer counts'
                return
            end if
        case default
            res%message='Supported families: gaussian, binomial, poisson'
            return
        end select
        if (present(exposure)) then
            if (family/='poisson') then
                res%message='Exposure is supported only for Poisson regression'
                return
            end if
            if (size(exposure)/=n) then
                res%message='Exposure length differs from observations'
                return
            end if
            if (.not.all(ieee_is_finite(exposure))) then
                res%message='Exposure must be finite and positive'
                return
            end if
            if (any(exposure<=0.0_dp)) then
                res%message='Exposure must be positive'
                return
            end if
        end if
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Offset length differs from observations'
                return
            end if
            if (.not.all(ieee_is_finite(offset))) then
                res%message='Offset must be finite'
                return
            end if
        end if
        l1=1.0_dp
        if (present(l1_wt)) l1=l1_wt
        lambda=0.05_dp
        if (present(alpha)) lambda=alpha
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        outer_limit=300
        if (present(max_iter)) outer_limit=max_iter
        cd_limit=3000
        if (present(max_cd_iter)) cd_limit=max_cd_iter
        if (.not.ieee_is_finite(l1) .or. l1<0.0_dp .or. l1>1.0_dp .or. &
            .not.ieee_is_finite(lambda) .or. lambda<0.0_dp .or. &
            .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp .or. &
            outer_limit<1 .or. cd_limit<1) then
            res%message='Require nonnegative alpha, l1_wt in [0,1], positive tol and iteration limits'
            return
        end if
        if (present(alpha_vector) .and. present(alpha)) then
            res%message='Use either alpha or alpha_vector, not both'
            return
        end if
        allocate(avec(p),b(p),candidate(p),base(n),eta(n),mu(n),w(n),pseudo_y(n), &
                 proposal(p),trial(p),neweta(n),scratch(n))
        avec=lambda
        if (present(alpha_vector)) then
            if (size(alpha_vector)/=p) then
                res%message='alpha_vector must have p elements'
                return
            end if
            if (.not.all(ieee_is_finite(alpha_vector))) then
                res%message='Penalty weights must be finite'
                return
            end if
            if (any(alpha_vector<0.0_dp)) then
                res%message='Penalty weights must be nonnegative'
                return
            end if
            avec=alpha_vector
        end if
        b=0.0_dp
        if (present(start_params)) then
            if (size(start_params)/=p) then
                res%message='start_params length must equal p'
                return
            end if
            if (.not.all(ieee_is_finite(start_params))) then
                res%message='start_params must be finite'
                return
            end if
            b=start_params
        end if
        base=0.0_dp
        if (present(offset)) base=offset
        if (present(exposure)) base=base+log(exposure)
        eta=matmul(x,b)+base
        call evaluate(y,eta,family,mu,oldobj)
        oldobj=oldobj+elastic_penalty(b,avec,l1)
        if (.not.ieee_is_finite(oldobj)) then
            res%status=3
            res%message='Initial objective is nonfinite'
            return
        end if
        do it=1,outer_limit
            if (family=='gaussian') then
                w=1.0_dp
                pseudo_y=y-base
                candidate=b
                call coordinate_descent(pseudo_y,x,w,avec,l1,candidate,cd_limit,tolerance, &
                                        nsweeps,inner_ok)
                res%inner_sweeps=res%inner_sweeps+nsweeps
            else
                call working_response(y,family,mu,w,scratch)
                pseudo_y=(eta-base)+scratch
                candidate=b
                call coordinate_descent(pseudo_y,x,w,avec,l1,candidate,cd_limit, &
                                        max(1.0e-12_dp,tolerance*0.2_dp),nsweeps,inner_ok)
                res%inner_sweeps=res%inner_sweeps+nsweeps
            end if
            if (.not.all(ieee_is_finite(candidate))) then
                res%status=3
                res%message='Nonfinite coordinate-descent coefficients'
                return
            end if
            accepted=.false.
            step=1.0_dp
            do ls=1,45
                trial=b+step*(candidate-b)
                neweta=matmul(x,trial)+base
                call evaluate(y,neweta,family,mu,newobj)
                newobj=newobj+elastic_penalty(trial,avec,l1)
                if (ieee_is_finite(newobj)) then
                    if (newobj<=oldobj+1.0e-13_dp*max(1.0_dp,abs(oldobj))) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*0.5_dp
            end do
            if (.not.accepted) then
                res%status=3
                res%message='Proximal-IRLS line search failed'
                return
            end if
            difference=maxval(abs(trial-b))
            b=trial
            eta=neweta
            oldobj=newobj
            res%iterations=it
            if (difference<=tolerance*(1.0_dp+maxval(abs(b))) .and. inner_ok) then
                res%converged=.true.
                exit
            end if
        end do
        res%params=b
        res%linear_predictor=eta
        call evaluate(y,eta,family,mu,newobj)
        res%fittedvalues=mu
        res%penalty=elastic_penalty(b,avec,l1)
        res%objective=newobj+res%penalty
        res%llf=full_loglike(y,eta,mu,family)
        if (.not.res%converged) then
            res%status=2
            res%message='Maximum iterations reached before convergence'
        else
            res%status=0
            res%message='Converged'
        end if
    end function elastic_net_fit

    subroutine coordinate_descent(z,x,w,alpha,l1,b,maxiter,tol,nsweeps,converged)
        !! Solve (1/2n)*sum_i w_i*(z_i - x_i beta)**2 + elastic-net penalty.
        real(dp), intent(in) :: z(:)        !! Adjusted working response (n)
        real(dp), intent(in) :: x(:,:)      !! Design (n,p)
        real(dp), intent(in) :: w(:)        !! Positive diagonal working weights (n)
        real(dp), intent(in) :: alpha(:)    !! Penalty per coefficient (p)
        real(dp), intent(in) :: l1          !! L1 fraction
        real(dp), intent(inout) :: b(:)     !! Coefficients on entry and exit (p)
        integer, intent(in) :: maxiter     !! Maximum sweeps
        real(dp), intent(in) :: tol        !! Coefficient tolerance
        integer, intent(out) :: nsweeps    !! Sweeps performed
        logical, intent(out) :: converged  !! True if coordinate updates are sufficiently small
        real(dp), allocatable :: residual(:)
        real(dp) :: den, numerator, updated, old, maxchange, scale
        integer :: j, it, n
        n=size(z)
        residual=z-matmul(x,b)
        converged=.false.
        nsweeps=0
        do it=1,maxiter
            maxchange=0.0_dp
            do j=1,size(b)
                old=b(j)
                den=dot_product(w,x(:,j)**2)/real(n,dp)
                numerator=dot_product(w*x(:,j),residual)/real(n,dp)+den*old
                den=den+alpha(j)*(1.0_dp-l1)
                if (den<=tiny(1.0_dp)) then
                    updated=0.0_dp
                else
                    updated=soft_threshold(numerator,alpha(j)*l1)/den
                end if
                if (.not.ieee_is_finite(updated)) return
                b(j)=updated
                residual=residual-x(:,j)*(updated-old)
                maxchange=max(maxchange,abs(updated-old))
            end do
            nsweeps=it
            scale=1.0_dp+maxval(abs(b))
            if (maxchange<=tol*scale) then
                converged=.true.
                exit
            end if
        end do
    end subroutine coordinate_descent

    pure real(dp) function soft_threshold(value,thresh) result(x)
        real(dp), intent(in) :: value  !! Unpenalized coordinate target
        real(dp), intent(in) :: thresh !! L1 penalty threshold
        x=sign(max(abs(value)-thresh,0.0_dp),value)
    end function soft_threshold

    pure real(dp) function elastic_penalty(b,alpha,l1) result(value)
        real(dp), intent(in) :: b(:)     !! Coefficients
        real(dp), intent(in) :: alpha(:) !! Per-coefficient penalties
        real(dp), intent(in) :: l1       !! L1 fraction
        value=sum(alpha*(l1*abs(b)+0.5_dp*(1.0_dp-l1)*b*b))
    end function elastic_penalty

    subroutine evaluate(y,eta,family,mu,value)
        !! Stable negative log-likelihood (minus terms constant in the parameters) per observation.
        real(dp), intent(in) :: y(:)        !! Observed responses
        real(dp), intent(in) :: eta(:)      !! Linear predictor
        character(len=*), intent(in) :: family !! Distribution family
        real(dp), intent(out) :: mu(:)      !! Means
        real(dp), intent(out) :: value      !! Smooth negative loglike / n
        integer :: i, n
        n=size(y)
        value=huge(1.0_dp)
        if (.not.all(ieee_is_finite(eta))) return
        select case (family)
        case('gaussian')
            mu=eta
            value=0.5_dp*sum((y-mu)**2)/real(n,dp)
        case('binomial')
            do i=1,n
                if (eta(i)>=0.0_dp) then
                    mu(i)=1.0_dp/(1.0_dp+exp(-eta(i)))
                else
                    mu(i)=exp(eta(i))/(1.0_dp+exp(eta(i)))
                end if
            end do
            value=sum(max(eta,0.0_dp)+log(1.0_dp+exp(-abs(eta)))-y*eta)/real(n,dp)
        case('poisson')
            if (any(eta>80.0_dp)) return
            mu=exp(eta)
            value=sum(mu-y*eta)/real(n,dp)
        end select
    end subroutine evaluate

    subroutine working_response(y,family,mu,w,zstep)
        !! IRLS weights and increment z-eta, with curvature floor for numerical stability.
        real(dp), intent(in) :: y(:)         !! Observations
        character(len=*), intent(in) :: family !! binomial or poisson
        real(dp), intent(in) :: mu(:)        !! Means from evaluate
        real(dp), intent(out) :: w(:)        !! Working curvature per observation
        real(dp), intent(out) :: zstep(:)    !! (y-mu)/working curvature
        select case(family)
        case('binomial')
            w=max(mu*(1.0_dp-mu),1.0e-9_dp)
        case('poisson')
            w=max(mu,1.0e-9_dp)
        end select
        zstep=(y-mu)/w
    end subroutine working_response

    real(dp) function full_loglike(y,eta,mu,family) result(value)
        real(dp), intent(in) :: y(:)    !! Observations
        real(dp), intent(in) :: eta(:)  !! Linear predictor
        real(dp), intent(in) :: mu(:)   !! Response means
        character(len=*), intent(in) :: family !! Family
        integer :: i
        real(dp), parameter :: pi=acos(-1.0_dp)
        value=0.0_dp
        select case(family)
        case('gaussian')
            value=-0.5_dp*sum((y-mu)**2)-0.5_dp*real(size(y),dp)*log(2.0_dp*pi)
        case('binomial')
            value=sum(y*eta-max(eta,0.0_dp)-log(1.0_dp+exp(-abs(eta))))
        case('poisson')
            value=sum(y*eta-mu)
            do i=1,size(y)
                value=value-log_gamma(y(i)+1.0_dp)
            end do
        end select
    end function full_loglike

    function elastic_net_predict(self,x,offset,exposure) result(pred)
        class(elastic_net_results), intent(in) :: self !! Fitted elastic-net result
        real(dp), intent(in) :: x(:,:)                 !! New design matrix (nnew,p)
        real(dp), intent(in), optional :: offset(:)    !! New offsets (nnew)
        real(dp), intent(in), optional :: exposure(:)  !! New positive exposures, Poisson only
        real(dp), allocatable :: pred(:)               !! Predicted response means (nnew)
        real(dp), allocatable :: eta(:)
        integer :: n
        n=size(x,1)
        allocate(pred(n))
        pred=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.allocated(self%params)) return
        if (size(x,2)/=size(self%params) .or. .not.all(ieee_is_finite(x))) return
        eta=matmul(x,self%params)
        if (present(offset)) then
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            eta=eta+offset
        end if
        if (present(exposure)) then
            if (self%family/='poisson') return
            if (size(exposure)/=n) return
            if (.not.all(ieee_is_finite(exposure))) return
            if (any(exposure<=0.0_dp)) return
            eta=eta+log(exposure)
        end if
        if (.not.all(ieee_is_finite(eta))) return
        select case (self%family)
        case('gaussian')
            pred=eta
        case('binomial')
            where (eta>=0.0_dp)
                pred=1.0_dp/(1.0_dp+exp(-eta))
            elsewhere
                pred=exp(eta)/(1.0_dp+exp(eta))
            end where
        case('poisson')
            if (any(eta>80.0_dp)) return
            pred=exp(eta)
        end select
    end function elastic_net_predict
end module statsmodels_elastic_net
