! SPDX-License-Identifier: MIT
! Penalized B-spline generalized additive models (statsmodels.gam.GLMGam subset).
module statsmodels_gam
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    public :: gam_bspline_smoother, gam_results, bsplines, glm_gam_fit

    type :: gam_bspline_smoother
        !! Multiple regression spline terms; one independent basis per column of x.
        integer :: nobs = 0                            !! Number of training rows
        integer :: nterms = 0                          !! Number of smooth covariates
        integer :: nbasis = 0                          !! Sum of spline basis dimensions
        integer :: status = 1                          !! 0: valid spline basis
        logical :: include_intercept = .false.         !! Keep first B-spline basis column
        character(len=160) :: message = 'Not initialized'
        integer, allocatable :: df(:)                   !! Number of full basis functions per smooth term
        integer, allocatable :: degree(:)               !! Polynomial degree per smooth term
        integer, allocatable :: nknots(:)               !! Number of knots per smooth term
        integer, allocatable :: offsets(:)              !! 1-based start of each basis block, length nterms+1
        real(dp), allocatable :: knots(:,:)             !! Full repeated knot vectors (maxknots,nterms)
        real(dp), allocatable :: xmin(:), xmax(:)       !! Training-domain limits
        real(dp), allocatable :: basis(:,:)             !! Training basis (nobs,nbasis)
        real(dp), allocatable :: penalty(:,:)           !! Block-diagonal integrated (B'')'B'' (nbasis,nbasis)
    contains
        procedure :: transform => gam_bspline_transform
    end type gam_bspline_smoother

    type :: gam_results
        !! Penalized GLM with identity/logit/log canonical link.
        integer :: status = 1                          !! 0: solved; 2: no convergence; >2: invalid input
        integer :: iterations = 0                      !! PIRLS iterations used
        integer :: nlinear = 0                         !! Number of unpenalized linear columns
        integer :: nobs = 0                            !! Number of response observations
        logical :: converged = .false.                 !! PIRLS convergence flag
        character(len=12) :: family = ''                !! gaussian, binomial, poisson
        character(len=160) :: message = 'Not fitted'
        real(dp) :: scale = 1.0_dp                      !! Estimated Gaussian dispersion; 1 otherwise
        real(dp) :: edf = 0.0_dp                        !! Trace of weighted hat matrix
        real(dp) :: df_resid = 0.0_dp                   !! nobs - effective df
        real(dp) :: deviance = 0.0_dp                   !! Unpenalized GLM deviance
        real(dp) :: llf = 0.0_dp                        !! Unpenalized family log likelihood
        real(dp) :: penalized_deviance = 0.0_dp         !! Deviance + 2*beta' S beta
        real(dp), allocatable :: params(:)             !! [linear coefficients, spline coefficients]
        real(dp), allocatable :: bse(:)                !! sqrt(diag(cov_params))
        real(dp), allocatable :: cov_params(:,:)       !! Inverse weighted penalized Hessian * scale
        real(dp), allocatable :: fittedvalues(:)       !! Conditional response means
        real(dp), allocatable :: linear_predictor(:)   !! Link-scale predictions including offset
        real(dp), allocatable :: resid_response(:)     !! Response residuals
    contains
        procedure :: predict => gam_predict
    end type gam_results

contains

    function bsplines(x, df, degree, include_intercept, spacing) result(s)
        !! Create quantile (default) or equally spaced regression B-spline bases.
        real(dp), intent(in) :: x(:,:)                !! Smooth covariates (n,m), one per column
        integer, intent(in) :: df(:)                  !! Full spline basis size for each column, >=degree+1
        integer, intent(in), optional :: degree(:)   !! Degree for each column (default 3)
        logical, intent(in), optional :: include_intercept !! Retain first basis column (default false)
        character(len=*), intent(in), optional :: spacing !! 'quantile' (default) or 'equal'
        type(gam_bspline_smoother) :: s
        integer :: n, m, j, i, kk, ni, p, a, b, nfull
        real(dp) :: lower, upper, prob, q, delta
        real(dp), allocatable :: sorted(:), full(:), der2(:), knots(:)
        character(len=16) :: spacing_name
        n = size(x,1)
        m = size(x,2)
        if (n < 4 .or. m < 1 .or. size(df) /= m) then
            s%message = 'Need at least four observations and matching df for each smooth term'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            s%message = 'Smooth covariates must be finite'
            return
        end if
        allocate(s%df(m), s%degree(m), s%offsets(m+1), s%nknots(m), s%xmin(m), s%xmax(m))
        s%df = df
        s%degree = 3
        if (present(degree)) then
            if (size(degree) /= m) then
                s%message = 'degree must have one element per smooth term'
                return
            end if
            s%degree = degree
        end if
        if (present(include_intercept)) s%include_intercept = include_intercept
        spacing_name = 'quantile'
        if (present(spacing)) spacing_name = trim(spacing)
        if (spacing_name /= 'quantile' .and. spacing_name /= 'equal') then
            s%message = 'Spline spacing must be quantile or equal'
            return
        end if
        if (any(s%degree < 2) .or. any(s%degree > 5) .or. any(df < s%degree+1)) then
            s%message = 'Spline degree must be 2..5 and df >= degree+1'
            return
        end if
        if (spacing_name=='equal') then
            if (any(df-s%degree-1<2)) then
                s%message='Equal spacing requires at least two interior knots per term'
                return
            end if
        end if
        s%offsets(1) = 1
        do j = 1,m
            s%xmin(j) = minval(x(:,j))
            s%xmax(j) = maxval(x(:,j))
            if (s%xmin(j) >= s%xmax(j)) then
                s%message = 'Smooth covariates must have nonzero range'
                return
            end if
            s%nknots(j) = s%df(j)+s%degree(j)+1
            s%offsets(j+1) = s%offsets(j)+df(j)-merge(0,1,s%include_intercept)
        end do
        s%nobs = n
        s%nterms = m
        s%nbasis = s%offsets(m+1)-1
        allocate(s%knots(maxval(s%nknots),m), s%basis(n,s%nbasis), s%penalty(s%nbasis,s%nbasis))
        s%knots = 0.0_dp
        s%basis = 0.0_dp
        s%penalty = 0.0_dp
        do j = 1,m
            p = s%degree(j)
            nfull = df(j)
            ni = nfull-p-1
            kk = s%nknots(j)
            lower = s%xmin(j)
            upper = s%xmax(j)
            if (spacing_name=='quantile') then
                s%knots(1:p+1,j) = lower
                s%knots(kk-p:kk,j) = upper
            else
                delta=(upper-lower)/real(ni+1,dp)
                do i=1,p+1
                    s%knots(i,j) = lower+real(i-p-1,dp)*delta
                    s%knots(kk-p-1+i,j) = upper+real(i-1,dp)*delta
                end do
                s%xmin(j)=s%knots(1,j)
                s%xmax(j)=s%knots(kk,j)
            end if
            if (ni > 0) then
                allocate(sorted(n))
                sorted = x(:,j)
                call sort_ascending(sorted,1,n)
                do i=1,ni
                    prob = real(i,dp)/real(ni+1,dp)
                    if (spacing_name == 'quantile') then
                        q = prob*real(n-1,dp) + 1.0_dp
                        a = int(q)
                        b = min(a+1,n)
                        delta = q-real(a,dp)
                        s%knots(p+1+i,j) = (1.0_dp-delta)*sorted(a)+delta*sorted(b)
                    else
                        s%knots(p+1+i,j) = lower+prob*(upper-lower)
                    end if
                end do
                deallocate(sorted)
            end if
            a=s%offsets(j)
            b=s%offsets(j+1)-1
            allocate(full(nfull),der2(nfull),knots(kk))
            knots=s%knots(1:kk,j)
            do i=1,n
                call bspline_eval(knots,p,x(i,j),full,der2)
                if (s%include_intercept) then
                    s%basis(i,a:b)=full
                else
                    s%basis(i,a:b)=full(2:)
                end if
            end do
            ! Simpson quadrature is exact for cubic B-spline integrated squared
            ! second derivative, as the integrand is piecewise quadratic.
            call bspline_penalty(knots,p,s%include_intercept,s%penalty(a:b,a:b))
            deallocate(full,der2,knots)
        end do
        s%status=0
        s%message='OK'
    end function bsplines

    function gam_bspline_transform(self, x_new, ierr) result(basis)
        !! Evaluate a trained smoother at new covariates inside its training knots.
        class(gam_bspline_smoother), intent(in) :: self !! Constructed basis
        real(dp), intent(in) :: x_new(:,:)             !! Smooth covariates (n_new,nterms)
        integer, intent(out), optional :: ierr        !! 0 on success; >0 on invalid data/range
        real(dp), allocatable :: basis(:,:)
        real(dp), allocatable :: full(:), d2(:)
        integer :: n, i,j,a,b,code
        n=size(x_new,1)
        allocate(basis(n,self%nbasis))
        basis=ieee_value(0.0_dp,ieee_quiet_nan)
        code=0
        if (self%status /= 0 .or. size(x_new,2) /= self%nterms) code=1
        if (code==0) then
            if (.not. all(ieee_is_finite(x_new))) code=2
        end if
        if (code==0) then
            do j=1,self%nterms
                if (any(x_new(:,j)<self%xmin(j)) .or. any(x_new(:,j)>self%xmax(j))) code=3
            end do
        end if
        if (code==0) then
            do j=1,self%nterms
                a=self%offsets(j)
                b=self%offsets(j+1)-1
                allocate(full(self%df(j)),d2(self%df(j)))
                do i=1,n
                    call bspline_eval(self%knots(1:self%nknots(j),j),self%degree(j),x_new(i,j),full,d2)
                    if (self%include_intercept) then
                        basis(i,a:b)=full
                    else
                        basis(i,a:b)=full(2:)
                    end if
                end do
                deallocate(full,d2)
            end do
        end if
        if (present(ierr)) ierr=code
    end function gam_bspline_transform

    function glm_gam_fit(y, smoother, family, alpha, exog, offset, max_iter, tol) result(r)
        !! Fit a penalized additive GLM with canonical links via PIRLS.
        real(dp), intent(in) :: y(:)                    !! Response, length n
        type(gam_bspline_smoother), intent(in) :: smoother !! Previously constructed splines
        character(len=*), intent(in), optional :: family !! gaussian(default), binomial, poisson
        real(dp), intent(in), optional :: alpha(:)      !! Smoothing penalties per smooth term (default zero)
        real(dp), intent(in), optional :: exog(:,:)     !! Unpenalized linear regressors (n,k), no automatic constant
        real(dp), intent(in), optional :: offset(:)     !! Known link-scale offsets, length n
        integer, intent(in), optional :: max_iter      !! PIRLS iteration limit (default 200)
        real(dp), intent(in), optional :: tol           !! Coefficient convergence tolerance (default 1e-10)
        type(gam_results) :: r
        integer :: n,nlin,k,it,max_iterations,i,j,a,b
        real(dp) :: tolerance,mui,wi,zz,delta,crit,yy,mu,tracehat
        real(dp), allocatable :: design(:,:),pen(:,:),beta(:),next_beta(:),eta(:),muvec(:), &
            offset_vec(:),w(:),z(:),gram(:,:),lhs(:,:),rhs(:),chol(:,:),invmat(:,:), &
            penalty_alpha(:),residual(:), bvec(:)
        logical :: solved
        character(len=12) :: fam
        n=size(y)
        nlin=0
        if (present(exog)) nlin=size(exog,2)
        k=nlin+smoother%nbasis
        fam='gaussian'
        if (present(family)) fam=trim(family)
        r%family=fam
        if (smoother%status/=0 .or. smoother%nobs/=n .or. k<1) then
            r%message='Smoother must be valid and fitted to exactly the response rows'
            return
        end if
        if (fam/='gaussian' .and. fam/='binomial' .and. fam/='poisson') then
            r%message='Supported families: gaussian, binomial, poisson'
            return
        end if
        if (.not.all(ieee_is_finite(y))) then
            r%message='Response values must be finite'
            return
        end if
        if (fam=='binomial') then
            if (any(y<0.0_dp) .or. any(y>1.0_dp)) then
                r%message='Binomial responses must lie in [0,1]'
                return
            end if
        else if (fam=='poisson') then
            if (any(y<0.0_dp) .or. any(abs(y-anint(y))>1.0e-10_dp)) then
                r%message='Poisson responses must be nonnegative integer counts'
                return
            end if
        end if
        if (present(exog)) then
            if (size(exog,1)/=n) then
                r%message='exog must have nobs rows'
                return
            end if
            if (.not.all(ieee_is_finite(exog))) then
                r%message='exog must be finite'
                return
            end if
        end if
        if (present(offset)) then
            if (size(offset)/=n) then
                r%message='offset must have nobs elements'
                return
            end if
            if (.not.all(ieee_is_finite(offset))) then
                r%message='offset must be finite'
                return
            end if
        end if
        allocate(penalty_alpha(smoother%nterms))
        penalty_alpha=0.0_dp
        if (present(alpha)) then
            if (size(alpha)/=smoother%nterms) then
                r%message='alpha must provide one nonnegative penalty per smooth term'
                return
            end if
            if (.not.all(ieee_is_finite(alpha)) .or. any(alpha<0.0_dp)) then
                r%message='Smoothing penalties must be finite and nonnegative'
                return
            end if
            penalty_alpha=alpha
        end if
        max_iterations=200
        if (present(max_iter)) max_iterations=max_iter
        tolerance=1.0e-10_dp
        if (present(tol)) tolerance=tol
        if (max_iterations<1 .or. tolerance<=0.0_dp) then
            r%message='max_iter must be positive and tol > 0'
            return
        end if
        allocate(design(n,k),pen(k,k),beta(k),next_beta(k),eta(n),muvec(n), &
            offset_vec(n),w(n),z(n),gram(k,k),lhs(k,k),rhs(k),chol(k,k), &
            invmat(k,k),residual(n),bvec(k))
        if (present(exog)) design(:,1:nlin)=exog
        design(:,nlin+1:k)=smoother%basis
        pen=0.0_dp
        do j=1,smoother%nterms
            a=nlin+smoother%offsets(j)
            b=nlin+smoother%offsets(j+1)-1
            pen(a:b,a:b)=penalty_alpha(j)*smoother%penalty(smoother%offsets(j):smoother%offsets(j+1)-1, &
                                                       smoother%offsets(j):smoother%offsets(j+1)-1)
        end do
        offset_vec=0.0_dp
        if (present(offset)) offset_vec=offset
        beta=0.0_dp
        if (fam=='gaussian') then
            muvec=y
            eta=y
        else if (fam=='binomial') then
            muvec=(y+0.5_dp)/2.0_dp
            eta=log(muvec/(1.0_dp-muvec))
        else
            muvec=(y+0.5_dp)/2.0_dp
            eta=log(muvec)
        end if
        do it=1,max_iterations
            do i=1,n
                mui=muvec(i)
                wi=1.0_dp
                zz=y(i)
                select case(fam)
                case('gaussian')
                    wi=1.0_dp
                    zz=y(i)
                case('binomial')
                    wi=max(1.0e-12_dp,mui*(1.0_dp-mui))
                    zz=eta(i)+(y(i)-mui)/wi
                case('poisson')
                    wi=max(1.0e-12_dp,mui)
                    zz=eta(i)+(y(i)-mui)/wi
                end select
                w(i)=wi
                z(i)=zz-offset_vec(i)
            end do
            call gram_and_rhs(design,w,z,gram,rhs)
            lhs=gram+2.0_dp*pen
            call cholesky_factor(lhs,chol,solved)
            if (.not.solved) then
                r%status=4
                r%message='Penalized design is rank deficient or not positive definite'
                return
            end if
            call cholesky_solve(chol,rhs,next_beta)
            eta=matmul(design,next_beta)+offset_vec
            do i=1,n
                select case(fam)
                case('gaussian')
                    muvec(i)=eta(i)
                case('binomial')
                    muvec(i)=inv_logit(eta(i))
                case('poisson')
                    muvec(i)=exp(max(-30.0_dp,min(30.0_dp,eta(i))))
                end select
            end do
            delta=maxval(abs(next_beta-beta))
            crit=tolerance*(1.0_dp+maxval(abs(next_beta)))
            beta=next_beta
            if (delta<=crit .or. fam=='gaussian') then
                r%converged=.true.
                exit
            end if
        end do
        r%iterations=min(it,max_iterations)
        ! Recompute final information matrix at the converged means.
        do i=1,n
            select case(fam)
            case('gaussian')
                w(i)=1.0_dp
            case('binomial')
                w(i)=max(1.0e-12_dp,muvec(i)*(1.0_dp-muvec(i)))
            case('poisson')
                w(i)=max(1.0e-12_dp,muvec(i))
            end select
        end do
        call gram_and_rhs(design,w,y,gram,rhs)
        lhs=gram+2.0_dp*pen
        call cholesky_factor(lhs,chol,solved)
        if (.not.solved) then
            r%status=4
            r%message='Final penalized Hessian is not positive definite'
            return
        end if
        do j=1,k
            bvec=0.0_dp
            bvec(j)=1.0_dp
            call cholesky_solve(chol,bvec,invmat(:,j))
        end do
        tracehat=0.0_dp
        do j=1,k
            tracehat=tracehat+dot_product(invmat(j,:),gram(:,j))
        end do
        r%edf=tracehat
        r%df_resid=real(n,dp)-tracehat
        if (r%df_resid<=1.0e-8_dp) then
            r%status=5
            r%message='Nonpositive effective residual degrees of freedom'
            return
        end if
        r%deviance=0.0_dp
        r%llf=0.0_dp
        residual=y-muvec
        do i=1,n
            mui=muvec(i)
            yy=y(i)
            select case(fam)
            case('gaussian')
                r%deviance=r%deviance+residual(i)**2
            case('binomial')
                mu=max(1.0e-15_dp,min(1.0_dp-1.0e-15_dp,mui))
                r%llf=r%llf+yy*log(mu)+(1.0_dp-yy)*log(1.0_dp-mu)
                if (yy>0.0_dp) r%deviance=r%deviance+2.0_dp*yy*log(yy/mu)
                if (yy<1.0_dp) r%deviance=r%deviance+2.0_dp*(1.0_dp-yy)*log((1.0_dp-yy)/(1.0_dp-mu))
            case('poisson')
                mu=max(1.0e-15_dp,mui)
                r%llf=r%llf+yy*log(mu)-mu-log_gamma(yy+1.0_dp)
                r%deviance=r%deviance+2.0_dp*(mu-yy)
                if (yy>0.0_dp) r%deviance=r%deviance+2.0_dp*yy*log(yy/mu)
            end select
        end do
        r%scale=1.0_dp
        if (fam=='gaussian') then
            r%scale=r%deviance/r%df_resid
            if (r%scale<=0.0_dp) then
                r%status=5
                r%message='Gaussian scale estimate is nonpositive'
                return
            end if
            r%llf=-0.5_dp*real(n,dp)*(log(2.0_dp*pi*r%deviance/real(n,dp))+1.0_dp)
        end if
        r%penalized_deviance=r%deviance+2.0_dp*dot_product(beta,matmul(pen,beta))
        r%nobs=n
        r%nlinear=nlin
        allocate(r%params(k),r%bse(k),r%cov_params(k,k),r%fittedvalues(n), &
            r%linear_predictor(n),r%resid_response(n))
        r%params=beta
        r%cov_params=invmat*r%scale
        r%bse=sqrt(max(0.0_dp,[(r%cov_params(j,j),j=1,k)]))
        r%fittedvalues=muvec
        r%linear_predictor=eta
        r%resid_response=residual
        if (r%converged) then
            r%status=0
            r%message='OK'
        else
            r%status=2
            r%message='PIRLS iteration limit reached without convergence'
        end if
    end function glm_gam_fit

    function gam_predict(self,smoother,x_new,exog,offset,ierr) result(pred)
        !! Response-scale prediction from a fitted GAM at new spline covariates.
        class(gam_results), intent(in) :: self             !! Fitted GAM result
        type(gam_bspline_smoother), intent(in) :: smoother  !! The training smoother
        real(dp), intent(in) :: x_new(:,:)                 !! Smooth covariates (n_new,nterms)
        real(dp), intent(in), optional :: exog(:,:)        !! Linear predictors (n_new,nlinear)
        real(dp), intent(in), optional :: offset(:)        !! Link-scale offsets for new observations
        integer, intent(out), optional :: ierr             !! 0 if prediction is valid
        real(dp), allocatable :: pred(:), bx(:,:), eta(:)
        integer :: n,code,i
        n=size(x_new,1)
        allocate(pred(n))
        pred=ieee_value(0.0_dp,ieee_quiet_nan)
        code=1
        if (self%status/=0 .or. .not.allocated(self%params)) goto 900
        if (size(self%params)/=self%nlinear+smoother%nbasis) goto 900
        bx=smoother%transform(x_new,code)
        if (code/=0) goto 900
        if (self%nlinear>0) then
            if (.not.present(exog)) then
                code=4
                goto 900
            end if
            if (size(exog,1)/=n .or. size(exog,2)/=self%nlinear) then
                code=4
                goto 900
            end if
            if (.not.all(ieee_is_finite(exog))) then
                code=4
                goto 900
            end if
        end if
        allocate(eta(n))
        eta=matmul(bx,self%params(self%nlinear+1:))
        if (self%nlinear>0) eta=eta+matmul(exog,self%params(1:self%nlinear))
        if (present(offset)) then
            if (size(offset)/=n) then
                code=5
                goto 900
            end if
            if (.not.all(ieee_is_finite(offset))) then
                code=5
                goto 900
            end if
            eta=eta+offset
        end if
        select case(self%family)
        case('gaussian')
            pred=eta
        case('binomial')
            do i=1,n
                pred(i)=inv_logit(eta(i))
            end do
        case('poisson')
            pred=exp(max(-30.0_dp,min(30.0_dp,eta)))
        end select
        code=0
900     if (present(ierr)) ierr=code
    end function gam_predict

    subroutine bspline_eval(knots,degree,x,vals,d2vals)
        !! Cox-de Boor recursion with analytic derivatives, including repeated knots.
        real(dp), intent(in) :: knots(:)     !! Nondecreasing knots with end multiplicity degree+1
        integer, intent(in) :: degree       !! Polynomial degree
        real(dp), intent(in) :: x           !! Evaluation location within knot range
        real(dp), intent(out) :: vals(:)    !! All full basis values, length len(knots)-degree-1
        real(dp), intent(out) :: d2vals(:)  !! Second derivatives of full basis values
        real(dp) :: a(size(knots)),da(size(knots)),dda(size(knots)), &
            b(size(knots)),db(size(knots)),ddb(size(knots)),u,v,c1,c2,xx,pick_x
        integer :: i,p,k,nb
        k=size(knots)
        nb=k-degree-1
        xx=x
        ! Like FITPACK splev, extrapolate from the first/last interior
        ! polynomial piece outside [t(degree+1),t(n-degree)]. This matters
        ! for the extended knots of statsmodels equal-spaced splines.
        pick_x=max(knots(degree+1),min(knots(k-degree),x))
        if (pick_x>=knots(k-degree)) pick_x=nearest(knots(k-degree),-1.0_dp)
        a=0.0_dp
        da=0.0_dp
        dda=0.0_dp
        do i=1,k-1
            if (knots(i)<=pick_x .and. pick_x<knots(i+1)) a(i)=1.0_dp
        end do
        do p=1,degree
            b=0.0_dp
            db=0.0_dp
            ddb=0.0_dp
            do i=1,k-p-1
                u=knots(i+p)-knots(i)
                v=knots(i+p+1)-knots(i+1)
                c1=0.0_dp
                c2=0.0_dp
                if (u>0.0_dp) then
                    b(i)=b(i)+(xx-knots(i))*a(i)/u
                    c1=real(p,dp)/u
                end if
                if (v>0.0_dp) then
                    b(i)=b(i)+(knots(i+p+1)-xx)*a(i+1)/v
                    c2=real(p,dp)/v
                end if
                db(i)=c1*a(i)-c2*a(i+1)
                ddb(i)=c1*da(i)-c2*da(i+1)
            end do
            a=b
            da=db
            dda=ddb
        end do
        vals=a(1:nb)
        d2vals=dda(1:nb)
    end subroutine bspline_eval

    subroutine bspline_penalty(knots, degree, include_intercept, pen)
        !! Exact integrated second-derivative product for piecewise cubics,
        !! using composite Simpson integration (also accurate for degree 2).
        real(dp), intent(in) :: knots(:)       !! Repeated knot vector
        integer, intent(in) :: degree         !! Spline degree
        logical, intent(in) :: include_intercept !! Whether to retain the first basis column
        real(dp), intent(out) :: pen(:,:)      !! Integrated B_i'' B_j'' block
        real(dp) :: x0,x1,h,xi,w
        real(dp) :: basis(size(knots)-degree-1),der2(size(knots)-degree-1)
        real(dp) :: selected(size(pen,1))
        integer :: i,j,k,lo,n
        n=size(knots)
        lo=merge(1,2,include_intercept)
        pen=0.0_dp
        do i=1,n-1
            x0=knots(i)
            x1=knots(i+1)
            if (x1<=x0) cycle
            h=(x1-x0)/4.0_dp
            do k=0,4
                xi=x0+real(k,dp)*h
                if (k==0 .or. k==4) then
                    w=1.0_dp
                else if (mod(k,2)==0) then
                    w=2.0_dp
                else
                    w=4.0_dp
                end if
                ! Match statsmodels Simpson quadrature, including right-hand
                ! derivatives at internal knots for quadratic splines.
                call bspline_eval(knots,degree,xi,basis,der2)
                selected=der2(lo:)
                do j=1,size(pen,1)
                    pen(:,j)=pen(:,j)+(h/3.0_dp)*w*selected*selected(j)
                end do
            end do
        end do
    end subroutine bspline_penalty

    subroutine gram_and_rhs(x,w,y,gram,rhs)
        !! Weighted cross products for normal equations.
        real(dp), intent(in) :: x(:,:)     !! Design matrix (n,k)
        real(dp), intent(in) :: w(:)       !! Positive weights (n)
        real(dp), intent(in) :: y(:)       !! Working response (n)
        real(dp), intent(out) :: gram(:,:) !! Weighted Gram matrix (k,k)
        real(dp), intent(out) :: rhs(:)    !! X' W y (k)
        integer :: i,j,k
        k=size(x,2)
        gram=0.0_dp
        rhs=0.0_dp
        do j=1,k
            rhs(j)=dot_product(x(:,j),w*y)
            do i=1,j
                gram(i,j)=dot_product(x(:,i)*w,x(:,j))
                gram(j,i)=gram(i,j)
            end do
        end do
    end subroutine gram_and_rhs

    subroutine cholesky_factor(a,l,ok)
        !! Lower-triangular factor of SPD matrix, with explicit singularity detection.
        real(dp), intent(in) :: a(:,:)   !! Symmetric positive-definite matrix
        real(dp), intent(out) :: l(:,:)  !! Lower Cholesky factor
        logical, intent(out) :: ok       !! False if rank deficient
        integer :: i,j,n
        real(dp) :: v,diagscale
        n=size(a,1)
        l=0.0_dp
        ok=.false.
        diagscale=max(1.0_dp,maxval(abs([(a(i,i),i=1,n)])))
        do i=1,n
            do j=1,i
                v=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i==j) then
                    if (v<1.0e-14_dp*diagscale .or. .not.ieee_is_finite(v)) return
                    l(i,j)=sqrt(v)
                else
                    l(i,j)=v/l(j,j)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky_factor

    subroutine cholesky_solve(l,b,x)
        !! Solve (L L') x = b using two triangular substitutions.
        real(dp), intent(in) :: l(:,:)  !! Lower Cholesky factor (k,k)
        real(dp), intent(in) :: b(:)    !! RHS vector (k)
        real(dp), intent(out) :: x(:)   !! Solution (k)
        real(dp) :: z(size(b))
        integer :: n,i
        n=size(b)
        do i=1,n
            z(i)=(b(i)-dot_product(l(i,1:i-1),z(1:i-1)))/l(i,i)
        end do
        do i=n,1,-1
            x(i)=(z(i)-dot_product(l(i+1:n,i),x(i+1:n)))/l(i,i)
        end do
    end subroutine cholesky_solve

    pure real(dp) function inv_logit(x) result(mu)
        !! Numerically safe logistic inverse link.
        real(dp), intent(in) :: x !! Link-scale value
        if (x>=0.0_dp) then
            mu=1.0_dp/(1.0_dp+exp(-min(700.0_dp,x)))
        else
            mu=exp(max(-700.0_dp,x))/(1.0_dp+exp(max(-700.0_dp,x)))
        end if
        mu=max(1.0e-15_dp,min(1.0_dp-1.0e-15_dp,mu))
    end function inv_logit

    recursive subroutine sort_ascending(a,lo,hi)
        !! In-place quicksort for quantile calculation.
        real(dp), intent(inout) :: a(:) !! Values to sort
        integer, intent(in) :: lo,hi     !! Inclusive partition bounds
        integer :: i,j
        real(dp) :: pivot,t
        if (hi<=lo) return
        i=lo
        j=hi
        pivot=a((lo+hi)/2)
        do
            do while(a(i)<pivot)
                i=i+1
            end do
            do while(a(j)>pivot)
                j=j-1
            end do
            if (i>j) exit
            t=a(i)
            a(i)=a(j)
            a(j)=t
            i=i+1
            j=j-1
            if (i>j) exit
        end do
        if (lo<j) call sort_ascending(a,lo,j)
        if (i<hi) call sort_ascending(a,i,hi)
    end subroutine sort_ascending
end module statsmodels_gam
