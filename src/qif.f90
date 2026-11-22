! SPDX-License-Identifier: MIT
! Quadratic inference function regression (Qu, Lindsay and Li, 2000).
! Numerical conventions follow statsmodels.genmod.qif, version 0.14.6.
module statsmodels_qif
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : ols, regression_results
    use statsmodels_glm, only : glm_binomial, glm_poisson, glm_results
    implicit none
    private
    integer, parameter :: dp = real64
    public :: qif_fit, qif_objective, qif_results, qif_objective_results

    type :: qif_objective_results
        real(dp) :: qif = 0.0_dp                        !! Quadratic inference function value
        real(dp), allocatable :: gradient(:)            !! Objective gradient (p)
        real(dp), allocatable :: cmat(:,:)               !! Covariance of average moments (mp,mp)
        real(dp), allocatable :: mean_score(:)           !! Average augmented estimating equations (mp)
        real(dp), allocatable :: score_deriv(:,:)        !! Derivatives of average moments (mp,p)
        integer :: status = 1                           !! 0 success, 1 invalid, 2 singular
        character(len=160) :: message = 'Not evaluated'  !! Diagnostic
    end type qif_objective_results

    type :: qif_results
        real(dp), allocatable :: params(:)               !! Estimated coefficients (p)
        real(dp), allocatable :: cov_params(:,:)          !! QIF sandwich covariance (p,p)
        real(dp), allocatable :: bse(:)                  !! Coefficient standard errors (p)
        real(dp), allocatable :: zvalues(:)              !! Wald z statistics (p)
        real(dp), allocatable :: pvalues(:)              !! Two-sided normal p-values (p)
        real(dp), allocatable :: fittedvalues(:)         !! Marginal fitted means (n)
        real(dp), allocatable :: gradient(:)             !! Final QIF gradient (p)
        real(dp), allocatable :: qif_history(:)          !! Objective values at all evaluated iterations
        real(dp), allocatable :: gradnorm_history(:)     !! Gradient Euclidean norms
        real(dp) :: qif = 0.0_dp                         !! Final QIF statistic
        real(dp) :: aic = 0.0_dp                         !! QIF information criterion; NaN for independence
        real(dp) :: bic = 0.0_dp                         !! QIF information criterion; NaN for independence
        real(dp) :: scale = 1.0_dp                       !! Estimated Gaussian dispersion; otherwise 1
        integer :: nobs = 0                             !! Number of observations
        integer :: n_groups = 0                         !! Number of independent clusters
        integer :: iterations = 0                       !! Number of evaluated optimization iterations
        integer :: status = 1                           !! 0 fitted, 1 invalid, 2 singular/numerical
        logical :: converged = .false.                  !! Meets gradient or step tolerance
        character(len=16) :: family = 'gaussian'         !! gaussian, poisson, binomial
        character(len=16) :: cov_struct = 'independence' !! independence, exchangeable, autoregressive
        character(len=160) :: message = 'Not fitted'     !! Diagnostic
    contains
        procedure :: predict => qif_predict
    end type qif_results

contains

    function qif_fit(y, x, groups, family, cov_struct, start_params, maxiter, tol, gtol, ddof_scale) result(res)
        !! Minimize the QIF using a Gauss-Newton step and safeguarded backtracking.
        real(dp), intent(in) :: y(:)                    !! Responses, length n
        real(dp), intent(in) :: x(:,:)                  !! Exogenous design matrix (n,p); no implicit intercept
        integer, intent(in) :: groups(:)                !! Integer cluster IDs (n), any ordering
        character(len=*), intent(in), optional :: family !! gaussian/poisson/binomial
        character(len=*), intent(in), optional :: cov_struct !! independence/exchangeable/autoregressive
        real(dp), intent(in), optional :: start_params(:) !! Optional starting coefficients (p)
        integer, intent(in), optional :: maxiter         !! Maximum iterations; default 100
        real(dp), intent(in), optional :: tol            !! Parameter-step tolerance, default 1e-6
        real(dp), intent(in), optional :: gtol           !! Gradient norm tolerance, default 1e-4
        integer, intent(in), optional :: ddof_scale      !! Gaussian scale parameter denominator n-ddof
        type(qif_results) :: res
        type(qif_objective_results) :: obj, trial
        type(regression_results) :: ols_result
        type(glm_results) :: glm_result
        real(dp), allocatable :: beta(:), beta_trial(:), cgi(:,:), information(:,:), step(:)
        real(dp), allocatable :: hist(:), grad_hist(:), fitted(:)
        real(dp) :: alph, lastq, gradient_norm, step_norm, tolerance, gradient_tolerance
        integer :: n, p, m, max_it, it, ng, dof, j, trial_number
        logical :: ok, accepted
        character(len=16) :: fam, cov

        n=size(y)
        p=size(x,2)
        res%nobs=n
        fam='gaussian'
        cov='independence'
        if (present(family)) fam=trim(family)
        if (present(cov_struct)) cov=trim(cov_struct)
        res%family=fam
        res%cov_struct=cov
        call qif_check_inputs(y,x,groups,fam,cov,ng,m,ok,res%message)
        if (.not.ok) return
        res%n_groups=ng
        max_it=100
        if (present(maxiter)) max_it=maxiter
        tolerance=1.0e-6_dp
        if (present(tol)) tolerance=tol
        gradient_tolerance=1.0e-4_dp
        if (present(gtol)) gradient_tolerance=gtol
        dof=p
        if (present(ddof_scale)) dof=ddof_scale
        if (max_it<1 .or. tolerance<=0.0_dp .or. gradient_tolerance<=0.0_dp .or. &
            .not.ieee_is_finite(tolerance) .or. .not.ieee_is_finite(gradient_tolerance) .or. &
            dof<0 .or. dof>=n) then
            res%message='Invalid maxiter, tolerance, or Gaussian scale degrees of freedom'
            return
        end if
        allocate(beta(p),beta_trial(p),step(p),hist(max_it),grad_hist(max_it),information(p,p))
        if (present(start_params)) then
            if (size(start_params)/=p) then
                res%message='Starting coefficient vector has wrong size'
                return
            end if
            if (.not.all(ieee_is_finite(start_params))) then
                res%message='Starting coefficients are not finite'
                return
            end if
            beta=start_params
        else
            select case (trim(fam))
            case ('gaussian')
                ols_result=ols(y,x)
                if (ols_result%status/=0) then
                    res%message='Unable to obtain initial Gaussian least squares estimate'
                    return
                end if
                beta=ols_result%params
            case ('binomial')
                glm_result=glm_binomial(y,x)
                if (glm_result%status/=0) then
                    res%message='Unable to obtain initial binomial GLM estimate'
                    return
                end if
                beta=glm_result%params
            case ('poisson')
                glm_result=glm_poisson(y,x)
                if (glm_result%status/=0) then
                    res%message='Unable to obtain initial Poisson GLM estimate'
                    return
                end if
                beta=glm_result%params
            end select
        end if
        res%converged=.false.
        do it=1,max_it
            obj=qif_objective(y,x,groups,beta,fam,cov)
            if (obj%status/=0) then
                res%status=2
                res%message='QIF objective invalid or singular at current coefficients'
                return
            end if
            res%iterations=it
            gradient_norm=sqrt(sum(obj%gradient*obj%gradient))
            hist(it)=obj%qif
            grad_hist(it)=gradient_norm
            if (gradient_norm<gradient_tolerance) then
                res%converged=.true.
                exit
            end if
            allocate(cgi(size(obj%score_deriv,1),p))
            do j=1,p
                call qif_solve(obj%cmat,obj%score_deriv(:,j),cgi(:,j),ok)
                if (.not.ok) exit
            end do
            if (.not.ok) then
                res%status=2
                res%message='Singular moment covariance when constructing QIF Hessian'
                return
            end if
            information=matmul(transpose(obj%score_deriv),cgi)
            deallocate(cgi)
            call qif_solve(2.0_dp*information,obj%gradient,step,ok)
            if (.not.ok) then
                res%status=2
                res%message='Singular QIF local information matrix'
                return
            end if
            step_norm=sqrt(sum(step*step))
            if (step_norm<tolerance) then
                res%converged=.true.
                exit
            end if
            lastq=obj%qif
            alph=1.0_dp
            accepted=.false.
            do trial_number=1,24
                beta_trial=beta-alph*step
                trial=qif_objective(y,x,groups,beta_trial,fam,cov)
                if (trial%status==0) then
                    if (trial%qif<=lastq+1.0e-11_dp*max(1.0_dp,abs(lastq))) then
                        accepted=.true.
                        exit
                    end if
                end if
                alph=0.5_dp*alph
            end do
            if (.not.accepted) then
                ! Preserve the last valid iterate and make the optimizer limitation explicit.
                exit
            end if
            beta=beta_trial
            if (alph*step_norm<tolerance) then
                res%converged=.true.
                exit
            end if
        end do
        ! Unlike statsmodels, always recompute moments at the returned coefficients.
        obj=qif_objective(y,x,groups,beta,fam,cov)
        if (obj%status/=0) then
            res%status=2
            res%message='Final QIF objective invalid or singular'
            return
        end if
        allocate(cgi(size(obj%score_deriv,1),p))
        do j=1,p
            call qif_solve(obj%cmat,obj%score_deriv(:,j),cgi(:,j),ok)
            if (.not.ok) exit
        end do
        if (.not.ok) then
            res%status=2
            res%message='Final moment covariance is singular'
            return
        end if
        information=matmul(transpose(obj%score_deriv),cgi)
        call qif_inverse(information,res%cov_params,ok)
        if (.not.ok) then
            res%status=2
            res%message='QIF parameter information matrix is singular'
            return
        end if
        res%params=beta
        res%gradient=obj%gradient
        res%qif=obj%qif
        res%qif_history=hist(:res%iterations)
        res%gradnorm_history=grad_hist(:res%iterations)
        fitted=qif_mean(matmul(x,beta),fam)
        res%fittedvalues=fitted
        if (fam=='gaussian') then
            res%scale=sum((y-fitted)**2)/real(n-dof,dp)
        else
            res%scale=1.0_dp
        end if
        allocate(res%bse(p),res%zvalues(p),res%pvalues(p))
        do j=1,p
            res%bse(j)=sqrt(max(0.0_dp,res%cov_params(j,j)))
            if (res%bse(j)>tiny(1.0_dp)) then
                res%zvalues(j)=beta(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            else
                res%zvalues(j)=0.0_dp
                res%pvalues(j)=1.0_dp
            end if
        end do
        if (m==1) then
            res%aic=ieee_value(0.0_dp,ieee_quiet_nan)
            res%bic=ieee_value(0.0_dp,ieee_quiet_nan)
        else
            res%aic=res%qif+2.0_dp*real(p,dp)
            res%bic=res%qif+log(real(n,dp))*real(p,dp)
        end if
        res%status=0
        if (res%converged) then
            res%message='Converged'
        else
            res%message='Optimization stopped without meeting convergence tolerances'
        end if
    end function qif_fit

    function qif_objective(y, x, groups, params, family, cov_struct) result(out)
        !! Full QIF, exact first derivatives, and augmented moment matrices.
        !! Cluster moments and covariance are normalized exactly as in statsmodels 0.14.6.
        real(dp), intent(in) :: y(:)                   !! Responses (n)
        real(dp), intent(in) :: x(:,:)                 !! Exogenous matrix (n,p)
        integer, intent(in) :: groups(:)               !! Cluster identifiers (n)
        real(dp), intent(in) :: params(:)              !! Candidate coefficients (p)
        character(len=*), intent(in), optional :: family !! gaussian/poisson/binomial
        character(len=*), intent(in), optional :: cov_struct !! independence/exchangeable/autoregressive
        type(qif_objective_results) :: out
        character(len=16) :: fam, cov
        real(dp), allocatable :: mu(:),v(:),dmu(:),d2mu(:),vd(:),eta(:),sdev(:)
        real(dp), allocatable :: cderiv(:,:,:),gi(:),gid(:,:), cg(:),gdata(:,:)
        real(dp), allocatable :: xx(:,:),deriv(:,:),resid(:),sres(:), crs1(:), crs2(:), bsres(:), vx(:), term(:)
        real(dp), allocatable :: sol(:)
        integer, allocatable :: indices(:), group_labels(:)
        integer :: n,p,ng,m,d,g,i,idx,ni,j,k,l,base
        logical :: ok
        fam='gaussian'
        cov='independence'
        if (present(family)) fam=trim(family)
        if (present(cov_struct)) cov=trim(cov_struct)
        call qif_check_inputs(y,x,groups,fam,cov,ng,m,ok,out%message)
        if (.not.ok) return
        n=size(y)
        p=size(x,2)
        if (size(params)/=p) then
            out%message='Coefficient vector size differs from exogenous columns'
            return
        end if
        if (.not.all(ieee_is_finite(params))) then
            out%message='Nonfinite candidate coefficients'
            return
        end if
        d=m*p
        allocate(eta(n),mu(n),v(n),dmu(n),d2mu(n),vd(n),sdev(n))
        eta=matmul(x,params)
        call qif_family_values(eta,fam,mu,v,dmu,d2mu,vd,ok)
        if (.not.ok) then
            out%message='QIF mean or variance overflows or is undefined'
            return
        end if
        sdev=sqrt(v)
        allocate(out%gradient(p),out%cmat(d,d),out%mean_score(d), &
                 out%score_deriv(d,p),cderiv(d,d,p),gi(d),gid(d,p),sol(d),indices(n),group_labels(ng))
        out%cmat=0.0_dp
        out%mean_score=0.0_dp
        out%score_deriv=0.0_dp
        cderiv=0.0_dp
        j=0
        do i=1,n
            if (any(group_labels(:j)==groups(i))) cycle
            j=j+1
            group_labels(j)=groups(i)
        end do
        do g=1,ng
            ni=0
            do i=1,n
                if (groups(i)/=group_labels(g)) cycle
                ni=ni+1
                indices(ni)=i
            end do
            allocate(xx(ni,p),deriv(ni,p),resid(ni),sres(ni),crs1(ni),crs2(ni), &
                     bsres(ni),vx(ni),term(ni))
            xx=x(indices(:ni),:)
            deriv=xx*spread(dmu(indices(:ni)),dim=2,ncopies=p)
            resid=y(indices(:ni))-mu(indices(:ni))
            sres=resid/sdev(indices(:ni))
            gi=0.0_dp
            gid=0.0_dp
            do j=1,m
                base=(j-1)*p
                call qif_basis_apply(cov,j,sres,bsres)
                crs1=bsres/sdev(indices(:ni))
                gi(base+1:base+p)=matmul(transpose(deriv),crs1)
                do k=1,p
                    call qif_basis_apply(cov,j,-deriv(:,k)/sdev(indices(:ni)),crs2)
                    crs2=crs2/sdev(indices(:ni))
                    gid(base+1:base+p,k)=matmul(transpose(deriv),crs2)
                    if (fam/='gaussian') then
                        vx=-0.5_dp*vd(indices(:ni))*deriv(:,k) / &
                            (v(indices(:ni))*sdev(indices(:ni)))
                        call qif_basis_apply(cov,j,vx*resid,term)
                        do l=1,p
                            gid(base+l,k)=gid(base+l,k) + &
                                sum(xx(:,l)*d2mu(indices(:ni))*xx(:,k)*crs1) + &
                                sum(deriv(:,l)*vx*bsres) + &
                                sum(deriv(:,l)*term/sdev(indices(:ni)))
                        end do
                    end if
                end do
            end do
            do k=1,p
                do l=1,d
                    cderiv(l,:,k)=cderiv(l,:,k) + gi(l)*gid(:,k)+gid(l,k)*gi(:)
                end do
            end do
            out%mean_score=out%mean_score+gi
            out%score_deriv=out%score_deriv+gid
            do i=1,d
                out%cmat(i,:)=out%cmat(i,:)+gi(i)*gi(:)
            end do
            deallocate(xx,deriv,resid,sres,crs1,crs2,bsres,vx,term)
        end do
        out%mean_score=out%mean_score/real(ng,dp)
        out%score_deriv=out%score_deriv/real(ng,dp)
        out%cmat=out%cmat/real(ng,dp)**2
        cderiv=cderiv/real(ng,dp)**2
        call qif_solve(out%cmat,out%mean_score,sol,ok)
        if (.not.ok) then
            out%status=2
            out%message='Singular augmented moment covariance (need more independent clusters)'
            return
        end if
        out%qif=dot_product(out%mean_score,sol)
        out%gradient=2.0_dp*matmul(transpose(out%score_deriv),sol)
        do k=1,p
            out%gradient(k)=out%gradient(k)-dot_product(sol,matmul(cderiv(:,:,k),sol))
        end do
        if (.not.ieee_is_finite(out%qif) .or. .not.all(ieee_is_finite(out%gradient))) then
            out%status=2
            out%message='Nonfinite QIF moments or gradient'
            return
        end if
        out%status=0
        out%message='OK'
    end function qif_objective

    subroutine qif_basis_apply(cov,term,vec,out)
        !! Apply one inverse working-covariance basis to a group vector.
        character(len=*), intent(in) :: cov         !! covariance structure name
        integer, intent(in) :: term                !! 1-based moment-basis term
        real(dp), intent(in) :: vec(:)              !! group vector (s)
        real(dp), intent(out) :: out(:)              !! B_term * vec (s)
        integer :: s
        s=size(vec)
        out=0.0_dp
        select case (trim(cov))
        case ('independence')
            out=vec
        case ('exchangeable')
            select case(term)
            case (1)
                out=vec
            case (2)
                out=sum(vec)
            end select
        case ('autoregressive')
            select case(term)
            case (1)
                out=vec
            case (2)
                out(1:s-1)=vec(2:s)
                out(2:s)=out(2:s)+vec(1:s-1)
            case (3)
                out(1)=vec(1)
                out(s)=vec(s)
            end select
        end select
    end subroutine qif_basis_apply

    subroutine qif_check_inputs(y,x,groups,fam,cov,ng,m,ok,msg)
        real(dp), intent(in) :: y(:)                     !! responses (n)
        real(dp), intent(in) :: x(:,:)                   !! design (n,p)
        integer, intent(in) :: groups(:)                 !! cluster labels (n)
        character(len=*), intent(in) :: fam              !! response family
        character(len=*), intent(in) :: cov              !! covariance-basis family
        integer, intent(out) :: ng                       !! unique group count
        integer, intent(out) :: m                        !! number of basis matrices
        logical, intent(out) :: ok                       !! true when valid
        character(len=*), intent(out) :: msg             !! failure diagnostic
        integer :: n,p,i,j,s
        n=size(y)
        p=size(x,2)
        ng=0
        m=0
        ok=.false.
        msg='Invalid response, design, or group dimensions'
        if (n<=p .or. p<1 .or. size(x,1)/=n .or. size(groups)/=n) return
        msg='Nonfinite response or predictors'
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        msg='Unsupported QIF family'
        select case(trim(fam))
        case('gaussian')
        case('binomial')
            msg='Binomial QIF requires Bernoulli outcomes 0 or 1'
            if (any(y/=0.0_dp .and. y/=1.0_dp)) return
        case('poisson')
            msg='Poisson QIF requires nonnegative integral outcomes'
            if (any(y<0.0_dp) .or. any(y/=anint(y))) return
        case default
            return
        end select
        msg='Unsupported QIF covariance basis'
        select case(trim(cov))
        case('independence')
            m=1
        case('exchangeable')
            m=2
        case('autoregressive')
            m=3
        case default
            return
        end select
        ng=0
        do i=1,n
            if (any(groups(:i-1)==groups(i))) cycle
            ng=ng+1
            if (trim(cov)=='autoregressive') then
                s=count(groups==groups(i))
                if (s<3) then
                    msg='Autoregressive QIF requires every group to contain at least 3 observations'
                    return
                end if
            end if
        end do
        msg='Too few independent clusters to identify QIF moment covariance'
        if (ng<=p*m) return
        ok=.true.
        msg='OK'
    end subroutine qif_check_inputs

    subroutine qif_family_values(eta,fam,mu,v,dmu,d2mu,vd,ok)
        !! Canonical link and variance derivatives used by QIF objective.
        real(dp), intent(in) :: eta(:)             !! linear predictors (n)
        character(len=*), intent(in) :: fam       !! gaussian, binomial, poisson
        real(dp), intent(out) :: mu(:)             !! fitted mean (n)
        real(dp), intent(out) :: v(:)              !! variance function (n)
        real(dp), intent(out) :: dmu(:)            !! first link-inverse derivative (n)
        real(dp), intent(out) :: d2mu(:)           !! second link-inverse derivative (n)
        real(dp), intent(out) :: vd(:)             !! variance derivative wrt mean (n)
        logical, intent(out) :: ok                 !! finite positive variances
        ok=.false.
        if (.not.all(ieee_is_finite(eta))) return
        select case(trim(fam))
        case('gaussian')
            mu=eta
            v=1.0_dp
            dmu=1.0_dp
            d2mu=0.0_dp
            vd=0.0_dp
        case('poisson')
            if (any(abs(eta)>36.0_dp)) return
            mu=exp(eta)
            v=mu
            dmu=mu
            d2mu=mu
            vd=1.0_dp
        case('binomial')
            if (any(abs(eta)>36.0_dp)) return
            mu=1.0_dp/(1.0_dp+exp(-eta))
            v=mu*(1.0_dp-mu)
            dmu=v
            d2mu=v*(1.0_dp-2.0_dp*mu)
            vd=1.0_dp-2.0_dp*mu
        end select
        if (any(v<=tiny(1.0_dp))) return
        ok=all(ieee_is_finite(mu)) .and. all(ieee_is_finite(v))
    end subroutine qif_family_values

    function qif_mean(eta,fam) result(mean)
        real(dp), intent(in) :: eta(:)                !! linear predictors (n)
        character(len=*), intent(in) :: fam          !! response family
        real(dp) :: mean(size(eta))                  !! inverse-linked means (n)
        select case (trim(fam))
        case('gaussian')
            mean=eta
        case('poisson')
            mean=exp(eta)
        case('binomial')
            mean=1.0_dp/(1.0_dp+exp(-eta))
        end select
    end function qif_mean

    function qif_predict(self,xnew) result(mean)
        class(qif_results), intent(in) :: self     !! fitted QIF result
        real(dp), intent(in) :: xnew(:,:)           !! new regressors (nnew,p)
        real(dp), allocatable :: mean(:)            !! expected outcomes (nnew)
        if (.not.allocated(self%params)) then
            allocate(mean(0))
            return
        end if
        if (size(xnew,2)/=size(self%params)) then
            allocate(mean(0))
            return
        end if
        mean=qif_mean(matmul(xnew,self%params),self%family)
    end function qif_predict

    subroutine qif_solve(a,b,x,ok)
        !! Partial-pivot Gaussian elimination with explicit finite/rank checks.
        real(dp), intent(in) :: a(:,:)             !! square system matrix (p,p)
        real(dp), intent(in) :: b(:)               !! right-hand-side vector (p)
        real(dp), intent(out) :: x(:)              !! solution (p)
        logical, intent(out) :: ok                 !! nonsingular finite solution
        real(dp) :: aa(size(b),size(b)),rhs(size(b)),scale,upper(size(b)),tmp,piv
        integer :: n,k,i,j,imax
        n=size(b)
        ok=.false.
        x=0.0_dp
        if (size(a,1)/=n .or. size(a,2)/=n) return
        if (.not.all(ieee_is_finite(a)) .or. .not.all(ieee_is_finite(b))) return
        aa=a
        rhs=b
        scale=maxval(abs(a))
        if (scale<=tiny(1.0_dp)) return
        do k=1,n
            imax=k-1+maxloc(abs(aa(k:n,k)),dim=1)
            piv=aa(imax,k)
            if (abs(piv)<=1.0e-13_dp*scale) return
            if (imax/=k) then
                upper=aa(k,:)
                aa(k,:)=aa(imax,:)
                aa(imax,:)=upper
                tmp=rhs(k)
                rhs(k)=rhs(imax)
                rhs(imax)=tmp
            end if
            do i=k+1,n
                piv=aa(i,k)/aa(k,k)
                aa(i,k)=0.0_dp
                aa(i,k+1:n)=aa(i,k+1:n)-piv*aa(k,k+1:n)
                rhs(i)=rhs(i)-piv*rhs(k)
            end do
        end do
        do i=n,1,-1
            x(i)=(rhs(i)-sum(aa(i,i+1:n)*x(i+1:n)))/aa(i,i)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine qif_solve

    subroutine qif_inverse(a,ainv,ok)
        !! Inverse using the checked system solver; arrays allocated on return.
        real(dp), intent(in) :: a(:,:)              !! square nonsingular matrix
        real(dp), allocatable, intent(out) :: ainv(:,:) !! inverse matrix
        logical, intent(out) :: ok                  !! computed without singularity
        real(dp) :: identity(size(a,1)),column(size(a,1))
        integer :: p,j
        p=size(a,1)
        allocate(ainv(p,p))
        do j=1,p
            identity=0.0_dp
            identity(j)=1.0_dp
            call qif_solve(a,identity,column,ok)
            if (.not.ok) then
                ainv=0.0_dp
                return
            end if
            ainv(:,j)=column
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
    end subroutine qif_inverse

end module statsmodels_qif
