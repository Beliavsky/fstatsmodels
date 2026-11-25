! SPDX-License-Identifier: MIT
! Seemingly unrelated regression (SUR): independent Fortran implementation.
! Based on the statistical model of statsmodels.sandbox.sysreg.SUR and
! Zellner's multivariate generalized least squares.  No Python code copied.
!
! Each equation e has y(:,e) and X(:,1:nreg(e),e).  This layout permits
! a different number of regressors in each equation.  All equations share
! the same observation times; their errors may be contemporaneously
! correlated but are uncorrelated across observation times.
module statsmodels_sur
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : ols, regression_results
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    public :: sur_fit, seemingly_unrelated_fit, sur_results

    type :: sur_results
        !! Coefficients are equation-major: params(offsets(e):offsets(e+1)-1).
        real(dp), allocatable :: params(:)             !! Concatenated coefficients, sum(nreg)
        real(dp), allocatable :: bse(:)                !! sqrt(diag(cov_params))
        real(dp), allocatable :: tvalues(:)            !! Asymptotic normal z-statistics
        real(dp), allocatable :: pvalues(:)            !! Two-sided normal p-values
        real(dp), allocatable :: cov_params(:,:)       !! GLS covariance, (sum(nreg),sum(nreg))
        real(dp), allocatable :: sigma(:,:)            !! Cross-equation covariance, (m,m)
        real(dp), allocatable :: fittedvalues(:,:)     !! Fitted means, (n,m)
        real(dp), allocatable :: resid(:,:)            !! Raw equation residuals, (n,m)
        integer, allocatable :: nreg(:)                !! Regressors in each equation
        integer, allocatable :: offsets(:)             !! One-based coefficient slices, (m+1)
        real(dp) :: llf=0.0_dp                        !! Joint Gaussian log likelihood
        real(dp) :: aic=0.0_dp                        !! -2*llf+2*sum(nreg), conditional on sigma
        real(dp) :: bic=0.0_dp                        !! -2*llf+log(n)*sum(nreg), conditional
        real(dp) :: logdet_sigma=0.0_dp               !! log(det(sigma))
        real(dp) :: gradient_inf_norm=0.0_dp          !! Maximum absolute normal-equation score
        integer :: nobs=0                            !! Common observation count
        integer :: nequations=0                      !! Number of response equations
        integer :: iterations=0                      !! SUR GLS solves including first
        integer :: status=1                          !! 0 OK, 1 invalid, 2 sigma not SPD, 3 design singular, 4 not converged
        logical :: estimated_sigma=.false.           !! Sigma estimated from equation residuals
        logical :: converged=.false.                 !! Iterative FGLS convergence or one-step
        character(len=160) :: message='Not fitted'    !! Diagnostic
    contains
        procedure :: predict => sur_predict
    end type sur_results

    interface seemingly_unrelated_fit
        module procedure sur_fit
    end interface

contains

    function sur_fit(y,x,nreg,sigma,iterative,max_iter,tol) result(fit)
        !! Multivariate GLS for the system y_e = X_e beta_e + error_e.
        !! With unknown sigma, initialize from separate OLS residuals, then
        !! use one FGLS step or iterate until the coefficients converge.
        real(dp), intent(in) :: y(:,:)                 !! Responses (n,m), one column per equation
        real(dp), intent(in) :: x(:,:,:)               !! Padded designs (n,kmax,m), active columns 1:nreg(e)
        integer, intent(in) :: nreg(:)                 !! Positive active column counts (m)
        real(dp), intent(in), optional :: sigma(:,:)   !! Known SPD cross-equation covariance (m,m)
        logical, intent(in), optional :: iterative     !! Repeat FGLS updates if estimated sigma (default false)
        integer, intent(in), optional :: max_iter      !! Max GLS solves when iterative (default 100)
        real(dp), intent(in), optional :: tol          !! Relative coefficient convergence tol (default 1e-9)
        type(sur_results) :: fit                       !! Coefficient, covariance, and diagnostic results
        type(regression_results) :: initial
        real(dp), allocatable :: cov(:,:), cov_next(:,:), params(:), params_next(:), &
            covariance(:,:), covariance_next(:,:), fitted(:,:), residuals(:,:), &
            design(:,:), score(:), scratch(:,:)
        integer :: n,m,e,k,p,j,ns,limit,it,code
        real(dp) :: tolerance, rel_change, ll, logdet
        logical :: repeat_fit,ok

        n=size(y,1)
        m=size(y,2)
        fit%nobs=n
        fit%nequations=m
        fit%message='Require n>max(nreg), at least two equations, and X(n,kmax,m)'
        if (m<2 .or. n<3 .or. size(nreg)/=m) return
        if (size(x,1)/=n .or. size(x,3)/=m) return
        if (any(nreg<1) .or. any(nreg>size(x,2)) .or. n<=maxval(nreg)) return
        if (.not.all(ieee_is_finite(y))) then
            fit%message='Dependent observations must be finite'
            return
        end if
        do e=1,m
            if (.not.all(ieee_is_finite(x(:,1:nreg(e),e)))) then
                fit%message='Active design columns must be finite'
                return
            end if
        end do
        limit=100
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        fit%message='max_iter and tol must be strictly positive and finite'
        if (limit<1 .or. .not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return
        repeat_fit=.false.
        if (present(iterative)) repeat_fit=iterative
        if (present(sigma) .and. repeat_fit) then
            fit%message='iterative=.true. requires unknown sigma'
            return
        end if
        fit%nreg=nreg
        allocate(fit%offsets(m+1))
        fit%offsets(1)=1
        do e=1,m
            fit%offsets(e+1)=fit%offsets(e)+nreg(e)
        end do
        p=fit%offsets(m+1)-1
        ! Each equation must have full column rank, regardless of covariance.
        allocate(residuals(n,m),fitted(n,m))
        if (present(sigma)) then
            fit%message='Supplied sigma must be finite, symmetric and SPD of shape (m,m)'
            if (size(sigma,1)/=m .or. size(sigma,2)/=m) return
            cov=sigma
            if (.not.all(ieee_is_finite(cov))) return
            fit%estimated_sigma=.false.
        else
            fit%estimated_sigma=.true.
            fit%message='Initial equation OLS was not full rank'
            do e=1,m
                initial=ols(y(:,e),x(:,1:nreg(e),e))
                if (initial%status/=0 .or. initial%rank/=nreg(e)) return
                residuals(:,e)=initial%resid
            end do
            cov=matmul(transpose(residuals),residuals)/real(n,dp)
        end if
        fit%message='Sigma must be symmetric positive definite'
        call sur_gls(y,x,nreg,fit%offsets,cov,params,covariance,logdet,code)
        if (code/=0) then
            fit%status=code
            return
        end if
        fit%iterations=1
        fit%converged=.true.
        if (repeat_fit) then
            fit%converged=.false.
            do it=2,limit
                call system_residuals(y,x,nreg,fit%offsets,params,fitted,residuals)
                cov_next=matmul(transpose(residuals),residuals)/real(n,dp)
                call sur_gls(y,x,nreg,fit%offsets,cov_next,params_next,covariance_next,logdet,code)
                if (code/=0) then
                    fit%message='Estimated Sigma or GLS normal matrix became singular'
                    fit%status=code
                    return
                end if
                rel_change=maxval(abs(params_next-params))/max(1.0_dp,maxval(abs(params)))
                params=params_next
                covariance=covariance_next
                cov=cov_next
                fit%iterations=it
                if (rel_change<=tolerance) then
                    fit%converged=.true.
                    exit
                end if
            end do
            if (.not.fit%converged) then
                fit%message='Iterated feasible SUR did not converge within max_iter'
                fit%status=4
                return
            end if
        end if
        fit%params=params
        fit%cov_params=covariance
        fit%sigma=cov
        fit%logdet_sigma=logdet
        allocate(fit%bse(p),fit%tvalues(p),fit%pvalues(p))
        do k=1,p
            fit%bse(k)=sqrt(max(0.0_dp,covariance(k,k)))
            if (fit%bse(k)<=0.0_dp) then
                fit%status=3
                fit%message='Normal-equation information was singular'
                return
            end if
            fit%tvalues(k)=fit%params(k)/fit%bse(k)
            fit%pvalues(k)=erfc(abs(fit%tvalues(k))/sqrt(2.0_dp))
        end do
        call system_residuals(y,x,nreg,fit%offsets,params,fitted,residuals)
        fit%fittedvalues=fitted
        fit%resid=residuals
        call gaussian_likelihood(residuals,cov,ll,ok)
        if (.not.ok) then
            fit%status=2
            fit%message='Gaussian likelihood could not be evaluated'
            return
        end if
        fit%llf=ll
        fit%aic=-2.0_dp*ll+2.0_dp*real(p,dp)
        fit%bic=-2.0_dp*ll+log(real(n,dp))*real(p,dp)
        score=sur_score(y,x,nreg,fit%offsets,params,cov)
        fit%gradient_inf_norm=maxval(abs(score))
        fit%status=0
        fit%message='OK'
    end function sur_fit

    subroutine sur_gls(y,x,nreg,offsets,sigma,params,cov_params,logdet,status)
        !! Solve normal equations (X' (Sigma^-1 kron I) X) beta = X'(...) y.
        real(dp), intent(in) :: y(:,:)            !! Observations (n,m)
        real(dp), intent(in) :: x(:,:,:)          !! Equation designs (n,kmax,m)
        integer, intent(in) :: nreg(:)            !! Active columns (m)
        integer, intent(in) :: offsets(:)         !! Parameter slice starts (m+1)
        real(dp), intent(in) :: sigma(:,:)        !! Cross-equation covariance (m,m)
        real(dp), allocatable, intent(out) :: params(:)      !! Fitted coefficients (p)
        real(dp), allocatable, intent(out) :: cov_params(:,:) !! Inverse information (p,p)
        real(dp), intent(out) :: logdet           !! log(det(sigma))
        integer, intent(out) :: status           !! 0 OK; 2 sigma invalid; 3 information singular
        real(dp), allocatable :: invsigma(:,:), lhs(:,:), rhs(:), factor(:,:), v(:)
        integer :: m,p,i,j,ki,kj,ii,jj,code
        status=2
        m=size(y,2)
        p=offsets(m+1)-1
        if (.not.symmetric_spd_inverse(sigma,invsigma,logdet)) return
        allocate(lhs(p,p),rhs(p),factor(p,p))
        lhs=0.0_dp
        rhs=0.0_dp
        do i=1,m
            ki=nreg(i)
            ii=offsets(i)
            do j=1,m
                kj=nreg(j)
                jj=offsets(j)
                lhs(ii:ii+ki-1,jj:jj+kj-1)=lhs(ii:ii+ki-1,jj:jj+kj-1) + &
                    invsigma(i,j)*matmul(transpose(x(:,1:ki,i)),x(:,1:kj,j))
                rhs(ii:ii+ki-1)=rhs(ii:ii+ki-1)+ &
                    invsigma(i,j)*matmul(transpose(x(:,1:ki,i)),y(:,j))
            end do
        end do
        lhs=0.5_dp*(lhs+transpose(lhs))
        call cholesky_lower(lhs,factor,code)
        status=3
        if (code/=linalg_status_success) return
        call solve_spd(factor,rhs,v,code)
        if (code/=0) return
        params=v
        allocate(cov_params(p,p))
        do j=1,p
            rhs=0.0_dp
            rhs(j)=1.0_dp
            call solve_spd(factor,rhs,v,code)
            if (code/=0) return
            cov_params(:,j)=v
        end do
        cov_params=0.5_dp*(cov_params+transpose(cov_params))
        status=0
    end subroutine sur_gls

    subroutine solve_spd(lower,b,answer,status)
        !! Forward/back-substitution with SPD Cholesky factor, no explicit inverse.
        real(dp), intent(in) :: lower(:,:)           !! Lower Cholesky factor (n,n)
        real(dp), intent(in) :: b(:)                 !! RHS length n
        real(dp), allocatable, intent(out) :: answer(:) !! Solution length n
        integer, intent(out) :: status              !! 0 success
        real(dp), allocatable :: forward(:)
        integer :: i,n
        n=size(b)
        allocate(answer(n),forward(n))
        call solve_lower(lower,b,forward,status)
        if (status/=0) return
        do i=n,1,-1
            answer(i)=(forward(i)-dot_product(lower(i+1:n,i),answer(i+1:n)))/lower(i,i)
        end do
    end subroutine solve_spd

    logical function symmetric_spd_inverse(sigma,inverse,logdet) result(ok)
        !! Validate SPD sigma and obtain Sigma^-1 using triangular solves.
        real(dp), intent(in) :: sigma(:,:)            !! Candidate covariance (m,m)
        real(dp), allocatable, intent(out) :: inverse(:,:) !! Matrix inverse when valid
        real(dp), intent(out) :: logdet                !! Log determinant
        real(dp), allocatable :: lower(:,:), unit(:), column(:)
        integer :: m,j,code
        ok=.false.
        logdet=0.0_dp
        m=size(sigma,1)
        if (m<1.or.size(sigma,2)/=m) return
        if (.not.all(ieee_is_finite(sigma))) return
        if (maxval(abs(sigma-transpose(sigma)))> &
            1.0e-10_dp*max(1.0_dp,maxval(abs(sigma)))) return
        allocate(lower(m,m),inverse(m,m),unit(m))
        call cholesky_lower(sigma,lower,code)
        if (code/=0) return
        logdet=2.0_dp*sum(log([(lower(j,j),j=1,m)]))
        do j=1,m
            unit=0.0_dp
            unit(j)=1.0_dp
            call solve_spd(lower,unit,column,code)
            if (code/=0) return
            inverse(:,j)=column
        end do
        inverse=0.5_dp*(inverse+transpose(inverse))
        ok=all(ieee_is_finite(inverse))
    end function symmetric_spd_inverse

    subroutine system_residuals(y,x,nreg,offsets,params,fitted,resid)
        real(dp), intent(in) :: y(:,:)              !! Responses (n,m)
        real(dp), intent(in) :: x(:,:,:)            !! Designs (n,kmax,m)
        integer, intent(in) :: nreg(:)              !! Number of regressors (m)
        integer, intent(in) :: offsets(:)           !! Parameter offsets (m+1)
        real(dp), intent(in) :: params(:)           !! Concatenated beta (p)
        real(dp), intent(out) :: fitted(:,:)        !! Predictions (n,m)
        real(dp), intent(out) :: resid(:,:)         !! Residuals (n,m)
        integer :: e,k,j
        do e=1,size(nreg)
            k=nreg(e)
            j=offsets(e)
            fitted(:,e)=matmul(x(:,1:k,e),params(j:j+k-1))
        end do
        resid=y-fitted
    end subroutine system_residuals

    function sur_score(y,x,nreg,offsets,params,sigma) result(score)
        !! Score for known-sigma multivariate normal GLS, X' Sigma^-1 r.
        real(dp), intent(in) :: y(:,:)            !! Responses (n,m)
        real(dp), intent(in) :: x(:,:,:)          !! Padded regressors
        integer, intent(in) :: nreg(:)            !! Active columns
        integer, intent(in) :: offsets(:)         !! Parameter starts
        real(dp), intent(in) :: params(:)         !! Coefficients
        real(dp), intent(in) :: sigma(:,:)        !! SPD covariance
        real(dp), allocatable :: score(:)        !! Score vector (p)
        real(dp), allocatable :: residuals(:,:), fitted(:,:), inv(:,:), cross(:,:)
        integer :: n,m,i,k,j
        real(dp) :: ld
        n=size(y,1)
        m=size(y,2)
        allocate(score(size(params)),residuals(n,m),fitted(n,m))
        score=0.0_dp
        call system_residuals(y,x,nreg,offsets,params,fitted,residuals)
        if (.not.symmetric_spd_inverse(sigma,inv,ld)) return
        cross=matmul(residuals,inv)
        do i=1,m
            k=nreg(i)
            j=offsets(i)
            score(j:j+k-1)=matmul(transpose(x(:,1:k,i)),cross(:,i))
        end do
    end function sur_score

    subroutine gaussian_likelihood(resid,sigma,llf,valid)
        !! Multivariate Gaussian loglikelihood (not a concentrated likelihood).
        real(dp), intent(in) :: resid(:,:)          !! Residuals (n,m)
        real(dp), intent(in) :: sigma(:,:)          !! Error covariance (m,m)
        real(dp), intent(out) :: llf                !! Joint log likelihood
        logical, intent(out) :: valid              !! Inputs SPD
        real(dp), allocatable :: inv(:,:), weighted(:,:)
        real(dp) :: logdet, quad
        valid=symmetric_spd_inverse(sigma,inv,logdet)
        llf=0.0_dp
        if (.not.valid) return
        weighted=matmul(resid,inv)
        quad=sum(resid*weighted)
        llf=-0.5_dp*(real(size(resid),dp)*log(2.0_dp*pi) + &
            real(size(resid,1),dp)*logdet+quad)
        valid=ieee_is_finite(llf)
    end subroutine gaussian_likelihood

    function sur_predict(self,xnew,valid) result(prediction)
        !! Predict all system responses at common new time points.
        class(sur_results), intent(in) :: self     !! Fitted system
        real(dp), intent(in) :: xnew(:,:,:)        !! Padded new designs (nnew,kmax,m)
        logical, intent(out), optional :: valid     !! Prediction inputs valid
        real(dp), allocatable :: prediction(:,:)   !! Means (nnew,m), NaN if invalid
        integer :: n,m,e,j,k
        logical :: ok
        n=size(xnew,1)
        m=self%nequations
        allocate(prediction(n,m))
        prediction=ieee_value(0.0_dp,ieee_quiet_nan)
        ok=self%status==0.and.size(xnew,3)==m.and.n>=1
        if (allocated(self%nreg)) then
            if (ok) ok=size(xnew,2)>=maxval(self%nreg)
        else
            ok=.false.
        end if
        if (ok) then
            do e=1,m
                if (.not.all(ieee_is_finite(xnew(:,1:self%nreg(e),e)))) ok=.false.
            end do
        end if
        if (present(valid)) valid=ok
        if (.not.ok) return
        do e=1,m
            j=self%offsets(e)
            k=self%nreg(e)
            prediction(:,e)=matmul(xnew(:,1:k,e),self%params(j:j+k-1))
        end do
    end function sur_predict

end module statsmodels_sur
