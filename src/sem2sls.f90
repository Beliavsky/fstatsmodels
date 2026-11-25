! SPDX-License-Identifier: MIT
! Independently implemented simultaneous-equations two-stage least squares.
! Corresponds to statsmodels.sandbox.sysreg.Sem2SLS (first-stage projection
! of the selected endogenous columns and equation-wise second-stage OLS).
! Additional conventional IV covariance is calculated when all unselected
! regressors are demonstrably in the span of the instruments.
module statsmodels_sem2sls
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, regression_results
    implicit none
    private
    public :: sem2sls_fit, sem2sls_results

    type :: sem2sls_results
        !! Parameter blocks of equation e are offsets(e):offsets(e+1)-1.
        integer :: status = 1                          !! 0 fitted, 1 invalid input, 2 rank failure
        integer :: nobs = 0                            !! Common number of observations
        integer :: nequations = 0                      !! Number of equations
        integer :: n_instruments = 0                    !! Number of instrumental variables
        integer :: n_endogenous = 0                    !! Total number of instrumented columns
        logical :: iv_cov_valid = .false.              !! Exogenous columns lie in span(Z)
        character(len=180) :: message = 'Not fitted'    !! Diagnostic information
        integer, allocatable :: nreg(:)                 !! Active regressor counts (m)
        integer, allocatable :: offsets(:)              !! One-based coefficient offsets (m+1)
        real(dp), allocatable :: params(:)              !! Concatenated coefficient vector
        real(dp), allocatable :: projected_exog(:,:,:)  !! Design after instrument projection, shape(X)
        real(dp), allocatable :: projected_fitted(:,:)  !! Fitted y from projected design (n,m)
        real(dp), allocatable :: fittedvalues(:,:)      !! Structural prediction from original design (n,m)
        real(dp), allocatable :: resid(:,:)             !! Structural errors y - X beta (n,m)
        real(dp), allocatable :: first_stage_r2(:,:)    !! R2 of selected first stages (kmax,m); zero otherwise
        real(dp), allocatable :: scale_stage2(:)        !! Stage-two OLS residual variance (m)
        real(dp), allocatable :: scale_iv(:)            !! Structural residual variance (m)
        real(dp), allocatable :: cov_stage2(:,:)        !! Block diagonal naive OLS covariance (p,p)
        real(dp), allocatable :: bse_stage2(:)          !! Naive OLS standard errors (p)
        real(dp), allocatable :: cov_iv(:,:)            !! Block diagonal conventional IV covariance (p,p)
        real(dp), allocatable :: bse_iv(:)              !! Conventional IV standard errors (p)
    contains
        procedure :: predict => sem2sls_predict
    end type sem2sls_results

contains

    function sem2sls_fit(y,x,nreg,instruments,endogenous) result(res)
        !! Fit statsmodels Sem2SLS algorithm with a common instrument matrix.
        !! All observations are aligned across the equations. No intercept is
        !! added; supply columns of ones explicitly where appropriate.
        real(dp), intent(in) :: y(:,:)                 !! Responses, (n,m)
        real(dp), intent(in) :: x(:,:,:)               !! Padded designs, (n,kmax,m)
        integer, intent(in) :: nreg(:)                 !! Active columns for each equation, (m)
        real(dp), intent(in) :: instruments(:,:)      !! Instruments, (n,l), include exogenous regressors
        logical, intent(in) :: endogenous(:,:)        !! Instrumented columns mask, (kmax,m)
        type(sem2sls_results) :: res                  !! Model and all equation results
        type(regression_results) :: first, second
        real(dp) :: denominator, diff
        integer :: n,m,kmax,l,j,e,k,lo,hi,p
        logical :: span_valid

        n = size(y,1)
        m = size(y,2)
        kmax = size(x,2)
        l = size(instruments,2)
        res%nobs = n
        res%nequations = m
        res%n_instruments = l
        res%message = 'Need >=2 equations, n>max(nreg), and matching padded arrays'
        if (m<2 .or. n<3 .or. size(nreg)/=m .or. kmax<1 .or. l<1) return
        if (size(x,1)/=n .or. size(x,3)/=m) return
        if (size(instruments,1)/=n) return
        if (size(endogenous,1)/=kmax .or. size(endogenous,2)/=m) return
        if (any(nreg<1) .or. any(nreg>kmax) .or. n<=maxval(nreg) .or. n<=l) return
        res%message = 'Non-finite response or instrument'
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(instruments))) return
        do e=1,m
            res%message = 'Non-finite active regressor or invalid mask in padding'
            if (.not.all(ieee_is_finite(x(:,1:nreg(e),e)))) return
            if (any(endogenous(nreg(e)+1:kmax,e))) return
        end do
        res%message = 'Instrument matrix is rank deficient'
        first=ols(instruments(:,1),instruments)
        if (first%status/=0 .or. first%rank/=l) then
            res%status=2
            return
        end if
        res%nreg=nreg
        allocate(res%offsets(m+1))
        res%offsets(1)=1
        do e=1,m
            res%offsets(e+1)=res%offsets(e)+nreg(e)
        end do
        p=res%offsets(m+1)-1
        allocate(res%params(p),res%projected_exog(n,kmax,m),res%projected_fitted(n,m), &
                 res%fittedvalues(n,m),res%resid(n,m),res%first_stage_r2(kmax,m), &
                 res%scale_stage2(m),res%scale_iv(m),res%cov_stage2(p,p), &
                 res%bse_stage2(p),res%cov_iv(p,p),res%bse_iv(p))
        res%projected_exog=x
        res%first_stage_r2=0.0_dp
        res%cov_stage2=0.0_dp
        res%cov_iv=0.0_dp
        res%bse_iv=0.0_dp
        span_valid=.true.
        do e=1,m
            k=nreg(e)
            lo=res%offsets(e)
            hi=res%offsets(e+1)-1
            do j=1,k
                first=ols(x(:,j,e),instruments)
                if (first%status/=0 .or. first%rank/=l) then
                    res%status=2
                    res%message='First-stage projection failed (singular instruments)'
                    return
                end if
                if (endogenous(j,e)) then
                    res%projected_exog(:,j,e)=first%fittedvalues
                    denominator=sum((x(:,j,e)-sum(x(:,j,e))/real(n,dp))**2)
                    if (denominator>0.0_dp) then
                        res%first_stage_r2(j,e)=1.0_dp-first%ssr/denominator
                    else
                        res%first_stage_r2(j,e)=1.0_dp
                    end if
                    res%n_endogenous=res%n_endogenous+1
                else
                    ! The conventional IV covariance presumes every untouched
                    ! exogenous column is in the column space of instruments.
                    diff=maxval(abs(first%fittedvalues-x(:,j,e)))
                    if (diff>1.0e-8_dp*max(1.0_dp,maxval(abs(x(:,j,e))))) span_valid=.false.
                end if
            end do
            second=ols(y(:,e),res%projected_exog(:,1:k,e))
            if (second%status/=0.or.second%rank/=k) then
                res%status=2
                res%message='Second-stage design is rank deficient'
                return
            end if
            res%params(lo:hi)=second%params
            res%cov_stage2(lo:hi,lo:hi)=second%cov_params
            res%bse_stage2(lo:hi)=second%bse
            res%scale_stage2(e)=second%scale
            res%projected_fitted(:,e)=second%fittedvalues
            res%fittedvalues(:,e)=matmul(x(:,1:k,e),second%params)
            res%resid(:,e)=y(:,e)-res%fittedvalues(:,e)
            res%scale_iv(e)=sum(res%resid(:,e)**2)/real(n-k,dp)
            if (span_valid) then
                res%cov_iv(lo:hi,lo:hi)=second%normalized_cov_params*res%scale_iv(e)
                res%bse_iv(lo:hi)=sqrt(max(0.0_dp, &
                    [(res%cov_iv(lo+j-1,lo+j-1),j=1,k)]))
            end if
        end do
        res%iv_cov_valid=span_valid
        if (.not.span_valid) then
            res%cov_iv=0.0_dp
            res%bse_iv=0.0_dp
            res%message='Fit OK; conventional IV covariance unavailable: uninstrumented X outside span(Z)'
        else
            res%message='OK'
        end if
        res%status=0
    end function sem2sls_fit

    function sem2sls_predict(self,x,ok) result(pred)
        class(sem2sls_results), intent(in) :: self     !! Fitted model
        real(dp), intent(in) :: x(:,:,:)                !! New padded regressors (nnew,kmax,m)
        logical, intent(out), optional :: ok            !! True for valid prediction request
        real(dp), allocatable :: pred(:,:)              !! Structural predictions (nnew,m)
        integer :: n,e,k
        n=size(x,1)
        if (present(ok)) ok=.false.
        allocate(pred(0,0))
        if (self%status/=0) return
        if (size(x,3)/=self%nequations .or. size(x,2)<maxval(self%nreg)) return
        do e=1,self%nequations
            if (.not.all(ieee_is_finite(x(:,1:self%nreg(e),e)))) return
        end do
        deallocate(pred)
        allocate(pred(n,self%nequations))
        do e=1,self%nequations
            k=self%nreg(e)
            pred(:,e)=matmul(x(:,1:k,e),self%params(self%offsets(e):self%offsets(e+1)-1))
        end do
        if (present(ok)) ok=.true.
    end function sem2sls_predict
end module statsmodels_sem2sls
