! SPDX-License-Identifier: MIT
! Recursive least squares via static-state Kalman / RLS updates.
! Implements the unconstrained statsmodels.regression.recursive_ls.RecursiveLS
! conventions for diffuse initial states, recursive residuals, CUSUM and CUSUMSQ.
module statsmodels_recursive_ls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    public :: recursive_ls_results, recursive_ls_bounds_results
    public :: recursive_ls_fit, recursive_ls

    type :: recursive_ls_bounds_results
        !! Significance bounds at the specified (zero-based) observation counts.
        real(dp), allocatable :: points(:) !! observation counts, from k_exog to nobs
        real(dp), allocatable :: lower(:)  !! lower critical curve
        real(dp), allocatable :: upper(:)  !! upper critical curve
        integer :: status=1              !! zero if successful
        character(len=160) :: message='Not computed'
    end type recursive_ls_bounds_results

    type :: recursive_ls_results
        !! Recursively estimated OLS coefficients; arrays use Fortran time ordering.
        real(dp), allocatable :: params(:)              !! final OLS coefficients (k)
        real(dp), allocatable :: cov_params(:,:)        !! final covariance (k,k)
        real(dp), allocatable :: filtered(:,:)          !! recursive coefficients (k,n)
        real(dp), allocatable :: filtered_cov(:,:,:)    !! parameter covariance (k,k,n)
        real(dp), allocatable :: resid_recursive(:)     !! recursive residuals (n); first k zero
        real(dp), allocatable :: forecast_error(:)      !! one-step errors; first k undefined
        real(dp), allocatable :: forecast_variance(:)   !! estimated observation forecast variance
        real(dp), allocatable :: cusum(:)               !! CUSUM statistics (n-k)
        real(dp), allocatable :: cusum_squares(:)       !! CUSUMSQ statistics (n-k)
        real(dp), allocatable :: fittedvalues(:)        !! final-coefficient fitted values (n)
        real(dp), allocatable :: resid(:)               !! final-coefficient residuals (n)
        real(dp) :: scale=0.0_dp               !! sum recursive residual squares / (n-k)
        real(dp) :: ssr=0.0_dp                 !! sum of squares of post-diffuse residuals
        real(dp) :: llf=0.0_dp                 !! concentrated Gaussian log-likelihood
        integer :: nobs=0                    !! number of observations
        integer :: k_exog=0                  !! number of regressors
        integer :: nobs_diffuse=0            !! diffuse burn count (k_exog)
        integer :: status=1                  !! 0 indicates success
        character(len=160) :: message='Not fitted'
    contains
        procedure :: cusum_bounds => recursive_cusum_bounds
        procedure :: cusum_squares_bounds => recursive_cusum_squares_bounds
        procedure :: predict => recursive_predict
    end type recursive_ls_results

    interface recursive_ls
        module procedure recursive_ls_fit
    end interface recursive_ls

contains

    function recursive_ls_fit(y,x) result(res)
        !! Unconstrained RecursiveLS with diffuse initialization, unit state noise=0.
        !! The first k rows must be linearly independent; no intercept is implicit.
        real(dp), intent(in) :: y(:)        !! response, length n (finite)
        real(dp), intent(in) :: x(:,:)      !! regressors, shape (n,k) (finite)
        type(recursive_ls_results) :: res   !! fitted model, recursive paths and diagnostics
        real(dp), allocatable :: gram(:,:), ginv(:,:), invx(:,:), beta(:), p(:,:), cross(:), gain(:)
        real(dp) :: v, f, cum, cumsq, mu, stdev, nan, logdet_initial
        integer :: n,k,t,j
        logical :: ok
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        n=size(y)
        k=size(x,2)
        res%nobs=n
        res%k_exog=k
        res%nobs_diffuse=k
        res%message='Require n >= k+3, k>=1, shape(X,1)=n, and finite inputs'
        if (k<1 .or. n<k+3 .or. size(x,1)/=n) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        allocate(res%filtered(k,n),res%filtered_cov(k,k,n),res%resid_recursive(n))
        allocate(res%forecast_error(n),res%forecast_variance(n))
        allocate(res%params(k),res%cov_params(k,k),res%cusum(n-k))
        allocate(res%cusum_squares(n-k),res%fittedvalues(n),res%resid(n))
        allocate(beta(k),p(k,k),cross(k),gain(k))
        res%filtered=nan
        res%filtered_cov=nan
        res%resid_recursive=0.0_dp
        res%forecast_error=nan
        res%forecast_variance=nan
        res%message='First k regressor rows must have full row rank'
        ! Minimum-norm OLS solutions during the diffuse initialization.
        ! statsmodels' exact diffuse initialization yields the same solutions.
        do t=1,k
            if (t==k) then
                ! Avoid squaring the condition number of X during the last
                ! diffuse step: solve and invert X directly, not X*X^T.
                call invert_small(x(:k,:),invx,ok,logdet_initial)
                if (.not.ok) return
                beta=matmul(invx,y(:k))
                p=matmul(invx,transpose(invx))
                logdet_initial=2.0_dp*logdet_initial
            else
                gram=matmul(x(:t,:),transpose(x(:t,:)))
                call invert_small(gram,ginv,ok,logdet_initial)
                if (.not.ok) return
                beta=matmul(transpose(x(:t,:)),matmul(ginv,y(:t)))
                p=matmul(transpose(x(:t,:)),matmul(matmul(ginv,ginv),x(:t,:)))
            end if
            res%filtered(:,t)=beta
            res%filtered_cov(:,:,t)=p  ! multiply by estimated scale at end
        end do
        res%ssr=0.0_dp
        res%llf=0.0_dp
        ! Filtering recurrence: P_t is inverse X(1:t)'X(1:t) (unit scale).
        do t=k+1,n
            cross=matmul(p,x(t,:))
            f=1.0_dp+dot_product(x(t,:),cross)
            if (.not.ieee_is_finite(f) .or. f<=0.0_dp) then
                res%message='Kalman forecast variance became nonpositive/nonfinite'
                return
            end if
            v=y(t)-dot_product(x(t,:),beta)
            gain=cross/f
            beta=beta+gain*v
            do j=1,k
                p(:,j)=p(:,j)-gain*cross(j)
            end do
            p=0.5_dp*(p+transpose(p))
            if (.not.all(ieee_is_finite(beta)) .or. .not.all(ieee_is_finite(p))) then
                res%message='Nonfinite recursive state or covariance'
                return
            end if
            res%filtered(:,t)=beta
            res%filtered_cov(:,:,t)=p
            res%forecast_error(t)=v
            res%forecast_variance(t)=f
            res%resid_recursive(t)=v/sqrt(f)
            res%ssr=res%ssr+res%resid_recursive(t)**2
            res%llf=res%llf+log(f)
        end do
        res%message='Recursive residual sum of squares must be positive'
        if (.not.ieee_is_finite(res%ssr) .or. res%ssr<=tiny(1.0_dp)) return
        res%scale=res%ssr/real(n-k,dp)
        res%filtered_cov=res%filtered_cov*res%scale
        res%forecast_variance(k+1:n)=res%forecast_variance(k+1:n)*res%scale
        res%params=beta
        res%cov_params=p*res%scale
        res%fittedvalues=matmul(x,beta)
        res%resid=y-res%fittedvalues
        res%llf=-0.5_dp*(real(n-k,dp)*(log(2.0_dp*pi*res%scale)+1.0_dp)+res%llf &
            +real(k,dp)*log(2.0_dp*pi)+logdet_initial)
        mu=sum(res%resid_recursive(k+1:n))/real(n-k,dp)
        stdev=sqrt(sum((res%resid_recursive(k+1:n)-mu)**2)/real(n-k-1,dp))
        res%message='CUSUM needs nonzero sample variance of recursive residuals'
        if (stdev<=tiny(1.0_dp) .or. .not.ieee_is_finite(stdev)) return
        cum=0.0_dp
        cumsq=0.0_dp
        do t=k+1,n
            cum=cum+res%resid_recursive(t)
            cumsq=cumsq+res%resid_recursive(t)**2
            res%cusum(t-k)=cum/stdev
            res%cusum_squares(t-k)=cumsq/res%ssr
        end do
        res%status=0
        res%message='OK'
    end function recursive_ls_fit

    function recursive_predict(self,xnew) result(yhat)
        !! Predict responses at future rows using the final recursive coefficients.
        class(recursive_ls_results), intent(in) :: self !! fitted RLS results
        real(dp), intent(in) :: xnew(:,:)      !! future predictor matrix (m,k)
        real(dp), allocatable :: yhat(:)      !! predictions (m), NaN if invalid
        allocate(yhat(size(xnew,1)))
        yhat=ieee_value(0.0_dp,ieee_quiet_nan)
        if (self%status/=0 .or. size(xnew,2)/=self%k_exog) return
        if (.not.all(ieee_is_finite(xnew))) return
        yhat=matmul(xnew,self%params)
    end function recursive_predict

    function recursive_cusum_bounds(self,alpha,points,ddof) result(b)
        !! CUSUM significance lines from statsmodels RecursiveLSResults.
        class(recursive_ls_results), intent(in) :: self !! fitted model
        real(dp), intent(in), optional :: alpha !! significance: 0.01, 0.05 or 0.10
        real(dp), intent(in), optional :: points(:) !! observation counts (k..n), optional
        integer, intent(in), optional :: ddof   !! additional burn observations, default 0
        type(recursive_ls_bounds_results) :: b !! lower/upper and diagnostics
        real(dp) :: a,c,t0,s
        integer :: d
        b%message='Require fitted model and valid significance level'
        if (self%status/=0) return
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (abs(a-0.01_dp)<1.0e-12_dp) then
            c=1.143_dp
        else if (abs(a-0.05_dp)<1.0e-12_dp) then
            c=0.948_dp
        else if (abs(a-0.10_dp)<1.0e-12_dp) then
            c=0.950_dp
        else
            return
        end if
        d=0
        if (present(ddof)) d=ddof
        if (d<0 .or. self%nobs-self%nobs_diffuse-d<=0) then
            b%message='Invalid additional burn count'
            return
        end if
        t0=real(self%nobs_diffuse,dp)
        if (present(points)) then
            b%points=points
        else
            b%points=[t0,real(self%nobs,dp)]
        end if
        if (any(b%points<t0) .or. any(b%points>real(self%nobs,dp))) then
            b%message='Points must be observation counts between k and n'
            return
        end if
        s=sqrt(real(self%nobs-self%nobs_diffuse-d,dp))
        allocate(b%upper(size(b%points)),b%lower(size(b%points)))
        b%upper=c*s+2.0_dp*c*(b%points-t0)/s
        b%lower=-b%upper
        b%status=0
        b%message='OK'
    end function recursive_cusum_bounds

    function recursive_cusum_squares_bounds(self,alpha,points) result(b)
        !! Edgerton-Wells CUSUMSQ approximate boundaries, as in statsmodels.
        class(recursive_ls_results), intent(in) :: self !! fitted model
        real(dp), intent(in), optional :: alpha !! significance: 0.20,0.10,0.05,0.02,0.01
        real(dp), intent(in), optional :: points(:) !! observation counts (k..n), optional
        type(recursive_ls_bounds_results) :: b !! lower/upper and diagnostics
        real(dp), parameter :: levels(5)=[0.20_dp,0.10_dp,0.05_dp,0.02_dp,0.01_dp]
        real(dp), parameter :: scalars(3,5)=reshape([ &
            1.0729830_dp,-0.6698868_dp,-0.5816458_dp, &
            1.2238734_dp,-0.6700069_dp,-0.7351697_dp, &
            1.3581015_dp,-0.6701218_dp,-0.8858694_dp, &
            1.5174271_dp,-0.6702672_dp,-1.0847745_dp, &
            1.6276236_dp,-0.6703724_dp,-1.2365861_dp], [3,5])
        real(dp) :: a,nn,crit,t0
        integer :: j,col
        b%message='Require fitted model and alpha 0.20, 0.10, 0.05, 0.02 or 0.01'
        if (self%status/=0 .or. self%nobs-self%nobs_diffuse<=2) return
        a=0.05_dp
        if (present(alpha)) a=alpha
        col=0
        do j=1,5
            if (abs(a-levels(j))<1.0e-12_dp) col=j
        end do
        if (col==0) return
        t0=real(self%nobs_diffuse,dp)
        if (present(points)) then
            b%points=points
        else
            b%points=[t0,real(self%nobs,dp)]
        end if
        if (any(b%points<t0) .or. any(b%points>real(self%nobs,dp))) then
            b%message='Points must be observation counts between k and n'
            return
        end if
        nn=0.5_dp*real(self%nobs-self%nobs_diffuse,dp)-1.0_dp
        crit=scalars(1,col)/sqrt(nn)+scalars(2,col)/nn+scalars(3,col)/(nn*sqrt(nn))
        allocate(b%lower(size(b%points)),b%upper(size(b%points)))
        b%lower=(b%points-t0)/real(self%nobs-self%nobs_diffuse,dp)-crit
        b%upper=(b%points-t0)/real(self%nobs-self%nobs_diffuse,dp)+crit
        b%status=0
        b%message='OK'
    end function recursive_cusum_squares_bounds

    subroutine invert_small(a,ai,ok,logdet)
        !! Gauss-Jordan inverse with row pivoting for small initial Gram matrices.
        real(dp), intent(in) :: a(:,:)       !! square, nonsingular matrix
        real(dp), allocatable, intent(out) :: ai(:,:) !! matrix inverse when ok
        logical, intent(out) :: ok           !! success and nonsingularity flag
        real(dp), intent(out) :: logdet     !! log absolute determinant when ok
        real(dp), allocatable :: work(:,:), tmp(:)
        real(dp) :: tol,piv
        integer :: n,i,j,r
        n=size(a,1)
        ok=.false.
        logdet=0.0_dp
        if (size(a,2)/=n .or. n<1) return
        allocate(work(n,n),ai(n,n),tmp(n))
        work=a
        ai=0.0_dp
        do i=1,n
            ai(i,i)=1.0_dp
        end do
        tol=64.0_dp*epsilon(1.0_dp)*maxval(abs(a))
        do j=1,n
            r=j-1+maxloc(abs(work(j:n,j)),dim=1)
            if (abs(work(r,j))<=tol) return
            if (r/=j) then
                tmp=work(j,:); work(j,:)=work(r,:); work(r,:)=tmp
                tmp=ai(j,:); ai(j,:)=ai(r,:); ai(r,:)=tmp
            end if
            piv=work(j,j)
            logdet=logdet+log(abs(piv))
            work(j,:)=work(j,:)/piv
            ai(j,:)=ai(j,:)/piv
            do i=1,n
                if (i==j) cycle
                piv=work(i,j)
                work(i,:)=work(i,:)-piv*work(j,:)
                ai(i,:)=ai(i,:)-piv*ai(j,:)
            end do
        end do
        ok=all(ieee_is_finite(ai))
    end subroutine invert_small
end module statsmodels_recursive_ls
