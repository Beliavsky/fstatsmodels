! SPDX-License-Identifier: MIT
! Hannan--Rissanen ARMA estimates: statsmodels.tsa.arima.estimators.
! Implements Yule--Walker initialization, OLS innovations regression and
! the optional Brockwell--Davis bias correction.
module statsmodels_hannan_rissanen
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : ols, regression_results
    use statsmodels_arima_mle, only : schur_stable
    implicit none
    private
    integer, parameter :: dp=real64
    public :: hannan_rissanen, hannan_rissanen_results

    type :: hannan_rissanen_results
        !! Parameters for a stationary ARMA(p,q) model fitted by regression.
        real(dp), allocatable :: ar(:)       !! AR coefficients for all lags 1:p, zeros at excluded lags
        real(dp), allocatable :: ma(:)       !! MA coefficients for all lags 1:q, zeros at excluded lags
        real(dp), allocatable :: resid(:)    !! Step-two / corrected residuals, periods initial_ar_order+q+1:n
        real(dp) :: sigma2=0.0_dp            !! Innovations variance estimate
        real(dp) :: mean=0.0_dp              !! Subtracted time-series mean, zero when demean=.false.
        integer :: initial_ar_order=0        !! Order of the long autoregression
        integer :: nobs=0                    !! Length of input series
        integer :: n_effective=0             !! Number of residuals from step two
        logical :: bias_corrected=.false.    !! Third step performed
        integer :: status=1                  !! Zero if fit is successful
        character(len=160) :: message='Not fitted' !! Diagnostics
    end type hannan_rissanen_results

contains

    function hannan_rissanen(y,ar_order,ma_order,demean,initial_ar_order,unbiased,ar_lags,ma_lags) result(fit)
        !! Fit a stationary ARMA by Hannan--Rissanen's three-step procedure.
        !! Optional ar_lags and ma_lags select a subset of lags 1:p and 1:q;
        !! unused coefficients are returned as zeros in the full-length arrays.
        real(dp), intent(in) :: y(:)                 !! observed scalar time series (n)
        integer, intent(in) :: ar_order              !! maximum autoregressive lag, p >= 0
        integer, intent(in) :: ma_order              !! maximum moving-average lag, q >= 0
        logical, intent(in), optional :: demean      !! subtract sample mean, default true
        integer, intent(in), optional :: initial_ar_order !! long AR degree, default max(floor(log(n)**2),2*max(p,q))
        logical, intent(in), optional :: unbiased    !! perform bias correction; default when stable & invertible
        integer, intent(in), optional :: ar_lags(:)  !! selected AR lags, strictly increasing within 1:p
        integer, intent(in), optional :: ma_lags(:)  !! selected MA lags, strictly increasing within 1:q
        type(hannan_rissanen_results) :: fit          !! estimates and diagnostics
        type(regression_results) :: stage2, stage3
        real(dp), allocatable :: z(:), initial_resid(:), rho(:), x(:,:), z_aux(:), v(:), w(:), xb(:,:)
        integer, allocatable :: iar(:), ima(:)
        integer :: n,p,q,l,t,j,k,n_ar,n_ma,start,m,lag
        logical :: center,apply_bias,stable

        n=size(y); p=ar_order; q=ma_order
        fit%nobs=n
        fit%message='Invalid ARMA sample or orders'
        if (p<0 .or. q<0 .or. n<4 .or. p>=n .or. q>=n) return
        if (.not.all(ieee_is_finite(y))) return
        center=.true.
        if (present(demean)) center=demean
        z=y
        if (center) then
            fit%mean=sum(y)/real(n,dp)
            z=z-fit%mean
        end if
        allocate(fit%ar(p),fit%ma(q))
        fit%ar=0.0_dp
        fit%ma=0.0_dp
        if (present(ar_lags)) then
            iar=ar_lags
        else
            iar=[(j,j=1,p)]
        end if
        if (present(ma_lags)) then
            ima=ma_lags
        else
            ima=[(j,j=1,q)]
        end if
        n_ar=size(iar); n_ma=size(ima)
        if (.not.valid_lags(iar,p) .or. .not.valid_lags(ima,q)) then
            fit%message='AR and MA lag subsets must be increasing positive integers within the specified degree'
            return
        end if
        if (p==0 .and. q==0) then
            fit%resid=z
            fit%sigma2=sum((z-sum(z)/real(n,dp))**2)/real(n,dp)
            fit%n_effective=n
            fit%status=0
            fit%message='OK'
            return
        end if
        if (q==0) then
            ! For an AR model the upstream implementation uses ordinary OLS
            ! without Yule--Walker initialization or the third-stage correction.
            start=p+1
            l=0
        else
            l=max(int(log(real(n,dp))**2),2*max(p,q))
            if (present(initial_ar_order)) l=initial_ar_order
            if (l<1 .or. l+q>=n) then
                fit%message='Initial AR order must be positive and leave observations for regression'
                return
            end if
            allocate(rho(l),initial_resid(n))
            call yule_walker_mle(z,l,rho,stable)
            if (.not.stable) then
                fit%message='Initial Yule--Walker normal equations could not be solved'
                return
            end if
            initial_resid=0.0_dp
            do t=l+1,n
                initial_resid(t)=z(t)
                do j=1,l
                    initial_resid(t)=initial_resid(t)-rho(j)*z(t-j)
                end do
            end do
            start=l+q+1
        end if
        fit%initial_ar_order=l
        m=n-start+1
        k=n_ar+n_ma
        fit%n_effective=m
        if (m<=k .or. m<2) then
            fit%message='Too few observations for the Hannan--Rissanen regression'
            return
        end if
        allocate(x(m,k))
        do t=start,n
            do j=1,n_ar
                x(t-start+1,j)=z(t-iar(j))
            end do
            do j=1,n_ma
                x(t-start+1,n_ar+j)=initial_resid(t-ima(j))
            end do
        end do
        if (k>0) then
            stage2=ols(z(start:n),x)
            if (stage2%status/=0 .or. stage2%rank/=k) then
                fit%message='Second-stage regression failed or was rank deficient'
                return
            end if
            do j=1,n_ar
                fit%ar(iar(j))=stage2%params(j)
            end do
            do j=1,n_ma
                fit%ma(ima(j))=stage2%params(n_ar+j)
            end do
            fit%resid=stage2%resid
            fit%sigma2=stage2%scale
        else
            fit%resid=z(start:n)
            fit%sigma2=sum((fit%resid-sum(fit%resid)/real(m,dp))**2)/real(m,dp)
        end if
        ! Stationarity: polynomial 1 - phi(B), invertibility: 1 + theta(B).
        apply_bias=.false.
        if (q>0 .and. k>0) then
            stable=schur_stable(fit%ar) .and. schur_stable(-fit%ma)
            apply_bias=stable
            if (present(unbiased)) then
                apply_bias=unbiased
                if (unbiased .and. .not.stable) then
                    fit%message='Bias correction requires stationary AR and invertible MA coefficients'
                    return
                end if
            end if
        end if
        if (apply_bias) then
            ! Step 3 of statsmodels: recursively compute auxiliary innovations Z,
            ! filtered regressors V and W, then add OLS correction to params.
            lag=max(p,q)
            allocate(z_aux(n),v(n),w(n))
            z_aux=0.0_dp
            do t=lag+1,n
                z_aux(t)=z(t)
                do j=1,p
                    z_aux(t)=z_aux(t)-fit%ar(j)*z(t-j)
                end do
                do j=1,q
                    z_aux(t)=z_aux(t)-fit%ma(j)*z_aux(t-j)
                end do
            end do
            v=0.0_dp
            w=0.0_dp
            do t=1,n
                v(t)=z_aux(t)
                w(t)=z_aux(t)
                do j=1,min(p,t-1)
                    v(t)=v(t)+fit%ar(j)*v(t-j)
                end do
                do j=1,min(q,t-1)
                    w(t)=w(t)-fit%ma(j)*z_aux(t-j)
                end do
            end do
            allocate(xb(n-lag,k))
            do t=lag+1,n
                do j=1,n_ar
                    xb(t-lag,j)=v(t-iar(j))
                end do
                do j=1,n_ma
                    xb(t-lag,n_ar+j)=w(t-ima(j))
                end do
            end do
            stage3=ols(z_aux(lag+1:n),xb)
            if (stage3%status/=0 .or. stage3%rank/=k) then
                fit%message='Bias-correction regression failed or was rank deficient'
                return
            end if
            do j=1,n_ar
                fit%ar(iar(j))=fit%ar(iar(j))+stage3%params(j)
            end do
            do j=1,n_ma
                fit%ma(ima(j))=fit%ma(ima(j))+stage3%params(n_ar+j)
            end do
            ! Re-evaluate the second-stage regression residuals, but use
            ! n, not n-k, in the variance denominator (upstream convention).
            fit%resid=z(start:n)
            do t=1,m
                do j=1,n_ar
                    fit%resid(t)=fit%resid(t)-x(t,j)*fit%ar(iar(j))
                end do
                do j=1,n_ma
                    fit%resid(t)=fit%resid(t)-x(t,n_ar+j)*fit%ma(ima(j))
                end do
            end do
            fit%sigma2=dot_product(fit%resid,fit%resid)/real(m,dp)
            fit%bias_corrected=.true.
        end if
        fit%status=0
        fit%message='OK'
    end function hannan_rissanen

    pure logical function valid_lags(lags,order) result(ok)
        integer, intent(in) :: lags(:)      !! selected lag sequence
        integer, intent(in) :: order        !! largest permissible lag
        ok=.false.
        if (any(lags<1) .or. any(lags>order)) return
        if (size(lags)>1) then
            if (any(lags(2:)<=lags(:size(lags)-1))) return
        end if
        ok=.true.
    end function valid_lags

    subroutine yule_walker_mle(y,order,rho,ok)
        !! MLE-method Yule--Walker: all autocovariance denominators equal n.
        real(dp), intent(in) :: y(:)             !! centered or uncentered observations, n
        integer, intent(in) :: order             !! long autoregressive order, p
        real(dp), intent(out) :: rho(order)      !! Yule--Walker solution, p
        logical, intent(out) :: ok               !! whether Toeplitz solve succeeded
        real(dp) :: ac(0:order),a(order,order),m
        integer :: n,j,i
        n=size(y)
        m=sum(y)/real(n,dp)
        ac(0)=sum((y-m)**2)/real(n,dp)
        do j=1,order
            ac(j)=dot_product(y(1:n-j)-m,y(j+1:n)-m)/real(n,dp)
        end do
        do j=1,order
            do i=1,order
                a(i,j)=ac(abs(i-j))
            end do
        end do
        rho=ac(1:order)
        call solve_linear_system(a,rho,ok)
    end subroutine yule_walker_mle

    subroutine solve_linear_system(a,b,ok)
        !! Pivoted dense Gaussian elimination for Yule--Walker equations.
        real(dp), intent(inout) :: a(:,:)       !! square matrix, overwritten
        real(dp), intent(inout) :: b(:)         !! right-hand side, replaced with solution
        logical, intent(out) :: ok             !! solution exists and is finite
        real(dp) :: tmp(size(b)),v,scale
        integer :: n,j,k,p
        n=size(b)
        ok=.false.
        if (size(a,1)/=n .or. size(a,2)/=n) return
        scale=max(1.0_dp,maxval(abs(a)))
        do k=1,n
            p=maxloc(abs(a(k:n,k)),dim=1)+k-1
            if (abs(a(p,k)) <= 1.0e-13_dp*scale) return
            if (p/=k) then
                tmp=a(k,:); a(k,:)=a(p,:);a(p,:)=tmp
                v=b(k);b(k)=b(p);b(p)=v
            end if
            do j=k+1,n
                v=a(j,k)/a(k,k)
                a(j,k:n)=a(j,k:n)-v*a(k,k:n)
                b(j)=b(j)-v*b(k)
            end do
        end do
        do k=n,1,-1
            b(k)=(b(k)-dot_product(a(k,k+1:n),b(k+1:n)))/a(k,k)
        end do
        ok=all(ieee_is_finite(b))
    end subroutine solve_linear_system
end module statsmodels_hannan_rissanen
