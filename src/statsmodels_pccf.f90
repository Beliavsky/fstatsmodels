! SPDX-License-Identifier: MIT
! Partial cross-correlation of two time series, statsmodels.tsa.stattools.pccf.
! The Yule-Walker implementation follows the multivariate Levinson-Durbin
! recursion in statsmodels 0.15.0; the OLS method uses intervening carriers.
module statsmodels_pccf
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_normal, only : normal_ppf
    use statsmodels_regression, only : ols, regression_results
    implicit none
    private
    integer, parameter :: dp = real64
    public :: pccf, pccf_result, pccf_results

    type :: pccf_results
        !! Partial correlations at lags 1,...,nlags; missing values are quiet NaNs.
        real(dp), allocatable :: values(:)    !! (nlags) partial cross-correlations, x_t to y_(t+h)
        real(dp), allocatable :: confint(:,:) !! (nlags,2) lower/upper bounds if alpha supplied
        integer :: nlags = 0                !! number of computed lags
        integer :: nobs = 0                 !! number of paired observations
        integer :: status = 1               !! 0 success, 1 invalid shape/lags, 2 invalid option, 3 undefined correlation
        character(len=16) :: method = ''     !! normalized requested method
        character(len=160) :: message = 'Invalid input'
    end type pccf_results

contains

    function pccf(x, y, nlags, method, alpha, status, confint) result(values)
        !! Return vector of partial cross-correlations; optional CI and status.
        real(dp), intent(in) :: x(:)                        !! paired first series (n)
        real(dp), intent(in) :: y(:)                        !! paired second series (n)
        integer, intent(in), optional :: nlags               !! positive number of lags, <= n/2
        character(len=*), intent(in), optional :: method    !! ywm (default), yw, or ols and their aliases
        real(dp), intent(in), optional :: alpha              !! optional confidence interval tail probability (0,1)
        integer, intent(out), optional :: status             !! 0=success, 1=bad data, 2=bad option, 3=undefined
        real(dp), allocatable, intent(out), optional :: confint(:,:) !! (nlags,2) if alpha given
        real(dp), allocatable :: values(:)                  !! partial correlations at lags 1..nlags
        type(pccf_results) :: result_obj
        result_obj = pccf_result(x, y, nlags, method, alpha)
        values = result_obj%values
        if (present(status)) status = result_obj%status
        if (present(confint)) then
            if (allocated(result_obj%confint)) confint = result_obj%confint
        end if
    end function pccf

    function pccf_result(x, y, nlags, method, alpha) result(res)
        !! Statsmodels 0.15 PccfResult analogue with an explicit Fortran status.
        real(dp), intent(in) :: x(:)                     !! first series, length nobs
        real(dp), intent(in) :: y(:)                     !! second series, same length
        integer, intent(in), optional :: nlags            !! default min(int(10 log10(n)),n/2-1), at least 1
        character(len=*), intent(in), optional :: method !! ywm/ywmle/yw_mle/yw/ywa/ywadjusted/yw_adjusted/ols
        real(dp), intent(in), optional :: alpha           !! optional (0,1) CI tail probability
        type(pccf_results) :: res
        integer :: n, maxlag, k, h
        character(len=:), allocatable :: selected
        real(dp) :: z, halfwidth, nan
        logical :: adjusted

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        allocate(res%values(0))
        n = size(x)
        res%nobs = n
        if (n < 2 .or. size(y) /= n) then
            res%message = 'x and y must have equal length >= 2'
            return
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) then
            res%message = 'x and y must contain only finite observations'
            return
        end if
        maxlag = max(1, min(int(10.0_dp*log10(real(n,dp))),n/2-1))
        if (present(nlags)) maxlag = nlags
        if (maxlag < 1 .or. maxlag > n/2) then
            res%message = 'nlags must be positive and <= nobs/2'
            return
        end if
        if (present(alpha)) then
            if (.not.ieee_is_finite(alpha)) then
                res%status=2
                res%message='alpha must lie strictly between 0 and 1'
                return
            end if
            if (alpha <= 0.0_dp .or. alpha >= 1.0_dp) then
                res%status=2
                res%message='alpha must lie strictly between 0 and 1'
                return
            end if
        end if
        selected = 'ywm'
        if (present(method)) selected = trim(adjustl(to_lower(method)))
        select case (selected)
        case ('ywm', 'ywmle', 'yw_mle')
            adjusted = .false.
        case ('yw', 'ywa', 'ywadjusted', 'yw_adjusted')
            adjusted = .true.
        case ('ols')
            adjusted = .false.
        case default
            res%status=2
            res%message='method must be ywm, yw or ols (aliases supported)'
            return
        end select
        res%method = selected
        res%nlags = maxlag
        deallocate(res%values)
        allocate(res%values(maxlag))
        res%values = nan
        if (selected == 'ols') then
            call pccf_least_squares(x, y, res%values)
        else
            call pccf_yule_walker(x, y, adjusted, res%values)
        end if
        res%status = 0
        res%message = 'ok'
        if (.not.all(ieee_is_finite(res%values))) then
            res%status=3
            res%message='one or more partial correlations are undefined (NaN)'
        end if
        if (present(alpha)) then
            allocate(res%confint(maxlag,2))
            z=normal_ppf(1.0_dp-alpha/2.0_dp)
            halfwidth=z/sqrt(real(n,dp))
            do h=1,maxlag
                res%confint(h,1)=res%values(h)-halfwidth
                res%confint(h,2)=res%values(h)+halfwidth
            end do
        end if
    end function pccf_result

    subroutine pccf_yule_walker(x, y, adjusted, values)
        !! Bivariate Levinson-Durbin reflection matrices, gamma(h) orientation
        !! exactly follows statsmodels: gamma(1,2,h)=Cov(y_(t+h),x_t).
        real(dp), intent(in) :: x(:)          !! first time series
        real(dp), intent(in) :: y(:)          !! second time series
        logical, intent(in) :: adjusted       !! true divides lag-h covariance by n-h
        real(dp), intent(out) :: values(:)   !! partial correlations at positive lags
        real(dp), allocatable :: xc(:), yc(:), phi(:,:,:), psi(:,:,:)
        real(dp), allocatable :: phi_new(:,:,:), psi_new(:,:,:), gamma(:,:,:)
        real(dp) :: sf(2,2), sb(2,2), df(2,2), db(2,2), pf(2,2), pb(2,2)
        real(dp) :: ib(2,2), ifwd(2,2), tol, varf, varb, denom, nan, scale
        integer :: n, nlag, h, j
        logical :: success1, success2
        n = size(x)
        nlag = size(values)
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        values = nan
        xc = x - sum(x)/real(n,dp)
        yc = y - sum(y)/real(n,dp)
        allocate(gamma(2,2,0:nlag),phi(2,2,nlag),psi(2,2,nlag))
        allocate(phi_new(2,2,nlag),psi_new(2,2,nlag))
        gamma=0.0_dp
        phi=0.0_dp
        psi=0.0_dp
        do h=0,nlag
            denom=real(n,dp)
            if (adjusted) denom=real(n-h,dp)
            gamma(1,1,h)=dot_product(xc(h+1:n),xc(1:n-h))/denom
            gamma(1,2,h)=dot_product(yc(h+1:n),xc(1:n-h))/denom
            gamma(2,1,h)=dot_product(xc(h+1:n),yc(1:n-h))/denom
            gamma(2,2,h)=dot_product(yc(h+1:n),yc(1:n-h))/denom
        end do
        scale=maxval(abs(gamma(:,:,0)))
        if (.not.ieee_is_finite(scale) .or. scale <= 0.0_dp) return
        call inverse2(gamma(:,:,0),ifwd,success1)
        if (.not.success1) return
        sf=gamma(:,:,0)
        sb=gamma(:,:,0)
        tol=epsilon(1.0_dp)*(gamma(1,1,0)+gamma(2,2,0))
        do h=1,nlag
            df=gamma(:,:,h)
            db=transpose(gamma(:,:,h))
            do j=1,h-1
                df=df-matmul(phi(:,:,j),gamma(:,:,h-j))
                db=db-matmul(psi(:,:,j),transpose(gamma(:,:,h-j)))
            end do
            varf=sf(1,1)
            varb=sb(2,2)
            if (.not.ieee_is_finite(varf) .or. .not.ieee_is_finite(varb)) exit
            if (varf <= tol .or. varb <= tol) exit
            values(h)=df(1,2)/(sqrt(varf)*sqrt(varb))
            call inverse2(sb,ib,success1)
            call inverse2(sf,ifwd,success2)
            if (.not.success1 .or. .not.success2) then
                values(h:nlag)=nan
                exit
            end if
            pf=matmul(df,ib)
            pb=matmul(db,ifwd)
            phi_new=0.0_dp
            psi_new=0.0_dp
            phi_new(:,:,h)=pf
            psi_new(:,:,h)=pb
            do j=1,h-1
                phi_new(:,:,j)=phi(:,:,j)-matmul(pf,psi(:,:,h-j))
                psi_new(:,:,j)=psi(:,:,j)-matmul(pb,phi(:,:,h-j))
            end do
            sf=sf-matmul(pf,db)
            sb=sb-matmul(pb,df)
            phi=phi_new
            psi=psi_new
        end do
    end subroutine pccf_yule_walker

    subroutine inverse2(matrix, inverse, valid)
        !! 2-by-2 inverse with a scale-aware rank check.
        real(dp), intent(in) :: matrix(2,2)     !! covariance matrix
        real(dp), intent(out) :: inverse(2,2)   !! matrix inverse if valid
        logical, intent(out) :: valid            !! false if numerically singular
        real(dp) :: det, scale
        scale=maxval(abs(matrix))
        valid=.false.
        inverse=0.0_dp
        if (.not.ieee_is_finite(scale) .or. scale <= 0.0_dp) return
        det=matrix(1,1)*matrix(2,2)-matrix(1,2)*matrix(2,1)
        if (.not.ieee_is_finite(det)) return
        if (abs(det) <= 4.0_dp*epsilon(1.0_dp)*scale**2) return
        inverse(1,1)=matrix(2,2)/det
        inverse(1,2)=-matrix(1,2)/det
        inverse(2,1)=-matrix(2,1)/det
        inverse(2,2)=matrix(1,1)/det
        valid=.true.
    end subroutine inverse2

    subroutine pccf_least_squares(x, y, values)
        !! Partial correlation of the two OLS residual vectors, lag by lag.
        real(dp), intent(in) :: x(:)         !! first series
        real(dp), intent(in) :: y(:)         !! second series
        real(dp), intent(out) :: values(:)  !! partial correlations
        real(dp), allocatable :: carriers(:,:)
        type(regression_results) :: fit_x, fit_y
        integer :: n, h, m, j
        real(dp) :: nan
        n=size(x)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        values=nan
        do h=1,size(values)
            m=n-h
            if (h==1) then
                values(h)=pearson_corr(x(1:m),y(2:n))
                cycle
            end if
            if (m <= 2*(h-1)+1) cycle
            allocate(carriers(m,2*(h-1)))
            do j=1,h-1
                carriers(:,j)=x(j+1:j+m)
                carriers(:,j+h-1)=y(j+1:j+m)
            end do
            fit_x=ols(x(1:m),carriers,add_intercept=.true.)
            fit_y=ols(y(h+1:n),carriers,add_intercept=.true.)
            if (fit_x%status==0 .and. fit_y%status==0) then
                values(h)=pearson_corr(fit_x%resid,fit_y%resid)
            end if
            deallocate(carriers)
        end do
    end subroutine pccf_least_squares

    function pearson_corr(a, b) result(corr)
        !! Same centered Pearson normalization as np.corrcoef on OLS residuals.
        real(dp), intent(in) :: a(:)       !! first residual series
        real(dp), intent(in) :: b(:)       !! second residual series
        real(dp) :: corr, da(size(a)), db(size(b)), sa, sb, nan
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        corr=nan
        if (size(a)<2 .or. size(a)/=size(b)) return
        if (maxval(a)==minval(a) .or. maxval(b)==minval(b)) return
        da=a-sum(a)/real(size(a),dp)
        db=b-sum(b)/real(size(b),dp)
        sa=dot_product(da,da)
        sb=dot_product(db,db)
        if (sa<=0.0_dp .or. sb<=0.0_dp) return
        corr=dot_product(da,db)/(sqrt(sa)*sqrt(sb))
        corr=max(-1.0_dp,min(1.0_dp,corr))
    end function pearson_corr

    pure function to_lower(raw) result(lower)
        character(len=*), intent(in) :: raw !! input method name
        character(len=len(raw)) :: lower
        integer :: j, c
        lower=raw
        do j=1,len(raw)
            c=iachar(raw(j:j))
            if (c>=65 .and. c<=90) lower(j:j)=achar(c+32)
        end do
    end function to_lower
end module statsmodels_pccf
