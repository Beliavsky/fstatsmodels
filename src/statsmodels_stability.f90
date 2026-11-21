! SPDX-License-Identifier: MIT
! Structural stability and RESET specification tests based on
! statsmodels.stats.diagnostic (statsmodels 0.14.6 conventions).
module statsmodels_stability
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, hypothesis_results, ols
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    public :: cusum_results, hansen_results
    public :: breaks_cusumolsresid, breaks_hansen, linear_reset
    public :: recursive_ols_results, recursive_olsresiduals, recursive_olsresiduals_from_data

    ! Both a statsmodels-like fitted-OLS interface and a data-array interface.
    interface recursive_olsresiduals
        module procedure recursive_olsresiduals_fit
        module procedure recursive_olsresiduals_from_data
    end interface recursive_olsresiduals

    type :: recursive_ols_results
        !! Expanding-window recursive OLS and Brown-Durbin-Evans CUSUM arrays.
        !! Arrays are indexed in the supplied observation order (or order_by order).
        real(dp), allocatable :: rresid(:)              !! one-step errors (n)
        real(dp), allocatable :: rparams(:,:)           !! recursively updated beta (n,k)
        real(dp), allocatable :: rypred(:)              !! one-step predictions (n)
        real(dp), allocatable :: rresid_standardized(:) !! unit variance: raw / sqrt(ft*sigma2) (n)
        real(dp), allocatable :: rresid_scaled(:)       !! raw / sqrt(ft); variance sigma2 (n)
        real(dp), allocatable :: rcusum(:)              !! cumulative standardized errors (n-skip+1)
        real(dp), allocatable :: rcusumci(:,:)          !! lower/upper CUSUM bands (2,n-skip)
        real(dp), allocatable :: prediction_variance_ratio(:) !! ft, n; undefined before skip
        real(dp) :: sigma2 = 0.0_dp                    !! sample variance of post-initial scaled errors
        real(dp) :: lamda = 0.0_dp                     !! ridge penalty on initial XtX only
        real(dp) :: alpha = 0.95_dp                    !! confidence for CUSUM band
        integer :: skip = 0                           !! 1-based final initial observation index
        integer :: nobs = 0                           !! number of observations
        integer :: nvars = 0                          !! number of regressors
        integer :: status = 1                         !! 0 success; 1 input; 2 singular; 3 variance; 4 numeric
        character(len=180) :: message = 'Not calculated' !! diagnostics
    end type recursive_ols_results

    type :: cusum_results
        !! OLS residual CUSUM statistic, Kolmogorov survival probability and critical values.
        real(dp) :: statistic=0.0_dp           !! sup |cumulated standardized residuals|
        real(dp) :: pvalue=0.0_dp             !! Brownian-bridge asymptotic p-value
        real(dp) :: critical_values(3)=[1.63_dp,1.36_dp,1.22_dp] !! at 1%,5%,10%
        real(dp) :: significance(3)=[0.01_dp,0.05_dp,0.10_dp]   !! corresponding alpha
        integer :: status=1                  !! 0 on success
        character(len=160) :: message='Not tested' !! status explanation
    end type cusum_results

    type :: hansen_results
        !! Hansen (1992) model stability statistic; critical thresholds from statsmodels.
        real(dp) :: statistic=0.0_dp              !! trace(F^-1 S)
        integer :: nvars_critical(4)=[2,6,15,19] !! critical table nvar breakpoints
        real(dp) :: critical_values(4)=[1.01_dp,1.9_dp,3.75_dp,4.52_dp] !! 95% thresholds
        integer :: status=1                      !! 0 on success
        character(len=160) :: message='Not tested' !! status explanation
    end type hansen_results
contains
    function recursive_olsresiduals_fit(fit,skip,lamda,alpha,order_by) result(res)
        !! statsmodels.stats.diagnostic.recursive_olsresiduals(OLSResults) equivalent.
        !! The fitted full-sample y is recovered as fittedvalues + resid; the
        !! recursive parameter updates are calculated anew in observation order.
        type(regression_results), intent(in) :: fit   !! fitted OLS results with stored X and residuals
        integer, intent(in), optional :: skip       !! size of initial OLS window (default number of columns)
        real(dp), intent(in), optional :: lamda      !! nonnegative initial ridge penalty, default zero
        real(dp), intent(in), optional :: alpha      !! confidence 0.90/0.95/0.99, default 0.95
        integer, intent(in), optional :: order_by(:) !! 1-based permutation of observations
        type(recursive_ols_results) :: res          !! recursive coefficients/errors/CUSUM
        real(dp), allocatable :: y(:)
        res%message='Require successful OLS with retained X, residuals and fitted values'
        if (fit%status/=0) return
        if (.not.allocated(fit%exog)) return
        if (.not.allocated(fit%fittedvalues)) return
        if (.not.allocated(fit%resid)) return
        if (size(fit%fittedvalues)/=fit%nobs) return
        if (size(fit%resid)/=fit%nobs) return
        if (size(fit%exog,1)/=fit%nobs) return
        y=fit%fittedvalues+fit%resid
        res=recursive_olsresiduals_from_data(y,fit%exog,skip,lamda,alpha,order_by)
    end function recursive_olsresiduals_fit

    function recursive_olsresiduals_from_data(y,x,skip,lamda,alpha,order_by) result(res)
        !! Sherman-Morrison updates for recursive least squares, matching
        !! statsmodels 0.14.6 (post-initial sample variance uses ddof=1).
        !! The first skip-1 entries of observation-wise outputs are NaN.
        real(dp), intent(in) :: y(:)                !! original dependent observations (n)
        real(dp), intent(in) :: x(:,:)              !! design matrix (n,k), intercept if desired
        integer, intent(in), optional :: skip       !! initial OLS window (default k; k<=skip<=n-2)
        real(dp), intent(in), optional :: lamda      !! ridge penalty on initial normal matrix
        real(dp), intent(in), optional :: alpha      !! CUSUM band confidence: .90, .95, .99
        integer, intent(in), optional :: order_by(:) !! optional one-based row permutation, length n
        type(recursive_ols_results) :: res          !! diagnostics and complete recursive arrays
        real(dp), allocatable :: xx(:,:), yy(:), xtx(:,:), inv(:,:), eye(:,:), &
            xty(:), beta(:), tmp(:), scaled_post(:)
        real(dp) :: mean_post, resid_i, ft, pred_i, cumul, a, b, nan
        integer :: n,k,m,i,j,info,ni
        logical, allocatable :: seen(:)

        n=size(y)
        k=size(x,2)
        res%nobs=n
        res%nvars=k
        m=k
        if (present(skip)) m=skip
        res%skip=m
        if (present(lamda)) res%lamda=lamda
        if (present(alpha)) res%alpha=alpha
        res%message='Require finite y and X with n>=k+2, k>=1 and k<=skip<=n-2'
        if (k<1 .or. n<k+2 .or. size(x,1)/=n) return
        if (m<k .or. m>n-2) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        res%message='lamda must be finite and nonnegative'
        if (.not.ieee_is_finite(res%lamda)) return
        if (res%lamda<0.0_dp) return
        res%message='alpha must equal 0.90, 0.95 or 0.99'
        a=0.0_dp
        if (res%alpha==0.90_dp) a=0.850_dp
        if (res%alpha==0.95_dp) a=0.948_dp
        if (res%alpha==0.99_dp) a=1.143_dp
        if (a==0.0_dp) return
        res%message='order_by must be a 1-based permutation of length n'
        allocate(xx(n,k),yy(n))
        if (present(order_by)) then
            if (size(order_by)/=n) return
            allocate(seen(n))
            seen=.false.
            do i=1,n
                j=order_by(i)
                if (j<1 .or. j>n) return
                if (seen(j)) return
                seen(j)=.true.
                xx(i,:)=x(j,:)
                yy(i)=y(j)
            end do
        else
            xx=x
            yy=y
        end if
        allocate(xtx(k,k),eye(k,k),xty(k),beta(k),tmp(k))
        xtx=matmul(transpose(xx(:m,:)),xx(:m,:))
        eye=0.0_dp
        do i=1,k
            eye(i,i)=1.0_dp
        end do
        res%message='Initial design is rank deficient or numerically singular'
        call solve_square(xtx,eye,inv,info)
        if (info/=0) then
            res%status=2
            return
        end if
        if (res%lamda>0.0_dp) then
            do i=1,k
                xtx(i,i)=xtx(i,i)+res%lamda
            end do
            call solve_square(xtx,eye,inv,info)
            if (info/=0) then
                res%status=2
                return
            end if
        end if
        xty=matmul(transpose(xx(:m,:)),yy(:m))
        beta=matmul(inv,xty)
        res%message='Nonfinite initial coefficients or inverse'
        if (.not.all(ieee_is_finite(inv)) .or. .not.all(ieee_is_finite(beta))) then
            res%status=4
            return
        end if
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(res%rresid(n),res%rparams(n,k),res%rypred(n), &
            res%rresid_scaled(n),res%rresid_standardized(n), &
            res%prediction_variance_ratio(n),res%rcusum(n-m+1),res%rcusumci(2,n-m))
        res%rresid=nan
        res%rparams=nan
        res%rypred=nan
        res%rresid_scaled=nan
        res%rresid_standardized=nan
        res%prediction_variance_ratio=nan
        res%rparams(m,:)=beta
        res%rypred(m)=dot_product(xx(m,:),beta)
        res%rresid(m)=yy(m)-res%rypred(m)
        tmp=matmul(inv,xx(m,:))
        res%prediction_variance_ratio(m)=1.0_dp+dot_product(xx(m,:),tmp)
        do i=m+1,n
            pred_i=dot_product(xx(i,:),beta)
            resid_i=yy(i)-pred_i
            tmp=matmul(inv,xx(i,:))
            ft=1.0_dp+dot_product(xx(i,:),tmp)
            res%message='Nonpositive or nonfinite recursive prediction variance'
            if (.not.ieee_is_finite(ft)) then
                res%status=4
                return
            end if
            if (ft<=0.0_dp) then
                res%status=4
                return
            end if
            do j=1,k
                inv(:,j)=inv(:,j)-tmp*tmp(j)/ft
            end do
            beta=beta+tmp*(resid_i/ft)
            res%rypred(i)=pred_i
            res%rresid(i)=resid_i
            res%rparams(i,:)=beta
            res%prediction_variance_ratio(i)=ft
        end do
        res%message='Nonfinite recursive estimates'
        if (.not.all(ieee_is_finite(res%rparams(m:,:)))) then
            res%status=4
            return
        end if
        if (.not.all(ieee_is_finite(res%rresid(m:)))) then
            res%status=4
            return
        end if
        if (.not.all(ieee_is_finite(res%prediction_variance_ratio(m:)))) then
            res%status=4
            return
        end if
        res%rresid_scaled(m:)=res%rresid(m:)/sqrt(res%prediction_variance_ratio(m:))
        scaled_post=res%rresid_scaled(m+1:)
        ni=n-m
        mean_post=sum(scaled_post)/real(ni,dp)
        res%sigma2=sum((scaled_post-mean_post)**2)/real(ni-1,dp)
        res%message='Post-initial residual variance must be positive and finite'
        if (.not.ieee_is_finite(res%sigma2)) then
            res%status=3
            return
        end if
        if (res%sigma2<=0.0_dp) then
            res%status=3
            return
        end if
        res%rresid_standardized(m:)=res%rresid_scaled(m:)/sqrt(res%sigma2)
        cumul=0.0_dp
        do i=m,n
            cumul=cumul+res%rresid_standardized(i)
            res%rcusum(i-m+1)=cumul
        end do
        do i=1,ni
            b=a*sqrt(real(ni,dp))+2.0_dp*a*real(i-1,dp)/sqrt(real(ni,dp))
            res%rcusumci(:,i)=[-b,b]
        end do
        res%message='Nonfinite standardized residuals or CUSUM'
        if (.not.all(ieee_is_finite(res%rcusum))) then
            res%status=4
            return
        end if
        res%status=0
        res%message='OK'
    end function recursive_olsresiduals_from_data

    function breaks_cusumolsresid(resid,ddof) result(test)
        !! Equivalent to Python breaks_cusumolsresid; input is OLS residuals.
        real(dp), intent(in) :: resid(:)     !! residuals in time order, length n
        integer, intent(in), optional :: ddof !! regression parameter count, default 0
        type(cusum_results) :: test         !! supremum, p-value, critical values
        integer :: n,k,i
        real(dp) :: cumulative,ss
        n=size(resid)
        k=0
        if (present(ddof)) k=ddof
        test%message='Require nonempty finite residuals and 0 <= ddof < n'
        if (n<2 .or. k<0 .or. k>=n) return
        if (.not.all(ieee_is_finite(resid))) return
        ss=sum(resid**2)
        test%message='Residual sum of squares must be positive and finite'
        if (.not.ieee_is_finite(ss) .or. ss<=0.0_dp) return
        ss=ss*real(n,dp)/real(n-k,dp)
        cumulative=0.0_dp
        do i=1,n
            cumulative=cumulative+resid(i)
            test%statistic=max(test%statistic,abs(cumulative))
        end do
        test%statistic=test%statistic/sqrt(ss)
        test%pvalue=kolmogorov_sf(test%statistic)
        test%status=0
        test%message='OK'
    end function breaks_cusumolsresid

    function breaks_hansen(fit) result(test)
        !! Hansen parameter-stability statistic for fitted unweighted OLS.
        !! Replicates statsmodels: ft=[x_t*e_t, e_t**2-mean(e**2)].
        type(regression_results), intent(in) :: fit !! fitted OLS with retained X and residuals
        type(hansen_results) :: test                 !! statistic, critical-value table, status
        real(dp), allocatable :: ft(:),score(:),f(:,:),s(:,:),solution(:,:)
        real(dp) :: mean_sq
        integer :: n,k,j,t
        test%message='Require successful OLS with finite full-rank design'
        if (fit%status/=0) return
        if (.not.allocated(fit%resid) .or. .not.allocated(fit%exog)) return
        n=size(fit%resid)
        k=size(fit%exog,2)
        if (n<k+3 .or. size(fit%exog,1)/=n .or. fit%rank/=k) return
        if (.not.all(ieee_is_finite(fit%resid)) .or. .not.all(ieee_is_finite(fit%exog))) return
        if (sum(fit%resid**2)<=0.0_dp) return
        allocate(ft(k+1),score(k+1),f(k+1,k+1),s(k+1,k+1))
        mean_sq=sum(fit%resid**2)/real(n,dp)
        f=0.0_dp
        s=0.0_dp
        score=0.0_dp
        do t=1,n
            ft(:k)=fit%exog(t,:)*fit%resid(t)
            ft(k+1)=fit%resid(t)**2-mean_sq
            score=score+ft
            do j=1,k+1
                f(:,j)=f(:,j)+ft*ft(j)
                s(:,j)=s(:,j)+score*score(j)
            end do
        end do
        f=real(n,dp)*f
        call solve_square(f,s,solution,test%status)
        if (test%status/=0) then
            test%message='Hansen score cross-product matrix is singular'
            return
        end if
        test%statistic=0.0_dp
        do j=1,k+1
            test%statistic=test%statistic+solution(j,j)
        end do
        test%message='OK'
    end function breaks_hansen

    function linear_reset(fit,power,test_type,use_f,cov_type,powers) result(test)
        !! Ramsey RESET Wald test on original fit, with augmentation 'fitted',
        !! 'exog' or 'princomp', matching statsmodels 0.14.6 conventions.
        type(regression_results), intent(in) :: fit !! initial OLS fit, with X and fittedvalues
        integer, intent(in), optional :: power     !! powers 2..power, default 3
        character(len=*), intent(in), optional :: test_type !! fitted/exog/princomp
        logical, intent(in), optional :: use_f     !! use F rather than chi-square, default F
        character(len=*), intent(in), optional :: cov_type !! nonrobust, HC0..HC3
        integer, intent(in), optional :: powers(:) !! explicit distinct powers >=2
        type(hypothesis_results) :: test           !! statistic, pvalue, degrees of freedom
        type(regression_results) :: augfit
        real(dp), allocatable :: source(:,:), xx(:,:), y(:), restrict(:,:), principal(:)
        integer, allocatable :: expo(:)
        integer :: n,k,ns,np,j,idx,powmax,col
        character(len=16) :: mode,ct
        logical :: ftest,binary
        test%message='Require successful OLS with full-rank design and nonconstant predictor'
        if (fit%status/=0) return
        if (.not.allocated(fit%exog) .or. .not.allocated(fit%fittedvalues) .or. &
            .not.allocated(fit%resid)) return
        n=size(fit%resid)
        k=size(fit%exog,2)
        if (n<=k+1 .or. k<1 .or. fit%rank/=k) return
        if (size(fit%exog,1)/=n .or. size(fit%fittedvalues)/=n) return
        if (.not.all(ieee_is_finite(fit%exog)) .or. .not.all(ieee_is_finite(fit%resid))) return
        if (fit%k_constant==1 .and. k==1) return
        powmax=3
        if (present(power)) powmax=power
        if (present(powers)) then
            expo=powers
        else
            if (powmax<2) then
                test%message='power must be >=2'
                return
            end if
            expo=[(j,j=2,powmax)]
        end if
        test%message='Powers must be distinct integers >=2'
        if (size(expo)<1 .or. any(expo<2)) return
        do j=1,size(expo)
            if (count(expo==expo(j))>1) return
        end do
        mode='fitted'
        if (present(test_type)) mode=test_type
        select case(trim(mode))
        case('fitted')
            allocate(source(n,1))
            source(:,1)=fit%fittedvalues
        case('exog')
            ns=0
            do j=1,k
                binary=all(fit%exog(:,j)==minval(fit%exog(:,j)) .or. &
                    fit%exog(:,j)==maxval(fit%exog(:,j)))
                if (.not.binary) ns=ns+1
            end do
            if (ns==0) then
                test%message='exog contains only binary or constant predictors'
                return
            end if
            allocate(source(n,ns))
            col=0
            do j=1,k
                binary=all(fit%exog(:,j)==minval(fit%exog(:,j)) .or. &
                    fit%exog(:,j)==maxval(fit%exog(:,j)))
                if (binary) cycle
                col=col+1
                source(:,col)=fit%exog(:,j)
            end do
        case('princomp')
            ! Principal component of X, dropping constant and normalizing only
            ! if a constant is included. The factor scale does not alter RESET.
            call principal_score(fit%exog,fit%k_constant==1,principal,idx)
            if (idx/=0) then
                test%message='Principal component calculation failed'
                return
            end if
            allocate(source(n,1))
            source(:,1)=principal
        case default
            test%message='Unknown test_type; use fitted, exog or princomp'
            return
        end select
        ns=size(source,2)
        np=size(expo)*ns
        test%message='Too few observations for requested RESET powers'
        if (n<=k+np) return
        allocate(xx(n,k+np),restrict(np,k+np))
        xx(:,:k)=fit%exog
        col=k
        do j=1,size(expo)
            do idx=1,ns
                col=col+1
                xx(:,col)=source(:,idx)**expo(j)
            end do
        end do
        test%message='Powers overflowed or include nonfinite values'
        if (.not.all(ieee_is_finite(xx))) return
        y=fit%resid+fit%fittedvalues
        ct='nonrobust'
        if (present(cov_type)) ct=cov_type
        if (.not.(ct=='nonrobust' .or. ct=='HC0' .or. ct=='HC1' .or. &
            ct=='HC2' .or. ct=='HC3')) then
            test%message='cov_type must be nonrobust or HC0/HC1/HC2/HC3'
            return
        end if
        augfit=ols(y,xx,cov_type=ct)
        test%message='Augmented OLS failed or design is rank deficient'
        if (augfit%status/=0 .or. augfit%rank/=k+np) return
        restrict=0.0_dp
        do j=1,np
            restrict(j,k+j)=1.0_dp
        end do
        ftest=.false.
        if (present(use_f)) ftest=use_f
        if (ftest) then
            test=augfit%f_test(restrict)
        else
            test=augfit%wald_test(restrict)
        end if
    end function linear_reset

    pure real(dp) function kolmogorov_sf(x) result(p)
        !! Survival function for sup |Brownian bridge|, using both theta expansions.
        real(dp), intent(in) :: x !! nonnegative argument
        real(dp) :: summation,term
        integer :: i
        if (x<=0.0_dp) then
            p=1.0_dp
        else if (x<0.82_dp) then
            summation=0.0_dp
            do i=1,1000
                term=exp(-pi*pi*real(2*i-1,dp)**2/(8.0_dp*x*x))
                summation=summation+term
                if (term<2.0e-16_dp) exit
            end do
            p=1.0_dp-sqrt(2.0_dp*pi)/x*summation
        else
            summation=0.0_dp
            do i=1,1000
                term=2.0_dp*exp(-2.0_dp*real(i,dp)**2*x*x)
                if (mod(i,2)==0) term=-term
                summation=summation+term
                if (abs(term)<2.0e-16_dp) exit
            end do
            p=summation
        end if
        p=max(0.0_dp,min(1.0_dp,p))
    end function kolmogorov_sf

    subroutine solve_square(a,b,x,status)
        !! Pivoted Gauss-Jordan solve A X = B, rejecting ill-conditioned pivots.
        real(dp), intent(in) :: a(:,:) !! square matrix (m,m)
        real(dp), intent(in) :: b(:,:) !! right sides (m,r)
        real(dp), allocatable, intent(out) :: x(:,:) !! solution (m,r), allocated on success
        integer, intent(out) :: status !! 0 success, nonzero singular
        real(dp), allocatable :: work(:,:),rhs(:,:),row(:),swaprow(:)
        real(dp) :: piv,scale,lambda
        integer :: m,nr,i,j,imax
        status=1
        m=size(a,1)
        nr=size(b,2)
        if (size(a,2)/=m .or. size(b,1)/=m .or. m<1) return
        if (.not.all(ieee_is_finite(a)) .or. .not.all(ieee_is_finite(b))) return
        work=a
        rhs=b
        scale=maxval(abs(work))
        if (scale<=0.0_dp) return
        allocate(row(m),swaprow(nr))
        do i=1,m
            imax=i-1+maxloc(abs(work(i:m,i)),dim=1)
            piv=work(imax,i)
            if (abs(piv)<1.0e-12_dp*scale) return
            if (imax/=i) then
                row=work(i,:)
                work(i,:)=work(imax,:)
                work(imax,:)=row
                swaprow=rhs(i,:)
                rhs(i,:)=rhs(imax,:)
                rhs(imax,:)=swaprow
            end if
            piv=work(i,i)
            work(i,:)=work(i,:)/piv
            rhs(i,:)=rhs(i,:)/piv
            do j=1,m
                if (j==i) cycle
                lambda=work(j,i)
                work(j,:)=work(j,:)-lambda*work(i,:)
                rhs(j,:)=rhs(j,:)-lambda*rhs(i,:)
            end do
        end do
        x=rhs
        status=0
    end subroutine solve_square

    subroutine principal_score(x,normalize,score,status)
        !! Statsmodels' NIPALS first-component algorithm (tol=5e-8).
        real(dp), intent(in) :: x(:,:)             !! original regression design (n,k)
        logical, intent(in) :: normalize           !! standardized inputs when intercept present
        real(dp), allocatable, intent(out) :: score(:) !! first principal component scores
        integer, intent(out) :: status             !! zero success
        real(dp), allocatable :: z(:,:),v(:),factor(:),next_factor(:)
        real(dp) :: mu,sigma,var,max_var,diff,scale
        integer :: n,k,j,l,i,ncols,start_col
        status=1
        n=size(x,1)
        k=size(x,2)
        ncols=0
        do j=1,k
            if (maxval(x(:,j))>minval(x(:,j))) ncols=ncols+1
        end do
        if (ncols<1) return
        allocate(z(n,ncols),v(ncols),factor(n),next_factor(n))
        l=0
        do j=1,k
            if (maxval(x(:,j))<=minval(x(:,j))) cycle
            l=l+1
            z(:,l)=x(:,j)
            if (normalize) then
                mu=sum(z(:,l))/real(n,dp)
                z(:,l)=z(:,l)-mu
                sigma=sqrt(sum(z(:,l)**2)/real(n,dp))
                if (sigma<=0.0_dp) return
                z(:,l)=z(:,l)/sigma
            end if
        end do
        ! Python np.argmax(x.var(0)) uses the first largest-variance column.
        start_col=1
        max_var=-1.0_dp
        do j=1,ncols
            mu=sum(z(:,j))/real(n,dp)
            var=sum((z(:,j)-mu)**2)/real(n,dp)
            if (var>max_var) then
                max_var=var
                start_col=j
            end if
        end do
        factor=z(:,start_col)
        do i=1,1000
            v=matmul(transpose(z),factor)/dot_product(factor,factor)
            scale=sqrt(dot_product(v,v))
            if (scale<=0.0_dp) return
            v=v/scale
            next_factor=matmul(z,v)
            scale=sqrt(dot_product(next_factor,next_factor))
            if (scale<=0.0_dp) return
            diff=sqrt(sum((next_factor-factor)**2))/scale
            factor=next_factor
            if (diff<=5.0e-8_dp) exit
        end do
        score=factor
        status=0
    end subroutine principal_score
end module statsmodels_stability
