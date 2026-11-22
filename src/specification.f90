! SPDX-License-Identifier: MIT
! Further regression specification diagnostics from statsmodels.stats.diagnostic.
! Reference conventions: Python statsmodels 0.14.6.
module statsmodels_specification
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, ols
    use scifort_student_t, only : t_sf
    use scifort_incomplete_beta, only : betainc
    use scifort_incomplete_gamma, only : gammaincc
    implicit none
    private
    integer, parameter :: dp = real64
    public :: specification_test_results, linear_harvey_collier, linear_rainbow
    public :: spec_white, spec_white_fit

    type :: specification_test_results
        !! Test statistic, tail probability, degrees of freedom and diagnostics.
        real(dp) :: statistic = 0.0_dp             !! t, F, or chi-square statistic
        real(dp) :: pvalue = 0.0_dp                !! null reference-distribution tail
        integer :: df = 0                        !! chi-square or t degrees of freedom
        integer :: df_num = 0                    !! numerator F degrees of freedom
        integer :: df_denom = 0                  !! denominator F degrees of freedom
        integer :: status = 1                    !! 0 success; nonzero invalid input or singularity
        character(len=160) :: message = 'Not tested'
    end type specification_test_results

contains

    function linear_harvey_collier(fit, order_by, skip) result(test)
        !! Harvey-Collier t test of zero-mean recursive standardized residuals.
        !! As in Python statsmodels 0.14.6, the t-test starts at observation 4
        !! for skip<=4. For skip>4, statsmodels tests undefined entries
        !! and returns NaNs; here we use the valid out-of-sample residuals.
        type(regression_results), intent(in) :: fit   !! fitted OLS with stored X and residuals
        integer, intent(in), optional :: order_by(:) !! permutation of 1:n, using Fortran 1-based indices
        integer, intent(in), optional :: skip        !! number of initial rows (default number of columns)
        type(specification_test_results) :: test    !! two-sided Student t test
        real(dp), allocatable :: y(:), x(:,:), xtx(:,:), inverse(:,:), rhs(:), beta(:), s(:)
        real(dp), allocatable :: innov(:), tmp(:), v(:)
        real(dp) :: resid, denom, mean_r, sd_r, eps_test
        integer :: n, k, initial, i, j, m, start
        logical :: ok
        test%message = 'Fitted full-rank OLS and at least five observations required'
        if (.not. valid_ols(fit)) return
        n=fit%nobs
        k=size(fit%exog,2)
        if (n <= max(k+2,4)) return
        initial=k
        if (present(skip)) initial=skip
        if (initial < k .or. initial >= n-1) then
            test%message = 'skip must satisfy k <= skip < n-1'
            return
        end if
        call get_ordered(fit,order_by,x,y,ok)
        if (.not. ok) then
            test%message='order_by must be a permutation of Fortran indices 1:n'
            return
        end if
        allocate(xtx(k,k),inverse(k,k),rhs(k),beta(k),s(n),innov(n),tmp(k),v(k))
        xtx=matmul(transpose(x(:initial,:)),x(:initial,:))
        call spd_inverse(xtx,inverse,ok)
        if (.not. ok) then
            test%message='Initial design matrix is singular'
            return
        end if
        rhs=matmul(transpose(x(:initial,:)),y(:initial))
        beta=matmul(inverse,rhs)
        ! First recursively standardized residual is defined at index skip.
        s=0.0_dp
        innov=0.0_dp
        v=matmul(inverse,x(initial,:))
        denom=1.0_dp+dot_product(x(initial,:),v)
        s(initial)=(y(initial)-dot_product(x(initial,:),beta))/sqrt(denom)
        do i=initial+1,n
            resid=y(i)-dot_product(x(i,:),beta)
            tmp=matmul(inverse,x(i,:))
            denom=1.0_dp+dot_product(x(i,:),tmp)
            if (denom <= 0.0_dp .or. .not. ieee_is_finite(denom)) then
                test%message='Recursive covariance update failed'
                return
            end if
            s(i)=resid/sqrt(denom)
            do j=1,k
                inverse(:,j)=inverse(:,j)-tmp(:)*tmp(j)/denom
            end do
            beta=beta+tmp*resid/denom
        end do
        start=4
        if (initial>4) start=initial+1
        m=n-start+1
        if (m < 2) return
        mean_r=sum(s(start:n))/real(m,dp)
        sd_r=sqrt(sum((s(start:n)-mean_r)**2)/real(m-1,dp))
        eps_test=epsilon(1.0_dp)*max(1.0_dp,maxval(abs(s(start:n))))
        if (sd_r <= eps_test) then
            test%message='Recursive residual sample variance is zero'
            return
        end if
        test%statistic=mean_r*sqrt(real(m,dp))/sd_r
        test%df=m-1
        test%pvalue=min(1.0_dp,2.0_dp*t_sf(abs(test%statistic),real(test%df,dp)))
        test%status=0
        test%message='OK'
    end function linear_harvey_collier

    function linear_rainbow(fit,frac,order_by) result(test)
        !! Rainbow F-test comparing the full regression with the central subset.
        !! Observations may be explicitly reordered with order_by (1-based).
        type(regression_results), intent(in) :: fit  !! full-sample fitted OLS
        real(dp), intent(in), optional :: frac       !! fraction in central sample, default 0.5
        integer, intent(in), optional :: order_by(:) !! optional permutation, 1-based
        type(specification_test_results) :: test   !! F statistic and right-tail p-value
        type(regression_results) :: mid
        real(dp), allocatable :: x(:,:), y(:)
        real(dp) :: fraction, q
        integer :: n,k,low0,upp0,nmid
        logical :: ok
        test%message='Fitted full-rank OLS required'
        if (.not. valid_ols(fit)) return
        n=fit%nobs
        k=size(fit%exog,2)
        fraction=0.5_dp
        if (present(frac)) fraction=frac
        if (.not. ieee_is_finite(fraction)) then
            test%message='frac must be finite'
            return
        end if
        if (fraction <= 0.0_dp .or. fraction >= 1.0_dp) then
            test%message='Require 0 < frac < 1'
            return
        end if
        call get_ordered(fit,order_by,x,y,ok)
        if (.not. ok) then
            test%message='order_by must be a permutation of Fortran indices 1:n'
            return
        end if
        low0=ceiling(0.5_dp*(1.0_dp-fraction)*real(n,dp))
        upp0=floor(real(low0,dp)+fraction*real(n,dp))
        nmid=upp0-low0
        if (nmid<=k .or. nmid>=n) then
            test%message='Middle subset must have more rows than regressors and fewer than n'
            return
        end if
        mid=ols(y(low0+1:upp0),x(low0+1:upp0,:))
        if (mid%status/=0 .or. mid%rank/=k) then
            test%message='Middle subset design is rank deficient'
            return
        end if
        if (mid%ssr <= 0.0_dp) then
            test%message='Middle subset has zero residual sum of squares'
            return
        end if
        test%df_num=n-nmid
        test%df_denom=mid%df_resid
        test%statistic=((fit%ssr-mid%ssr)/real(test%df_num,dp)) / &
                        (mid%ssr/real(test%df_denom,dp))
        if (test%statistic < 0.0_dp) then
            ! Slight rounding negatives can arise if both SSR are near zero.
            test%message='Full-sample SSR is below central-subset SSR'
            return
        end if
        q=real(test%df_denom,dp)/(real(test%df_denom,dp)+real(test%df_num,dp)*test%statistic)
        test%pvalue=betainc(0.5_dp*real(test%df_denom,dp), &
                            0.5_dp*real(test%df_num,dp),max(0.0_dp,min(1.0_dp,q)))
        test%status=0
        test%message='OK'
    end function linear_rainbow

    function spec_white(resid,exog) result(test)
        !! White's (1980) two-moment test, not White's N*R^2 heteroskedasticity test.
        !! Reproduces statsmodels 0.14.6's upper-triangle interactions, deletion
        !! of the first interaction term, and unpivoted QR rank screening.
        real(dp), intent(in) :: resid(:)    !! original OLS residuals (n)
        real(dp), intent(in) :: exog(:,:)  !! full OLS design (n,k) with a constant
        type(specification_test_results) :: test !! chi-square statistic, right-tail p-value
        real(dp), allocatable :: cross(:,:), retained(:,:), q(:,:), dev(:,:), &
                                 b(:,:), d(:), weights(:), solution(:), basis(:)
        real(dp) :: v, tol, qnorm, avg, scale, proj
        integer :: n,k,p,c,i,j,r,l
        logical :: has_constant, ok
        test%message='Require finite residuals and design with at least two columns and a constant'
        n=size(resid)
        k=size(exog,2)
        if (n<3 .or. k<2 .or. size(exog,1)/=n) return
        if (.not. all(ieee_is_finite(resid)) .or. .not. all(ieee_is_finite(exog))) return
        has_constant=.false.
        do j=1,k
            if (maxval(exog(:,j))<=minval(exog(:,j))) has_constant=.true.
        end do
        if (.not. has_constant) return
        p=k*(k+1)/2-1
        if (p >= n) then
            test%message='Not enough observations for interaction terms'
            return
        end if
        allocate(cross(n,p),q(n,p),basis(n),retained(n,p))
        c=0
        do i=1,k
            do j=i,k
                ! statsmodels drops the first term regardless of the constant location.
                if (i==1 .and. j==1) cycle
                c=c+1
                cross(:,c)=exog(:,i)*exog(:,j)
            end do
        end do
        if (.not.all(ieee_is_finite(cross))) then
            test%message='Expanded regressors overflowed'
            return
        end if
        ! Modified Gram-Schmidt estimates unpivoted QR diagonal. As in
        ! statsmodels, columns with tiny diagonal magnitude are discarded.
        q=0.0_dp
        r=0
        do j=1,p
            basis=cross(:,j)
            do l=1,r
                proj=dot_product(q(:,l),basis)
                basis=basis-proj*q(:,l)
            end do
            qnorm=sqrt(dot_product(basis,basis))
            avg=sum(cross(:,j))/real(n,dp)
            v=sum((cross(:,j)-avg)**2)/real(n,dp)
            tol=sqrt(1.0e-14_dp+1.0e-13_dp*v)
            if (qnorm < tol) cycle
            r=r+1
            q(:,r)=basis/qnorm
            retained(:,r)=cross(:,j)
        end do
        if (r==0) then
            test%message='No independent interaction columns'
            return
        end if
        allocate(weights(n),dev(n,r),b(r,r),d(r),solution(r))
        weights=resid*resid
        weights=weights-sum(weights)/real(n,dp)
        do j=1,r
            avg=sum(retained(:,j))/real(n,dp)
            dev(:,j)=(retained(:,j)-avg)*weights
            d(j)=dot_product(retained(:,j),weights)
        end do
        b=matmul(transpose(dev),dev)
        call solve_spd(b,d,solution,ok)
        if (.not. ok) then
            test%message='Two-moment covariance matrix is singular'
            return
        end if
        scale=dot_product(d,solution)
        if (scale<0.0_dp .or. .not.ieee_is_finite(scale)) then
            test%message='Two-moment quadratic form is invalid'
            return
        end if
        test%statistic=scale
        test%df=r
        test%pvalue=gammaincc(0.5_dp*real(r,dp),0.5_dp*scale)
        test%status=0
        test%message='OK'
    end function spec_white

    function spec_white_fit(fit) result(test)
        !! Convenience entry point for a stored OLS fit.
        type(regression_results), intent(in) :: fit !! full OLS model
        type(specification_test_results) :: test    !! chi-square test result
        if (.not. valid_ols(fit)) then
            test%message='Need successful full-rank OLS fit'
            return
        end if
        test=spec_white(fit%resid,fit%exog)
    end function spec_white_fit

    logical function valid_ols(fit) result(ok)
        type(regression_results), intent(in) :: fit !! regression results
        ok=.false.
        if (fit%status/=0) return
        if (.not. allocated(fit%exog) .or. .not. allocated(fit%resid) .or. &
            .not. allocated(fit%fittedvalues)) return
        if (fit%nobs<4 .or. size(fit%resid)/=fit%nobs) return
        if (size(fit%fittedvalues)/=fit%nobs .or. size(fit%exog,1)/=fit%nobs) return
        if (fit%rank/=size(fit%exog,2)) return
        if (.not. all(ieee_is_finite(fit%exog))) return
        if (.not. all(ieee_is_finite(fit%resid))) return
        if (.not. all(ieee_is_finite(fit%fittedvalues))) return
        ok=.true.
    end function valid_ols

    subroutine get_ordered(fit,order_by,x,y,ok)
        type(regression_results), intent(in) :: fit  !! OLS fit
        integer, intent(in), optional :: order_by(:) !! 1-based ordered observation indices
        real(dp), allocatable, intent(out) :: x(:,:) !! reordered matrix
        real(dp), allocatable, intent(out) :: y(:)   !! reordered response
        logical, intent(out) :: ok                   !! whether ordering is valid
        integer, allocatable :: order(:)
        integer :: n,i
        n=fit%nobs
        ok=.true.
        allocate(order(n))
        order=[(i,i=1,n)]
        if (present(order_by)) then
            ok=.false.
            if (size(order_by)/=n) return
            if (any(order_by<1) .or. any(order_by>n)) return
            if (size(pack([(i,i=1,n)],[(count(order_by==i)==1,i=1,n)]))/=n) return
            order=order_by
            ok=.true.
        end if
        x=fit%exog(order,:)
        y=fit%resid(order)+fit%fittedvalues(order)
    end subroutine get_ordered

    subroutine spd_inverse(a,inverse,ok)
        !! Compute full inverse of SPD A with Cholesky triangular solves.
        real(dp), intent(in) :: a(:,:)        !! (k,k) positive definite symmetric
        real(dp), intent(out) :: inverse(:,:) !! (k,k) inverse when ok
        logical, intent(out) :: ok            !! factorization status
        real(dp), allocatable :: rhs(:),v(:)
        integer :: k,j
        k=size(a,1)
        allocate(rhs(k),v(k))
        ok=.true.
        do j=1,k
            rhs=0.0_dp
            rhs(j)=1.0_dp
            call solve_spd(a,rhs,v,ok)
            if (.not.ok) return
            inverse(:,j)=v
        end do
        inverse=0.5_dp*(inverse+transpose(inverse))
    end subroutine spd_inverse

    subroutine solve_spd(a,rhs,solution,ok)
        !! Cholesky factor and solve for positive-definite symmetric matrices.
        real(dp), intent(in) :: a(:,:)          !! coefficient matrix (k,k)
        real(dp), intent(in) :: rhs(:)          !! right-hand side (k)
        real(dp), intent(out) :: solution(:)    !! solution, shape (k)
        logical, intent(out) :: ok              !! success flag
        real(dp), allocatable :: l(:,:),z(:)
        real(dp) :: diag, threshold
        integer :: k,i,j
        k=size(rhs)
        ok=.false.
        if (size(a,1)/=k .or. size(a,2)/=k .or. size(solution)/=k) return
        allocate(l(k,k),z(k))
        l=0.0_dp
        threshold=32.0_dp*epsilon(1.0_dp)*maxval(abs(a))
        do i=1,k
            do j=1,i
                diag=a(i,j)-dot_product(l(i,:j-1),l(j,:j-1))
                if (i==j) then
                    if (.not.ieee_is_finite(diag) .or. diag<=threshold) return
                    l(i,j)=sqrt(diag)
                else
                    l(i,j)=diag/l(j,j)
                end if
            end do
        end do
        do i=1,k
            z(i)=(rhs(i)-dot_product(l(i,:i-1),z(:i-1)))/l(i,i)
        end do
        do i=k,1,-1
            solution(i)=(z(i)-dot_product(l(i+1:k,i),solution(i+1:k)))/l(i,i)
        end do
        ok=all(ieee_is_finite(solution))
    end subroutine solve_spd

end module statsmodels_specification
