! SPDX-License-Identifier: MIT
! Independent Fortran implementation of statsmodels.multivariate.cancorr.
! Scores use the same normalization as statsmodels: sum(score**2)=1.
! The algorithms use intrinsic MATMUL and a Jacobi symmetric eigensolver;
! the portable package does not require LAPACK or BLAS.
module statsmodels_cancorr
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    public :: canonical_correlation_fit, cancorr_fit
    public :: canonical_correlation_results, canonical_correlation_test_results
    public :: canonical_correlation_tests

    type :: canonical_correlation_test_results
        !! Sequential Wilks-lambda F tests (one row per canonical correlation).
        real(dp), allocatable :: cancorr(:)       !! Canonical correlation for each step
        real(dp), allocatable :: wilks_lambda(:)  !! Product of 1-rho**2, steps i..k
        real(dp), allocatable :: num_df(:)        !! Rao approximation numerator DF
        real(dp), allocatable :: den_df(:)        !! Rao approximation denominator DF
        real(dp), allocatable :: f_value(:)       !! Approximate F statistic
        real(dp), allocatable :: pvalue(:)        !! Upper-tail F probability
        !! Omnibus tests: 1 Wilks; 2 Pillai; 3 Hotelling-Lawley; 4 Roy.
        real(dp) :: mv_value(4) = 0.0_dp
        real(dp) :: mv_num_df(4) = 0.0_dp
        real(dp) :: mv_den_df(4) = 0.0_dp
        real(dp) :: mv_f_value(4) = 0.0_dp
        real(dp) :: mv_pvalue(4) = 1.0_dp
        integer :: status = 1           !! 0 success; 1 bad model; 2 undefined test DF
        character(len=180) :: message = 'Not calculated'
    end type canonical_correlation_test_results

    type :: canonical_correlation_results
        real(dp), allocatable :: cancorr(:)       !! Decreasing canonical correlations, k
        real(dp), allocatable :: x_cancoef(:,:)   !! Exog coefficients, px by k
        real(dp), allocatable :: y_cancoef(:,:)   !! Endog coefficients, py by k
        real(dp), allocatable :: x_scores(:,:)    !! Centered exog scores, n by k
        real(dp), allocatable :: y_scores(:,:)    !! Centered endog scores, n by k
        real(dp), allocatable :: x_mean(:)        !! Centering mean for exog, px
        real(dp), allocatable :: y_mean(:)        !! Centering mean for endog, py
        integer :: nobs = 0
        integer :: n_exog = 0
        integer :: n_endog = 0
        integer :: status = 1  !! 0 success; 1 invalid input; 2 collinear; 3 eigensolver
        character(len=180) :: message = 'Not fitted'
    contains
        procedure :: corr_test => result_correlation_tests
    end type canonical_correlation_results

    interface cancorr_fit
        module procedure canonical_correlation_fit
    end interface

contains

    function canonical_correlation_fit(endog,exog,tolerance) result(out)
        !! Canonical correlation by whitening centered X/Y and SVD of the cross-Gram.
        !! In contrast to sample covariance normalization, each score has norm 1.
        real(dp), intent(in) :: endog(:,:)  !! response observations, (n,py)
        real(dp), intent(in) :: exog(:,:)   !! explanatory observations, (n,px)
        real(dp), optional, intent(in) :: tolerance !! absolute singular-value cutoff, default 1e-8
        type(canonical_correlation_results) :: out
        real(dp), allocatable :: xc(:,:), yc(:,:), gx(:,:), gy(:,:), cx(:,:)
        real(dp), allocatable :: evx(:), evy(:), ux(:,:), uy(:,:), wx(:,:), wy(:,:)
        real(dp), allocatable :: cross(:,:), sm(:,:), vec(:,:), eig(:)
        real(dp), allocatable :: u(:,:), v(:,:), temp(:,:)
        real(dp) :: tol, rho
        integer :: n, px, py, k, j
        logical :: ok

        n = size(exog,1)
        px = size(exog,2)
        py = size(endog,2)
        if (n /= size(endog,1) .or. n < 3 .or. px < 1 .or. py < 1) then
            out%message = 'Endog and exog must have equal rows and positive column counts'
            return
        end if
        if (n <= max(px,py)) then
            out%message = 'Sample size must exceed each column count'
            return
        end if
        if (.not. all(ieee_is_finite(exog)) .or. .not. all(ieee_is_finite(endog))) then
            out%message = 'All observations must be finite'
            return
        end if
        tol = 1.0e-8_dp
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol) .or. tol < 0.0_dp) then
            out%message = 'Singular-value tolerance must be finite and nonnegative'
            return
        end if
        out%nobs = n
        out%n_exog = px
        out%n_endog = py
        k = min(px,py)
        allocate(out%x_mean(px),out%y_mean(py),xc(n,px),yc(n,py))
        do j = 1,px
            out%x_mean(j) = sum(exog(:,j))/real(n,dp)
            xc(:,j) = exog(:,j) - out%x_mean(j)
        end do
        do j = 1,py
            out%y_mean(j) = sum(endog(:,j))/real(n,dp)
            yc(:,j) = endog(:,j) - out%y_mean(j)
        end do
        gx = matmul(transpose(xc),xc)
        gy = matmul(transpose(yc),yc)
        call symmetric_eigen(gx,evx,ux,ok)
        if (.not. ok) then
            out%status = 3
            out%message = 'Exog symmetric eigensolver failed'
            return
        end if
        if (any(evx <= max(tol*tol,0.0_dp))) then
            out%status = 2
            out%message = 'Exog has collinear columns at the specified tolerance'
            return
        end if
        call symmetric_eigen(gy,evy,uy,ok)
        if (.not. ok) then
            out%status = 3
            out%message = 'Endog symmetric eigensolver failed'
            return
        end if
        if (any(evy <= max(tol*tol,0.0_dp))) then
            out%status = 2
            out%message = 'Endog has collinear columns at the specified tolerance'
            return
        end if
        ! Symmetric inverse square roots produce orthonormal score bases.
        allocate(wx(px,px),wy(py,py),temp(px,px))
        temp = ux
        do j = 1,px
            temp(:,j) = temp(:,j)/sqrt(evx(j))
        end do
        wx = matmul(temp,transpose(ux))
        deallocate(temp)
        allocate(temp(py,py))
        temp = uy
        do j = 1,py
            temp(:,j) = temp(:,j)/sqrt(evy(j))
        end do
        wy = matmul(temp,transpose(uy))
        cx = matmul(transpose(xc),yc)
        cross = matmul(matmul(wx,cx),wy)
        allocate(u(px,k),v(py,k),out%cancorr(k))
        if (px <= py) then
            sm = matmul(cross,transpose(cross))
            call symmetric_eigen(sm,eig,vec,ok)
            if (.not. ok) then
                out%status = 3
                out%message = 'Canonical eigensolver did not converge'
                return
            end if
            u = vec(:,1:k)
            do j = 1,k
                rho = sqrt(max(0.0_dp,eig(j)))
                out%cancorr(j) = min(1.0_dp,rho)
                if (rho > 1.0e-12_dp) then
                    v(:,j) = matmul(transpose(cross),u(:,j))/rho
                else
                    v(:,j) = 0.0_dp
                end if
            end do
            call complete_orthogonal(v,ok)
        else
            sm = matmul(transpose(cross),cross)
            call symmetric_eigen(sm,eig,vec,ok)
            if (.not. ok) then
                out%status = 3
                out%message = 'Canonical eigensolver did not converge'
                return
            end if
            v = vec(:,1:k)
            do j = 1,k
                rho = sqrt(max(0.0_dp,eig(j)))
                out%cancorr(j) = min(1.0_dp,rho)
                if (rho > 1.0e-12_dp) then
                    u(:,j) = matmul(cross,v(:,j))/rho
                else
                    u(:,j) = 0.0_dp
                end if
            end do
            call complete_orthogonal(u,ok)
        end if
        if (.not. ok) then
            out%status = 3
            out%message = 'Unable to orthonormalize canonical directions'
            return
        end if
        out%x_cancoef = matmul(wx,u)
        out%y_cancoef = matmul(wy,v)
        out%x_scores = matmul(xc,out%x_cancoef)
        out%y_scores = matmul(yc,out%y_cancoef)
        ! Correct roundoff in correlations using the actual score products.
        ! SVD has arbitrary sign; choose positive cross-correlations.
        do j = 1,k
            if (dot_product(out%x_scores(:,j),out%y_scores(:,j)) < 0.0_dp) then
                out%y_cancoef(:,j) = -out%y_cancoef(:,j)
                out%y_scores(:,j) = -out%y_scores(:,j)
            end if
        end do
        out%status = 0
        out%message = 'OK'
    end function canonical_correlation_fit

    function result_correlation_tests(this) result(out)
        class(canonical_correlation_results), intent(in) :: this !! fitted model
        type(canonical_correlation_test_results) :: out
        out = canonical_correlation_tests(this)
    end function result_correlation_tests

    function canonical_correlation_tests(model) result(out)
        !! Sequential Rao-F and Wilks/Pillai/Hotelling-Lawley/Roy omnibus tests.
        type(canonical_correlation_results), intent(in) :: model !! CCA fit
        type(canonical_correlation_test_results) :: out
        integer :: k, i, p, q, s, n, p0, q0
        real(dp) :: prod, r, u, t, df1, df2, lmd, f, v, m, nn, b, c, h, sigma
        real(dp) :: eig, dfres, tol
        if (model%status /= 0 .or. .not. allocated(model%cancorr)) then
            out%message = 'Canonical correlation model is not fitted'
            return
        end if
        k = size(model%cancorr)
        n = model%nobs
        p0 = model%n_endog
        q0 = model%n_exog
        allocate(out%cancorr(k),out%wilks_lambda(k),out%num_df(k), &
            out%den_df(k),out%f_value(k),out%pvalue(k))
        out%cancorr = model%cancorr
        prod = 1.0_dp
        do i = k,1,-1
            prod = prod * max(0.0_dp,1.0_dp-model%cancorr(i)**2)
            p = p0 - i + 1
            q = q0 - i + 1
            r = real(n-p0-1,dp) - real(p-q+1,dp)/2.0_dp
            u = (real(p*q,dp)-2.0_dp)/4.0_dp
            df1 = real(p*q,dp)
            t = rao_power(p,q)
            df2 = r*t - 2.0_dp*u
            lmd = prod**(1.0_dp/t)
            f = ratio_f(lmd,df1,df2)
            out%wilks_lambda(i) = prod
            out%num_df(i) = df1
            out%den_df(i) = df2
            out%f_value(i) = f
            out%pvalue(i) = f_survival(f,df1,df2)
        end do
        ! Multivariate tests, matching statsmodels.multivariate.multivariate_ols.
        ! The reference omits squared canonical correlations <= 1e-8 here.
        p = p0
        q = q0
        s = min(p,q)
        dfres = real(n-q-1,dp)
        m = real(abs(p-q)-1,dp)/2.0_dp
        nn = (dfres-real(p+1,dp))/2.0_dp
        tol = 1.0e-8_dp
        prod = 1.0_dp
        v = 0.0_dp
        h = 0.0_dp
        sigma = 0.0_dp
        do i = 1,k
            eig = model%cancorr(i)**2
            if (eig <= tol) cycle
            prod = prod * max(0.0_dp,1.0_dp-eig)
            v = v + eig
            if (eig >= 1.0_dp) then
                h = huge(1.0_dp)
                sigma = huge(1.0_dp)
            else
                if (h < huge(1.0_dp)/2.0_dp) h = h + eig/(1.0_dp-eig)
                sigma = max(sigma,eig/(1.0_dp-eig))
            end if
        end do
        out%mv_value = [prod,v,h,sigma]
        r = dfres - real(p-q+1,dp)/2.0_dp
        u = (real(p*q,dp)-2.0_dp)/4.0_dp
        t = rao_power(p,q)
        df1 = real(p*q,dp)
        df2 = r*t - 2.0_dp*u
        lmd = prod**(1.0_dp/t)
        f = ratio_f(lmd,df1,df2)
        call set_multivariate(out,1,df1,df2,f)
        df1 = real(s,dp)*(2.0_dp*m+real(s+1,dp))
        df2 = real(s,dp)*(2.0_dp*nn+real(s+1,dp))
        if (v >= real(s,dp)) then
            f = huge(1.0_dp)
        else
            f = df2/df1*v/(real(s,dp)-v)
        end if
        call set_multivariate(out,2,df1,df2,f)
        if (nn > 0.0_dp) then
            if (abs(nn-1.0_dp) < epsilon(1.0_dp)) then
                ! The reference is undefined at n=1 in its auxiliary formula.
                out%message = 'Hotelling-Lawley denominator is undefined'
                out%status = 2
                return
            end if
            b = (real(p,dp)+2.0_dp*nn)*(real(q,dp)+2.0_dp*nn) / &
                (2.0_dp*(2.0_dp*nn+1.0_dp)*(nn-1.0_dp))
            df1 = real(p*q,dp)
            df2 = 4.0_dp+(real(p*q+2,dp))/(b-1.0_dp)
            c = (df2-2.0_dp)/(2.0_dp*nn)
            f = df2/df1*h/c
        else
            df1 = real(s,dp)*(2.0_dp*m+real(s+1,dp))
            df2 = real(s,dp)*(real(s,dp)*nn+1.0_dp)
            f = df2/df1/real(s,dp)*h
        end if
        call set_multivariate(out,3,df1,df2,f)
        df1 = real(max(p,q),dp)
        df2 = dfres-df1+real(q,dp)
        f = df2/df1*sigma
        call set_multivariate(out,4,df1,df2,f)
        if (minval(out%den_df)<=0.0_dp .or. minval(out%mv_den_df)<=0.0_dp) then
            out%status = 2
            out%message = 'Sample size too small for valid F test degrees of freedom'
            return
        end if
        out%status = 0
        out%message = 'OK'
    end function canonical_correlation_tests

    subroutine set_multivariate(out,i,df1,df2,f)
        type(canonical_correlation_test_results), intent(inout) :: out !! tests
        integer, intent(in) :: i             !! omnibus row, 1..4
        real(dp), intent(in) :: df1          !! numerator DF
        real(dp), intent(in) :: df2          !! denominator DF
        real(dp), intent(in) :: f            !! approximate F value
        out%mv_num_df(i) = df1
        out%mv_den_df(i) = df2
        out%mv_f_value(i) = f
        out%mv_pvalue(i) = f_survival(f,df1,df2)
    end subroutine set_multivariate

    pure real(dp) function rao_power(p,q) result(t)
        integer, intent(in) :: p      !! response dimension remaining
        integer, intent(in) :: q      !! exog dimension remaining
        real(dp) :: pp,qq
        pp = real(p,dp)
        qq = real(q,dp)
        if (pp*pp+qq*qq-5.0_dp>0.0_dp) then
            t = sqrt(((pp*qq)**2-4.0_dp)/(pp*pp+qq*qq-5.0_dp))
        else
            t = 1.0_dp
        end if
    end function rao_power

    pure real(dp) function ratio_f(lambda,df1,df2) result(f)
        real(dp), intent(in) :: lambda !! powered Wilks lambda
        real(dp), intent(in) :: df1    !! numerator DF
        real(dp), intent(in) :: df2    !! denominator DF
        if (lambda <= 0.0_dp) then
            f = huge(1.0_dp)
        else
            f = (1.0_dp-lambda)/lambda*df2/df1
        end if
    end function ratio_f

    pure real(dp) function f_survival(f,df1,df2) result(pval)
        !! P(F_{df1,df2} >= f) = I_{df2/(df2+df1*f)}(df2/2,df1/2).
        real(dp), intent(in) :: f      !! F statistic
        real(dp), intent(in) :: df1    !! numerator degrees of freedom
        real(dp), intent(in) :: df2    !! denominator degrees of freedom
        real(dp) :: x
        if (df1 <= 0.0_dp .or. df2 <= 0.0_dp) then
            pval = ieee_value(0.0_dp,ieee_quiet_nan)
        else if (f <= 0.0_dp) then
            pval = 1.0_dp
        else if (.not. ieee_is_finite(f) .or. f >= huge(f)/100.0_dp) then
            pval = 0.0_dp
        else
            x = 1.0_dp/(1.0_dp + df1/df2*f)
            pval = regularized_beta(df2/2.0_dp,df1/2.0_dp,x)
        end if
    end function f_survival

    pure real(dp) function regularized_beta(a,b,x) result(y)
        !! Regularized incomplete beta with stable continued fractions.
        real(dp), intent(in) :: a,b,x
        real(dp) :: logterm
        if (x<=0.0_dp) then
            y=0.0_dp
            return
        else if (x>=1.0_dp) then
            y=1.0_dp
            return
        end if
        logterm=log_gamma(a+b)-log_gamma(a)-log_gamma(b)+a*log(x)+b*log(1.0_dp-x)
        if (x < (a+1.0_dp)/(a+b+2.0_dp)) then
            y=exp(logterm)*beta_fraction(a,b,x)/a
        else
            y=1.0_dp-exp(logterm)*beta_fraction(b,a,1.0_dp-x)/b
        end if
        y=max(0.0_dp,min(1.0_dp,y))
    end function regularized_beta

    pure real(dp) function beta_fraction(a,b,x) result(ans)
        real(dp), intent(in) :: a,b,x
        integer :: m,m2
        real(dp) :: qab,qap,qam,c,d,h,aa,delta
        real(dp), parameter :: tiny=1.0e-300_dp
        qab=a+b
        qap=a+1.0_dp
        qam=a-1.0_dp
        c=1.0_dp
        d=1.0_dp-qab*x/qap
        if (abs(d)<tiny) d=tiny
        d=1.0_dp/d
        h=d
        do m=1,1000
            m2=2*m
            aa=real(m,dp)*(b-real(m,dp))*x / &
                ((qam+real(m2,dp))*(a+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<tiny) d=tiny
            c=1.0_dp+aa/c
            if (abs(c)<tiny) c=tiny
            d=1.0_dp/d
            h=h*d*c
            aa=-(a+real(m,dp))*(qab+real(m,dp))*x / &
                ((a+real(m2,dp))*(qap+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<tiny) d=tiny
            c=1.0_dp+aa/c
            if (abs(c)<tiny) c=tiny
            d=1.0_dp/d
            delta=d*c
            h=h*delta
            if (abs(delta-1.0_dp)<5.0e-15_dp) exit
        end do
        ans=h
    end function beta_fraction

    subroutine complete_orthogonal(b,ok)
        !! Reorthogonalize SVD vectors and complete any numerically null columns.
        real(dp), intent(inout) :: b(:,:) !! columns approximate orthonormal set
        logical, intent(out) :: ok       !! found enough independent directions
        integer :: i,j,h,n
        real(dp) :: normv
        n=size(b,1)
        ok=.false.
        do j=1,size(b,2)
            do h=1,2
                do i=1,j-1
                    b(:,j)=b(:,j)-dot_product(b(:,i),b(:,j))*b(:,i)
                end do
            end do
            normv=sqrt(sum(b(:,j)**2))
            if (normv < 1.0e-10_dp) then
                do h=1,n
                    b(:,j)=0.0_dp
                    b(h,j)=1.0_dp
                    do i=1,j-1
                        b(:,j)=b(:,j)-dot_product(b(:,i),b(:,j))*b(:,i)
                    end do
                    normv=sqrt(sum(b(:,j)**2))
                    if (normv>1.0e-10_dp) exit
                end do
            end if
            if (normv<=1.0e-10_dp) return
            b(:,j)=b(:,j)/normv
        end do
        ok=.true.
    end subroutine complete_orthogonal

    subroutine symmetric_eigen(a,eigen,vec,ok)
        !! Small dense symmetric Jacobi eigensolver, eigenvalues descending.
        real(dp), intent(in) :: a(:,:)       !! symmetric matrix (n,n)
        real(dp), allocatable, intent(out) :: eigen(:) !! eigenvalues (n)
        real(dp), allocatable, intent(out) :: vec(:,:) !! eigenvectors (n,n)
        logical, intent(out) :: ok           !! convergence
        real(dp), allocatable :: w(:,:),tmp(:)
        real(dp) :: cutoff,off,tau,t,c,s,z,aa,bb,big
        integer :: n,i,j,ip,iq,kk,it,imax
        n=size(a,1)
        allocate(w(n,n),vec(n,n),eigen(n),tmp(n))
        w=0.5_dp*(a+transpose(a))
        vec=0.0_dp
        do i=1,n
            vec(i,i)=1.0_dp
        end do
        ok=.false.
        if (.not.all(ieee_is_finite(w))) return
        big=maxval(abs(w))
        if (big<=0.0_dp) then
            eigen=0.0_dp
            ok=.true.
            return
        end if
        cutoff=12.0_dp*epsilon(1.0_dp)*big
        do it=1,120*n*n
            off=0.0_dp
            ip=1
            iq=1
            do j=2,n
                do i=1,j-1
                    if (abs(w(i,j))>off) then
                        off=abs(w(i,j))
                        ip=i
                        iq=j
                    end if
                end do
            end do
            if (off<=cutoff) then
                ok=.true.
                exit
            end if
            tau=(w(iq,iq)-w(ip,ip))/(2.0_dp*w(ip,iq))
            if (tau>=0.0_dp) then
                t=1.0_dp/(tau+sqrt(1.0_dp+tau*tau))
            else
                t=-1.0_dp/(-tau+sqrt(1.0_dp+tau*tau))
            end if
            c=1.0_dp/sqrt(1.0_dp+t*t)
            s=t*c
            z=w(ip,iq)
            w(ip,ip)=w(ip,ip)-t*z
            w(iq,iq)=w(iq,iq)+t*z
            w(ip,iq)=0.0_dp
            w(iq,ip)=0.0_dp
            do kk=1,n
                if (kk/=ip .and. kk/=iq) then
                    aa=w(kk,ip)
                    bb=w(kk,iq)
                    w(kk,ip)=c*aa-s*bb
                    w(ip,kk)=w(kk,ip)
                    w(kk,iq)=s*aa+c*bb
                    w(iq,kk)=w(kk,iq)
                end if
                aa=vec(kk,ip)
                bb=vec(kk,iq)
                vec(kk,ip)=c*aa-s*bb
                vec(kk,iq)=s*aa+c*bb
            end do
        end do
        if (.not.ok) return
        do i=1,n
            eigen(i)=w(i,i)
        end do
        do i=1,n-1
            imax=i
            do j=i+1,n
                if (eigen(j)>eigen(imax)) imax=j
            end do
            if (imax/=i) then
                z=eigen(i)
                eigen(i)=eigen(imax)
                eigen(imax)=z
                tmp=vec(:,i)
                vec(:,i)=vec(:,imax)
                vec(:,imax)=tmp
            end if
        end do
    end subroutine symmetric_eigen
end module statsmodels_cancorr
