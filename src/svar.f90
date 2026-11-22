! SPDX-License-Identifier: MIT
! Structural VAR estimation based on statsmodels.tsa.vector_ar.svar_model.
!
! A u_t = B eps_t, eps_t ~ N(0,I). The reduced-form VAR is estimated
! first using statsmodels_var, then free A/B entries maximize the Gaussian
! structural likelihood conditional on its (unbiased) covariance matrix.
! Fortran array conventions: observations(time, variable), impulse
! responses(response, shock, horizon+1), FEVD(response, horizon, shock).
module statsmodels_svar
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_var, only : var_fit, var_results
    implicit none
    private

    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    real(dp), parameter :: invalid_cost=1.0e90_dp
    public :: svar_fit, svar_fit_from_var, svar_results

    type :: svar_results
        !! Structural estimate and underlying OLS reduced-form VAR.
        type(var_results) :: reduced        !! Fitted VAR with forecasts and diagnostics
        real(dp), allocatable :: A(:,:)      !! contemporaneous equation matrix (k,k)
        real(dp), allocatable :: B(:,:)      !! shock-loading matrix (k,k)
        real(dp), allocatable :: impact(:,:) !! inv(A)*B, (response, structural shock)
        real(dp), allocatable :: implied_cov(:,:) !! impact*transpose(impact)
        logical, allocatable :: A_free(:,:)  !! estimated A entries; other entries fixed
        logical, allocatable :: B_free(:,:)  !! estimated B entries; other entries fixed
        real(dp) :: structural_llf=0.0_dp   !! Gaussian conditional structural log likelihood
        real(dp) :: structural_objective=0.0_dp !! -llf/nobs
        integer :: n_parameters=0           !! number of estimated A/B entries
        integer :: identification_rank=0    !! rank of covariance-moment Jacobian
        integer :: iterations=0             !! nonlinear optimizer iterations
        integer :: status=1                 !! 0=success, nonzero=invalid/not converged
        logical :: converged=.false.       !! optimizer reached termination criterion
        character(len=160) :: message='Not fitted'
    contains
        procedure :: irf => svar_irf
        procedure :: fevd => svar_fevd
        procedure :: forecast => svar_forecast
        procedure :: forecast_cov => svar_forecast_cov
    end type svar_results

contains

    function svar_fit(y, lags, A, B, A_free, B_free, trend, max_iter, tol) result(fit)
        !! OLS reduced-form VAR followed by restricted structural ML estimation.
        real(dp), intent(in) :: y(:,:)                !! observations (n,k)
        integer, intent(in) :: lags                   !! VAR lag order, >=0
        real(dp), intent(in), optional :: A(:,:)     !! A initial/fixed entries, default I(k)
        real(dp), intent(in), optional :: B(:,:)     !! B initial/fixed entries, default I(k)
        logical, intent(in), optional :: A_free(:,:) !! true for unrestricted A entries
        logical, intent(in), optional :: B_free(:,:) !! true for unrestricted B entries
        character(len=*), intent(in), optional :: trend !! n,c(default),ct,ctt
        integer, intent(in), optional :: max_iter    !! max BFGS iterations, default 400
        real(dp), intent(in), optional :: tol        !! gradient/step tolerance, default 1e-8
        type(svar_results) :: fit                    !! estimated structural model
        type(var_results) :: reduced

        reduced=var_fit(y,lags,trend=trend)
        fit=svar_fit_from_var(reduced,A,B,A_free,B_free,max_iter,tol)
    end function svar_fit

    function svar_fit_from_var(reduced, A, B, A_free, B_free, max_iter, tol) result(fit)
        !! Structural identification applied to an already fitted VAR.
        type(var_results), intent(in) :: reduced      !! successful reduced-form VAR fit
        real(dp), intent(in), optional :: A(:,:)      !! initial and fixed A entries
        real(dp), intent(in), optional :: B(:,:)      !! initial and fixed B entries
        logical, intent(in), optional :: A_free(:,:)  !! unknown A entries
        logical, intent(in), optional :: B_free(:,:)  !! unknown B entries
        integer, intent(in), optional :: max_iter     !! BFGS iterations, default 400
        real(dp), intent(in), optional :: tol         !! tolerance, default 1e-8
        type(svar_results) :: fit                    !! fit with status and message
        real(dp), allocatable :: x(:), h(:,:), g(:), gnext(:), direction(:), &
            nextx(:), s(:), diff(:), hy(:), workA(:,:), workB(:,:), impact(:,:)
        real(dp) :: current, trial, alpha, dg, ys, yhy, test_tol, gradnorm, stepnorm
        integer :: k, q, maxit, j, iter, line_iter, rank
        logical :: ok, accepted, analytic

        fit%reduced=reduced
        if (reduced%status/=0) then
            fit%message='Reduced-form VAR must be successfully fitted'
            return
        end if
        k=reduced%neqs
        if (k<1) then
            fit%message='At least one response variable is required'
            return
        end if
        if (present(A)) then
            if (size(A,1)/=k .or. size(A,2)/=k) then
                fit%message='A must be a k by k matrix'
                return
            end if
        end if
        if (present(B)) then
            if (size(B,1)/=k .or. size(B,2)/=k) then
                fit%message='B must be a k by k matrix'
                return
            end if
        end if
        if (present(A_free)) then
            if (size(A_free,1)/=k .or. size(A_free,2)/=k) then
                fit%message='A_free must be k by k'
                return
            end if
        end if
        if (present(B_free)) then
            if (size(B_free,1)/=k .or. size(B_free,2)/=k) then
                fit%message='B_free must be k by k'
                return
            end if
        end if
        allocate(fit%A(k,k),fit%B(k,k),fit%A_free(k,k),fit%B_free(k,k))
        fit%A=0.0_dp
        fit%B=0.0_dp
        do j=1,k
            fit%A(j,j)=1.0_dp
            fit%B(j,j)=1.0_dp
        end do
        if (present(A)) fit%A=A
        if (present(B)) fit%B=B
        fit%A_free=.false.
        fit%B_free=.false.
        if (present(A_free)) fit%A_free=A_free
        if (present(B_free)) fit%B_free=B_free
        if (.not.all(ieee_is_finite(fit%A)) .or. .not.all(ieee_is_finite(fit%B))) then
            fit%message='A and B must contain finite values'
            return
        end if
        q=count(fit%A_free)+count(fit%B_free)
        fit%n_parameters=q
        if (q>k*(k+1)/2) then
            fit%message='SVAR order condition fails: too many free parameters'
            return
        end if
        test_tol=1.0e-8_dp
        if (present(tol)) test_tol=tol
        if (.not.ieee_is_finite(test_tol) .or. test_tol<=0.0_dp) then
            fit%message='tol must be positive and finite'
            return
        end if
        maxit=400
        if (present(max_iter)) maxit=max_iter
        if (maxit<1) then
            fit%message='max_iter must be positive'
            return
        end if
        allocate(x(q),workA(k,k),workB(k,k))
        call pack_parameters(fit%A,fit%B,fit%A_free,fit%B_free,x)

        ! Analytic starting point for common exact-identification schemes.
        call triangular_start(fit%A,fit%B,fit%A_free,fit%B_free, &
            reduced%sigma_u,x,analytic)
        current=cost(x,fit%A,fit%B,fit%A_free,fit%B_free,reduced%sigma_u)
        if (current>=invalid_cost) then
            fit%message='Starting A/B matrices are singular or invalid'
            return
        end if
        call jacobian_rank(x,fit%A,fit%B,fit%A_free,fit%B_free,rank,ok)
        fit%identification_rank=rank
        if (.not.ok .or. rank<q) then
            fit%message='SVAR rank condition fails: restrictions do not identify shocks'
            return
        end if

        if (q>0 .and. .not.analytic) then
            allocate(h(q,q),g(q),gnext(q),direction(q),nextx(q),s(q),diff(q),hy(q))
            h=0.0_dp
            do j=1,q
                h(j,j)=1.0_dp
            end do
            call gradient(x,fit%A,fit%B,fit%A_free,fit%B_free,reduced%sigma_u,g)
            s=huge(1.0_dp)
            do iter=1,maxit
                fit%iterations=iter
                gradnorm=maxval(abs(g))
                if (gradnorm<test_tol) exit
                direction=-matmul(h,g)
                dg=dot_product(direction,g)
                if (.not.ieee_is_finite(dg) .or. dg>=-1.0e-15_dp) then
                    h=0.0_dp
                    do j=1,q
                        h(j,j)=1.0_dp
                    end do
                    direction=-g
                    dg=-dot_product(g,g)
                end if
                stepnorm=maxval(abs(direction))
                if (stepnorm>10.0_dp) then
                    direction=direction*(10.0_dp/stepnorm)
                    dg=dot_product(direction,g)
                end if
                alpha=1.0_dp
                accepted=.false.
                do line_iter=1,48
                    nextx=x+alpha*direction
                    trial=cost(nextx,fit%A,fit%B,fit%A_free,fit%B_free,reduced%sigma_u)
                    if (trial<invalid_cost .and. trial<=current+1.0e-4_dp*alpha*dg) then
                        accepted=.true.
                        exit
                    end if
                    alpha=alpha*0.5_dp
                end do
                if (.not.accepted) exit
                s=nextx-x
                call gradient(nextx,fit%A,fit%B,fit%A_free,fit%B_free,reduced%sigma_u,gnext)
                diff=gnext-g
                ys=dot_product(diff,s)
                if (ys>1.0e-12_dp*sqrt(dot_product(diff,diff)*dot_product(s,s))) then
                    hy=matmul(h,diff)
                    yhy=dot_product(diff,hy)
                    h=h+((ys+yhy)/(ys*ys))*outer(s,s) - &
                        (outer(hy,s)+outer(s,hy))/ys
                else
                    h=0.0_dp
                    do j=1,q
                        h(j,j)=1.0_dp
                    end do
                end if
                x=nextx
                g=gnext
                if (abs(current-trial)<test_tol*1.0e-3_dp .and. &
                    maxval(abs(s))<sqrt(test_tol)*(1.0_dp+maxval(abs(x)))) then
                    current=trial
                    exit
                end if
                current=trial
            end do
            fit%converged=maxval(abs(g))<max(4.0e-6_dp,10.0_dp*sqrt(test_tol))
            if (.not.fit%converged) then
                ! A step-size termination can be valid near a flat optimum.
                fit%converged=maxval(abs(s))<2.0e-6_dp*(1.0_dp+maxval(abs(x)))
            end if
        else
            fit%converged=.true.
        end if

        call unpack_parameters(x,fit%A,fit%B,fit%A_free,fit%B_free,workA,workB)
        fit%A=workA
        fit%B=workB
        call impact_matrix(fit%A,fit%B,impact,ok)
        if (.not.ok) then
            fit%message='Final A/B matrices are singular'
            return
        end if
        fit%impact=impact
        fit%implied_cov=matmul(impact,transpose(impact))
        fit%structural_objective=current
        fit%structural_llf=-current*real(reduced%nobs,dp)
        call jacobian_rank(x,fit%A,fit%B,fit%A_free,fit%B_free,rank,ok)
        fit%identification_rank=rank
        if (.not.ok .or. rank<q) then
            fit%message='Final structural covariance Jacobian lost identification rank'
            return
        end if
        if (.not.fit%converged) then
            fit%status=2
            fit%message='Structural ML optimizer did not converge'
        else
            fit%status=0
            fit%message='OK'
        end if
    end function svar_fit_from_var

    function svar_irf(self,periods) result(response)
        !! Structural IRFs; initial impact at response(:,:,1) (horizon zero).
        class(svar_results), intent(in) :: self !! fitted SVAR
        integer, intent(in) :: periods          !! maximum response horizon >= 0
        real(dp), allocatable :: response(:,:,:) !! (response,shock,periods+1)
        real(dp), allocatable :: phi(:,:,:)
        integer :: h
        if (self%status/=0 .or. periods<0) then
            allocate(response(0,0,0))
            return
        end if
        phi=self%reduced%irf(periods)
        allocate(response(self%reduced%neqs,self%reduced%neqs,periods+1))
        do h=1,periods+1
            response(:,:,h)=matmul(phi(:,:,h),self%impact)
        end do
    end function svar_irf

    function svar_fevd(self,horizons) result(shares)
        !! Fraction of forecast-error variance attributable to each unit structural shock.
        class(svar_results), intent(in) :: self !! fitted SVAR
        integer, intent(in) :: horizons         !! number of positive forecast horizons
        real(dp), allocatable :: shares(:,:,:)  !! (response,horizon,shock)
        real(dp), allocatable :: responses(:,:,:), accumulated(:,:)
        real(dp) :: total
        integer :: k,h,j,r
        if (self%status/=0 .or. horizons<0) then
            allocate(shares(0,0,0))
            return
        end if
        k=self%reduced%neqs
        allocate(shares(k,horizons,k),accumulated(k,k))
        shares=0.0_dp
        accumulated=0.0_dp
        if (horizons==0) return
        responses=self%irf(horizons-1)
        do h=1,horizons
            do j=1,k
                do r=1,k
                    accumulated(j,r)=accumulated(j,r)+responses(j,r,h)**2
                end do
            end do
            do j=1,k
                total=sum(accumulated(j,:))
                if (total>tiny(1.0_dp)) shares(j,h,:)=accumulated(j,:)/total
            end do
        end do
    end function svar_fevd

    function svar_forecast(self,steps) result(pred)
        !! Conditional forecast is unchanged by structural identification.
        class(svar_results), intent(in) :: self  !! fitted SVAR
        integer, intent(in) :: steps             !! forecast horizon count
        real(dp), allocatable :: pred(:,:)       !! (steps, response)
        pred=self%reduced%forecast(steps)
    end function svar_forecast

    function svar_forecast_cov(self,steps) result(cov)
        !! Forecast error covariance from the fitted reduced-form VAR.
        class(svar_results), intent(in) :: self  !! fitted SVAR
        integer, intent(in) :: steps             !! forecast horizon count
        real(dp), allocatable :: cov(:,:,:)      !! (response,response,steps)
        cov=self%reduced%forecast_cov(steps)
    end function svar_forecast_cov

    subroutine pack_parameters(A,B,amask,bmask,x)
        real(dp), intent(in) :: A(:,:)            !! A matrix (k,k)
        real(dp), intent(in) :: B(:,:)            !! B matrix (k,k)
        logical, intent(in) :: amask(:,:)         !! true = free A
        logical, intent(in) :: bmask(:,:)         !! true = free B
        real(dp), intent(out) :: x(:)             !! free parameters, column-major order
        integer :: i,j,k,p
        k=size(A,1)
        p=0
        do j=1,k
            do i=1,k
                if (amask(i,j)) then
                    p=p+1
                    x(p)=A(i,j)
                end if
            end do
        end do
        do j=1,k
            do i=1,k
                if (bmask(i,j)) then
                    p=p+1
                    x(p)=B(i,j)
                end if
            end do
        end do
    end subroutine pack_parameters

    subroutine unpack_parameters(x,A,B,amask,bmask,Aout,Bout)
        real(dp), intent(in) :: x(:)               !! free values in column-major mask order
        real(dp), intent(in) :: A(:,:)              !! base A (k,k)
        real(dp), intent(in) :: B(:,:)              !! base B (k,k)
        logical, intent(in) :: amask(:,:)           !! free-A mask
        logical, intent(in) :: bmask(:,:)           !! free-B mask
        real(dp), intent(out) :: Aout(:,:)          !! completed A
        real(dp), intent(out) :: Bout(:,:)          !! completed B
        integer :: i,j,k,p
        k=size(A,1)
        p=0
        Aout=A
        Bout=B
        do j=1,k
            do i=1,k
                if (amask(i,j)) then
                    p=p+1
                    Aout(i,j)=x(p)
                end if
            end do
        end do
        do j=1,k
            do i=1,k
                if (bmask(i,j)) then
                    p=p+1
                    Bout(i,j)=x(p)
                end if
            end do
        end do
    end subroutine unpack_parameters

    subroutine impact_matrix(A,B,C,ok)
        real(dp), intent(in) :: A(:,:)          !! contemporaneous A
        real(dp), intent(in) :: B(:,:)          !! contemporaneous B
        real(dp), allocatable, intent(out) :: C(:,:) !! inv(A)*B
        logical, intent(out) :: ok              !! valid and nonsingular
        real(dp), allocatable :: invA(:,:)
        real(dp) :: logdet
        call invert_matrix(A,invA,logdet,ok)
        if (ok) then
            C=matmul(invA,B)
            ok=all(ieee_is_finite(C))
        end if
    end subroutine impact_matrix

    real(dp) function cost(x,A,B,amask,bmask,S) result(val)
        real(dp), intent(in) :: x(:)           !! free structural parameters
        real(dp), intent(in) :: A(:,:)        !! base A
        real(dp), intent(in) :: B(:,:)        !! base B
        logical, intent(in) :: amask(:,:)     !! A mask
        logical, intent(in) :: bmask(:,:)     !! B mask
        real(dp), intent(in) :: S(:,:)        !! reduced-form unbiased covariance
        real(dp) :: outA(size(A,1),size(A,2)),outB(size(B,1),size(B,2))
        real(dp) :: ldA, ldB, traceval
        real(dp), allocatable :: invA(:,:),invB(:,:),w(:,:),wS(:,:)
        integer :: i,k
        logical :: ok
        val=invalid_cost
        if (.not.all(ieee_is_finite(x))) return
        call unpack_parameters(x,A,B,amask,bmask,outA,outB)
        call invert_matrix(outA,invA,ldA,ok)
        if (.not.ok) return
        call invert_matrix(outB,invB,ldB,ok)
        if (.not.ok) return
        w=matmul(invB,outA)
        wS=matmul(matmul(w,S),transpose(w))
        traceval=0.0_dp
        k=size(A,1)
        do i=1,k
            traceval=traceval+wS(i,i)
        end do
        val=0.5_dp*(real(k,dp)*log(2.0_dp*pi)+2.0_dp*(ldB-ldA)+traceval)
        if (.not.ieee_is_finite(val)) val=invalid_cost
    end function cost

    subroutine gradient(x,A,B,amask,bmask,S,g)
        real(dp), intent(in) :: x(:)         !! parameters
        real(dp), intent(in) :: A(:,:)       !! base A
        real(dp), intent(in) :: B(:,:)       !! base B
        logical, intent(in) :: amask(:,:)    !! A free mask
        logical, intent(in) :: bmask(:,:)    !! B free mask
        real(dp), intent(in) :: S(:,:)       !! reduced covariance
        real(dp), intent(out) :: g(:)        !! central numerical gradient
        real(dp) :: xx(size(x)),left,right,center,step
        integer :: i
        center=cost(x,A,B,amask,bmask,S)
        do i=1,size(x)
            step=1.0e-5_dp*(1.0_dp+abs(x(i)))
            xx=x
            xx(i)=x(i)+step
            right=cost(xx,A,B,amask,bmask,S)
            xx(i)=x(i)-step
            left=cost(xx,A,B,amask,bmask,S)
            if (left<invalid_cost .and. right<invalid_cost) then
                g(i)=(right-left)/(2.0_dp*step)
            else if (right<invalid_cost) then
                g(i)=(right-center)/step
            else if (left<invalid_cost) then
                g(i)=(center-left)/step
            else
                g(i)=0.0_dp
            end if
        end do
    end subroutine gradient

    subroutine jacobian_rank(x,A,B,amask,bmask,rank,ok)
        !! Numerical Jacobian of unique implied covariance entries.
        real(dp), intent(in) :: x(:)           !! free structural parameters
        real(dp), intent(in) :: A(:,:)         !! base A
        real(dp), intent(in) :: B(:,:)         !! base B
        logical, intent(in) :: amask(:,:)      !! A free mask
        logical, intent(in) :: bmask(:,:)      !! B free mask
        integer, intent(out) :: rank           !! numerical Jacobian rank
        logical, intent(out) :: ok              !! valid Jacobian
        real(dp), allocatable :: jac(:,:), basis(:,:), c(:,:), col(:), xx(:)
        real(dp) :: pluscov(size(A,1),size(A,1)),minuscov(size(A,1),size(A,1))
        real(dp) :: step,normcol,tolrank
        integer :: k,q,nm,i,j,p,l,loop
        real(dp) :: ap(size(A,1),size(A,2)),bp(size(B,1),size(B,2))
        rank=0
        ok=.true.
        k=size(A,1)
        q=size(x)
        if (q==0) return
        nm=k*(k+1)/2
        allocate(jac(nm,q),basis(nm,q),col(nm),xx(q))
        do p=1,q
            step=5.0e-6_dp*(1.0_dp+abs(x(p)))
            xx=x
            xx(p)=x(p)+step
            call unpack_parameters(xx,A,B,amask,bmask,ap,bp)
            call impact_matrix(ap,bp,c,ok)
            if (.not.ok) return
            pluscov=matmul(c,transpose(c))
            xx(p)=x(p)-step
            call unpack_parameters(xx,A,B,amask,bmask,ap,bp)
            call impact_matrix(ap,bp,c,ok)
            if (.not.ok) return
            minuscov=matmul(c,transpose(c))
            l=0
            do j=1,k
                do i=j,k
                    l=l+1
                    jac(l,p)=(pluscov(i,j)-minuscov(i,j))/(2.0_dp*step)
                end do
            end do
        end do
        basis=0.0_dp
        tolrank=1.0e-7_dp
        ! Two-pass modified Gram-Schmidt with per-column scaling.
        do p=1,q
            col=jac(:,p)
            normcol=sqrt(sum(col*col))
            if (normcol<=tiny(1.0_dp)) cycle
            col=col/normcol
            do loop=1,2
                do j=1,rank
                    col=col-dot_product(col,basis(:,j))*basis(:,j)
                end do
            end do
            normcol=sqrt(sum(col*col))
            if (normcol<tolrank) cycle
            rank=rank+1
            basis(:,rank)=col/normcol
        end do
    end subroutine jacobian_rank

    subroutine invert_matrix(mat,inv,logabsdet,ok)
        !! Gauss-Jordan inversion with partial pivoting; no external LAPACK.
        real(dp), intent(in) :: mat(:,:)     !! square nonsingular matrix (n,n)
        real(dp), allocatable, intent(out) :: inv(:,:) !! matrix inverse
        real(dp), intent(out) :: logabsdet   !! log absolute determinant
        logical, intent(out) :: ok            !! true for finite nonsingular matrix
        real(dp) :: work(size(mat,1),2*size(mat,1)),tmp(2*size(mat,1))
        real(dp) :: pivot,tolscale
        integer :: n,i,j,p
        n=size(mat,1)
        ok=.false.
        logabsdet=0.0_dp
        if (size(mat,2)/=n) return
        if (.not.all(ieee_is_finite(mat))) return
        work=0.0_dp
        work(:,1:n)=mat
        do i=1,n
            work(i,n+i)=1.0_dp
        end do
        tolscale=maxval(abs(mat))
        if (tolscale<tiny(1.0_dp)) return
        do j=1,n
            p=maxloc(abs(work(j:n,j)),dim=1)+j-1
            pivot=work(p,j)
            if (abs(pivot)<1.0e-13_dp*tolscale) return
            if (p/=j) then
                tmp=work(j,:)
                work(j,:)=work(p,:)
                work(p,:)=tmp
            end if
            pivot=work(j,j)
            logabsdet=logabsdet+log(abs(pivot))
            work(j,:)=work(j,:)/pivot
            do i=1,n
                if (i==j) cycle
                work(i,:)=work(i,:)-work(i,j)*work(j,:)
            end do
        end do
        if (.not.all(ieee_is_finite(work))) return
        inv=work(:,n+1:2*n)
        ok=.true.
    end subroutine invert_matrix

    subroutine cholesky(mat,l,ok)
        !! Positive-definite Cholesky factor, L*L'=mat.
        real(dp), intent(in) :: mat(:,:)    !! symmetric covariance (k,k)
        real(dp), intent(out) :: l(:,:)     !! lower triangular (k,k)
        logical, intent(out) :: ok          !! SPD status
        real(dp) :: s
        integer :: i,j
        l=0.0_dp
        ok=.false.
        do j=1,size(mat,1)
            s=mat(j,j)-sum(l(j,1:j-1)**2)
            if (s<=0.0_dp) return
            l(j,j)=sqrt(s)
            do i=j+1,size(mat,1)
                l(i,j)=(mat(i,j)-sum(l(i,1:j-1)*l(j,1:j-1)))/l(j,j)
            end do
        end do
        ok=.true.
    end subroutine cholesky

    subroutine triangular_start(A,B,amask,bmask,sigma,x,analytic)
        !! Exact Cholesky identification for fully free recursive A/B or B-only.
        real(dp), intent(in) :: A(:,:)      !! initial A
        real(dp), intent(in) :: B(:,:)      !! initial B
        logical, intent(in) :: amask(:,:)   !! A mask
        logical, intent(in) :: bmask(:,:)   !! B mask
        real(dp), intent(in) :: sigma(:,:)  !! VAR residual covariance
        real(dp), intent(inout) :: x(:)     !! updated starting parameters
        logical, intent(out) :: analytic   !! true if exact Cholesky solution
        real(dp) :: L(size(A,1),size(A,1)),aout(size(A,1),size(A,1)), &
            bout(size(A,1),size(A,1)), logdet
        real(dp), allocatable :: Linv(:,:)
        integer :: k,i,j
        logical :: ok,freeA,freeB
        analytic=.false.
        k=size(A,1)
        call cholesky(sigma,L,ok)
        if (.not.ok) return
        freeA=.true.
        freeB=.true.
        do j=1,k
            do i=1,k
                if (i==j) then
                    if (abs(A(i,j)-1.0_dp)>1.0e-10_dp .or. amask(i,j)) freeA=.false.
                    if (.not.bmask(i,j)) freeB=.false.
                else if (i>j) then
                    if (.not.amask(i,j)) freeA=.false.
                    if (bmask(i,j) .or. abs(B(i,j))>1.0e-10_dp) freeB=.false.
                else
                    if (amask(i,j) .or. abs(A(i,j))>1.0e-10_dp) freeA=.false.
                    if (bmask(i,j) .or. abs(B(i,j))>1.0e-10_dp) freeB=.false.
                end if
            end do
        end do
        if (freeA .and. freeB) then
            call invert_matrix(L,Linv,logdet,ok)
            if (.not.ok) return
            bout=0.0_dp
            do i=1,k
                bout(i,i)=L(i,i)
            end do
            aout=matmul(bout,Linv)
            call pack_parameters(aout,bout,amask,bmask,x)
            analytic=.true.
            return
        end if
        ! Pure B identification: all lower-triangular B entries free, A=I.
        freeA=.true.
        freeB=.true.
        do j=1,k
            do i=1,k
                if ((i==j .and. abs(A(i,j)-1.0_dp)>1.0e-10_dp) .or. &
                    (i/=j .and. abs(A(i,j))>1.0e-10_dp) .or. amask(i,j)) freeA=.false.
                if (i>=j) then
                    if (.not.bmask(i,j)) freeB=.false.
                else
                    if (bmask(i,j) .or. abs(B(i,j))>1.0e-10_dp) freeB=.false.
                end if
            end do
        end do
        if (freeA .and. freeB) then
            call pack_parameters(A,L,amask,bmask,x)
            analytic=.true.
        end if
    end subroutine triangular_start

    pure function outer(x,y) result(a)
        real(dp), intent(in) :: x(:)        !! left vector
        real(dp), intent(in) :: y(:)        !! right vector
        real(dp) :: a(size(x),size(y))     !! rank-one product
        integer :: j
        do j=1,size(y)
            a(:,j)=x*y(j)
        end do
    end function outer

end module statsmodels_svar
