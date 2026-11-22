! SPDX-License-Identifier: MIT
! Lag-polynomial deconvolution and nonlinear AR-to-ARMA approximation.
! Formulas and conventions follow statsmodels.tsa.arima_process.
module statsmodels_arma_approx
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    public :: deconvolve, deconvolve_result, deconvolve_values, deconvolution_results
    public :: ar2arma, ar2arma_values, ar2arma_results

    type :: deconvolution_results
        real(dp), allocatable :: quotient(:)  !! coefficients of numerator / denominator
        real(dp), allocatable :: remainder(:) !! numerator - convolve(denominator,quotient)
        integer :: nterms=0                 !! quotient length
        integer :: status=1                 !! 0 OK, 1 invalid input, 3 numerical failure
        character(len=160) :: message='Not evaluated'
    end type deconvolution_results

    type :: ar2arma_results
        real(dp), allocatable :: ar(:)       !! approximating AR lag polynomial of length p
        real(dp), allocatable :: ma(:)       !! approximating MA lag polynomial of length q
        real(dp), allocatable :: residuals(:) !! target minus ar/ma polynomial coefficients
        real(dp) :: objective=huge(1.0_dp)  !! sum of squared coefficient residuals
        integer :: p=0                     !! requested AR polynomial length
        integer :: q=0                     !! requested MA polynomial length
        integer :: n=0                     !! number of matched lag-polynomial terms
        integer :: iterations=0            !! LM iterations
        integer :: evaluations=0           !! objective/Jacobian evaluations
        integer :: status=1                !! 0 converged, 1 invalid, 2 max iterations, 3 failure
        character(len=160) :: message='Not evaluated'
    end type ar2arma_results

contains

    function deconvolve(num,den,n,status) result(quot)
        !! Quotient of two lag polynomials; use deconvolve_result for remainder.
        real(dp), intent(in) :: num(:)          !! numerator or time-series coefficients
        real(dp), intent(in) :: den(:)          !! lag polynomial divisor
        integer, intent(in), optional :: n      !! quotient length, default max(0,N-D+1)
        integer, intent(out), optional :: status !! 0=OK; otherwise invalid/numerical failure
        real(dp), allocatable :: quot(:)       !! quotient, coefficient for lag zero first
        type(deconvolution_results) :: res
        res=deconvolve_result(num,den,n)
        if (present(status)) status=res%status
        if (allocated(res%quotient)) then
            quot=res%quotient
        else
            allocate(quot(0))
        end if
    end function deconvolve

    subroutine deconvolve_values(num,den,quot,rem,n,status)
        !! Return both outputs of statsmodels deconvolve, preserving the remainder.
        real(dp), intent(in) :: num(:)           !! numerator lag coefficients
        real(dp), intent(in) :: den(:)           !! divisor lag coefficients
        real(dp), allocatable, intent(out) :: quot(:) !! quotient of length n
        real(dp), allocatable, intent(out) :: rem(:)  !! polynomial division remainder
        integer, intent(in), optional :: n       !! quotient length, default N-D+1
        integer, intent(out), optional :: status !! 0=OK, otherwise error
        type(deconvolution_results) :: res
        res=deconvolve_result(num,den,n)
        if (present(status)) status=res%status
        if (allocated(res%quotient)) then
            quot=res%quotient
        else
            allocate(quot(0))
        end if
        if (allocated(res%remainder)) then
            rem=res%remainder
        else
            allocate(rem(0))
        end if
    end subroutine deconvolve_values

    function deconvolve_result(num,den,n) result(res)
        !! Causal formal polynomial division and untruncated convolution remainder.
        real(dp), intent(in) :: num(:)           !! numerator polynomial, lag zero first
        real(dp), intent(in) :: den(:)           !! denominator polynomial, lag zero first
        integer, intent(in), optional :: n       !! number of quotient coefficients
        type(deconvolution_results) :: res      !! quotient, remainder, diagnostics
        real(dp) :: val
        integer :: nn,nd,nq,nrem,k,j

        nn=size(num)
        nd=size(den)
        res%message='Denominator polynomial must not be empty'
        if (nd==0) return
        res%message='Numerator and denominator coefficients must be finite'
        if (.not.all(ieee_is_finite(num)) .or. .not.all(ieee_is_finite(den))) return
        res%message='Denominator lag-zero coefficient must be nonzero'
        if (abs(den(1))<=tiny(1.0_dp)) return
        nq=max(0,nn-nd+1)
        if (present(n)) nq=n
        res%nterms=nq
        res%message='Requested quotient length must lie between 0 and 1000000'
        if (nq<0 .or. nq>1000000) return
        res%message='Numerical failure in polynomial division'
        allocate(res%quotient(nq))
        res%quotient=0.0_dp
        nrem=nn
        if (nq>0) nrem=max(nn,nq+nd-1)
        allocate(res%remainder(nrem))
        res%remainder=0.0_dp
        if (nn>0) res%remainder(:nn)=num
        do k=1,nq
            val=0.0_dp
            if (k<=nn) val=num(k)
            do j=2,min(nd,k)
                val=val-den(j)*res%quotient(k-j+1)
            end do
            val=val/den(1)
            if (.not.ieee_is_finite(val)) then
                deallocate(res%quotient,res%remainder)
                res%status=3
                return
            end if
            res%quotient(k)=val
        end do
        do k=1,nq
            do j=1,nd
                res%remainder(k+j-1)=res%remainder(k+j-1)-res%quotient(k)*den(j)
            end do
        end do
        if (.not.all(ieee_is_finite(res%remainder))) then
            deallocate(res%quotient,res%remainder)
            res%status=3
            return
        end if
        res%status=0
        res%message='OK'
    end function deconvolve_result

    function ar2arma(ar_des,p,q,n,start,maxiter,tol,mse) result(res)
        !! Nonlinear least-squares approximation to a target AR lag polynomial.
        !! Follows statsmodels ar2arma: minimize the difference between ar_des
        !! and the n coefficients of AR_app(z)/MA_app(z).
        real(dp), intent(in) :: ar_des(:)       !! target AR representation, length n
        integer, intent(in) :: p               !! requested AR lag-polynomial length >= 1
        integer, intent(in) :: q               !! requested MA lag-polynomial length >= 1
        integer, intent(in), optional :: n     !! number of matched terms, default 20
        real(dp), intent(in), optional :: start(:) !! p+q-2 initial free coefficients
        integer, intent(in), optional :: maxiter !! Levenberg-Marquardt iteration cap (default 300)
        real(dp), intent(in), optional :: tol   !! relative convergence tolerance (default 1e-10)
        character(len=*), intent(in), optional :: mse !! compatibility keyword, ignored as in statsmodels
        type(ar2arma_results) :: res            !! fitted polynomials and optimization details
        integer :: nn,npar,imax,i,trial,iter
        real(dp) :: threshold,cost,cost_new,lambda,stepnorm
        real(dp), allocatable :: x(:),xnew(:),resid(:),resid_new(:),jac(:,:),jac_new(:,:), &
            h(:,:),g(:),a(:,:),delta(:)
        logical :: valid,valid_new,solved,accepted,converged

        nn=20
        if (present(n)) nn=n
        imax=300
        if (present(maxiter)) imax=maxiter
        threshold=1.0e-10_dp
        if (present(tol)) threshold=tol
        res%n=nn
        res%p=p
        res%q=q
        res%message='p and q must be positive polynomial lengths, n valid and target length n'
        if (p<1 .or. q<1 .or. nn<1 .or. nn>10000) return
        if (size(ar_des)/=nn) return
        npar=p+q-2
        res%message='The optimization must have at least as many observations as free coefficients'
        if (nn<npar) return
        res%message='maxiter must be positive and tol must be finite and positive'
        if (imax<1 .or. .not.ieee_is_finite(threshold)) return
        if (threshold<=0.0_dp) return
        res%message='Target polynomial must have finite elements with lag-zero coefficient 1'
        if (.not.all(ieee_is_finite(ar_des))) return
        if (abs(ar_des(1)-1.0_dp)>1.0e-9_dp) return
        if (present(start)) then
            res%message='start must provide p+q-2 finite initial coefficients'
            if (size(start)/=npar) return
            if (.not.all(ieee_is_finite(start))) return
        end if
        allocate(x(npar),xnew(npar),resid(nn),resid_new(nn),jac(nn,npar),jac_new(nn,npar), &
            h(npar,npar),g(npar),a(npar,npar),delta(npar))
        x=0.0_dp
        if (p>1) x(1:p-1)=-0.9_dp
        if (present(start)) x=start
        call arma_difference(x,p,q,nn,ar_des,resid,jac,valid)
        res%evaluations=1
        res%message='Invalid or overflowing starting approximation'
        if (.not.valid) return
        cost=dot_product(resid,resid)
        converged=(npar==0)
        lambda=1.0e-3_dp
        do iter=1,imax
            if (converged) exit
            h=matmul(transpose(jac),jac)
            g=matmul(transpose(jac),resid)
            if (maxval(abs(g))<=threshold*max(1.0e-5_dp,sqrt(cost))) then
                converged=.true.
                exit
            end if
            accepted=.false.
            do trial=1,35
                a=h
                do i=1,npar
                    a(i,i)=a(i,i)+lambda*(1.0_dp+h(i,i))
                end do
                call approx_solve(a,-g,delta,solved)
                if (solved) then
                    xnew=x+delta
                    call arma_difference(xnew,p,q,nn,ar_des,resid_new,jac_new,valid_new)
                    res%evaluations=res%evaluations+1
                    if (valid_new) then
                        cost_new=dot_product(resid_new,resid_new)
                        if (ieee_is_finite(cost_new) .and. cost_new<cost) then
                            accepted=.true.
                            exit
                        end if
                    end if
                end if
                lambda=min(1.0e20_dp,lambda*10.0_dp)
            end do
            if (.not.accepted) then
                if (maxval(abs(g))<=1.0e-8_dp*max(1.0e-3_dp,sqrt(cost))) converged=.true.
                exit
            end if
            stepnorm=maxval(abs(delta))
            x=xnew
            resid=resid_new
            jac=jac_new
            if (abs(cost-cost_new)<=threshold*max(cost,1.0e-24_dp) .and. &
                stepnorm<=sqrt(threshold)*(1.0_dp+maxval(abs(x)))) converged=.true.
            cost=cost_new
            lambda=max(1.0e-15_dp,lambda/4.0_dp)
            res%iterations=iter
        end do
        allocate(res%ar(p),res%ma(q),res%residuals(nn))
        res%ar(1)=1.0_dp
        res%ma(1)=1.0_dp
        if (p>1) res%ar(2:p)=x(1:p-1)
        if (q>1) res%ma(2:q)=x(p:npar)
        res%residuals=resid
        res%objective=cost
        if (converged) then
            res%status=0
            res%message='OK'
        else
            res%status=2
            res%message='Nonlinear least squares did not meet convergence tolerance'
        end if
        if (present(mse)) then
            ! The Python implementation accepts but ignores this keyword.
        end if
    end function ar2arma

    subroutine ar2arma_values(ar_des,p,q,ar_app,ma_app,n,start,maxiter,tol,status)
        !! Array-output interface for the fitted AR and MA polynomials.
        real(dp), intent(in) :: ar_des(:)       !! target lag polynomial, length n
        integer, intent(in) :: p               !! output AR polynomial length
        integer, intent(in) :: q               !! output MA polynomial length
        real(dp), allocatable, intent(out) :: ar_app(:) !! fitted AR polynomial
        real(dp), allocatable, intent(out) :: ma_app(:) !! fitted MA polynomial
        integer, intent(in), optional :: n     !! number of terms to match, default 20
        real(dp), intent(in), optional :: start(:) !! starting free parameters
        integer, intent(in), optional :: maxiter !! maximum LM iterations
        real(dp), intent(in), optional :: tol   !! relative convergence tolerance
        integer, intent(out), optional :: status !! 0 converged, 2 nonconverged, 1 invalid
        type(ar2arma_results) :: res
        res=ar2arma(ar_des,p,q,n,start,maxiter,tol)
        if (present(status)) status=res%status
        if (allocated(res%ar)) then
            ar_app=res%ar
            ma_app=res%ma
        else
            allocate(ar_app(0),ma_app(0))
        end if
    end subroutine ar2arma_values

    subroutine arma_difference(x,p,q,n,target,r,jac,valid)
        !! Residuals and exact first derivatives of AR_app(L)/MA_app(L).
        real(dp), intent(in) :: x(:)            !! concatenated free AR and MA coefficients
        integer, intent(in) :: p                !! AR polynomial length
        integer, intent(in) :: q                !! MA polynomial length
        integer, intent(in) :: n                !! number of fitted coefficients
        real(dp), intent(in) :: target(n)       !! desired AR polynomial coefficients
        real(dp), intent(out) :: r(n)           !! target minus quotient coefficients
        real(dp), intent(out) :: jac(n,size(x)) !! derivative of residuals wrt parameters
        logical, intent(out) :: valid           !! false if recurrence diverges
        real(dp) :: coeff,dcoeff
        real(dp), allocatable :: v(:),dv(:,:)
        integer :: k,j,h,lag,npar
        npar=size(x)
        allocate(v(0:n-1),dv(0:n-1,npar))
        v=0.0_dp
        dv=0.0_dp
        r=0.0_dp
        jac=0.0_dp
        valid=.false.
        do k=0,n-1
            coeff=0.0_dp
            if (k==0) coeff=1.0_dp
            if (k>=1 .and. k<p) coeff=x(k)
            do j=1,min(k,q-1)
                coeff=coeff-x(p-1+j)*v(k-j)
            end do
            if (.not.ieee_is_finite(coeff)) return
            v(k)=coeff
            r(k+1)=target(k+1)-coeff
            do h=1,npar
                dcoeff=0.0_dp
                if (h<p) then
                    if (k==h) dcoeff=1.0_dp
                else
                    lag=h-p+1
                    if (k>=lag) dcoeff=-v(k-lag)
                end if
                do j=1,min(k,q-1)
                    dcoeff=dcoeff-x(p-1+j)*dv(k-j,h)
                end do
                if (.not.ieee_is_finite(dcoeff)) return
                dv(k,h)=dcoeff
                jac(k+1,h)=-dcoeff
            end do
        end do
        valid=all(ieee_is_finite(r))
    end subroutine arma_difference

    subroutine approx_solve(a,b,x,success)
        !! Small dense regularized normal system with partial pivoting.
        real(dp), intent(in) :: a(:,:)          !! square LM system
        real(dp), intent(in) :: b(:)            !! right-hand side
        real(dp), intent(out) :: x(:)           !! solution
        logical, intent(out) :: success        !! nonsingular finite solve
        real(dp), allocatable :: work(:,:),rhs(:)
        real(dp) :: pivot,factor,scale,tmp
        integer :: n,i,j,k,pivot_row
        n=size(b)
        x=0.0_dp
        success=.false.
        if (size(a,1)/=n .or. size(a,2)/=n .or. size(x)/=n) return
        if (n==0) then
            success=.true.
            return
        end if
        allocate(work(n,n),rhs(n))
        work=a
        rhs=b
        scale=maxval(abs(work))
        if (.not.ieee_is_finite(scale) .or. scale<=tiny(1.0_dp)) return
        do k=1,n
            pivot_row=k-1+maxloc(abs(work(k:n,k)),dim=1)
            pivot=work(pivot_row,k)
            if (.not.ieee_is_finite(pivot) .or. abs(pivot)<=epsilon(1.0_dp)*scale) return
            if (pivot_row/=k) then
                do j=k,n
                    tmp=work(k,j)
                    work(k,j)=work(pivot_row,j)
                    work(pivot_row,j)=tmp
                end do
                tmp=rhs(k)
                rhs(k)=rhs(pivot_row)
                rhs(pivot_row)=tmp
            end if
            do i=k+1,n
                factor=work(i,k)/work(k,k)
                work(i,k)=0.0_dp
                work(i,k+1:n)=work(i,k+1:n)-factor*work(k,k+1:n)
                rhs(i)=rhs(i)-factor*rhs(k)
            end do
        end do
        do i=n,1,-1
            x(i)=(rhs(i)-sum(work(i,i+1:n)*x(i+1:n)))/work(i,i)
        end do
        success=all(ieee_is_finite(x))
    end subroutine approx_solve

end module statsmodels_arma_approx
