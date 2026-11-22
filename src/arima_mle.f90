! SPDX-License-Identifier: MIT
! Exact Gaussian ARIMA innovations likelihood by a Kalman filter.
! Optional exact diffuse initialization integrates differencing inside
! the state vector; the legacy stationary filter on differences is retained.
module statsmodels_arima_mle
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_arima, only : arima_results, arima_css
    use scifort_linalg, only : cholesky_lower
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: invalid_objective = huge(1.0_dp)/1.0e8_dp
    public :: arima_mle, kalman_likelihood, schur_stable, inverse_from_cholesky

contains

    function arima_mle(y, p, d, q, include_intercept, max_iter, tol, initialization) result(res)
        !! Exact Gaussian ARIMA MLE, stationary differences or full diffuse state space.
        !! No exogenous data, no seasonality. The intercept option parameterizes
        !! the MEAN of the differenced series; the returned %intercept is the
        !! equivalent AR difference-equation intercept: mean * (1-sum(ar)).
        !! Parameter covariance is the inverse observed *profile* information,
        !! conditional on the stationary Gaussian model; excludes sigma2.
        real(dp), intent(in) :: y(:)                   !! original observations, n
        integer, intent(in) :: p                       !! nonseasonal AR degree, 0:12
        integer, intent(in) :: d                       !! differencing order, 0:2
        integer, intent(in) :: q                       !! nonseasonal MA degree, 0:12
        logical, intent(in), optional :: include_intercept !! mean of differences (d>0: drift)
        integer, intent(in), optional :: max_iter       !! maximum BFGS iterations
        real(dp), intent(in), optional :: tol           !! gradient tolerance, default 1e-7
        character(len=*), intent(in), optional :: initialization !! 'differenced' (default) or 'diffuse'
        type(arima_results) :: res
        type(arima_results) :: start
        real(dp), allocatable :: z(:), work(:), beta(:), hess(:,:), information(:,:), inverse(:,:), lower(:,:)
        real(dp) :: val, sigma2, tolerance, nan
        integer :: n, m, k, offset, it, limit, i, stat, j
        logical :: constant, converged, diffuse

        res%message = 'Invalid exact ARMA input'
        n=size(y)
        if (p<0 .or. q<0 .or. p+q>12 .or. d<0 .or. d>2 .or. n<6) return
        if (.not.all(ieee_is_finite(y))) return
        constant=d==0
        if (present(include_intercept)) constant=include_intercept
        limit=200
        if (present(max_iter)) limit=max_iter
        tolerance=1.0e-7_dp
        if (present(tol)) tolerance=tol
        if (limit<1 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) return
        diffuse=.false.
        if (present(initialization)) then
            select case(trim(initialization))
            case('differenced')
                diffuse=.false.
            case('diffuse')
                diffuse=d>0
            case default
                res%message="initialization must be 'differenced' or 'diffuse'"
                return
            end select
        end if
        z=y
        do i=1,d
            z=z(2:)-z(:size(z)-1)
        end do
        m=size(z)
        work=z
        if (diffuse) work=y
        offset=0
        if (constant) offset=1
        k=offset+p+q
        if (m<=k+4) return
        allocate(beta(k))
        beta=0.0_dp
        if (constant) beta(1)=sum(z)/real(m,dp)

        ! Reuse the existing CSS optimizer for an initial point only; a CSS
        ! failure does not prevent independent exact-MLE fitting.
        if (p+q>0) then
            start=arima_css(y,p,d,q,include_intercept=constant,max_iter=150)
            if (start%status==0) then
                beta(offset+1:offset+p)=start%ar
                beta(offset+p+1:k)=start%ma
                if (constant) then
                    if (abs(1.0_dp-sum(start%ar))>1.0e-5_dp) &
                        beta(1)=start%intercept/(1.0_dp-sum(start%ar))
                end if
            end if
        end if
        if (.not.coefficients_valid(beta,p,q,offset)) then
            beta=0.0_dp
            if (constant) beta(1)=sum(z)/real(m,dp)
        end if
        call kalman_likelihood(work,beta,p,q,offset,val,sigma2,diffuse_order=merge(d,0,diffuse))
        if (val==invalid_objective) then
            res%message='Could not initialize the stationary ARMA covariance'
            return
        end if
        converged=.true.
        it=0
        if (k>0) call fit_bfgs(work,beta,p,q,offset,merge(d,0,diffuse),limit,tolerance,it,converged)
        if (.not.converged) then
            res%message='Exact Gaussian likelihood optimization did not converge'
            return
        end if
        ! The full exact filtering pass stores filtered state and covariance for
        ! forecast means/variances. Storage is independent of parameter inference.
        res%p=p
        res%d=d
        res%q=q
        res%nobs=n
        res%n_eff=m
        res%iterations=it
        res%include_intercept=constant
        res%exact_likelihood=.true.
        res%diffuse_initialized=diffuse
        res%ar=beta(offset+1:offset+p)
        res%ma=beta(offset+p+1:k)
        res%mean=0.0_dp
        if (constant) res%mean=beta(1)
        res%intercept=res%mean*(1.0_dp-sum(res%ar))
        res%history=y
        res%differenced=z
        res%params=beta
        j=max(1,p)+q
        if (diffuse) j=j+d
        allocate(res%resid(size(work)),res%filtered_state(j),res%filtered_cov(j,j), &
                 res%transition(j,j),res%shock_cov(j,j))
        call kalman_likelihood(work,beta,p,q,offset,val,sigma2, &
            residuals=res%resid,filtered_state=res%filtered_state, &
            filtered_cov=res%filtered_cov,transition=res%transition,shock_cov=res%shock_cov, &
            diffuse_order=merge(d,0,diffuse))
        if (val==invalid_objective .or. sigma2<=0.0_dp) then
            res%message='Nonfinite fitted Kalman likelihood'
            return
        end if
        res%sigma2=sigma2
        res%ssr=sigma2*real(m,dp)  ! sum_t v_t^2 / F_t, not unweighted residual squares
        res%llf=-0.5_dp*real(m,dp)*(log(2.0_dp*pi)+1.0_dp+val)
        if (diffuse) then
            ! Exact diffuse observation terms are -0.5*log(2*pi*F_inf).
            ! In the integrated-level coordinates used here F_inf=1 for
            ! each of the first d observations (unit determinant of the
            ! transformation from levels to differences).
            res%llf=res%llf-0.5_dp*real(d,dp)*log(2.0_dp*pi)
        end if
        res%aic=-2.0_dp*res%llf+2.0_dp*real(k+1,dp)
        res%bic=-2.0_dp*res%llf+log(real(m,dp))*real(k+1,dp)
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(res%bse(k),res%cov_params(k,k))
        res%bse=nan
        res%cov_params=nan
        res%inference_available=.false.
        if (k>0) then
            allocate(hess(k,k),information(k,k),inverse(k,k),lower(k,k))
            call observed_profile_hessian(work,beta,p,q,offset,merge(d,0,diffuse),hess)
            information=0.5_dp*real(m,dp)*hess
            call cholesky_lower(information,lower,stat)
            if (stat==0 .and. all(ieee_is_finite(information))) then
                call inverse_from_cholesky(lower,inverse,stat)
                if (stat==0) then
                    res%cov_params=0.5_dp*(inverse+transpose(inverse))
                    if (all([(res%cov_params(i,i)>0.0_dp,i=1,k)])) then
                        res%bse=sqrt([(res%cov_params(i,i),i=1,k)])
                        res%inference_available=.true.
                    end if
                end if
            end if
        end if
        res%status=0
        if (diffuse) then
            res%message='OK (exact diffuse Gaussian ARIMA state-space likelihood)'
        else
            res%message='OK (exact Gaussian ARMA likelihood on differenced series)'
        end if
    end function arima_mle

    subroutine kalman_likelihood(z,beta,p,q,offset,value,sigma2, &
                                residuals,filtered_state,filtered_cov,transition,shock_cov,diffuse_order)
        !! Stationary exact Gaussian innovations likelihood, sigma2 profiled out.
        !! State s_t = [x_t,...,x_{t-max(1,p)+1},eps_t,...,eps_{t-q+1}],
        !! x_t = sum phi_j x_(t-j) + eps_t + sum theta_j eps_(t-j).
        !! Process covariance R R^T is for unit variance eps.
        real(dp), intent(in) :: z(:)              !! data, n
        real(dp), intent(in) :: beta(:)           !! [mean], AR, MA coefficients
        integer, intent(in) :: p                  !! AR degree
        integer, intent(in) :: q                  !! MA degree
        integer, intent(in) :: offset             !! 1 if mean included
        real(dp), intent(out) :: value            !! log(sigma2_ML) + log|F|/n
        real(dp), intent(out) :: sigma2           !! profiled innovation variance
        real(dp), intent(out), optional :: residuals(:) !! one-step prediction errors, n
        real(dp), intent(out), optional :: filtered_state(:) !! E[s_n | z_1:n]
        real(dp), intent(out), optional :: filtered_cov(:,:) !! Var[s_n | z_1:n] / sigma2
        real(dp), intent(out), optional :: transition(:,:) !! G
        real(dp), intent(out), optional :: shock_cov(:,:) !! RR^T
        integer, intent(in), optional :: diffuse_order  !! 0 for stationary, 1-2 full diffuse
        real(dp) :: g(max(1,p)+q,max(1,p)+q), qmat(max(1,p)+q,max(1,p)+q)
        real(dp) :: covariance(max(1,p)+q,max(1,p)+q), a(max(1,p)+q,max(1,p)+q)
        real(dp) :: delta(max(1,p)+q,max(1,p)+q),state(max(1,p)+q),gain(max(1,p)+q)
        real(dp) :: rvec(max(1,p)+q), row(max(1,p)+q),mu, v, f, sumsq, logdet
        integer :: r, m, n, t, j, i
        value=invalid_objective
        sigma2=invalid_objective
        if (present(diffuse_order)) then
            if (diffuse_order>0) then
                call diffuse_likelihood(z,beta,p,q,offset,diffuse_order,value,sigma2, &
                    residuals,filtered_state,filtered_cov,transition,shock_cov)
                return
            end if
        end if
        if (.not.coefficients_valid(beta,p,q,offset)) return
        r=max(1,p)+q
        m=max(1,p)
        n=size(z)
        mu=0.0_dp
        if (offset==1) mu=beta(1)
        g=0.0_dp
        qmat=0.0_dp
        rvec=0.0_dp
        rvec(1)=1.0_dp
        if (q>0) rvec(m+1)=1.0_dp
        do i=1,p
            g(1,i)=beta(offset+i)
        end do
        do i=1,q
            g(1,m+i)=beta(offset+p+i)
        end do
        do i=2,m
            g(i,i-1)=1.0_dp
        end do
        do i=2,q
            g(m+i,m+i-1)=1.0_dp
        end do
        do i=1,r
            qmat(:,i)=rvec*rvec(i)
        end do
        ! Doubling algorithm for P = G P G' + R R'. Exact stationary
        ! initialization: after j sweeps, sums 2**j noise terms.
        covariance=qmat
        a=g
        do i=1,72
            delta=matmul(matmul(a,covariance),transpose(a))
            covariance=covariance+delta
            if (.not.all(ieee_is_finite(covariance))) return
            if (maxval(abs(covariance))>1.0e15_dp) return
            if (maxval(abs(delta))<=2.0e-14_dp*max(1.0_dp,maxval(abs(covariance)))) exit
            a=matmul(a,a)
        end do
        covariance=0.5_dp*(covariance+transpose(covariance))
        state=0.0_dp
        sumsq=0.0_dp
        logdet=0.0_dp
        do t=1,n
            f=covariance(1,1)
            if (.not.ieee_is_finite(f) .or. f<=0.0_dp) return
            v=z(t)-mu-state(1)
            sumsq=sumsq+v*v/f
            logdet=logdet+log(f)
            if (present(residuals)) residuals(t)=v
            gain=covariance(:,1)/f
            row=covariance(1,:)
            state=state+gain*v
            do j=1,r
                covariance(:,j)=covariance(:,j)-gain*row(j)
            end do
            covariance=0.5_dp*(covariance+transpose(covariance))
            if (t<n) then
                state=matmul(g,state)
                covariance=matmul(matmul(g,covariance),transpose(g))+qmat
            end if
        end do
        sigma2=sumsq/real(n,dp)
        if (.not.ieee_is_finite(sigma2) .or. sigma2<=tiny(1.0_dp)*1.0e6_dp) return
        value=log(sigma2)+logdet/real(n,dp)
        if (.not.ieee_is_finite(value)) then
            value=invalid_objective
            return
        end if
        if (present(filtered_state)) filtered_state=state
        if (present(filtered_cov)) filtered_cov=covariance
        if (present(transition)) transition=g
        if (present(shock_cov)) shock_cov=qmat
    end subroutine kalman_likelihood


    subroutine diffuse_likelihood(z,beta,p,q,offset,d,value,sigma2, &
                                  residuals,filtered_state,filtered_cov,transition,shock_cov)
        !! Exact diffuse Kalman filter for an ARIMA(p,d,q), d=1 or 2.
        !! The top d states integrate a stationary ARMA process with joint
        !! innovation noise; the d unobserved initial levels have infinite
        !! prior variance, represented analytically by Pinf. All finite
        !! covariance operations are with unit innovation variance.
        !! Only n-d *regular* innovations contribute to concentrated LL.
        real(dp), intent(in) :: z(:)                !! original observation levels
        real(dp), intent(in) :: beta(:)             !! [mean], AR, MA
        integer, intent(in) :: p                    !! AR order
        integer, intent(in) :: q                    !! MA order
        integer, intent(in) :: offset               !! include mean flag
        integer, intent(in) :: d                    !! integration order 1 or 2
        real(dp), intent(out) :: value              !! concentrated objective
        real(dp), intent(out) :: sigma2             !! profiled variance
        real(dp), intent(out), optional :: residuals(:)     !! y one-step errors; first d undefined
        real(dp), intent(out), optional :: filtered_state(:) !! posterior state
        real(dp), intent(out), optional :: filtered_cov(:,:) !! posterior Pstar
        real(dp), intent(out), optional :: transition(:,:) !! integrated transition
        real(dp), intent(out), optional :: shock_cov(:,:)  !! integrated shock covariance
        real(dp) :: g(max(1,p)+q,max(1,p)+q), qarma(max(1,p)+q,max(1,p)+q)
        real(dp) :: cov(max(1,p)+q,max(1,p)+q), power(max(1,p)+q,max(1,p)+q)
        real(dp) :: delta(max(1,p)+q,max(1,p)+q), rarma(max(1,p)+q)
        real(dp) :: tmat(d+max(1,p)+q,d+max(1,p)+q)
        real(dp) :: qmat(d+max(1,p)+q,d+max(1,p)+q), rvec(d+max(1,p)+q)
        real(dp) :: a(d+max(1,p)+q), pinf(d+max(1,p)+q,d+max(1,p)+q)
        real(dp) :: pstar(d+max(1,p)+q,d+max(1,p)+q)
        real(dp) :: vi(d+max(1,p)+q), vs(d+max(1,p)+q)
        real(dp) :: f_inf, f_star, v, sumsq, logdet, mu
        integer :: r,m,nn,n,nregular,t,j
        value=invalid_objective
        sigma2=invalid_objective
        if (d<1 .or. d>2) return
        if (.not.coefficients_valid(beta,p,q,offset)) return
        if (.not.all(ieee_is_finite(z))) return
        n=size(z)
        if (n<=d) return
        r=max(1,p)+q
        m=max(1,p)
        nn=d+r
        mu=0.0_dp
        if (offset==1) mu=beta(1)
        g=0.0_dp
        rarma=0.0_dp
        rarma(1)=1.0_dp
        if (q>0) rarma(m+1)=1.0_dp
        do j=1,p
            g(1,j)=beta(offset+j)
        end do
        do j=1,q
            g(1,m+j)=beta(offset+p+j)
        end do
        do j=2,m
            g(j,j-1)=1.0_dp
        end do
        do j=2,q
            g(m+j,m+j-1)=1.0_dp
        end do
        qarma=outer(rarma,rarma)
        ! Analytic stationary covariance for the ARMA sub-block via
        ! convergent dyadic Lyapunov series (as in the d=0 filter).
        cov=qarma
        power=g
        do j=1,72
            delta=matmul(matmul(power,cov),transpose(power))
            cov=cov+delta
            if (.not.all(ieee_is_finite(cov))) return
            if (maxval(abs(cov))>1.0e15_dp) return
            if (maxval(abs(delta))<=2.0e-14_dp*max(1.0_dp,maxval(abs(cov)))) exit
            power=matmul(power,power)
        end do
        cov=0.5_dp*(cov+transpose(cov))
        tmat=0.0_dp
        tmat(d+1:nn,d+1:nn)=g
        tmat(1,1)=1.0_dp
        if (d==2) then
            tmat(1,2)=1.0_dp
            tmat(2,2)=1.0_dp
            tmat(2,d+1:nn)=g(1,:)
        end if
        tmat(1,d+1:nn)=g(1,:)
        rvec=0.0_dp
        rvec(1:d)=1.0_dp
        rvec(d+1:nn)=rarma
        qmat=outer(rvec,rvec)
        a=0.0_dp
        pinf=0.0_dp
        do j=1,d
            pinf(j,j)=1.0_dp
        end do
        pstar=0.0_dp
        pstar(d+1:nn,d+1:nn)=cov
        sumsq=0.0_dp
        logdet=0.0_dp
        nregular=0
        if (present(residuals)) residuals=ieee_value(0.0_dp,ieee_quiet_nan)
        do t=1,n
            f_inf=pinf(1,1)
            f_star=pstar(1,1)
            v=z(t)-a(1)
            vi=pinf(:,1)
            vs=pstar(:,1)
            if (f_inf>1.0e-9_dp) then
                ! Limit as prior variance multiplier grows to infinity:
                ! P = kappa*Pinf + Pstar. Exact diffuse correction.
                a=a+(vi/f_inf)*v
                pinf=pinf-outer(vi,vi)/f_inf
                pstar=pstar-(outer(vi,vs)+outer(vs,vi))/f_inf &
                    +(f_star/(f_inf*f_inf))*outer(vi,vi)
            else
                if (.not.ieee_is_finite(f_star) .or. f_star<=0.0_dp) return
                a=a+(vs/f_star)*v
                pstar=pstar-outer(vs,vs)/f_star
                sumsq=sumsq+v*v/f_star
                logdet=logdet+log(f_star)
                nregular=nregular+1
                if (present(residuals)) residuals(t)=v
            end if
            pinf=0.5_dp*(pinf+transpose(pinf))
            pstar=0.5_dp*(pstar+transpose(pstar))
            if (t<n) then
                a=matmul(tmat,a)
                a(1:d)=a(1:d)+mu
                pinf=matmul(matmul(tmat,pinf),transpose(tmat))
                pstar=matmul(matmul(tmat,pstar),transpose(tmat))+qmat
            end if
            if (.not.all(ieee_is_finite(a)) .or. .not.all(ieee_is_finite(pstar))) return
        end do
        if (nregular/=n-d) return
        sigma2=sumsq/real(nregular,dp)
        if (.not.ieee_is_finite(sigma2) .or. sigma2<=tiny(1.0_dp)*1.0e6_dp) return
        value=log(sigma2)+logdet/real(nregular,dp)
        if (.not.ieee_is_finite(value)) then
            value=invalid_objective
            return
        end if
        if (present(filtered_state)) filtered_state=a
        if (present(filtered_cov)) filtered_cov=pstar
        if (present(transition)) transition=tmat
        if (present(shock_cov)) shock_cov=qmat
    end subroutine diffuse_likelihood

    subroutine numerical_gradient(z,beta,p,q,offset,diffuse_order,gradient)
        !! Central differences except at a stationarity/invertibility boundary.
        real(dp), intent(in) :: z(:)                !! series
        real(dp), intent(in) :: beta(:)             !! coefficients
        integer, intent(in) :: p                    !! AR order
        integer, intent(in) :: q                    !! MA order
        integer, intent(in) :: offset               !! mean flag
        integer, intent(in) :: diffuse_order        !! full integrated state order, else 0
        real(dp), intent(out) :: gradient(:)        !! gradient of profile objective
        real(dp) :: plus(size(beta)),minus(size(beta)),fp,fm,f0,s2,h
        integer :: j
        call kalman_likelihood(z,beta,p,q,offset,f0,s2,diffuse_order=diffuse_order)
        do j=1,size(beta)
            h=2.0e-5_dp*max(1.0_dp,abs(beta(j)))
            plus=beta
            minus=beta
            plus(j)=plus(j)+h
            minus(j)=minus(j)-h
            call kalman_likelihood(z,plus,p,q,offset,fp,s2,diffuse_order=diffuse_order)
            call kalman_likelihood(z,minus,p,q,offset,fm,s2,diffuse_order=diffuse_order)
            if (fp/=invalid_objective .and. fm/=invalid_objective) then
                gradient(j)=(fp-fm)/(2.0_dp*h)
            else if (fp/=invalid_objective) then
                gradient(j)=(fp-f0)/h
            else if (fm/=invalid_objective) then
                gradient(j)=(f0-fm)/h
            else
                gradient(j)=0.0_dp
            end if
        end do
    end subroutine numerical_gradient

    subroutine fit_bfgs(z,beta,p,q,offset,diffuse_order,max_iter,tol,iterations,converged)
        !! Backtracking BFGS on the concentrated Gaussian log likelihood.
        real(dp), intent(in) :: z(:)            !! (possibly differenced) data
        real(dp), intent(inout) :: beta(:)       !! initial/final coefficient vector
        integer, intent(in) :: p                !! AR order
        integer, intent(in) :: q                !! MA order
        integer, intent(in) :: offset           !! mean flag
        integer, intent(in) :: diffuse_order    !! full integrated state order, else 0
        integer, intent(in) :: max_iter         !! maximum iterations
        real(dp), intent(in) :: tol             !! gradient infinity-norm tolerance
        integer, intent(out) :: iterations      !! number of successful steps
        logical, intent(out) :: converged       !! convergence indicator
        real(dp) :: h(size(beta),size(beta)),ident(size(beta),size(beta))
        real(dp) :: beta_new(size(beta)),grad(size(beta)),grad_new(size(beta))
        real(dp) :: direction(size(beta)), s(size(beta)),y(size(beta))
        real(dp) :: f, newf, sigma2, scale, slope, curvature, rho, alpha
        integer :: k, it, j, trial
        logical :: accepted
        k=size(beta)
        ident=0.0_dp
        do j=1,k
            ident(j,j)=1.0_dp
        end do
        h=ident
        iterations=0
        converged=.false.
        call kalman_likelihood(z,beta,p,q,offset,f,sigma2,diffuse_order=diffuse_order)
        if (f==invalid_objective) return
        call numerical_gradient(z,beta,p,q,offset,diffuse_order,grad)
        do it=1,max_iter
            if (maxval(abs(grad))<tol) then
                converged=.true.
                exit
            end if
            direction=-matmul(h,grad)
            slope=dot_product(grad,direction)
            if (slope>=-tiny(1.0_dp) .or. .not.ieee_is_finite(slope)) then
                h=ident
                direction=-grad
                slope=-dot_product(grad,grad)
            end if
            scale=max(1.0_dp,maxval(abs(direction)))
            direction=direction/scale
            slope=slope/scale
            alpha=1.0_dp
            accepted=.false.
            do trial=1,50
                beta_new=beta+alpha*direction
                if (coefficients_valid(beta_new,p,q,offset)) then
                    call kalman_likelihood(z,beta_new,p,q,offset,newf,sigma2,diffuse_order=diffuse_order)
                    if (newf < f + 1.0e-4_dp*alpha*slope) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=alpha*0.5_dp
            end do
            if (.not.accepted) then
                ! Roundoff/noise in the finite-difference gradient near optimum.
                converged=maxval(abs(grad))<=max(20.0_dp*tol,3.0e-5_dp)
                exit
            end if
            s=beta_new-beta
            call numerical_gradient(z,beta_new,p,q,offset,diffuse_order,grad_new)
            y=grad_new-grad
            curvature=dot_product(y,s)
            if (curvature>1.0e-12_dp*max(1.0_dp,dot_product(s,s))) then
                rho=1.0_dp/curvature
                h=matmul(matmul(ident-rho*outer(s,y),h),ident-rho*outer(y,s)) &
                    +rho*outer(s,s)
            else
                h=ident
            end if
            beta=beta_new
            f=newf
            grad=grad_new
            iterations=it
            if (maxval(abs(grad))<tol) then
                converged=.true.
                exit
            end if
        end do
        if (.not.converged .and. maxval(abs(grad))<=max(20.0_dp*tol,3.0e-5_dp)) converged=.true.
    end subroutine fit_bfgs

    pure subroutine inverse_from_cholesky(lower,inverse,status)
        !! Invert SPD A = L L^T using a reusable Cholesky factor L.
        !! Avoids relying on the backend-specific SciFort SVD/NumPy API.
        real(dp), intent(in) :: lower(:,:)          !! Cholesky lower triangle, n-by-n
        real(dp), intent(out) :: inverse(:,:)       !! inverse matrix, n-by-n
        integer, intent(out) :: status              !! 0 if diagonal nonsingular
        real(dp) :: rhs(size(lower,1)),sol(size(lower,1))
        integer :: n,i,j
        n=size(lower,1)
        status=1
        inverse=0.0_dp
        if (size(lower,2)/=n .or. size(inverse,1)/=n .or. size(inverse,2)/=n) return
        if (any([(lower(i,i)<=0.0_dp,i=1,n)])) return
        do j=1,n
            rhs=0.0_dp
            rhs(j)=1.0_dp
            do i=1,n
                if (i>1) rhs(i)=rhs(i)-dot_product(lower(i,1:i-1),rhs(1:i-1))
                rhs(i)=rhs(i)/lower(i,i)
            end do
            sol=0.0_dp
            do i=n,1,-1
                sol(i)=rhs(i)
                if (i<n) sol(i)=sol(i)-dot_product(lower(i+1:n,i),sol(i+1:n))
                sol(i)=sol(i)/lower(i,i)
            end do
            inverse(:,j)=sol
        end do
        status=0
    end subroutine inverse_from_cholesky

    pure function outer(a,b) result(c)
        real(dp), intent(in) :: a(:)            !! left vector
        real(dp), intent(in) :: b(:)            !! right vector
        real(dp) :: c(size(a),size(b))          !! outer product
        integer :: j
        do j=1,size(b)
            c(:,j)=a*b(j)
        end do
    end function outer

    subroutine observed_profile_hessian(z,beta,p,q,offset,diffuse_order,hess)
        !! Finite difference Hessian of f = log(sigma2) + logdet(F)/n.
        real(dp), intent(in) :: z(:)           !! data
        real(dp), intent(in) :: beta(:)        !! fitted coefficients
        integer, intent(in) :: p               !! AR order
        integer, intent(in) :: q               !! MA order
        integer, intent(in) :: offset          !! mean flag
        integer, intent(in) :: diffuse_order   !! full integrated state order, else 0
        real(dp), intent(out) :: hess(:,:)     !! Hessian, size k-by-k
        real(dp) :: point(size(beta)),h(size(beta)), f0,fp,fm,fpp,fpm,fmp,fmm,sigma2
        integer :: i,j,k
        k=size(beta)
        h=3.0e-4_dp*max(1.0_dp,abs(beta))
        call kalman_likelihood(z,beta,p,q,offset,f0,sigma2,diffuse_order=diffuse_order)
        hess=0.0_dp
        do i=1,k
            point=beta
            point(i)=beta(i)+h(i)
            call kalman_likelihood(z,point,p,q,offset,fp,sigma2,diffuse_order=diffuse_order)
            point(i)=beta(i)-h(i)
            call kalman_likelihood(z,point,p,q,offset,fm,sigma2,diffuse_order=diffuse_order)
            if (fp==invalid_objective .or. fm==invalid_objective) return
            hess(i,i)=(fp-2.0_dp*f0+fm)/(h(i)*h(i))
            do j=1,i-1
                point=beta
                point(i)=beta(i)+h(i)
                point(j)=beta(j)+h(j)
                call kalman_likelihood(z,point,p,q,offset,fpp,sigma2,diffuse_order=diffuse_order)
                point(j)=beta(j)-h(j)
                call kalman_likelihood(z,point,p,q,offset,fpm,sigma2,diffuse_order=diffuse_order)
                point(i)=beta(i)-h(i)
                call kalman_likelihood(z,point,p,q,offset,fmm,sigma2,diffuse_order=diffuse_order)
                point(j)=beta(j)+h(j)
                call kalman_likelihood(z,point,p,q,offset,fmp,sigma2,diffuse_order=diffuse_order)
                if (any([fpp,fpm,fmp,fmm]==invalid_objective)) return
                hess(i,j)=(fpp-fpm-fmp+fmm)/(4.0_dp*h(i)*h(j))
                hess(j,i)=hess(i,j)
            end do
        end do
    end subroutine observed_profile_hessian

    pure logical function coefficients_valid(beta,p,q,offset) result(valid)
        real(dp), intent(in) :: beta(:)            !! [mean], AR, MA
        integer, intent(in) :: p                    !! AR degree
        integer, intent(in) :: q                    !! MA degree
        integer, intent(in) :: offset               !! mean flag
        valid=.false.
        if (.not.all(ieee_is_finite(beta))) return
        if (.not.schur_stable(beta(offset+1:offset+p))) return
        if (.not.schur_stable(-beta(offset+p+1:offset+p+q))) return
        valid=.true.
    end function coefficients_valid

    pure logical function schur_stable(phi) result(valid)
        !! AR polynomial 1 - Σ φ_j z^j has all roots strictly outside |z|=1.
        real(dp), intent(in) :: phi(:)           !! AR coefficients
        real(dp) :: a(size(phi)),copy(size(phi)),coef,denominator
        integer :: k,j
        valid=.false.
        a=phi
        do k=size(phi),1,-1
            coef=a(k)
            if (.not.ieee_is_finite(coef) .or. abs(coef)>=0.999999_dp) return
            denominator=1.0_dp-coef*coef
            copy=a
            do j=1,k-1
                a(j)=(copy(j)+coef*copy(k-j))/denominator
            end do
        end do
        valid=.true.
    end function schur_stable

end module statsmodels_arima_mle
