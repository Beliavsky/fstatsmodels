! SPDX-License-Identifier: MIT
! Grouped nonstationary Gaussian-process regression (ProcessMLE).
! Independent translation of statsmodels.regression.process_regression (0.14.6).
module statsmodels_process_regression
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : ols, regression_results
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: half = 0.5_dp
    public :: process_gaussian_covariance, process_mle_loglike, process_mle_score
    public :: process_mle_fit, process_mle_results, process_mle_evaluate

    type :: process_mle_results
        !! Coefficients are ordered mean, log-scale, log-smoothness, log-noise.
        real(dp), allocatable :: params(:)          !! complete packed parameter vector
        real(dp), allocatable :: mean_params(:)     !! coefficients for E(y)=x_mean*beta
        real(dp), allocatable :: scale_params(:)    !! log of latent standard deviation
        real(dp), allocatable :: smooth_params(:)   !! log of latent smoothing parameter
        real(dp), allocatable :: noise_params(:)    !! log of independent noise standard deviation
        real(dp), allocatable :: fittedvalues(:)    !! predictions on supplied design
        real(dp), allocatable :: resid(:)           !! response minus fitted mean
        real(dp), allocatable :: score(:)           !! gradient of log-likelihood at solution
        real(dp), allocatable :: cov_params(:,:)    !! inverse observed information, when invertible
        real(dp), allocatable :: bse(:)             !! sqrt of diagonal cov_params, when available
        real(dp) :: llf=0.0_dp                      !! Python-compatible log-likelihood, excluding constant
        real(dp) :: aic=0.0_dp                      !! information criterion with normalized likelihood
        real(dp) :: bic=0.0_dp                      !! information criterion with normalized likelihood
        real(dp) :: gradient_inf_norm=0.0_dp       !! max absolute component of score
        integer :: nobs=0                          !! number of long-form measurements
        integer :: ngroups=0                       !! number of independent processes
        integer :: iterations=0                    !! number of accepted BFGS steps
        integer :: status=1                        !! 0 success; 1 invalid; 2 nonconverged
        logical :: converged=.false.               !! optimizer stopping criterion met
        character(len=180) :: message='Not fitted'  !! diagnostic text
    contains
        procedure :: predict => process_results_predict
        procedure :: covariance => process_results_covariance
    end type process_mle_results

contains

    function process_gaussian_covariance(time, scale, smooth, status) result(cov)
        !! Paciorek--Schervish nonstationary one-dimensional Gaussian covariance.
        !! scale and smooth are positive observation-specific values, not log values.
        real(dp), intent(in) :: time(:)    !! real time locations (n)
        real(dp), intent(in) :: scale(:)   !! latent Gaussian-process standard deviations (n)
        real(dp), intent(in) :: smooth(:)  !! smoothing parameters, positive (n)
        integer, intent(out), optional :: status !! 0 when valid, 1 otherwise
        real(dp), allocatable :: cov(:,:)  !! nonstationary covariance (n,n)
        integer :: n,i,j
        real(dp) :: avg, dt
        n=size(time)
        allocate(cov(n,n))
        cov=0.0_dp
        if (present(status)) status=1
        if (n==0 .or. size(scale)/=n .or. size(smooth)/=n) return
        if (.not.all(ieee_is_finite(time)) .or. .not.all(ieee_is_finite(scale)) .or. &
            .not.all(ieee_is_finite(smooth))) return
        if (any(scale<=0.0_dp) .or. any(smooth<=0.0_dp)) return
        do j=1,n
            do i=1,j
                avg=half*(smooth(i)+smooth(j))
                dt=time(i)-time(j)
                cov(i,j)=scale(i)*scale(j) * &
                    exp(-dt*dt/(2.0_dp*avg)) * &
                    sqrt(sqrt(smooth(i)*smooth(j)))/sqrt(avg)
                cov(j,i)=cov(i,j)
            end do
        end do
        if (.not.all(ieee_is_finite(cov))) return
        if (present(status)) status=0
    end function process_gaussian_covariance

    subroutine process_mle_evaluate(y, x_mean, x_scale, x_smooth, time, groups, params, &
                                    llf, gradient, status, x_noise)
        !! Evaluate ProcessMLE's log likelihood and analytic score, matching
        !! statsmodels' omission of the constant -n*log(2*pi)/2.
        !! Group labels may be arbitrarily interleaved and nonconsecutive.
        real(dp), intent(in) :: y(:)                 !! observations, n
        real(dp), intent(in) :: x_mean(:,:)          !! mean design, (n,km)
        real(dp), intent(in) :: x_scale(:,:)         !! log-scale design, (n,ks)
        real(dp), intent(in) :: x_smooth(:,:)        !! log-smooth design, (n,ku)
        real(dp), intent(in) :: time(:)              !! real-valued within-group time index, n
        integer, intent(in) :: groups(:)             !! integer group label, n
        real(dp), intent(in) :: params(:)            !! packed model coefficients
        real(dp), intent(out) :: llf                 !! log likelihood (unnormalized)
        real(dp), allocatable, intent(out) :: gradient(:) !! score, number of coefficients
        integer, intent(out) :: status              !! 0 success, 1 invalid, 2 singular covariance
        real(dp), intent(in), optional :: x_noise(:,:) !! optional log-noise design, (n,kn)
        integer :: n,km,ks,ku,kn,k,i,j,h,p,m,ga,ic,info
        integer, allocatable :: idx(:)
        logical, allocatable :: done(:)
        real(dp), allocatable :: sc(:),sm(:),no(:),res(:),z(:),cm(:,:),signal_cm(:,:),ch(:,:),ci(:,:), &
                                 rhs(:),q(:,:),inv_rhs(:)
        real(dp) :: avg,dt,dlog_smooth,weighted
        n=size(y)
        km=size(x_mean,2); ks=size(x_scale,2); ku=size(x_smooth,2)
        kn=0
        if (present(x_noise)) kn=size(x_noise,2)
        k=km+ks+ku+kn
        allocate(gradient(k))
        gradient=0.0_dp
        llf=-huge(1.0_dp)
        status=1
        if (n<1 .or. km<1 .or. ks<1 .or. ku<1) return
        if (size(x_mean,1)/=n .or. size(x_scale,1)/=n .or. &
            size(x_smooth,1)/=n .or. size(time)/=n .or. size(groups)/=n .or. size(params)/=k) return
        if (present(x_noise)) then
            if (size(x_noise,1)/=n .or. kn<1) return
            if (.not.all(ieee_is_finite(x_noise))) return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(time)) .or. &
            .not.all(ieee_is_finite(x_mean)) .or. .not.all(ieee_is_finite(x_scale)) .or. &
            .not.all(ieee_is_finite(x_smooth)) .or. .not.all(ieee_is_finite(params))) return

        allocate(sc(n),sm(n),no(n),res(n),idx(n),done(n))
        ! Prevent exponential overflow/underflow or products outside a useful
        ! optimizable range. Rejected proposals are handled by the line search.
        res=y-matmul(x_mean,params(1:km))
        sc=matmul(x_scale,params(km+1:km+ks))
        sm=matmul(x_smooth,params(km+ks+1:km+ks+ku))
        no=0.0_dp
        if (kn>0) no=matmul(x_noise,params(km+ks+ku+1:k))
        if (any(abs(sc)>50.0_dp) .or. any(abs(sm)>50.0_dp) .or. &
            any(abs(no)>50.0_dp)) return
        sc=exp(sc); sm=exp(sm)
        no=exp(no)
        if (.not.all(ieee_is_finite(sc)) .or. .not.all(ieee_is_finite(sm)) .or. &
            .not.all(ieee_is_finite(res))) return

        llf=0.0_dp
        done=.false.
        do ga=1,n
            if (done(ga)) cycle
            m=0
            do i=ga,n
                if (groups(i)/=groups(ga)) cycle
                m=m+1
                idx(m)=i
                done(i)=.true.
            end do
            allocate(cm(m,m),signal_cm(m,m),ch(m,m),ci(m,m),rhs(m),inv_rhs(m),z(m),q(m,m))
            cm=process_gaussian_covariance(time(idx(1:m)),sc(idx(1:m)),sm(idx(1:m)),info)
            if (info/=0) then
                status=1
                llf=-huge(1.0_dp)
                return
            end if
            signal_cm=cm
            if (kn>0) then
                do i=1,m
                    cm(i,i)=cm(i,i)+no(idx(i))**2
                end do
            end if
            call cholesky_factor(cm,ch,info)
            if (info/=0) then
                status=2
                llf=-huge(1.0_dp)
                return
            end if
            rhs=res(idx(1:m))
            call cholesky_solve(ch,rhs,z)
            llf=llf-sum(log(diagonal(ch)))-half*dot_product(rhs,z)
            gradient(1:km)=gradient(1:km)+matmul(transpose(x_mean(idx(1:m),:)),z)

            ! Q = Sigma^-1 * (res res^T - Sigma) * Sigma^-1.
            ! The score for a covariance parameter a is trace(Q dSigma/da)/2.
            do j=1,m
                inv_rhs=0.0_dp
                inv_rhs(j)=1.0_dp
                call cholesky_solve(ch,inv_rhs,ci(:,j))
            end do
            do j=1,m
                do i=1,m
                    q(i,j)=z(i)*z(j)-ci(i,j)
                end do
            end do

            do i=1,m
                ic=idx(i)
                weighted=0.0_dp
                do j=1,m
                    weighted=weighted+q(i,j)*signal_cm(i,j)
                end do
                gradient(km+1:km+ks)=gradient(km+1:km+ks)+ &
                    weighted*x_scale(ic,:)
            end do

            do i=1,m
                ic=idx(i)
                weighted=0.0_dp
                do j=1,m
                    avg=half*(sm(ic)+sm(idx(j)))
                    dt=time(ic)-time(idx(j))
                    ! d log C_ij/d log u_i, taking the other u fixed.
                    dlog_smooth=0.25_dp+sm(ic)*(-0.25_dp/avg+dt*dt/(4.0_dp*avg*avg))
                    weighted=weighted+q(i,j)*signal_cm(i,j)*dlog_smooth
                end do
                gradient(km+ks+1:km+ks+ku)=gradient(km+ks+1:km+ks+ku)+ &
                    weighted*x_smooth(ic,:)
            end do
            if (kn>0) then
                do i=1,m
                    ic=idx(i)
                    gradient(km+ks+ku+1:k)=gradient(km+ks+ku+1:k)+ &
                        q(i,i)*no(ic)**2*x_noise(ic,:)
                end do
            end if
            deallocate(cm,signal_cm,ch,ci,rhs,inv_rhs,z,q)
        end do
        if (.not.ieee_is_finite(llf) .or. .not.all(ieee_is_finite(gradient))) then
            status=2
            llf=-huge(1.0_dp)
            gradient=0.0_dp
            return
        end if
        status=0
    end subroutine process_mle_evaluate

    function process_mle_loglike(y, x_mean, x_scale, x_smooth, time, groups, params, x_noise, status) result(llf)
        !! Log likelihood, excluding the -n*log(2*pi)/2 constant, as in Python.
        real(dp), intent(in) :: y(:)             !! response (n)
        real(dp), intent(in) :: x_mean(:,:)      !! mean covariates (n,km)
        real(dp), intent(in) :: x_scale(:,:)     !! log-scale covariates (n,ks)
        real(dp), intent(in) :: x_smooth(:,:)    !! log-smooth covariates (n,ku)
        real(dp), intent(in) :: time(:)          !! time (n)
        integer, intent(in) :: groups(:)         !! group identifiers (n)
        real(dp), intent(in) :: params(:)        !! packed parameters (km+ks+ku+[kn])
        real(dp), intent(in), optional :: x_noise(:,:) !! log-noise covariates (n,kn)
        integer, intent(out), optional :: status !! 0 success; nonzero invalid/singular
        real(dp) :: llf                       !! evaluated log likelihood
        real(dp), allocatable :: gradient(:)
        integer :: info
        call process_mle_evaluate(y,x_mean,x_scale,x_smooth,time,groups,params, &
                                  llf,gradient,info,x_noise)
        if (present(status)) status=info
    end function process_mle_loglike

    function process_mle_score(y, x_mean, x_scale, x_smooth, time, groups, params, x_noise, status) result(score)
        !! Analytic gradient in the same packed coefficient order.
        real(dp), intent(in) :: y(:)             !! response (n)
        real(dp), intent(in) :: x_mean(:,:)      !! mean covariates (n,km)
        real(dp), intent(in) :: x_scale(:,:)     !! log-scale covariates (n,ks)
        real(dp), intent(in) :: x_smooth(:,:)    !! log-smooth covariates (n,ku)
        real(dp), intent(in) :: time(:)          !! time (n)
        integer, intent(in) :: groups(:)         !! group identifiers (n)
        real(dp), intent(in) :: params(:)        !! packed parameters
        real(dp), intent(in), optional :: x_noise(:,:) !! log-noise design
        integer, intent(out), optional :: status !! success code
        real(dp), allocatable :: score(:)       !! gradient of log likelihood
        real(dp) :: llf
        integer :: info
        call process_mle_evaluate(y,x_mean,x_scale,x_smooth,time,groups,params, &
                                  llf,score,info,x_noise)
        if (present(status)) status=info
        if (info/=0) score=ieee_value(0.0_dp,ieee_quiet_nan)
    end function process_mle_score

    function process_mle_fit(y,x_mean,x_scale,x_smooth,time,groups,x_noise, &
                              start_params,maxiter,gtol) result(fit)
        !! BFGS MLE for independent groups of nonstationary Gaussian processes.
        !! Fits latent scaling/smoothing and optional white-noise models jointly.
        real(dp), intent(in) :: y(:)                   !! observed response (n)
        real(dp), intent(in) :: x_mean(:,:)            !! mean design matrix (n,km)
        real(dp), intent(in) :: x_scale(:,:)           !! log-scale design matrix (n,ks)
        real(dp), intent(in) :: x_smooth(:,:)          !! log-smooth design matrix (n,ku)
        real(dp), intent(in) :: time(:)                !! time index (n)
        integer, intent(in) :: groups(:)               !! integer group identifier (n)
        real(dp), intent(in), optional :: x_noise(:,:) !! log-noise design matrix (n,kn)
        real(dp), intent(in), optional :: start_params(:) !! initial coefficients (default OLS + zeros)
        integer, intent(in), optional :: maxiter       !! maximum accepted BFGS steps (default 300)
        real(dp), intent(in), optional :: gtol         !! score infinity-norm tolerance (default 1e-6)
        type(process_mle_results) :: fit
        type(regression_results) :: initial
        real(dp), allocatable :: theta(:), candidate(:), score(:), grad_new(:), direction(:), &
                                 delta(:),dy(:), h(:,:), hv(:), cov_info(:,:)
        real(dp) :: ll,trial_ll,step,slope,ys,ytv,tol, relimp
        integer :: n,km,ks,ku,kn,k,limit,it,ls,info,i,j
        logical :: accepted
        n=size(y); km=size(x_mean,2); ks=size(x_scale,2); ku=size(x_smooth,2)
        kn=0
        if (present(x_noise)) kn=size(x_noise,2)
        k=km+ks+ku+kn
        fit%nobs=n
        fit%ngroups=count_groups(groups)
        if (n<2 .or. km<1 .or. ks<1 .or. ku<1 .or. k>=n) then
            fit%message='Insufficient data or missing design columns'
            return
        end if
        if (size(x_mean,1)/=n .or. size(x_scale,1)/=n .or. &
            size(x_smooth,1)/=n .or. size(time)/=n .or. size(groups)/=n) then
            fit%message='Nonconforming ProcessMLE design, time or group dimensions'
            return
        end if
        if (present(x_noise)) then
            if (kn<1 .or. size(x_noise,1)/=n) then
                fit%message='Invalid observation-noise design dimensions'
                return
            end if
        end if
        limit=300
        if (present(maxiter)) limit=maxiter
        tol=1.0e-6_dp
        if (present(gtol)) tol=gtol
        if (limit<1 .or. .not.ieee_is_finite(tol) .or. tol<=0.0_dp) then
            fit%message='maxiter and gtol must be positive'
            return
        end if
        allocate(theta(k),candidate(k),direction(k),h(k,k),hv(k),dy(k),delta(k))
        if (present(start_params)) then
            if (size(start_params)/=k) then
                fit%message='start_params length must equal total number of coefficients'
                return
            end if
            theta=start_params
        else
            ! Exactly the Python ProcessMLE default: OLS mean estimates and
            ! zero log covariance parameters.
            initial=ols(y,x_mean)
            if (initial%status/=0 .or. initial%rank/=km) then
                fit%message='OLS initialization failed or mean matrix lacks full rank'
                return
            end if
            theta=0.0_dp
            theta(1:km)=initial%params
        end if
        call process_mle_evaluate(y,x_mean,x_scale,x_smooth,time,groups,theta, &
                                  ll,score,info,x_noise)
        if (info/=0) then
            fit%message='Starting parameters give invalid or singular covariance'
            return
        end if
        h=0.0_dp
        do i=1,k
            h(i,i)=1.0_dp
        end do
        fit%message='Maximum iterations reached'
        do it=1,limit
            fit%gradient_inf_norm=maxval(abs(score))
            if (fit%gradient_inf_norm<=tol) then
                fit%converged=.true.
                exit
            end if
            direction=matmul(h,score)  ! gradient ascent, h is inverse negative Hessian
            slope=dot_product(score,direction)
            if (.not.ieee_is_finite(slope) .or. slope<=1.0e-12_dp*dot_product(score,score)) then
                h=0.0_dp
                do i=1,k
                    h(i,i)=1.0_dp
                end do
                direction=score
                slope=dot_product(score,direction)
            end if
            step=1.0_dp
            accepted=.false.
            do ls=1,45
                candidate=theta+step*direction
                call process_mle_evaluate(y,x_mean,x_scale,x_smooth,time,groups,candidate, &
                                          trial_ll,grad_new,info,x_noise)
                if (info==0) then
                    if (trial_ll>=ll+1.0e-4_dp*step*slope) then
                        accepted=.true.
                        exit
                    end if
                end if
                step=step*half
            end do
            if (.not.accepted) then
                fit%message='BFGS line search could not improve the log likelihood'
                exit
            end if
            delta=candidate-theta
            dy=score-grad_new
            ys=dot_product(dy,delta)
            if (ys>1.0e-12_dp*sqrt(dot_product(dy,dy)*dot_product(delta,delta))) then
                hv=matmul(h,dy)
                ytv=dot_product(dy,hv)
                do j=1,k
                    do i=1,k
                        h(i,j)=h(i,j)+(1.0_dp+ytv/ys)*delta(i)*delta(j)/ys &
                               -(delta(i)*hv(j)+hv(i)*delta(j))/ys
                    end do
                end do
            else
                h=0.0_dp
                do i=1,k
                    h(i,i)=1.0_dp
                end do
            end if
            relimp=(trial_ll-ll)/(1.0_dp+abs(ll))
            theta=candidate
            score=grad_new
            ll=trial_ll
            fit%iterations=it
            fit%gradient_inf_norm=maxval(abs(score))
            if (fit%gradient_inf_norm<=tol .or. &
                (relimp<=tol*1.0e-2_dp .and. fit%gradient_inf_norm<=sqrt(tol))) then
                fit%converged=.true.
                exit
            end if
        end do
        fit%params=theta
        fit%mean_params=theta(1:km)
        fit%scale_params=theta(km+1:km+ks)
        fit%smooth_params=theta(km+ks+1:km+ks+ku)
        fit%noise_params=theta(km+ks+ku+1:k)
        fit%fittedvalues=matmul(x_mean,fit%mean_params)
        fit%resid=y-fit%fittedvalues
        fit%score=score
        fit%llf=ll
        ! Python ProcessMLE loglike omits -n/2 log(2 pi), so we add it here
        ! for information criteria on the usual normalized Gaussian scale.
        fit%aic=-2.0_dp*ll+real(n,dp)*log(2.0_dp*acos(-1.0_dp))+2.0_dp*real(k,dp)
        fit%bic=-2.0_dp*ll+real(n,dp)*log(2.0_dp*acos(-1.0_dp))+real(k,dp)*log(real(n,dp))
        call observed_covariance(y,x_mean,x_scale,x_smooth,time,groups,theta, &
                                 fit%cov_params,fit%bse,x_noise)
        if (fit%converged) then
            fit%status=0
            fit%message='ok'
        else
            fit%status=2
        end if
    end function process_mle_fit

    function process_results_predict(fit,x_mean) result(pred)
        class(process_mle_results), intent(in) :: fit !! stored MLE coefficients
        real(dp), intent(in) :: x_mean(:,:)         !! new mean covariates (m,km)
        real(dp), allocatable :: pred(:)            !! predicted mean for m observations
        allocate(pred(size(x_mean,1)))
        pred=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not.allocated(fit%mean_params)) return
        if (size(x_mean,2)/=size(fit%mean_params)) return
        pred=matmul(x_mean,fit%mean_params)
    end function process_results_predict

    function process_results_covariance(fit,time,x_scale,x_smooth,status) result(cov)
        !! Latent covariance only; no independent measurement-noise variance.
        class(process_mle_results), intent(in) :: fit !! ProcessMLE fitted result
        real(dp), intent(in) :: time(:)               !! requested time points
        real(dp), intent(in) :: x_scale(:,:)          !! matching log-scale design
        real(dp), intent(in) :: x_smooth(:,:)         !! matching log-smooth design
        integer, intent(out), optional :: status     !! zero on valid covariance
        real(dp), allocatable :: cov(:,:)             !! covariance at requested times
        integer :: info,n
        n=size(time)
        allocate(cov(n,n))
        cov=0.0_dp
        if (present(status)) status=1
        if (.not.allocated(fit%scale_params) .or. .not.allocated(fit%smooth_params)) return
        if (size(x_scale,1)/=n .or. size(x_smooth,1)/=n .or. &
            size(x_scale,2)/=size(fit%scale_params) .or. &
            size(x_smooth,2)/=size(fit%smooth_params)) return
        cov=process_gaussian_covariance(time,exp(matmul(x_scale,fit%scale_params)), &
                                        exp(matmul(x_smooth,fit%smooth_params)),info)
        if (present(status)) status=info
    end function process_results_covariance

    subroutine observed_covariance(y,x_mean,x_scale,x_smooth,time,groups,theta,cov,bse,x_noise)
        !! Invert centered-difference observed information when positive definite.
        real(dp), intent(in) :: y(:)               !! observed response
        real(dp), intent(in) :: x_mean(:,:)        !! mean design
        real(dp), intent(in) :: x_scale(:,:)       !! scale design
        real(dp), intent(in) :: x_smooth(:,:)      !! smooth design
        real(dp), intent(in) :: time(:)            !! group times
        integer, intent(in) :: groups(:)           !! group IDs
        real(dp), intent(in) :: theta(:)          !! fitted packed parameters
        real(dp), allocatable, intent(out) :: cov(:,:) !! covariance of fitted coefficients
        real(dp), allocatable, intent(out) :: bse(:)   !! standard errors
        real(dp), intent(in), optional :: x_noise(:,:) !! noise design
        real(dp), allocatable :: zp(:),zm(:),u(:),ch(:,:),rhs(:)
        real(dp) :: ll,h
        integer :: k,j,i,info
        k=size(theta)
        allocate(cov(k,k),bse(k),u(k),rhs(k))
        cov=ieee_value(0.0_dp,ieee_quiet_nan)
        bse=ieee_value(0.0_dp,ieee_quiet_nan)
        allocate(ch(k,k))
        ch=0.0_dp
        do j=1,k
            h=1.0e-5_dp*(1.0_dp+abs(theta(j)))
            u=theta; u(j)=theta(j)+h
            call process_mle_evaluate(y,x_mean,x_scale,x_smooth,time,groups,u,ll,zp,info,x_noise)
            if (info/=0) return
            u(j)=theta(j)-h
            call process_mle_evaluate(y,x_mean,x_scale,x_smooth,time,groups,u,ll,zm,info,x_noise)
            if (info/=0) return
            ch(:,j)=-(zp-zm)/(2.0_dp*h)
        end do
        ch=half*(ch+transpose(ch))
        block
            real(dp), allocatable :: chol(:,:),inverse(:,:)
            allocate(chol(k,k),inverse(k,k))
            call cholesky_factor(ch,chol,info)
            if (info/=0) return
            do j=1,k
                rhs=0.0_dp
                rhs(j)=1.0_dp
                call cholesky_solve(chol,rhs,inverse(:,j))
            end do
            cov=half*(inverse+transpose(inverse))
            do i=1,k
                if (cov(i,i)>0.0_dp) bse(i)=sqrt(cov(i,i))
            end do
        end block
    end subroutine observed_covariance

    subroutine cholesky_factor(a,l,info)
        !! Cholesky of symmetric positive definite a; no external LAPACK.
        real(dp), intent(in) :: a(:,:)   !! n-by-n symmetric covariance
        real(dp), intent(out) :: l(:,:)  !! lower Cholesky factor
        integer, intent(out) :: info     !! zero success, one not positive definite
        integer :: i,j,k,n
        real(dp) :: s
        n=size(a,1)
        info=1
        l=0.0_dp
        do j=1,n
            s=a(j,j)
            do k=1,j-1
                s=s-l(j,k)*l(j,k)
            end do
            if (.not.ieee_is_finite(s) .or. s<=1.0e-14_dp*max(1.0_dp,a(j,j))) return
            l(j,j)=sqrt(s)
            do i=j+1,n
                s=a(i,j)
                do k=1,j-1
                    s=s-l(i,k)*l(j,k)
                end do
                l(i,j)=s/l(j,j)
            end do
        end do
        info=0
    end subroutine cholesky_factor

    subroutine cholesky_solve(l,b,x)
        !! Solve L L^T x=b, with positive diagonal of L.
        real(dp), intent(in) :: l(:,:) !! lower Cholesky factor
        real(dp), intent(in) :: b(:)   !! right-hand side
        real(dp), intent(out) :: x(:)  !! solution to covariance system
        integer :: n,i,j
        n=size(b)
        x=b
        do i=1,n
            do j=1,i-1
                x(i)=x(i)-l(i,j)*x(j)
            end do
            x(i)=x(i)/l(i,i)
        end do
        do i=n,1,-1
            do j=i+1,n
                x(i)=x(i)-l(j,i)*x(j)
            end do
            x(i)=x(i)/l(i,i)
        end do
    end subroutine cholesky_solve

    function diagonal(x) result(d)
        real(dp), intent(in) :: x(:,:) !! square matrix
        real(dp), allocatable :: d(:)  !! diagonal vector
        integer :: i
        allocate(d(size(x,1)))
        do i=1,size(d)
            d(i)=x(i,i)
        end do
    end function diagonal

    function count_groups(groups) result(ng)
        integer, intent(in) :: groups(:) !! group labels (n)
        integer :: ng,i
        ng=0
        do i=1,size(groups)
            if (.not.any(groups(1:i-1)==groups(i))) ng=ng+1
        end do
    end function count_groups

end module statsmodels_process_regression
