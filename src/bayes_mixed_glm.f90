! SPDX-License-Identifier: MIT
! Bayesian generalized linear mixed models (statsmodels bayes_mixed_glm subset).
! Independent Gaussian random-effect realizations with shared log-SD classes.
! Maximum a posteriori mode / Laplace covariance (fit_map), not fit_vb.
module statsmodels_bayes_mixed_glm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    public :: bayes_mixed_glm_map, binomial_bayes_mixed_glm_fit, poisson_bayes_mixed_glm_fit
    public :: bayes_mixed_glm_results

    type :: bayes_mixed_glm_results
        real(dp), allocatable :: params(:)             !! [fixed effects, log random SD, random effects]
        real(dp), allocatable :: fe_mean(:)            !! MAP fixed effects (p)
        real(dp), allocatable :: vcp_mean(:)           !! MAP log random-effect standard deviations (nc)
        real(dp), allocatable :: vc_mean(:)            !! MAP random-effect realizations (q)
        real(dp), allocatable :: random_sd(:)          !! exp(vcp_mean)
        real(dp), allocatable :: cov_params(:,:)       !! inverse negative posterior Hessian (Laplace)
        real(dp), allocatable :: bse(:)                !! Laplace posterior standard deviations
        real(dp), allocatable :: fittedvalues(:)       !! conditional fitted means (n)
        real(dp) :: logposterior=0.0_dp                !! log posterior, additive normalizing constant omitted
        real(dp) :: gradient_norm=0.0_dp               !! infinity norm of negative posterior gradient
        integer :: nobs=0                            !! observation count
        integer :: n_fe=0                            !! fixed-effects count
        integer :: n_vc=0                            !! random-effect realizations
        integer :: n_vcp=0                           !! independent random variance classes
        integer :: iterations=0                       !! Newton iteration count
        integer :: status=1                           !! 0 success, 1 invalid, 2 optimizer, 3 covariance
        logical :: converged=.false.                 !! optimizer convergence
        character(len=8) :: family=''                  !! binomial or poisson
        character(len=160) :: message='Not fitted'     !! fit diagnostics
    contains
        procedure :: predict => bayes_mixed_predict
    end type bayes_mixed_glm_results
contains
    function binomial_bayes_mixed_glm_fit(y,x,z,ident,fe_p,vcp_p,max_iter,tol,offset) result(res)
        !! Bernoulli-logit Bayesian GLMM posterior mode (statsmodels fit_map).
        real(dp), intent(in) :: y(:)                    !! binary 0/1 response (n)
        real(dp), intent(in) :: x(:,:)                  !! fixed-effect predictors (n,p)
        real(dp), intent(in) :: z(:,:)                  !! random-effect predictors (n,q)
        integer, intent(in) :: ident(:)                 !! variance-class labels for z columns, 0:K-1
        real(dp), intent(in), optional :: fe_p          !! SD of normal prior on fixed effects, default 2
        real(dp), intent(in), optional :: vcp_p         !! SD of prior on log random SD, default 1
        integer, intent(in), optional :: max_iter       !! optimizer iterations, default 250
        real(dp), intent(in), optional :: tol           !! gradient tolerance, default 1e-6
        real(dp), intent(in), optional :: offset(:)     !! additive link-scale offset (n)
        type(bayes_mixed_glm_results) :: res
        res=bayes_mixed_glm_map(y,x,z,ident,'binomial',fe_p,vcp_p,max_iter,tol,offset)
    end function binomial_bayes_mixed_glm_fit

    function poisson_bayes_mixed_glm_fit(y,x,z,ident,fe_p,vcp_p,max_iter,tol,offset) result(res)
        !! Poisson-log Bayesian GLMM posterior mode (statsmodels fit_map).
        real(dp), intent(in) :: y(:)                    !! nonnegative integer count response (n)
        real(dp), intent(in) :: x(:,:)                  !! fixed-effect predictors (n,p)
        real(dp), intent(in) :: z(:,:)                  !! random-effect predictors (n,q)
        integer, intent(in) :: ident(:)                 !! variance-class labels for z columns, 0:K-1
        real(dp), intent(in), optional :: fe_p          !! SD of normal prior on fixed effects, default 2
        real(dp), intent(in), optional :: vcp_p         !! SD of prior on log random SD, default 1
        integer, intent(in), optional :: max_iter       !! optimizer iterations, default 250
        real(dp), intent(in), optional :: tol           !! gradient tolerance, default 1e-6
        real(dp), intent(in), optional :: offset(:)     !! additive link-scale offset (n)
        type(bayes_mixed_glm_results) :: res
        res=bayes_mixed_glm_map(y,x,z,ident,'poisson',fe_p,vcp_p,max_iter,tol,offset)
    end function poisson_bayes_mixed_glm_fit

    function bayes_mixed_glm_map(y,x,z,ident,family,fe_p,vcp_p,max_iter,tol,offset) result(res)
        !! MAP estimation with Laplace covariance of joint (beta, log SD, random effects) posterior.
        real(dp), intent(in) :: y(:)                     !! response (n)
        real(dp), intent(in) :: x(:,:)                   !! fixed-effect design matrix (n,p)
        real(dp), intent(in) :: z(:,:)                   !! independent random-effect design (n,q)
        integer, intent(in) :: ident(:)                  !! variance class of each z column, 0..K-1
        character(len=*), intent(in) :: family           !! 'binomial' or 'poisson'
        real(dp), intent(in), optional :: fe_p           !! prior fixed coefficient SD, default 2
        real(dp), intent(in), optional :: vcp_p          !! log random SD prior SD, default 1
        integer, intent(in), optional :: max_iter        !! maximum damped Newton steps, default 250
        real(dp), intent(in), optional :: tol            !! convergence tolerance, default 1e-6
        real(dp), intent(in), optional :: offset(:)      !! additive linear predictor offset (n)
        type(bayes_mixed_glm_results) :: res
        integer :: n,p,q,nc,np,it,maxit,j,a,substep,ls,mode
        real(dp) :: fesd,vcsd,tolerance,value,newvalue,lambda,alpha,gd,gradnorm
        real(dp), allocatable :: par(:),trial(:),g(:),gnew(:),h(:,:),hd(:,:),direction(:),baseoffset(:)
        real(dp), allocatable :: inv(:,:),chol(:,:),start(:),best(:)
        real(dp) :: bestvalue
        logical :: ok,accepted,finish
        n=size(y); p=size(x,2); q=size(z,2)
        res%nobs=n; res%n_fe=p; res%n_vc=q
        if (n<2 .or. p<1 .or. q<1 .or. size(x,1)/=n .or. size(z,1)/=n .or. size(ident)/=q) then
            res%message='Expected response(n), fixed design(n,p), random design(n,q), ident(q)'
            return
        end if
        if (any(ident<0)) then
            res%message='Random-effect ident labels must start at zero'
            return
        end if
        nc=maxval(ident)+1
        res%n_vcp=nc
        if (nc>q) then
            res%message='Variance-class labels must be contiguous 0..K-1'
            return
        end if
        do a=0,nc-1
            if (.not.any(ident==a)) then
                res%message='Variance-class labels must be contiguous 0..K-1'
                return
            end if
        end do
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x)) .or. &
            .not.all(ieee_is_finite(z))) then
            res%message='Nonfinite observation, fixed predictor, or random predictor'
            return
        end if
        res%family=trim(family)
        select case(trim(family))
        case('binomial')
            if (any(abs(y-anint(y))>1.0e-9_dp) .or. any(y<0.0_dp) .or. any(y>1.0_dp)) then
                res%message='Binomial family expects 0/1 responses'
                return
            end if
        case('poisson')
            if (any(y<0.0_dp) .or. any(abs(y-anint(y))>1.0e-9_dp)) then
                res%message='Poisson family expects nonnegative integer responses'
                return
            end if
        case default
            res%message='Family must be binomial or poisson'
            return
        end select
        fesd=2.0_dp
        if (present(fe_p)) fesd=fe_p
        vcsd=1.0_dp
        if (present(vcp_p)) vcsd=vcp_p
        tolerance=1.0e-6_dp
        if (present(tol)) tolerance=tol
        maxit=250
        if (present(max_iter)) maxit=max_iter
        if (.not.ieee_is_finite(fesd) .or. .not.ieee_is_finite(vcsd) .or. &
            .not.ieee_is_finite(tolerance) .or. fesd<=0.0_dp .or. vcsd<=0.0_dp .or. &
            tolerance<=0.0_dp .or. maxit<1) then
            res%message='Invalid prior SD or optimizer setting'
            return
        end if
        allocate(baseoffset(n))
        baseoffset=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Offset must have one element per observation'
                return
            end if
            if (.not.all(ieee_is_finite(offset))) then
                res%message='Nonfinite offset'
                return
            end if
            baseoffset=offset
        end if
        np=p+nc+q
        allocate(par(np),trial(np),g(np),gnew(np),h(np,np),hd(np,np),direction(np),best(np),start(np))
        bestvalue=huge(1.0_dp)
        ! Two deterministic initializations reduce sensitivity to nonlinear variance priors.
        do mode=1,2
            start=0.0_dp
            if (mode==1) then
                start(p+1:p+nc)=-0.25_dp
            else
                start(p+1:p+nc)=0.4_dp
                ! Random effect score at beta=0 nudges this start away from the collapsed mode.
                do j=1,q
                    if (trim(family)=='binomial') then
                        start(p+nc+j)=0.1_dp*dot_product(z(:,j),y-0.5_dp)/ &
                            max(1.0_dp,dot_product(z(:,j),z(:,j)))
                    else
                        start(p+nc+j)=0.1_dp*dot_product(z(:,j),y-1.0_dp)/ &
                            max(1.0_dp,dot_product(z(:,j),z(:,j)))
                    end if
                end do
            end if
            par=start
            call posterior(par,value,g,h)
            finish=.false.
            do it=1,maxit
                gradnorm=maxval(abs(g))
                if (gradnorm<tolerance) then
                    finish=.true.
                    exit
                end if
                lambda=0.0_dp
                accepted=.false.
                do substep=1,24
                    hd=h
                    do j=1,np
                        hd(j,j)=hd(j,j)+lambda
                    end do
                    call cholesky(hd,chol,ok)
                    if (.not.ok) then
                        lambda=max(0.0001_dp,10.0_dp*max(lambda,0.00001_dp))
                        cycle
                    end if
                    direction=-solve_cholesky(chol,g)
                    gd=dot_product(g,direction)
                    if (gd>=0.0_dp) then
                        lambda=max(0.0001_dp,10.0_dp*max(lambda,0.00001_dp))
                        cycle
                    end if
                    alpha=1.0_dp
                    do ls=1,35
                        trial=par+alpha*direction
                        if (maxval(abs(trial(p+1:p+nc)))>16.0_dp .or. &
                            maxval(abs(trial))>500.0_dp) then
                            alpha=alpha/2.0_dp
                            cycle
                        end if
                        call posterior(trial,newvalue,gnew)
                        if (newvalue<=value+1.0e-4_dp*alpha*gd) then
                            accepted=.true.
                            exit
                        end if
                        alpha=alpha/2.0_dp
                    end do
                    if (accepted) exit
                    lambda=max(0.0001_dp,10.0_dp*max(lambda,0.00001_dp))
                end do
                if (.not.accepted) exit
                par=trial
                value=newvalue
                call posterior(par,value,g,h)
                if (maxval(abs(g))<tolerance) then
                    finish=.true.
                    exit
                end if
                if (abs(alpha*gd)<1.0e-12_dp .and. maxval(abs(g))<10.0_dp*tolerance) then
                    finish=.true.
                    exit
                end if
            end do
            if (value<bestvalue .and. all(ieee_is_finite(par))) then
                best=par; bestvalue=value
                res%iterations=it
                res%converged=finish
            end if
        end do
        par=best
        call posterior(par,value,g,h)
        res%gradient_norm=maxval(abs(g))
        if (.not.res%converged .and. res%gradient_norm<=10.0_dp*tolerance) res%converged=.true.
        if (.not.res%converged) then
            res%status=2
            res%message='MAP optimizer did not converge to the specified gradient tolerance'
        else
            res%status=0
            res%message='MAP optimizer converged'
        end if
        res%params=par
        res%fe_mean=par(1:p)
        res%vcp_mean=par(p+1:p+nc)
        res%vc_mean=par(p+nc+1:np)
        res%random_sd=exp(res%vcp_mean)
        res%logposterior=-value
        res%fittedvalues=matmul(x,res%fe_mean)+matmul(z,res%vc_mean)+baseoffset
        if (trim(family)=='binomial') then
            res%fittedvalues=1.0_dp/(1.0_dp+exp(-max(-40.0_dp,min(40.0_dp,res%fittedvalues))))
        else
            res%fittedvalues=exp(min(40.0_dp,res%fittedvalues))
        end if
        inv=matrix_inverse(h,ok)
        if (ok) then
            res%cov_params=inv
            res%bse=sqrt(max(0.0_dp,[(inv(j,j),j=1,np)]))
        else
            res%status=3
            res%message='MAP found, but Laplace posterior Hessian is singular'
        end if
    contains
        subroutine posterior(theta,obj,grad,hessian)
            real(dp), intent(in) :: theta(:)            !! [beta, log SD, random effects]
            real(dp), intent(out) :: obj                !! negative log posterior
            real(dp), intent(out) :: grad(:)            !! gradient of negative log posterior
            real(dp), intent(out), optional :: hessian(:,:) !! observed negative posterior Hessian
            integer :: i,j,k,a,iu,jv
            real(dp) :: eta,mu,w,logsd,precision,vc
            real(dp), allocatable :: linear(:),residual(:),weight(:)
            linear=matmul(x,theta(1:p))+matmul(z,theta(p+nc+1:np))+baseoffset
            allocate(residual(n),weight(n))
            obj=0.0_dp
            do i=1,n
                eta=linear(i)
                if (trim(family)=='binomial') then
                    if (eta>0.0_dp) then
                        mu=1.0_dp/(1.0_dp+exp(-eta))
                    else
                        mu=exp(eta)/(1.0_dp+exp(eta))
                    end if
                    obj=obj+max(0.0_dp,eta)+log(1.0_dp+exp(-abs(eta)))-y(i)*eta
                    weight(i)=max(1.0e-12_dp,mu*(1.0_dp-mu))
                else
                    mu=exp(min(40.0_dp,eta))
                    obj=obj+mu-y(i)*eta+log_gamma(y(i)+1.0_dp)
                    weight(i)=mu
                end if
                residual(i)=mu-y(i)
            end do
            obj=obj+0.5_dp*sum(theta(1:p)**2)/(fesd*fesd)
            obj=obj+0.5_dp*sum(theta(p+1:p+nc)**2)/(vcsd*vcsd)
            grad=0.0_dp
            grad(1:p)=matmul(transpose(x),residual)+theta(1:p)/(fesd*fesd)
            grad(p+nc+1:np)=matmul(transpose(z),residual)
            grad(p+1:p+nc)=theta(p+1:p+nc)/(vcsd*vcsd)
            do j=1,q
                a=ident(j)+1
                logsd=theta(p+a)
                precision=exp(-2.0_dp*logsd)
                vc=theta(p+nc+j)
                obj=obj+logsd+0.5_dp*precision*vc*vc
                grad(p+a)=grad(p+a)+1.0_dp-precision*vc*vc
                grad(p+nc+j)=grad(p+nc+j)+precision*vc
            end do
            if (.not.present(hessian)) return
            hessian=0.0_dp
            do i=1,n
                w=weight(i)
                do j=1,p
                    do k=1,p
                        hessian(j,k)=hessian(j,k)+w*x(i,j)*x(i,k)
                    end do
                    do k=1,q
                        iu=p+nc+k
                        hessian(j,iu)=hessian(j,iu)+w*x(i,j)*z(i,k)
                    end do
                end do
                do j=1,q
                    iu=p+nc+j
                    do k=1,q
                        jv=p+nc+k
                        hessian(iu,jv)=hessian(iu,jv)+w*z(i,j)*z(i,k)
                    end do
                end do
            end do
            do j=1,p
                hessian(j,j)=hessian(j,j)+1.0_dp/(fesd*fesd)
                do k=1,q
                    iu=p+nc+k
                    hessian(iu,j)=hessian(j,iu)
                end do
            end do
            do a=1,nc
                hessian(p+a,p+a)=1.0_dp/(vcsd*vcsd)
            end do
            do j=1,q
                a=ident(j)+1
                logsd=theta(p+a)
                precision=exp(-2.0_dp*logsd)
                vc=theta(p+nc+j)
                hessian(p+a,p+a)=hessian(p+a,p+a)+2.0_dp*precision*vc*vc
                hessian(p+nc+j,p+nc+j)=hessian(p+nc+j,p+nc+j)+precision
                hessian(p+a,p+nc+j)=-2.0_dp*precision*vc
                hessian(p+nc+j,p+a)=hessian(p+a,p+nc+j)
            end do
        end subroutine posterior
    end function bayes_mixed_glm_map

    function bayes_mixed_predict(self,x,z,include_random,offset) result(mu)
        class(bayes_mixed_glm_results), intent(in) :: self !! fitted Bayesian mixed GLM
        real(dp), intent(in) :: x(:,:)                   !! new fixed-effect design (n,p)
        real(dp), intent(in), optional :: z(:,:)         !! new random-effect design (n,q)
        logical, intent(in), optional :: include_random  !! include conditional random-effect modes
        real(dp), intent(in), optional :: offset(:)      !! link-scale offset (n)
        real(dp), allocatable :: mu(:)
        logical :: conditional
        integer :: n
        n=size(x,1)
        if (.not.allocated(self%fe_mean)) error stop 'No Bayesian GLMM fit'
        if (size(x,2)/=self%n_fe) error stop 'Bayesian GLMM predict x has wrong column count'
        conditional=.false.
        if (present(include_random)) conditional=include_random
        mu=matmul(x,self%fe_mean)
        if (conditional) then
            if (.not.present(z)) error stop 'Bayesian GLMM conditional prediction requires z'
            if (size(z,1)/=n .or. size(z,2)/=self%n_vc) error stop 'Bayesian GLMM predict z dimensions'
            mu=mu+matmul(z,self%vc_mean)
        end if
        if (present(offset)) then
            if (size(offset)/=n) error stop 'Bayesian GLMM predict offset dimensions'
            mu=mu+offset
        end if
        if (trim(self%family)=='binomial') then
            mu=1.0_dp/(1.0_dp+exp(-max(-40.0_dp,min(40.0_dp,mu))))
        else
            mu=exp(min(40.0_dp,mu))
        end if
    end function bayes_mixed_predict

    subroutine cholesky(a,l,ok)
        real(dp), intent(in) :: a(:,:)          !! symmetric positive-definite matrix
        real(dp), allocatable, intent(out) :: l(:,:) !! lower triangular factor
        logical, intent(out) :: ok              !! successful factorization
        integer :: i,j,n
        real(dp) :: t
        n=size(a,1)
        allocate(l(n,n)); l=0.0_dp; ok=.false.
        do i=1,n
            do j=1,i
                t=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i==j) then
                    if (t<=1.0e-12_dp) return
                    l(i,j)=sqrt(t)
                else
                    l(i,j)=t/l(j,j)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky

    function solve_cholesky(l,b) result(x)
        real(dp), intent(in) :: l(:,:)       !! lower triangular Cholesky factor
        real(dp), intent(in) :: b(:)         !! right-hand side
        real(dp), allocatable :: x(:),t(:)
        integer :: n,i
        n=size(b)
        allocate(x(n),t(n))
        do i=1,n
            t(i)=(b(i)-dot_product(l(i,1:i-1),t(1:i-1)))/l(i,i)
        end do
        do i=n,1,-1
            x(i)=(t(i)-dot_product(l(i+1:n,i),x(i+1:n)))/l(i,i)
        end do
    end function solve_cholesky

    function matrix_inverse(a,ok) result(inv)
        real(dp), intent(in) :: a(:,:)    !! square symmetric negative posterior Hessian
        logical, intent(out) :: ok        !! inverse exists
        real(dp), allocatable :: inv(:,:),l(:,:),e(:)
        integer :: n,i
        n=size(a,1)
        allocate(inv(n,n),e(n))
        call cholesky(a,l,ok)
        if (.not.ok) return
        do i=1,n
            e=0.0_dp
            e(i)=1.0_dp
            inv(:,i)=solve_cholesky(l,e)
        end do
    end function matrix_inverse
end module statsmodels_bayes_mixed_glm
