! SPDX-License-Identifier: MIT
! Mean-field variational Bayes for BinomialBayesMixedGLM and PoissonBayesMixedGLM.
! Mathematical algorithm corresponds to statsmodels.genmod.bayes_mixed_glm.fit_vb
! (statsmodels 0.14.6).  This is a new independent Fortran implementation.
!
! q(beta, log(sigma), u) = product of independent Gaussians.  Optimizes the
! evidence lower bound (ELBO) with analytic derivatives and safeguarded BFGS.
! Binomial expectations use the same 10-point finite-interval Gauss-Legendre
! quadrature over [-5,5] as statsmodels; Poisson expectations are analytic.
module statsmodels_bayes_mixed_glm_vb
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: sqrt_twopi = 2.5066282746310005024_dp
    real(dp), parameter :: nodes(5) = [ &
        0.14887433898163121088_dp, 0.43339539412924719080_dp, &
        0.67940956829902440623_dp, 0.86506336668898451073_dp, &
        0.97390652851717172008_dp]
    real(dp), parameter :: weights(5) = [ &
        0.29552422471475287017_dp, 0.26926671930999635509_dp, &
        0.21908636251598204399_dp, 0.14945134915058059315_dp, &
        0.06667134430868813759_dp]
    public :: bayes_mixed_glm_vb_fit, binomial_bayes_mixed_glm_vb_fit, &
        poisson_bayes_mixed_glm_vb_fit, bayes_mixed_glm_vb_results, &
        bayes_mixed_glm_vb_elbo

    type :: bayes_mixed_glm_vb_results
        !! Gaussian mean-field variational posterior for mixed GLM coefficients.
        real(dp), allocatable :: params(:)         !! concatenated posterior means [FE, log SD classes, RE]
        real(dp), allocatable :: posterior_sd(:)   !! corresponding posterior standard deviations
        real(dp), allocatable :: fe_mean(:)        !! fixed effect posterior mean, p
        real(dp), allocatable :: fe_sd(:)          !! fixed effect posterior SD, p
        real(dp), allocatable :: vcp_mean(:)       !! log random-effect SD posterior mean, nc
        real(dp), allocatable :: vcp_sd(:)         !! log random-effect SD posterior SD, nc
        real(dp), allocatable :: vc_mean(:)        !! random-effect posterior mean, q
        real(dp), allocatable :: vc_sd(:)          !! random-effect posterior SD, q
        real(dp), allocatable :: fitted_mean(:)    !! posterior predictive conditional mean, n
        real(dp) :: elbo=0.0_dp                    !! lower bound, omits parameter-independent constants
        real(dp) :: gradient_norm=huge(1.0_dp)    !! infinity norm of negative ELBO gradient
        integer :: iterations=0                   !! BFGS iterations performed
        integer :: status=1                       !! 0 converged; 1 invalid input; 2 no convergence
        logical :: converged=.false.              !! optimizer converged to tolerance
        character(len=8) :: family=''              !! 'binomial' or 'poisson'
        character(len=160) :: message='Not fitted'
    contains
        procedure :: predict => vb_predict
    end type bayes_mixed_glm_vb_results

contains

    function binomial_bayes_mixed_glm_vb_fit(y,x,z,ident,fe_p,vcp_p,max_iter,tol,start_mean,start_sd,offset) result(res)
        real(dp), intent(in) :: y(:)               !! Bernoulli outcomes (n), 0 or 1
        real(dp), intent(in) :: x(:,:)             !! fixed-effects design (n,p)
        real(dp), intent(in) :: z(:,:)             !! random-effects design (n,q)
        integer, intent(in) :: ident(:)            !! zero-based variance-class labels (q)
        real(dp), intent(in), optional :: fe_p     !! fixed-effect prior SD; default 2
        real(dp), intent(in), optional :: vcp_p    !! log random-effect SD prior SD; default 1
        integer, intent(in), optional :: max_iter  !! maximum BFGS updates; default 800
        real(dp), intent(in), optional :: tol      !! objective gradient tolerance; default 1e-6
        real(dp), intent(in), optional :: start_mean(:) !! optional initial variational means (p+nc+q)
        real(dp), intent(in), optional :: start_sd(:)   !! optional initial posterior SDs (p+nc+q)
        real(dp), intent(in), optional :: offset(:) !! additive observation offset, n
        type(bayes_mixed_glm_vb_results) :: res    !! fitted mean-field approximation
        res=bayes_mixed_glm_vb_fit(y,x,z,ident,'binomial',fe_p,vcp_p,max_iter,tol,start_mean,start_sd,offset)
    end function binomial_bayes_mixed_glm_vb_fit

    function poisson_bayes_mixed_glm_vb_fit(y,x,z,ident,fe_p,vcp_p,max_iter,tol,start_mean,start_sd,offset) result(res)
        real(dp), intent(in) :: y(:)               !! nonnegative integer counts (n)
        real(dp), intent(in) :: x(:,:)             !! fixed-effects design (n,p)
        real(dp), intent(in) :: z(:,:)             !! random-effects design (n,q)
        integer, intent(in) :: ident(:)            !! zero-based variance-class labels (q)
        real(dp), intent(in), optional :: fe_p     !! fixed-effect prior SD; default 2
        real(dp), intent(in), optional :: vcp_p    !! log random-effect SD prior SD; default 1
        integer, intent(in), optional :: max_iter  !! maximum BFGS updates; default 800
        real(dp), intent(in), optional :: tol      !! objective gradient tolerance; default 1e-6
        real(dp), intent(in), optional :: start_mean(:) !! optional variational means (p+nc+q)
        real(dp), intent(in), optional :: start_sd(:)   !! optional posterior SDs (p+nc+q)
        real(dp), intent(in), optional :: offset(:) !! additive observation offset, n
        type(bayes_mixed_glm_vb_results) :: res    !! fitted mean-field approximation
        res=bayes_mixed_glm_vb_fit(y,x,z,ident,'poisson',fe_p,vcp_p,max_iter,tol,start_mean,start_sd,offset)
    end function poisson_bayes_mixed_glm_vb_fit

    function bayes_mixed_glm_vb_fit(y,x,z,ident,family,fe_p,vcp_p,max_iter,tol,start_mean,start_sd,offset) result(res)
        real(dp), intent(in) :: y(:)               !! response (n)
        real(dp), intent(in) :: x(:,:)             !! fixed design (n,p)
        real(dp), intent(in) :: z(:,:)             !! random design (n,q)
        integer, intent(in) :: ident(:)            !! variance-class labels 0..nc-1 (q)
        character(len=*), intent(in) :: family     !! 'binomial' or 'poisson'
        real(dp), intent(in), optional :: fe_p     !! prior SD for beta, default 2
        real(dp), intent(in), optional :: vcp_p    !! prior SD for log random SD, default 1
        integer, intent(in), optional :: max_iter  !! limit of BFGS updates, default 800
        real(dp), intent(in), optional :: tol      !! gradient stopping tolerance, default 1e-6
        real(dp), intent(in), optional :: start_mean(:) !! starting variational means (p+nc+q)
        real(dp), intent(in), optional :: start_sd(:) !! starting variational SDs (p+nc+q)
        real(dp), intent(in), optional :: offset(:) !! extra linear predictor offset, n
        type(bayes_mixed_glm_vb_results) :: res    !! posterior means/SD, ELBO, status
        real(dp), allocatable :: par(:), trial(:), g(:), gt(:), direction(:), h(:,:), &
            sy(:), hy(:), dx(:), off(:)
        real(dp) :: fp, vp, tolerance, f, ft, dotg, alpha, ys, coeff, yhy, oldf, gradnorm
        integer :: n,p,q,nc,k,nd,iter,maxit,i,j,attempt,reset
        logical :: ok, accepted
        res%family=trim(family)
        n=size(y); p=size(x,2); q=size(z,2)
        if (n<2 .or. p<1 .or. q<1 .or. size(x,1)/=n .or. size(z,1)/=n .or. size(ident)/=q) then
            res%message='Need y(n), X(n,p), Z(n,q), ident(q) with positive dimensions'
            return
        end if
        if (any(ident<0)) then
            res%message='ident must be nonnegative'
            return
        end if
        nc=maxval(ident)+1
        if (nc>q) then
            res%message='Too many variance classes'
            return
        end if
        do i=0,nc-1
            if (.not.any(ident==i)) then
                res%message='Variance-class labels must be contiguous from zero'
                return
            end if
        end do
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x)) .or. &
            .not.all(ieee_is_finite(z))) then
            res%message='Nonfinite observations or predictor design'
            return
        end if
        select case(trim(family))
        case('binomial')
            if (any(abs(y)>1.0e-10_dp .and. abs(y-1.0_dp)>1.0e-10_dp)) then
                res%message='Binomial outcomes must equal 0 or 1'
                return
            end if
        case('poisson')
            if (any(y<0.0_dp) .or. any(abs(y-anint(y))>1.0e-9_dp)) then
                res%message='Poisson outcomes must be nonnegative integers'
                return
            end if
        case default
            res%message='Family must be binomial or poisson'
            return
        end select
        fp=2.0_dp; vp=1.0_dp
        if (present(fe_p)) fp=fe_p
        if (present(vcp_p)) vp=vcp_p
        maxit=800; tolerance=1.0e-6_dp
        if (present(max_iter)) maxit=max_iter
        if (present(tol)) tolerance=tol
        if (.not.ieee_is_finite(fp) .or. .not.ieee_is_finite(vp) .or. &
            .not.ieee_is_finite(tolerance) .or. fp<=0.0_dp .or. vp<=0.0_dp .or. &
            tolerance<=0.0_dp .or. maxit<1) then
            res%message='Invalid prior SD or optimizer settings'
            return
        end if
        allocate(off(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Offset length mismatch'
                return
            end if
            if (.not.all(ieee_is_finite(offset))) then
                res%message='Nonfinite offset'
                return
            end if
            off=offset
        end if
        k=p+nc+q; nd=2*k
        if (present(start_mean)) then
            if (size(start_mean)/=k) then
                res%message='start_mean length mismatch'
                return
            end if
            if (.not.all(ieee_is_finite(start_mean))) then
                res%message='Nonfinite start_mean'
                return
            end if
        end if
        if (present(start_sd)) then
            if (size(start_sd)/=k) then
                res%message='start_sd length mismatch'
                return
            end if
            if (.not.all(ieee_is_finite(start_sd)) .or. any(start_sd<=0.0_dp)) then
                res%message='start_sd must be strictly positive and finite'
                return
            end if
        end if
        allocate(par(nd),trial(nd),g(nd),gt(nd),direction(nd),h(nd,nd),sy(nd),hy(nd),dx(nd))
        par=0.0_dp
        par(p+1:p+nc)=-0.25_dp
        par(k+1:nd)=-0.5_dp
        if (present(start_mean)) par(1:k)=start_mean
        if (present(start_sd)) par(k+1:nd)=log(start_sd)
        call vb_objective(y,x,z,ident,family,fp,vp,off,par,f,g,ok)
        if (.not.ok) then
            res%message='Invalid variational starting point'
            return
        end if
        h=0.0_dp
        do i=1,nd
            h(i,i)=1.0_dp
        end do
        reset=0
        do iter=1,maxit
            gradnorm=maxval(abs(g))
            if (gradnorm<=tolerance) exit
            direction=-matmul(h,g)
            dotg=dot_product(g,direction)
            if (dotg>=-1.0e-16_dp*max(1.0_dp,gradnorm)) then
                h=0.0_dp
                do i=1,nd
                    h(i,i)=1.0_dp
                end do
                direction=-g
                dotg=-dot_product(g,g)
                reset=reset+1
            end if
            ! Avoid very large initial steps, particularly for Poisson counts.
            alpha=min(1.0_dp,4.0_dp/max(1.0_dp,maxval(abs(direction))))
            accepted=.false.
            do attempt=1,45
                trial=par+alpha*direction
                if (maxval(abs(trial(k+1:nd)))<12.0_dp .and. maxval(abs(trial))<80.0_dp) then
                    call vb_objective(y,x,z,ident,family,fp,vp,off,trial,ft,gt,ok)
                    if (ok) then
                        if (ft<=f+1.0e-4_dp*alpha*dotg) then
                            accepted=.true.
                            exit
                        end if
                    end if
                end if
                alpha=alpha*0.5_dp
            end do
            if (.not.accepted) exit
            dx=trial-par
            sy=gt-g
            ys=dot_product(sy,dx)
            if (ys>1.0e-13_dp*dot_product(dx,dx)) then
                hy=matmul(h,sy)
                yhy=dot_product(sy,hy)
                coeff=(1.0_dp+yhy/ys)/ys
                do i=1,nd
                    do j=1,nd
                        h(i,j)=h(i,j)+coeff*dx(i)*dx(j) - &
                            (dx(i)*hy(j)+hy(i)*dx(j))/ys
                    end do
                end do
            else
                h=0.0_dp
                do i=1,nd
                    h(i,i)=1.0_dp
                end do
            end if
            oldf=f
            par=trial
            f=ft
            g=gt
            res%iterations=iter
            if (maxval(abs(g))<=tolerance) exit
            if (abs(oldf-f)<1.0e-13_dp*max(1.0_dp,abs(f)) .and. &
                maxval(abs(g))<=10.0_dp*tolerance) exit
        end do
        res%gradient_norm=maxval(abs(g))
        res%converged=res%gradient_norm<=10.0_dp*tolerance
        res%status=2
        res%message='Variational BFGS did not satisfy gradient tolerance'
        if (res%converged) then
            res%status=0
            res%message='Variational BFGS converged'
        end if
        res%elbo=-f
        res%params=par(1:k)
        res%posterior_sd=exp(par(k+1:nd))
        res%fe_mean=res%params(1:p)
        res%fe_sd=res%posterior_sd(1:p)
        res%vcp_mean=res%params(p+1:p+nc)
        res%vcp_sd=res%posterior_sd(p+1:p+nc)
        res%vc_mean=res%params(p+nc+1:k)
        res%vc_sd=res%posterior_sd(p+nc+1:k)
        res%fitted_mean=vb_prediction(family,x,z,res%fe_mean,res%vc_mean,res%fe_sd,res%vc_sd, &
            .true.,.true.,off)
    end function bayes_mixed_glm_vb_fit

    function bayes_mixed_glm_vb_elbo(y,x,z,ident,family,mean,sd,fe_p,vcp_p,offset,grad_mean,grad_logsd,valid) result(elbo)
        !! Return the variational ELBO, optionally its mean/log-SD gradients.
        real(dp), intent(in) :: y(:)              !! response, n
        real(dp), intent(in) :: x(:,:)            !! fixed design, n,p
        real(dp), intent(in) :: z(:,:)            !! random design, n,q
        integer, intent(in) :: ident(:)           !! random-effect class labels, q, zero-based
        character(len=*), intent(in) :: family    !! 'binomial' or 'poisson'
        real(dp), intent(in) :: mean(:)           !! variational means, p+nc+q
        real(dp), intent(in) :: sd(:)             !! variational SDs, p+nc+q, positive
        real(dp), intent(in), optional :: fe_p    !! fixed prior SD, default 2
        real(dp), intent(in), optional :: vcp_p   !! variance-log-SD prior SD, default 1
        real(dp), intent(in), optional :: offset(:) !! optional n-vector of offsets
        real(dp), intent(out), optional :: grad_mean(:)  !! gradient wrt means (same length)
        real(dp), intent(out), optional :: grad_logsd(:) !! gradient wrt log-SDs (same length)
        logical, intent(out), optional :: valid   !! true for a finite valid ELBO
        real(dp) :: elbo                     !! lower bound, or quiet NaN if invalid
        real(dp), allocatable :: par(:), grad(:), off(:)
        real(dp) :: fp,vp,f
        integer :: n,p,q,nc,k
        logical :: ok
        elbo=ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(valid)) valid=.false.
        if (present(grad_mean)) grad_mean=elbo
        if (present(grad_logsd)) grad_logsd=elbo
        n=size(y);p=size(x,2);q=size(z,2)
        if (n<2 .or. p<1 .or. q<1 .or. size(x,1)/=n .or. size(z,1)/=n .or. size(ident)/=q) return
        if (any(ident<0)) return
        nc=maxval(ident)+1
        if (nc>q) return
        if (any([(count(ident==k-1)==0,k=1,nc)])) return
        k=p+nc+q
        if (size(mean)/=k .or. size(sd)/=k .or. any(sd<=0.0_dp)) return
        if (.not.all(ieee_is_finite(mean)) .or. .not.all(ieee_is_finite(sd)) .or. &
            .not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x)) .or. &
            .not.all(ieee_is_finite(z))) return
        if (present(grad_mean)) then
            if (size(grad_mean)/=k) return
        end if
        if (present(grad_logsd)) then
            if (size(grad_logsd)/=k) return
        end if
        select case (trim(family))
        case ('binomial')
            if (any(abs(y)>1.0e-10_dp .and. abs(y-1.0_dp)>1.0e-10_dp)) return
        case ('poisson')
            if (any(y<0.0_dp) .or. any(abs(y-anint(y))>1.0e-9_dp)) return
        case default
            return
        end select
        fp=2.0_dp;vp=1.0_dp
        if (present(fe_p)) fp=fe_p
        if (present(vcp_p)) vp=vcp_p
        if (.not.ieee_is_finite(fp) .or. .not.ieee_is_finite(vp)) return
        if (fp<=0.0_dp .or. vp<=0.0_dp) return
        allocate(off(n),par(2*k),grad(2*k))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) return
            off=offset
        end if
        par(1:k)=mean;par(k+1:)=log(sd)
        call vb_objective(y,x,z,ident,family,fp,vp,off,par,f,grad,ok)
        if (.not.ok) return
        elbo=-f
        if (present(grad_mean)) then
            if (size(grad_mean)==k) grad_mean=-grad(1:k)
        end if
        if (present(grad_logsd)) then
            if (size(grad_logsd)==k) grad_logsd=-grad(k+1:)
        end if
        if (present(valid)) valid=.true.
    end function bayes_mixed_glm_vb_elbo

    subroutine vb_objective(y,x,z,ident,family,fp,vp,off,par,obj,grad,ok)
        !! Evaluate negative ELBO and its analytic gradient wrt [mean,log(SD)].
        real(dp), intent(in) :: y(:)             !! observations (n)
        real(dp), intent(in) :: x(:,:)           !! fixed-effects design (n,p)
        real(dp), intent(in) :: z(:,:)           !! random-effects design (n,q)
        integer, intent(in) :: ident(:)          !! variance-class labels, q
        character(len=*), intent(in) :: family   !! 'binomial' or 'poisson'
        real(dp), intent(in) :: fp                !! fixed-effect prior SD
        real(dp), intent(in) :: vp                !! class log-SD prior SD
        real(dp), intent(in) :: off(:)            !! offsets (n)
        real(dp), intent(in) :: par(:)            !! [means(p+nc+q), log SDs(p+nc+q)]
        real(dp), intent(out) :: obj              !! negative ELBO
        real(dp), intent(out) :: grad(:)          !! negative ELBO gradient
        logical, intent(out) :: ok                !! finite evaluable objective/gradient
        real(dp), allocatable :: v(:), m(:), tm(:), tv(:), dmean(:), dvar(:)
        real(dp) :: ll, jprec, u, sumexp, sumprob, sumcurv, eta, yv, w, llpart, stdz
        integer :: p,q,n,nc,k,i,j,a,ix,sgn
        n=size(y);p=size(x,2);q=size(z,2);nc=maxval(ident)+1;k=p+nc+q
        ok=.false.
        obj=huge(1.0_dp)
        grad=0.0_dp
        if (.not.all(ieee_is_finite(par)) .or. maxval(abs(par(k+1:)))>15.0_dp) return
        allocate(v(k),m(k),tm(n),tv(n),dmean(n),dvar(n))
        m=par(1:k)
        v=exp(2.0_dp*par(k+1:))
        tm=matmul(x,m(1:p))+matmul(z,m(p+nc+1:k))+off
        tv=matmul(x*x,v(1:p))+matmul(z*z,v(p+nc+1:k))
        if (maxval(abs(tm))>100.0_dp .or. maxval(tv)>100.0_dp) return
        ll=0.0_dp
        select case(trim(family))
        case('poisson')
            do i=1,n
                u=exp(tm(i)+0.5_dp*tv(i))
                ll=ll+y(i)*tm(i)-u
                dmean(i)=y(i)-u
                dvar(i)=-0.5_dp*u
            end do
        case('binomial')
            do i=1,n
                sumexp=0.0_dp
                sumprob=0.0_dp
                sumcurv=0.0_dp
                do j=1,5
                    do sgn=-1,1,2
                        stdz=real(sgn,dp)*5.0_dp*nodes(j)
                        eta=tm(i)+stdz*sqrt(tv(i))
                        w=5.0_dp*weights(j)*exp(-0.5_dp*(5.0_dp*nodes(j))**2)/sqrt_twopi
                        llpart=max(0.0_dp,eta)+log(1.0_dp+exp(-abs(eta)))
                        if (eta>=0.0_dp) then
                            yv=1.0_dp/(1.0_dp+exp(-eta))
                        else
                            yv=exp(eta)/(1.0_dp+exp(eta))
                        end if
                        sumexp=sumexp+w*llpart
                        sumprob=sumprob+w*yv
                        sumcurv=sumcurv-w*yv*stdz
                    end do
                end do
                ll=ll+y(i)*tm(i)-sumexp
                dmean(i)=y(i)-sumprob
                dvar(i)=0.5_dp*sumcurv/max(1.0e-15_dp,sqrt(tv(i)))
            end do
        case default
            return
        end select
        grad(1:p)=matmul(transpose(x),dmean)
        grad(p+nc+1:k)=matmul(transpose(z),dmean)
        grad(k+1:k+p)=2.0_dp*v(1:p)*matmul(transpose(x*x),dvar)
        grad(k+p+nc+1:2*k)=2.0_dp*v(p+nc+1:k)*matmul(transpose(z*z),dvar)
        ! Fixed-effect prior N(0,fp^2) and entropy of its mean-field factors.
        ll=ll-0.5_dp*sum((m(1:p)**2+v(1:p)))/(fp*fp)
        grad(1:p)=grad(1:p)-m(1:p)/(fp*fp)
        grad(k+1:k+p)=grad(k+1:k+p)+1.0_dp-v(1:p)/(fp*fp)
        ! Prior for variance-class log standard deviations.
        ll=ll-0.5_dp*sum((m(p+1:p+nc)**2+v(p+1:p+nc)))/(vp*vp)
        grad(p+1:p+nc)=-m(p+1:p+nc)/(vp*vp)
        grad(k+p+1:k+p+nc)=1.0_dp-v(p+1:p+nc)/(vp*vp)
        ! Random-effect prior given its variance-class log SD:
        ! E_q[log N(u_j | 0, exp(2*g_a))] = -E[g_a]
        !   - 0.5 E[u_j^2]*E[exp(-2*g_a)] + constant.
        do j=1,q
            a=ident(j)+1
            ix=p+nc+j
            jprec=exp(-2.0_dp*m(p+a)+2.0_dp*v(p+a))
            u=(m(ix)**2+v(ix))*jprec
            ll=ll-m(p+a)-0.5_dp*u
            grad(p+a)=grad(p+a)-1.0_dp+u
            grad(k+p+a)=grad(k+p+a)-2.0_dp*v(p+a)*u
            grad(ix)=grad(ix)-m(ix)*jprec
            grad(k+ix)=grad(k+ix)+1.0_dp-v(ix)*jprec
        end do
        ll=ll+sum(par(k+1:2*k))
        obj=-ll
        grad=-grad
        ok=ieee_is_finite(obj) .and. all(ieee_is_finite(grad))
    end subroutine vb_objective

    function vb_predict(fit,xnew,znew,include_random,marginal,offset,valid) result(pred)
        class(bayes_mixed_glm_vb_results), intent(in) :: fit !! fitted VB model
        real(dp), intent(in) :: xnew(:,:)          !! new fixed-effects design (m,p)
        real(dp), intent(in) :: znew(:,:)          !! new random-effects design (m,q)
        logical, intent(in), optional :: include_random !! include random-effect posterior mean (default true)
        logical, intent(in), optional :: marginal !! average link over q instead of plug-in (default true)
        real(dp), intent(in), optional :: offset(:) !! optional new offsets (m)
        logical, intent(out), optional :: valid   !! valid prediction dimensions/data
        real(dp), allocatable :: pred(:)           !! predictive posterior mean (m)
        real(dp), allocatable :: off(:)
        integer :: n
        logical :: random,predictive
        n=size(xnew,1)
        allocate(pred(n),off(n))
        pred=ieee_value(0.0_dp,ieee_quiet_nan)
        if (present(valid)) valid=.false.
        if (.not.allocated(fit%fe_mean) .or. .not.allocated(fit%vc_mean)) return
        if (size(znew,1)/=n .or. size(xnew,2)/=size(fit%fe_mean) .or. &
            size(znew,2)/=size(fit%vc_mean)) return
        if (.not.all(ieee_is_finite(xnew)) .or. .not.all(ieee_is_finite(znew))) return
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) return
            if (.not.all(ieee_is_finite(offset))) return
            off=offset
        end if
        random=.true.;predictive=.true.
        if (present(include_random)) random=include_random
        if (present(marginal)) predictive=marginal
        pred=vb_prediction(fit%family,xnew,znew,fit%fe_mean,fit%vc_mean,fit%fe_sd,fit%vc_sd, &
            random,predictive,off)
        if (present(valid)) valid=all(ieee_is_finite(pred))
    end function vb_predict

    function vb_prediction(family,x,z,b,u,bs,us,random,predictive,off) result(pred)
        character(len=*), intent(in) :: family !! response family
        real(dp), intent(in) :: x(:,:)          !! fixed-effect rows
        real(dp), intent(in) :: z(:,:)          !! random-effect rows
        real(dp), intent(in) :: b(:)            !! posterior fixed means
        real(dp), intent(in) :: u(:)            !! posterior random means
        real(dp), intent(in) :: bs(:)           !! posterior fixed SDs
        real(dp), intent(in) :: us(:)           !! posterior random SDs
        logical, intent(in) :: random          !! include random effects
        logical, intent(in) :: predictive      !! integrate over posterior
        real(dp), intent(in) :: off(:)          !! offsets
        real(dp), allocatable :: pred(:),tm(:),tv(:)
        real(dp) :: eta,prob,w
        integer :: i,j,sgn
        tm=matmul(x,b)+off
        if (random) tm=tm+matmul(z,u)
        tv=0.0_dp*tm
        if (predictive) then
            tv=matmul(x*x,bs*bs)
            if (random) tv=tv+matmul(z*z,us*us)
        end if
        allocate(pred(size(tm)))
        if (trim(family)=='poisson') then
            pred=exp(min(80.0_dp,tm+0.5_dp*tv))
        else
            do i=1,size(tm)
                if (.not.predictive) then
                    eta=tm(i)
                    pred(i)=1.0_dp/(1.0_dp+exp(-max(-40.0_dp,min(40.0_dp,eta))))
                else
                    prob=0.0_dp
                    do j=1,5
                        do sgn=-1,1,2
                            eta=tm(i)+real(sgn,dp)*5.0_dp*nodes(j)*sqrt(tv(i))
                            w=5.0_dp*weights(j)*exp(-0.5_dp*(5.0_dp*nodes(j))**2)/sqrt_twopi
                            prob=prob+w/(1.0_dp+exp(-max(-40.0_dp,min(40.0_dp,eta))))
                        end do
                    end do
                    pred(i)=prob
                end if
            end do
        end if
    end function vb_prediction
end module statsmodels_bayes_mixed_glm_vb
