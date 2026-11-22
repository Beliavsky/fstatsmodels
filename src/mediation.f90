! SPDX-License-Identifier: MIT
! Causal mediation via simulated counterfactual outcomes (Imai et al. 2010).
! Subset of statsmodels.stats.mediation.Mediation, no external dependencies.
module statsmodels_mediation
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp), parameter :: unit53 = 9007199254740992.0_dp
    integer(int64), parameter :: mask53 = int(z'001FFFFFFFFFFFFF', int64)
    character(len=24), parameter, public :: mediation_effect_names(10) = [character(len=24) :: &
        'ACME control', 'ACME treated', 'ADE control', 'ADE treated', &
        'Total effect', 'Proportion control', 'Proportion treated', &
        'ACME average', 'ADE average', 'Proportion average']
    public :: mediation_fit, mediation_results

    type :: mediation_results
        !! Summary of potential-outcome simulation draws (statsmodels convention).
        integer :: status = 1                                  !! 0 indicates success
        integer :: n_rep = 0                                   !! Replicate count
        character(len=160) :: message = 'Not fitted'           !! Diagnostic
        character(len=12) :: method = ''                        !! parametric/bootstrap
        character(len=12) :: outcome_family = ''                !! gaussian/binomial/poisson
        character(len=12) :: mediator_family = ''               !! gaussian/binomial/poisson
        real(dp) :: estimate(10) = 0.0_dp                       !! Summary estimate by mediation_effect_names
        real(dp) :: ci_lower(10) = 0.0_dp                       !! Lower percentile CI
        real(dp) :: ci_upper(10) = 0.0_dp                       !! Upper percentile CI
        real(dp) :: pvalue(10) = 0.0_dp                         !! Two-sided simulation sign p-value
        real(dp) :: acme_control = 0.0_dp                       !! Mean ACME at treatment 0
        real(dp) :: acme_treated = 0.0_dp                       !! Mean ACME at treatment 1
        real(dp) :: ade_control = 0.0_dp                        !! Mean ADE at mediator M(0)
        real(dp) :: ade_treated = 0.0_dp                        !! Mean ADE at mediator M(1)
        real(dp) :: acme_average = 0.0_dp                       !! Mean indirect effect
        real(dp) :: ade_average = 0.0_dp                        !! Mean direct effect
        real(dp) :: total_effect = 0.0_dp                       !! Mean combined effect
        real(dp) :: prop_mediated = 0.0_dp                      !! Median average proportion mediated
        real(dp) :: mediator_scale = 0.0_dp                     !! Fitted Gaussian mediator residual variance
        real(dp), allocatable :: outcome_params(:)             !! Original fitted outcome coefficients
        real(dp), allocatable :: mediator_params(:)            !! Original fitted mediator coefficients
        real(dp), allocatable :: outcome_cov(:,:)              !! Original fitted coefficient covariance
        real(dp), allocatable :: mediator_cov(:,:)             !! Original fitted coefficient covariance
        real(dp), allocatable :: draws(:,:)                    !! (n_rep,10) replicate-level effect means
    end type mediation_results

contains

    function mediation_fit(y, mediator, outcome_x, mediator_x, exposure_outcome_col, &
                           exposure_mediator_col, mediator_outcome_col, outcome_family, &
                           mediator_family, method, n_rep, seed, alpha, interaction_col) result(res)
        !! Estimate natural indirect/direct effects of intervention X=0 versus X=1.
        !! outcome_x must include the observed exposure and mediator as columns.
        !! mediator_x includes observed exposure; optionally provide an X*M column.
        real(dp), intent(in) :: y(:)                         !! Observed outcome values (n)
        real(dp), intent(in) :: mediator(:)                  !! Observed mediator values (n)
        real(dp), intent(in) :: outcome_x(:,:)               !! Outcome design (n,k_y), including any intercept
        real(dp), intent(in) :: mediator_x(:,:)              !! Mediator design (n,k_m), including any intercept
        integer, intent(in) :: exposure_outcome_col         !! 1-based exposure column of outcome_x
        integer, intent(in) :: exposure_mediator_col        !! 1-based exposure column of mediator_x
        integer, intent(in) :: mediator_outcome_col         !! 1-based mediator column of outcome_x
        character(len=*), intent(in), optional :: outcome_family  !! gaussian/binomial/poisson; default gaussian
        character(len=*), intent(in), optional :: mediator_family !! gaussian/binomial/poisson; default gaussian
        character(len=*), intent(in), optional :: method          !! parametric/bootstrap; default parametric
        integer, intent(in), optional :: n_rep                    !! Number of draws, default 1000
        integer(int64), intent(in), optional :: seed              !! Local PRNG seed, default 5489
        real(dp), intent(in), optional :: alpha                   !! Tail probability, default 0.05
        integer, intent(in), optional :: interaction_col         !! Optional outcome X*M interaction column
        type(mediation_results) :: res
        integer :: n, ko, km, nr, r, t, i, j, io, jm, im, ix, npos, nneg
        integer(int64) :: rng
        real(dp) :: a, sy, sm, y00, y01, y10, y11, p, mean_t
        real(dp), allocatable :: bo(:),bm(:),co(:,:),cm(:,:),loc_o(:),loc_m(:), &
            draw_o(:),draw_m(:),lo(:,:),lm(:,:),xx_o(:,:),xx_m(:,:), &
            ym0(:),ym1(:),xboot_o(:,:),xboot_m(:,:), &
            yboot(:),mboot(:),tmp(:)
        logical :: ok
        n=size(y)
        ko=size(outcome_x,2)
        km=size(mediator_x,2)
        io=exposure_outcome_col
        jm=exposure_mediator_col
        im=mediator_outcome_col
        nr=1000
        if (present(n_rep)) nr=n_rep
        a=0.05_dp
        if (present(alpha)) a=alpha
        res%outcome_family='gaussian'
        res%mediator_family='gaussian'
        res%method='parametric'
        if (present(outcome_family)) res%outcome_family=trim(outcome_family)
        if (present(mediator_family)) res%mediator_family=trim(mediator_family)
        if (present(method)) res%method=trim(method)
        if (nr<20 .or. nr>200000 .or. .not.ieee_is_finite(a)) then
            res%message='n_rep must be 20..200000 and alpha finite'
            return
        end if
        if (a<=0.0_dp .or. a>=1.0_dp) then
            res%message='alpha must lie strictly between zero and one'
            return
        end if
        if (n<=max(km,ko)+2 .or. ko<2 .or. km<1) then
            res%message='Sample size must exceed model dimensions'
            return
        end if
        if (size(mediator)/=n .or. size(outcome_x,1)/=n .or. size(mediator_x,1)/=n) then
            res%message='y, mediator and designs must have matching observation counts'
            return
        end if
        if (io<1.or.io>ko.or.jm<1.or.jm>km.or.im<1.or.im>ko.or.io==im) then
            res%message='Exposure and mediator column positions are invalid'
            return
        end if
        ix=0
        if (present(interaction_col)) ix=interaction_col
        if (ix<0.or.ix>ko.or.ix==io.or.ix==im) then
            res%message='Interaction column must be separate from exposure/mediator'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(mediator)) .or. &
            .not. all(ieee_is_finite(outcome_x)) .or. .not. all(ieee_is_finite(mediator_x))) then
            res%message='Inputs must be finite'
            return
        end if
        if (maxval(abs(outcome_x(:,im)-mediator))>1.0e-10_dp.or. &
            maxval(abs(outcome_x(:,io)-mediator_x(:,jm)))>1.0e-10_dp) then
            res%message='Exposure/mediator design columns do not match supplied observations'
            return
        end if
        if (ix>0) then
            if (maxval(abs(outcome_x(:,ix)-mediator*outcome_x(:,io)))>1.0e-10_dp) then
                res%message='Interaction column must equal exposure * mediator'
                return
            end if
        end if
        if (.not.valid_family(res%outcome_family,y) .or. &
            .not.valid_family(res%mediator_family,mediator)) then
            res%message='Invalid family or responses (gaussian, binomial, poisson only)'
            return
        end if
        if (res%method/='parametric' .and. res%method/='bootstrap') then
            res%message='method must be parametric or bootstrap'
            return
        end if
        allocate(bo(ko),bm(km),co(ko,ko),cm(km,km),loc_o(ko),loc_m(km), &
            draw_o(ko),draw_m(km),lo(ko,ko),lm(km,km))
        call fit_regression(y,outcome_x,res%outcome_family,bo,co,sy,ok)
        if (.not.ok) then
            res%message='Outcome regression failed (singular or nonconvergent)'
            return
        end if
        call fit_regression(mediator,mediator_x,res%mediator_family,bm,cm,sm,ok)
        if (.not.ok) then
            res%message='Mediator regression failed (singular or nonconvergent)'
            return
        end if
        res%outcome_params=bo
        res%mediator_params=bm
        res%outcome_cov=co
        res%mediator_cov=cm
        res%mediator_scale=sm
        call cholesky_factor(co,lo,ok)
        if (.not.ok) then
            res%message='Outcome covariance is not positive definite'
            return
        end if
        call cholesky_factor(cm,lm,ok)
        if (.not.ok) then
            res%message='Mediator covariance is not positive definite'
            return
        end if
        allocate(res%draws(nr,10),xx_o(n,ko),xx_m(n,km),ym0(n),ym1(n))
        allocate(xboot_o(n,ko),xboot_m(n,km),yboot(n),mboot(n))
        rng=5489_int64
        if (present(seed)) rng=seed
        if (rng==0_int64) rng=5489_int64
        do r=1,nr
            if (res%method=='parametric') then
                do i=1,ko
                    loc_o(i)=normal_draw(rng)
                end do
                do i=1,km
                    loc_m(i)=normal_draw(rng)
                end do
                draw_o=bo+matmul(lo,loc_o)
                draw_m=bm+matmul(lm,loc_m)
                p=sm
            else
                do i=1,n
                    j=1+int(real(n,dp)*uniform_draw(rng))
                    xboot_o(i,:)=outcome_x(j,:)
                    yboot(i)=y(j)
                    j=1+int(real(n,dp)*uniform_draw(rng))
                    xboot_m(i,:)=mediator_x(j,:)
                    mboot(i)=mediator(j)
                end do
                call fit_regression(yboot,xboot_o,res%outcome_family,draw_o,co,sy,ok)
                if (.not.ok) then
                    res%message='Bootstrap outcome regression is singular or did not converge'
                    return
                end if
                call fit_regression(mboot,xboot_m,res%mediator_family,draw_m,cm,p,ok)
                if (.not.ok) then
                    res%message='Bootstrap mediator regression is singular or did not converge'
                    return
                end if
            end if
            do t=0,1
                xx_m=mediator_x
                xx_m(:,jm)=real(t,dp)
                do i=1,n
                    mean_t=inv_link(dot_product(xx_m(i,:),draw_m),res%mediator_family)
                    if (.not.ieee_is_finite(mean_t) .or. &
                        (res%mediator_family=='poisson' .and. mean_t>1.0e6_dp)) then
                        res%message='Mediator potential outcome is invalid or too large'
                        return
                    end if
                    if (t==0) then
                        ym0(i)=draw_mediator(mean_t,p,res%mediator_family,rng)
                    else
                        ym1(i)=draw_mediator(mean_t,p,res%mediator_family,rng)
                    end if
                end do
            end do
            y00=potential_mean(outcome_x,draw_o,res%outcome_family,io,im,ix,0,ym0)
            y01=potential_mean(outcome_x,draw_o,res%outcome_family,io,im,ix,0,ym1)
            y10=potential_mean(outcome_x,draw_o,res%outcome_family,io,im,ix,1,ym0)
            y11=potential_mean(outcome_x,draw_o,res%outcome_family,io,im,ix,1,ym1)
            if (.not.all(ieee_is_finite([y00,y01,y10,y11]))) then
                res%message='Counterfactual prediction is not finite'
                return
            end if
            res%draws(r,1)=y01-y00
            res%draws(r,2)=y11-y10
            res%draws(r,3)=y10-y00
            res%draws(r,4)=y11-y01
            res%draws(r,5)=0.5_dp*sum(res%draws(r,1:4))
            res%draws(r,8)=0.5_dp*sum(res%draws(r,1:2))
            res%draws(r,9)=0.5_dp*sum(res%draws(r,3:4))
            if (abs(res%draws(r,5))>1.0e-14_dp) then
                res%draws(r,6)=res%draws(r,1)/res%draws(r,5)
                res%draws(r,7)=res%draws(r,2)/res%draws(r,5)
                res%draws(r,10)=0.5_dp*sum(res%draws(r,6:7))
            else
                res%message='Simulated total effect is too close to zero for proportion mediated'
                return
            end if
        end do
        do j=1,10
            allocate(tmp(nr))
            tmp=res%draws(:,j)
            call sort_ascending(tmp,1,nr)
            if (j==6 .or. j==7 .or. j==10) then
                res%estimate(j)=percentile_sorted(tmp,0.5_dp)
            else
                res%estimate(j)=sum(res%draws(:,j))/real(nr,dp)
            end if
            res%ci_lower(j)=percentile_sorted(tmp,0.5_dp*a)
            res%ci_upper(j)=percentile_sorted(tmp,1.0_dp-0.5_dp*a)
            npos=count(res%draws(:,j)>0.0_dp)
            nneg=count(res%draws(:,j)<0.0_dp)
            res%pvalue(j)=2.0_dp*real(min(npos,nneg),dp)/real(nr,dp)
            deallocate(tmp)
        end do
        res%acme_control=res%estimate(1)
        res%acme_treated=res%estimate(2)
        res%ade_control=res%estimate(3)
        res%ade_treated=res%estimate(4)
        res%total_effect=res%estimate(5)
        res%acme_average=res%estimate(8)
        res%ade_average=res%estimate(9)
        res%prop_mediated=res%estimate(10)
        res%n_rep=nr
        res%status=0
        res%message='OK'
    end function mediation_fit

    logical function valid_family(family,y) result(ok)
        character(len=*), intent(in) :: family      !! gaussian, binomial or poisson
        real(dp), intent(in) :: y(:)                !! Response values
        ok=.true.
        select case(family)
        case('gaussian')
        case('binomial')
            ok=all(y>=0.0_dp.and.y<=1.0_dp)
        case('poisson')
            ok=all(y>=0.0_dp)
            if (ok) ok=all(abs(y-anint(y))<1.0e-10_dp)
        case default
            ok=.false.
        end select
    end function valid_family

    subroutine fit_regression(y,x,family,beta,cov,scale,ok)
        !! OLS or canonical-link Newton Fisher scoring and covariance.
        real(dp), intent(in) :: y(:)                !! Response, n
        real(dp), intent(in) :: x(:,:)              !! Design, n by k
        character(len=*), intent(in) :: family     !! Distribution family
        real(dp), intent(out) :: beta(:)           !! Coefficient MLE
        real(dp), intent(out) :: cov(:,:)          !! Coefficient covariance
        real(dp), intent(out) :: scale             !! Residual variance (Gaussian), otherwise 1
        logical, intent(out) :: ok                 !! Fit succeeded
        integer :: n,k,it,j,s
        real(dp) :: ll,trial_ll,step,delta, avg
        real(dp) :: gram(size(beta),size(beta)),l(size(beta),size(beta)),rhs(size(beta)), &
            direction(size(beta)), trial_beta(size(beta)), mu(size(y)), trial_mu(size(y)), &
            weights(size(y)),gradient(size(beta)), eta(size(y))
        n=size(y)
        k=size(beta)
        beta=0.0_dp
        cov=0.0_dp
        scale=1.0_dp
        ok=.false.
        if (family=='gaussian') then
            call weighted_gram(x,spread(1.0_dp,1,n),gram)
            call cholesky_factor(gram,l,ok)
            if (.not.ok) return
            rhs=matmul(transpose(x),y)
            call cholesky_solve(l,rhs,beta)
            scale=sum((y-matmul(x,beta))**2)/real(n-k,dp)
            if (scale<=0.0_dp.or..not.ieee_is_finite(scale)) then
                ok=.false.
                return
            end if
            call invert_cholesky(l,cov)
            cov=cov*scale
            return
        end if
        avg=sum(y)/real(n,dp)
        if (family=='binomial') then
            if (avg<=0.0_dp.or.avg>=1.0_dp) return
            avg=log(avg/(1.0_dp-avg))
        else
            if (avg<=0.0_dp) return
            avg=log(avg)
        end if
        do j=1,k
            if (abs(x(1,j))<1.0e-15_dp) cycle
            if (maxval(abs(x(:,j)-x(1,j)))<1.0e-12_dp) then
                beta(j)=avg/x(1,j)
                exit
            end if
        end do
        call link_vector(matmul(x,beta),family,mu)
        ll=loglike(y,mu,family)
        do it=1,150
            if (family=='binomial') then
                weights=max(1.0e-12_dp,mu*(1.0_dp-mu))
            else
                weights=max(1.0e-12_dp,mu)
            end if
            call weighted_gram(x,weights,gram)
            call cholesky_factor(gram,l,ok)
            if (.not.ok) return
            gradient=matmul(transpose(x),y-mu)
            call cholesky_solve(l,gradient,direction)
            step=1.0_dp
            do s=1,35
                trial_beta=beta+step*direction
                eta=matmul(x,trial_beta)
                call link_vector(eta,family,trial_mu)
                trial_ll=loglike(y,trial_mu,family)
                if (trial_ll>=ll-1.0e-12_dp*(1.0_dp+abs(ll))) exit
                step=0.5_dp*step
            end do
            if (s>35) then
                ok=.false.
                return
            end if
            delta=maxval(abs(step*direction))/(1.0_dp+maxval(abs(beta)))
            beta=trial_beta
            mu=trial_mu
            ll=trial_ll
            if (delta<1.0e-10_dp) exit
        end do
        if (it>150) then
            ok=.false.
            return
        end if
        if (family=='binomial') then
            weights=max(1.0e-12_dp,mu*(1.0_dp-mu))
        else
            weights=max(1.0e-12_dp,mu)
        end if
        call weighted_gram(x,weights,gram)
        call cholesky_factor(gram,l,ok)
        if (.not.ok) return
        call invert_cholesky(l,cov)
    end subroutine fit_regression

    subroutine weighted_gram(x,w,g)
        real(dp), intent(in) :: x(:,:)       !! Design, n by k
        real(dp), intent(in) :: w(:)         !! Observation weights, n
        real(dp), intent(out) :: g(:,:)      !! Gram, k by k
        integer :: i,j
        do j=1,size(x,2)
            do i=1,j
                g(i,j)=dot_product(x(:,i)*w,x(:,j))
                g(j,i)=g(i,j)
            end do
        end do
    end subroutine weighted_gram

    subroutine cholesky_factor(a,l,ok)
        real(dp), intent(in) :: a(:,:)     !! SPD matrix
        real(dp), intent(out) :: l(:,:)    !! Lower triangular Cholesky
        logical, intent(out) :: ok         !! Positive definiteness
        integer :: n,i,j
        real(dp) :: v,scale
        n=size(a,1)
        l=0.0_dp
        ok=.false.
        scale=max(1.0_dp,maxval(abs([(a(i,i),i=1,n)])))
        do i=1,n
            do j=1,i
                v=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i==j) then
                    if (v<=1.0e-13_dp*scale .or. .not.ieee_is_finite(v)) return
                    l(i,i)=sqrt(v)
                else
                    l(i,j)=v/l(j,j)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky_factor

    subroutine cholesky_solve(l,b,x)
        real(dp), intent(in) :: l(:,:)     !! Cholesky factor L
        real(dp), intent(in) :: b(:)       !! Right-hand side
        real(dp), intent(out) :: x(:)      !! Solution to LL' x=b
        real(dp) :: v(size(b))
        integer :: i,n
        n=size(b)
        do i=1,n
            v(i)=(b(i)-dot_product(l(i,1:i-1),v(1:i-1)))/l(i,i)
        end do
        do i=n,1,-1
            x(i)=(v(i)-dot_product(l(i+1:n,i),x(i+1:n)))/l(i,i)
        end do
    end subroutine cholesky_solve

    subroutine invert_cholesky(l,ainv)
        real(dp), intent(in) :: l(:,:)       !! Lower Cholesky factor
        real(dp), intent(out) :: ainv(:,:)   !! Matrix inverse
        real(dp) :: e(size(l,1)), col(size(l,1))
        integer :: j
        do j=1,size(l,1)
            e=0.0_dp
            e(j)=1.0_dp
            call cholesky_solve(l,e,col)
            ainv(:,j)=col
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
    end subroutine invert_cholesky

    pure real(dp) function inv_link(eta,family) result(mu)
        real(dp), intent(in) :: eta               !! Linear predictor
        character(len=*), intent(in) :: family   !! Model family
        if (family=='binomial') then
            if (eta>=0.0_dp) then
                mu=1.0_dp/(1.0_dp+exp(-min(eta,700.0_dp)))
            else
                mu=exp(max(eta,-700.0_dp))/(1.0_dp+exp(max(eta,-700.0_dp)))
            end if
            mu=max(1.0e-12_dp,min(1.0_dp-1.0e-12_dp,mu))
        else if (family=='poisson') then
            mu=exp(max(-40.0_dp,min(eta,40.0_dp)))
        else
            mu=eta
        end if
    end function inv_link

    subroutine link_vector(eta,family,mu)
        real(dp), intent(in) :: eta(:)          !! Linear predictors
        character(len=*), intent(in) :: family !! Model family
        real(dp), intent(out) :: mu(:)          !! Fitted conditional means
        integer :: i
        do i=1,size(eta)
            mu(i)=inv_link(eta(i),family)
        end do
    end subroutine link_vector

    real(dp) function loglike(y,mu,family) result(ll)
        real(dp), intent(in) :: y(:)               !! Responses
        real(dp), intent(in) :: mu(:)              !! Conditional means
        character(len=*), intent(in) :: family    !! Distribution family
        if (family=='binomial') then
            ll=sum(y*log(mu)+(1.0_dp-y)*log(1.0_dp-mu))
        else
            ll=sum(y*log(mu)-mu)
        end if
    end function loglike

    real(dp) function potential_mean(x,beta,family,exp_col,med_col,interaction_col,t,med) result(avg)
        real(dp), intent(in) :: x(:,:)            !! Original outcome design
        real(dp), intent(in) :: beta(:)           !! Simulated outcome parameters
        character(len=*), intent(in) :: family  !! Outcome family
        integer, intent(in) :: exp_col            !! Exposure column
        integer, intent(in) :: med_col            !! Mediator column
        integer, intent(in) :: interaction_col    !! Interaction column or zero
        integer, intent(in) :: t                  !! Counterfactual exposure, 0 or 1
        real(dp), intent(in) :: med(:)            !! Counterfactual mediator draws
        real(dp) :: xb(size(beta)),s
        integer :: i
        s=0.0_dp
        do i=1,size(med)
            xb=x(i,:)
            xb(exp_col)=real(t,dp)
            xb(med_col)=med(i)
            if (interaction_col>0) xb(interaction_col)=real(t,dp)*med(i)
            s=s+inv_link(dot_product(xb,beta),family)
        end do
        avg=s/real(size(med),dp)
    end function potential_mean

    real(dp) function draw_mediator(mu,scale,family,state) result(v)
        real(dp), intent(in) :: mu                  !! Counterfactual conditional mean
        real(dp), intent(in) :: scale               !! Gaussian residual variance
        character(len=*), intent(in) :: family     !! Mediator family
        integer(int64), intent(inout) :: state      !! Reproducible PRNG state
        integer :: k
        real(dp) :: u,b,a,vr,us,x,lambda
        v=0.0_dp
        select case(family)
        case('gaussian')
            v=mu+sqrt(scale)*normal_draw(state)
        case('binomial')
            v=0.0_dp
            if (uniform_draw(state)<mu) v=1.0_dp
        case('poisson')
            if (mu<30.0_dp) then
                x=1.0_dp
                k=-1
                do
                    k=k+1
                    x=x*uniform_draw(state)
                    if (x<=exp(-mu)) exit
                end do
                v=real(k,dp)
            else
                ! PTRS transformed rejection (Hörmann), exact Poisson law.
                lambda=mu
                b=0.931_dp+2.53_dp*sqrt(lambda)
                a=-0.059_dp+0.02483_dp*b
                vr=0.9277_dp-3.6224_dp/(b-2.0_dp)
                do
                    u=uniform_draw(state)-0.5_dp
                    x=uniform_draw(state)
                    us=0.5_dp-abs(u)
                    if (us<=0.0_dp) cycle
                    k=floor((2.0_dp*a/us+b)*u+lambda+0.43_dp)
                    if (us>=0.07_dp.and.x<=vr.and.k>=0) exit
                    if (k<0.or.(us<0.013_dp.and.x>us)) cycle
                    if (log(x)+log(1.1239_dp+1.1328_dp/(b-3.4_dp))- &
                        log(a/(us*us)+b)<=-lambda+real(k,dp)*log(lambda)-log_gamma(real(k+1,dp))) exit
                end do
                v=real(k,dp)
            end if
        end select
    end function draw_mediator

    real(dp) function uniform_draw(state) result(u)
        integer(int64), intent(inout) :: state    !! Nonzero PRNG state
        state=ieor(state,ishft(state,13))
        state=ieor(state,ishft(state,-7))
        state=ieor(state,ishft(state,17))
        u=(real(iand(state,mask53),dp)+0.5_dp)/unit53
    end function uniform_draw

    real(dp) function normal_draw(state) result(z)
        integer(int64), intent(inout) :: state  !! PRNG state
        z=sqrt(-2.0_dp*log(uniform_draw(state)))*cos(2.0_dp*pi*uniform_draw(state))
    end function normal_draw

    pure real(dp) function percentile_sorted(sorted,q) result(v)
        real(dp), intent(in) :: sorted(:)       !! Ascending sample vector
        real(dp), intent(in) :: q               !! Quantile in [0,1]
        real(dp) :: pos,w
        integer :: lo,hi
        pos=1.0_dp+real(size(sorted)-1,dp)*q
        lo=int(floor(pos))
        hi=min(size(sorted),lo+1)
        w=pos-real(lo,dp)
        v=(1.0_dp-w)*sorted(lo)+w*sorted(hi)
    end function percentile_sorted

    recursive subroutine sort_ascending(x,lo,hi)
        real(dp), intent(inout) :: x(:)         !! Vector to sort in place
        integer, intent(in) :: lo              !! Starting index
        integer, intent(in) :: hi              !! Ending index
        integer :: i,j
        real(dp) :: pivot,swap
        if (lo>=hi) return
        i=lo
        j=hi
        pivot=x((lo+hi)/2)
        do
            do while (x(i)<pivot)
                i=i+1
            end do
            do while (x(j)>pivot)
                j=j-1
            end do
            if (i>j) exit
            swap=x(i)
            x(i)=x(j)
            x(j)=swap
            i=i+1
            j=j-1
            if (i>j) exit
        end do
        if (lo<j) call sort_ascending(x,lo,j)
        if (i<hi) call sort_ascending(x,i,hi)
    end subroutine sort_ascending
end module statsmodels_mediation
