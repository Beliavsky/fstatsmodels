! SPDX-License-Identifier: MIT
! Gaussian random-intercept linear mixed-effects models (statsmodels MixedLM subset).
! Profile fixed effects and residual variance, then optimize the nonnegative
! random-intercept/residual variance ratio in one dimension.
module statsmodels_mixedlm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp)
    public :: mixedlm_fit, mixedlm_results, mixedlm_random_slope_fit

    type :: mixedlm_results
        real(dp), allocatable :: fe_params(:)                  !! population fixed effects (p)
        real(dp), allocatable :: cov_fe(:,:)                  !! fixed-effect covariance (p,p)
        real(dp), allocatable :: bse_fe(:)                   !! fixed-effect standard errors (p)
        real(dp), allocatable :: zvalues_fe(:)               !! asymptotic z statistics (p)
        real(dp), allocatable :: pvalues_fe(:)               !! two-sided normal p-values (p)
        real(dp), allocatable :: fittedvalues(:)             !! marginal fitted values, X beta (n)
        real(dp), allocatable :: conditional_fittedvalues(:) !! X beta plus conditional BLUP (n)
        integer, allocatable :: group_labels(:)              !! distinct grouping labels (n_groups)
        real(dp), allocatable :: random_effects(:)           !! conditional random intercept BLUPs
        real(dp) :: scale=0.0_dp                             !! residual variance, sigma^2
        real(dp) :: random_var=0.0_dp                        !! intercept variance, tau^2
        real(dp), allocatable :: cov_re(:,:)                  !! random effects covariance (q,q), when random slopes fitted
        real(dp), allocatable :: random_effects_matrix(:,:)   !! conditional BLUPs (q,n_groups)
        integer :: n_re=1                                   !! number of random-effect predictors
        real(dp) :: variance_ratio=0.0_dp                    !! tau^2 / sigma^2
        real(dp) :: llf=0.0_dp                               !! profiled ML or REML log likelihood
        integer :: nobs=0                                   !! observation count
        integer :: n_groups=0                               !! grouping count
        integer :: iterations=0                             !! objective evaluations
        integer :: status=1                                 !! 0 success; 1 invalid; 2 numerical failure
        logical :: converged=.false.                       !! optimizer success
        logical :: reml=.true.                             !! restricted maximum likelihood
        character(len=160) :: message='Not estimated'       !! optimizer diagnostic
    contains
        procedure :: predict => mixedlm_predict
    end type mixedlm_results
contains
    function mixedlm_fit(y,x,groups,reml,max_iter,tol,exog_re) result(res)
        !! Gaussian random-intercept MixedLM via profiled ML or REML.
        real(dp), intent(in) :: y(:)              !! continuous response (n)
        real(dp), intent(in) :: x(:,:)            !! fixed-effect design, include intercept if desired (n,p)
        integer, intent(in) :: groups(:)          !! arbitrary integer grouping labels (n)
        logical, intent(in), optional :: reml      !! use restricted likelihood, default true
        integer, intent(in), optional :: max_iter  !! maximum golden-section iterations, default 200
        real(dp), intent(in), optional :: tol      !! log-variance-ratio tolerance, default 1e-8
        real(dp), intent(in), optional :: exog_re(:,:) !! random-effect design (n,2) for intercept+slope model
        type(mixedlm_results) :: res
        integer :: n,p,ng,g,i,j,k,iter,maxit,best,neval
        integer, allocatable :: gidx(:), labels(:), sizes(:)
        real(dp), allocatable :: xtx(:,:),xty(:),sums_x(:,:),sums_y(:), beta(:), cov(:,:)
        real(dp), allocatable :: beta_best(:),cov_best(:,:),beta_temp(:),cov_temp(:,:)
        real(dp) :: yty,llbest,sigma_best,r_best,ll,sigma2,alpha,beta_t,gamma_t,delta_t
        real(dp) :: llc,lld,h,rate,tolerance,phi
        logical :: ok, reml_flag
        if (present(exog_re)) then
            res=mixedlm_random_slope_fit(y,x,groups,exog_re,reml,max_iter,tol)
            return
        end if
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (n<=p+1 .or. p<1 .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), n>p+1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite mixed-effects observations or predictors'
            return
        end if
        reml_flag=.true.
        if (present(reml)) reml_flag=reml
        res%reml=reml_flag
        maxit=200
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            res%message='Invalid mixed-model optimizer settings'
            return
        end if
        allocate(gidx(n),labels(n),sizes(n))
        sizes=0
        ng=0
        do i=1,n
            g=0
            do j=1,ng
                if (labels(j)==groups(i)) then
                    g=j
                    exit
                end if
            end do
            if (g==0) then
                ng=ng+1
                labels(ng)=groups(i)
                g=ng
            end if
            gidx(i)=g
            sizes(g)=sizes(g)+1
        end do
        res%n_groups=ng
        if (ng<2 .or. maxval(sizes(1:ng))<2) then
            res%message='Random-intercept MixedLM requires repeated observations and at least two groups'
            return
        end if
        allocate(xtx(p,p),xty(p),sums_x(p,ng),sums_y(ng),beta(p),cov(p,p), &
            beta_best(p),cov_best(p,p),beta_temp(p),cov_temp(p,p))
        xtx=matmul(transpose(x),x)
        xty=matmul(transpose(x),y)
        yty=dot_product(y,y)
        sums_x=0.0_dp
        sums_y=0.0_dp
        do i=1,n
            g=gidx(i)
            sums_x(:,g)=sums_x(:,g)+x(i,:)
            sums_y(g)=sums_y(g)+y(i)
        end do
        neval=0
        ! Include exactly zero random variance as an admissible boundary.
        call profile(0.0_dp,llbest,sigma_best,beta_best,cov_best,ok)
        if (.not. ok) then
            res%status=2
            res%message='Fixed-effects design is singular'
            return
        end if
        r_best=0.0_dp
        best=0
        ! Coarse scan locates an interior maximum (or a boundary).
        do k=0,80
            rate=-16.0_dp+0.4_dp*real(k,dp)
            call profile(exp(rate),ll,sigma2,beta,cov,ok)
            if (.not. ok) cycle
            if (ll>llbest) then
                best=k
                llbest=ll
                sigma_best=sigma2
                beta_best=beta
                cov_best=cov
                r_best=exp(rate)
            end if
        end do
        if (r_best>0.0_dp) then
            alpha=max(-16.0_dp,-16.0_dp+0.4_dp*real(best-1,dp))
            beta_t=min(16.0_dp,-16.0_dp+0.4_dp*real(best+1,dp))
            phi=(sqrt(5.0_dp)-1.0_dp)/2.0_dp
            gamma_t=beta_t-phi*(beta_t-alpha)
            delta_t=alpha+phi*(beta_t-alpha)
            call profile(exp(gamma_t),llc,sigma2,beta,cov,ok)
            if (.not. ok) llc=-huge(1.0_dp)
            call profile(exp(delta_t),lld,sigma2,beta,cov,ok)
            if (.not. ok) lld=-huge(1.0_dp)
            do iter=1,maxit
                if (beta_t-alpha<tolerance) exit
                if (llc>lld) then
                    beta_t=delta_t
                    delta_t=gamma_t
                    lld=llc
                    gamma_t=beta_t-phi*(beta_t-alpha)
                    call profile(exp(gamma_t),llc,sigma2,beta,cov,ok)
                    if (.not. ok) llc=-huge(1.0_dp)
                else
                    alpha=gamma_t
                    gamma_t=delta_t
                    llc=lld
                    delta_t=alpha+phi*(beta_t-alpha)
                    call profile(exp(delta_t),lld,sigma2,beta,cov,ok)
                    if (.not. ok) lld=-huge(1.0_dp)
                end if
            end do
            res%converged=(beta_t-alpha<tolerance)
            rate=exp(0.5_dp*(alpha+beta_t))
            call profile(rate,ll,sigma2,beta,cov,ok)
            if (ok .and. ll>llbest) then
                llbest=ll
                sigma_best=sigma2
                beta_best=beta
                cov_best=cov
                r_best=rate
            end if
        else
            res%converged=.true.
        end if
        res%iterations=neval
        if (.not. res%converged) then
            res%message='Mixed-effects optimizer reached max_iter'
            res%status=2
            return
        end if
        res%fe_params=beta_best
        res%cov_fe=cov_best
        res%bse_fe=sqrt(max(0.0_dp,[(cov_best(i,i),i=1,p)]))
        allocate(res%zvalues_fe(p),res%pvalues_fe(p))
        res%zvalues_fe=0.0_dp
        res%pvalues_fe=1.0_dp
        do i=1,p
            if (res%bse_fe(i)>0.0_dp) then
                res%zvalues_fe(i)=res%fe_params(i)/res%bse_fe(i)
                res%pvalues_fe(i)=erfc(abs(res%zvalues_fe(i))/sqrt(2.0_dp))
            end if
        end do
        res%llf=llbest
        res%scale=sigma_best
        res%variance_ratio=r_best
        res%random_var=r_best*sigma_best
        allocate(res%cov_re(1,1),res%random_effects_matrix(1,ng))
        res%cov_re(1,1)=res%random_var
        res%group_labels=labels(1:ng)
        allocate(res%random_effects(ng),res%fittedvalues(n),res%conditional_fittedvalues(n))
        res%fittedvalues=matmul(x,beta_best)
        do g=1,ng
            h=r_best/(1.0_dp+real(sizes(g),dp)*r_best)
            res%random_effects(g)=h*(sums_y(g)-dot_product(sums_x(:,g),beta_best))
        end do
        res%random_effects_matrix(1,:)=res%random_effects
        do i=1,n
            res%conditional_fittedvalues(i)=res%fittedvalues(i)+res%random_effects(gidx(i))
        end do
        res%status=0
        res%message='Converged'
    contains
        subroutine profile(r,llout,sigmaout,betaout,covout,good)
            real(dp), intent(in) :: r               !! variance ratio (>=0)
            real(dp), intent(out) :: llout          !! profiled log likelihood
            real(dp), intent(out) :: sigmaout       !! residual variance estimate
            real(dp), intent(out) :: betaout(:)     !! generalized least squares estimate
            real(dp), intent(out) :: covout(:,:)    !! fixed-effect covariance
            logical, intent(out) :: good            !! numerical validity
            real(dp) :: bread(p,p),rhs(p),vss,det_x,det_v,factor,ss,denom
            real(dp) :: invbread(p,p)
            integer :: h,i1,j1
            neval=neval+1
            good=.false.
            bread=xtx
            rhs=xty
            vss=yty
            det_v=0.0_dp
            do h=1,ng
                factor=r/(1.0_dp+real(sizes(h),dp)*r)
                det_v=det_v+log(1.0_dp+real(sizes(h),dp)*r)
                rhs=rhs-factor*sums_x(:,h)*sums_y(h)
                vss=vss-factor*sums_y(h)**2
                do i1=1,p
                    do j1=1,p
                        bread(i1,j1)=bread(i1,j1)-factor*sums_x(i1,h)*sums_x(j1,h)
                    end do
                end do
            end do
            call mixedlm_spd_inverse(bread,invbread,det_x,good)
            if (.not. good) return
            betaout=matmul(invbread,rhs)
            ss=vss-dot_product(betaout,rhs)
            if (ss<=0.0_dp .or. .not. ieee_is_finite(ss)) then
                good=.false.
                return
            end if
            denom=real(n,dp)
            if (reml_flag) denom=real(n-p,dp)
            sigmaout=ss/denom
            llout=-0.5_dp*(denom*(log(2.0_dp*pi*sigmaout)+1.0_dp)+det_v)
            if (reml_flag) llout=llout-0.5_dp*det_x
            covout=sigmaout*invbread
            good=ieee_is_finite(llout).and.all(ieee_is_finite(betaout))
        end subroutine profile
    end function mixedlm_fit

    function mixedlm_random_slope_fit(y,x,groups,exog_re,reml,max_iter,tol) result(res)
        !! Gaussian MixedLM with two correlated group random effects, profiled ML/REML.
        !! Include a column of ones in exog_re for random intercept plus slope.
        real(dp), intent(in) :: y(:)              !! continuous observations (n)
        real(dp), intent(in) :: x(:,:)             !! fixed-effect design (n,p)
        integer, intent(in) :: groups(:)           !! arbitrary group labels (n)
        real(dp), intent(in) :: exog_re(:,:)       !! random-effect design (n,2)
        logical, intent(in), optional :: reml      !! restricted ML by default
        integer, intent(in), optional :: max_iter  !! maximum Nelder-Mead iterations per start
        real(dp), intent(in), optional :: tol      !! optimizer geometry tolerance
        type(mixedlm_results) :: res
        integer :: n,p,ng,i,j,g,h,it,nmax,neval,best_index,irestart
        integer, allocatable :: gidx(:),labels(:),sizes(:)
        real(dp), allocatable :: szz(:,:,:),szx(:,:,:),szy(:,:),xtx(:,:),xty(:),beta(:),cov(:,:)
        real(dp), allocatable :: best_beta(:),best_cov(:,:),temp_beta(:),temp_cov(:,:)
        real(dp) :: yty,scale_best,llbest,ll,scale,ratio_best(2,2),ratio(2,2),tolerance
        real(dp) :: vertices(3,4),values(4),centroid(3),reflect(3),expand(3),contract(3),trial(3)
        real(dp) :: best(3),freflect,fexpand,fcontract,frange,span,lowest
        real(dp) :: seeds(3,4),re(2)
        real(dp) :: rinv(2,2),dmat(2,2),dinv(2,2),detd
        real(dp) :: bread(size(x,2),size(x,2)),rhs(size(x,2)),vss,detx,ss,denom
        real(dp) :: inverse_bread(size(x,2),size(x,2)),l11,l21,l22
        logical :: ok,reml_flag,converged_seed,any_converged
        n=size(y)
        p=size(x,2)
        res%nobs=n
        res%n_re=2
        if (n<=p+2 .or. p<1 .or. size(x,1)/=n .or. size(groups)/=n .or. &
            size(exog_re,1)/=n .or. size(exog_re,2)/=2) then
            res%message='Random-slope MixedLM requires y(n), x(n,p), groups(n), exog_re(n,2)'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x)) .or. &
            .not.all(ieee_is_finite(exog_re))) then
            res%message='Nonfinite random-slope MixedLM inputs'
            return
        end if
        reml_flag=.true.
        if (present(reml)) reml_flag=reml
        res%reml=reml_flag
        nmax=500
        if (present(max_iter)) nmax=max_iter
        tolerance=1.0e-7_dp
        if (present(tol)) tolerance=tol
        if (nmax<1 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            res%message='Invalid random-slope optimizer settings'
            return
        end if
        allocate(gidx(n),labels(n),sizes(n))
        ng=0
        sizes=0
        do i=1,n
            g=0
            do j=1,ng
                if (labels(j)==groups(i)) then
                    g=j
                    exit
                end if
            end do
            if (g==0) then
                ng=ng+1
                labels(ng)=groups(i)
                g=ng
            end if
            gidx(i)=g
            sizes(g)=sizes(g)+1
        end do
        res%n_groups=ng
        if (ng<3 .or. count(sizes(1:ng)>=3)<2) then
            res%message='Need at least three groups and repeated observations for random slopes'
            return
        end if
        allocate(szz(2,2,ng),szx(2,p,ng),szy(2,ng),xtx(p,p),xty(p),beta(p),cov(p,p), &
            best_beta(p),best_cov(p,p),temp_beta(p),temp_cov(p,p))
        szz=0.0_dp
        szx=0.0_dp
        szy=0.0_dp
        do i=1,n
            g=gidx(i)
            do j=1,2
                szy(j,g)=szy(j,g)+exog_re(i,j)*y(i)
                do h=1,p
                    szx(j,h,g)=szx(j,h,g)+exog_re(i,j)*x(i,h)
                end do
                do h=1,2
                    szz(j,h,g)=szz(j,h,g)+exog_re(i,j)*exog_re(i,h)
                end do
            end do
        end do
        xtx=matmul(transpose(x),x)
        xty=matmul(transpose(x),y)
        yty=dot_product(y,y)
        neval=0
        ! Three starts reduce the chance of being trapped near a boundary.
        seeds(:,1)=[-0.4_dp, 0.0_dp,-0.8_dp]
        seeds(:,2)=[ 0.2_dp, 0.0_dp,-0.2_dp]
        seeds(:,3)=[-1.0_dp, 0.3_dp,-1.0_dp]
        seeds(:,4)=[-0.8_dp,-0.3_dp, 0.1_dp]
        llbest=-huge(1.0_dp)
        scale_best=0.0_dp
        ratio_best=0.0_dp
        best=0.0_dp
        any_converged=.false.
        do irestart=1,4
            vertices(:,1)=seeds(:,irestart)
            vertices(:,2)=seeds(:,irestart)+[0.12_dp,0.0_dp,0.0_dp]
            vertices(:,3)=seeds(:,irestart)+[0.0_dp,0.12_dp,0.0_dp]
            vertices(:,4)=seeds(:,irestart)+[0.0_dp,0.0_dp,0.12_dp]
            do j=1,4
                values(j)=objective(vertices(:,j))
            end do
            converged_seed=.false.
            do it=1,nmax
                ! Smallest objective first, largest last.
                do j=1,3
                    do h=j+1,4
                        if (values(h)<values(j)) then
                            lowest=values(h)
                            values(h)=values(j)
                            values(j)=lowest
                            trial=vertices(:,h)
                            vertices(:,h)=vertices(:,j)
                            vertices(:,j)=trial
                        end if
                    end do
                end do
                span=maxval(abs(vertices(:,2:4)-spread(vertices(:,1),2,3)))
                frange=maxval(abs(values(2:4)-values(1)))
                if (span<tolerance .and. frange<1.0e-9_dp) then
                    converged_seed=.true.
                    exit
                end if
                centroid=sum(vertices(:,1:3),dim=2)/3.0_dp
                reflect=centroid+(centroid-vertices(:,4))
                freflect=objective(reflect)
                if (freflect<values(1)) then
                    expand=centroid+2.0_dp*(reflect-centroid)
                    fexpand=objective(expand)
                    if (fexpand<freflect) then
                        vertices(:,4)=expand
                        values(4)=fexpand
                    else
                        vertices(:,4)=reflect
                        values(4)=freflect
                    end if
                else if (freflect<values(3)) then
                    vertices(:,4)=reflect
                    values(4)=freflect
                else
                    if (freflect<values(4)) then
                        contract=centroid+0.5_dp*(reflect-centroid)
                    else
                        contract=centroid+0.5_dp*(vertices(:,4)-centroid)
                    end if
                    fcontract=objective(contract)
                    if (fcontract<min(freflect,values(4))) then
                        vertices(:,4)=contract
                        values(4)=fcontract
                    else
                        do j=2,4
                            vertices(:,j)=vertices(:,1)+0.5_dp*(vertices(:,j)-vertices(:,1))
                            values(j)=objective(vertices(:,j))
                        end do
                    end if
                end if
            end do
            if (.not.converged_seed) cycle
            any_converged=.true.
            best_index=minloc(values,dim=1)
            if (-values(best_index)>llbest) then
                call profile(vertices(:,best_index),ll,scale,temp_beta,temp_cov,ratio,ok)
                if (ok) then
                    best=vertices(:,best_index)
                    llbest=ll
                    scale_best=scale
                    best_beta=temp_beta
                    best_cov=temp_cov
                    ratio_best=ratio
                end if
            end if
        end do
        if (.not.any_converged) then
            res%status=2
            res%message='Random-slope optimizer did not converge within max_iter'
            return
        end if
        if (llbest==-huge(1.0_dp)) then
            res%status=2
            res%message='Random-slope ML or REML profiling failed'
            return
        end if
        res%iterations=neval
        res%fe_params=best_beta
        res%cov_fe=best_cov
        res%bse_fe=sqrt(max(0.0_dp,[(best_cov(i,i),i=1,p)]))
        allocate(res%zvalues_fe(p),res%pvalues_fe(p))
        res%zvalues_fe=0.0_dp
        res%pvalues_fe=1.0_dp
        do i=1,p
            if (res%bse_fe(i)>0.0_dp) then
                res%zvalues_fe(i)=best_beta(i)/res%bse_fe(i)
                res%pvalues_fe(i)=erfc(abs(res%zvalues_fe(i))/sqrt(2.0_dp))
            end if
        end do
        res%llf=llbest
        res%scale=scale_best
        res%cov_re=scale_best*ratio_best
        res%random_var=res%cov_re(1,1)
        res%variance_ratio=ratio_best(1,1)
        res%group_labels=labels(1:ng)
        allocate(res%random_effects(ng),res%random_effects_matrix(2,ng), &
            res%fittedvalues(n),res%conditional_fittedvalues(n))
        res%fittedvalues=matmul(x,best_beta)
        l11=exp(best(1))
        l21=best(2)
        l22=exp(best(3))
        rinv(1,1)=(l21*l21+l22*l22)/(l11*l11*l22*l22)
        rinv(1,2)=-l21/(l11*l22*l22)
        rinv(2,1)=rinv(1,2)
        rinv(2,2)=1.0_dp/(l22*l22)
        do g=1,ng
            dmat=rinv+szz(:,:,g)
            detd=dmat(1,1)*dmat(2,2)-dmat(1,2)**2
            dinv(1,1)=dmat(2,2)/detd
            dinv(2,2)=dmat(1,1)/detd
            dinv(1,2)=-dmat(1,2)/detd
            dinv(2,1)=dinv(1,2)
            re=matmul(dinv,szy(:,g)-matmul(szx(:,:,g),best_beta))
            res%random_effects_matrix(:,g)=re
            res%random_effects(g)=re(1)
        end do
        do i=1,n
            res%conditional_fittedvalues(i)=res%fittedvalues(i)+ &
                dot_product(exog_re(i,:),res%random_effects_matrix(:,gidx(i)))
        end do
        res%converged=.true.
        res%status=0
        res%message='Converged'
    contains
        real(dp) function objective(par) result(f)
            real(dp), intent(in) :: par(3) !! relative Cholesky covariance parameters
            real(dp) :: tmp_ll,tmp_scale,tmp_beta(p),tmp_cov(p,p),tmp_ratio(2,2)
            logical :: valid
            call profile(par,tmp_ll,tmp_scale,tmp_beta,tmp_cov,tmp_ratio,valid)
            f=huge(1.0_dp)*0.001_dp
            if (valid) f=-tmp_ll
        end function objective

        subroutine profile(par,llout,sigmaout,betaout,covout,rout,valid)
            real(dp), intent(in) :: par(3)       !! log Cholesky diagonals, lower off-diagonal
            real(dp), intent(out) :: llout        !! profile log likelihood
            real(dp), intent(out) :: sigmaout     !! residual variance estimate
            real(dp), intent(out) :: betaout(:)   !! GLS fixed-effect estimate
            real(dp), intent(out) :: covout(:,:)  !! fixed-effect covariance
            real(dp), intent(out) :: rout(2,2)    !! relative random effect covariance
            logical, intent(out) :: valid        !! numerical status
            real(dp) :: a11,a21,a22,ri(2,2),dd(2,2),di(2,2),det_d,logdet_r,logdet_v
            integer :: h
            neval=neval+1
            valid=.false.
            if (any(.not.ieee_is_finite(par))) return
            if (abs(par(1))>11.0_dp .or. abs(par(3))>11.0_dp .or. abs(par(2))>20.0_dp) return
            a11=exp(par(1))
            a21=par(2)
            a22=exp(par(3))
            rout(1,1)=a11*a11
            rout(1,2)=a11*a21
            rout(2,1)=rout(1,2)
            rout(2,2)=a21*a21+a22*a22
            ri(1,1)=(a21*a21+a22*a22)/(a11*a11*a22*a22)
            ri(1,2)=-a21/(a11*a22*a22)
            ri(2,1)=ri(1,2)
            ri(2,2)=1.0_dp/(a22*a22)
            logdet_r=2.0_dp*(par(1)+par(3))
            bread=xtx
            rhs=xty
            vss=yty
            logdet_v=0.0_dp
            do h=1,ng
                dd=ri+szz(:,:,h)
                det_d=dd(1,1)*dd(2,2)-dd(1,2)**2
                if (det_d<=0.0_dp .or. .not.ieee_is_finite(det_d)) return
                di(1,1)=dd(2,2)/det_d
                di(2,2)=dd(1,1)/det_d
                di(1,2)=-dd(1,2)/det_d
                di(2,1)=di(1,2)
                logdet_v=logdet_v+logdet_r+log(det_d)
                bread=bread-matmul(transpose(szx(:,:,h)),matmul(di,szx(:,:,h)))
                rhs=rhs-matmul(transpose(szx(:,:,h)),matmul(di,szy(:,h)))
                vss=vss-dot_product(szy(:,h),matmul(di,szy(:,h)))
            end do
            call mixedlm_spd_inverse(bread,inverse_bread,detx,valid)
            if (.not.valid) return
            betaout=matmul(inverse_bread,rhs)
            ss=vss-dot_product(betaout,rhs)
            if (ss<=0.0_dp .or. .not.ieee_is_finite(ss)) then
                valid=.false.
                return
            end if
            denom=real(n,dp)
            if (reml_flag) denom=real(n-p,dp)
            sigmaout=ss/denom
            llout=-0.5_dp*(denom*(log(2.0_dp*pi*sigmaout)+1.0_dp)+logdet_v)
            if (reml_flag) llout=llout-0.5_dp*detx
            covout=sigmaout*inverse_bread
            valid=ieee_is_finite(llout).and.all(ieee_is_finite(betaout))
        end subroutine profile
    end function mixedlm_random_slope_fit

    subroutine mixedlm_spd_inverse(a,inv,logdet,ok)
        real(dp), intent(in) :: a(:,:)       !! symmetric positive definite matrix (p,p)
        real(dp), intent(out) :: inv(:,:)    !! inverse of matrix (p,p)
        real(dp), intent(out) :: logdet      !! log determinant
        logical, intent(out) :: ok           !! positive-definiteness and conditioning
        integer :: n,i,j,k
        real(dp) :: s, rowmax
        real(dp), allocatable :: l(:,:),z(:),v(:)
        n=size(a,1)
        allocate(l(n,n),z(n),v(n))
        l=0.0_dp
        ok=.false.
        logdet=0.0_dp
        rowmax=maxval(abs(a))
        do i=1,n
            do j=1,i
                s=a(i,j)
                do k=1,j-1
                    s=s-l(i,k)*l(j,k)
                end do
                if (i==j) then
                    if (s<=1.0e-12_dp*max(1.0_dp,rowmax)) return
                    l(i,j)=sqrt(s)
                    logdet=logdet+2.0_dp*log(l(i,j))
                else
                    l(i,j)=s/l(j,j)
                end if
            end do
        end do
        do k=1,n
            z=0.0_dp
            do i=1,n
                s=0.0_dp
                if (i==k) s=1.0_dp
                do j=1,i-1
                    s=s-l(i,j)*z(j)
                end do
                z(i)=s/l(i,i)
            end do
            do i=n,1,-1
                s=z(i)
                do j=i+1,n
                    s=s-l(j,i)*v(j)
                end do
                v(i)=s/l(i,i)
            end do
            inv(:,k)=v
        end do
        inv=0.5_dp*(inv+transpose(inv))
        ok=all(ieee_is_finite(inv))
    end subroutine mixedlm_spd_inverse

    function mixedlm_predict(self,new_x,new_groups,conditional,new_exog_re) result(mu)
        class(mixedlm_results), intent(in) :: self !! fitted mixed model
        real(dp), intent(in) :: new_x(:,:)        !! new fixed-effect design matrix
        integer, intent(in), optional :: new_groups(:) !! new group labels
        logical, intent(in), optional :: conditional !! add known-group BLUPs, default false
        real(dp), intent(in), optional :: new_exog_re(:,:) !! random-effects design (n,2) for slope predictions
        real(dp), allocatable :: mu(:)            !! predicted response means
        logical :: use_cond
        integer :: i,j,n
        n=size(new_x,1)
        allocate(mu(n))
        mu=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not. allocated(self%fe_params)) return
        if (size(new_x,2)/=size(self%fe_params)) return
        mu=matmul(new_x,self%fe_params)
        use_cond=.false.
        if (present(conditional)) use_cond=conditional
        if (.not. use_cond) return
        if (.not. present(new_groups)) return
        if (size(new_groups)/=n) return
        if (self%n_re>1) then
            if (.not.present(new_exog_re)) then
                mu=ieee_value(0.0_dp,ieee_quiet_nan)
                return
            end if
            if (size(new_exog_re,1)/=n .or. size(new_exog_re,2)/=self%n_re) then
                mu=ieee_value(0.0_dp,ieee_quiet_nan)
                return
            end if
        end if
        do i=1,n
            do j=1,self%n_groups
                if (new_groups(i)==self%group_labels(j)) then
                    if (self%n_re==1) then
                        mu(i)=mu(i)+self%random_effects(j)
                    else
                        mu(i)=mu(i)+dot_product(new_exog_re(i,:),self%random_effects_matrix(:,j))
                    end if
                    exit
                end if
            end do
        end do
    end function mixedlm_predict
end module statsmodels_mixedlm
