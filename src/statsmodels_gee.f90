! SPDX-License-Identifier: MIT
! Selected statsmodels.genmod.generalized_estimating_equations.GEE algorithms.
! Marginal Gaussian, Bernoulli-logit, and Poisson-log regression with
! independence/exchangeable working correlation and cluster sandwich SEs.
module statsmodels_gee
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp=real64
    public :: gee_fit, gee_results, gee_fit_regularized, gee_scad_fit, gee_regularized_results

    type :: gee_results
        real(dp), allocatable :: params(:)        !! regression coefficients (p)
        real(dp), allocatable :: cov_robust(:,:)   !! cluster-sandwich covariance (p,p)
        real(dp), allocatable :: cov_naive(:,:)    !! model-based covariance (p,p)
        real(dp), allocatable :: bse(:)           !! robust standard errors (p)
        real(dp), allocatable :: zvalues(:)       !! robust z statistics (p)
        real(dp), allocatable :: pvalues(:)       !! two-sided normal p values (p)
        real(dp), allocatable :: fittedvalues(:)  !! fitted response means (n)
        real(dp) :: dep_params=0.0_dp            !! working exchangeable correlation
        real(dp) :: scale=1.0_dp                 !! Pearson dispersion estimate
        real(dp) :: score_inf_norm=0.0_dp       !! maximum absolute final score
        integer :: nobs=0                       !! response observations
        integer :: n_groups=0                   !! independent clusters
        integer :: iterations=0                 !! Fisher-scoring iterations
        integer :: status=1                     !! 0 success; 1 bad input; 2 no convergence
        logical :: converged=.false.            !! true at convergence
        character(len=16) :: family='gaussian'  !! gaussian, binomial, poisson
        character(len=16) :: cov_struct='independence' !! independence or exchangeable
        character(len=160) :: message='Not estimated'
    contains
        procedure :: predict => gee_predict
    end type gee_results

    type, extends(gee_results) :: gee_regularized_results
        !! Additional state for SCAD-penalized generalized estimating equations.
        real(dp) :: penalty_weight=0.0_dp    !! SCAD lambda; penalty is per cluster
        real(dp) :: scad_parameter=3.7_dp    !! SCAD shape, strictly greater than one
        integer :: n_selected=0              !! number of coefficients after thresholding
        real(dp), allocatable :: history(:,:) !! coefficients after each accepted step, (p,it)
        logical, allocatable :: selected(:)   !! final nonzero coefficient indicators (p)
    end type gee_regularized_results

    interface gee_scad_fit
        module procedure gee_fit_regularized
    end interface gee_scad_fit

contains

    function gee_fit(y, x, groups, family, cov_struct, offset, max_iter, tol) result(res)
        !! GEE with canonical links and Liang-Zeger cluster-sandwich covariance.
        !! The design matrix x includes an intercept column if desired.
        real(dp), intent(in) :: y(:)            !! response, length n
        real(dp), intent(in) :: x(:,:)          !! predictor matrix (n,p)
        integer, intent(in) :: groups(:)        !! arbitrary integer cluster labels, length n
        character(len=*), intent(in), optional :: family !! gaussian/binomial/poisson
        character(len=*), intent(in), optional :: cov_struct !! independence/exchangeable
        real(dp), intent(in), optional :: offset(:) !! fixed linear-predictor offsets, length n
        integer, intent(in), optional :: max_iter !! maximum Fisher-scoring updates, default 100
        real(dp), intent(in), optional :: tol      !! step convergence tolerance, default 1e-9
        type(gee_results) :: res
        real(dp), allocatable :: off(:), beta(:), mu(:), variance(:), deriv(:), pearson(:)
        real(dp), allocatable :: bread(:,:), score(:), delta(:), invbread(:,:), meat(:,:)
        integer, allocatable :: gindex(:), group_label(:), group_size(:)
        real(dp) :: rho, rho_new, scale, step, tolerance, cross, pairs, rsq, ss, corr_den
        integer :: n, p, i, j, it, g, ng, maxit, maxgroup
        logical :: ok, converged, exchangeable
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (n<3 .or. p<1 .or. p>=n .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), n>p>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite responses or predictors'
            return
        end if
        if (present(family)) res%family=family
        if (present(cov_struct)) res%cov_struct=cov_struct
        select case (trim(res%family))
        case ('gaussian')
        case ('binomial')
            if (any(y/=0.0_dp .and. y/=1.0_dp)) then
                res%message='Binomial GEE currently requires Bernoulli responses'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(y/=anint(y))) then
                res%message='Poisson GEE requires nonnegative integer responses'
                return
            end if
        case default
            res%message='Unsupported GEE family'
            return
        end select
        select case (trim(res%cov_struct))
        case ('independence')
            exchangeable=.false.
        case ('exchangeable')
            exchangeable=.true.
        case default
            res%message='Unsupported GEE working correlation'
            return
        end select
        allocate(off(n),gindex(n),group_label(n),group_size(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='GEE offset length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite GEE offsets'
                return
            end if
            off=offset
        end if
        ng=0
        group_size=0
        do i=1,n
            g=0
            do j=1,ng
                if (groups(i)==group_label(j)) then
                    g=j
                    exit
                end if
            end do
            if (g==0) then
                ng=ng+1
                group_label(ng)=groups(i)
                g=ng
            end if
            gindex(i)=g
            group_size(g)=group_size(g)+1
        end do
        res%n_groups=ng
        maxgroup=maxval(group_size(1:ng))
        if (exchangeable .and. maxgroup<=1) then
            res%message='Exchangeable GEE requires repeated observations within clusters'
            return
        end if
        maxit=100
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<=0 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            res%message='Invalid GEE optimizer settings'
            return
        end if
        allocate(beta(p),mu(n),variance(n),deriv(n),pearson(n), &
                 bread(p,p),score(p),delta(p),invbread(p,p),meat(p,p))
        beta=0.0_dp
        rho=0.0_dp
        converged=.false.
        do it=1,maxit
            call gee_working(y,x,off,beta,res%family,mu,variance,deriv,pearson,ok)
            if (.not. ok) then
                res%message='GEE linear predictor overflow or invalid variance'
                return
            end if
            call gee_matrices(x,variance,deriv,pearson,gindex,ng,group_size,rho,bread,score)
            call gee_linear_solve(bread,score,delta,ok)
            if (.not. ok) then
                res%message='Singular GEE bread matrix'
                return
            end if
            step=min(1.0_dp,4.0_dp/max(4.0_dp,maxval(abs(delta))))
            beta=beta+step*delta
            rho_new=rho
            if (exchangeable) then
                call gee_working(y,x,off,beta,res%family,mu,variance,deriv,pearson,ok)
                if (.not. ok) then
                    res%message='GEE mean update overflow'
                    return
                end if
                rsq=sum(pearson*pearson)
                scale=rsq/max(1.0_dp,real(n-p,dp))
                cross=0.0_dp
                pairs=0.0_dp
                do g=1,ng
                    ss=sum(pearson,mask=gindex==g)
                    cross=cross+0.5_dp*(ss*ss-sum(pearson*pearson,mask=gindex==g))
                    pairs=pairs+0.5_dp*real(group_size(g)*(group_size(g)-1),dp)
                end do
                if (pairs>real(p,dp) .and. scale>1.0e-14_dp) then
                    corr_den=scale*(pairs-real(p,dp))
                    rho_new=cross/corr_den
                    rho_new=max(-1.0_dp/real(maxgroup-1,dp)+1.0e-6_dp, &
                        min(1.0_dp-1.0e-6_dp,rho_new))
                else
                    rho_new=0.0_dp
                end if
            end if
            res%iterations=it
            if (maxval(abs(step*delta))<tolerance .and. &
                abs(rho_new-rho)<max(tolerance,1.0e-9_dp)) then
                rho=rho_new
                converged=.true.
                exit
            end if
            rho=rho_new
        end do
        call gee_working(y,x,off,beta,res%family,mu,variance,deriv,pearson,ok)
        if (.not. ok) then
            res%message='GEE final variance invalid'
            return
        end if
        call gee_matrices(x,variance,deriv,pearson,gindex,ng,group_size,rho,bread,score,meat)
        call gee_inverse(bread,invbread,ok)
        if (.not. ok) then
            res%message='GEE information singular at fitted coefficients'
            return
        end if
        res%params=beta
        res%fittedvalues=mu
        res%dep_params=rho
        if (res%family=='gaussian') then
            res%scale=sum(pearson*pearson)/real(n-p,dp)
        else
            res%scale=1.0_dp
        end if
        res%cov_naive=res%scale*invbread
        res%cov_robust=matmul(matmul(invbread,meat),invbread)
        res%bse=sqrt(max(0.0_dp,[(res%cov_robust(i,i),i=1,p)]))
        res%zvalues=0.0_dp*beta
        res%pvalues=0.0_dp*beta+1.0_dp
        do i=1,p
            if (res%bse(i)<=0.0_dp) cycle
            res%zvalues(i)=beta(i)/res%bse(i)
            res%pvalues(i)=erfc(abs(res%zvalues(i))/sqrt(2.0_dp))
        end do
        res%score_inf_norm=maxval(abs(score))
        res%converged=converged
        if (converged) then
            res%status=0
            res%message='Converged'
        else
            res%status=2
            res%message='GEE iteration limit reached'
        end if
    end function gee_fit

    function gee_fit_regularized(y,x,groups,pen_wt,family,cov_struct,offset,scad_param, &
                                 max_iter,ddof_scale,update_assoc,ctol,ztol,eps,scale) result(res)
        !! Penalized GEE with locally quadratic SCAD approximation, following
        !! statsmodels GEE.fit_regularized (Wang, Zhou and Qu, 2012).
        !! One penalty weight applies to every coefficient, including intercepts.
        real(dp), intent(in) :: y(:)              !! outcomes, length n
        real(dp), intent(in) :: x(:,:)            !! covariates, shape (n,p)
        integer, intent(in) :: groups(:)          !! arbitrary integer cluster labels, length n
        real(dp), intent(in) :: pen_wt             !! SCAD penalty weight, >=0
        character(len=*), intent(in), optional :: family    !! gaussian/binomial/poisson
        character(len=*), intent(in), optional :: cov_struct !! independence/exchangeable
        real(dp), intent(in), optional :: offset(:) !! linear predictor offsets (n)
        real(dp), intent(in), optional :: scad_param !! SCAD shape (>1), default 3.7
        integer, intent(in), optional :: max_iter   !! update limit, default 100
        integer, intent(in), optional :: ddof_scale !! scale correction, default p
        integer, intent(in), optional :: update_assoc !! association update interval, default 5
        real(dp), intent(in), optional :: ctol     !! update L2 convergence tolerance, default 1e-5
        real(dp), intent(in), optional :: ztol     !! post-fit zero cutoff, default 0.001
        real(dp), intent(in), optional :: eps      !! SCAD quadratic smoothing, default 1e-6
        real(dp), intent(in), optional :: scale    !! optional fixed dispersion, >0
        type(gee_regularized_results) :: res
        real(dp), allocatable :: off(:), beta(:), mu(:), v(:), dmu(:), z(:)
        real(dp), allocatable :: bread(:,:), score(:), meat(:,:), h(:,:), hinv(:,:), rhs(:), delta(:), en(:)
        real(dp), allocatable :: history(:,:)
        integer, allocatable :: group(:), group_label(:), group_size(:)
        integer :: n,p,ng,g,i,j,it,maxit,nacc,ddof,assoc_interval,maxgroup
        real(dp) :: a,pen,tolerance,zero_tol,smooth,rho,ap,sc,scale_now
        logical :: ok,exchangeable,converged
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (n<3 .or. p<1 .or. p>=n .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), n>p>=1'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite responses or predictors'
            return
        end if
        if (present(family)) res%family=family
        if (present(cov_struct)) res%cov_struct=cov_struct
        select case (trim(res%family))
        case ('gaussian')
        case ('binomial')
            if (any(y/=0.0_dp .and. y/=1.0_dp)) then
                res%message='Binomial GEE requires Bernoulli responses'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(y/=anint(y))) then
                res%message='Poisson GEE requires nonnegative integer responses'
                return
            end if
        case default
            res%message='Unsupported canonical-link GEE family'
            return
        end select
        select case (trim(res%cov_struct))
        case ('independence')
            exchangeable=.false.
        case ('exchangeable')
            exchangeable=.true.
        case default
            res%message='Unsupported GEE working correlation'
            return
        end select
        pen=pen_wt
        a=3.7_dp
        if (present(scad_param)) a=scad_param
        maxit=100
        if (present(max_iter)) maxit=max_iter
        ddof=p
        if (present(ddof_scale)) ddof=ddof_scale
        assoc_interval=5
        if (present(update_assoc)) assoc_interval=update_assoc
        tolerance=1.0e-5_dp
        if (present(ctol)) tolerance=ctol
        zero_tol=1.0e-3_dp
        if (present(ztol)) zero_tol=ztol
        smooth=1.0e-6_dp
        if (present(eps)) smooth=eps
        if (.not. ieee_is_finite(pen) .or. .not. ieee_is_finite(a) .or. &
            .not. ieee_is_finite(tolerance) .or. .not. ieee_is_finite(zero_tol) .or. &
            .not. ieee_is_finite(smooth)) then
            res%message='Nonfinite GEE regularization settings'
            return
        end if
        if (pen<0.0_dp .or. a<=1.0_dp .or. maxit<=0 .or. ddof<0 .or. ddof>=n .or. &
            assoc_interval<=0 .or. tolerance<=0.0_dp .or. zero_tol<0.0_dp .or. smooth<=0.0_dp) then
            res%message='Invalid SCAD weight, shape, iteration or convergence setting'
            return
        end if
        if (present(scale)) then
            if (.not. ieee_is_finite(scale) .or. scale<=0.0_dp) then
                res%message='Fixed dispersion must be positive and finite'
                return
            end if
        end if
        allocate(off(n),group(n),group_label(n),group_size(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='GEE offset length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite GEE offsets'
                return
            end if
            off=offset
        end if
        ng=0
        group_size=0
        do i=1,n
            g=0
            do j=1,ng
                if (groups(i)==group_label(j)) then
                    g=j
                    exit
                end if
            end do
            if (g==0) then
                ng=ng+1
                group_label(ng)=groups(i)
                g=ng
            end if
            group(i)=g
            group_size(g)=group_size(g)+1
        end do
        res%n_groups=ng
        maxgroup=maxval(group_size(1:ng))
        if (exchangeable .and. maxgroup<=1) then
            res%message='Exchangeable GEE requires repeated observations within clusters'
            return
        end if
        res%penalty_weight=pen
        res%scad_parameter=a
        allocate(beta(p),mu(n),v(n),dmu(n),z(n),bread(p,p),score(p),meat(p,p), &
                 h(p,p),hinv(p,p),rhs(p),delta(p),en(p),history(p,maxit))
        beta=0.0_dp
        rho=0.0_dp
        nacc=0
        converged=.false.
        do it=1,maxit
            call gee_working(y,x,off,beta,res%family,mu,v,dmu,z,ok)
            if (.not. ok) then
                res%message='Invalid mean or variance in SCAD GEE update'
                res%status=3
                return
            end if
            call gee_matrices(x,v,dmu,z,group,ng,group_size,rho,bread,score)
            do j=1,p
                ap=abs(beta(j))
                if (pen==0.0_dp) then
                    en(j)=0.0_dp
                else if (ap<=pen) then
                    en(j)=pen/(smooth+ap)
                else if (ap<a*pen) then
                    en(j)=(a*pen-ap)/((a-1.0_dp)*(smooth+ap))
                else
                    en(j)=0.0_dp
                end if
            end do
            h=bread
            do j=1,p
                h(j,j)=h(j,j)+real(ng,dp)*en(j)
            end do
            rhs=score-real(ng,dp)*en*beta
            call gee_linear_solve(h,rhs,delta,ok)
            if (.not. ok) then
                res%status=3
                res%message='Singular matrix in SCAD GEE update'
                return
            end if
            scale_now=1.0_dp
            if (res%family=='gaussian') scale_now=sum(z*z)/real(n-ddof,dp)
            if (present(scale)) scale_now=scale
            if (.not. ieee_is_finite(scale_now) .or. scale_now<=0.0_dp) then
                res%status=3
                res%message='Invalid GEE dispersion estimate'
                return
            end if
            h=h*scale_now
            res%iterations=it
            ! Python statsmodels requires at least 21 accepted updates.
            if (it>21 .and. sqrt(sum(delta*delta))<tolerance) then
                converged=.true.
                exit
            end if
            beta=beta+delta
            if (.not. all(ieee_is_finite(beta))) then
                res%status=3
                res%message='Nonfinite SCAD GEE coefficient update'
                return
            end if
            nacc=nacc+1
            history(:,nacc)=beta
            if (exchangeable .and. it>1 .and. mod(it-1,assoc_interval)==0) then
                call gee_working(y,x,off,beta,res%family,mu,v,dmu,z,ok)
                if (.not. ok) then
                    res%status=3
                    res%message='Invalid mean during working-correlation update'
                    return
                end if
                call gee_scad_association(z,group,group_size,ng,n,ddof,maxgroup,rho,ok)
                if (.not. ok) then
                    res%status=3
                    res%message='Singular exchangeable working correlation'
                    return
                end if
            end if
        end do
        where (abs(beta)<zero_tol) beta=0.0_dp
        res%params=beta
        res%history=history(:,1:nacc)
        res%selected=beta/=0.0_dp
        res%n_selected=count(res%selected)
        call gee_working(y,x,off,beta,res%family,mu,v,dmu,z,ok)
        if (.not. ok) then
            res%status=3
            res%message='Invalid means at thresholded SCAD solution'
            return
        end if
        if (exchangeable) then
            call gee_scad_association(z,group,group_size,ng,n,ddof,maxgroup,rho,ok)
            if (.not. ok) then
                res%status=3
                res%message='Invalid final exchangeable correlation'
                return
            end if
        end if
        call gee_matrices(x,v,dmu,z,group,ng,group_size,rho,bread,score,meat)
        call gee_inverse(h,hinv,ok)
        if (.not. ok) then
            res%status=3
            res%message='Singular penalized covariance matrix'
            return
        end if
        res%dep_params=rho
        res%fittedvalues=mu
        res%scale=1.0_dp
        if (res%family=='gaussian') res%scale=sum(z*z)/real(n-ddof,dp)
        if (present(scale)) res%scale=scale
        res%cov_naive=hinv
        res%cov_robust=matmul(matmul(hinv,meat),hinv)
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        res%bse=sqrt(max(0.0_dp,[(res%cov_robust(j,j),j=1,p)]))
        res%zvalues=0.0_dp*beta
        res%pvalues=0.0_dp*beta+1.0_dp
        do j=1,p
            if (res%bse(j)>0.0_dp) then
                res%zvalues(j)=beta(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end if
        end do
        res%score_inf_norm=maxval(abs(score))
        res%converged=converged
        if (converged) then
            res%status=0
            res%message='SCAD GEE converged'
        else
            res%status=2
            res%message='SCAD GEE iteration limit reached'
        end if
    end function gee_fit_regularized

    subroutine gee_scad_association(z,group,group_size,ng,n,ddof,maxgroup,rho,ok)
        !! Match statsmodels' exchangeable Pearson moment normalization.
        real(dp), intent(in) :: z(:)             !! Pearson residuals, length n
        integer, intent(in) :: group(:)          !! mapped group indices, length n
        integer, intent(in) :: group_size(:)     !! counts by group index
        integer, intent(in) :: ng                !! cluster count
        integer, intent(in) :: n                 !! total observation count
        integer, intent(in) :: ddof              !! dispersion correction
        integer, intent(in) :: maxgroup          !! maximum cluster size
        real(dp), intent(out) :: rho             !! exchangeable working correlation
        logical, intent(out) :: ok               !! stable moment estimate
        real(dp) :: pairs, cross, zz, sg, scale_now
        integer :: g
        pairs=0.0_dp
        cross=0.0_dp
        zz=sum(z*z)
        ok=.false.
        if (zz<=tiny(zz)) return
        do g=1,ng
            sg=sum(z,mask=group==g)
            cross=cross+0.5_dp*(sg*sg-sum(z*z,mask=group==g))
            pairs=pairs+0.5_dp*real(group_size(g)*(group_size(g)-1),dp)
        end do
        if (pairs<=real(ddof,dp)) return
        scale_now=zz/real(n-ddof,dp)
        rho=cross/(scale_now*(pairs-real(ddof,dp)))
        if (.not. ieee_is_finite(rho)) return
        rho=max(-1.0_dp/real(maxgroup-1,dp)+1.0e-8_dp,min(1.0_dp-1.0e-8_dp,rho))
        ok=.true.
    end subroutine gee_scad_association

    subroutine gee_working(y,x,offset,beta,family,mu,v,dmu,z,ok)
        real(dp), intent(in) :: y(:)         !! observed response (n)
        real(dp), intent(in) :: x(:,:)       !! design (n,p)
        real(dp), intent(in) :: offset(:)    !! fixed link offsets (n)
        real(dp), intent(in) :: beta(:)      !! candidate coefficients (p)
        character(len=*), intent(in) :: family !! response family
        real(dp), intent(out) :: mu(:)       !! means (n)
        real(dp), intent(out) :: v(:)        !! variance function (n)
        real(dp), intent(out) :: dmu(:)      !! derivative of mean w.r.t. link (n)
        real(dp), intent(out) :: z(:)        !! Pearson residuals (n)
        logical, intent(out) :: ok          !! valid moments
        real(dp) :: eta(size(y))
        eta=matmul(x,beta)+offset
        ok=.true.
        if (.not. all(ieee_is_finite(eta))) then
            ok=.false.
            return
        end if
        select case (trim(family))
        case ('gaussian')
            mu=eta
            v=1.0_dp
            dmu=1.0_dp
        case ('binomial')
            mu=1.0_dp/(1.0_dp+exp(-max(-30.0_dp,min(30.0_dp,eta))))
            v=max(1.0e-12_dp,mu*(1.0_dp-mu))
            dmu=mu*(1.0_dp-mu)
        case ('poisson')
            if (maxval(eta)>30.0_dp) then
                ok=.false.
                return
            end if
            mu=exp(max(-30.0_dp,eta))
            v=max(1.0e-12_dp,mu)
            dmu=mu
        end select
        z=(y-mu)/sqrt(v)
        ok=all(ieee_is_finite(z))
    end subroutine gee_working

    subroutine gee_matrices(x,v,dmu,z,group,ng,group_size,rho,bread,score,meat)
        !! Sum cluster scores and information without forming dense V_g^-1.
        real(dp), intent(in) :: x(:,:)          !! design (n,p)
        real(dp), intent(in) :: v(:)            !! response variance function (n)
        real(dp), intent(in) :: dmu(:)          !! response derivative (n)
        real(dp), intent(in) :: z(:)            !! Pearson residual (n)
        integer, intent(in) :: group(:)        !! mapped group identifiers (n)
        integer, intent(in) :: ng              !! number of groups
        integer, intent(in) :: group_size(:)   !! group counts
        real(dp), intent(in) :: rho            !! working exchangeable correlation
        real(dp), intent(out) :: bread(:,:)    !! GEE sensitivity (p,p)
        real(dp), intent(out) :: score(:)      !! GEE total score (p)
        real(dp), intent(out), optional :: meat(:,:) !! score outer products (p,p)
        real(dp) :: d(size(x,2)), sd(size(x,2)), dz(size(x,2)), sg(size(x,2))
        real(dp) :: denom, adjust, sumz, invfac
        integer :: g, i, j, k, p
        p=size(x,2)
        bread=0.0_dp
        score=0.0_dp
        if (present(meat)) meat=0.0_dp
        do g=1,ng
            sd=0.0_dp
            dz=0.0_dp
            sumz=0.0_dp
            do i=1,size(z)
                if (group(i)/=g) cycle
                d=x(i,:)*dmu(i)/sqrt(v(i))
                sd=sd+d
                dz=dz+d*z(i)
                sumz=sumz+z(i)
                do j=1,p
                    do k=1,p
                        bread(j,k)=bread(j,k)+d(j)*d(k)/max(1.0e-12_dp,1.0_dp-rho)
                    end do
                end do
            end do
            invfac=1.0_dp/max(1.0e-12_dp,1.0_dp-rho)
            denom=1.0_dp+real(group_size(g)-1,dp)*rho
            adjust=rho/denom
            do j=1,p
                do k=1,p
                    bread(j,k)=bread(j,k)-invfac*adjust*sd(j)*sd(k)
                end do
            end do
            sg=invfac*(dz-adjust*sd*sumz)
            score=score+sg
            if (present(meat)) then
                do j=1,p
                    do k=1,p
                        meat(j,k)=meat(j,k)+sg(j)*sg(k)
                    end do
                end do
            end if
        end do
    end subroutine gee_matrices

    subroutine gee_linear_solve(a,b,x,ok)
        !! Small dense system with Gaussian elimination and scaled partial pivoting.
        real(dp), intent(in) :: a(:,:)        !! nonsingular coefficient matrix (p,p)
        real(dp), intent(in) :: b(:)          !! right-hand side (p)
        real(dp), intent(out) :: x(:)         !! solution (p)
        logical, intent(out) :: ok           !! solver success
        real(dp) :: aa(size(b),size(b)), bb(size(b)), pivot_row(size(b)), fac, temp, scale
        integer :: n,i,k,ip
        n=size(b)
        aa=a
        bb=b
        scale=max(1.0_dp,maxval(abs(a)))
        ok=.false.
        do k=1,n
            ip=maxloc(abs(aa(k:n,k)),dim=1)+k-1
            if (abs(aa(ip,k))<=1.0e-13_dp*scale) return
            if (ip/=k) then
                pivot_row=aa(ip,:)
                aa(ip,:)=aa(k,:)
                aa(k,:)=pivot_row
                temp=bb(ip)
                bb(ip)=bb(k)
                bb(k)=temp
            end if
            do i=k+1,n
                fac=aa(i,k)/aa(k,k)
                aa(i,k:n)=aa(i,k:n)-fac*aa(k,k:n)
                bb(i)=bb(i)-fac*bb(k)
            end do
        end do
        x=0.0_dp
        do k=n,1,-1
            x(k)=(bb(k)-sum(aa(k,k+1:n)*x(k+1:n)))/aa(k,k)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine gee_linear_solve

    subroutine gee_inverse(a,inverse,ok)
        !! Invert the GEE sensitivity matrix through p linear solves.
        real(dp), intent(in) :: a(:,:)         !! sensitivity matrix (p,p)
        real(dp), intent(out) :: inverse(:,:) !! inverse sensitivity (p,p)
        logical, intent(out) :: ok           !! success flag
        real(dp) :: e(size(a,1)), x(size(a,1))
        integer :: j
        inverse=0.0_dp
        do j=1,size(a,1)
            e=0.0_dp
            e(j)=1.0_dp
            call gee_linear_solve(a,e,x,ok)
            if (.not. ok) return
            inverse(:,j)=x
        end do
        inverse=0.5_dp*(inverse+transpose(inverse))
    end subroutine gee_inverse

    function gee_predict(self,x,offset) result(mu)
        !! Marginal means at new covariates and fixed link offsets.
        class(gee_results), intent(in) :: self !! fitted GEE
        real(dp), intent(in) :: x(:,:)       !! new design (m,p)
        real(dp), intent(in), optional :: offset(:) !! new fixed offsets (m)
        real(dp), allocatable :: mu(:)      !! response means (m)
        real(dp), allocatable :: eta(:)
        integer :: n
        n=size(x,1)
        allocate(mu(n))
        mu=ieee_value(1.0_dp,ieee_quiet_nan)
        if (.not. allocated(self%params)) return
        if (size(x,2)/=size(self%params)) return
        eta=matmul(x,self%params)
        if (present(offset)) then
            if (size(offset)/=n) return
            eta=eta+offset
        end if
        select case (self%family)
        case ('gaussian')
            mu=eta
        case ('binomial')
            mu=1.0_dp/(1.0_dp+exp(-max(-30.0_dp,min(30.0_dp,eta))))
        case ('poisson')
            if (maxval(eta)>30.0_dp) return
            mu=exp(max(-30.0_dp,eta))
        end select
    end function gee_predict
end module statsmodels_gee
