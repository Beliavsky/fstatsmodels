! SPDX-License-Identifier: MIT
! Instrumental-variable two-stage least squares and generalized method of moments.
! Independent Fortran 2008 implementation of the algorithms used in
! statsmodels.sandbox.regression.gmm (IV2SLS, LinearIVGMM, and IVGMM).
module statsmodels_iv_gmm
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: small = 1.0e-13_dp
    public :: iv2sls_fit, linear_ivgmm_fit, ivgmm_fit, iv_gmm_results, iv_prediction_callback

    public :: linear_ivgmm_cue_fit, ivgmm_cue_fit, ivgmm_cue_criterion

    public :: gmm_results, gmm_fit, gmm_cue_fit, gmm_cue_criterion
    public :: gmm_moment_callback, gmm_jacobian_callback

    public :: dist_quantiles_gmm_fit, dist_quantiles_gmm_results
    public :: dist_cdf_callback, dist_cdf_jacobian_callback

    abstract interface
        subroutine dist_cdf_callback(beta, x, cdf)
            import :: dp
            real(dp), intent(in) :: beta(:)
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: cdf(:)
        end subroutine dist_cdf_callback
        subroutine dist_cdf_jacobian_callback(beta, x, jacobian)
            import :: dp
            real(dp), intent(in) :: beta(:)
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: jacobian(:,:) ! (nquantiles,nparams)
        end subroutine dist_cdf_jacobian_callback
    end interface

    type :: dist_quantiles_gmm_results
        real(dp), allocatable :: params(:), bse(:), tvalues(:), pvalues(:), cov_params(:,:)
        real(dp), allocatable :: pquant(:), xquant(:), fitted_cdf(:), moments(:)
        real(dp), allocatable :: weight_matrix(:,:), moment_cov(:,:), moment_jacobian(:,:), gradient(:)
        real(dp) :: objective=0.0_dp, j_stat=0.0_dp, j_pvalue=1.0_dp, grad_norm=0.0_dp
        integer :: nobs=0, k_params=0, k_moments=0, df_j=0, iterations=0, status=1
        logical :: converged=.false., j_test_valid=.false., sample_has_ties=.false.
        character(len=16) :: weight_method=''
        character(len=200) :: message='Not fitted'
    end type dist_quantiles_gmm_results

    abstract interface
        subroutine gmm_moment_callback(beta,data,moments)
            import :: dp
            real(dp), intent(in) :: beta(:)
            real(dp), intent(in) :: data(:,:)
            real(dp), intent(out) :: moments(:,:) ! (nobs,nmoments)
        end subroutine gmm_moment_callback
        subroutine gmm_jacobian_callback(beta,data,jacobian)
            import :: dp
            real(dp), intent(in) :: beta(:)
            real(dp), intent(in) :: data(:,:)
            real(dp), intent(out) :: jacobian(:,:,:) ! (nobs,nmoments,nparams)
        end subroutine gmm_jacobian_callback
    end interface

    type :: gmm_results
        real(dp), allocatable :: params(:), bse(:), tvalues(:), pvalues(:)
        real(dp), allocatable :: moments(:), moment_jacobian(:,:), cov_params(:,:)
        real(dp), allocatable :: weight_matrix(:,:), moment_cov(:,:), gradient(:)
        real(dp) :: objective=0.0_dp, j_stat=0.0_dp, j_pvalue=1.0_dp
        real(dp) :: grad_norm=0.0_dp
        integer :: nobs=0, k_params=0, k_moments=0, df_j=0, nstep=0, iterations=0
        integer :: status=1, n_clusters=0
        logical :: converged=.false., j_test_valid=.false., continuously_updated=.false.
        logical :: cluster_corrected=.false., centered=.false., weights_converged=.false.
        character(len=16) :: weight_method='', method=''
        character(len=200) :: message='Not fitted'
    end type gmm_results

    abstract interface
        subroutine iv_prediction_callback(beta, x, predicted)
            import :: dp
            real(dp), intent(in) :: beta(:)       !! Parameter vector, (k)
            real(dp), intent(in) :: x(:,:)        !! Model covariates, (n,p)
            real(dp), intent(out) :: predicted(:) !! Predicted observations, (n)
        end subroutine iv_prediction_callback
    end interface

    ! Dense cluster indices are prepared once, then reused for every weight evaluation.
    type :: cluster_layout
        integer, allocatable :: id(:)
        integer :: ng = 0
        real(dp) :: factor = 1.0_dp
    end type cluster_layout

    type :: iv_gmm_results
        !! Fitted linear or nonlinear IV/GMM estimator.
        real(dp), allocatable :: params(:)            !! Coefficients, (k)
        real(dp), allocatable :: bse(:)               !! Sandwich or conventional standard errors, (k)
        real(dp), allocatable :: cov_params(:,:)      !! Parameter covariance, (k,k)
        real(dp), allocatable :: tvalues(:)           !! Coefficient / bse, (k)
        real(dp), allocatable :: pvalues(:)           !! Two-sided normal approximation, (k)
        real(dp), allocatable :: fittedvalues(:)      !! Fitted observations, (n)
        real(dp), allocatable :: resid(:)             !! y - fittedvalues, (n)
        real(dp), allocatable :: moments(:)           !! Sample mean of instruments times errors, (l)
        real(dp), allocatable :: weight_matrix(:,:)   !! Weight used for final estimation, (l,l)
        real(dp), allocatable :: moment_cov(:,:)      !! Estimated moment long-run covariance, (l,l)
        real(dp) :: objective = 0.0_dp               !! n*g'W*g (also J statistic for optimal GMM)
        real(dp) :: j_stat = 0.0_dp                  !! Hansen J when overidentified and optimal weighted
        real(dp) :: j_pvalue = 1.0_dp                !! chi-square upper-tail probability
        real(dp) :: ssr = 0.0_dp                     !! Residual sum of squares
        integer :: nobs = 0                         !! Number of observations
        integer :: k_params = 0                     !! Number of parameters
        integer :: k_instruments = 0                !! Number of instruments
        integer :: df_resid = 0                     !! nobs - k_params
        integer :: df_j = 0                         !! k_instruments - k_params
        integer :: iterations = 0                   !! Total nonlinear optimizer iterations
        integer :: nstep = 0                        !! Number of GMM weighting stages
        integer :: status = 1                       !! 0 success; otherwise inspect message
        logical :: converged = .false.              !! Optimizer converged
        logical :: j_test_valid = .false.           !! True for feasible efficient GMM, df_j>0
        character(len=16) :: method = ''             !! Estimator name, including CUE variants
        character(len=16) :: weight_method = ''      !! 'HC0', 'HC1', 'HAC', 'iid', or 'cluster'
        character(len=200) :: message = 'Not fitted'
        integer :: n_clusters = 0                   !! Distinct one-way clusters, zero otherwise
        logical :: cluster_corrected = .false.      !! CR1 finite-sample multiplier applied
        logical :: continuously_updated = .false.   !! True for CUE (no discrete weighting stages)
        real(dp), allocatable :: cue_gradient(:)    !! Gradient of g'S^-1*g (without n multiplier)
        real(dp) :: cue_grad_norm = 0.0_dp           !! Gradient norm scaled by initial information
    contains
        procedure :: predict => iv_predict
        procedure :: predict_nonlinear => iv_predict_nonlinear
    end type iv_gmm_results

contains

    function dist_quantiles_gmm_fit(y,start_params,cdf_func,pquant,weight_method,weight_matrix, &
                                    max_iter,tol,jacobian) result(res)
        !! CDF matching at interpolated empirical quantiles of an iid continuous sample.
        !! The default weight is the inverse Brownian-bridge covariance at pquant.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: start_params(:)
        procedure(dist_cdf_callback) :: cdf_func
        real(dp), intent(in), optional :: pquant(:)
        character(len=*), intent(in), optional :: weight_method
        real(dp), intent(in), optional :: weight_matrix(:,:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        type(dist_quantiles_gmm_results) :: res
        real(dp), parameter :: default_p(8)=[0.01_dp,0.05_dp,0.1_dp,0.4_dp,0.6_dp,0.9_dp,0.95_dp,0.99_dp]
        real(dp), allocatable :: p(:), xq(:), sorted(:), work(:), s(:,:), w(:,:), beta(:), trial_beta(:)
        real(dp), allocatable :: g(:), d(:,:), grad(:), ib(:,:), bread(:,:), sc(:), dir(:)
        real(dp), allocatable :: newg(:), newd(:,:), newgrad(:), newib(:,:)
        real(dp) :: position, frac, tolerance, nan, q, newq, slope, alpha, newgn
        integer :: n,k,l,i,j,idx,lim,it,trial
        logical :: ok,accepted

        n=size(y)
        k=size(start_params)
        p=default_p
        if (present(pquant)) p=pquant
        l=size(p)
        res%nobs=n
        res%k_params=k
        res%k_moments=l
        res%df_j=l-k
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%j_pvalue=nan
        res%message='Require finite sample and start, nobs > nparams >= 1, nquantiles >= nparams'
        if (k<1.or.n<=k.or.l<k) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(start_params))) return
        res%message='Quantile probabilities must be finite, strictly increasing and in (0,1)'
        if (.not.all(ieee_is_finite(p))) return
        if (any(p<=0.0_dp).or.any(p>=1.0_dp)) return
        if (any(p(2:l)<=p(1:l-1))) return
        lim=300
        if (present(max_iter)) lim=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        res%message='Invalid optimizer tolerance or iteration limit'
        if (lim<1.or..not.ieee_is_finite(tolerance)) return
        if (tolerance<=0.0_dp) return

        ! Quantile probabilities are fixed; their joint asymptotic covariance is
        ! min(p_i,p_j)-p_i*p_j, without the 1/n factor.
        allocate(s(l,l),xq(l),sorted(n),work(n))
        do j=1,l
            do i=1,l
                s(i,j)=min(p(i),p(j))*(1.0_dp-max(p(i),p(j)))
            end do
        end do
        res%weight_method='optimal'
        if (present(weight_matrix)) res%weight_method='custom'
        if (present(weight_method)) then
            res%message='Unknown weight method (optimal, identity, custom)'
            if (len_trim(weight_method)>len(res%weight_method)) return
            res%weight_method=weight_method
        end if
        res%message='Use weight_matrix only with custom weighting; custom weighting requires a matrix'
        if (present(weight_matrix).neqv.(res%weight_method=='custom')) return
        select case (res%weight_method)
        case ('optimal')
            call inverse_spd(s,w,ok)
            if (.not.ok) then
                res%status=2
                res%message='Singular quantile covariance'
                return
            end if
        case ('identity')
            allocate(w(l,l))
            w=0.0_dp
            do i=1,l
                w(i,i)=1.0_dp
            end do
        case ('custom')
            res%message='Custom weight must have shape (nquantiles,nquantiles)'
            if (any(shape(weight_matrix)/=[l,l])) return
            w=weight_matrix
            call check_spd(w,ok)
            if (.not.ok) then
                res%status=2
                res%message='Custom weight is not symmetric positive definite'
                return
            end if
            w=0.5_dp*w+0.5_dp*transpose(w)
        case default
            res%message='Unknown weight method (optimal, identity, custom)'
            return
        end select
        sorted=y
        call quantile_gmm_sort(sorted,work,1,n)
        res%sample_has_ties=any(sorted(2:n)==sorted(1:n-1))
        do i=1,l
            position=real(n-1,dp)*p(i)
            idx=min(n,1+int(position))
            frac=position-real(idx-1,dp)
            xq(i)=(1.0_dp-frac)*sorted(idx)+frac*sorted(min(n,idx+1))
        end do
        deallocate(sorted,work)
        if (.not.all(ieee_is_finite(xq))) then
            res%status=2
            res%message='Nonfinite empirical quantiles'
            return
        end if
        res%pquant=p
        res%xquant=xq
        res%moment_cov=s
        res%weight_matrix=w

        ! Damped Gauss-Newton with an Armijo line search. The covariance is
        ! fixed, so there is no reweighting or CUE derivative to compute.
        beta=start_params
        call quantile_gmm_evaluate(beta,xq,p,w,cdf_func,jacobian,g,d,grad,q,ib,ok)
        if (.not.ok) then
            res%status=2
            res%message='Invalid initial CDF/derivative or rank deficient moment Jacobian'
            return
        end if
        allocate(sc(k))
        do i=1,k
            sc(i)=sqrt(0.5_dp*ib(i,i))
        end do
        res%grad_norm=maxval(abs(grad)*sc)
        do it=1,lim
            if (res%grad_norm<=tolerance) exit
            dir=-0.5_dp*matmul(ib,grad)
            slope=dot_product(grad,dir)
            if (.not.ieee_is_finite(slope).or.slope>=0.0_dp) exit
            alpha=1.0_dp
            accepted=.false.
            do trial=1,50
                trial_beta=beta+alpha*dir
                call quantile_gmm_evaluate(trial_beta,xq,p,w,cdf_func,jacobian,newg,newd,newgrad,newq,newib,ok)
                if (ok) then
                    newgn=maxval(abs(newgrad)*sc)
                    if (newq<=q+1.0e-4_dp*alpha*slope.or. &
                        (abs(newq-q)<=8.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(q)).and.newgn<0.8_dp*res%grad_norm)) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=0.5_dp*alpha
            end do
            if (.not.accepted) exit
            res%iterations=res%iterations+1
            beta=trial_beta
            g=newg
            d=newd
            grad=newgrad
            q=newq
            ib=newib
            res%grad_norm=newgn
        end do
        res%params=beta
        res%moments=g
        res%fitted_cdf=g+p
        res%moment_jacobian=d
        res%gradient=grad
        res%objective=real(n,dp)*q
        res%j_stat=res%objective
        bread=matmul(ib,matmul(transpose(d),w))
        res%cov_params=matmul(bread,matmul(s,transpose(bread)))/real(n,dp)
        res%cov_params=0.5_dp*res%cov_params+0.5_dp*transpose(res%cov_params)
        if (.not.all(ieee_is_finite(res%cov_params)).or..not.ieee_is_finite(res%objective)) then
            res%status=2
            res%message='Nonfinite final covariance or objective'
            return
        end if
        allocate(res%bse(k),res%tvalues(k),res%pvalues(k))
        res%tvalues=nan
        res%pvalues=nan
        do i=1,k
            res%bse(i)=sqrt(max(0.0_dp,res%cov_params(i,i)))
            if (res%bse(i)>0.0_dp) then
                res%tvalues(i)=beta(i)/res%bse(i)
                res%pvalues(i)=erfc(abs(res%tvalues(i))/sqrt(2.0_dp))
            end if
        end do
        res%converged=res%grad_norm<=tolerance
        res%j_test_valid=res%converged.and.l>k.and.res%weight_method=='optimal'.and..not.res%sample_has_ties
        if (res%j_test_valid) res%j_pvalue=gamma_upper_reg(0.5_dp*real(l-k,dp),0.5_dp*res%j_stat)
        res%status=0
        res%message='OK'
        if (res%sample_has_ties) res%message='OK; tied observations, continuous-sample inference may be invalid'
        if (.not.res%converged) then
            res%status=3
            res%message='Quantile GMM optimizer did not reach scaled gradient tolerance'
        end if
    end function dist_quantiles_gmm_fit

    subroutine quantile_gmm_evaluate(beta,xq,p,w,cdf_func,jacobian,g,d,grad,q,ib,ok)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: xq(:)
        real(dp), intent(in) :: p(:)
        real(dp), intent(in) :: w(:,:)
        procedure(dist_cdf_callback) :: cdf_func
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        real(dp), allocatable, intent(out) :: g(:),d(:,:),grad(:),ib(:,:)
        real(dp), intent(out) :: q
        logical, intent(out) :: ok
        real(dp), allocatable :: bp(:), bm(:), fp(:), fm(:), wg(:), info(:,:)
        real(dp) :: h
        integer :: l,k,j
        l=size(p)
        k=size(beta)
        ok=.false.
        q=0.0_dp
        if (.not.all(ieee_is_finite(beta))) return
        allocate(g(l),d(l,k))
        ! Callbacks must fill every element; nonfinite outputs reject a trial.
        call cdf_func(beta,xq,g)
        if (.not.quantile_gmm_valid_cdf(g)) return
        g=g-p
        if (present(jacobian)) then
            call jacobian(beta,xq,d)
        else
            allocate(fp(l),fm(l))
            do j=1,k
                h=epsilon(1.0_dp)**(1.0_dp/3.0_dp)*max(1.0_dp,abs(beta(j)))
                bp=beta
                bm=beta
                bp(j)=beta(j)+h
                bm(j)=beta(j)-h
                if (.not.all(ieee_is_finite(bp)).or..not.all(ieee_is_finite(bm))) return
                call cdf_func(bp,xq,fp)
                call cdf_func(bm,xq,fm)
                if (.not.quantile_gmm_valid_cdf(fp).or..not.quantile_gmm_valid_cdf(fm)) return
                d(:,j)=(fp-fm)/(bp(j)-bm(j))
            end do
        end if
        if (.not.all(ieee_is_finite(d))) return
        wg=matmul(w,g)
        q=dot_product(g,wg)
        grad=2.0_dp*matmul(transpose(d),wg)
        if (.not.ieee_is_finite(q).or..not.all(ieee_is_finite(grad))) return
        q=max(0.0_dp,q)
        info=matmul(transpose(d),matmul(w,d))
        call inverse_spd(info,ib,ok)
    end subroutine quantile_gmm_evaluate

    logical function quantile_gmm_valid_cdf(f) result(ok)
        real(dp), intent(in) :: f(:)
        ok=.false.
        if (.not.all(ieee_is_finite(f))) return
        if (any(f<0.0_dp).or.any(f>1.0_dp)) return
        if (any(f(2:)<f(:size(f)-1)-8.0_dp*epsilon(1.0_dp))) return
        ok=.true.
    end function quantile_gmm_valid_cdf

    recursive subroutine quantile_gmm_sort(x,work,lo,hi)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call quantile_gmm_sort(x,work,lo,mid)
        call quantile_gmm_sort(x,work,mid+1,hi)
        i=lo
        j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=x(j)
                j=j+1
            else if (j>hi) then
                work(k)=x(i)
                i=i+1
            else if (x(i)<=x(j)) then
                work(k)=x(i)
                i=i+1
            else
                work(k)=x(j)
                j=j+1
            end if
        end do
        x(lo:hi)=work(lo:hi)
    end subroutine quantile_gmm_sort

    function gmm_fit(data,start_params,n_moments,moment_func,nstep,weight_method,hac_lags,centered, &
                     weight_matrix,max_iter,tol,groups,cluster_correction,jacobian) result(res)
        !! General moment-condition GMM. Initial W defaults to the identity.
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: start_params(:)
        integer, intent(in) :: n_moments
        procedure(gmm_moment_callback) :: moment_func
        integer, intent(in), optional :: nstep
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        real(dp), intent(in), optional :: weight_matrix(:,:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: cluster_correction
        procedure(gmm_jacobian_callback), optional :: jacobian
        type(gmm_results) :: res
        res=general_gmm_fit(data,start_params,n_moments,moment_func,.false.,nstep,weight_method,hac_lags, &
                            centered,weight_matrix,max_iter,tol,groups,cluster_correction,jacobian)
    end function gmm_fit

    function gmm_cue_fit(data,start_params,n_moments,moment_func,weight_method,hac_lags,centered, &
                         max_iter,tol,groups,cluster_correction,jacobian) result(res)
        !! CUE evaluates the covariance at every parameter vector, starting at start_params.
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: start_params(:)
        integer, intent(in) :: n_moments
        procedure(gmm_moment_callback) :: moment_func
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: cluster_correction
        procedure(gmm_jacobian_callback), optional :: jacobian
        type(gmm_results) :: res
        res=general_gmm_fit(data,start_params,n_moments,moment_func,.true.,weight_method=weight_method, &
                            hac_lags=hac_lags,centered=centered,max_iter=max_iter,tol=tol,groups=groups, &
                            cluster_correction=cluster_correction,jacobian=jacobian)
    end function gmm_cue_fit

    subroutine gmm_cue_criterion(data,params,n_moments,moment_func,objective,gradient,status, &
                                 weight_method,hac_lags,centered,groups,cluster_correction,jacobian)
        !! Returns unscaled Q and its total derivative; status=2 for singular covariance or bad callback.
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: params(:)
        integer, intent(in) :: n_moments
        procedure(gmm_moment_callback) :: moment_func
        real(dp), intent(out) :: objective
        real(dp), intent(out) :: gradient(:)
        integer, intent(out) :: status
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: cluster_correction
        procedure(gmm_jacobian_callback), optional :: jacobian
        type(gmm_results) :: res
        type(cluster_layout) :: clusters
        real(dp), allocatable :: m(:,:),d(:,:),g(:),w(:,:),s(:,:),grad(:)
        real(dp) :: tolerance
        integer :: ns,lag
        logical :: ok
        objective=ieee_value(0.0_dp,ieee_quiet_nan)
        gradient=objective
        status=1
        if (size(gradient)/=size(params)) return
        call general_options(data,params,n_moments,.true.,res,clusters,ns,lag,tolerance, &
                             weight_method=weight_method,hac_lags=hac_lags,centered=centered, &
                             groups=groups,cluster_correction=cluster_correction)
        status=res%status
        if (status/=0) return
        allocate(w(n_moments,n_moments))
        call general_evaluate(data,params,n_moments,moment_func,jacobian,.true.,res%weight_method,lag, &
                              res%centered,clusters,w,objective,grad,m,g,d,s,ok)
        status=2
        if (.not.ok) then
            objective=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        gradient=grad
        status=0
    end subroutine gmm_cue_criterion

    subroutine general_options(data,params,l,cue,res,clusters,ns,lag,tolerance,nstep,weight_method, &
                               hac_lags,centered,tol,groups,cluster_correction)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: params(:)
        integer, intent(in) :: l
        logical, intent(in) :: cue
        type(gmm_results), intent(out) :: res
        type(cluster_layout), intent(out) :: clusters
        integer, intent(out) :: ns
        integer, intent(out) :: lag
        real(dp), intent(out) :: tolerance
        integer, intent(in), optional :: nstep
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: cluster_correction
        type(iv_gmm_results) :: metadata
        integer :: n,k
        n=size(data,1)
        k=size(params)
        res%nobs=n
        res%k_params=k
        res%k_moments=l
        res%df_j=l-k
        res%continuously_updated=cue
        res%method='GMM'
        if (cue) res%method='GMM-CUE'
        res%message='Need nobs > nparams >= 1, nmoments >= nparams, and finite data/parameters'
        if (k<1.or.n<=k.or.l<k) return
        if (.not.all(ieee_is_finite(data)).or..not.all(ieee_is_finite(params))) return
        metadata%nobs=n
        metadata%k_params=k
        metadata%status=0
        call options_gmm(n,nstep,weight_method,hac_lags,centered,tol,ns,res%weight_method,lag, &
                         res%centered,tolerance,metadata)
        res%status=metadata%status
        res%message=metadata%message
        if (res%status/=0) return
        if (res%weight_method=='iid') then
            res%status=1
            res%message='iid factorization requires IV residuals; use HC0 for general moments'
            return
        end if
        call prepare_clusters(res%weight_method,groups,cluster_correction,metadata,clusters)
        res%status=metadata%status
        res%message=metadata%message
        res%n_clusters=metadata%n_clusters
        res%cluster_corrected=metadata%cluster_corrected
        if (res%status/=0) return
        if (cue.or.ns>1) then
            if (n-merge(1,0,res%centered)<l.or. &
                (res%weight_method=='cluster'.and.clusters%ng-merge(1,0,res%centered)<l)) then
                res%status=2
                res%message='Too few observations or clusters for invertible moment covariance'
                return
            end if
        end if
        res%message='OK'
    end subroutine general_options

    function general_gmm_fit(data,start_params,l,moment_func,cue,nstep,weight_method,hac_lags,centered, &
                             weight_matrix,max_iter,tol,groups,cluster_correction,jacobian) result(res)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: start_params(:)
        integer, intent(in) :: l
        procedure(gmm_moment_callback) :: moment_func
        logical, intent(in) :: cue
        integer, intent(in), optional :: nstep
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        real(dp), intent(in), optional :: weight_matrix(:,:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: cluster_correction
        procedure(gmm_jacobian_callback), optional :: jacobian
        type(gmm_results) :: res
        type(cluster_layout) :: clusters
        real(dp), allocatable :: beta(:),oldbeta(:),w(:,:),neww(:,:),s(:,:),m(:,:),g(:),d(:,:),grad(:)
        real(dp), allocatable :: info(:,:),ib(:,:),bread(:,:)
        real(dp) :: tolerance,obj,gn,nan
        integer :: ns,lag,lim,stage,its,i,n,k
        logical :: ok,conv
        call general_options(data,start_params,l,cue,res,clusters,ns,lag,tolerance,nstep, &
                             weight_method,hac_lags,centered,tol,groups,cluster_correction)
        if (res%status/=0) return
        n=res%nobs
        k=res%k_params
        lim=300
        if (present(max_iter)) lim=max_iter
        res%status=1
        res%message='Invalid optimizer iteration limit or initial weight shape'
        if (lim<1) return
        allocate(w(l,l))
        w=0.0_dp
        do i=1,l
            w(i,i)=1.0_dp
        end do
        if (present(weight_matrix)) then
            if (any(shape(weight_matrix)/=[l,l])) return
            w=weight_matrix
            call check_spd(w,ok)
            if (.not.ok) then
                res%status=2
                res%message='Initial weight is not positive definite'
                return
            end if
            w=0.5_dp*(w+transpose(w))
        end if
        if (cue) ns=1
        beta=start_params
        do stage=1,ns
            oldbeta=beta
            call general_optimize(data,beta,l,moment_func,jacobian,cue,res%weight_method,lag,res%centered, &
                                  clusters,w,tolerance,lim,obj,grad,m,g,d,s,gn,its,conv,ok)
            res%iterations=res%iterations+its
            if (.not.ok) then
                res%status=2
                res%message='Invalid callback, singular covariance or unidentified GMM Jacobian'
                return
            end if
            if (.not.cue) then
                res%nstep=stage
                call score_covariance(m,res%weight_method,lag,res%centered,s,ok,k,clusters)
                if (.not.ok) then
                    res%status=2
                    res%message='Invalid final moment covariance'
                    return
                end if
                if (stage>=2) then
                    call check_spd(s,ok)
                    if (.not.ok) then
                        res%status=2
                        res%message='Singular final moment covariance'
                        return
                    end if
                end if
            end if
            if (stage>=2.and.conv) then
                res%weights_converged=maxval(abs(beta-oldbeta))<=tolerance*(1.0_dp+maxval(abs(beta)))
            end if
            if (.not.conv.or.stage==ns.or.(stage>=3.and.res%weights_converged)) exit
            call inverse_spd(s,neww,ok)
            if (.not.ok) then
                res%status=2
                res%message='Singular moment covariance during reweighting'
                return
            end if
            w=neww
        end do
        res%params=beta
        res%moments=g
        res%moment_jacobian=d
        res%weight_matrix=w
        res%moment_cov=s
        res%gradient=grad
        res%grad_norm=gn
        res%objective=real(n,dp)*obj
        res%j_stat=res%objective
        info=matmul(transpose(d),matmul(w,d))
        call inverse_spd(info,ib,ok)
        if (.not.ok) then
            res%status=2
            res%message='Final moment Jacobian is rank deficient'
            return
        end if
        bread=matmul(ib,matmul(transpose(d),w))
        res%cov_params=matmul(bread,matmul(s,transpose(bread)))/real(n,dp)
        res%cov_params=0.5_dp*(res%cov_params+transpose(res%cov_params))
        if (.not.all(ieee_is_finite(res%cov_params)).or..not.ieee_is_finite(res%objective)) then
            res%status=2
            res%message='Nonfinite final GMM covariance or objective'
            return
        end if
        allocate(res%bse(k),res%tvalues(k),res%pvalues(k))
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%tvalues=nan
        res%pvalues=nan
        do i=1,k
            res%bse(i)=sqrt(max(0.0_dp,res%cov_params(i,i)))
            if (res%bse(i)>0.0_dp) then
                res%tvalues(i)=beta(i)/res%bse(i)
                res%pvalues(i)=erfc(abs(res%tvalues(i))/sqrt(2.0_dp))
            end if
        end do
        res%converged=conv
        res%j_test_valid=conv.and.l>k.and.(cue.or.res%nstep>=2)
        if (res%j_test_valid) res%j_pvalue=gamma_upper_reg(0.5_dp*real(l-k,dp),0.5_dp*res%j_stat)
        res%status=0
        res%message='OK'
        if (.not.conv) then
            res%status=3
            res%message='GMM optimizer did not reach scaled gradient tolerance'
        end if
    end function general_gmm_fit

    subroutine general_evaluate(data,beta,l,moment_func,jacobian,cue,wm,lag,centered,clusters, &
                                w,obj,grad,m,g,d,s,ok)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(in) :: beta(:)
        integer, intent(in) :: l
        procedure(gmm_moment_callback) :: moment_func
        procedure(gmm_jacobian_callback), optional :: jacobian
        logical, intent(in) :: cue
        character(len=*), intent(in) :: wm
        integer, intent(in) :: lag
        logical, intent(in) :: centered
        type(cluster_layout), intent(in) :: clusters
        real(dp), allocatable, intent(inout) :: w(:,:)
        real(dp), intent(out) :: obj
        real(dp), allocatable, intent(out) :: grad(:),m(:,:),g(:),d(:,:),s(:,:)
        logical, intent(out) :: ok
        real(dp), allocatable :: b(:),mp(:,:),mm(:,:),jac(:,:,:),v(:),proj(:),dr(:),cp(:),cd(:)
        real(dp) :: nd,h,deriv,fac
        integer :: n,k,i,j
        n=size(data,1)
        k=size(beta)
        nd=real(n,dp)
        ok=.false.
        obj=huge(1.0_dp)
        if (.not.all(ieee_is_finite(beta))) return
        allocate(m(n,l))
        call moment_func(beta,data,m)
        if (.not.all(ieee_is_finite(m))) return
        g=sum(m,dim=1)/nd
        if (cue) then
            call score_covariance(m,wm,lag,centered,s,ok,k,clusters)
            if (.not.ok) return
            call inverse_spd(s,w,ok)
            if (.not.ok) return
        end if
        ok=.false.
        v=matmul(w,g)
        obj=dot_product(g,v)
        if (.not.ieee_is_finite(obj)) return
        allocate(d(l,k),grad(k))
        if (cue) then
            proj=matmul(m,v)
            if (centered) proj=proj-sum(proj)/nd
            if (wm=='cluster') then
                allocate(cp(clusters%ng),cd(clusters%ng))
                call cluster_sum(proj,clusters,cp)
            end if
        end if
        if (present(jacobian)) then
            allocate(jac(n,l,k))
            call jacobian(beta,data,jac)
            if (.not.all(ieee_is_finite(jac))) return
        else
            allocate(mp(n,l),mm(n,l))
            b=beta
        end if
        do j=1,k
            if (present(jacobian)) then
                d(:,j)=sum(jac(:,:,j),dim=1)/nd
                if (cue) dr=matmul(jac(:,:,j),v)
            else
                h=epsilon(1.0_dp)**(1.0_dp/3.0_dp)*max(1.0_dp,abs(beta(j)))
                b(j)=beta(j)+h
                call moment_func(b,data,mp)
                b(j)=beta(j)-h
                call moment_func(b,data,mm)
                b(j)=beta(j)
                if (.not.all(ieee_is_finite(mp)).or..not.all(ieee_is_finite(mm))) return
                mp=(mp-mm)/(2.0_dp*h)
                d(:,j)=sum(mp,dim=1)/nd
                if (cue) dr=matmul(mp,v)
            end if
            grad(j)=2.0_dp*dot_product(d(:,j),v)
            if (.not.cue) cycle
            if (centered) dr=dr-sum(dr)/nd
            deriv=2.0_dp*dot_product(proj,dr)/nd
            select case(wm)
            case('HC1')
                deriv=deriv*nd/real(n-k,dp)
            case('HAC')
                do i=1,lag
                    fac=2.0_dp*(1.0_dp-real(i,dp)/real(lag+1,dp))/nd
                    deriv=deriv+fac*(dot_product(dr(i+1:n),proj(1:n-i))+ &
                                    dot_product(proj(i+1:n),dr(1:n-i)))
                end do
            case('cluster')
                call cluster_sum(dr,clusters,cd)
                deriv=2.0_dp*clusters%factor*dot_product(cp,cd)/nd
            end select
            grad(j)=grad(j)-deriv
        end do
        ok=all(ieee_is_finite(d)).and.all(ieee_is_finite(grad))
    end subroutine general_evaluate

    subroutine general_optimize(data,beta,l,moment_func,jacobian,cue,wm,lag,centered,clusters, &
                                w,tolerance,lim,obj,grad,m,g,d,s,gn,iterations,converged,ok)
        real(dp), intent(in) :: data(:,:)
        real(dp), intent(inout) :: beta(:)
        integer, intent(in) :: l
        procedure(gmm_moment_callback) :: moment_func
        procedure(gmm_jacobian_callback), optional :: jacobian
        logical, intent(in) :: cue
        character(len=*), intent(in) :: wm
        integer, intent(in) :: lag
        logical, intent(in) :: centered
        type(cluster_layout), intent(in) :: clusters
        real(dp), allocatable, intent(inout) :: w(:,:)
        real(dp), intent(in) :: tolerance
        integer, intent(in) :: lim
        real(dp), intent(out) :: obj,gn
        real(dp), allocatable, intent(out) :: grad(:),m(:,:),g(:),d(:,:),s(:,:)
        integer, intent(out) :: iterations
        logical, intent(out) :: converged,ok
        real(dp), allocatable :: h0(:,:),h(:,:),info(:,:),sc(:),dir(:),candidate(:),delta(:),dg(:),hy(:)
        real(dp), allocatable :: neww(:,:),news(:,:),newm(:,:),newg(:),newd(:,:),newgrad(:)
        real(dp) :: slope,alpha,newobj,newgn,sy,yhy,curv
        integer :: k,j,it,trial
        logical :: accepted
        k=size(beta)
        iterations=0
        converged=.false.
        call general_evaluate(data,beta,l,moment_func,jacobian,cue,wm,lag,centered,clusters, &
                              w,obj,grad,m,g,d,s,ok)
        if (.not.ok) return
        info=2.0_dp*matmul(transpose(d),matmul(w,d))
        call inverse_spd(info,h0,ok)
        if (.not.ok) return
        allocate(sc(k))
        do j=1,k
            sc(j)=sqrt(h0(j,j))
        end do
        h=h0
        gn=maxval(abs(grad)*sc)
        do it=1,lim
            if (gn<=tolerance) exit
            dir=-matmul(h,grad)
            slope=dot_product(grad,dir)
            if (slope>=0.0_dp.or..not.ieee_is_finite(slope).or..not.all(ieee_is_finite(dir))) then
                h=h0
                dir=-matmul(h,grad)
                slope=dot_product(grad,dir)
            end if
            alpha=1.0_dp
            accepted=.false.
            do trial=1,50
                candidate=beta+alpha*dir
                neww=w
                call general_evaluate(data,candidate,l,moment_func,jacobian,cue,wm,lag,centered,clusters, &
                                      neww,newobj,newgrad,newm,newg,newd,news,ok)
                if (ok) then
                    newgn=maxval(abs(newgrad)*sc)
                    if (newobj<=obj+1.0e-4_dp*alpha*slope.or. &
                        (abs(newobj-obj)<=8.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(obj)).and.newgn<0.8_dp*gn)) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=0.5_dp*alpha
            end do
            if (.not.accepted) exit
            iterations=iterations+1
            delta=candidate-beta
            dg=newgrad-grad
            sy=dot_product(delta,dg)
            curv=sqrt(sum((delta/sc)**2))*sqrt(sum((dg*sc)**2))
            if (sy>1.0e-12_dp*curv.and.sy>tiny(1.0_dp)) then
                hy=matmul(h,dg)
                yhy=dot_product(dg,hy)
                h=h+((1.0_dp+yhy/sy)*spread(delta,2,k)*spread(delta,1,k) &
                    -spread(hy,2,k)*spread(delta,1,k)-spread(delta,2,k)*spread(hy,1,k))/sy
                h=0.5_dp*(h+transpose(h))
            else
                h=h0
            end if
            beta=candidate
            obj=newobj
            grad=newgrad
            gn=newgn
            m=newm
            g=newg
            d=newd
            w=neww
            if (cue) s=news
        end do
        converged=gn<=tolerance
        ok=.true. ! Retain the last valid iterate if line search or iteration limit failed.
    end subroutine general_optimize

    function iv2sls_fit(y, x, z, cov_type, hac_lags, groups, cluster_correction) result(res)
        !! IV2SLS; x includes ALL regressors, z includes exogenous regressors.
        real(dp), intent(in) :: y(:)                  !! Dependent variable, (n)
        real(dp), intent(in) :: x(:,:)                !! Regressors including intercept, (n,k)
        real(dp), intent(in) :: z(:,:)                !! Full instrument matrix, (n,l), l>=k
        character(len=*), intent(in), optional :: cov_type !! 'nonrobust' default, HC0, HC1, HAC, cluster
        integer, intent(in), optional :: hac_lags     !! Bartlett HAC lags, 0 <= lag < n
        integer, intent(in), optional :: groups(:) !! One-way cluster labels, arbitrary integers
        logical, intent(in), optional :: cluster_correction !! Apply CR1 factor (default false)
        type(cluster_layout) :: clusters
        type(iv_gmm_results) :: res
        real(dp), allocatable :: w(:,:), beta(:), fitted(:), d(:,:), s(:,:)
        integer :: n,k,l,lag
        logical :: ok
        character(len=16) :: ct

        call validate_data(y,x,z,res)
        if (res%status/=0) return
        n=size(y); k=size(x,2); l=size(z,2)
        ct='nonrobust'
        if (present(cov_type)) ct=trim(cov_type)
        lag=0
        if (present(hac_lags)) lag=hac_lags
        if ((ct/='nonrobust'.and.ct/='HC0'.and.ct/='HC1'.and.ct/='HAC'.and.ct/='cluster') .or. &
            (ct=='HAC'.and.(lag<0.or.lag>=n))) then
            res%status=1
            res%message='Invalid covariance type or HAC bandwidth'
            return
        end if
        call prepare_clusters(ct,groups,cluster_correction,res,clusters)
        if (res%status/=0) return
        call initial_weight(z,w,ok)
        if (.not.ok) then
            res%status=2
            res%message='Rank-deficient instrument matrix'
            return
        end if
        call linear_weighted_estimate(y,x,z,w,beta,ok)
        if (.not.ok) then
            res%status=2
            res%message='Regressors not identified by instruments'
            return
        end if
        fitted=matmul(x,beta)
        d=matmul(transpose(z),x)/real(n,dp)
        if (ct=='nonrobust') then
            call moment_covariance(y-fitted,z,'iid',0,.false.,s,ok)
        else
            call moment_covariance(y-fitted,z,ct,lag,.false.,s,ok,k,clusters)
        end if
        if (.not.ok) then
            res%status=2
            res%message='Unable to calculate moment covariance'
            return
        end if
        call complete_result(res,y,z,beta,fitted,d,w,s,ct,1,.false.,ok)
        if (.not.ok) return
        if (ct=='nonrobust') then
            ! statsmodels.IV2SLS uses SSR / (n-k), not SSR/n.
            res%cov_params=res%cov_params*real(n,dp)/real(n-k,dp)
            call update_inference(res)
        end if
        res%method='IV2SLS'
        res%converged=.true.
        res%message='OK'
    end function iv2sls_fit

    function linear_ivgmm_fit(y, x, z, nstep, weight_method, hac_lags, centered, &
                               weight_matrix, tol, groups, cluster_correction) result(res)
        !! Closed-form efficient/iterated linear GMM, with optional first-stage W.
        real(dp), intent(in) :: y(:)                !! Dependent variable, (n)
        real(dp), intent(in) :: x(:,:)              !! Design matrix, (n,k)
        real(dp), intent(in) :: z(:,:)              !! Instruments, (n,l), l>=k
        integer, intent(in), optional :: nstep      !! Number of reweightings: 1=one-step; default 2
        character(len=*), intent(in), optional :: weight_method !! HC0 (default), HC1, HAC, iid, cluster
        integer, intent(in), optional :: hac_lags   !! HAC Bartlett lags (default 0)
        logical, intent(in), optional :: centered   !! Center each instrument moment (default false)
        real(dp), intent(in), optional :: weight_matrix(:,:) !! Initial positive definite W, (l,l)
        real(dp), intent(in), optional :: tol        !! Parameter convergence tolerance, default 1e-8
        integer, intent(in), optional :: groups(:) !! One-way cluster labels, arbitrary integers
        logical, intent(in), optional :: cluster_correction !! Apply CR1 factor (default false)
        type(cluster_layout) :: clusters
        type(iv_gmm_results) :: res
        real(dp), allocatable :: w(:,:),s(:,:),beta(:),old_beta(:),d(:,:),fitted(:),neww(:,:)
        integer :: it,ns,n,lag
        real(dp) :: tolerance
        logical :: ok,isc
        character(len=16) :: wm

        call validate_data(y,x,z,res)
        if (res%status/=0) return
        n=size(y)
        call options_gmm(n,nstep,weight_method,hac_lags,centered,tol,ns,wm,lag,isc,tolerance,res)
        if (res%status/=0) return
        call prepare_clusters(wm,groups,cluster_correction,res,clusters)
        if (res%status/=0) return
        if (wm=='cluster'.and.ns>1) then
            if (clusters%ng-merge(1,0,isc)<size(z,2)) then
                res%status=2
                res%message='Too few clusters for invertible moment covariance'
                return
            end if
        end if
        call setup_weight(z,weight_matrix,w,ok)
        if (.not.ok) then
            res%status=2
            res%message='Initial GMM weight or instrument Gram matrix is singular'
            return
        end if
        allocate(old_beta(size(x,2)))
        old_beta=huge(1.0_dp)
        do it=1,ns
            call linear_weighted_estimate(y,x,z,w,beta,ok)
            if (.not.ok) exit
            if (it==ns) exit
            call moment_covariance(y-matmul(x,beta),z,wm,lag,isc,s,ok,size(x,2),clusters)
            if (.not.ok) exit
            call inverse_spd(s,neww,ok)
            if (.not.ok) exit
            if (it>=3 .and. maxval(abs(beta-old_beta))<=tolerance*(1.0_dp+maxval(abs(beta)))) exit
            old_beta=beta
            w=neww
        end do
        if (.not.ok) then
            res%status=2
            res%message='GMM iteration failed (rank or moment covariance)'
            return
        end if
        fitted=matmul(x,beta)
        d=matmul(transpose(z),x)/real(n,dp)
        call moment_covariance(y-fitted,z,wm,lag,isc,s,ok,size(beta),clusters)
        if (.not.ok) then
            res%status=2
            res%message='Final GMM moment covariance failed'
            return
        end if
        if (wm=='cluster'.and.it>=2) then
            call check_spd(s,ok)
            if (.not.ok) then
                res%status=2
                res%message='Final clustered moment covariance is singular'
                return
            end if
        end if
        call complete_result(res,y,z,beta,fitted,d,w,s,wm,it,it>=2,ok)
        if (.not.ok) return
        res%method='LinearIVGMM'
        res%converged=.true.
        res%message='OK'
    end function linear_ivgmm_fit

    function ivgmm_fit(y,x,z,start_params,predictor,nstep,weight_method,hac_lags,centered, &
                       weight_matrix,max_iter,tol,groups,cluster_correction) result(res)
        !! Nonlinear IVGMM, numerical differentiation and damped Gauss-Newton.
        !! The user-supplied predictor must implement yhat=f(beta,x).
        real(dp), intent(in) :: y(:)                      !! Dependent variable, (n)
        real(dp), intent(in) :: x(:,:)                    !! Model covariates, (n,p)
        real(dp), intent(in) :: z(:,:)                    !! Instruments, (n,l)
        real(dp), intent(in) :: start_params(:)           !! Starting coefficient values, (k)
        procedure(iv_prediction_callback) :: predictor    !! Computes predicted response for beta
        integer, intent(in), optional :: nstep            !! GMM stages, 1 or more; default 2
        character(len=*), intent(in), optional :: weight_method !! HC0,HC1,HAC,iid,cluster
        integer, intent(in), optional :: hac_lags         !! Bartlett lags (default zero)
        logical, intent(in), optional :: centered         !! Center moments by column (default false)
        real(dp), intent(in), optional :: weight_matrix(:,:) !! Starting W (l,l)
        integer, intent(in), optional :: max_iter          !! Optimizer iterations/stage, default 100
        real(dp), intent(in), optional :: tol              !! Parameter convergence, default 1e-8
        integer, intent(in), optional :: groups(:) !! One-way cluster labels, arbitrary integers
        logical, intent(in), optional :: cluster_correction !! Apply CR1 factor (default false)
        type(cluster_layout) :: clusters
        type(iv_gmm_results) :: res
        real(dp), allocatable :: w(:,:),s(:,:),beta(:),d(:,:),fitted(:),neww(:,:),jac(:,:)
        integer :: n,ns,it,niters,lim,lag,its
        real(dp) :: tolerance
        logical :: ok,isc,conv
        character(len=16) :: wm

        call validate_data(y,x,z,res,.true.,size(start_params))
        if (res%status/=0) return
        if (.not.all(ieee_is_finite(start_params))) then
            res%status=1
            res%message='Nonfinite start_params'
            return
        end if
        n=size(y)
        call options_gmm(n,nstep,weight_method,hac_lags,centered,tol,ns,wm,lag,isc,tolerance,res)
        if (res%status/=0) return
        call prepare_clusters(wm,groups,cluster_correction,res,clusters)
        if (res%status/=0) return
        if (wm=='cluster'.and.ns>1) then
            if (clusters%ng-merge(1,0,isc)<size(z,2)) then
                res%status=2
                res%message='Too few clusters for invertible moment covariance'
                return
            end if
        end if
        lim=100
        if (present(max_iter)) lim=max_iter
        if (lim<1) then
            res%status=1
            res%message='max_iter must be positive'
            return
        end if
        call setup_weight(z,weight_matrix,w,ok)
        if (.not.ok) then
            res%status=2
            res%message='Initial GMM weight matrix is singular'
            return
        end if
        beta=start_params
        niters=0
        conv=.false.
        do it=1,ns
            call nonlinear_optimize(y,x,z,w,predictor,beta,tolerance,lim,conv,its,ok)
            niters=niters+its
            if (.not.ok) exit
            if (it==ns) exit
            allocate(fitted(n))
            call predictor(beta,x,fitted)
            if (.not.all(ieee_is_finite(fitted))) then
                ok=.false.
                exit
            end if
            call moment_covariance(y-fitted,z,wm,lag,isc,s,ok,size(beta),clusters)
            if (.not.ok) exit
            call inverse_spd(s,neww,ok)
            if (.not.ok) exit
            w=neww
            deallocate(fitted)
        end do
        if (.not.ok) then
            res%status=2
            res%message='Nonlinear IVGMM optimization or weighting failed'
            return
        end if
        if (allocated(fitted)) deallocate(fitted)
        allocate(fitted(n))
        call predictor(beta,x,fitted)
        call numeric_moment_jacobian(y,x,z,beta,predictor,jac,ok)
        if (.not.ok) then
            res%status=2
            res%message='Nonfinite or singular nonlinear moment gradient'
            return
        end if
        d=-jac
        call moment_covariance(y-fitted,z,wm,lag,isc,s,ok,size(beta),clusters)
        if (.not.ok) then
            res%status=2
            res%message='Final IVGMM moment covariance failed'
            return
        end if
        if (wm=='cluster'.and.it>=2) then
            call check_spd(s,ok)
            if (.not.ok) then
                res%status=2
                res%message='Final clustered moment covariance is singular'
                return
            end if
        end if
        call complete_result(res,y,z,beta,fitted,d,w,s,wm,it,it>=2.and.conv,ok)
        if (.not.ok) return
        res%method='IVGMM'
        res%iterations=niters
        res%converged=conv
        res%message='OK'
        if (.not.conv) res%message='GMM fit evaluated, nonlinear optimizer not converged'
    end function ivgmm_fit

    function linear_ivgmm_cue_fit(y, x, z, weight_method, hac_lags, centered, start_params, &
                                  max_iter, tol, groups, cluster_correction) result(res)
        !! Continuously updated linear IV-GMM, with one-step IV initialization by default.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        real(dp), intent(in), optional :: start_params(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: groups(:) !! One-way cluster labels, arbitrary integers
        logical, intent(in), optional :: cluster_correction !! Apply CR1 factor (default false)
        type(iv_gmm_results) :: res
        res=cue_fit(y,x,z,weight_method,hac_lags,centered,start_params,max_iter,tol, &
                    groups=groups,cluster_correction=cluster_correction)
    end function linear_ivgmm_cue_fit

    function ivgmm_cue_fit(y,x,z,start_params,predictor,weight_method,hac_lags,centered, &
                           max_iter,tol,groups,cluster_correction) result(res)
        !! Continuously updated nonlinear IV-GMM, initialized at the supplied coefficients.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: start_params(:)
        procedure(iv_prediction_callback) :: predictor
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: groups(:) !! One-way cluster labels, arbitrary integers
        logical, intent(in), optional :: cluster_correction !! Apply CR1 factor (default false)
        type(iv_gmm_results) :: res
        res=cue_fit(y,x,z,weight_method,hac_lags,centered,start_params,max_iter,tol,predictor,groups,cluster_correction)
    end function ivgmm_cue_fit

    subroutine ivgmm_cue_criterion(y,x,z,params,objective,gradient,status,weight_method,hac_lags,centered, &
                                   predictor,groups,cluster_correction)
        !! Evaluate g'S^-1 g and its TOTAL gradient (including changes in S).
        !! For nonlinear models the prediction Jacobian is centrally differenced.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: params(:)
        real(dp), intent(out) :: objective
        real(dp), intent(out) :: gradient(:)
        integer, intent(out) :: status
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        procedure(iv_prediction_callback), optional :: predictor
        integer, intent(in), optional :: groups(:) !! One-way cluster labels, arbitrary integers
        logical, intent(in), optional :: cluster_correction !! Apply CR1 factor (default false)
        type(cluster_layout) :: clusters
        type(iv_gmm_results) :: tmp
        real(dp), allocatable :: g(:),d(:,:),w(:,:),s(:,:),fitted(:)
        real(dp) :: tolerance
        integer :: ns,lag
        logical :: isc,ok
        character(len=16) :: wm
        objective=ieee_value(0.0_dp,ieee_quiet_nan)
        gradient=objective
        call validate_data(y,x,z,tmp,present(predictor),size(params))
        status=1
        if (tmp%status/=0.or.size(gradient)/=size(params)) return
        if (.not.all(ieee_is_finite(params))) return
        call options_gmm(size(y),weight_method=weight_method,hac_lags=hac_lags,centered=centered, &
                         ns=ns,wm=wm,lag=lag,isc=isc,tolerance=tolerance,res=tmp)
        if (tmp%status/=0) return
        call prepare_clusters(wm,groups,cluster_correction,tmp,clusters)
        if (tmp%status/=0) return
        if (wm=='cluster') then
            if (clusters%ng-merge(1,0,isc)<size(z,2)) then
                status=2
                return
            end if
        end if
        call cue_evaluate(y,x,z,params,wm,lag,isc,objective,g,d,w,s,fitted,ok,predictor,clusters)
        status=2
        if (.not.ok) return
        gradient=g
        status=0
    end subroutine ivgmm_cue_criterion

    function cue_fit(y,x,z,weight_method,hac_lags,centered,start_params,max_iter,tol, &
                     predictor,groups,cluster_correction) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        character(len=*), intent(in), optional :: weight_method
        integer, intent(in), optional :: hac_lags
        logical, intent(in), optional :: centered
        real(dp), intent(in), optional :: start_params(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        procedure(iv_prediction_callback), optional :: predictor
        integer, intent(in), optional :: groups(:) !! One-way cluster labels, arbitrary integers
        logical, intent(in), optional :: cluster_correction !! Apply CR1 factor (default false)
        type(cluster_layout) :: clusters
        type(iv_gmm_results) :: res
        real(dp), allocatable :: beta(:),candidate(:),grad(:),newgrad(:),d(:,:),w(:,:),s(:,:),fitted(:)
        real(dp), allocatable :: newd(:,:),neww(:,:),news(:,:),newfit(:),info(:,:),h0(:,:),h(:,:),sc(:)
        real(dp), allocatable :: dir(:),delta(:),dg(:),hy(:)
        real(dp) :: tolerance,obj,newobj,alpha,slope,sy,yhy,gn,newgn,curv
        integer :: k,n,ns,lag,lim,it,trial,j
        logical :: ok,isc,accepted,converged
        character(len=16) :: wm

        k=size(x,2)
        if (present(start_params)) k=size(start_params)
        call validate_data(y,x,z,res,present(predictor),k)
        if (res%status/=0) return
        n=size(y)
        res%continuously_updated=.true.
        res%method='LinearIVGMM-CUE'
        if (present(predictor)) res%method='IVGMM-CUE'
        call options_gmm(n,weight_method=weight_method,hac_lags=hac_lags,centered=centered,tol=tol, &
                         ns=ns,wm=wm,lag=lag,isc=isc,tolerance=tolerance,res=res)
        if (res%status/=0) return
        call prepare_clusters(wm,groups,cluster_correction,res,clusters)
        if (res%status/=0) return
        if (wm=='cluster') then
            if (clusters%ng-merge(1,0,isc)<size(z,2)) then
                res%status=2
                res%message='Too few clusters for invertible moment covariance'
                return
            end if
        end if
        lim=300
        if (present(max_iter)) lim=max_iter
        res%status=1
        res%message='Invalid CUE starting parameters or iteration limit'
        if (lim<1) return
        if (present(start_params)) then
            if (.not.all(ieee_is_finite(start_params))) return
            beta=start_params
        else
            if (present(predictor)) return
            call initial_weight(z,w,ok)
            if (ok) call linear_weighted_estimate(y,x,z,w,beta,ok)
            if (.not.ok) then
                res%status=2
                res%message='Initial IV estimate is unidentified'
                return
            end if
        end if
        call cue_evaluate(y,x,z,beta,wm,lag,isc,obj,grad,d,w,s,fitted,ok,predictor,clusters)
        if (.not.ok) then
            res%status=2
            res%message='Invalid starting CUE moment covariance or prediction'
            return
        end if
        info=2.0_dp*matmul(transpose(d),matmul(w,d))
        call inverse_spd(info,h0,ok)
        if (.not.ok) then
            res%status=2
            res%message='Starting CUE moment gradient is rank deficient'
            return
        end if
        allocate(sc(k))
        do j=1,k
            sc(j)=sqrt(h0(j,j))
        end do
        h=h0
        gn=maxval(abs(grad)*sc)
        converged=.false.
        do it=1,lim
            if (gn<=tolerance) then
                converged=.true.
                exit
            end if
            dir=-matmul(h,grad)
            slope=dot_product(grad,dir)
            if (slope>=0.0_dp.or..not.all(ieee_is_finite(dir))) then
                h=h0
                dir=-matmul(h,grad)
                slope=dot_product(grad,dir)
            end if
            ! Backtracking uses the newly computed weight at EVERY candidate.
            alpha=1.0_dp
            accepted=.false.
            do trial=1,50
                candidate=beta+alpha*dir
                call cue_evaluate(y,x,z,candidate,wm,lag,isc,newobj,newgrad,newd,neww,news,newfit,ok,predictor,clusters)
                if (ok) then
                    newgn=maxval(abs(newgrad)*sc)
                    if (newobj<=obj+1.0e-4_dp*alpha*slope.or. &
                        (abs(newobj-obj)<=8.0_dp*epsilon(1.0_dp)*max(1.0_dp,abs(obj)).and.newgn<0.8_dp*gn)) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=0.5_dp*alpha
            end do
            if (.not.accepted) exit
            delta=candidate-beta
            dg=newgrad-grad
            sy=dot_product(delta,dg)
            curv=sqrt(sum((delta/sc)**2))*sqrt(sum((dg*sc)**2))
            if (sy>1.0e-12_dp*curv.and.sy>tiny(1.0_dp)) then
                hy=matmul(h,dg)
                yhy=dot_product(dg,hy)
                h=h+((1.0_dp+yhy/sy)*spread(delta,2,k)*spread(delta,1,k) &
                    -spread(hy,2,k)*spread(delta,1,k)-spread(delta,2,k)*spread(hy,1,k))/sy
                h=0.5_dp*(h+transpose(h))
            else
                h=h0
            end if
            beta=candidate
            obj=newobj
            grad=newgrad
            gn=newgn
            d=newd
            w=neww
            s=news
            fitted=newfit
        end do
        if (gn<=tolerance) converged=.true.
        call complete_result(res,y,z,beta,fitted,d,w,s,wm,0,converged,ok)
        res%iterations=min(it,lim)
        res%cue_gradient=grad
        res%cue_grad_norm=gn
        if (.not.ok) return
        res%converged=converged
        res%message='OK'
        if (.not.converged) then
            res%status=3
            res%message='CUE optimizer did not reach scaled gradient tolerance'
        end if
    end function cue_fit

    subroutine cue_evaluate(y,x,z,beta,wm,lag,centered,obj,grad,d,w,s,fitted,ok,predictor,clusters)
        !! Derivative of the continuously updated objective. For v=S^-1*g,
        !! dq/db = 2*dg/db'*v - v'*dS/db*v. Compute the latter using projected
        !! observation moments rather than a separate l-by-l derivative per parameter.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: beta(:)
        character(len=*), intent(in) :: wm
        integer, intent(in) :: lag
        logical, intent(in) :: centered
        real(dp), intent(out) :: obj
        real(dp), allocatable, intent(out) :: grad(:)
        real(dp), allocatable, intent(out) :: d(:,:)
        real(dp), allocatable, intent(out) :: w(:,:)
        real(dp), allocatable, intent(out) :: s(:,:)
        real(dp), allocatable, intent(out) :: fitted(:)
        logical, intent(out) :: ok
        procedure(iv_prediction_callback), optional :: predictor
        type(cluster_layout), intent(in) :: clusters
        real(dp), allocatable :: u(:),g(:),v(:),zv(:),proj(:),du(:),dr(:),jac(:,:),b(:),fp(:),fm(:)
        real(dp), allocatable :: cluster_proj(:),cluster_dr(:)
        real(dp) :: step,nd,fac,deriv,gram
        integer :: n,k,j,l
        n=size(y)
        k=size(beta)
        nd=real(n,dp)
        ok=.false.
        obj=huge(1.0_dp)
        if (.not.all(ieee_is_finite(beta))) return
        allocate(fitted(n))
        if (present(predictor)) then
            call predictor(beta,x,fitted)
        else
            fitted=matmul(x,beta)
        end if
        if (.not.all(ieee_is_finite(fitted))) return
        u=y-fitted
        call moment_covariance(u,z,wm,lag,centered,s,ok,k,clusters)
        if (.not.ok) return
        call inverse_spd(s,w,ok)
        if (.not.ok) return
        g=matmul(transpose(z),u)/nd
        v=matmul(w,g)
        obj=dot_product(g,v)
        if (.not.ieee_is_finite(obj)) then
            ok=.false.
            return
        end if
        ok=.false.
        if (present(predictor)) then
            allocate(jac(n,k),fp(n),fm(n))
            b=beta
            do j=1,k
                step=epsilon(1.0_dp)**(1.0_dp/3.0_dp)*max(1.0_dp,abs(beta(j)))
                b(j)=beta(j)+step
                call predictor(b,x,fp)
                b(j)=beta(j)-step
                call predictor(b,x,fm)
                b(j)=beta(j)
                if (.not.all(ieee_is_finite(fp)).or..not.all(ieee_is_finite(fm))) return
                jac(:,j)=(fp-fm)/(2.0_dp*step)
            end do
        else
            jac=x
        end if
        d=matmul(transpose(z),jac)/nd
        allocate(grad(k))
        zv=matmul(z,v)
        proj=zv*u
        if (centered.and.wm/='iid') proj=proj-sum(proj)/nd
        if (wm=='cluster') then
            allocate(cluster_proj(clusters%ng),cluster_dr(clusters%ng))
            call cluster_sum(proj,clusters,cluster_proj)
        end if
        gram=sum(zv*zv)/nd
        do j=1,k
            du=-jac(:,j)
            if (wm=='iid') then
                deriv=2.0_dp*dot_product(u,du)/nd*gram
            else
                dr=zv*du
                if (centered) dr=dr-sum(dr)/nd
                deriv=2.0_dp*dot_product(proj,dr)/nd
                if (wm=='cluster') then
                    call cluster_sum(dr,clusters,cluster_dr)
                    deriv=2.0_dp*clusters%factor*dot_product(cluster_proj,cluster_dr)/nd
                end if
                if (wm=='HC1') deriv=deriv*nd/real(n-k,dp)
                if (wm=='HAC') then
                    do l=1,lag
                        fac=2.0_dp*(1.0_dp-real(l,dp)/real(lag+1,dp))/nd
                        deriv=deriv+fac*(dot_product(dr(l+1:n),proj(1:n-l))+ &
                                        dot_product(proj(l+1:n),dr(1:n-l)))
                    end do
                end if
            end if
            grad(j)=-2.0_dp*dot_product(d(:,j),v)-deriv
        end do
        ok=all(ieee_is_finite(grad)).and.all(ieee_is_finite(d))
    end subroutine cue_evaluate

    subroutine moment_from_callback(y,x,z,beta,predictor,g,ok)
        real(dp), intent(in) :: y(:)                      !! Dependent observations, (n)
        real(dp), intent(in) :: x(:,:)                    !! Predictor covariates, (n,p)
        real(dp), intent(in) :: z(:,:)                    !! Instrument matrix, (n,l)
        real(dp), intent(in) :: beta(:)                   !! Nonlinear coefficients, (k)
        procedure(iv_prediction_callback) :: predictor   !! Model prediction callback
        real(dp), allocatable, intent(out) :: g(:)       !! Mean instrument moments, (l)
        logical, intent(out) :: ok                        !! Finite prediction/moments
        real(dp) :: fitted(size(y))
        call predictor(beta,x,fitted)
        ok=all(ieee_is_finite(fitted))
        if (.not.ok) return
        g=matmul(transpose(z),y-fitted)/real(size(y),dp)
        ok=all(ieee_is_finite(g))
    end subroutine moment_from_callback

    subroutine numeric_moment_jacobian(y,x,z,beta,predictor,jac,ok)
        !! Central differences of the mean moment function.
        real(dp), intent(in) :: y(:)                      !! Dependent variable
        real(dp), intent(in) :: x(:,:)                    !! Covariates
        real(dp), intent(in) :: z(:,:)                    !! Instruments
        real(dp), intent(in) :: beta(:)                   !! Evaluation coefficients
        procedure(iv_prediction_callback) :: predictor   !! Nonlinear response callback
        real(dp), allocatable, intent(out) :: jac(:,:)   !! dg/d(beta), (l,k)
        logical, intent(out) :: ok                        !! Finite perturbation evaluations
        real(dp), allocatable :: v(:),gp(:),gm(:)
        real(dp) :: h
        integer :: j
        v=beta
        allocate(jac(size(z,2),size(beta)))
        do j=1,size(beta)
            h=1.0e-5_dp*max(1.0_dp,abs(beta(j)))
            v(j)=beta(j)+h
            call moment_from_callback(y,x,z,v,predictor,gp,ok)
            if (.not.ok) return
            v(j)=beta(j)-h
            call moment_from_callback(y,x,z,v,predictor,gm,ok)
            if (.not.ok) return
            jac(:,j)=(gp-gm)/(2.0_dp*h)
            v(j)=beta(j)
        end do
    end subroutine numeric_moment_jacobian

    subroutine nonlinear_optimize(y,x,z,w,predictor,beta,tol,max_iter,converged,iterations,ok)
        !! Damped Gauss-Newton minimization of n*g(beta)' W g(beta).
        real(dp), intent(in) :: y(:)                     !! Dependent variable
        real(dp), intent(in) :: x(:,:)                   !! Regressors/independent covariates
        real(dp), intent(in) :: z(:,:)                   !! Instrument matrix
        real(dp), intent(in) :: w(:,:)                   !! Fixed positive-definite GMM weight
        procedure(iv_prediction_callback) :: predictor  !! Nonlinear regression callback
        real(dp), intent(inout) :: beta(:)               !! Initial and fitted coefficients
        real(dp), intent(in) :: tol                      !! Relative stopping threshold
        integer, intent(in) :: max_iter                  !! Maximum optimizer iterations
        logical, intent(out) :: converged               !! Reached stopping criterion
        integer, intent(out) :: iterations              !! Number of attempted iterations
        logical, intent(out) :: ok                       !! All numerical operations valid
        real(dp), allocatable :: g(:),gc(:),jac(:,:),a(:,:),b(:),stepvec(:,:),candidate(:)
        real(dp) :: obj,newobj,alpha,gradnorm
        integer :: it,trial
        logical :: accepted
        converged=.false.
        iterations=0
        ok=.true.
        do it=1,max_iter
            iterations=it
            call moment_from_callback(y,x,z,beta,predictor,g,ok)
            if (.not.ok) return
            call numeric_moment_jacobian(y,x,z,beta,predictor,jac,ok)
            if (.not.ok) return
            obj=dot_product(g,matmul(w,g))
            b=matmul(transpose(jac),matmul(w,g))
            gradnorm=maxval(abs(b))
            if (gradnorm<tol*max(1.0_dp,abs(obj))) then
                converged=.true.
                return
            end if
            a=matmul(transpose(jac),matmul(w,jac))
            call solve_spd(a,reshape(-b,[size(b),1]),stepvec,ok)
            if (.not.ok) return
            alpha=1.0_dp
            accepted=.false.
            do trial=1,30
                candidate=beta+alpha*stepvec(:,1)
                call moment_from_callback(y,x,z,candidate,predictor,gc,ok)
                if (ok) then
                    newobj=dot_product(gc,matmul(w,gc))
                    if (newobj<obj) then
                        accepted=.true.
                        exit
                    end if
                end if
                alpha=alpha*0.5_dp
            end do
            ok=.true.
            if (.not.accepted) then
                converged=gradnorm<1.0e-5_dp
                return
            end if
            beta=candidate
            if (maxval(abs(alpha*stepvec(:,1)))<tol*(1.0_dp+maxval(abs(beta)))) then
                converged=.true.
                return
            end if
        end do
    end subroutine nonlinear_optimize

    function iv_predict(this, xnew) result(yhat)
        class(iv_gmm_results), intent(in) :: this     !! Fitted result
        real(dp), intent(in) :: xnew(:,:)             !! Exogenous design, (nnew,k)
        real(dp), allocatable :: yhat(:)              !! Fitted linear response
        if (.not.allocated(this%params)) then
            allocate(yhat(0))
        else if (this%method=='IVGMM'.or.this%method=='IVGMM-CUE') then
            ! The nonlinear callback is required for predictions.
            allocate(yhat(0))
        else if (size(xnew,2)/=size(this%params)) then
            allocate(yhat(0))
        else
            yhat=matmul(xnew,this%params)
        end if
    end function iv_predict

    function iv_predict_nonlinear(this, xnew, predictor) result(yhat)
        !! Evaluate a nonlinear IVGMM fit using the original model callback.
        class(iv_gmm_results), intent(in) :: this     !! Estimated nonlinear GMM model
        real(dp), intent(in) :: xnew(:,:)             !! Prediction covariates, (nnew,p)
        procedure(iv_prediction_callback) :: predictor !! User's nonlinear prediction function
        real(dp), allocatable :: yhat(:)             !! Nonlinear predictions, (nnew)
        if (.not.allocated(this%params)) then
            allocate(yhat(0))
            return
        end if
        allocate(yhat(size(xnew,1)))
        call predictor(this%params,xnew,yhat)
    end function iv_predict_nonlinear

    subroutine validate_data(y,x,z,res,nonlinear,npar)
        real(dp), intent(in) :: y(:)                   !! Dependent values, (n)
        real(dp), intent(in) :: x(:,:)                 !! Regressors/covariates, (n,p)
        real(dp), intent(in) :: z(:,:)                 !! Instruments, (n,l)
        type(iv_gmm_results), intent(inout) :: res   !! Status/dimensions updated
        logical, intent(in), optional :: nonlinear   !! Permit p different from parameter count
        integer, intent(in), optional :: npar        !! Nonlinear parameter count
        integer :: n,k,l
        logical :: nl
        n=size(y); l=size(z,2); k=size(x,2)
        nl=.false.
        if (present(nonlinear)) nl=nonlinear
        if (present(npar)) k=npar
        res%nobs=n; res%k_params=k; res%k_instruments=l
        res%df_resid=n-k; res%df_j=l-k
        res%status=1
        res%message='Invalid instrument or regressor dimensions'
        if (n<=max(1,k) .or. l<k .or. l>=n .or. k<1) return
        if (size(x,1)/=n .or. size(z,1)/=n) return
        if (.not.nl .and. size(x,2)/=k) return
        res%message='y, x, and z must be finite'
        if (.not.all(ieee_is_finite(y))) return
        if (.not.all(ieee_is_finite(x))) return
        if (.not.all(ieee_is_finite(z))) return
        res%status=0
        res%message='OK'
    end subroutine validate_data

    subroutine options_gmm(n,nstep,weight_method,hac_lags,centered,tol,ns,wm,lag,isc,tolerance,res)
        integer, intent(in) :: n                    !! Observations
        integer, intent(in), optional :: nstep      !! Requested weight stages
        character(len=*), intent(in), optional :: weight_method !! HC0, HC1, HAC, iid, cluster
        integer, intent(in), optional :: hac_lags   !! Bartlett bandwidth
        logical, intent(in), optional :: centered   !! Center moments
        real(dp), intent(in), optional :: tol        !! Parameter stopping threshold
        integer, intent(out) :: ns                   !! Resolved stages
        character(len=16), intent(out) :: wm         !! Resolved weighting method
        integer, intent(out) :: lag                  !! Resolved bandwidth
        logical, intent(out) :: isc                 !! Resolved centering flag
        real(dp), intent(out) :: tolerance          !! Resolved convergence tolerance
        type(iv_gmm_results), intent(inout) :: res  !! Error reporting
        ns=2; lag=0; wm='HC0'; isc=.false.; tolerance=1.0e-8_dp
        if (present(nstep)) ns=nstep
        if (present(weight_method)) wm=trim(weight_method)
        if (present(hac_lags)) lag=hac_lags
        if (present(centered)) isc=centered
        if (present(tol)) tolerance=tol
        if (ns<1 .or. ns>30 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp .or. &
            (wm/='HC0'.and.wm/='HC1'.and.wm/='HAC'.and.wm/='iid'.and.wm/='cluster') .or. &
            (wm=='HAC'.and.(lag<0.or.lag>=n))) then
            res%status=1
            res%message='Invalid GMM iteration/weight/bandwidth/tolerance option'
        end if
    end subroutine options_gmm

    subroutine prepare_clusters(method,groups,correction,res,clusters)
        character(len=*), intent(in) :: method
        integer, intent(in), optional :: groups(:)
        logical, intent(in), optional :: correction
        type(iv_gmm_results), intent(inout) :: res
        type(cluster_layout), intent(out) :: clusters
        integer, allocatable :: order(:), work(:)
        integer :: n,i,ng
        logical :: corrected
        if (method/='cluster') then
            if (present(groups).or.present(correction)) then
                res%status=1
                res%message='groups and cluster_correction require cluster weighting/covariance'
            end if
            return
        end if
        res%status=1
        res%message='Cluster weighting/covariance requires one group label per observation'
        if (.not.present(groups)) return
        n=res%nobs
        if (size(groups)/=n) return
        allocate(order(n),work(n),clusters%id(n))
        order=[(i,i=1,n)]
        call sort_clusters(groups,order,work,1,n)
        ng=1
        clusters%id(order(1))=ng
        do i=2,n
            if (groups(order(i))/=groups(order(i-1))) ng=ng+1
            clusters%id(order(i))=ng
        end do
        res%n_clusters=ng
        clusters%ng=ng
        res%message='Cluster covariance needs at least two independent clusters'
        if (ng<2) return
        corrected=.false.
        if (present(correction)) corrected=correction
        if (corrected) clusters%factor=real(ng,dp)/real(ng-1,dp)*real(n-1,dp)/real(n-res%k_params,dp)
        res%cluster_corrected=corrected
        res%status=0
        res%message='OK'
    end subroutine prepare_clusters

    recursive subroutine sort_clusters(groups,order,work,first,last)
        !! Stable merge sort of observation indices by group label, O(n log n).
        integer, intent(in) :: groups(:)
        integer, intent(inout) :: order(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: first
        integer, intent(in) :: last
        integer :: mid,i,j,k
        if (first>=last) return
        mid=first+(last-first)/2
        call sort_clusters(groups,order,work,first,mid)
        call sort_clusters(groups,order,work,mid+1,last)
        i=first
        j=mid+1
        do k=first,last
            if (i>mid) then
                work(k)=order(j)
                j=j+1
            else if (j>last) then
                work(k)=order(i)
                i=i+1
            else if (groups(order(i))<=groups(order(j))) then
                work(k)=order(i)
                i=i+1
            else
                work(k)=order(j)
                j=j+1
            end if
        end do
        order(first:last)=work(first:last)
    end subroutine sort_clusters

    subroutine cluster_sum(values,clusters,sums)
        real(dp), intent(in) :: values(:)
        type(cluster_layout), intent(in) :: clusters
        real(dp), intent(out) :: sums(:)
        integer :: i,g
        sums=0.0_dp
        do i=1,size(values)
            g=clusters%id(i)
            sums(g)=sums(g)+values(i)
        end do
    end subroutine cluster_sum

    subroutine setup_weight(z, weight_matrix, w, ok)
        real(dp), intent(in) :: z(:,:)                       !! Instruments, (n,l)
        real(dp), intent(in), optional :: weight_matrix(:,:) !! Optional initial W, (l,l)
        real(dp), allocatable, intent(out) :: w(:,:)         !! Inverse instrument Gram or supplied W
        logical, intent(out) :: ok                          !! SPD condition
        if (present(weight_matrix)) then
            ok=.false.
            if (size(weight_matrix,1)/=size(z,2).or.size(weight_matrix,2)/=size(z,2)) return
            if (.not.all(ieee_is_finite(weight_matrix))) return
            call check_spd(weight_matrix,ok)
            if (ok) w=weight_matrix
        else
            call initial_weight(z,w,ok)
        end if
    end subroutine setup_weight

    subroutine initial_weight(z,w,ok)
        real(dp), intent(in) :: z(:,:)              !! Instrument matrix, (n,l)
        real(dp), allocatable, intent(out) :: w(:,:) !! inverse(Z'Z/n), (l,l)
        logical, intent(out) :: ok                  !! full-column-rank Z
        real(dp), allocatable :: zz(:,:)
        zz=matmul(transpose(z),z)/real(size(z,1),dp)
        call inverse_spd(zz,w,ok)
    end subroutine initial_weight

    subroutine linear_weighted_estimate(y,x,z,w,beta,ok)
        real(dp), intent(in) :: y(:)                !! Response (n)
        real(dp), intent(in) :: x(:,:)              !! Regressors (n,k)
        real(dp), intent(in) :: z(:,:)              !! Instruments (n,l)
        real(dp), intent(in) :: w(:,:)              !! GMM weight (l,l)
        real(dp), allocatable, intent(out) :: beta(:) !! Parameters (k)
        logical, intent(out) :: ok                  !! Numerical identification
        real(dp), allocatable :: d(:,:),zy(:),a(:,:),rhs(:)
        integer :: n
        n=size(y)
        d=matmul(transpose(z),x)/real(n,dp)
        zy=matmul(transpose(z),y)/real(n,dp)
        a=matmul(transpose(d),matmul(w,d))
        rhs=matmul(transpose(d),matmul(w,zy))
        block
            real(dp), allocatable :: sol(:,:)
            call solve_spd(a,reshape(rhs,[size(rhs),1]),sol,ok)
            if (ok) beta=sol(:,1)
        end block
    end subroutine linear_weighted_estimate

    subroutine moment_covariance(u,z,method,lag,centered,s,ok,k_params,clusters)
        real(dp), intent(in) :: u(:)           !! Regression errors, (n)
        real(dp), intent(in) :: z(:,:)         !! Instruments, (n,l)
        character(len=*), intent(in) :: method !! HC0,HC1,HAC,iid,cluster
        integer, intent(in) :: lag             !! Bartlett HAC lags
        logical, intent(in) :: centered        !! Center each moment column
        real(dp), allocatable, intent(out) :: s(:,:) !! Estimated long-run covariance, (l,l)
        logical, intent(out) :: ok
        integer, intent(in), optional :: k_params !! Effective regression parameter count
        type(cluster_layout), intent(in), optional :: clusters
        integer :: n,l,npar
        n=size(u); l=size(z,2)
        npar=l
        if (present(k_params)) npar=k_params
        ok=.false.
        if (n<=0.or.size(z,1)/=n) return
        if (method=='iid') then
            s=(sum(u*u)/real(n,dp))*matmul(transpose(z),z)/real(n,dp)
            s=0.5_dp*(s+transpose(s))
            ok=all(ieee_is_finite(s))
        else
            call score_covariance(z*spread(u,dim=2,ncopies=l),method,lag,centered,s,ok,npar,clusters)
        end if
    end subroutine moment_covariance

    subroutine score_covariance(m,method,lag,centered,s,ok,npar,clusters)
        real(dp), intent(in) :: m(:,:)
        character(len=*), intent(in) :: method
        integer, intent(in) :: lag
        logical, intent(in) :: centered
        real(dp), allocatable, intent(out) :: s(:,:)
        logical, intent(out) :: ok
        integer, intent(in) :: npar
        type(cluster_layout), intent(in), optional :: clusters
        real(dp), allocatable :: v(:,:),c(:,:),grouped(:,:)
        integer :: n,l,j,k
        real(dp) :: fac
        n=size(m,1); l=size(m,2)
        ok=.false.
        if (n<=0.or.l<=0) return
        v=m
        if (centered) v=v-spread(sum(v,dim=1)/real(n,dp),dim=1,ncopies=n)
        if (method=='cluster') then
            if (.not.present(clusters)) return
            if (clusters%ng<2) return
            allocate(grouped(clusters%ng,l))
            do j=1,l
                call cluster_sum(v(:,j),clusters,grouped(:,j))
            end do
            s=clusters%factor*matmul(transpose(grouped),grouped)/real(n,dp)
        else
            s=matmul(transpose(v),v)/real(n,dp)
        end if
        if (method=='HAC') then
            do k=1,lag
                fac=(1.0_dp-real(k,dp)/real(lag+1,dp))/real(n,dp)
                c=matmul(transpose(v(k+1:n,:)),v(1:n-k,:))
                s=s+fac*(c+transpose(c))
            end do
        end if
        if (method=='HC1') then
            if (n<=npar) return
            s=s*real(n,dp)/real(n-npar,dp)
        end if
        s=0.5_dp*(s+transpose(s))
        ok=all(ieee_is_finite(s))
    end subroutine score_covariance

    subroutine complete_result(res,y,z,beta,fitted,d,w,s,wm,nsteps,valid_j,ok)
        type(iv_gmm_results), intent(inout) :: res !! Result to populate
        real(dp), intent(in) :: y(:)              !! Response (n)
        real(dp), intent(in) :: z(:,:)            !! Instruments (n,l)
        real(dp), intent(in) :: beta(:)           !! Final parameter vector (k)
        real(dp), intent(in) :: fitted(:)         !! Fitted means (n)
        real(dp), intent(in) :: d(:,:)            !! Negative sample moment gradient (l,k)
        real(dp), intent(in) :: w(:,:)            !! Estimation weight (l,l)
        real(dp), intent(in) :: s(:,:)            !! Final moment covariance (l,l)
        character(len=*), intent(in) :: wm        !! Weight type
        integer, intent(in) :: nsteps            !! Number of stages
        logical, intent(in) :: valid_j           !! Valid efficient GMM J test
        logical, intent(out) :: ok               !! Invertible GMM information
        real(dp), allocatable :: info(:,:),ib(:,:),middle(:,:),tmp(:,:)
        integer :: n
        n=size(y)
        res%params=beta
        res%resid=y-fitted
        res%fittedvalues=fitted
        res%moments=matmul(transpose(z),res%resid)/real(n,dp)
        res%weight_matrix=w
        res%moment_cov=s
        res%ssr=sum(res%resid*res%resid)
        res%objective=real(n,dp)*dot_product(res%moments,matmul(w,res%moments))
        res%j_stat=res%objective
        res%j_test_valid=valid_j.and.res%df_j>0
        res%j_pvalue=1.0_dp
        if (res%j_test_valid) res%j_pvalue=gamma_upper_reg(0.5_dp*real(res%df_j,dp),0.5_dp*res%j_stat)
        res%nstep=nsteps
        res%weight_method=wm
        info=matmul(transpose(d),matmul(w,d))
        call inverse_spd(info,ib,ok)
        if (.not.ok) then
            res%status=2
            res%message='Singular GMM moment-gradient information matrix'
            return
        end if
        tmp=matmul(w,matmul(s,w))
        middle=matmul(transpose(d),matmul(tmp,d))
        res%cov_params=matmul(ib,matmul(middle,ib))/real(n,dp)
        res%cov_params=0.5_dp*(res%cov_params+transpose(res%cov_params))
        res%status=0
        call update_inference(res)
    end subroutine complete_result

    subroutine update_inference(res)
        type(iv_gmm_results), intent(inout) :: res !! Fitted results to update
        integer :: j,k
        real(dp) :: nan
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        k=size(res%params)
        if (allocated(res%bse)) deallocate(res%bse)
        if (allocated(res%tvalues)) deallocate(res%tvalues)
        if (allocated(res%pvalues)) deallocate(res%pvalues)
        allocate(res%bse(k),res%tvalues(k),res%pvalues(k))
        do j=1,k
            res%bse(j)=sqrt(max(0.0_dp,res%cov_params(j,j)))
            res%tvalues(j)=nan
            res%pvalues(j)=nan
            if (res%bse(j)>0.0_dp) then
                res%tvalues(j)=res%params(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%tvalues(j))/sqrt(2.0_dp))
            end if
        end do
    end subroutine update_inference

    subroutine check_spd(a,ok)
        real(dp), intent(in) :: a(:,:)    !! Square candidate SPD matrix
        logical, intent(out) :: ok       !! True if sufficiently positive definite
        real(dp), allocatable :: c(:,:),scale(:)
        call cholesky_scaled(a,c,scale,ok)
    end subroutine check_spd

    subroutine inverse_spd(a,ainv,ok)
        real(dp), intent(in) :: a(:,:)                    !! Symmetric positive definite matrix
        real(dp), allocatable, intent(out) :: ainv(:,:)    !! Inverse matrix
        logical, intent(out) :: ok                        !! Numerical success
        real(dp), allocatable :: b(:,:),eye(:,:)
        integer :: n,i
        n=size(a,1)
        allocate(eye(n,n))
        eye=0.0_dp
        do i=1,n
            eye(i,i)=1.0_dp
        end do
        call solve_spd(a,eye,b,ok)
        if (ok) ainv=0.5_dp*(b+transpose(b))
    end subroutine inverse_spd

    subroutine solve_spd(a,b,tmp,ok)
        !! Diagonally scaled Cholesky solve; no external LAPACK dependency.
        real(dp), intent(in) :: a(:,:)                  !! Positive definite A (n,n)
        real(dp), intent(in) :: b(:,:)                  !! Right-hand matrix B (n,nrhs)
        real(dp), allocatable, intent(out) :: tmp(:,:)  !! Solution A^-1 B
        logical, intent(out) :: ok                      !! Numerical success
        real(dp), allocatable :: c(:,:),scale(:),v(:,:),sol(:,:)
        integer :: n,nrhs,i,j
        call cholesky_scaled(a,c,scale,ok)
        if (.not.ok) return
        n=size(a,1)
        if (size(b,1)/=n) then
            ok=.false.
            return
        end if
        nrhs=size(b,2)
        allocate(v(n,nrhs),sol(n,nrhs),tmp(n,nrhs))
        do j=1,nrhs
            do i=1,n
                v(i,j)=b(i,j)/scale(i)
            end do
            do i=1,n
                if (i>1) v(i,j)=v(i,j)-dot_product(c(i,1:i-1),v(1:i-1,j))
                v(i,j)=v(i,j)/c(i,i)
            end do
            do i=n,1,-1
                sol(i,j)=v(i,j)
                if (i<n) sol(i,j)=sol(i,j)-dot_product(c(i+1:n,i),sol(i+1:n,j))
                sol(i,j)=sol(i,j)/c(i,i)
            end do
            tmp(:,j)=sol(:,j)/scale
        end do
        ok=all(ieee_is_finite(tmp))
    end subroutine solve_spd

    subroutine cholesky_scaled(a,c,scale,ok)
        real(dp), intent(in) :: a(:,:)                   !! Symmetric matrix, (n,n)
        real(dp), allocatable, intent(out) :: c(:,:)     !! Lower triangular Cholesky of scaled A
        real(dp), allocatable, intent(out) :: scale(:)   !! Square roots of the diagonal of A
        logical, intent(out) :: ok                       !! SPD/rank status
        integer :: n,i,j
        real(dp) :: diag,elem
        n=size(a,1)
        ok=.false.
        if (n<1.or.size(a,2)/=n) return
        if (.not.all(ieee_is_finite(a))) return
        if (any(abs(a-transpose(a))>1.0e-10_dp*max(1.0_dp,maxval(abs(a))))) return
        allocate(c(n,n),scale(n))
        c=0.0_dp
        do i=1,n
            if (a(i,i)<=0.0_dp) return
            scale(i)=sqrt(a(i,i))
        end do
        do i=1,n
            do j=1,i-1
                elem=a(i,j)/(scale(i)*scale(j))
                if (j>1) elem=elem-dot_product(c(i,1:j-1),c(j,1:j-1))
                c(i,j)=elem/c(j,j)
            end do
            diag=1.0_dp-sum(c(i,1:i-1)**2)
            if (diag<small) return
            c(i,i)=sqrt(diag)
        end do
        ok=.true.
    end subroutine cholesky_scaled

    real(dp) function gamma_upper_reg(a,x) result(q)
        !! Regularized upper incomplete gamma, to compute Hansen J p-values.
        real(dp), intent(in) :: a !! Shape > 0
        real(dp), intent(in) :: x !! Nonnegative argument
        real(dp) :: ap,s,del,b,c,d,h,an,lng
        integer :: i
        real(dp), parameter :: tiny=1.0e-300_dp, epsilon=1.0e-13_dp
        if (a<=0.0_dp.or.x<0.0_dp) then
            q=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        if (x<=0.0_dp) then
            q=1.0_dp
            return
        end if
        lng=log_gamma(a)
        if (x<a+1.0_dp) then
            ap=a; s=1.0_dp/a; del=s
            do i=1,1000
                ap=ap+1.0_dp
                del=del*x/ap
                s=s+del
                if (abs(del)<=epsilon*abs(s)) exit
            end do
            q=max(0.0_dp,min(1.0_dp,1.0_dp-s*exp(-x+a*log(x)-lng)))
        else
            b=x+1.0_dp-a; c=1.0_dp/tiny; d=1.0_dp/max(b,tiny); h=d
            do i=1,1000
                an=-real(i,dp)*(real(i,dp)-a)
                b=b+2.0_dp
                d=an*d+b
                if (abs(d)<tiny) d=tiny
                c=b+an/c
                if (abs(c)<tiny) c=tiny
                d=1.0_dp/d
                del=d*c
                h=h*del
                if (abs(del-1.0_dp)<epsilon) exit
            end do
            q=max(0.0_dp,min(1.0_dp,h*exp(-x+a*log(x)-lng)))
        end if
    end function gamma_upper_reg

end module statsmodels_iv_gmm
