! SPDX-License-Identifier: MIT
! Independent and global-odds-ratio ordinal and nominal categorical GEE.
! Follows statsmodels.genmod.generalized_estimating_equations.OrdinalGEE
! (OrdinalIndependence) and NominalGEE (NominalIndependence), version 0.14.6.
!
! Each observation contributes a complete category-probability vector.
! The per-observation score and Fisher information use the covariance
! between category (or nested ordinal-cut) indicators. The nominal score
! reproduces the diagonal-block mean derivative used by statsmodels 0.14.6,
! which differs from the full multinomial-logit derivative.
! Cluster sandwich covariance retains dependence of observations within groups.
module statsmodels_categorical_gee
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: tiny_probability = 1.0e-13_dp
    public :: categorical_gee_results, ordinal_gee_fit, nominal_gee_fit
    public :: ordinal_gee, nominal_gee
    public :: ordinal_gee_global_odds_fit, nominal_gee_global_odds_fit

    type :: categorical_gee_results
        real(dp), allocatable :: params(:)           !! cut intercepts then slopes (ordinal), category blocks (nominal)
        real(dp), allocatable :: cov_robust(:,:)     !! cluster-sandwich covariance
        real(dp), allocatable :: cov_naive(:,:)      !! inverse expected information
        real(dp), allocatable :: bse(:)              !! robust standard errors
        real(dp), allocatable :: zvalues(:)          !! asymptotic z statistics
        real(dp), allocatable :: pvalues(:)          !! two-sided asymptotic normal p-values
        real(dp), allocatable :: fitted_prob(:,:)    !! n observations by n_categories probabilities
        integer, allocatable :: categories(:)        !! ascending original outcome labels
        real(dp) :: loglike = 0.0_dp                 !! categorical log likelihood at final estimates
        real(dp) :: score_inf_norm = 0.0_dp          !! infinity norm of final estimating equation
        integer :: nobs = 0                         !! original observations
        integer :: n_groups = 0                     !! independent clusters
        integer :: iterations = 0                   !! Fisher scoring iterations
        integer :: status = 1                       !! 0 success, 1 bad input, 2 no convergence, 3 singular
        logical :: converged = .false.              !! true if Fisher scoring converged
        character(len=8) :: model = 'ordinal'       !! ordinal or nominal
        character(len=160) :: message = 'Not estimated'
        character(len=24) :: cov_struct = 'independence'
        real(dp) :: odds_ratio = 1.0_dp
        real(dp) :: crude_odds_ratio = 1.0_dp
        real(dp) :: expected_odds_ratio = 1.0_dp
        real(dp) :: max_shrinkage = 0.0_dp
        integer(int64) :: pair_count = 0_int64
        integer :: corrected_tables = 0
        logical :: association_estimated = .false.
    contains
        procedure :: predict_prob => categorical_predict_prob
    end type categorical_gee_results

contains

    function ordinal_gee_fit(y,x,groups,max_iter,tol,start_params) result(res)
        !! Proportional-odds GEE with independent working observations and cluster-robust SEs.
        !! No intercept column should be included in x: cut intercepts are added automatically.
        integer, intent(in) :: y(:)                  !! ordered integer outcome labels (n)
        real(dp), intent(in) :: x(:,:)               !! predictors (n,p), WITHOUT a constant column
        integer, intent(in) :: groups(:)             !! arbitrary integer cluster labels (n)
        integer, intent(in), optional :: max_iter    !! maximum Fisher scoring iterations; default 120
        real(dp), intent(in), optional :: tol        !! coefficient tolerance; default 1e-9
        real(dp), intent(in), optional :: start_params(:) !! initial coefficients (n_categories-1+p)
        type(categorical_gee_results) :: res
        res=categorical_fit(y,x,groups,.true.,max_iter,tol,start_params)
    end function ordinal_gee_fit

    function nominal_gee_fit(y,x,groups,max_iter,tol,start_params) result(res)
        !! Baseline-category multinomial logit GEE with independent working observations.
        !! Category with greatest label is the reference, as in Python statsmodels.
        integer, intent(in) :: y(:)                  !! unordered integer outcome labels (n)
        real(dp), intent(in) :: x(:,:)               !! predictors (n,p); no intercept added
        integer, intent(in) :: groups(:)             !! arbitrary cluster IDs (n)
        integer, intent(in), optional :: max_iter    !! maximum Fisher scoring iterations; default 120
        real(dp), intent(in), optional :: tol        !! coefficient tolerance; default 1e-9
        real(dp), intent(in), optional :: start_params(:) !! initial coefficients ((n_categories-1)*p)
        type(categorical_gee_results) :: res
        res=categorical_fit(y,x,groups,.false.,max_iter,tol,start_params)
    end function nominal_gee_fit

    function ordinal_gee(y,x,groups,max_iter,tol,start_params) result(res)
        !! Descriptive alias of ordinal_gee_fit.
        integer, intent(in) :: y(:)                  !! ordered categories
        real(dp), intent(in) :: x(:,:)               !! predictor design without intercept
        integer, intent(in) :: groups(:)             !! independent cluster IDs
        integer, intent(in), optional :: max_iter    !! iteration limit
        real(dp), intent(in), optional :: tol        !! convergence tolerance
        real(dp), intent(in), optional :: start_params(:) !! initial coefficients
        type(categorical_gee_results) :: res
        res=ordinal_gee_fit(y,x,groups,max_iter,tol,start_params)
    end function ordinal_gee

    function nominal_gee(y,x,groups,max_iter,tol,start_params) result(res)
        !! Descriptive alias of nominal_gee_fit.
        integer, intent(in) :: y(:)                  !! unordered categories
        real(dp), intent(in) :: x(:,:)               !! predictor design
        integer, intent(in) :: groups(:)             !! independent cluster IDs
        integer, intent(in), optional :: max_iter    !! iteration limit
        real(dp), intent(in), optional :: tol        !! convergence tolerance
        real(dp), intent(in), optional :: start_params(:) !! initial coefficients
        type(categorical_gee_results) :: res
        res=nominal_gee_fit(y,x,groups,max_iter,tol,start_params)
    end function nominal_gee

    function categorical_fit(y,x,groups,is_ordinal,max_iter,tol,start_params) result(res)
        integer, intent(in) :: y(:)                  !! categorical responses, length n
        real(dp), intent(in) :: x(:,:)               !! design matrix (n,p)
        integer, intent(in) :: groups(:)             !! arbitrary cluster labels (n)
        logical, intent(in) :: is_ordinal           !! ordinal or nominal response
        integer, intent(in), optional :: max_iter    !! number of Fisher scoring steps
        real(dp), intent(in), optional :: tol        !! maximum coefficient step tolerance
        real(dp), intent(in), optional :: start_params(:) !! starting values
        type(categorical_gee_results) :: res
        integer, allocatable :: categories(:), class_index(:), group_index(:), group_labels(:), count(:)
        real(dp), allocatable :: beta(:), bread(:,:), meat(:,:), score(:), invbread(:,:), delta(:)
        real(dp), allocatable :: beta_trial(:), beta_new(:), score_trial(:), bread_trial(:,:), meat_trial(:,:)
        real(dp) :: ll, ll_trial, step, tolerance, prob, total
        integer :: n,p,k,q,npar,ng,it,i,j,m,maxit,attempt
        logical :: ok, oktrial, converged
        res%model='nominal'
        if (is_ordinal) res%model='ordinal'
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (n<4 .or. p<1 .or. n<=p .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), n>p>=1'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message='Nonfinite predictors'
            return
        end if
        allocate(categories(n),class_index(n),group_index(n),group_labels(n),count(n))
        k=0
        ng=0
        categories=0
        group_labels=0
        count=0
        do i=1,n
            if (k==0) then
                k=1
                categories(1)=y(i)
            else if (.not. any(categories(1:k)==y(i))) then
                k=k+1
                categories(k)=y(i)
            end if
            if (ng==0) then
                ng=1
                group_labels(1)=groups(i)
            else if (.not. any(group_labels(1:ng)==groups(i))) then
                ng=ng+1
                group_labels(ng)=groups(i)
            end if
            group_index(i)=findloc(group_labels(1:ng),groups(i),dim=1)
        end do
        if (k<2 .or. n<=p+k-1) then
            res%message='At least two outcome categories and sufficient observations required'
            return
        end if
        ! Sort category labels into statsmodels order: highest label is reference for nominal.
        do i=2,k
            m=categories(i)
            j=i-1
            do while (j>=1)
                if (categories(j)<=m) exit
                categories(j+1)=categories(j)
                j=j-1
            end do
            categories(j+1)=m
        end do
        do i=1,n
            class_index(i)=findloc(categories(1:k),y(i),dim=1)
            count(class_index(i))=count(class_index(i))+1
        end do
        if (any(count(1:k)==0)) then
            res%message='Missing outcome category'
            return
        end if
        res%categories=categories(1:k)
        res%n_groups=ng
        q=k-1
        if (is_ordinal) then
            npar=q+p
        else
            npar=q*p
        end if
        if (npar>=n) then
            res%message='Insufficient observations for number of model parameters'
            return
        end if
        maxit=120
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not. ieee_is_finite(tolerance)) then
            res%message='Invalid iteration limit or tolerance'
            return
        end if
        if (tolerance<=0.0_dp) then
            res%message='Tolerance must be positive'
            return
        end if
        allocate(beta(npar),bread(npar,npar),score(npar),meat(npar,npar), &
            invbread(npar,npar),delta(npar),beta_trial(npar),beta_new(npar), &
            score_trial(npar),bread_trial(npar,npar),meat_trial(npar,npar))
        beta=0.0_dp
        if (is_ordinal) then
            total=real(n,dp)
            do j=1,q
                prob=real(sum(count(j+1:k)),dp)/total
                beta(j)=log(prob/(1.0_dp-prob))
            end do
        else
            ! When the first regressor is a constant, initialize category intercepts
            ! from sample proportions rather than starting at the zero vector.
            if (all(abs(x(:,1)-1.0_dp)<1.0e-12_dp)) then
                do j=1,q
                    beta((j-1)*p+1)=log(real(count(j),dp)/real(count(k),dp))
                end do
            end if
        end if
        if (present(start_params)) then
            if (size(start_params)/=npar) then
                res%message='Starting parameter length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(start_params))) then
                res%message='Nonfinite starting parameters'
                return
            end if
            beta=start_params
        end if
        call cat_eval(x,class_index,group_index,ng,beta,is_ordinal,ll,bread,score,meat,ok)
        if (.not. ok) then
            res%status=3
            res%message='Invalid initial category probabilities or numerical information'
            return
        end if
        converged=.false.
        do it=1,maxit
            call cat_solve(bread,score,delta,ok)
            if (.not. ok) then
                res%status=3
                res%message='Singular categorical GEE sensitivity matrix'
                return
            end if
            if (maxval(abs(delta)) <= tolerance*(1.0_dp+maxval(abs(beta)))) then
                converged=.true.
                exit
            end if
            ! Ordinal likelihood ascent; nominal statsmodels has a non-likelihood
            ! mean derivative, so we accept a valid sensitivity-matrix update.
            step=min(1.0_dp,8.0_dp/max(8.0_dp,maxval(abs(delta))))
            oktrial=.false.
            do attempt=1,35
                beta_trial=beta+step*delta
                call cat_eval(x,class_index,group_index,ng,beta_trial,is_ordinal, &
                    ll_trial,bread_trial,score_trial,meat_trial,oktrial)
                if (oktrial) then
                    if (.not. is_ordinal) exit
                    if (ll_trial>=ll-2.0e-12_dp*(1.0_dp+abs(ll))) exit
                end if
                oktrial=.false.
                step=step*0.5_dp
            end do
            if (.not. oktrial) then
                if (maxval(abs(score))<sqrt(tolerance)) then
                    converged=.true.
                    exit
                end if
                res%status=2
                res%message='Line search failed to improve categorical likelihood'
                exit
            end if
            beta_new=beta_trial
            beta=beta_new
            ll=ll_trial
            bread=bread_trial
            score=score_trial
            meat=meat_trial
            if (maxval(abs(step*delta)) <= tolerance*(1.0_dp+maxval(abs(beta)))) then
                converged=.true.
                exit
            end if
        end do
        if (.not. converged .and. res%status/=2) then
            res%status=2
            res%message='Categorical GEE iteration limit reached'
        end if
        res%iterations=min(it,maxit)
        call cat_inverse(bread,invbread,ok)
        if (.not. ok) then
            res%status=3
            res%message='Singular final categorical GEE information matrix'
            return
        end if
        res%params=beta
        res%loglike=ll
        res%score_inf_norm=maxval(abs(score))
        res%cov_naive=invbread
        res%cov_robust=matmul(matmul(invbread,meat),invbread)
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        allocate(res%bse(npar),res%zvalues(npar),res%pvalues(npar),res%fitted_prob(n,k))
        do j=1,npar
            res%bse(j)=sqrt(max(0.0_dp,res%cov_robust(j,j)))
            res%zvalues(j)=0.0_dp
            res%pvalues(j)=1.0_dp
            if (res%bse(j)>0.0_dp) then
                res%zvalues(j)=beta(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end if
        end do
        call cat_predict(x,beta,is_ordinal,res%fitted_prob,ok)
        if (.not. ok) then
            res%status=3
            res%message='Final fitted probabilities invalid'
            return
        end if
        res%converged=converged
        if (converged) then
            res%status=0
            res%message='Converged'
        end if
    end function categorical_fit

    subroutine cat_eval(x,cat,group,ng,beta,is_ordinal,ll,bread,score,meat,ok)
        !! Per-observation log-likelihood, Fisher information, and cluster score meat.
        real(dp), intent(in) :: x(:,:)              !! predictor rows (n,p)
        integer, intent(in) :: cat(:)                !! category indices, 1..k
        integer, intent(in) :: group(:)              !! cluster indices, 1..ng
        integer, intent(in) :: ng                    !! number of clusters
        real(dp), intent(in) :: beta(:)              !! model coefficients
        logical, intent(in) :: is_ordinal           !! use nested cumulative indicators
        real(dp), intent(out) :: ll                  !! summed category log likelihood
        real(dp), intent(out) :: bread(:,:)          !! expected Fisher information
        real(dp), intent(out) :: score(:)            !! summed score
        real(dp), intent(out) :: meat(:,:)           !! clustered score outer products
        logical, intent(out) :: ok                   !! all calculations valid
        real(dp) :: prob(size(x,2)+size(beta)+1)    !! workspace, actual category count <= npar+1
        real(dp) :: r(size(x,2)+size(beta)+1), dr(size(x,2)+size(beta)+1,size(beta))
        real(dp) :: dprob(size(x,2)+size(beta)+1,size(beta))
        real(dp) :: etamax, denom, eta, v, sc(size(beta)), cur
        real(dp), allocatable :: cluster_score(:,:)
        integer :: n,p,np,k,q,i,j,h,a,b,idx_a,idx_b
        n=size(cat)
        p=size(x,2)
        np=size(beta)
        if (is_ordinal) then
            k=np-p+1
        else
            if (mod(np,p)/=0) then
                ok=.false.
                return
            end if
            k=np/p+1
        end if
        q=k-1
        allocate(cluster_score(ng,np))
        cluster_score=0.0_dp
        ll=0.0_dp
        bread=0.0_dp
        score=0.0_dp
        meat=0.0_dp
        ok=.false.
        do i=1,n
            prob(1:k)=0.0_dp
            if (is_ordinal) then
                do j=1,q
                    eta=beta(j)+dot_product(x(i,:),beta(q+1:np))
                    r(j)=1.0_dp/(1.0_dp+exp(-max(-40.0_dp,min(40.0_dp,eta))))
                    dr(j,1:np)=0.0_dp
                    v=r(j)*(1.0_dp-r(j))
                    dr(j,j)=v
                    dr(j,q+1:np)=v*x(i,:)
                end do
                prob(1)=1.0_dp-r(1)
                dprob(1,1:np)=-dr(1,1:np)
                do j=2,q
                    prob(j)=r(j-1)-r(j)
                    dprob(j,1:np)=dr(j-1,1:np)-dr(j,1:np)
                end do
                prob(k)=r(q)
                dprob(k,1:np)=dr(q,1:np)
                if (any(prob(1:k)<=tiny_probability)) return
                sc=dprob(cat(i),1:np)/prob(cat(i))
                ! Full Fisher information of the nested-indicator covariance.
                do j=1,k
                    do a=1,np
                        bread(a,1:np)=bread(a,1:np)+ &
                            (dprob(j,a)/prob(j))*dprob(j,1:np)
                    end do
                end do
            else
                etamax=0.0_dp
                do j=1,q
                    eta=dot_product(x(i,:),beta((j-1)*p+1:j*p))
                    r(j)=eta
                    etamax=max(etamax,eta)
                end do
                denom=exp(-etamax)
                do j=1,q
                    prob(j)=exp(r(j)-etamax)
                    denom=denom+prob(j)
                end do
                prob(1:q)=prob(1:q)/denom
                prob(k)=exp(-etamax)/denom
                if (any(prob(1:k)<=tiny_probability)) return
                ! statsmodels 0.14.6 NominalGEE.mean_deriv uses a block-
                ! diagonal derivative D_j=p_j*(1-p_j)*x_j (not the exact
                ! multinomial derivative). NominalIndependence has working
                ! covariance V=diag(p)-p*p^T, with inverse
                ! V^-1(j,h)=delta(j,h)/p_j + 1/p_baseline.
                ! The following scores and bread reproduce those conventions.
                sc=0.0_dp
                do j=1,q
                    idx_a=(j-1)*p
                    cur=0.0_dp
                    if (cat(i)==j) cur=1.0_dp/prob(j)
                    if (cat(i)==k) cur=-1.0_dp/prob(k)
                    v=prob(j)*(1.0_dp-prob(j))
                    sc(idx_a+1:idx_a+p)=v*cur*x(i,:)
                end do
                do j=1,q
                    idx_a=(j-1)*p
                    do h=1,q
                        idx_b=(h-1)*p
                        cur=1.0_dp/prob(k)
                        if (j==h) cur=cur+1.0_dp/prob(j)
                        cur=cur*prob(j)*(1.0_dp-prob(j))*prob(h)*(1.0_dp-prob(h))
                        do a=1,p
                            do b=1,p
                                bread(idx_a+a,idx_b+b)=bread(idx_a+a,idx_b+b)+ &
                                    cur*x(i,a)*x(i,b)
                            end do
                        end do
                    end do
                end do
            end if
            ll=ll+log(prob(cat(i)))
            score=score+sc
            cluster_score(group(i),:)=cluster_score(group(i),:)+sc
        end do
        meat=matmul(transpose(cluster_score),cluster_score)
        bread=0.5_dp*(bread+transpose(bread))
        ok=ieee_is_finite(ll) .and. all(ieee_is_finite(score)) .and. &
            all(ieee_is_finite(bread)) .and. all(ieee_is_finite(meat))
    end subroutine cat_eval

    function ordinal_gee_global_odds_fit(y,x,groups,max_iter,tol,start_params,odds_ratio,statsmodels_compat) result(res)
        !! Ordinal GEE with estimated or fixed global odds ratio, no intercept in x.
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: start_params(:)
        real(dp), intent(in), optional :: odds_ratio
        logical, intent(in), optional :: statsmodels_compat
        type(categorical_gee_results) :: res
        res=cat_global_fit(y,x,groups,.true.,max_iter,tol,start_params,odds_ratio,statsmodels_compat)
    end function ordinal_gee_global_odds_fit

    function nominal_gee_global_odds_fit(y,x,groups,max_iter,tol,start_params,odds_ratio,statsmodels_compat) result(res)
        !! Nominal GEE with estimated or fixed global odds ratio, highest category is reference.
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: start_params(:)
        real(dp), intent(in), optional :: odds_ratio
        logical, intent(in), optional :: statsmodels_compat
        type(categorical_gee_results) :: res
        res=cat_global_fit(y,x,groups,.false.,max_iter,tol,start_params,odds_ratio,statsmodels_compat)
    end function nominal_gee_global_odds_fit

    function cat_global_fit(y,x,groups,is_ordinal,max_iter,tol,start_params,odds_ratio,statsmodels_compat) result(res)
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        logical, intent(in) :: is_ordinal
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: start_params(:)
        real(dp), intent(in), optional :: odds_ratio
        logical, intent(in), optional :: statsmodels_compat
        type(categorical_gee_results) :: res, initial
        integer, allocatable :: labels(:), idx(:), counts(:), first(:), order(:), pos(:), cat(:)
        real(dp), allocatable :: obs(:,:), mu(:,:), pred(:,:), beta(:), trial(:), bread(:,:), meat(:,:), &
            score(:), delta(:), invbread(:,:), btrial(:,:), mtrial(:,:), strial(:), mutrial(:,:), ptrial(:,:)
        real(dp) :: tolerance, theta, logtheta, logcrude, logexpected, lognew, change, step, ll, lltrial, shrink, st
        real(dp) :: merit, trial_merit, hstep
        real(dp), allocatable :: jac(:,:), scratch(:), base_trial(:)
        real(dp), parameter :: loglimit=log(1.0e6_dp)
        integer :: n,p,k,q,np,ng,i,j,g,it,attempt,maxit,unused,method
        logical :: ok, compat, fixed, done

        res%cov_struct='global_odds_ratio'
        if (.not. is_ordinal) res%model='nominal'
        n=size(y); p=size(x,2)
        res%nobs=n
        maxit=200
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not. ieee_is_finite(tolerance)) then
            res%message='Invalid iteration limit or tolerance'; return
        end if
        if (tolerance<=0.0_dp) then
            res%message='Tolerance must be positive'; return
        end if
        fixed=present(odds_ratio)
        compat=.false.
        if (present(statsmodels_compat)) compat=statsmodels_compat
        theta=1.0_dp
        if (fixed) then
            theta=odds_ratio
            if (.not. ieee_is_finite(theta)) then
                res%message='Nonfinite global odds ratio'; return
            end if
            if (theta<1.0e-6_dp .or. theta>1.0e6_dp) then
                res%message='Global odds ratio must be in [1e-6,1e6]'; return
            end if
        end if
        if (n<4 .or. p<1 .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Invalid response, design or cluster dimensions'; return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message='Nonfinite predictors'; return
        end if
        ! The existing independence fitter supplies a reliable initial mean model.
        initial=categorical_fit(y,x,groups,is_ordinal,max(120,maxit),tolerance,start_params)
        if (initial%status/=0) then
            res%status=initial%status
            res%message='Initial independence fit failed: '//trim(initial%message)
            return
        end if
        res%categories=initial%categories
        k=size(res%categories); q=k-1; np=size(initial%params)
        ng=initial%n_groups; res%n_groups=ng
        if (ng<2) then
            res%message='At least two independent clusters required'; return
        end if
        allocate(labels(ng),idx(n),counts(ng),first(ng+1),order(n),pos(ng),cat(n),obs(n,q),mu(n,q),pred(n,k))
        counts=0; g=0
        do i=1,n
            j=findloc(labels(:g),groups(i),dim=1)
            if (j==0) then
                g=g+1; labels(g)=groups(i); j=g
            end if
            idx(i)=j; counts(j)=counts(j)+1
            cat(i)=findloc(res%categories,y(i),dim=1)
            do j=1,q
                if (is_ordinal) then
                    obs(i,j)=merge(1.0_dp,0.0_dp,cat(i)>j)
                else
                    obs(i,j)=merge(1.0_dp,0.0_dp,cat(i)==j)
                end if
            end do
        end do
        if (int(maxval(counts),int64)*int(q,int64)>512_int64) then
            res%message='At most 512 expanded binary indicators per cluster supported'; return
        end if
        first(1)=1
        do g=1,ng
            first(g+1)=first(g)+counts(g)
            res%pair_count=res%pair_count+int(counts(g),int64)*int(counts(g)-1,int64)/2_int64
        end do
        pos=first(:ng)
        do i=1,n
            g=idx(i); order(pos(g))=i; pos(g)=pos(g)+1
        end do
        call gor_pool(obs,first,order,1.0_dp,.true.,compat,logcrude,res%corrected_tables)
        res%crude_odds_ratio=exp(logcrude)
        res%association_estimated=.not. fixed .and. res%pair_count>0_int64
        if (.not. fixed) theta=exp(max(-loglimit,min(loglimit,logcrude)))
        logtheta=log(theta)
        allocate(beta(np),trial(np),bread(np,np),meat(np,np),score(np),delta(np),invbread(np,np), &
                 btrial(np,np),mtrial(np,np),strial(np),mutrial(n,q),ptrial(n,k), &
                 jac(np,np),scratch(np),base_trial(np))
        beta=initial%params
        if (present(start_params)) beta=start_params
        done=.false.
        do it=1,maxit
            theta=exp(logtheta)
            call gor_eval(x,cat,obs,first,order,beta,is_ordinal,theta,mu,pred,ll,bread,score,meat,shrink,ok)
            if (.not. ok) then
                res%status=3; res%message='Invalid global-odds probabilities or working covariance'; return
            end if
            call cat_solve(bread,score,delta,ok)
            if (.not. ok) then
                res%status=3; res%message='Singular global-odds sensitivity matrix'; return
            end if
            call gor_pool(mu,first,order,theta,.false.,compat,logexpected,unused)
            change=0.0_dp
            if (res%association_estimated) change=logcrude-logexpected
            if (maxval(abs(delta))<=tolerance*(1.0_dp+maxval(abs(beta))) .and. abs(change)<=tolerance) then
                done=.true.; exit
            end if
            ! The marginal likelihood is not a GEE merit function. Hold theta
            ! fixed and reduce the norm of the preconditioned estimating equation.
            ! If Fisher scoring fails to produce a descent direction, approximate
            ! the Jacobian of the actual score by centered differences.
            merit=norm2(delta)
            if (maxval(abs(delta))<=tolerance*(1.0_dp+maxval(abs(beta)))) then
                mutrial=mu
                trial=beta
                ok=.true.
            else
                do method=1,2
                    if (method==2) then
                        do j=1,np
                            hstep=1.0e-5_dp*(1.0_dp+abs(beta(j)))
                            base_trial=beta; base_trial(j)=beta(j)+hstep
                            call gor_eval(x,cat,obs,first,order,base_trial,is_ordinal,theta,mutrial,ptrial,lltrial, &
                                btrial,strial,mtrial,st,ok)
                            if (.not. ok) exit
                            scratch=strial
                            base_trial(j)=beta(j)-hstep
                            call gor_eval(x,cat,obs,first,order,base_trial,is_ordinal,theta,mutrial,ptrial,lltrial, &
                                btrial,strial,mtrial,st,ok)
                            if (.not. ok) exit
                            jac(:,j)=(scratch-strial)/(2.0_dp*hstep)
                        end do
                        if (.not. ok) exit
                        call cat_solve(jac,-score,delta,ok)
                        if (.not. ok) exit
                    end if
                    step=min(1.0_dp,4.0_dp/max(4.0_dp,maxval(abs(delta))))
                    do attempt=1,30
                        trial=beta+step*delta
                        call gor_eval(x,cat,obs,first,order,trial,is_ordinal,theta,mutrial,ptrial,lltrial, &
                            btrial,strial,mtrial,st,ok)
                        if (ok) then
                            call cat_solve(btrial,strial,scratch,ok)
                            if (ok) then
                                trial_merit=norm2(scratch)
                                if (trial_merit<merit) exit
                            end if
                        end if
                        ok=.false.
                        step=0.5_dp*step
                    end do
                    if (ok) exit
                end do
            end if
            if (.not. ok) exit
            beta=trial
            if (res%association_estimated) then
                call gor_pool(mutrial,first,order,theta,.false.,compat,logexpected,unused)
                ! Multiplicative update on the log scale, bounded step for stability.
                lognew=logtheta+max(-1.0_dp,min(1.0_dp,logcrude-logexpected))
                logtheta=max(-loglimit,min(loglimit,lognew))
            end if
        end do
        theta=exp(logtheta)
        call gor_eval(x,cat,obs,first,order,beta,is_ordinal,theta,mu,pred,ll,bread,score,meat,shrink,ok)
        if (.not. ok) then
            res%status=3; res%message='Invalid final global-odds working covariance'; return
        end if
        call cat_inverse(bread,invbread,ok)
        if (.not. ok) then
            res%status=3; res%message='Singular final global-odds sensitivity matrix'; return
        end if
        call gor_pool(mu,first,order,theta,.false.,compat,logexpected,unused)
        res%odds_ratio=theta; res%expected_odds_ratio=exp(logexpected); res%max_shrinkage=shrink
        res%params=beta; res%fitted_prob=pred; res%loglike=ll
        res%score_inf_norm=maxval(abs(score)); res%cov_naive=invbread
        res%cov_robust=matmul(matmul(invbread,meat),invbread)
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        allocate(res%bse(np),res%zvalues(np),res%pvalues(np))
        do j=1,np
            res%bse(j)=sqrt(max(0.0_dp,res%cov_robust(j,j)))
            res%zvalues(j)=ieee_value(1.0_dp,ieee_quiet_nan)
            res%pvalues(j)=res%zvalues(j)
            if (res%bse(j)>0.0_dp) then
                res%zvalues(j)=beta(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end if
        end do
        res%iterations=min(it,maxit); res%converged=done
        res%status=2; res%message='Global odds ratio GEE did not converge (iteration limit or boundary)'
        if (done) then
            res%status=0; res%message='Converged'
        end if
    end function cat_global_fit

    pure real(dp) function gor_joint(p,q,theta) result(joint)
        !! Joint success probability, rationalized quadratic solution.
        real(dp), intent(in) :: p
        real(dp), intent(in) :: q
        real(dp), intent(in) :: theta
        real(dp) :: d,a,disc,s
        d=theta-1.0_dp
        a=1.0_dp+d*(p+q)
        disc=1.0_dp+2.0_dp*d*(p+q-2.0_dp*p*q)+d*d*(p-q)**2
        s=sqrt(max(0.0_dp,disc))
        if (a>=0.0_dp) then
            joint=2.0_dp*theta*p*q/(a+s)
        else
            joint=(a-s)/(2.0_dp*d)
        end if
        joint=max(max(0.0_dp,p+q-1.0_dp),min(min(p,q),joint))
    end function gor_joint

    subroutine gor_pool(mu,first,order,theta,observed,compat,logor,corrected)
        !! Inverse-variance pooled log odds ratio across indicator pairs.
        real(dp), intent(in) :: mu(:,:)
        integer, intent(in) :: first(:)
        integer, intent(in) :: order(:)
        real(dp), intent(in) :: theta
        logical, intent(in) :: observed
        logical, intent(in) :: compat
        real(dp), intent(out) :: logor
        integer, intent(out) :: corrected
        real(dp) :: tab(4,size(mu,2),size(mu,2)), t(4), w, wsum, a,b,c,weight
        integer :: g,i,j,h,l,ii,jj,orient,q
        q=size(mu,2); tab=0.0_dp
        do g=1,size(first)-1
            do i=first(g)+1,first(g+1)-1
                do j=first(g),i-1
                    do h=1,q
                        do l=1,h
                            do orient=1,merge(1,2,compat)
                                ii=order(i); jj=order(j); weight=1.0_dp
                                if (.not. compat) weight=0.5_dp
                                if (orient==2) then
                                    ii=order(j); jj=order(i)
                                end if
                                a=mu(ii,h); b=mu(jj,l)
                                if (observed) then
                                    c=a*b
                                else
                                    c=gor_joint(a,b,theta)
                                end if
                                t=[max(0.0_dp,1.0_dp-a-b+c),max(0.0_dp,b-c),max(0.0_dp,a-c),c]
                                tab(:,l,h)=tab(:,l,h)+weight*t
                            end do
                        end do
                    end do
                end do
            end do
        end do
        logor=0.0_dp; wsum=0.0_dp; corrected=0
        do h=1,q
            do l=1,h
                t=tab(:,l,h)
                if (sum(t)<=0.0_dp) cycle
                if (any(t<=0.0_dp)) then
                    t=t+0.5_dp; corrected=corrected+1
                end if
                w=1.0_dp/sum(1.0_dp/t)
                logor=logor+w*(log(t(1))+log(t(4))-log(t(2))-log(t(3)))
                wsum=wsum+w
            end do
        end do
        if (wsum>0.0_dp) logor=logor/wsum
    end subroutine gor_pool

    subroutine gor_eval(x,cat,obs,first,order,beta,is_ordinal,theta,mu,pred,ll,bread,score,meat,shrink,ok)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: cat(:)
        real(dp), intent(in) :: obs(:,:)
        integer, intent(in) :: first(:)
        integer, intent(in) :: order(:)
        real(dp), intent(in) :: beta(:)
        logical, intent(in) :: is_ordinal
        real(dp), intent(in) :: theta
        real(dp), intent(out) :: mu(:,:)
        real(dp), intent(out) :: pred(:,:)
        real(dp), intent(out) :: ll
        real(dp), intent(out) :: bread(:,:)
        real(dp), intent(out) :: score(:)
        real(dp), intent(out) :: meat(:,:)
        real(dp), intent(out) :: shrink
        logical, intent(out) :: ok
        real(dp), allocatable :: v(:,:), v0(:,:), lmat(:,:), d(:,:), rhs(:,:), a(:), sc(:)
        real(dp) :: m1,m2,c,vv,lambda,lo,hi,mid
        real(dp), parameter :: relative_floor=0.10_dp
        integer :: n,p,q,np,ng,g,m,ns,i,j,h,l,ii,jj,r,s,attempt
        n=size(x,1); p=size(x,2); q=size(obs,2); np=size(beta); ng=size(first)-1
        ok=.false.
        call cat_predict(x,beta,is_ordinal,pred,ok)
        if (.not. ok) return
        ok=.false.
        if (any(pred<=tiny_probability)) return
        if (is_ordinal) then
            do h=1,q
                mu(:,h)=sum(pred(:,h+1:q+1),dim=2)
            end do
        else
            mu=pred(:,:q)
        end if
        ll=0.0_dp
        do i=1,n
            ll=ll+log(pred(i,cat(i)))
        end do
        bread=0.0_dp; score=0.0_dp; meat=0.0_dp; shrink=0.0_dp
        allocate(sc(np))
        do g=1,ng
            m=first(g+1)-first(g); ns=m*q
            allocate(v(ns,ns),v0(ns,ns),lmat(ns,ns),d(ns,np),rhs(ns,np+1),a(ns))
            v0=0.0_dp; d=0.0_dp
            do i=1,m
                ii=order(first(g)+i-1)
                do h=1,q
                    r=(i-1)*q+h; m1=mu(ii,h); vv=m1*(1.0_dp-m1)
                    a(r)=obs(ii,h)-m1
                    if (is_ordinal) then
                        d(r,h)=vv; d(r,q+1:np)=vv*x(ii,:)
                    else
                        ! Preserve the existing statsmodels NominalGEE derivative convention.
                        d(r,(h-1)*p+1:h*p)=vv*x(ii,:)
                    end if
                    do l=1,q
                        s=(i-1)*q+l; m2=mu(ii,l)
                        c=0.0_dp
                        if (is_ordinal) then
                            c=min(m1,m2)
                        else if (h==l) then
                            c=m1
                        end if
                        v0(r,s)=c-m1*m2
                    end do
                end do
            end do
            v=v0
            do i=2,m
                ii=order(first(g)+i-1)
                do j=1,i-1
                    jj=order(first(g)+j-1)
                    do h=1,q
                        r=(i-1)*q+h; m1=mu(ii,h)
                        do l=1,q
                            s=(j-1)*q+l; m2=mu(jj,l)
                            c=gor_joint(m1,m2,theta)-m1*m2
                            v(r,s)=c; v(s,r)=c
                        end do
                    end do
                end do
            end do
            ! Preserve exact within-observation categorical covariance; only shrink
            ! the between-observation blocks toward independence if required.
            ! Require V_work >= relative_floor * V0 in the positive-definite
            ! ordering. Bisection gives a continuous shrinkage policy instead
            ! of jumps between a discrete ladder of trial shrinkage amounts.
            lambda=0.0_dp
            call gor_cholesky(v-relative_floor*v0,lmat,ok)
            if (.not. ok) then
                lo=0.0_dp; hi=1.0_dp
                do attempt=1,40
                    mid=0.5_dp*(lo+hi)
                    call gor_cholesky((1.0_dp-mid)*v+(mid-relative_floor)*v0,lmat,ok)
                    if (ok) then
                        hi=mid
                    else
                        lo=mid
                    end if
                end do
                lambda=hi
            end if
            call gor_cholesky((1.0_dp-lambda)*v+lambda*v0,lmat,ok)
            if (.not. ok) return
            shrink=max(shrink,lambda)
            rhs(:,:np)=d; rhs(:,np+1)=a
            call gor_chol_solve(lmat,rhs)
            sc=matmul(transpose(d),rhs(:,np+1))
            bread=bread+matmul(transpose(d),rhs(:,:np))
            score=score+sc
            do h=1,np
                meat(h,:)=meat(h,:)+sc(h)*sc
            end do
            deallocate(v,v0,lmat,d,rhs,a)
        end do
        bread=0.5_dp*(bread+transpose(bread))
        ok=all(ieee_is_finite(bread)) .and. all(ieee_is_finite(score)) .and. all(ieee_is_finite(meat))
    end subroutine gor_eval

    subroutine gor_cholesky(v,l,ok)
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(out) :: l(:,:)
        logical, intent(out) :: ok
        real(dp) :: t, threshold
        integer :: i,j,n
        n=size(v,1); l=0.0_dp; ok=.false.
        threshold=1.0e-12_dp*maxval(abs(v))
        do j=1,n
            t=v(j,j)-dot_product(l(j,:j-1),l(j,:j-1))
            if (t<=threshold .or. .not. ieee_is_finite(t)) return
            l(j,j)=sqrt(t)
            do i=j+1,n
                l(i,j)=(v(i,j)-dot_product(l(i,:j-1),l(j,:j-1)))/l(j,j)
            end do
        end do
        ok=.true.
    end subroutine gor_cholesky

    subroutine gor_chol_solve(l,rhs)
        real(dp), intent(in) :: l(:,:)
        real(dp), intent(inout) :: rhs(:,:)
        integer :: i,j,n
        n=size(l,1)
        do j=1,size(rhs,2)
            do i=1,n
                rhs(i,j)=(rhs(i,j)-dot_product(l(i,:i-1),rhs(:i-1,j)))/l(i,i)
            end do
            do i=n,1,-1
                rhs(i,j)=(rhs(i,j)-dot_product(l(i+1:n,i),rhs(i+1:n,j)))/l(i,i)
            end do
        end do
    end subroutine gor_chol_solve

    subroutine cat_predict(x,beta,is_ordinal,pred,ok)
        real(dp), intent(in) :: x(:,:)               !! new predictors (m,p)
        real(dp), intent(in) :: beta(:)               !! fitted parameters
        logical, intent(in) :: is_ordinal            !! threshold vs multinomial model
        real(dp), intent(out) :: pred(:,:)            !! probabilities (m,k)
        logical, intent(out) :: ok                   !! probability validation
        real(dp) :: tail(size(pred,2)-1), eta, maxeta, den
        integer :: n,p,k,q,i,j
        n=size(x,1)
        p=size(x,2)
        k=size(pred,2)
        q=k-1
        ok=.false.
        if (size(pred,1)/=n) return
        if (is_ordinal) then
            if (size(beta)/=q+p) return
        else
            if (size(beta)/=q*p) return
        end if
        do i=1,n
            if (is_ordinal) then
                do j=1,q
                    eta=beta(j)+dot_product(x(i,:),beta(q+1:q+p))
                    tail(j)=1.0_dp/(1.0_dp+exp(-max(-40.0_dp,min(40.0_dp,eta))))
                end do
                pred(i,1)=1.0_dp-tail(1)
                do j=2,q
                    pred(i,j)=tail(j-1)-tail(j)
                end do
                pred(i,k)=tail(q)
            else
                maxeta=0.0_dp
                do j=1,q
                    eta=dot_product(x(i,:),beta((j-1)*p+1:j*p))
                    tail(j)=eta
                    maxeta=max(maxeta,eta)
                end do
                den=exp(-maxeta)
                do j=1,q
                    pred(i,j)=exp(tail(j)-maxeta)
                    den=den+pred(i,j)
                end do
                pred(i,1:q)=pred(i,1:q)/den
                pred(i,k)=exp(-maxeta)/den
            end if
        end do
        ok=all(ieee_is_finite(pred)) .and. all(pred>=-1.0e-13_dp) .and. &
            all(abs(sum(pred,dim=2)-1.0_dp)<1.0e-9_dp)
    end subroutine cat_predict

    function categorical_predict_prob(self,xnew) result(prob)
        class(categorical_gee_results), intent(in) :: self !! estimated model
        real(dp), intent(in) :: xnew(:,:)                    !! new predictor matrix
        real(dp), allocatable :: prob(:,:)                   !! predicted category probabilities
        logical :: ok
        integer :: k
        k=0
        if (allocated(self%categories)) k=size(self%categories)
        allocate(prob(size(xnew,1),k))
        prob=ieee_value(1.0_dp,ieee_quiet_nan)
        if (.not. allocated(self%params)) return
        if (k<2) return
        call cat_predict(xnew,self%params,self%model=='ordinal',prob,ok)
        if (.not. ok) prob=ieee_value(1.0_dp,ieee_quiet_nan)
    end function categorical_predict_prob

    subroutine cat_solve(a,b,x,ok)
        real(dp), intent(in) :: a(:,:)     !! square full-rank coefficient matrix
        real(dp), intent(in) :: b(:)       !! right-hand side vector
        real(dp), intent(out) :: x(:)      !! linear-system solution
        logical, intent(out) :: ok         !! true for nonsingular finite system
        real(dp) :: aa(size(b),size(b)), bb(size(b)), row(size(b)), t, f, scale
        integer :: n,i,j,ip
        n=size(b)
        ok=.false.
        if (size(a,1)/=n .or. size(a,2)/=n .or. size(x)/=n) return
        aa=a
        bb=b
        scale=max(1.0_dp,maxval(abs(a)))
        do j=1,n
            ip=maxloc(abs(aa(j:n,j)),dim=1)+j-1
            if (abs(aa(ip,j))<=1.0e-13_dp*scale) return
            if (ip/=j) then
                row=aa(j,:)
                aa(j,:)=aa(ip,:)
                aa(ip,:)=row
                t=bb(j)
                bb(j)=bb(ip)
                bb(ip)=t
            end if
            do i=j+1,n
                f=aa(i,j)/aa(j,j)
                aa(i,j:n)=aa(i,j:n)-f*aa(j,j:n)
                bb(i)=bb(i)-f*bb(j)
            end do
        end do
        do j=n,1,-1
            x(j)=(bb(j)-sum(aa(j,j+1:n)*x(j+1:n)))/aa(j,j)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine cat_solve

    subroutine cat_inverse(a,ainv,ok)
        real(dp), intent(in) :: a(:,:)      !! square nonsingular matrix
        real(dp), intent(out) :: ainv(:,:)  !! inverse of a
        logical, intent(out) :: ok          !! true on success
        real(dp) :: e(size(a,1)), ans(size(a,1))
        integer :: j,n
        n=size(a,1)
        ok=.false.
        do j=1,n
            e=0.0_dp
            e(j)=1.0_dp
            call cat_solve(a,e,ans,ok)
            if (.not. ok) return
            ainv(:,j)=ans
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
    end subroutine cat_inverse

end module statsmodels_categorical_gee
