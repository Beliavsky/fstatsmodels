! SPDX-License-Identifier: MIT
! Independent-working-correlation ordinal and nominal categorical GEE.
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
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: tiny_probability = 1.0e-13_dp
    public :: categorical_gee_results, ordinal_gee_fit, nominal_gee_fit
    public :: ordinal_gee, nominal_gee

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
