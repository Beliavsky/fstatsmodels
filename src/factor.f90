! SPDX-License-Identifier: MIT
! Selected methods from statsmodels.multivariate.factor: principal axis,
! Gaussian maximum-likelihood factor analysis, orthomax / promax rotation,
! and Bartlett / regression factor scores.
module statsmodels_factor
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_factor_rotation, only : rotate_factors, factor_rotation_results
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: min_uniq = 1.0e-9_dp
    public :: factor_fit, factor_fit_corr, factor_results

    type :: factor_results
        real(dp), allocatable :: corr(:,:)             !! fitted correlation matrix (p,p)
        real(dp), allocatable :: means(:)              !! training column means (p)
        real(dp), allocatable :: scales(:)             !! training sample standard deviations (p)
        real(dp), allocatable :: loadings(:,:)         !! active rotated pattern (p,k)
        real(dp), allocatable :: loadings_no_rot(:,:)  !! unrotated loadings (p,k)
        real(dp), allocatable :: uniqueness(:)         !! specific variances (p)
        real(dp), allocatable :: communality(:)        !! common-factor variance (p)
        real(dp), allocatable :: eigenvalues(:)        !! PA reduced-correlation eigenvalues, descending
        real(dp), allocatable :: rotation_matrix(:,:) !! active transformation: L=L0*T (k,k)
        real(dp), allocatable :: factor_corr(:,:)      !! implied Phi=inv(T)*inv(T)' (k,k)
        integer :: nobs=0                             !! training observations; 0 for supplied corr
        integer :: nvars=0                            !! observed variables (p)
        integer :: nfactors=0                         !! extracted factors (k)
        integer :: iterations=0                       !! iterations for selected method
        integer :: status=1                           !! 0 success, 1 invalid, 2 not converged
        logical :: converged=.false.                  !! estimator stopping criterion satisfied
        real(dp) :: objective=0.0_dp                  !! ML: (logdet Sigma+tr(inv(Sigma)*R))/(2p)
        character(len=8) :: method=''                  !! 'pa' or 'ml'
        character(len=16) :: rotation='none'           !! current rotation method
        character(len=180) :: message='Not fitted'     !! diagnostic
    contains
        procedure :: rotate => factor_rotate
        procedure :: score_coefficients => factor_score_coefficients
        procedure :: factor_scores => factor_scores_from_data
        procedure :: implied_corr => factor_implied_corr
    end type factor_results
contains
    function factor_fit(endog,n_factor,corr,method,smc,max_iter,tol) result(res)
        !! Factor extraction from raw data or a precomputed correlation matrix.
        real(dp), intent(in), optional :: endog(:,:)  !! observations (n,p), optional when corr supplied
        integer, intent(in) :: n_factor               !! number of factors, 1..p
        real(dp), intent(in), optional :: corr(:,:)   !! positive-definite correlation (p,p)
        character(len=*), intent(in), optional :: method !! 'pa' (default) or 'ml'
        logical, intent(in), optional :: smc          !! use squared multiple correlations for PA start
        integer, intent(in), optional :: max_iter     !! iteration cap (PA default 300, ML default 1500)
        real(dp), intent(in), optional :: tol          !! convergence threshold (default 1e-8)
        type(factor_results) :: res
        real(dp), allocatable :: a(:,:), eigen(:), v(:,:), inv(:,:), c(:), old(:), reduced(:,:)
        real(dp), allocatable :: l(:,:), ps(:)
        integer :: p,n,i,it,iter_cap,pa_cap
        real(dp) :: tolerance,sd
        logical :: ok, use_smc
        character(len=8) :: kind
        kind='pa'
        if (present(method)) kind=trim(method)
        res%method=kind
        if (present(endog) .eqv. present(corr)) then
            res%message='Supply exactly one of endog and corr'
            return
        end if
        if (present(endog)) then
            n=size(endog,1); p=size(endog,2)
            if (n<3 .or. p<1) then
                res%message='At least three observations and one variable required'
                return
            end if
            if (.not.all(ieee_is_finite(endog))) then
                res%message='Observations must be finite'
                return
            end if
            allocate(res%means(p),res%scales(p),a(p,p))
            do i=1,p
                res%means(i)=sum(endog(:,i))/real(n,dp)
                sd=sqrt(sum((endog(:,i)-res%means(i))**2)/real(n-1,dp))
                if (sd<=1.0e-12_dp) then
                    res%message='A variable has zero sample variance'
                    return
                end if
                res%scales(i)=sd
            end do
            do i=1,p
                a(i,:)=0.0_dp
                block
                    integer :: j
                    do j=1,p
                        a(i,j)=sum((endog(:,i)-res%means(i))*(endog(:,j)-res%means(j))) / &
                            (real(n-1,dp)*res%scales(i)*res%scales(j))
                    end do
                end block
            end do
            res%nobs=n
        else
            p=size(corr,1)
            if (p<1 .or. size(corr,2)/=p) then
                res%message='corr must be square'
                return
            end if
            a=corr
            if (.not.all(ieee_is_finite(a))) then
                res%message='Correlation must be finite'
                return
            end if
            allocate(res%means(p),res%scales(p))
            res%means=0.0_dp
            res%scales=1.0_dp
        end if
        res%nvars=p
        res%nfactors=n_factor
        if (n_factor<1 .or. n_factor>p) then
            res%message='n_factor must be between 1 and number of columns'
            return
        end if
        if (any(abs(a-transpose(a))>1.0e-8_dp) .or. &
            any(abs(diagonal(a)-1.0_dp)>1.0e-7_dp)) then
            res%message='corr must be symmetric with a unit diagonal'
            return
        end if
        call eigen_symmetric(a,eigen,v,ok)
        if (.not.ok .or. minval(eigen)<1.0e-10_dp) then
            res%message='Correlation matrix must be positive definite'
            return
        end if
        res%corr=a
        use_smc=.true.
        if (present(smc)) use_smc=smc
        tolerance=1.0e-8_dp
        if (present(tol)) tolerance=tol
        if (tolerance<=0.0_dp) then
            res%message='Tolerance must be positive'
            return
        end if
        iter_cap=300
        if (kind=='ml') iter_cap=1500
        if (present(max_iter)) iter_cap=max_iter
        if (iter_cap<=0) then
            res%message='max_iter must be positive'
            return
        end if
        if (kind/='pa' .and. kind/='ml') then
            res%message='method must be pa or ml'
            return
        end if
        ! Principal-axis extraction also supplies a deterministic ML starting point.
        allocate(c(p),old(p),reduced(p,p))
        if (use_smc) then
            inv=matrix_inverse(a,ok)
            if (.not.ok) then
                res%message='Unable to calculate initial SMC'
                return
            end if
            do i=1,p
                c(i)=max(0.0_dp,1.0_dp-1.0_dp/inv(i,i))
            end do
        else
            c=1.0_dp
        end if
        allocate(l(p,n_factor))
        pa_cap=300
        if (kind=='pa') pa_cap=iter_cap
        do it=1,pa_cap
            reduced=a
            do i=1,p
                reduced(i,i)=c(i)
            end do
            call eigen_symmetric(reduced,eigen,v,ok)
            if (.not.ok .or. eigen(n_factor)<=0.0_dp) then
                res%message='Fewer positive reduced-correlation eigenvalues than factors'
                return
            end if
            do i=1,n_factor
                l(:,i)=v(:,i)*sqrt(eigen(i))
            end do
            old=c
            c=sum(l*l,dim=2)
            if (maxval(abs(c-old))<tolerance/sqrt(real(p,dp))) then
                if (kind=='pa') res%converged=.true.
                exit
            end if
        end do
        res%iterations=min(it,pa_cap)
        res%eigenvalues=eigen
        if (kind=='ml') then
            ! Start from the PA solution, then optimize the Gaussian likelihood.
            allocate(ps(p))
            ps=max(min_uniq,1.0_dp-sum(l*l,dim=2))
            call optimize_ml(a,l,ps,iter_cap,tolerance,res%objective,res%iterations,res%converged)
            ! IC3: diagonalize L' diag(1/psi) L without changing the fitted Sigma.
            call canonicalize_loadings(l,ps)
            res%communality=sum(l*l,dim=2)
            res%uniqueness=ps
        else
            res%uniqueness=1.0_dp-c
            res%communality=c
        end if
        res%loadings=l
        res%loadings_no_rot=l
        allocate(res%rotation_matrix(n_factor,n_factor),res%factor_corr(n_factor,n_factor))
        res%rotation_matrix=identity(n_factor)
        res%factor_corr=identity(n_factor)
        res%rotation='none'
        if (res%converged) then
            res%status=0
            res%message='Converged'
        else
            res%status=2
            res%message='Iteration limit reached; inspect the fitted solution'
        end if
    end function factor_fit

    function factor_fit_corr(corr,n_factor,method,smc,max_iter,tol) result(res)
        !! Equivalent to factor_fit(n_factor=n_factor,corr=corr,...).
        real(dp), intent(in) :: corr(:,:)              !! correlation matrix (p,p)
        integer, intent(in) :: n_factor               !! number of factors
        character(len=*), intent(in), optional :: method !! 'pa' or 'ml'
        logical, intent(in), optional :: smc          !! initial SMC selection
        integer, intent(in), optional :: max_iter     !! maximum iteration count
        real(dp), intent(in), optional :: tol          !! convergence threshold
        type(factor_results) :: res
        res=factor_fit(n_factor=n_factor,corr=corr,method=method,smc=smc,max_iter=max_iter,tol=tol)
    end function factor_fit_corr

    subroutine factor_rotate(self,method,success,promax_power,gamma,kappa,rotation_method,target,weights,max_iter,tol)
        !! Orthomax rotation (varimax/quartimax/biquartimax/equamax) or promax.
        class(factor_results), intent(inout) :: self  !! fitted factor model
        character(len=*), intent(in) :: method        !! rotation method
        logical, intent(out), optional :: success    !! false on invalid method or singular transformation
        real(dp), intent(in), optional :: promax_power !! promax target exponent, default 2
        real(dp), intent(in), optional :: gamma        !! oblimin parameter
        real(dp), intent(in), optional :: kappa        !! Crawford-Ferguson parameter
        character(len=*), intent(in), optional :: rotation_method !! orthogonal or oblique
        real(dp), intent(in), optional :: target(:,:)  !! (p,k) target loadings
        real(dp), intent(in), optional :: weights(:,:) !! (p,k) partial-target zero/one weights
        integer, intent(in), optional :: max_iter     !! GPA iteration cap
        real(dp), intent(in), optional :: tol          !! GPA projected-gradient tolerance
        type(factor_rotation_results) :: fr
        real(dp), allocatable :: base(:,:),rot(:,:),t(:,:),h(:,:),s(:,:),ti(:,:),d(:)
        real(dp) :: ortho_gamma,power
        logical :: ok
        integer :: k,i
        if (present(success)) success=.false.
        if (.not.allocated(self%loadings_no_rot)) return
        base=self%loadings_no_rot
        select case(trim(method))
        case('quartimin','biquartimin','oblimin','parsimax','parsimony', &
             'CF','cf','orthomax','target','partial_target')
            fr=rotate_factors(base,method,gamma=gamma,kappa=kappa, &
                 rotation_method=rotation_method,target=target,weights=weights, &
                 max_iter=max_iter,tol=tol)
            if (fr%status/=0) return
            self%rotation_matrix=fr%right_matrix
            self%factor_corr=fr%factor_corr
            self%loadings=fr%loadings
            self%rotation=trim(method)
            if (present(success)) success=.true.
            return
        end select
        rot=base
        k=size(base,2)
        t=identity(k)
        select case(trim(method))
        case('none')
            continue
        case('quartimax')
            ortho_gamma=0.0_dp
        case('biquartimax')
            ortho_gamma=0.5_dp
        case('varimax')
            ortho_gamma=1.0_dp
        case('equamax')
            ortho_gamma=1.0_dp/real(size(base,1),dp)   ! statsmodels orthomax convention
        case('promax')
            ortho_gamma=1.0_dp
        case default
            return
        end select
        if (trim(method)/='none') call orthomax_rotate(base,ortho_gamma,rot,t)
        if (trim(method)=='promax') then
            ! statsmodels default k=2. k>2 permits nontrivial oblique targets.
            power=2.0_dp
            if (present(promax_power)) power=promax_power
            if (power<=0.0_dp) return
            h=sign(1.0_dp,rot)*abs(rot)**(power-1.0_dp)
            s=matmul(transpose(base),base)
            s=matrix_inverse(s,ok)
            if (.not.ok) return
            s=matmul(s,matmul(transpose(base),h))
            ti=matrix_inverse(matmul(transpose(s),s),ok)
            if (.not.ok) return
            allocate(d(k))
            do i=1,k
                if (ti(i,i)<=0.0_dp) return
                d(i)=sqrt(ti(i,i))
                s(:,i)=s(:,i)*d(i)
            end do
            ti=matrix_inverse(s,ok)
            if (.not.ok) return
            t=transpose(ti)
        end if
        ti=matrix_inverse(t,ok)
        if (.not.ok) return
        self%rotation_matrix=t
        self%factor_corr=matmul(ti,transpose(ti))
        self%loadings=matmul(base,t)
        self%rotation=trim(method)
        if (present(success)) success=.true.
    end subroutine factor_rotate

    function factor_score_coefficients(self,method) result(coeff)
        !! Coefficient matrix S for standardized observations, score = z*S.
        class(factor_results), intent(in) :: self   !! fitted model with active rotated loadings
        character(len=*), intent(in), optional :: method !! 'bartlett' (default) or 'regression'
        real(dp), allocatable :: coeff(:,:)
        real(dp), allocatable :: winv(:,:),q(:,:),inv(:,:)
        character(len=16) :: kind
        integer :: p,k,i
        logical :: ok
        kind='bartlett'
        if (present(method)) kind=trim(method)
        if (.not.allocated(self%loadings)) return
        p=size(self%loadings,1); k=size(self%loadings,2)
        select case(kind)
        case('bartlett')
            allocate(winv(p,k))
            do i=1,p
                winv(i,:)=self%loadings(i,:)/max(self%uniqueness(i),min_uniq)
            end do
            q=matmul(transpose(self%loadings),winv)
            inv=matrix_inverse(q,ok)
            if (.not.ok) return
            coeff=matmul(winv,inv)
        case('regression','reg')
            inv=matrix_inverse(self%corr,ok)
            if (.not.ok) return
            coeff=matmul(inv,matmul(self%loadings,self%factor_corr))
        end select
    end function factor_score_coefficients

    function factor_scores_from_data(self,endog,method,standardized) result(scores)
        !! Scores for new observations; standardized=.true. accepts pre-scaled input.
        class(factor_results), intent(in) :: self     !! fitted result
        real(dp), intent(in) :: endog(:,:)            !! new observations (n,p)
        character(len=*), intent(in), optional :: method !! 'bartlett' or 'regression'
        logical, intent(in), optional :: standardized !! input already centered/scaled
        real(dp), allocatable :: scores(:,:),coeff(:,:),z(:,:)
        logical :: is_scaled
        integer :: j
        if (.not.allocated(self%loadings)) return
        if (size(endog,2)/=self%nvars) return
        coeff=self%score_coefficients(method)
        if (.not.allocated(coeff)) return
        is_scaled=.false.
        if (present(standardized)) is_scaled=standardized
        z=endog
        if (.not.is_scaled) then
            do j=1,self%nvars
                z(:,j)=(z(:,j)-self%means(j))/self%scales(j)
            end do
        end if
        scores=matmul(z,coeff)
    end function factor_scores_from_data

    function factor_implied_corr(self) result(reconstructed)
        !! Correlation implied by L*Phi*L' + diag(psi).
        class(factor_results), intent(in) :: self  !! fitted factor model
        real(dp), allocatable :: reconstructed(:,:)
        integer :: i
        if (.not.allocated(self%loadings)) return
        reconstructed=matmul(self%loadings,matmul(self%factor_corr,transpose(self%loadings)))
        do i=1,size(reconstructed,1)
            reconstructed(i,i)=reconstructed(i,i)+self%uniqueness(i)
        end do
    end function factor_implied_corr

    subroutine orthomax_rotate(a,gamma,rot,t)
        !! Jacobi pairwise planar rotations maximize the orthomax criterion.
        real(dp), intent(in) :: a(:,:)              !! unrotated loadings (p,k)
        real(dp), intent(in) :: gamma               !! orthomax gamma
        real(dp), allocatable, intent(out) :: rot(:,:) !! rotated loadings
        real(dp), allocatable, intent(out) :: t(:,:)   !! right orthogonal transform
        real(dp), allocatable :: u(:),v(:)
        real(dp) :: aa,bb,cc,theta,cosv,sinv,diff,old1,old2
        integer :: p,k,i,j,row,it
        p=size(a,1); k=size(a,2)
        rot=a; t=identity(k)
        allocate(u(p),v(p))
        do it=1,500
            diff=0.0_dp
            do i=1,k-1
                do j=i+1,k
                    u=rot(:,i)**2-rot(:,j)**2
                    v=2.0_dp*rot(:,i)*rot(:,j)
                    aa=sum(u*u)-gamma/real(p,dp)*sum(u)**2
                    bb=sum(v*v)-gamma/real(p,dp)*sum(v)**2
                    cc=sum(u*v)-gamma/real(p,dp)*sum(u)*sum(v)
                    theta=0.25_dp*atan2(2.0_dp*cc,aa-bb)
                    if (abs(theta)>0.25_dp*acos(-1.0_dp)) then
                        theta=theta-sign(0.5_dp*acos(-1.0_dp),theta)
                    end if
                    if (abs(theta)<1.0e-12_dp) cycle
                    cosv=cos(theta); sinv=sin(theta)
                    do row=1,p
                        old1=rot(row,i); old2=rot(row,j)
                        rot(row,i)=cosv*old1+sinv*old2
                        rot(row,j)=-sinv*old1+cosv*old2
                    end do
                    do row=1,k
                        old1=t(row,i); old2=t(row,j)
                        t(row,i)=cosv*old1+sinv*old2
                        t(row,j)=-sinv*old1+cosv*old2
                    end do
                    diff=max(diff,abs(theta))
                end do
            end do
            if (diff<1.0e-9_dp) exit
        end do
    end subroutine orthomax_rotate

    subroutine optimize_ml(corr,load,uniq,max_iter,tol,objective,iterations,converged)
        !! BFGS on loadings and log uniquenesses, with Armijo line search.
        real(dp), intent(in) :: corr(:,:)         !! correlation matrix (p,p)
        real(dp), intent(inout) :: load(:,:)      !! starting/fitted loadings (p,k)
        real(dp), intent(inout) :: uniq(:)        !! starting/fitted uniquenesses (p)
        integer, intent(in) :: max_iter          !! BFGS iteration cap
        real(dp), intent(in) :: tol              !! gradient tolerance
        real(dp), intent(out) :: objective       !! final Gaussian objective
        integer, intent(out) :: iterations       !! steps taken
        logical, intent(out) :: converged       !! termination status
        real(dp), allocatable :: par(:),g(:),trial(:),gt(:),h(:,:),d(:),s(:),y(:),hy(:),v(:,:)
        real(dp) :: f,ft,alpha,gd,ys,yn,stepnorm
        integer :: p,k,np,it,i,j,ls
        logical :: ok
        p=size(corr,1); k=size(load,2); np=p*(k+1)
        allocate(par(np),trial(np),g(np),gt(np),h(np,np),d(np),s(np),y(np),hy(np),v(np,np))
        par(1:p)=log(max(uniq,min_uniq))
        do j=1,k
            par(p+(j-1)*p+1:p+j*p)=load(:,j)
        end do
        h=identity(np)
        call ml_objective(corr,par,k,f,g,ok)
        converged=.false.; iterations=0
        do it=1,max_iter
            if (maxval(abs(g))<tol) then
                converged=.true.
                exit
            end if
            d=-matmul(h,g)
            gd=dot_product(g,d)
            if (gd>=-1.0e-13_dp) then
                h=identity(np)
                d=-g
                gd=-dot_product(g,g)
            end if
            alpha=1.0_dp
            ok=.false.
            do ls=1,50
                trial=par+alpha*d
                if (minval(trial(1:p))<log(min_uniq) .or. maxval(trial(1:p))>log(50.0_dp)) then
                    alpha=0.5_dp*alpha
                    cycle
                end if
                call ml_objective(corr,trial,k,ft,gt,ok)
                if (ok) then
                    if (ft<=f+1.0e-4_dp*alpha*gd) exit
                end if
                alpha=0.5_dp*alpha
            end do
            if (.not.ok .or. ls>50) exit
            s=trial-par
            y=gt-g
            ys=dot_product(y,s)
            if (ys>1.0e-12_dp*sqrt(dot_product(y,y)*dot_product(s,s))) then
                ! Standard inverse-BFGS rank-two update.
                hy=matmul(h,y)
                yn=dot_product(y,hy)
                do j=1,np
                    do i=1,np
                        h(i,j)=h(i,j)+(1.0_dp+yn/ys)*s(i)*s(j)/ys-&
                            (hy(i)*s(j)+s(i)*hy(j))/ys
                    end do
                end do
            else
                h=identity(np)
            end if
            par=trial; g=gt; f=ft
            iterations=it
            stepnorm=maxval(abs(s))
            if (stepnorm<tol .and. maxval(abs(g))<sqrt(tol)) then
                converged=.true.
                exit
            end if
        end do
        uniq=exp(par(1:p))
        do j=1,k
            load(:,j)=par(p+(j-1)*p+1:p+j*p)
        end do
        objective=f
    end subroutine optimize_ml

    subroutine ml_objective(corr,par,k,value,grad,ok)
        !! Analytic gradient of (logdet Sigma + tr(Sigma^-1 R))/(2*p).
        real(dp), intent(in) :: corr(:,:)          !! sample correlation matrix (p,p)
        real(dp), intent(in) :: par(:)            !! [log uniq(p), load(:,1), ...]
        integer, intent(in) :: k                  !! number of factors
        real(dp), intent(out) :: value            !! objective
        real(dp), intent(out) :: grad(:)          !! objective gradient with packed convention
        logical, intent(out) :: ok                !! covariance positive definite
        real(dp), allocatable :: load(:,:),uniq(:),sigma(:,:),inv(:,:),gmat(:,:)
        real(dp) :: logdet
        integer :: p,i,j
        p=size(corr,1)
        allocate(load(p,k),uniq(p),sigma(p,p))
        uniq=exp(par(1:p))
        do j=1,k
            load(:,j)=par(p+(j-1)*p+1:p+j*p)
        end do
        sigma=matmul(load,transpose(load))
        do i=1,p
            sigma(i,i)=sigma(i,i)+uniq(i)
        end do
        call pd_inverse(sigma,inv,logdet,ok)
        if (.not.ok) then
            value=huge(1.0_dp)
            grad=0.0_dp
            return
        end if
        value=0.5_dp*(logdet+sum(inv*transpose(corr)))/real(p,dp)
        gmat=inv-matmul(inv,matmul(corr,inv))
        do i=1,p
            grad(i)=0.5_dp/real(p,dp)*uniq(i)*gmat(i,i)
        end do
        gmat=matmul(gmat,load)/real(p,dp)
        do j=1,k
            grad(p+(j-1)*p+1:p+j*p)=gmat(:,j)
        end do
    end subroutine ml_objective

    subroutine canonicalize_loadings(load,uniq)
        !! Rotate to an IC3-like orientation with diagonal L' U^-1 L.
        real(dp), intent(inout) :: load(:,:)     !! factor loadings (p,k)
        real(dp), intent(in) :: uniq(:)          !! uniquenesses (p)
        real(dp), allocatable :: a(:,:),ev(:),v(:,:)
        integer :: i
        logical :: ok
        a=load
        do i=1,size(uniq)
            a(i,:)=a(i,:)/uniq(i)
        end do
        a=matmul(transpose(load),a)
        call eigen_symmetric(a,ev,v,ok)
        if (ok) load=matmul(load,v)
    end subroutine canonicalize_loadings

    subroutine pd_inverse(a,inv,logdet,ok)
        !! Cholesky-based inverse and log determinant of positive definite A.
        real(dp), intent(in) :: a(:,:)                  !! square positive definite matrix
        real(dp), allocatable, intent(out) :: inv(:,:)  !! inverse
        real(dp), intent(out) :: logdet                 !! logarithm of determinant
        logical, intent(out) :: ok                      !! Cholesky factorization success
        real(dp), allocatable :: l(:,:),linv(:,:)
        real(dp) :: val
        integer :: n,i,j
        n=size(a,1)
        allocate(l(n,n),linv(n,n),inv(n,n))
        l=0.0_dp; linv=0.0_dp; inv=0.0_dp
        logdet=0.0_dp; ok=.false.
        do i=1,n
            do j=1,i
                val=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i==j) then
                    if (val<=1.0e-13_dp) return
                    l(i,i)=sqrt(val)
                    logdet=logdet+2.0_dp*log(l(i,i))
                else
                    l(i,j)=val/l(j,j)
                end if
            end do
        end do
        do j=1,n
            do i=j,n
                if (i==j) then
                    linv(i,j)=1.0_dp/l(i,i)
                else
                    linv(i,j)=-dot_product(l(i,j:i-1),linv(j:i-1,j))/l(i,i)
                end if
            end do
        end do
        inv=matmul(transpose(linv),linv)
        ok=.true.
    end subroutine pd_inverse

    function matrix_inverse(a,ok) result(inv)
        !! Gauss-Jordan inverse with partial pivoting for small matrices.
        real(dp), intent(in) :: a(:,:)             !! square nonsingular matrix
        logical, intent(out) :: ok                 !! success
        real(dp), allocatable :: inv(:,:),temp(:,:),row(:)
        integer :: n,i,k,imax
        real(dp) :: fac,scale
        n=size(a,1)
        allocate(inv(n,n))
        inv=identity(n); ok=.false.
        if (size(a,2)/=n) return
        temp=a
        allocate(row(n))
        scale=max(1.0_dp,maxval(abs(a)))
        do k=1,n
            imax=maxloc(abs(temp(k:n,k)),dim=1)+k-1
            if (abs(temp(imax,k))<=1.0e-13_dp*scale) return
            if (imax/=k) then
                row=temp(k,:); temp(k,:)=temp(imax,:); temp(imax,:)=row
                row=inv(k,:); inv(k,:)=inv(imax,:); inv(imax,:)=row
            end if
            fac=temp(k,k)
            temp(k,:)=temp(k,:)/fac
            inv(k,:)=inv(k,:)/fac
            do i=1,n
                if (i==k) cycle
                fac=temp(i,k)
                temp(i,:)=temp(i,:)-fac*temp(k,:)
                inv(i,:)=inv(i,:)-fac*inv(k,:)
            end do
        end do
        ok=.true.
    end function matrix_inverse

    pure function identity(n) result(a)
        integer, intent(in) :: n          !! dimension
        real(dp) :: a(n,n)
        integer :: i
        a=0.0_dp
        do i=1,n
            a(i,i)=1.0_dp
        end do
    end function identity

    pure function diagonal(a) result(v)
        real(dp), intent(in) :: a(:,:)  !! square matrix
        real(dp) :: v(size(a,1))
        integer :: i
        do i=1,size(a,1)
            v(i)=a(i,i)
        end do
    end function diagonal

    subroutine eigen_symmetric(a,eval,evec,ok)
        !! Jacobi diagonalization, descending eigenvalues and orthogonal eigenvectors.
        real(dp), intent(in) :: a(:,:)                !! symmetric matrix (p,p)
        real(dp), allocatable, intent(out) :: eval(:) !! descending eigenvalues
        real(dp), allocatable, intent(out) :: evec(:,:) !! matching columns
        logical, intent(out) :: ok                    !! convergence flag
        real(dp), allocatable :: b(:,:),tmpv(:)
        real(dp) :: off,app,aqq,apq,tau,t,c,s,z,ev
        integer :: n,i,j,k,p,q,it,ix
        n=size(a,1)
        allocate(eval(n),evec(n,n),tmpv(n))
        b=a
        evec=identity(n)
        ok=.false.
        if (n==1) then
            eval(1)=a(1,1)
            ok=.true.
            return
        end if
        do it=1,100*n*n
            off=0.0_dp; p=1; q=2
            do j=2,n
                do i=1,j-1
                    if (abs(b(i,j))>off) then
                        off=abs(b(i,j)); p=i; q=j
                    end if
                end do
            end do
            if (off<=1.0e-13_dp*max(1.0_dp,maxval(abs(b)))) then
                ok=.true.
                exit
            end if
            app=b(p,p); aqq=b(q,q); apq=b(p,q)
            tau=(aqq-app)/(2.0_dp*apq)
            t=sign(1.0_dp,tau)/(abs(tau)+sqrt(1.0_dp+tau*tau))
            c=1.0_dp/sqrt(1.0_dp+t*t); s=t*c
            b(p,p)=app-t*apq; b(q,q)=aqq+t*apq
            b(p,q)=0.0_dp; b(q,p)=0.0_dp
            do k=1,n
                if (k/=p .and. k/=q) then
                    z=b(k,p); b(k,p)=c*z-s*b(k,q); b(k,q)=s*z+c*b(k,q)
                    b(p,k)=b(k,p); b(q,k)=b(k,q)
                end if
                z=evec(k,p)
                evec(k,p)=c*z-s*evec(k,q)
                evec(k,q)=s*z+c*evec(k,q)
            end do
        end do
        do i=1,n
            eval(i)=b(i,i)
        end do
        do i=1,n-1
            ix=maxloc(eval(i:n),dim=1)+i-1
            if (ix/=i) then
                ev=eval(i); eval(i)=eval(ix); eval(ix)=ev
                tmpv=evec(:,i); evec(:,i)=evec(:,ix); evec(:,ix)=tmpv
            end if
        end do
        do i=1,n
            ix=maxloc(abs(evec(:,i)),dim=1)
            if (evec(ix,i)<0.0_dp) evec(:,i)=-evec(:,i)
        end do
    end subroutine eigen_symmetric
end module statsmodels_factor
