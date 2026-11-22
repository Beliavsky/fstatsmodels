! SPDX-License-Identifier: MIT
! Fixed-design equicorrelated regression knockoffs and FDR estimation.
! Independent Fortran implementation of Barber-Candes knockoff statistics,
! corresponding to statsmodels.stats._knockoff and knockoff_regeffects.
module statsmodels_knockoff
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_positive_inf
    implicit none
    private
    integer, parameter :: dp=real64
    public :: knockoff_design_results, regression_fdr_results
    public :: knockoff_equi_design, regression_fdr_fit, regression_fdr_from_stats
    public :: knockoff_effect_results, knockoff_forward_effects, knockoff_elasticnet_effects

    type :: knockoff_design_results
        real(dp), allocatable :: exog1(:,:)     !! Original predictors, unit column norms (n,p)
        real(dp), allocatable :: exog2(:,:)     !! Knockoff predictors, same shape (n,p)
        real(dp), allocatable :: s(:)           !! Diagonal knockoff parameters (p)
        integer :: status = 1                  !! 0 success; 1 invalid; 2 rank deficient; 3 numerical
        character(len=160) :: message = 'Not fitted'
    end type knockoff_design_results

    type :: knockoff_effect_results
        real(dp), allocatable :: stats(:)        !! Signed feature effects (p)
        real(dp), allocatable :: coefficients(:) !! Fitted regression coefficients (2p), if applicable
        integer, allocatable :: entry_order(:)   !! 1-based forward-selection variable order (2p)
        integer :: iterations = 0               !! Regularized coordinate-descent sweeps
        logical :: converged = .false.          !! True if fitting tolerance was reached
        integer :: status = 1                   !! 0 success; 1 invalid; 3 numerical; 4 iteration limit
        character(len=160) :: message = 'Not fitted'
    end type knockoff_effect_results

    type :: regression_fdr_results
        real(dp), allocatable :: stats(:)       !! Antisymmetric feature statistics W (p)
        real(dp), allocatable :: fdr(:)         !! Knockoff FDR estimates (p)
        real(dp), allocatable :: fdr_plus(:)    !! Knockoff+ FDR estimates (p)
        real(dp), allocatable :: exog1(:,:)     !! Standardized input X
        real(dp), allocatable :: exog2(:,:)     !! Equicorrelated fixed-design knockoff Xtilde
        real(dp), allocatable :: s(:)           !! s parameters
        real(dp), allocatable :: coefficients(:)!! Regression coefficients, if fitted (2p)
        integer, allocatable :: entry_order(:)  !! 1-based forward selection order (2p)
        integer :: iterations = 0               !! Regularized regression iterations
        logical :: converged = .true.          !! False if a regression fit hit iteration limit
        integer :: status = 1                  !! 0 success; nonzero failure
        character(len=160) :: message = 'Not fitted'
    contains
        procedure :: threshold => knockoff_threshold
        procedure :: selected => knockoff_selected
        procedure :: statsmodels_threshold => legacy_threshold
    end type regression_fdr_results

contains

    function knockoff_equi_design(exog, seed, noise) result(out)
        !! Construct fixed-design equicorrelated knockoffs. Requires n >= 2p.
        !! Columns of the input are scaled to norm one, not mean centered.
        real(dp), intent(in) :: exog(:,:)     !! Original design, observations by predictors
        integer, intent(in), optional :: seed !! Deterministic local random seed; default 104729
        real(dp), intent(in), optional :: noise(:,:) !! Optional n-by-p orthogonalization seeds
        type(knockoff_design_results) :: out
        integer :: n,p,i,j,h,k
        real(dp) :: s0, normx, scale, w
        real(dp), allocatable :: x(:,:), sigma(:,:), ev(:),vec(:,:), invsig(:,:)
        real(dp), allocatable :: a(:,:),ae(:),av(:,:),sqrt_a(:,:),q(:,:),u(:,:),v(:),raw(:,:)
        logical :: ok
        n=size(exog,1)
        p=size(exog,2)
        if (p<1 .or. n<2*p .or. .not.all(ieee_is_finite(exog))) then
            out%message='Require finite n-by-p design with p>=1 and n>=2*p'
            return
        end if
        if (present(noise)) then
            if (size(noise,1)/=n .or. size(noise,2)/=p) then
                out%message='Noise dimensions must match the design'
                return
            end if
            if (.not.all(ieee_is_finite(noise))) then
                out%message='Noise must be finite'
                return
            end if
        end if
        allocate(x(n,p),sigma(p,p),q(n,p),u(n,p),v(n),raw(n,p))
        do j=1,p
            normx=sqrt(sum(exog(:,j)**2))
            if (normx<=tiny(1.0_dp) .or. .not.ieee_is_finite(normx)) then
                out%message='Design contains a zero or invalid column'
                return
            end if
            x(:,j)=exog(:,j)/normx
        end do
        sigma=matmul(transpose(x),x)
        call symmetric_eigen(sigma,ev,vec,ok)
        if (.not.ok) then
            out%status=3
            out%message='Eigen decomposition of the Gram matrix failed'
            return
        end if
        if (minval(ev)<=1.0e-10_dp*maxval(ev)) then
            out%status=2
            out%message='Predictors must have full column rank'
            return
        end if
        allocate(invsig(p,p),a(p,p),sqrt_a(p,p))
        invsig=0.0_dp
        do j=1,p
            do i=1,p
                invsig(:,i)=invsig(:,i)+vec(:,j)*(vec(i,j)/ev(j))
            end do
        end do
        s0=min(2.0_dp*ev(p),1.0_dp)
        a=-s0*s0*invsig
        do i=1,p
            a(i,i)=a(i,i)+2.0_dp*s0
        end do
        call symmetric_eigen(a,ae,av,ok)
        if (.not.ok) then
            out%status=3
            out%message='Eigen decomposition of knockoff residual covariance failed'
            return
        end if
        scale=max(1.0_dp,maxval(abs(a)))
        if (minval(ae)<-1.0e-9_dp*scale) then
            out%status=3
            out%message='Knockoff residual covariance is not positive semidefinite'
            return
        end if
        sqrt_a=0.0_dp
        do j=1,p
            do i=1,p
                sqrt_a(:,i)=sqrt_a(:,i)+av(:,j)*(sqrt(max(0.0_dp,ae(j)))*av(i,j))
            end do
        end do
        ! Orthonormalize X, then project random columns onto its orthogonal complement.
        q=x
        do j=1,p
            do h=1,2
                do k=1,j-1
                    q(:,j)=q(:,j)-dot_product(q(:,k),q(:,j))*q(:,k)
                end do
            end do
            normx=sqrt(sum(q(:,j)**2))
            if (normx<=1.0e-10_dp) then
                out%status=2
                out%message='Design QR factorization is rank deficient'
                return
            end if
            q(:,j)=q(:,j)/normx
        end do
        if (present(noise)) then
            raw=noise
        else
            call seeded_normal(n,p,raw,seed)
        end if
        u=0.0_dp
        do j=1,p
            v=raw(:,j)
            do h=1,2
                do k=1,p
                    v=v-dot_product(q(:,k),v)*q(:,k)
                end do
                do k=1,j-1
                    v=v-dot_product(u(:,k),v)*u(:,k)
                end do
            end do
            w=sqrt(sum(v**2))
            if (w<=1.0e-10_dp) then
                out%status=3
                out%message='Orthogonal complement generation failed; change noise/seed'
                return
            end if
            u(:,j)=v/w
        end do
        out%exog1=x
        out%exog2=x-s0*matmul(x,invsig)+matmul(u,sqrt_a)
        out%s=spread(s0,1,p)
        out%status=0
        out%message='OK'
    end function knockoff_equi_design

    function regression_fdr_fit(endog, exog, effect, seed, noise, alpha, l1_wt, &
                                maxiter, tol, alpha_vector) result(out)
        !! Fixed-design regression knockoff analysis. 'forward' uses marginal
        !! residual projection; 'forward_pursuit' uses the statsmodels sequential
        !! Gram-Schmidt update. 'lasso', 'elastic_net', and 'ridge' use the
        !! OLS.fit_regularized penalty scale: 0.5*RSS/n + alpha*penalty(beta).
        real(dp), intent(in) :: endog(:)              !! Continuous response (n)
        real(dp), intent(in) :: exog(:,:)             !! Predictor design (n,p)
        character(len=*), intent(in), optional :: effect !! correlation, ols, forward, forward_pursuit, lasso, elastic_net, ridge
        integer, intent(in), optional :: seed        !! Local deterministic generator seed
        real(dp), intent(in), optional :: noise(:,:) !! n-by-p design noise
        real(dp), intent(in), optional :: alpha      !! Nonnegative scalar penalty weight; default zero
        real(dp), intent(in), optional :: l1_wt      !! L1 fraction for elastic_net; default 1
        integer, intent(in), optional :: maxiter     !! Maximum coordinate sweeps; default 5000
        real(dp), intent(in), optional :: tol        !! Maximum coordinate change tolerance; default 1e-10
        real(dp), intent(in), optional :: alpha_vector(:) !! Optional per-coefficient penalties (2p)
        type(regression_fdr_results) :: out
        type(knockoff_design_results) :: d
        type(knockoff_effect_results) :: eff
        character(len=:), allocatable :: method
        real(dp), allocatable :: y(:),z(:,:),coeff(:)
        real(dp) :: l1_fraction
        logical :: ok
        integer :: j,p,n
        n=size(exog,1)
        p=size(exog,2)
        if (size(endog)/=n .or. .not.all(ieee_is_finite(endog))) then
            out%message='Response must be a finite vector matching the design rows'
            return
        end if
        method='correlation'
        if (present(effect)) method=trim(adjustl(effect))
        select case(method)
        case('correlation','ols','forward','forward_pursuit','lasso','elastic_net','ridge')
        case default
            out%message='Effects: correlation, ols, forward, forward_pursuit, lasso, elastic_net, ridge'
            return
        end select
        if (method/='lasso' .and. method/='elastic_net' .and. method/='ridge') then
            if (present(alpha) .or. present(l1_wt) .or. present(alpha_vector)) then
                out%message='Regularization arguments require lasso, elastic_net, or ridge effects'
                return
            end if
        end if
        d=knockoff_equi_design(exog,seed,noise)
        if (d%status/=0) then
            out%status=d%status
            out%message=d%message
            return
        end if
        y=endog-sum(endog)/real(n,dp)
        select case (method)
        case('correlation')
            allocate(out%stats(p))
            do j=1,p
                out%stats(j)=abs(dot_product(d%exog1(:,j),y)) &
                    -abs(dot_product(d%exog2(:,j),y))
            end do
        case('ols')
            allocate(z(n,2*p))
            z(:,:p)=d%exog1
            z(:,p+1:)=d%exog2
            call ls_pseudoinverse(z,y,coeff,ok)
            if (.not.ok) then
                out%status=3
                out%message='OLS effect regression failed'
                return
            end if
            out%coefficients=coeff
            out%stats=abs(coeff(:p))-abs(coeff(p+1:))
        case('forward','forward_pursuit')
            eff=knockoff_forward_effects(y,d%exog1,d%exog2,method=='forward_pursuit')
            if (eff%status/=0) then
                out%status=eff%status
                out%message=eff%message
                return
            end if
            out%stats=eff%stats
            out%entry_order=eff%entry_order
        case('lasso','elastic_net','ridge')
            l1_fraction=1.0_dp
            if (method=='ridge') l1_fraction=0.0_dp
            if (present(l1_wt)) then
                l1_fraction=l1_wt
                if ((method=='lasso' .and. l1_fraction<1.0_dp) .or. &
                    (method=='ridge' .and. l1_fraction>0.0_dp)) then
                    out%message='lasso requires l1_wt=1; ridge requires l1_wt=0'
                    return
                end if
            end if
            eff=knockoff_elasticnet_effects(y,d%exog1,d%exog2, &
                       alpha=alpha,l1_wt=l1_fraction,maxiter=maxiter,tol=tol,alpha_vector=alpha_vector)
            if (eff%status/=0 .and. eff%status/=4) then
                out%status=eff%status
                out%message=eff%message
                return
            end if
            out%stats=eff%stats
            out%coefficients=eff%coefficients
            out%iterations=eff%iterations
            out%converged=eff%converged
            if (eff%status==4) then
                out%status=4
                out%message=eff%message
            end if
        end select
        call calculate_fdr(out%stats,out%fdr,out%fdr_plus)
        out%exog1=d%exog1
        out%exog2=d%exog2
        out%s=d%s
        if (out%status/=4) then
            out%status=0
            out%message='OK'
        end if
    end function regression_fdr_fit

    function knockoff_forward_effects(y,x1,x2,pursuit) result(out)
        !! Reproduce statsmodels ForwardEffects based on selection ranks.
        !! The selected column's sequential projection is unnormalized,
        !! matching statsmodels 0.14.6 including its basis-pursuit convention.
        real(dp), intent(in) :: y(:)        !! Centered or uncentered response (n)
        real(dp), intent(in) :: x1(:,:)     !! Original normalized design (n,p)
        real(dp), intent(in) :: x2(:,:)     !! Knockoff normalized design (n,p)
        logical, intent(in), optional :: pursuit !! Full sequential Gram-Schmidt update; default false
        type(knockoff_effect_results) :: out
        real(dp), allocatable :: work(:,:),r(:),z(:),xcol(:)
        integer, allocatable :: unselected(:),past(:)
        integer :: n,p,k,j,selected,l,ibest
        real(dp) :: best,score
        logical :: full
        n=size(y)
        p=size(x1,2)
        if (p<1 .or. n<1 .or. size(x1,1)/=n .or. size(x2,1)/=n .or. size(x2,2)/=p) then
            out%message='Forward effects require matching n-by-p designs and n responses'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x1)) .or. &
            .not.all(ieee_is_finite(x2))) then
            out%message='Forward effects require finite input'
            return
        end if
        full=.false.
        if (present(pursuit)) full=pursuit
        allocate(work(n,2*p),r(n),z(2*p),unselected(2*p),past(2*p), &
                 out%entry_order(2*p),out%stats(p),xcol(n))
        work(:,:p)=x1
        work(:,p+1:)=x2
        r=y-sum(y)/real(n,dp)
        do j=1,2*p
            unselected(j)=j
        end do
        do k=1,2*p
            best=-1.0_dp
            ibest=0
            do j=1,2*p-k+1
                score=abs(dot_product(r,work(:,unselected(j))))
                ! First maximum wins, as in numpy.argmax.
                if (score>best) then
                    best=score
                    ibest=j
                end if
            end do
            selected=unselected(ibest)
            out%entry_order(k)=selected
            z(selected)=real(2*p-k,dp)
            if (ibest<2*p-k+1) unselected(ibest:2*p-k)=unselected(ibest+1:2*p-k+1)
            if (full) then
                do l=1,k-1
                    j=past(l)
                    work(:,selected)=work(:,selected) &
                        -dot_product(work(:,selected),work(:,j))*work(:,j)
                end do
                past(k)=selected
            end if
            xcol=work(:,selected)
            r=r-dot_product(r,xcol)*xcol
        end do
        do j=1,p
            if (z(j)>z(p+j)) then
                out%stats(j)=z(j)
            else if (z(j)<z(p+j)) then
                out%stats(j)=-z(p+j)
            else
                out%stats(j)=0.0_dp
            end if
        end do
        out%status=0
        out%converged=.true.
        out%message='OK'
    end function knockoff_forward_effects

    function knockoff_elasticnet_effects(y,x1,x2,alpha,l1_wt,maxiter,tol,alpha_vector) result(out)
        !! Regression knockoff statistics from OLS elastic-net coefficients.
        !! Objective: ||y-Xb||^2/(2*n) + sum_j alpha_j *
        !!            (l1_wt*abs(b_j) + 0.5*(1-l1_wt)*b_j**2).
        !! alpha_vector, when supplied, replaces scalar alpha.
        real(dp), intent(in) :: y(:)            !! Continuous response (n)
        real(dp), intent(in) :: x1(:,:)         !! Original design (n,p)
        real(dp), intent(in) :: x2(:,:)         !! Knockoff design (n,p)
        real(dp), intent(in), optional :: alpha !! Scalar penalty, default zero
        real(dp), intent(in), optional :: l1_wt !! L1 fraction in [0,1], default one
        integer, intent(in), optional :: maxiter !! Maximum coordinate sweeps, default 5000
        real(dp), intent(in), optional :: tol   !! Absolute coefficient convergence tolerance
        real(dp), intent(in), optional :: alpha_vector(:) !! Per-coefficient penalties (2p)
        type(knockoff_effect_results) :: out
        real(dp), allocatable :: x(:,:),r(:),b(:),avec(:), augmented(:,:),rhs(:)
        real(dp) :: l1,lambda,atol,previous,rho,denom,newb,delta,xtx
        integer :: n,p,m,iterations,j,it
        logical :: ok
        n=size(y)
        p=size(x1,2)
        m=2*p
        if (p<1 .or. n<1 .or. size(x1,1)/=n .or. size(x2,1)/=n .or. size(x2,2)/=p) then
            out%message='Elastic-net effects require matching n-by-p designs and n responses'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x1)) .or. &
            .not.all(ieee_is_finite(x2))) then
            out%message='Elastic-net effects require finite input'
            return
        end if
        l1=1.0_dp
        if (present(l1_wt)) l1=l1_wt
        atol=1.0e-10_dp
        if (present(tol)) atol=tol
        iterations=5000
        if (present(maxiter)) iterations=maxiter
        lambda=0.0_dp
        if (present(alpha)) lambda=alpha
        if (.not.ieee_is_finite(l1) .or. l1<0.0_dp .or. l1>1.0_dp .or. &
            .not.ieee_is_finite(atol) .or. atol<=0.0_dp .or. iterations<1 .or. &
            .not.ieee_is_finite(lambda) .or. lambda<0.0_dp) then
            out%message='Require l1_wt in [0,1], finite penalties >=0, tol>0, maxiter>=1'
            return
        end if
        if (present(alpha_vector) .and. present(alpha)) then
            out%message='Specify either scalar alpha or alpha_vector, not both'
            return
        end if
        allocate(x(n,m),r(n),b(m),avec(m),out%stats(p))
        x(:,:p)=x1
        x(:,p+1:)=x2
        r=y-sum(y)/real(n,dp)
        if (present(alpha_vector)) then
            if (size(alpha_vector)/=m) then
                out%message='alpha_vector must have 2*p entries'
                return
            end if
            if (.not.all(ieee_is_finite(alpha_vector))) then
                out%message='alpha_vector must be finite'
                return
            end if
            if (any(alpha_vector<0.0_dp)) then
                out%message='alpha_vector must be nonnegative'
                return
            end if
            avec=alpha_vector
        else
            avec=lambda
        end if
        out%converged=.true.
        if (maxval(avec)<=0.0_dp) then
            call ls_pseudoinverse(x,r,out%coefficients,ok)
            out%iterations=0
            out%converged=ok
        else if (l1<=0.0_dp) then
            ! Ridge fit by augmented least squares; avoids the potentially
            ! slow coordinate sweeps and handles coefficient-wise penalties.
            allocate(augmented(n+m,m),rhs(n+m))
            augmented=0.0_dp
            augmented(:n,:)=x
            do j=1,m
                augmented(n+j,j)=sqrt(real(n,dp)*avec(j))
            end do
            rhs=0.0_dp
            rhs(:n)=r
            call ls_pseudoinverse(augmented,rhs,out%coefficients,ok)
            out%iterations=0
            out%converged=ok
        else
            b=0.0_dp
            do it=1,iterations
                delta=0.0_dp
                do j=1,m
                    previous=b(j)
                    r=r+x(:,j)*previous
                    rho=dot_product(x(:,j),r)/real(n,dp)
                    xtx=dot_product(x(:,j),x(:,j))/real(n,dp)
                    denom=xtx+avec(j)*(1.0_dp-l1)
                    if (denom<=tiny(1.0_dp)) then
                        out%message='Zero curvature in elastic-net regression'
                        out%status=3
                        return
                    end if
                    newb=sign(max(abs(rho)-avec(j)*l1,0.0_dp),rho)/denom
                    b(j)=newb
                    r=r-x(:,j)*newb
                    delta=max(delta,abs(newb-previous))
                end do
                if (.not.ieee_is_finite(delta) .or. .not.all(ieee_is_finite(b))) then
                    out%message='Nonfinite elastic-net coefficients'
                    out%status=3
                    return
                end if
                if (delta<=atol) exit
            end do
            out%iterations=min(it,iterations)
            out%converged=(delta<=atol)
            where(abs(b)<1.0e-10_dp) b=0.0_dp
            out%coefficients=b
            ok=out%converged
        end if
        if (.not.allocated(out%coefficients)) then
            out%message='Elastic-net solver failed'
            out%status=3
            return
        end if
        if (.not.all(ieee_is_finite(out%coefficients))) then
            out%message='Nonfinite regression coefficients'
            out%status=3
            return
        end if
        out%stats=abs(out%coefficients(:p))-abs(out%coefficients(p+1:))
        if (.not.out%converged) then
            out%status=4
            out%message='Regularized regression reached iteration limit'
        else
            out%status=0
            out%message='OK'
        end if
    end function knockoff_elasticnet_effects

    function regression_fdr_from_stats(stats) result(out)
        !! Construct FDR estimates from precomputed antisymmetric W statistics.
        real(dp), intent(in) :: stats(:) !! Signed feature importances (p)
        type(regression_fdr_results) :: out
        if (size(stats)==0 .or. .not.all(ieee_is_finite(stats))) then
            out%message='Require at least one finite feature statistic'
            return
        end if
        out%stats=stats
        call calculate_fdr(stats,out%fdr,out%fdr_plus)
        out%status=0
        out%message='OK'
    end function regression_fdr_from_stats

    subroutine calculate_fdr(stats,fdr,fdrp)
        real(dp), intent(in) :: stats(:)                  !! W values (p)
        real(dp), allocatable, intent(out) :: fdr(:)      !! Knockoff estimate (p)
        real(dp), allocatable, intent(out) :: fdrp(:)     !! Knockoff+ estimate (p)
        integer :: p,j,nn,dd
        p=size(stats)
        allocate(fdr(p),fdrp(p))
        do j=1,p
            nn=count(stats<=-stats(j))
            dd=max(1,count(stats>=stats(j)))
            fdr(j)=real(nn,dp)/real(dd,dp)
            fdrp(j)=real(1+nn,dp)/real(dd,dp)
        end do
    end subroutine calculate_fdr

    real(dp) function knockoff_threshold(this,target_fdr,plus) result(t)
        !! Minimum POSITIVE observed |W| attaining target estimated FDR.
        !! plus=.true. (default) yields the knockoff+ FDR-controlling rule.
        class(regression_fdr_results), intent(in) :: this !! Fitted knockoff results
        real(dp), intent(in) :: target_fdr                 !! Desired FDR level 0..1
        logical, intent(in), optional :: plus              !! Use FDR+ rather than modified FDR
        integer :: j
        logical :: use_plus
        real(dp) :: candidate,ratio
        t=ieee_value(0.0_dp,ieee_positive_inf)
        if (this%status/=0 .or. .not.allocated(this%stats)) return
        if (.not.ieee_is_finite(target_fdr)) return
        if (target_fdr<0.0_dp .or. target_fdr>1.0_dp) return
        use_plus=.true.
        if (present(plus)) use_plus=plus
        do j=1,size(this%stats)
            candidate=this%stats(j)
            if (candidate<=0.0_dp .or. candidate>=t) cycle
            ratio=real(count(this%stats<=-candidate),dp)
            if (use_plus) ratio=ratio+1.0_dp
            ratio=ratio/real(count(this%stats>=candidate),dp)
            if (ratio<=target_fdr) t=candidate
        end do
    end function knockoff_threshold

    function knockoff_selected(this,target_fdr,plus) result(sel)
        class(regression_fdr_results), intent(in) :: this !! Fitted results
        real(dp), intent(in) :: target_fdr                 !! Target FDR 0..1
        logical, intent(in), optional :: plus              !! Knockoff+ (default)
        logical, allocatable :: sel(:)
        real(dp) :: t
        if (.not.allocated(this%stats)) then
            allocate(sel(0))
            return
        end if
        t=this%threshold(target_fdr,plus)
        sel=this%stats>=t
    end function knockoff_selected

    real(dp) function legacy_threshold(this,target_fdr) result(t)
        !! Reproduce statsmodels 0.14.6 threshold() exactly, including
        !! its consideration of negative W and non-FDR+ estimates.
        class(regression_fdr_results), intent(in) :: this !! Fitted results
        real(dp), intent(in) :: target_fdr                 !! Target threshold
        integer :: j
        t=ieee_value(0.0_dp,ieee_positive_inf)
        if (this%status/=0 .or. .not.allocated(this%stats)) return
        if (.not.ieee_is_finite(target_fdr)) return
        do j=1,size(this%stats)
            if (this%fdr(j)<=target_fdr) t=min(t,this%stats(j))
        end do
    end function legacy_threshold

    subroutine ls_pseudoinverse(x,y,b,ok)
        !! One-sided Jacobi SVD of the augmented design, retaining
        !! avoids squaring the condition number; near the equicorrelation
        !! boundary, truncate singular values below 1e-7 relative to the max.
        real(dp), intent(in) :: x(:,:)            !! n-by-k augmented design
        real(dp), intent(in) :: y(:)              !! Response vector
        real(dp), allocatable, intent(out) :: b(:) !! SVD least-squares coefficients
        logical, intent(out) :: ok                !! SVD converged
        real(dp), allocatable :: a(:,:),v(:,:),norms(:)
        real(dp) :: alpha,beta,gamma,tau,t,c,s,aj,ak,maxnorm,tol
        integer :: n,k,i,j,l,sweep
        n=size(x,1)
        k=size(x,2)
        allocate(a(n,k),v(k,k),norms(k),b(k))
        a=x
        v=0.0_dp
        do i=1,k
            v(i,i)=1.0_dp
        end do
        ok=.false.
        tol=6.0_dp*epsilon(1.0_dp)
        do sweep=1,150
            ok=.true.
            do j=1,k-1
                do l=j+1,k
                    alpha=dot_product(a(:,j),a(:,j))
                    beta=dot_product(a(:,l),a(:,l))
                    gamma=dot_product(a(:,j),a(:,l))
                    if (alpha<=0.0_dp .or. beta<=0.0_dp) cycle
                    if (abs(gamma) <= tol*sqrt(alpha)*sqrt(beta)) cycle
                    ok=.false.
                    tau=(beta-alpha)/(2.0_dp*gamma)
                    if (tau>=0.0_dp) then
                        t=1.0_dp/(tau+sqrt(1.0_dp+tau*tau))
                    else
                        t=-1.0_dp/(-tau+sqrt(1.0_dp+tau*tau))
                    end if
                    c=1.0_dp/sqrt(1.0_dp+t*t)
                    s=t*c
                    do i=1,n
                        aj=a(i,j)
                        ak=a(i,l)
                        a(i,j)=c*aj-s*ak
                        a(i,l)=s*aj+c*ak
                    end do
                    do i=1,k
                        aj=v(i,j)
                        ak=v(i,l)
                        v(i,j)=c*aj-s*ak
                        v(i,l)=s*aj+c*ak
                    end do
                end do
            end do
            if (ok) exit
        end do
        norms=0.0_dp
        do j=1,k
            norms(j)=sqrt(sum(a(:,j)**2))
        end do
        maxnorm=maxval(norms)
        b=0.0_dp
        do j=1,k
            if (norms(j)>max(1.0e-7_dp,real(max(n,k),dp)*epsilon(1.0_dp))*maxnorm) then
                b=b+v(:,j)*(dot_product(a(:,j),y)/(norms(j)*norms(j)))
            end if
        end do
    end subroutine ls_pseudoinverse

    subroutine seeded_normal(n,p,noise,seed)
        !! Local Park-Miller generator and Box-Muller; global RNG unaffected.
        integer, intent(in) :: n                !! Rows
        integer, intent(in) :: p                !! Columns
        real(dp), intent(out) :: noise(n,p)    !! Independent normal variates
        integer, intent(in), optional :: seed   !! Local seed
        integer(int64) :: state
        integer :: i,j
        real(dp) :: u1,u2,mag,theta
        real(dp), parameter :: pi=acos(-1.0_dp)
        state=104729_int64
        if (present(seed)) state=modulo(abs(int(seed,int64)),2147483646_int64)+1_int64
        do j=1,p
            do i=1,n
                state=modulo(16807_int64*state,2147483647_int64)
                u1=max(real(state,dp)/2147483647.0_dp,1.0e-15_dp)
                state=modulo(16807_int64*state,2147483647_int64)
                u2=real(state,dp)/2147483647.0_dp
                mag=sqrt(-2.0_dp*log(u1))
                theta=2.0_dp*pi*u2
                noise(i,j)=mag*cos(theta)
            end do
        end do
    end subroutine seeded_normal

    subroutine symmetric_eigen(a,eigen,vec,ok)
        !! Small dense symmetric Jacobi eigensolver, eigenvalues descending.
        real(dp), intent(in) :: a(:,:)       !! symmetric matrix (n,n)
        real(dp), allocatable, intent(out) :: eigen(:) !! eigenvalues (n)
        real(dp), allocatable, intent(out) :: vec(:,:) !! eigenvectors (n,n)
        logical, intent(out) :: ok           !! convergence
        real(dp), allocatable :: w(:,:),tmp(:)
        real(dp) :: cutoff,off,tau,t,c,s,z,aa,bb,big
        integer :: n,i,j,ip,iq,kk,it,imax
        n=size(a,1)
        allocate(w(n,n),vec(n,n),eigen(n),tmp(n))
        w=0.5_dp*(a+transpose(a))
        vec=0.0_dp
        do i=1,n
            vec(i,i)=1.0_dp
        end do
        ok=.false.
        if (.not.all(ieee_is_finite(w))) return
        big=maxval(abs(w))
        if (big<=0.0_dp) then
            eigen=0.0_dp
            ok=.true.
            return
        end if
        cutoff=12.0_dp*epsilon(1.0_dp)*big
        do it=1,120*n*n
            off=0.0_dp
            ip=1
            iq=1
            do j=2,n
                do i=1,j-1
                    if (abs(w(i,j))>off) then
                        off=abs(w(i,j))
                        ip=i
                        iq=j
                    end if
                end do
            end do
            if (off<=cutoff) then
                ok=.true.
                exit
            end if
            tau=(w(iq,iq)-w(ip,ip))/(2.0_dp*w(ip,iq))
            if (tau>=0.0_dp) then
                t=1.0_dp/(tau+sqrt(1.0_dp+tau*tau))
            else
                t=-1.0_dp/(-tau+sqrt(1.0_dp+tau*tau))
            end if
            c=1.0_dp/sqrt(1.0_dp+t*t)
            s=t*c
            z=w(ip,iq)
            w(ip,ip)=w(ip,ip)-t*z
            w(iq,iq)=w(iq,iq)+t*z
            w(ip,iq)=0.0_dp
            w(iq,ip)=0.0_dp
            do kk=1,n
                if (kk/=ip .and. kk/=iq) then
                    aa=w(kk,ip)
                    bb=w(kk,iq)
                    w(kk,ip)=c*aa-s*bb
                    w(ip,kk)=w(kk,ip)
                    w(kk,iq)=s*aa+c*bb
                    w(iq,kk)=w(kk,iq)
                end if
                aa=vec(kk,ip)
                bb=vec(kk,iq)
                vec(kk,ip)=c*aa-s*bb
                vec(kk,iq)=s*aa+c*bb
            end do
        end do
        if (.not.ok) return
        do i=1,n
            eigen(i)=w(i,i)
        end do
        do i=1,n-1
            imax=i
            do j=i+1,n
                if (eigen(j)>eigen(imax)) imax=j
            end do
            if (imax/=i) then
                z=eigen(i)
                eigen(i)=eigen(imax)
                eigen(imax)=z
                tmp=vec(:,i)
                vec(:,i)=vec(:,imax)
                vec(:,imax)=tmp
            end if
        end do
    end subroutine symmetric_eigen
end module statsmodels_knockoff
