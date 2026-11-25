! SPDX-License-Identifier: MIT
! Product-kernel nonparametric regression and automatic bandwidth selection.
! Local-constant / local-linear KernelReg with CV-LS and AIC-Hurvich selection.
! Compatible with statsmodels 0.14.6 for well-conditioned, interior optima.
module statsmodels_kernel_regression
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: inv_sqrt_two_pi = 0.39894228040143267794_dp
    public :: kernel_regression, kernel_regression_fit, kernel_regression_cv
    public :: kernel_regression_results, kernel_cv_results
    public :: kernel_regression_fit_auto, kernel_regression_bandwidth, kernel_regression_aic
    public :: kernel_bandwidth_results, kernel_aic_results
    public :: psd_pseudoinverse_solve !! Shared small symmetric pseudoinverse for local regression

    type :: kernel_regression_results
        real(dp), allocatable :: mean(:)                 !! Fitted means, shape (npred)
        real(dp), allocatable :: marginal_effects(:,:)   !! Statsmodels effects, shape (npred,k)
        real(dp), allocatable :: bandwidth(:)            !! Selected or supplied bandwidths, shape (k)
        character(len=8) :: bandwidth_method='fixed'       !! fixed, cv_ls, or aic
        real(dp) :: bandwidth_objective=0.0_dp            !! Selected CV or AIC value
        integer :: optimizer_evaluations=0                !! Calls to bandwidth objective
        logical :: optimizer_converged=.false.            !! Nelder-Mead convergence flag
        real(dp) :: r_squared = 0.0_dp                   !! In-sample squared correlation (when fitted in sample)
        integer :: nobs = 0                             !! Training observations
        integer :: npred = 0                            !! Predictions
        integer :: nvars = 0                            !! Regressors
        integer :: status = 1                            !! 0 means success
        character(len=180) :: message = 'Not evaluated'   !! Error explanation or OK
    end type kernel_regression_results

    type :: kernel_cv_results
        real(dp) :: cv_ls = 0.0_dp                      !! Mean leave-one-out squared error
        integer :: nobs = 0                            !! Observations
        integer :: status = 1                          !! 0 means success
        character(len=180) :: message = 'Not evaluated' !! Error explanation or OK
    end type kernel_cv_results

    type :: kernel_bandwidth_results
        real(dp), allocatable :: bandwidth(:)           !! Selected bandwidths, shape (k)
        character(len=8) :: method='cv_ls'               !! cv_ls or aic
        real(dp) :: objective=0.0_dp                    !! Minimized criterion
        integer :: evaluations=0                        !! Objective evaluations
        integer :: iterations=0                         !! Nelder-Mead iterations
        logical :: converged=.false.                    !! Stopping tolerances met
        integer :: status=1                             !! 0 for usable bandwidths
        character(len=180) :: message='Not evaluated'    !! Status description
    end type kernel_bandwidth_results

    type :: kernel_aic_results
        real(dp) :: aic=0.0_dp                           !! AIC-Hurvich value
        real(dp) :: trace_h=0.0_dp                       !! Trace of kernel hat matrix
        integer :: status=1                             !! 0 for valid result
        character(len=180) :: message='Not evaluated'    !! Status description
    end type kernel_aic_results

    interface kernel_regression
        module procedure fit_matrix, fit_vector
    end interface kernel_regression

    interface kernel_regression_fit
        module procedure fit_matrix, fit_vector
    end interface kernel_regression_fit

    interface kernel_regression_cv
        module procedure cv_matrix, cv_vector
    end interface kernel_regression_cv

    interface kernel_regression_fit_auto
        module procedure fit_auto_matrix, fit_auto_vector
    end interface kernel_regression_fit_auto

    interface kernel_regression_bandwidth
        module procedure bandwidth_matrix, bandwidth_vector
    end interface kernel_regression_bandwidth

    interface kernel_regression_aic
        module procedure aic_matrix, aic_vector
    end interface kernel_regression_aic

contains

    function fit_vector(y, x, bw, reg_type, xvals, var_type) result(out)
        real(dp), intent(in) :: y(:)                 !! Training responses, (n)
        real(dp), intent(in) :: x(:)                 !! Single regressor, (n)
        real(dp), intent(in) :: bw                   !! Gaussian or discrete kernel bandwidth
        character(len=*), optional, intent(in) :: reg_type !! 'll' (default) or 'lc'
        real(dp), optional, intent(in) :: xvals(:)   !! Optional prediction coordinates
        character(len=*), optional, intent(in) :: var_type !! 'c' (default), 'u' or 'o'
        type(kernel_regression_results) :: out
        if (present(xvals)) then
            out=fit_matrix(y,reshape(x,[size(x),1]),[bw],reg_type, &
                           reshape(xvals,[size(xvals),1]),var_type)
        else
            out=fit_matrix(y,reshape(x,[size(x),1]),[bw],reg_type,var_type=var_type)
        end if
    end function fit_vector

    function fit_matrix(y, x, bw, reg_type, xvals, var_type) result(out)
        real(dp), intent(in) :: y(:)                    !! Training responses, shape (n)
        real(dp), intent(in) :: x(:,:)                  !! Training predictors, shape (n,k)
        real(dp), intent(in) :: bw(:)                   !! Bandwidth per predictor, shape (k)
        character(len=*), optional, intent(in) :: reg_type !! 'll' (default) or 'lc'
        real(dp), optional, intent(in) :: xvals(:,:)     !! Prediction coordinates, shape (npred,k)
        character(len=*), optional, intent(in) :: var_type !! A 'c'/'u'/'o' string, length k
        type(kernel_regression_results) :: out
        character(len=:), allocatable :: types, method
                integer, allocatable :: levels(:)
        integer :: n,k,m,i,st
        real(dp) :: cy,cm,vy,vm

        call check_inputs(y,x,bw,var_type,reg_type,types,method,levels,st,out%message)
        if (st /= 0) return
        n=size(x,1)
        k=size(x,2)
        m=n
        if (present(xvals)) then
            m=size(xvals,1)
            if (size(xvals,2) /= k .or. .not. all(ieee_is_finite(xvals))) then
                out%message='Prediction coordinates must be finite, with k columns'
                return
            end if
        end if
        out%nobs=n
        out%npred=m
        out%nvars=k
        out%bandwidth=bw
        allocate(out%mean(m),out%marginal_effects(m,k))
        do i=1,m
            if (present(xvals)) then
                call predict_one(y,x,bw,types,method,levels,xvals(i,:),0, &
                                 out%mean(i),out%marginal_effects(i,:),st)
            else
                call predict_one(y,x,bw,types,method,levels,x(i,:),0, &
                                 out%mean(i),out%marginal_effects(i,:),st)
            end if
            if (st /= 0) then
                out%message='No usable kernel weights or nonfinite local regression estimate'
                return
            end if
        end do
        if (.not. present(xvals)) then
            ! This matches KernelReg.r_squared(): center both series at mean(fitted).
            cy=sum(out%mean)/real(n,dp)
            cm=sum((y-cy)*(out%mean-cy))
            vy=sum((y-cy)**2)
            vm=sum((out%mean-cy)**2)
            if (vy>0.0_dp .and. vm>0.0_dp) out%r_squared=cm*cm/(vy*vm)
        end if
        out%status=0
        out%message='OK'
    end function fit_matrix

    function cv_vector(y,x,bw,reg_type,var_type) result(out)
        real(dp), intent(in) :: y(:)                !! Training responses, (n)
        real(dp), intent(in) :: x(:)                !! Single regressor, (n)
        real(dp), intent(in) :: bw                  !! Supplied kernel bandwidth
        character(len=*), optional, intent(in) :: reg_type !! 'll' (default) or 'lc'
        character(len=*), optional, intent(in) :: var_type !! 'c' (default), 'u' or 'o'
        type(kernel_cv_results) :: out
        out=cv_matrix(y,reshape(x,[size(x),1]),[bw],reg_type,var_type)
    end function cv_vector

    function cv_matrix(y,x,bw,reg_type,var_type) result(out)
        real(dp), intent(in) :: y(:)                   !! Training responses, shape (n)
        real(dp), intent(in) :: x(:,:)                 !! Training regressors, shape (n,k)
        real(dp), intent(in) :: bw(:)                  !! Supplied bandwidths, shape (k)
        character(len=*), optional, intent(in) :: reg_type !! 'll' (default) or 'lc'
        character(len=*), optional, intent(in) :: var_type !! 'c'/'u'/'o' per regressor
        type(kernel_cv_results) :: out
        character(len=:), allocatable :: types,method
        integer, allocatable :: levels(:)
        integer :: i,st,n
        real(dp) :: mu
        real(dp), allocatable :: mfx(:)
        call check_inputs(y,x,bw,var_type,reg_type,types,method,levels,st,out%message)
        if (st /= 0) return
        n=size(y)
        if (n<=2) then
            out%message='Leave-one-out CV needs at least three observations'
            return
        end if
        allocate(mfx(size(x,2)))
        out%nobs=n
        do i=1,n
            call predict_one(y,x,bw,types,method,levels,x(i,:),i,mu,mfx,st)
            if (st/=0) then
                out%message='Leave-one-out fit has no usable kernel weights'
                return
            end if
            out%cv_ls=out%cv_ls+(y(i)-mu)**2/real(n,dp)
        end do
        if (.not. ieee_is_finite(out%cv_ls)) then
            out%message='Nonfinite cross-validation objective'
            return
        end if
        out%status=0
        out%message='OK'
    end function cv_matrix

    subroutine check_inputs(y,x,bw,var_type,reg_type,types,method,levels,status,message)
        real(dp), intent(in) :: y(:)                !! Training responses, shape (n)
        real(dp), intent(in) :: x(:,:)              !! Training regressors, shape (n,k)
        real(dp), intent(in) :: bw(:)               !! Bandwidth per regressor, shape (k)
        character(len=*), optional, intent(in) :: var_type !! Type code for each regressor
        character(len=*), optional, intent(in) :: reg_type !! Regression type
        character(len=:), allocatable, intent(out) :: types !! Allocated type codes
        character(len=:), allocatable, intent(out) :: method !! Regression method
        integer, allocatable, intent(out) :: levels(:) !! Unique categories by regressor
        integer, intent(out) :: status              !! 0 if valid
        character(len=*), intent(out) :: message    !! Validation status
        integer :: k,n,j,i,h
        logical :: found
        status=1
        n=size(x,1)
        k=size(x,2)
        message='At least one observation, one predictor, and matching shapes are required'
        if (n<1 .or. k<1 .or. size(y)/=n .or. size(bw)/=k) return
        message='Training data and bandwidths must be finite'
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x)) .or. &
            .not. all(ieee_is_finite(bw))) return
        types=repeat('c',k)
        if (present(var_type)) types=trim(var_type)
        message='var_type must contain one c, u, or o character per regressor'
        if (len(types)/=k) return
        method='ll'
        if (present(reg_type)) method=trim(reg_type)
        message='reg_type must be ll or lc'
        if (method/='ll' .and. method/='lc') return
        allocate(levels(k))
        levels=0
        do j=1,k
            message='var_type must contain only c, u, or o'
            if (index('cuo',types(j:j))==0) return
            if (types(j:j)=='c') then
                message='Continuous bandwidths must be strictly positive'
                if (bw(j)<=0.0_dp) return
            else
                message='Discrete bandwidths must lie in [0,1)'
                if (bw(j)<0.0_dp .or. bw(j)>=1.0_dp) return
            end if
            if (types(j:j)=='u') then
                do i=1,n
                    found=.false.
                    do h=1,i-1
                        if (x(i,j)==x(h,j)) then
                            found=.true.
                            exit
                        end if
                    end do
                    if (.not. found) levels(j)=levels(j)+1
                end do
                message='Unordered predictor needs at least two distinct categories'
                if (levels(j)<2) return
            end if
        end do
        message='OK'
        status=0
    end subroutine check_inputs

    subroutine predict_one(y,x,bw,types,method,levels,xq,skip,mu,mfx,status)
        real(dp), intent(in) :: y(:)            !! Training responses, shape (n)
        real(dp), intent(in) :: x(:,:)          !! Training regressors, shape (n,k)
        real(dp), intent(in) :: bw(:)           !! Kernel bandwidths, shape (k)
        character(len=*), intent(in) :: types   !! Kernel types, c/u/o
        character(len=*), intent(in) :: method  !! lc or ll
        integer, intent(in) :: levels(:)        !! Number of categories per unordered regressor
        real(dp), intent(in) :: xq(:)           !! Evaluation point, shape (k)
        integer, intent(in) :: skip             !! Optional 1-based left-out row, 0 means none
        real(dp), intent(out) :: mu             !! Predicted mean
        real(dp), intent(out) :: mfx(:)         !! statsmodels-compatible marginal effects
        integer, intent(out) :: status         !! 0 if computed
        real(dp), allocatable :: w(:),wd(:),gram(:,:),rhs(:),beta(:),row(:)
        real(dp) :: sw,swy,d,fac,dsum,dy
        integer :: n,k,i,j,p
        n=size(y)
        k=size(x,2)
        p=k+1
        allocate(w(n),wd(n))
        w=1.0_dp
        wd=1.0_dp
        status=1
        mu=0.0_dp
        mfx=0.0_dp
        do j=1,k
            do i=1,n
                d=x(i,j)-xq(j)
                select case(types(j:j))
                case('c')
                    fac=inv_sqrt_two_pi/bw(j)*exp(-0.5_dp*(d/bw(j))**2)
                    w(i)=w(i)*fac
                    wd(i)=wd(i)*fac*(2.0_dp*d/bw(j)**2)
                case('u')
                    fac=bw(j)/real(levels(j)-1,dp)
                    if (d==0.0_dp) fac=1.0_dp-bw(j)
                    w(i)=w(i)*fac
                    wd(i)=wd(i)*fac
                case('o')
                    fac=0.5_dp*(1.0_dp-bw(j))*bw(j)**abs(d)
                    if (d==0.0_dp) fac=1.0_dp-bw(j)
                    w(i)=w(i)*fac
                    wd(i)=wd(i)*fac
                end select
            end do
        end do
        if (skip>0) then
            w(skip)=0.0_dp
            wd(skip)=0.0_dp
        end if
        sw=sum(w)
        if (.not. ieee_is_finite(sw) .or. sw<=tiny(sw)) return
        swy=sum(w*y)
        if (method=='lc') then
            mu=swy/sw
            ! Replicate KernelReg._est_loc_constant in statsmodels 0.14.6:
            ! the d_gaussian product kernel and its 1/n normalization are used
            ! for the reported 'mfx'.  For multiple variables this is NOT a
            ! mathematically correct vector of partial derivatives.  Use ll
            ! for interpretable local derivatives.
            dsum=sum(wd)
            dy=sum(wd*y)
            mfx=(dy-mu*dsum)/(real(n-skip_count(skip),dp)*sw)
        else
            allocate(gram(p,p),rhs(p),beta(p),row(p))
            gram=0.0_dp
            rhs=0.0_dp
            do i=1,n
                if (w(i)<=0.0_dp) cycle
                row(1)=1.0_dp
                row(2:p)=x(i,:)-xq
                do j=1,p
                    gram(:,j)=gram(:,j)+w(i)*row*row(j)
                end do
                rhs=rhs+w(i)*y(i)*row
            end do
            call psd_pseudoinverse_solve(gram,rhs,beta,status)
            if (status/=0) return
            mu=beta(1)
            mfx=beta(2:p)
        end if
        if (.not. ieee_is_finite(mu) .or. .not. all(ieee_is_finite(mfx))) return
        status=0
    end subroutine predict_one

    pure integer function skip_count(skip) result(count)
        integer, intent(in) :: skip        !! Excluded observation, zero means none
        count=0
        if (skip>0) count=1
    end function skip_count

    subroutine psd_pseudoinverse_solve(matrix,rhs,beta,status)
        !! Symmetric Jacobi eigensolver; computes the Moore-Penrose solution
        !! to the local weighted normal equations, including singular cases.
        real(dp), intent(in) :: matrix(:,:)     !! Symmetric Gram matrix, (p,p)
        real(dp), intent(in) :: rhs(:)          !! Weighted response products, (p)
        real(dp), intent(out) :: beta(:)        !! Pseudoinverse coefficients, (p)
        integer, intent(out) :: status         !! Zero for successful decomposition
        real(dp), allocatable :: a(:,:),q(:,:),v(:)
        real(dp) :: scale,off,maxeig,apq,app,aqq,tau,t,c,s,akp,akq,qkp,qkq
        integer :: p,i,j,k,ip,jp,iterations
        p=size(rhs)
        allocate(a(p,p),q(p,p),v(p))
        status=1
        beta=0.0_dp
        scale=maxval(abs(matrix))
        if (scale<=0.0_dp .or. .not. ieee_is_finite(scale)) return
        a=matrix/scale
        v=rhs/scale
        q=0.0_dp
        do i=1,p
            q(i,i)=1.0_dp
        end do
        do iterations=1,max(80,100*p*p)
            off=0.0_dp
            ip=1
            jp=1
            do j=2,p
                do i=1,j-1
                    if (abs(a(i,j))>off) then
                        off=abs(a(i,j))
                        ip=i
                        jp=j
                    end if
                end do
            end do
            if (off<=3.0e-16_dp*max(1.0_dp,maxval(abs(a)))) exit
            app=a(ip,ip)
            aqq=a(jp,jp)
            apq=a(ip,jp)
            tau=(aqq-app)/(2.0_dp*apq)
            t=sign(1.0_dp,tau)/(abs(tau)+sqrt(1.0_dp+tau*tau))
            c=1.0_dp/sqrt(1.0_dp+t*t)
            s=t*c
            a(ip,ip)=app-t*apq
            a(jp,jp)=aqq+t*apq
            a(ip,jp)=0.0_dp
            a(jp,ip)=0.0_dp
            do k=1,p
                if (k/=ip .and. k/=jp) then
                    akp=a(k,ip)
                    akq=a(k,jp)
                    a(k,ip)=c*akp-s*akq
                    a(ip,k)=a(k,ip)
                    a(k,jp)=s*akp+c*akq
                    a(jp,k)=a(k,jp)
                end if
                qkp=q(k,ip)
                qkq=q(k,jp)
                q(k,ip)=c*qkp-s*qkq
                q(k,jp)=s*qkp+c*qkq
            end do
        end do
        maxeig=maxval(abs([(a(i,i),i=1,p)]))
        if (maxeig<=0.0_dp) return
        do j=1,p
            if (abs(a(j,j))<=1.0e-15_dp*maxeig) cycle
            beta=beta+q(:,j)*(dot_product(q(:,j),v)/a(j,j))
        end do
        status=0
    end subroutine psd_pseudoinverse_solve

    function bandwidth_vector(y,x,method,reg_type,var_type,initial_bw,max_evals) result(out)
        real(dp), intent(in) :: y(:)             !! Training response, shape (n)
        real(dp), intent(in) :: x(:)             !! Single training regressor, shape (n)
        character(len=*), optional, intent(in) :: method !! 'cv_ls' (default) or 'aic'
        character(len=*), optional, intent(in) :: reg_type !! 'll' (default) or 'lc'
        character(len=*), optional, intent(in) :: var_type !! 'c' (default), 'u', or 'o'
        real(dp), optional, intent(in) :: initial_bw !! Optional starting bandwidth
        integer, optional, intent(in) :: max_evals !! Evaluation budget, default 1000
        type(kernel_bandwidth_results) :: out
        if (present(initial_bw)) then
            out=bandwidth_matrix(y,reshape(x,[size(x),1]),method,reg_type,var_type, &
                                 [initial_bw],max_evals)
        else
            out=bandwidth_matrix(y,reshape(x,[size(x),1]),method,reg_type,var_type, &
                                 max_evals=max_evals)
        end if
    end function bandwidth_vector

    function bandwidth_matrix(y,x,method,reg_type,var_type,initial_bw,max_evals) result(out)
        !! Nelder-Mead bandwidth selection with statsmodels' normal-reference start.
        !! In contrast with scipy.optimize.fmin, invalid discrete or nonpositive
        !! bandwidth proposals are penalized rather than evaluated as kernels.
        real(dp), intent(in) :: y(:)             !! Training responses, shape (n)
        real(dp), intent(in) :: x(:,:)           !! Training predictors, shape (n,k)
        character(len=*), optional, intent(in) :: method !! 'cv_ls' (default) or 'aic'
        character(len=*), optional, intent(in) :: reg_type !! 'll' (default) or 'lc'
        character(len=*), optional, intent(in) :: var_type !! 'c'/'u'/'o' per column
        real(dp), optional, intent(in) :: initial_bw(:) !! Initial bandwidths, shape (k)
        integer, optional, intent(in) :: max_evals !! Objective budget, default 1000
        type(kernel_bandwidth_results) :: out
        character(len=:), allocatable :: types,model,criteria
        integer, allocatable :: levels(:)
        real(dp), allocatable :: bw0(:),simplex(:,:),f(:),xbar(:),xr(:),xe(:),xc(:)
        real(dp) :: av,sd,fr,fe,fc
        integer :: n,k,j,i,st,limit,neval,niter
        logical :: converged,shrink

        n=size(y)
        k=size(x,2)
        out%message='At least three observations and one regressor are required'
        if (n<3 .or. k<1 .or. size(x,1)/=n) return
        criteria='cv_ls'
        if (present(method)) criteria=trim(method)
        out%method=criteria
        out%message='Selection method must be cv_ls or aic'
        if (criteria/='cv_ls' .and. criteria/='aic') return
        out%message='AIC-Hurvich selection needs at least four observations'
        if (criteria=='aic' .and. n<4) return
        limit=1000
        if (present(max_evals)) limit=max_evals
        out%message='max_evals must be at least k+2'
        if (limit<k+2) return
        allocate(bw0(k))
        if (present(initial_bw)) then
            out%message='initial_bw must have one entry per regressor'
            if (size(initial_bw)/=k) return
            bw0=initial_bw
        else
            do j=1,k
                av=sum(x(:,j))/real(n,dp)
                sd=sqrt(sum((x(:,j)-av)**2)/real(n,dp))
                bw0(j)=1.06_dp*sd*real(n,dp)**(-1.0_dp/real(4+k,dp))
            end do
            ! Avoid a zero starting simplex for a constant regressor.
            out%message='Cannot initialize bandwidth from a constant predictor; supply initial_bw'
            if (any(bw0<=0.0_dp)) return
            types=repeat('c',k)
            if (present(var_type)) types=trim(var_type)
            out%message='var_type must contain exactly k entries'
            if (len(types)/=k) return
            do j=1,k
                if (types(j:j)/='c') bw0(j)=min(0.95_dp,bw0(j))
            end do
        end if
        call check_inputs(y,x,bw0,var_type,reg_type,types,model,levels,st,out%message)
        if (st/=0) return

        allocate(simplex(k,k+1),f(k+1),xbar(k),xr(k),xe(k),xc(k))
        simplex(:,1)=bw0
        do j=1,k
            simplex(:,j+1)=bw0
            if (bw0(j)/=0.0_dp) then
                simplex(j,j+1)=1.05_dp*bw0(j)
            else
                simplex(j,j+1)=0.00025_dp
            end if
        end do
        neval=0
        do i=1,k+1
            f(i)=kernel_bw_objective(y,x,simplex(:,i),model,types,criteria)
            neval=neval+1
        end do
        niter=1
        converged=.false.
        do while (niter<1000 .and. neval<limit)
            call sort_simplex(simplex,f)
            if (maxval(abs(simplex(:,2:k+1)-spread(simplex(:,1),2,k)))<=1.0e-4_dp &
                .and. maxval(abs(f(2:k+1)-f(1)))<=1.0e-4_dp) then
                converged=.true.
                exit
            end if
            xbar=sum(simplex(:,1:k),dim=2)/real(k,dp)
            xr=2.0_dp*xbar-simplex(:,k+1)
            fr=kernel_bw_objective(y,x,xr,model,types,criteria)
            neval=neval+1
            if (fr<f(1) .and. neval<limit) then
                xe=2.0_dp*xr-xbar
                fe=kernel_bw_objective(y,x,xe,model,types,criteria)
                neval=neval+1
                if (fe<fr) then
                    simplex(:,k+1)=xe
                    f(k+1)=fe
                else
                    simplex(:,k+1)=xr
                    f(k+1)=fr
                end if
            else if (fr<f(k)) then
                simplex(:,k+1)=xr
                f(k+1)=fr
            else if (neval<limit) then
                if (fr<f(k+1)) then
                    xc=xbar+0.5_dp*(xr-xbar)
                else
                    xc=xbar+0.5_dp*(simplex(:,k+1)-xbar)
                end if
                fc=kernel_bw_objective(y,x,xc,model,types,criteria)
                neval=neval+1
                shrink=.false.
                if (fr<f(k+1)) then
                    if (fc<=fr) then
                        simplex(:,k+1)=xc
                        f(k+1)=fc
                    else
                        shrink=.true.
                    end if
                else
                    if (fc<f(k+1)) then
                        simplex(:,k+1)=xc
                        f(k+1)=fc
                    else
                        shrink=.true.
                    end if
                end if
                if (shrink) then
                    do j=2,k+1
                        if (neval>=limit) exit
                        simplex(:,j)=simplex(:,1)+0.5_dp*(simplex(:,j)-simplex(:,1))
                        f(j)=kernel_bw_objective(y,x,simplex(:,j),model,types,criteria)
                        neval=neval+1
                    end do
                end if
            end if
            niter=niter+1
        end do
        call sort_simplex(simplex,f)
        out%bandwidth=simplex(:,1)
        out%objective=f(1)
        out%evaluations=neval
        out%iterations=niter
        out%converged=converged
        if (f(1)>=1.0e90_dp) then
            out%message='No valid bandwidth found'
            return
        end if
        out%status=0
        if (converged) then
            out%message='OK'
        else
            out%message='Best feasible solution returned; iteration or evaluation limit reached'
        end if
    end function bandwidth_matrix

    function fit_auto_vector(y,x,bw_method,reg_type,xvals,var_type,initial_bw,max_evals) result(out)
        real(dp), intent(in) :: y(:)             !! Training responses, shape (n)
        real(dp), intent(in) :: x(:)             !! Single predictor, shape (n)
        character(len=*), optional, intent(in) :: bw_method !! 'cv_ls' or 'aic'
        character(len=*), optional, intent(in) :: reg_type !! 'll' or 'lc'
        real(dp), optional, intent(in) :: xvals(:) !! Prediction coordinates
        character(len=*), optional, intent(in) :: var_type !! Predictor type c/u/o
        real(dp), optional, intent(in) :: initial_bw !! Starting bandwidth
        integer, optional, intent(in) :: max_evals !! Objective evaluations
        type(kernel_regression_results) :: out
        if (present(xvals)) then
            if (present(initial_bw)) then
                out=fit_auto_matrix(y,reshape(x,[size(x),1]),bw_method,reg_type, &
                                    reshape(xvals,[size(xvals),1]),var_type,[initial_bw],max_evals)
            else
                out=fit_auto_matrix(y,reshape(x,[size(x),1]),bw_method,reg_type, &
                                    reshape(xvals,[size(xvals),1]),var_type,max_evals=max_evals)
            end if
        else
            if (present(initial_bw)) then
                out=fit_auto_matrix(y,reshape(x,[size(x),1]),bw_method,reg_type, &
                                    var_type=var_type,initial_bw=[initial_bw],max_evals=max_evals)
            else
                out=fit_auto_matrix(y,reshape(x,[size(x),1]),bw_method,reg_type, &
                                    var_type=var_type,max_evals=max_evals)
            end if
        end if
    end function fit_auto_vector

    function fit_auto_matrix(y,x,bw_method,reg_type,xvals,var_type,initial_bw,max_evals) result(out)
        real(dp), intent(in) :: y(:)             !! Training responses, shape (n)
        real(dp), intent(in) :: x(:,:)           !! Predictors, shape (n,k)
        character(len=*), optional, intent(in) :: bw_method !! 'cv_ls' (default) or 'aic'
        character(len=*), optional, intent(in) :: reg_type !! 'll' or 'lc'
        real(dp), optional, intent(in) :: xvals(:,:) !! Optional prediction coordinates
        character(len=*), optional, intent(in) :: var_type !! c/u/o per predictor
        real(dp), optional, intent(in) :: initial_bw(:) !! Optional initial bandwidths
        integer, optional, intent(in) :: max_evals !! Maximum objective evaluations
        type(kernel_regression_results) :: out
        type(kernel_bandwidth_results) :: opt
        opt=bandwidth_matrix(y,x,bw_method,reg_type,var_type,initial_bw,max_evals)
        if (opt%status/=0) then
            out%message=opt%message
            return
        end if
        out=fit_matrix(y,x,opt%bandwidth,reg_type,xvals,var_type)
        out%bandwidth_method=opt%method
        out%bandwidth_objective=opt%objective
        out%optimizer_evaluations=opt%evaluations
        out%optimizer_converged=opt%converged
    end function fit_auto_matrix

    function aic_vector(y,x,bw,reg_type,var_type) result(out)
        real(dp), intent(in) :: y(:)           !! Training response, shape (n)
        real(dp), intent(in) :: x(:)           !! Training regressor, shape (n)
        real(dp), intent(in) :: bw            !! Kernel bandwidth
        character(len=*), optional, intent(in) :: reg_type !! ll or lc
        character(len=*), optional, intent(in) :: var_type !! c/u/o
        type(kernel_aic_results) :: out
        out=aic_matrix(y,reshape(x,[size(x),1]),[bw],reg_type,var_type)
    end function aic_vector

    function aic_matrix(y,x,bw,reg_type,var_type) result(out)
        !! statsmodels' AIC-Hurvich objective: normalized product-kernel hat
        !! trace, with in-sample local-constant or local-linear predictions.
        real(dp), intent(in) :: y(:)           !! Training responses, shape (n)
        real(dp), intent(in) :: x(:,:)         !! Predictors, shape (n,k)
        real(dp), intent(in) :: bw(:)          !! Kernel bandwidths, shape (k)
        character(len=*), optional, intent(in) :: reg_type !! ll or lc
        character(len=*), optional, intent(in) :: var_type !! Predictor type codes
        type(kernel_aic_results) :: out
        character(len=:), allocatable :: types,method
        integer, allocatable :: levels(:)
        real(dp), allocatable :: effects(:)
        real(dp) :: tr,denom,diagonal,sigma,mu,weight,fac,sw,d
        integer :: n,k,i,j,h,st
        call check_inputs(y,x,bw,var_type,reg_type,types,method,levels,st,out%message)
        if (st/=0) return
        n=size(y)
        k=size(x,2)
        out%message='AIC-Hurvich requires at least four observations'
        if (n<4) return
        allocate(effects(k))
        tr=0.0_dp
        sigma=0.0_dp
        do i=1,n
            call predict_one(y,x,bw,types,method,levels,x(i,:),0,mu,effects,st)
            if (st/=0) then
                out%message='AIC-Hurvich cannot evaluate this bandwidth'
                return
            end if
            sigma=sigma+(y(i)-mu)**2/real(n,dp)
            sw=0.0_dp
            diagonal=0.0_dp
            do h=1,n
                weight=1.0_dp
                do j=1,k
                    d=x(h,j)-x(i,j)
                    select case(types(j:j))
                    case('c')
                        fac=inv_sqrt_two_pi/bw(j)*exp(-0.5_dp*(d/bw(j))**2)
                    case('u')
                        fac=bw(j)/real(levels(j)-1,dp)
                        if (d==0.0_dp) fac=1.0_dp-bw(j)
                    case('o')
                        fac=0.5_dp*(1.0_dp-bw(j))*bw(j)**abs(d)
                        if (d==0.0_dp) fac=1.0_dp-bw(j)
                    end select
                    weight=weight*fac
                end do
                sw=sw+weight
                if (h==i) diagonal=weight
            end do
            if (sw<=tiny(sw) .or. .not. ieee_is_finite(sw)) then
                out%message='Degenerate normalized kernel weights'
                return
            end if
            tr=tr+diagonal/sw
        end do
        denom=1.0_dp-(tr+2.0_dp)/real(n,dp)
        out%message='AIC-Hurvich criterion is nonfinite at this bandwidth'
        if (sigma<=tiny(sigma) .or. abs(denom)<=epsilon(denom)) return
        out%trace_h=tr
        out%aic=log(sigma)+(1.0_dp+tr/real(n,dp))/denom
        if (.not. ieee_is_finite(out%aic)) return
        out%status=0
        out%message='OK'
    end function aic_matrix

    function kernel_bw_objective(y,x,bw,model,types,criterion) result(score)
        real(dp), intent(in) :: y(:)            !! Training responses
        real(dp), intent(in) :: x(:,:)          !! Training predictors
        real(dp), intent(in) :: bw(:)           !! Candidate bandwidth vector
        character(len=*), intent(in) :: model  !! ll or lc
        character(len=*), intent(in) :: types  !! Kernel types
        character(len=*), intent(in) :: criterion !! cv_ls or aic
        real(dp) :: score
        type(kernel_cv_results) :: cv
        type(kernel_aic_results) :: aic
        score=1.0e100_dp
        if (.not. all(ieee_is_finite(bw))) return
        if (criterion=='cv_ls') then
            cv=cv_matrix(y,x,bw,model,types)
            if (cv%status==0 .and. ieee_is_finite(cv%cv_ls)) score=cv%cv_ls
        else
            aic=aic_matrix(y,x,bw,model,types)
            if (aic%status==0 .and. ieee_is_finite(aic%aic)) score=aic%aic
        end if
    end function kernel_bw_objective

    subroutine sort_simplex(simplex,f)
        real(dp), intent(inout) :: simplex(:,:)    !! Vertices (k,k+1), ascending objective
        real(dp), intent(inout) :: f(:)            !! Objective values, (k+1)
        real(dp) :: value,column(size(simplex,1))
        integer :: i,j
        do i=2,size(f)
            value=f(i)
            column=simplex(:,i)
            j=i-1
            do while (j>=1)
                if (f(j)<=value) exit
                f(j+1)=f(j)
                simplex(:,j+1)=simplex(:,j)
                j=j-1
            end do
            f(j+1)=value
            simplex(:,j+1)=column
        end do
    end subroutine sort_simplex

end module statsmodels_kernel_regression
