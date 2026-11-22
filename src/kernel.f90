! SPDX-License-Identifier: MIT
! Mixed continuous (c), unordered categorical (u), and ordered categorical (o)
! product-kernel regression and multivariate KDE, with bandwidth selection.
module statsmodels_kernel
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: pi=acos(-1.0_dp), root2=sqrt(2.0_dp)
    public :: kernel_reg_fit, kernel_reg_results, kde_multivariate_fit, kde_multivariate_results
    ! Shared private-to-the-package kernel primitives for conditional KDE.
    public :: product_kernel, product_cdf, count_levels, valid_var_type
    public :: valid_categories, valid_bandwidths, optimize_cv_bandwidth

    type :: kernel_reg_results
        real(dp), allocatable :: exog(:,:)       !! training predictors (n,k), categorical data numeric-coded
        character(len=:), allocatable :: var_type !! one c/u/o code per column
        integer, allocatable :: nlevels(:)   !! numbers of observed levels for categorical columns
        real(dp), allocatable :: endog(:)        !! training dependent responses (n)
        real(dp), allocatable :: bw(:)           !! Gaussian bandwidths (k)
        real(dp), allocatable :: fitted(:)       !! fitted conditional means at training points (n)
        real(dp), allocatable :: marginal_effects(:,:) !! fitted gradients, shape (n,k)
        real(dp), allocatable :: eval_x(:,:)     !! optional evaluation positions (m,k)
        real(dp), allocatable :: eval_y(:)       !! optional evaluation means (m)
        real(dp), allocatable :: eval_gradient(:,:) !! optional evaluation slopes (m,k)
        character(len=2) :: reg_type='ll'       !! 'll'=local linear; 'lc'=local constant
        character(len=24) :: bw_method='normal_reference' !! selection: fixed, reference, or cv_ls/cv_ml
        real(dp) :: cv_score=huge(1.0_dp) !! optimized leave-one-out objective, when selected
        integer :: cv_iterations=0   !! optimizer iterations, when CV selected
        integer :: nobs=0, k_vars=0, status=1
        character(len=160) :: message='Not fitted'
    contains
        procedure :: predict => kernel_reg_predict
    end type kernel_reg_results

    type :: kde_multivariate_results
        real(dp), allocatable :: sample(:,:)    !! observations (n,k), categorical data numeric-coded
        character(len=:), allocatable :: var_type !! one c/u/o code per column
        integer, allocatable :: nlevels(:)   !! observed unique category counts
        real(dp), allocatable :: bw(:)          !! positive marginal Gaussian bandwidths (k)
        character(len=24) :: bw_method='normal_reference' !! selection: fixed, reference, or cv_ls/cv_ml
        real(dp) :: cv_score=huge(1.0_dp) !! optimized leave-one-out objective, when selected
        integer :: cv_iterations=0   !! optimizer iterations, when CV selected
        integer :: nobs=0, k_vars=0, status=1
        character(len=160) :: message='Not fitted'
    contains
        procedure :: pdf => kde_multivariate_pdf
        procedure :: cdf_at => kde_multivariate_cdf
    end type kde_multivariate_results
contains
    function kernel_reg_fit(y, x, bw, reg_type, xvals, bw_method, var_type) result(fit)
        !! Continuous KernelReg with supplied bandwidths or normal-reference initialization.
        !! Unlike Python KernelReg's default, bandwidths are NOT CV optimized.
        real(dp), intent(in) :: y(:)               !! dependent responses, n
        real(dp), intent(in) :: x(:,:)             !! continuous predictors, (n,k)
        real(dp), optional, intent(in) :: bw(:)   !! fixed bandwidths (k)
        character(len=*), optional, intent(in) :: reg_type !! 'lc' or 'll', default 'll'
        real(dp), optional, intent(in) :: xvals(:,:) !! optional prediction points, (m,k)
        character(len=*), optional, intent(in) :: bw_method !! 'normal_reference' or 'cv_ls'
        character(len=*), optional, intent(in) :: var_type !! variable codes 'c', 'u', 'o'; default all c
        type(kernel_reg_results) :: fit
        integer :: n,k,j,info
        character(len=24) :: method
        real(dp) :: mean, standard_deviation
        real(dp), allocatable :: start_bw(:)
        integer :: cv_status
        n=size(x,1)
        k=size(x,2)
        fit%nobs=n
        fit%k_vars=k
        if (n<2 .or. k<1 .or. size(y)/=n) then
            fit%message='KernelReg expects x(n,k) and y(n), n>=2, k>=1'
            return
        end if
        if (k>=n) then
            fit%message='KernelReg requires more observations than predictors'
            return
        end if
        fit%var_type=repeat('c',k)
        if (present(var_type)) fit%var_type=trim(var_type)
        if (.not.valid_var_type(fit%var_type,k)) then
            fit%message='KernelReg var_type must contain k codes from c, u, o'
            return
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) then
            fit%message='KernelReg requires finite observations'
            return
        end if
        if (present(xvals)) then
            if (size(xvals,2)/=k .or. .not.all(ieee_is_finite(xvals))) then
                fit%message='KernelReg xvals must be finite, with k columns'
                return
            end if
        end if
        if (.not.valid_categories(x,fit%var_type)) then
            fit%message='Ordered predictors must use integer category codes'
            return
        end if
        if (present(xvals)) then
            if (.not.valid_categories(xvals,fit%var_type)) then
                fit%message='Ordered evaluation values must be integer category codes'
                return
            end if
        end if
        fit%nlevels=count_levels(x,fit%var_type)
        if (present(reg_type)) fit%reg_type=trim(reg_type)
        if (fit%reg_type/='lc' .and. fit%reg_type/='ll') then
            fit%message="KernelReg reg_type must be 'lc' or 'll'"
            return
        end if
        method='normal_reference'
        if (present(bw_method)) method=trim(bw_method)
        if (method/='normal_reference' .and. method/='cv_ls') then
            fit%message="KernelReg bandwidth method must be 'normal_reference' or 'cv_ls'"
            return
        end if
        if (present(bw) .and. method=='cv_ls') then
            fit%message='KernelReg: provide either fixed bw or cv_ls, not both'
            return
        end if
        if (present(bw)) then
            if (size(bw)/=k) then
                fit%message='KernelReg bw must have k entries'
                return
            end if
            fit%bw=bw
        else
            allocate(fit%bw(k))
            do j=1,k
                mean=sum(x(:,j))/real(n,dp)
                standard_deviation=sqrt(sum((x(:,j)-mean)**2)/real(n,dp))
                fit%bw(j)=1.06_dp*standard_deviation*real(n,dp)**(-1.0_dp/real(k+4,dp))
            end do
        end if
        if (.not.valid_bandwidths(fit%bw,fit%var_type,fit%nlevels,.false.)) then
            fit%message='KernelReg continuous h>0; unordered h<=(levels-1)/levels, ordered 0<=h<1'
            return
        end if
        fit%bw_method=method
        if (present(bw)) fit%bw_method='user-specified'
        if (method=='cv_ls') then
            start_bw=fit%bw
            call optimize_cv_bandwidth(x,start_bw,1,fit%bw,fit%cv_score, &
                                       fit%cv_iterations,cv_status,y,fit%reg_type,fit%var_type)
            if (cv_status/=0) then
                fit%message='KernelReg cross-validation did not converge to a finite minimum'
                return
            end if
        end if
        fit%exog=x
        fit%endog=y
        allocate(fit%fitted(n),fit%marginal_effects(n,k))
        do j=1,n
            call kernel_reg_at(fit,x(j,:),fit%fitted(j),fit%marginal_effects(j,:),info)
            if (info/=0) then
                fit%message='KernelReg local fit rank deficient; increase bandwidth'
                return
            end if
        end do
        if (present(xvals)) then
            fit%eval_x=xvals
            allocate(fit%eval_y(size(xvals,1)),fit%eval_gradient(size(xvals,1),k))
            do j=1,size(xvals,1)
                call kernel_reg_at(fit,xvals(j,:),fit%eval_y(j),fit%eval_gradient(j,:),info)
                if (info/=0) then
                    fit%message='KernelReg prediction local fit rank deficient'
                    return
                end if
            end do
        end if
        fit%status=0
        fit%message='OK'
    end function kernel_reg_fit

    function kernel_reg_predict(self, xnew, gradient) result(pred)
        !! Evaluate conditional means and optionally marginal effects.
        class(kernel_reg_results), intent(in) :: self !! fitted KernelReg object
        real(dp), intent(in) :: xnew(:,:)            !! evaluation positions (m,k)
        real(dp), allocatable, optional, intent(out) :: gradient(:,:) !! marginal effects (m,k)
        real(dp), allocatable :: pred(:)             !! predicted conditional means, m
        real(dp), allocatable :: one_gradient(:)
        integer :: i,stat,m
        m=size(xnew,1)
        if (self%status/=0 .or. size(xnew,2)/=self%k_vars) then
            allocate(pred(0))
            if (present(gradient)) allocate(gradient(0,0))
            return
        end if
        if (.not.all(ieee_is_finite(xnew))) then
            allocate(pred(0))
            if (present(gradient)) allocate(gradient(0,0))
            return
        end if
        allocate(pred(m),one_gradient(self%k_vars))
        if (present(gradient)) allocate(gradient(m,self%k_vars))
        do i=1,m
            call kernel_reg_at(self,xnew(i,:),pred(i),one_gradient,stat)
            if (stat/=0) then
                deallocate(pred)
                allocate(pred(0))
                if (present(gradient)) then
                    deallocate(gradient)
                    allocate(gradient(0,0))
                end if
                return
            end if
            if (present(gradient)) gradient(i,:)=one_gradient
        end do
    end function kernel_reg_predict

    subroutine kernel_reg_at(fit, position, value, gradient, status, omit)
        !! Stable Gaussian weights; local linear solved by twice-reorthogonalized QR.
        type(kernel_reg_results), intent(in) :: fit !! fitted data, bandwidth and reg_type
        real(dp), intent(in) :: position(:)         !! point in k dimensions
        real(dp), intent(out) :: value              !! predicted response
        real(dp), intent(out) :: gradient(:)        !! marginal derivatives, k
        integer, intent(out) :: status              !! 0 success; 1 rank deficient
        integer, optional, intent(in) :: omit        !! optional omitted observation for LOO CV
        real(dp), allocatable :: w(:),logw(:),a(:,:),q(:,:),r(:,:),b(:),rhs(:),v(:),beta(:)
        real(dp) :: max_logw, denom, normj, tolerance, correction, s, distance
        real(dp), allocatable :: local_scale(:)
        integer :: n,k,p,i,j,l,pass
        n=fit%nobs
        k=fit%k_vars
        status=0
        allocate(logw(n),w(n))
        do i=1,n
            logw(i)=0.0_dp
            do j=1,k
                distance=abs(fit%exog(i,j)-position(j))
                select case (fit%var_type(j:j))
                case ('c')
                    logw(i)=logw(i)-0.5_dp*(distance/fit%bw(j))**2
                case ('u','o')
                    ! statsmodels KernelReg defaults to the same categorical
                    ! kernels as KDEMultivariate, not the Li-Racine variants.
                    s=discrete_kernel(fit%var_type(j:j),distance,fit%bw(j),fit%nlevels(j),.false.)
                    if (s<=0.0_dp) then
                        logw(i)=-huge(1.0_dp)
                        exit
                    end if
                    logw(i)=logw(i)+log(s)
                end select
            end do
        end do
        if (present(omit)) logw(omit)=-huge(1.0_dp)
        max_logw=maxval(logw)
        if (.not.ieee_is_finite(max_logw) .or. max_logw<=-huge(1.0_dp)/2.0_dp) then
            status=1
            return
        end if
        w=exp(logw-max_logw)
        denom=sum(w)
        if (denom<=tiny(1.0_dp)) then
            status=1
            return
        end if
        value=sum(w*fit%endog)/denom
        gradient=0.0_dp
        if (fit%reg_type=='lc') then
            do j=1,k
                if (fit%var_type(j:j)/='c') cycle
                gradient(j)=sum(w*(fit%endog-value)*(fit%exog(:,j)-position(j))) &
                            /(denom*fit%bw(j)**2)
            end do
            return
        end if
        p=k+1
        allocate(a(n,p),q(n,p),r(p,p),b(n),rhs(p),v(n),beta(p),local_scale(k))
        local_scale=1.0_dp
        do j=1,k
            if (fit%var_type(j:j)=='c') local_scale(j)=fit%bw(j)
        end do
        a(:,1)=sqrt(w)
        do j=1,k
            a(:,j+1)=a(:,1)*(fit%exog(:,j)-position(j))/local_scale(j)
        end do
        b=a(:,1)*fit%endog
        r=0.0_dp
        q=0.0_dp
        do j=1,p
            v=a(:,j)
            normj=sqrt(sum(v*v))
            do pass=1,2
                do l=1,j-1
                    correction=sum(q(:,l)*v)
                    r(l,j)=r(l,j)+correction
                    v=v-correction*q(:,l)
                end do
            end do
            r(j,j)=sqrt(sum(v*v))
            tolerance=1.0e-12_dp*max(normj,tiny(1.0_dp))
            if (r(j,j)<=tolerance) then
                status=1
                return
            end if
            q(:,j)=v/r(j,j)
        end do
        do j=1,p
            rhs(j)=sum(q(:,j)*b)
        end do
        do i=p,1,-1
            s=rhs(i)
            do j=i+1,p
                s=s-r(i,j)*beta(j)
            end do
            beta(i)=s/r(i,i)
        end do
        value=beta(1)
        gradient=beta(2:p)/local_scale
    end subroutine kernel_reg_at

    function kde_multivariate_fit(x, bw, bw_method, var_type) result(fit)
        !! Continuous KDEMultivariate with Gaussian product kernels; no discrete variables.
        real(dp), intent(in) :: x(:,:)               !! training observations, (n,k)
        real(dp), optional, intent(in) :: bw(:)      !! supplied bandwidths, length k
        character(len=*), optional, intent(in) :: bw_method !! normal_reference, cv_ml, cv_ls
        character(len=*), optional, intent(in) :: var_type !! variable codes 'c', 'u', 'o'; default all c
        type(kde_multivariate_results) :: fit
        integer :: n,k,j
        real(dp) :: mean,sd
        real(dp), allocatable :: start_bw(:)
        integer :: cv_status
        character(len=24) :: method
        n=size(x,1)
        k=size(x,2)
        fit%nobs=n
        fit%k_vars=k
        if (k<1 .or. n<=k) then
            fit%message='KDEMultivariate requires n>k>=1'
            return
        end if
        fit%var_type=repeat('c',k)
        if (present(var_type)) fit%var_type=trim(var_type)
        if (.not.valid_var_type(fit%var_type,k)) then
            fit%message='KDEMultivariate var_type must contain k codes from c, u, o'
            return
        end if
        if (.not.all(ieee_is_finite(x))) then
            fit%message='KDEMultivariate requires finite observations'
            return
        end if
        if (.not.valid_categories(x,fit%var_type)) then
            fit%message='KDEMultivariate ordered variables must use integer category codes'
            return
        end if
        fit%nlevels=count_levels(x,fit%var_type)
        method='normal_reference'
        if (present(bw_method)) method=trim(bw_method)
        if (method/='normal_reference' .and. method/='cv_ml' .and. method/='cv_ls') then
            fit%message="KDE bandwidth method must be 'normal_reference', 'cv_ml', or 'cv_ls'"
            return
        end if
        if (present(bw) .and. method/='normal_reference') then
            fit%message='KDE: provide either fixed bw or cross-validation, not both'
            return
        end if
        if (present(bw)) then
            if (size(bw)/=k) then
                fit%message='KDEMultivariate bw must have k entries'
                return
            end if
            fit%bw=bw
        else
            allocate(fit%bw(k))
            do j=1,k
                mean=sum(x(:,j))/real(n,dp)
                sd=sqrt(sum((x(:,j)-mean)**2)/real(n,dp))
                fit%bw(j)=1.06_dp*sd*real(n,dp)**(-1.0_dp/real(4+k,dp))
            end do
        end if
        if (.not.valid_bandwidths(fit%bw,fit%var_type,fit%nlevels,.false.)) then
            fit%message='KDE continuous h>0; unordered h<=(levels-1)/levels, ordered 0<=h<1'
            return
        end if
        fit%bw_method=method
        if (present(bw)) fit%bw_method='user-specified'
        if (method/='normal_reference') then
            start_bw=fit%bw
            if (method=='cv_ml') then
                call optimize_cv_bandwidth(x,start_bw,2,fit%bw,fit%cv_score,fit%cv_iterations,cv_status, &
                                           var_type=fit%var_type)
            else
                call optimize_cv_bandwidth(x,start_bw,3,fit%bw,fit%cv_score,fit%cv_iterations,cv_status, &
                                           var_type=fit%var_type)
            end if
            if (cv_status/=0) then
                fit%message='KDE bandwidth cross-validation did not converge to a finite minimum'
                return
            end if
        end if
        fit%sample=x
        fit%status=0
        fit%message='OK'
    end function kde_multivariate_fit

    function kde_multivariate_pdf(self, points) result(density)
        !! Gaussian product KDE density at each row of points.
        class(kde_multivariate_results), intent(in) :: self !! fitted KDE
        real(dp), intent(in) :: points(:,:)         !! prediction locations, (m,k)
        real(dp), allocatable :: density(:)          !! KDE pdf values, m
        integer :: m,k,i,j
        real(dp) :: t, z2, d, coeff
        if (self%status/=0 .or. size(points,2)/=self%k_vars) then
            allocate(density(0))
            return
        end if
        if (.not.all(ieee_is_finite(points))) then
            allocate(density(0))
            return
        end if
        m=size(points,1)
        k=self%k_vars
        allocate(density(m))
        if (self%var_type/=repeat('c',k)) then
            do i=1,m
                density(i)=0.0_dp
                do j=1,self%nobs
                    density(i)=density(i)+product_kernel(self%sample(j,:),points(i,:), &
                        self%bw,self%var_type,self%nlevels,.false.)
                end do
            end do
            density=density/real(self%nobs,dp)
            return
        end if
        coeff=1.0_dp/(real(self%nobs,dp)*(sqrt(2.0_dp*pi)**k)*product(self%bw))
        do i=1,m
            t=0.0_dp
            do j=1,self%nobs
                z2=sum(((points(i,:)-self%sample(j,:))/self%bw)**2)
                t=t+exp(-0.5_dp*z2)
            end do
            density(i)=coeff*t
        end do
    end function kde_multivariate_pdf

    function kde_multivariate_cdf(self, points) result(values)
        !! Joint Gaussian product-kernel CDF at each row (m,k).
        class(kde_multivariate_results), intent(in) :: self !! fitted KDE
        real(dp), intent(in) :: points(:,:)         !! evaluation positions (m,k)
        real(dp), allocatable :: values(:)          !! joint CDF values, m
        integer :: m,i,j,l
        real(dp) :: prod_cdf, t
        if (self%status/=0 .or. size(points,2)/=self%k_vars) then
            allocate(values(0))
            return
        end if
        if (.not.all(ieee_is_finite(points))) then
            allocate(values(0))
            return
        end if
        m=size(points,1)
        allocate(values(m))
        if (self%var_type/=repeat('c',self%k_vars)) then
            do i=1,m
                values(i)=0.0_dp
                do j=1,self%nobs
                    values(i)=values(i)+product_cdf(self%sample(j,:),points(i,:),self%sample, &
                        self%bw,self%var_type,self%nlevels)
                end do
            end do
            values=values/real(self%nobs,dp)
            return
        end if
        do i=1,m
            t=0.0_dp
            do j=1,self%nobs
                prod_cdf=1.0_dp
                do l=1,self%k_vars
                    prod_cdf=prod_cdf*0.5_dp*erfc(-(points(i,l)-self%sample(j,l)) &
                                            /(root2*self%bw(l)))
                end do
                t=t+prod_cdf
            end do
            values(i)=t/real(self%nobs,dp)
        end do
    end function kde_multivariate_cdf

    subroutine optimize_cv_bandwidth(x, initial, mode, selected, objective, iterations, status, &
                                     y, reg_type, var_type, n_dependent)
        !! Deterministic Nelder-Mead search in log-bandwidths for mixed kernel models.
        !! Bound search to [initial/25, 25*initial] to avoid singular CV endpoints.
        real(dp), intent(in) :: x(:,:)         !! predictors or KDE sample, shape (n,k)
        real(dp), intent(in) :: initial(:)     !! positive normal-reference starting bandwidths
        integer, intent(in) :: mode           !! 1 regression LS; 2/3 KDE ML/LS; 4/5 conditional ML/LS
        real(dp), allocatable, intent(out) :: selected(:) !! selected bandwidths (k)
        real(dp), intent(out) :: objective     !! minimized objective function value
        integer, intent(out) :: iterations    !! number of Nelder-Mead iterations
        integer, intent(out) :: status        !! 0 converged; 1 unsuccessful
        real(dp), optional, intent(in) :: y(:) !! response for regression
        character(len=*), optional, intent(in) :: reg_type !! regression type ('lc' or 'll')
        character(len=*), optional, intent(in) :: var_type !! mixed categorical type codes
        integer, optional, intent(in) :: n_dependent !! dependent dimensions for conditional KDE (mode 4,5)
        integer :: k,j,it,n
        real(dp), allocatable :: verts(:,:), f(:), centroid(:), xr(:), xe(:), xc(:)
        real(dp), allocatable :: lower(:),upper(:),temp(:)
        real(dp) :: fr,fe,fc,spreadx, cap
        integer, allocatable :: levels(:)
        k=size(initial)
        n=k+1
        allocate(verts(k,n),f(n),centroid(k),xr(k),xe(k),xc(k),lower(k),upper(k),temp(k))
        status=1
        iterations=0
        lower=log(max(initial,1.0e-6_dp))-log(25.0_dp)
        upper=log(max(initial,1.0e-6_dp))+log(25.0_dp)
        if (present(var_type)) then
            levels=count_levels(x,var_type)
            do j=1,k
                if (var_type(j:j)=='c') cycle
                cap=1.0_dp
                if (var_type(j:j)=='u') then
                    cap=real(levels(j)-1,dp)/real(levels(j),dp)
                else
                    cap=1.0_dp-1.0e-10_dp
                end if
                lower(j)=log(1.0e-7_dp)
                upper(j)=log(cap)
            end do
        end if
        verts(:,1)=max(lower+1.0e-6_dp,min(upper-1.0e-6_dp,log(max(initial,1.0e-6_dp))))
        do j=2,n
            verts(:,j)=verts(:,1)
            verts(j-1,j)=min(upper(j-1)-1.0e-7_dp,verts(j-1,j)+0.20_dp)
        end do
        do j=1,n
            f(j)=score(verts(:,j))
        end do
        do it=1,450
            iterations=it
            call order_simplex(verts,f)
            spreadx=0.0_dp
            do j=2,n
                spreadx=max(spreadx,maxval(abs(verts(:,j)-verts(:,1))))
            end do
            if (spreadx<1.0e-6_dp .and. &
                maxval(abs(f(2:n)-f(1)))<1.0e-8_dp*max(1.0_dp,abs(f(1)))) then
                status=0
                exit
            end if
            centroid=sum(verts(:,1:k),dim=2)/real(k,dp)
            xr=2.0_dp*centroid-verts(:,n)
            fr=score(xr)
            if (fr<f(1)) then
                xe=centroid+2.0_dp*(xr-centroid)
                fe=score(xe)
                if (fe<fr) then
                    verts(:,n)=xe
                    f(n)=fe
                else
                    verts(:,n)=xr
                    f(n)=fr
                end if
            else if (fr<f(k)) then
                verts(:,n)=xr
                f(n)=fr
            else
                if (fr<f(n)) then
                    xc=centroid+0.5_dp*(xr-centroid)
                else
                    xc=centroid+0.5_dp*(verts(:,n)-centroid)
                end if
                fc=score(xc)
                if (fc<min(fr,f(n))) then
                    verts(:,n)=xc
                    f(n)=fc
                else
                    do j=2,n
                        verts(:,j)=verts(:,1)+0.5_dp*(verts(:,j)-verts(:,1))
                        f(j)=score(verts(:,j))
                    end do
                end if
            end if
        end do
        call order_simplex(verts,f)
        selected=exp(verts(:,1))
        objective=f(1)
        if (.not.ieee_is_finite(objective) .or. objective>=huge(1.0_dp)/8.0_dp) status=1
    contains
        function score(v) result(val)
            real(dp), intent(in) :: v(:) !! candidate log bandwidths
            real(dp) :: val
            if (any(v<lower) .or. any(v>upper)) then
                val=huge(1.0_dp)/4.0_dp
                return
            end if
            if (mode==1) then
                if (.not.present(y) .or. .not.present(reg_type)) then
                    val=huge(1.0_dp)/4.0_dp
                else
                    val=kernel_reg_cv_score(y,x,exp(v),reg_type,var_type)
                end if
            else if (mode==4 .or. mode==5) then
                if (.not.present(n_dependent) .or. .not.present(var_type)) then
                    val=huge(1.0_dp)/4.0_dp
                else
                    val=conditional_cv_score(x,exp(v),mode,n_dependent,var_type)
                end if
            else
                val=kde_cv_score(x,exp(v),mode,var_type)
            end if
        end function score
    end subroutine optimize_cv_bandwidth

    subroutine order_simplex(vertices, f)
        !! Sort columns by ascending objective value, preserving vertex/score pairing.
        real(dp), intent(inout) :: vertices(:,:) !! simplex vertices (k,k+1)
        real(dp), intent(inout) :: f(:)          !! objective values for each vertex
        real(dp) :: swapf
        real(dp) :: swapv(size(vertices,1))
        integer :: j,k,l
        do j=1,size(f)-1
            l=j
            do k=j+1,size(f)
                if (f(k)<f(l)) l=k
            end do
            if (l/=j) then
                swapf=f(j)
                f(j)=f(l)
                f(l)=swapf
                swapv=vertices(:,j)
                vertices(:,j)=vertices(:,l)
                vertices(:,l)=swapv
            end if
        end do
    end subroutine order_simplex

    function kernel_reg_cv_score(y,x,h,reg_type,var_type) result(cv)
        !! Leave-one-out squared prediction error, matching KernelReg CV-LS objective.
        real(dp), intent(in) :: y(:)           !! responses (n)
        real(dp), intent(in) :: x(:,:)         !! predictors (n,k)
        real(dp), intent(in) :: h(:)           !! candidate Gaussian bandwidths (k)
        character(len=*), intent(in) :: reg_type !! local linear or local constant
        character(len=*), optional, intent(in) :: var_type !! mixed variable types
        real(dp) :: cv, estimate
        real(dp) :: gradient(size(h))
        type(kernel_reg_results) :: tmp
        integer :: i,stat
        tmp%nobs=size(y)
        tmp%k_vars=size(h)
        tmp%bw=h
        tmp%exog=x
        tmp%endog=y
        tmp%reg_type=reg_type
        tmp%var_type=repeat('c',size(h))
        if (present(var_type)) tmp%var_type=var_type
        tmp%nlevels=count_levels(x,tmp%var_type)
        cv=0.0_dp
        do i=1,size(y)
            call kernel_reg_at(tmp,x(i,:),estimate,gradient,stat,omit=i)
            if (stat/=0 .or. .not.ieee_is_finite(estimate)) then
                cv=huge(1.0_dp)/4.0_dp
                return
            end if
            cv=cv+(y(i)-estimate)**2
        end do
        cv=cv/real(size(y),dp)
    end function kernel_reg_cv_score

    function kde_cv_score(x,h,mode,var_type) result(cv)
        !! Exact continuous Gaussian product KDE LOO likelihood or integrated-square error.
        !! mode=2: negative LOO log sum of unnormalized KDE kernels (statsmodels convention).
        !! mode=3: least-squares CV using Gaussian convolution.
        real(dp), intent(in) :: x(:,:)          !! observed points (n,k)
        real(dp), intent(in) :: h(:)            !! positive candidate bandwidths (k)
        integer, intent(in) :: mode             !! 2 CV-ML; 3 CV-LS
        character(len=*), optional, intent(in) :: var_type !! codes c/u/o
        real(dp) :: cv, z2, kernel_sum, m
        real(dp) :: convsum, gausssum, coeff, convcoeff
        integer :: n,k,i,j
        n=size(x,1)
        k=size(x,2)
        cv=0.0_dp
        if (present(var_type)) then
            if (var_type/=repeat('c',k)) then
                cv=kde_mixed_cv_score(x,h,mode,var_type)
                return
            end if
        end if
        if (mode==2) then
            do i=1,n
                m=-huge(1.0_dp)
                do j=1,n
                    if (j==i) cycle
                    z2=-0.5_dp*sum(((x(i,:)-x(j,:))/h)**2)
                    m=max(m,z2)
                end do
                kernel_sum=0.0_dp
                do j=1,n
                    if (j==i) cycle
                    z2=-0.5_dp*sum(((x(i,:)-x(j,:))/h)**2)
                    kernel_sum=kernel_sum+exp(z2-m)
                end do
                cv=cv-m-log(kernel_sum)
            end do
            cv=cv+real(n,dp)*(real(k,dp)*0.5_dp*log(2.0_dp*pi)+sum(log(h)))
        else
            gausssum=0.0_dp
            convsum=0.0_dp
            do i=1,n
                do j=1,i-1
                    z2=sum(((x(i,:)-x(j,:))/h)**2)
                    gausssum=gausssum+exp(-0.5_dp*z2)
                    convsum=convsum+exp(-0.25_dp*z2)
                end do
            end do
            coeff=1.0_dp/((sqrt(2.0_dp*pi)**k)*product(h))
            convcoeff=1.0_dp/((2.0_dp*sqrt(pi))**k*product(h))
            cv=convcoeff*(real(n,dp)+2.0_dp*convsum)/real(n*n,dp) &
                -4.0_dp*coeff*gausssum/real(n*(n-1),dp)
        end if
        if (.not.ieee_is_finite(cv)) cv=huge(1.0_dp)/4.0_dp
    end function kde_cv_score

    logical function valid_var_type(codes,k) result(ok)
        character(len=*), intent(in) :: codes  !! codes from c, u, o, one per variable
        integer, intent(in) :: k               !! number of predictor columns
        integer :: j
        ok=.false.
        if (len(codes)/=k) return
        do j=1,k
            if (index('cuo',codes(j:j))==0) return
        end do
        ok=.true.
    end function valid_var_type

    logical function valid_categories(data,codes) result(ok)
        real(dp), intent(in) :: data(:,:) !! predictor rows
        character(len=*), intent(in) :: codes !! type codes
        integer :: j
        ok=.true.
        do j=1,size(data,2)
            if (codes(j:j)=='o') then
                if (any(abs(data(:,j)-anint(data(:,j)))>1.0e-10_dp)) ok=.false.
            end if
        end do
    end function valid_categories

    function count_levels(data,codes) result(levels)
        real(dp), intent(in) :: data(:,:) !! observations (n,k)
        character(len=*), intent(in) :: codes !! types (k)
        integer, allocatable :: levels(:) !! unique observed level counts, continuous=0
        integer :: j,i,m
        allocate(levels(size(data,2)))
        levels=0
        do j=1,size(data,2)
            if (codes(j:j)=='c') cycle
            do i=1,size(data,1)
                m=i-1
                if (m>0) then
                    if (any(data(1:m,j)==data(i,j))) cycle
                end if
                levels(j)=levels(j)+1
            end do
        end do
    end function count_levels

    logical function valid_bandwidths(bw,codes,levels,regression) result(ok)
        real(dp), intent(in) :: bw(:) !! bandwidths (k)
        character(len=*), intent(in) :: codes !! kernel types
        integer, intent(in) :: levels(:) !! observed category counts
        logical, intent(in) :: regression !! regression versus density kernels
        integer :: j
        real(dp) :: cap
        ok=.false.
        if (.not.all(ieee_is_finite(bw))) return
        do j=1,size(bw)
            select case (codes(j:j))
            case ('c')
                if (bw(j)<=0.0_dp) return
            case ('u')
                if (levels(j)<2 .or. bw(j)<0.0_dp) return
                cap=1.0_dp
                if (.not.regression) cap=real(levels(j)-1,dp)/real(levels(j),dp)
                if (bw(j)>cap) return
            case ('o')
                if (levels(j)<2 .or. bw(j)<0.0_dp .or. bw(j)>=1.0_dp) return
            end select
        end do
        ok=.true.
    end function valid_bandwidths

    real(dp) function discrete_kernel(code,difference,h,levels,regression) result(value)
        character(len=1), intent(in) :: code !! u or o
        real(dp), intent(in) :: difference !! |training - evaluation category|
        real(dp), intent(in) :: h !! discrete bandwidth (0<=h<=1)
        integer, intent(in) :: levels !! number of observed levels for unordered KDE
        logical, intent(in) :: regression !! use Li-Racine regression kernels
        value=0.0_dp
        if (regression) then
            if (code=='u') then
                if (difference==0.0_dp) then
                    value=1.0_dp
                else
                    value=h
                end if
            else
                value=h**difference
            end if
        else
            if (difference==0.0_dp) then
                value=1.0_dp-h
            else if (code=='u') then
                value=h/real(levels-1,dp)
            else
                value=0.5_dp*(1.0_dp-h)*h**difference
            end if
        end if
    end function discrete_kernel

    real(dp) function product_kernel(sample_point,position,bw,codes,levels,regression) result(value)
        real(dp), intent(in) :: sample_point(:) !! training row
        real(dp), intent(in) :: position(:) !! evaluation point
        real(dp), intent(in) :: bw(:) !! bandwidth (k)
        character(len=*), intent(in) :: codes !! c/u/o
        integer, intent(in) :: levels(:) !! levels per categorical variable
        logical, intent(in) :: regression !! regression or KDE
        integer :: j
        real(dp) :: dist
        value=1.0_dp
        do j=1,size(bw)
            dist=abs(sample_point(j)-position(j))
            if (codes(j:j)=='c') then
                value=value*exp(-0.5_dp*(dist/bw(j))**2)
                if (.not.regression) value=value/(sqrt(2.0_dp*pi)*bw(j))
            else
                value=value*discrete_kernel(codes(j:j),dist,bw(j),levels(j),regression)
            end if
        end do
    end function product_kernel

    real(dp) function product_cdf(sample_point,position,sample,bw,codes,levels) result(value)
        real(dp), intent(in) :: sample_point(:) !! training row (k)
        real(dp), intent(in) :: position(:) !! evaluation row (k)
        real(dp), intent(in) :: sample(:,:) !! all training data (n,k), for observed category support
        real(dp), intent(in) :: bw(:) !! bandwidths
        character(len=*), intent(in) :: codes !! c/u/o
        integer, intent(in) :: levels(:) !! categorical counts
        integer :: j,t
        real(dp) :: contribution
        value=1.0_dp
        do j=1,size(bw)
            if (codes(j:j)=='c') then
                contribution=0.5_dp*erfc(-(position(j)-sample_point(j))/(root2*bw(j)))
            else
                contribution=0.0_dp
                do t=1,size(sample,1)
                    if (sample(t,j)>position(j)) cycle
                    if (t>1) then
                        if (any(sample(1:t-1,j)==sample(t,j))) cycle
                    end if
                    contribution=contribution+discrete_kernel(codes(j:j), &
                        abs(sample_point(j)-sample(t,j)),bw(j),levels(j),.false.)
                end do
            end if
            value=value*contribution
        end do
    end function product_cdf

    real(dp) function kde_mixed_cv_score(x,h,mode,codes) result(cv)
        !! LOO likelihood and exact mixed-kernel LSCV with categorical support summation.
        real(dp), intent(in) :: x(:,:) !! training observations (n,k)
        real(dp), intent(in) :: h(:) !! kernel bandwidths (k)
        integer, intent(in) :: mode !! 2 ML or 3 LS
        character(len=*), intent(in) :: codes !! kernel types
        integer, allocatable :: levels(:)
        integer :: n,k,i,j,l,t
        real(dp) :: ker_sum, pair, conv, one_dim, term, total_conv, total_k
        n=size(x,1)
        k=size(x,2)
        levels=count_levels(x,codes)
        cv=0.0_dp
        if (mode==2) then
            do i=1,n
                ker_sum=0.0_dp
                do j=1,n
                    if (i==j) cycle
                    ker_sum=ker_sum+product_kernel(x(j,:),x(i,:),h,codes,levels,.false.)
                end do
                if (ker_sum<=tiny(1.0_dp)) then
                    cv=huge(1.0_dp)/4.0_dp
                    return
                end if
                cv=cv-log(ker_sum)
            end do
        else
            total_conv=0.0_dp
            total_k=0.0_dp
            do i=1,n
                do j=1,n
                    conv=1.0_dp
                    do l=1,k
                        if (codes(l:l)=='c') then
                            term=(x(i,l)-x(j,l))/h(l)
                            one_dim=exp(-0.25_dp*term*term)/(2.0_dp*sqrt(pi)*h(l))
                        else
                            one_dim=0.0_dp
                            do t=1,n
                                if (t>1) then
                                    if (any(x(1:t-1,l)==x(t,l))) cycle
                                end if
                                one_dim=one_dim+discrete_kernel(codes(l:l), &
                                    abs(x(i,l)-x(t,l)),h(l),levels(l),.false.) * &
                                    discrete_kernel(codes(l:l), &
                                    abs(x(j,l)-x(t,l)),h(l),levels(l),.false.)
                            end do
                        end if
                        conv=conv*one_dim
                    end do
                    total_conv=total_conv+conv
                    if (i==j) cycle
                    pair=product_kernel(x(j,:),x(i,:),h,codes,levels,.false.)
                    total_k=total_k+pair
                end do
            end do
            cv=total_conv/real(n*n,dp)-2.0_dp*total_k/real(n*(n-1),dp)
        end if
        if (.not.ieee_is_finite(cv)) cv=huge(1.0_dp)/4.0_dp
    end function kde_mixed_cv_score


    real(dp) function conditional_cv_score(data,h,mode,ndep,codes) result(cv)
        !! Exact leave-one-out conditional log likelihood (mode 4) or integrated-square CV (mode 5).
        !! The CV-LS convolution is calculated over the observed categorical support,
        !! matching statsmodels' KDEMultivariateConditional.imse convention.
        real(dp), intent(in) :: data(:,:)      !! training joint rows, dependent columns first
        real(dp), intent(in) :: h(:)            !! joint bandwidths
        integer, intent(in) :: mode            !! 4 CV-ML; 5 CV-LS
        integer, intent(in) :: ndep            !! number of dependent variables
        character(len=*), intent(in) :: codes  !! joint type codes
        real(dp), allocatable :: wx(:)
        integer, allocatable :: levels(:)
        integer :: n,nind,i,j,l,k,t
        real(dp) :: sx,sxy,conv,v,delta,term,g
        n=size(data,1)
        nind=size(data,2)-ndep
        cv=0.0_dp
        if (ndep<1 .or. nind<1 .or. mode<4 .or. mode>5) then
            cv=huge(1.0_dp)/4.0_dp
            return
        end if
        levels=count_levels(data,codes)
        allocate(wx(n))
        do i=1,n
            wx=0.0_dp
            sx=0.0_dp
            sxy=0.0_dp
            do j=1,n
                if (j==i) cycle
                wx(j)=product_kernel(data(j,ndep+1:),data(i,ndep+1:), &
                       h(ndep+1:),codes(ndep+1:),levels(ndep+1:),.false.)
                sx=sx+wx(j)
                sxy=sxy+wx(j)*product_kernel(data(j,:ndep),data(i,:ndep), &
                       h(:ndep),codes(:ndep),levels(:ndep),.false.)
            end do
            if (sx<=tiny(1.0_dp) .or. sxy<=tiny(1.0_dp)) then
                cv=huge(1.0_dp)/4.0_dp
                return
            end if
            if (mode==4) then
                cv=cv-log(sxy/sx)
            else
                g=0.0_dp
                do j=1,n
                    if (j==i) cycle
                    do k=1,n
                        if (k==i) cycle
                        conv=1.0_dp
                        do l=1,ndep
                            delta=abs(data(j,l)-data(k,l))
                            if (codes(l:l)=='c') then
                                term=exp(-0.25_dp*(delta/h(l))**2)/(2.0_dp*sqrt(pi)*h(l))
                            else
                                term=0.0_dp
                                do t=1,n
                                    if (t>1) then
                                        if (any(data(1:t-1,l)==data(t,l))) cycle
                                    end if
                                    term=term+discrete_kernel(codes(l:l), &
                                        abs(data(j,l)-data(t,l)),h(l),levels(l),.false.) * &
                                        discrete_kernel(codes(l:l), &
                                        abs(data(k,l)-data(t,l)),h(l),levels(l),.false.)
                                end do
                            end if
                            conv=conv*term
                        end do
                        g=g+wx(j)*wx(k)*conv
                    end do
                end do
                cv=cv+g/(sx*sx)-2.0_dp*sxy/sx
            end if
        end do
        if (mode==5) cv=cv/real(n,dp)
        if (.not.ieee_is_finite(cv)) cv=huge(1.0_dp)/4.0_dp
    end function conditional_cv_score

end module statsmodels_kernel
