! SPDX-License-Identifier: MIT
! Independent Fortran implementation of the Kaplan-Meier reweighted
! local-linear nonparametric regression in statsmodels' KernelCensoredReg.
! Uses the observed=min(latent, censor_value) censoring convention and
! finite Gaussian-product kernels for continuous predictors.
! The local-constant estimator is also weighted (unlike an oversight in
! the legacy statsmodels 0.14.6 local-constant implementation).
module statsmodels_kernel_censored_regression
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_kernel_regression, only : psd_pseudoinverse_solve
    implicit none
    private
    integer, parameter :: dp=real64
    public :: censored_kernel_fit, censored_kernel_cv, censored_kernel_bandwidth
    public :: censored_kernel_fit_auto, censored_kernel_results, censored_kernel_cv_results
    public :: censored_kernel_bandwidth_results, censored_kernel_weights

    type :: censored_kernel_results
        real(dp), allocatable :: mean(:)               !! Conditional means (npred)
        real(dp), allocatable :: marginal_effects(:,:) !! Local slopes (npred, k)
        real(dp), allocatable :: bandwidth(:)          !! Positive Gaussian bandwidths (k)
        real(dp), allocatable :: censor_weights(:)     !! Kaplan-Meier masses, original row order
        real(dp) :: censor_value=0.0_dp                !! Observed censoring threshold
        real(dp) :: cv_ls=0.0_dp                       !! Optional bandwidth CV criterion
        integer :: nobs=0                             !! Observations (n)
        integer :: nvars=0                            !! Number of continuous predictors (k)
        integer :: npred=0                            !! Number of evaluation points
        integer :: status=1                           !! 0 success; nonzero invalid input/fit
        character(len=180) :: message='Not fitted'     !! Error or success message
        character(len=2) :: reg_type='ll'              !! 'll' local linear, 'lc' local constant
    end type censored_kernel_results

    type :: censored_kernel_cv_results
        real(dp) :: cv_ls=0.0_dp                       !! Leave-one-out squared error
        integer :: status=1                           !! 0 when successful
        character(len=180) :: message='Not evaluated'
    end type censored_kernel_cv_results

    type :: censored_kernel_bandwidth_results
        real(dp), allocatable :: bandwidth(:)          !! Selected positive bandwidth vector
        real(dp) :: objective=0.0_dp                   !! Leave-one-out CV squared error
        integer :: evaluations=0                       !! Criterion function evaluations
        integer :: iterations=0                        !! Coordinate-sweep iterations
        integer :: status=1                            !! 0 when successful
        character(len=180) :: message='Not evaluated'
    end type censored_kernel_bandwidth_results

    interface censored_kernel_fit
        module procedure fit_matrix, fit_vector
    end interface
    interface censored_kernel_cv
        module procedure cv_matrix, cv_vector
    end interface
    interface censored_kernel_bandwidth
        module procedure bandwidth_matrix, bandwidth_vector
    end interface
    interface censored_kernel_fit_auto
        module procedure fit_auto_matrix, fit_auto_vector
    end interface

contains

    subroutine censored_kernel_weights(y, censor_value, weights, status)
        !! Compute Kaplan-Meier failure masses, returned in original observation order.
        !! If censor_value is absent, each observation receives 1/n.
        real(dp), intent(in) :: y(:)                   !! Observed responses, length n
        real(dp), intent(in), optional :: censor_value !! Censoring at this exact observed value
        real(dp), allocatable, intent(out) :: weights(:) !! Event masses in original ordering
        integer, intent(out) :: status                 !! 0 for valid weights, else 1
        integer, allocatable :: idx(:)
        integer :: n, i, j, key, nrisk
        real(dp) :: survival, mass
        n=size(y)
        status=1
        allocate(weights(n))
        weights=0.0_dp
        if (n<2) return
        if (.not.all(ieee_is_finite(y))) return
        if (present(censor_value)) then
            if (.not.ieee_is_finite(censor_value)) return
        else
            weights=1.0_dp/real(n,dp)
            status=0
            return
        end if
        allocate(idx(n))
        idx=[(i,i=1,n)]
        ! Stable insertion sort (ties have identical censor indicators).
        do i=2,n
            key=idx(i)
            j=i-1
            do while(j>=1)
                if (y(idx(j))<=y(key)) exit
                idx(j+1)=idx(j)
                j=j-1
            end do
            idx(j+1)=key
        end do
        survival=1.0_dp
        do i=1,n
            nrisk=n-i+1
            if (y(idx(i))==censor_value) cycle
            mass=survival/real(nrisk,dp)
            weights(idx(i))=mass
            survival=survival-mass
        end do
        if (sum(weights)<=0.0_dp .or. .not.all(ieee_is_finite(weights))) return
        status=0
    end subroutine censored_kernel_weights

    function fit_vector(y,x,bw,censor_value,reg_type,xvals) result(out)
        real(dp), intent(in) :: y(:)                   !! Observed outcomes (n)
        real(dp), intent(in) :: x(:)                   !! One continuous predictor (n)
        real(dp), intent(in) :: bw                     !! Positive Gaussian bandwidth
        real(dp), optional, intent(in) :: censor_value !! Exact censored outcome, if any
        character(len=*), optional, intent(in) :: reg_type !! 'll' default, or 'lc'
        real(dp), optional, intent(in) :: xvals(:)     !! Prediction locations, if any
        type(censored_kernel_results) :: out
        if (present(xvals)) then
            out=fit_matrix(y,reshape(x,[size(x),1]),[bw],censor_value,reg_type, &
                           reshape(xvals,[size(xvals),1]))
        else
            out=fit_matrix(y,reshape(x,[size(x),1]),[bw],censor_value,reg_type)
        end if
    end function fit_vector

    function fit_matrix(y,x,bw,censor_value,reg_type,xvals) result(out)
        !! Kaplan-Meier weighted local-linear or local-constant conditional means.
        real(dp), intent(in) :: y(:)                   !! Observed outcomes (n)
        real(dp), intent(in) :: x(:,:)                 !! Continuous predictors (n,k)
        real(dp), intent(in) :: bw(:)                  !! Positive Gaussian bandwidths (k)
        real(dp), optional, intent(in) :: censor_value !! Observed censor value, if any
        character(len=*), optional, intent(in) :: reg_type !! 'll' default, or 'lc'
        real(dp), optional, intent(in) :: xvals(:,:)   !! Prediction coordinates (m,k)
        type(censored_kernel_results) :: out
        integer :: n,k,m,i,st
        character(len=2) :: method
        n=size(y); k=size(x,2); m=n
        out%nobs=n; out%nvars=k
        method='ll'
        if (present(reg_type)) method=reg_type
        out%reg_type=method
        out%message='Expected finite y(n), x(n,k), positive bw(k), and n>=2'
        if (.not.valid_input(y,x,bw,method)) return
        if (present(xvals)) then
            m=size(xvals,1)
            out%message='Prediction matrix must have k columns and finite entries'
            if (size(xvals,2)/=k .or. m<0) return
            if (.not.all(ieee_is_finite(xvals))) return
        end if
        out%message='Censoring threshold must be finite'
        if (present(censor_value)) then
            if (.not.ieee_is_finite(censor_value)) return
            out%censor_value=censor_value
        end if
        out%message='Censoring weights cannot be computed; at least one outcome must be uncensored'
        call censored_kernel_weights(y,censor_value,out%censor_weights,st)
        if (st/=0) return
        out%bandwidth=bw
        out%npred=m
        allocate(out%mean(m),out%marginal_effects(m,k))
        do i=1,m
            if (present(xvals)) then
                call local_fit(y,x,bw,out%censor_weights,xvals(i,:),0,method, &
                               out%mean(i),out%marginal_effects(i,:),st)
            else
                call local_fit(y,x,bw,out%censor_weights,x(i,:),0,method, &
                               out%mean(i),out%marginal_effects(i,:),st)
            end if
            if (st/=0) then
                out%message='Nonfinite or singular kernel-weighted local regression'
                return
            end if
        end do
        out%status=0
        out%message='OK'
    end function fit_matrix

    function cv_vector(y,x,bw,censor_value,reg_type) result(out)
        real(dp), intent(in) :: y(:)                  !! Observed responses (n)
        real(dp), intent(in) :: x(:)                  !! Single predictor (n)
        real(dp), intent(in) :: bw                    !! Positive bandwidth
        real(dp), optional, intent(in) :: censor_value !! Exact censored value
        character(len=*), optional, intent(in) :: reg_type !! 'll' or 'lc'
        type(censored_kernel_cv_results) :: out
        out=cv_matrix(y,reshape(x,[size(x),1]),[bw],censor_value,reg_type)
    end function cv_vector

    function cv_matrix(y,x,bw,censor_value,reg_type) result(out)
        !! Leave-one-out CV (same observation weights as full-data Kaplan-Meier).
        real(dp), intent(in) :: y(:)                  !! Observed responses (n)
        real(dp), intent(in) :: x(:,:)                !! Continuous predictors (n,k)
        real(dp), intent(in) :: bw(:)                 !! Positive bandwidths (k)
        real(dp), optional, intent(in) :: censor_value !! Exact censored value
        character(len=*), optional, intent(in) :: reg_type !! 'll' default, 'lc'
        type(censored_kernel_cv_results) :: out
        real(dp), allocatable :: weights(:), effects(:)
        real(dp) :: mean
        integer :: n,k,i,st
        character(len=2) :: method
        n=size(y); k=size(x,2)
        method='ll'
        if (present(reg_type)) method=reg_type
        out%message='Invalid response, predictors, bandwidth, or regression type'
        if (.not.valid_input(y,x,bw,method) .or. n<k+3) return
        if (present(censor_value)) then
            if (.not.ieee_is_finite(censor_value)) return
        end if
        call censored_kernel_weights(y,censor_value,weights,st)
        if (st/=0) then
            out%message='Cannot compute censoring weights'
            return
        end if
        allocate(effects(k))
        do i=1,n
            call local_fit(y,x,bw,weights,x(i,:),i,method,mean,effects,st)
            if (st/=0) then
                out%message='A leave-one-out local fit failed'
                return
            end if
            out%cv_ls=out%cv_ls+(y(i)-mean)**2/real(n,dp)
        end do
        if (.not.ieee_is_finite(out%cv_ls)) return
        out%status=0
        out%message='OK'
    end function cv_matrix

    function bandwidth_vector(y,x,censor_value,reg_type,initial_bw,max_iterations) result(out)
        real(dp), intent(in) :: y(:)                    !! Observed responses
        real(dp), intent(in) :: x(:)                    !! Continuous predictor
        real(dp), optional, intent(in) :: censor_value  !! Censoring threshold
        character(len=*), optional, intent(in) :: reg_type !! 'll' or 'lc'
        real(dp), optional, intent(in) :: initial_bw     !! Initial positive bandwidth
        integer, optional, intent(in) :: max_iterations !! Coordinate sweeps, default four
        type(censored_kernel_bandwidth_results) :: out
        if (present(initial_bw)) then
            out=bandwidth_matrix(y,reshape(x,[size(x),1]),censor_value,reg_type,[initial_bw],max_iterations)
        else
            out=bandwidth_matrix(y,reshape(x,[size(x),1]),censor_value,reg_type,max_iterations=max_iterations)
        end if
    end function bandwidth_vector

    function bandwidth_matrix(y,x,censor_value,reg_type,initial_bw,max_iterations) result(out)
        !! Coordinate golden-section minimization of LOO CV in log-bandwidth.
        !! This is an optimizer choice, not a claim of identical optimizer trajectories
        !! to statsmodels' scipy.optimize-based bandwidth selection.
        real(dp), intent(in) :: y(:)                  !! Observed responses (n)
        real(dp), intent(in) :: x(:,:)                !! Continuous predictors (n,k)
        real(dp), optional, intent(in) :: censor_value !! Censoring threshold
        character(len=*), optional, intent(in) :: reg_type !! 'll' or 'lc'
        real(dp), optional, intent(in) :: initial_bw(:) !! Initial positive bandwidth per column
        integer, optional, intent(in) :: max_iterations !! Sweeps, default four
        type(censored_kernel_bandwidth_results) :: out
        type(censored_kernel_cv_results) :: cv
        real(dp), allocatable :: bw(:), trial(:)
        real(dp) :: a,b,c,d,fc,fd,baseline,chosen,spread,meanx,best,phi
        integer :: n,k,i,j,it,itermax
        character(len=2) :: method
        n=size(y); k=size(x,2)
        method='ll'
        if (present(reg_type)) method=reg_type
        out%message='Invalid input for bandwidth search'
        if (n<k+4 .or. k<1 .or. size(x,1)/=n .or. .not.all(ieee_is_finite(y)) .or. &
            .not.all(ieee_is_finite(x))) return
        if (method/='ll' .and. method/='lc') return
        itermax=4
        if (present(max_iterations)) itermax=max_iterations
        if (itermax<1 .or. itermax>100) return
        allocate(bw(k),trial(k))
        do j=1,k
            meanx=sum(x(:,j))/real(n,dp)
            spread=sqrt(sum((x(:,j)-meanx)**2)/real(n,dp))
            if (spread<=0.0_dp .or. .not.ieee_is_finite(spread)) return
            bw(j)=1.06_dp*spread*real(n,dp)**(-0.2_dp)
        end do
        if (present(initial_bw)) then
            if (size(initial_bw)/=k) return
            if (.not.all(ieee_is_finite(initial_bw))) return
            if (any(initial_bw<=0.0_dp)) return
            bw=initial_bw
        end if
        cv=cv_matrix(y,x,bw,censor_value,method)
        out%evaluations=out%evaluations+1
        if (cv%status/=0) then
            out%message='Invalid initial bandwidth or failed LOO fit'
            return
        end if
        best=cv%cv_ls
        trial=bw
        phi=(sqrt(5.0_dp)-1.0_dp)/2.0_dp
        do it=1,itermax
            baseline=best
            do j=1,k
                ! Relative bandwidth range, containing current bandwidth.
                a=log(bw(j))-log(3.5_dp)
                b=log(bw(j))+log(3.5_dp)
                c=b-phi*(b-a)
                d=a+phi*(b-a)
                call eval_log_bw(c,fc)
                call eval_log_bw(d,fd)
                do i=1,23
                    if (fc<=fd) then
                        b=d; d=c; fd=fc
                        c=b-phi*(b-a)
                        call eval_log_bw(c,fc)
                    else
                        a=c; c=d; fc=fd
                        d=a+phi*(b-a)
                        call eval_log_bw(d,fd)
                    end if
                end do
                if (fc<fd) then
                    chosen=c
                else
                    chosen=d
                end if
                call eval_log_bw(chosen,fc)
                if (fc<best) then
                    best=fc
                    bw(j)=exp(chosen)
                end if
            end do
            out%iterations=it
            if (abs(baseline-best)<=1.0e-7_dp*(1.0_dp+abs(baseline))) exit
        end do
        out%bandwidth=bw
        out%objective=best
        out%status=0
        out%message='OK'
    contains
        subroutine eval_log_bw(logbw,objective)
            real(dp), intent(in) :: logbw              !! Trial log bandwidth for coordinate j
            real(dp), intent(out) :: objective          !! CV objective or huge on failure
            type(censored_kernel_cv_results) :: evaluation
            trial=bw
            trial(j)=exp(logbw)
            evaluation=cv_matrix(y,x,trial,censor_value,method)
            out%evaluations=out%evaluations+1
            objective=huge(1.0_dp)
            if (evaluation%status==0) objective=evaluation%cv_ls
        end subroutine eval_log_bw
    end function bandwidth_matrix

    function fit_auto_vector(y,x,censor_value,reg_type,xvals,initial_bw,max_iterations) result(out)
        real(dp), intent(in) :: y(:)                   !! Observed outcomes (n)
        real(dp), intent(in) :: x(:)                   !! Single predictor (n)
        real(dp), optional, intent(in) :: censor_value !! Censoring threshold
        character(len=*), optional, intent(in) :: reg_type !! 'll' or 'lc'
        real(dp), optional, intent(in) :: xvals(:)     !! Prediction coordinates
        real(dp), optional, intent(in) :: initial_bw   !! Search starting bandwidth
        integer, optional, intent(in) :: max_iterations !! Search coordinate sweeps
        type(censored_kernel_results) :: out
        type(censored_kernel_bandwidth_results) :: selection
        selection=bandwidth_vector(y,x,censor_value,reg_type,initial_bw,max_iterations)
        out%message=selection%message
        if (selection%status/=0) return
        out=fit_vector(y,x,selection%bandwidth(1),censor_value,reg_type,xvals)
        out%cv_ls=selection%objective
    end function fit_auto_vector

    function fit_auto_matrix(y,x,censor_value,reg_type,xvals,initial_bw,max_iterations) result(out)
        real(dp), intent(in) :: y(:)                   !! Observed outcomes (n)
        real(dp), intent(in) :: x(:,:)                 !! Continuous predictors (n,k)
        real(dp), optional, intent(in) :: censor_value !! Censoring threshold
        character(len=*), optional, intent(in) :: reg_type !! 'll' or 'lc'
        real(dp), optional, intent(in) :: xvals(:,:)   !! Prediction coordinates
        real(dp), optional, intent(in) :: initial_bw(:) !! Starting bandwidths
        integer, optional, intent(in) :: max_iterations !! Coordinate sweeps
        type(censored_kernel_results) :: out
        type(censored_kernel_bandwidth_results) :: selection
        selection=bandwidth_matrix(y,x,censor_value,reg_type,initial_bw,max_iterations)
        out%message=selection%message
        if (selection%status/=0) return
        out=fit_matrix(y,x,selection%bandwidth,censor_value,reg_type,xvals)
        out%cv_ls=selection%objective
    end function fit_auto_matrix

    pure logical function valid_input(y,x,bw,method) result(valid)
        real(dp), intent(in) :: y(:)                   !! Observed responses (n)
        real(dp), intent(in) :: x(:,:)                 !! Continuous predictor matrix (n,k)
        real(dp), intent(in) :: bw(:)                  !! Per-column bandwidths (k)
        character(len=*), intent(in) :: method         !! 'll' or 'lc'
        integer :: n,k
        n=size(y); k=size(x,2)
        valid=.false.
        if (n<2 .or. k<1 .or. size(x,1)/=n .or. size(bw)/=k) return
        if (method/='ll' .and. method/='lc') return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        if (.not.all(ieee_is_finite(bw))) return
        if (any(bw<=0.0_dp)) return
        valid=.true.
    end function valid_input

    subroutine local_fit(y,x,bw,weights,xq,skip,method,mu,deriv,status)
        real(dp), intent(in) :: y(:)                  !! Observed responses (n)
        real(dp), intent(in) :: x(:,:)                !! Predictors (n,k)
        real(dp), intent(in) :: bw(:)                 !! Bandwidths (k)
        real(dp), intent(in) :: weights(:)            !! Original-order censoring weights (n)
        real(dp), intent(in) :: xq(:)                 !! Prediction point (k)
        integer, intent(in) :: skip                   !! 1-based row to exclude, 0 for none
        character(len=*), intent(in) :: method        !! 'll' or 'lc'
        real(dp), intent(out) :: mu                   !! Local conditional mean
        real(dp), intent(out) :: deriv(:)             !! Local slopes / kernel derivatives
        integer, intent(out) :: status               !! Zero on success
        real(dp), allocatable :: logw(:), ww(:), row(:), gram(:,:), rhs(:), beta(:)
        real(dp) :: r, shift, sw, term
        integer :: n,k,i,j,p,st
        n=size(y); k=size(x,2); p=k+1
        allocate(logw(n),ww(n))
        status=1
        mu=0.0_dp
        deriv=0.0_dp
        logw=-huge(1.0_dp)
        shift=-huge(1.0_dp)
        do i=1,n
            if (i==skip .or. weights(i)<=0.0_dp) cycle
            r=sum(((x(i,:)-xq)/bw)**2)
            if (.not.ieee_is_finite(r)) cycle
            logw(i)=log(weights(i))-0.5_dp*r
            shift=max(shift,logw(i))
        end do
        if (shift<=-huge(1.0_dp)) return
        ww=0.0_dp
        do i=1,n
            if (logw(i)<=-huge(1.0_dp)) cycle
            ww(i)=exp(logw(i)-shift)
        end do
        sw=sum(ww)
        if (sw<=0.0_dp .or. .not.ieee_is_finite(sw)) return
        if (method=='lc') then
            mu=dot_product(ww,y)/sw
            do j=1,k
                term=dot_product(ww*(x(:,j)-xq(j)),y-mu)
                deriv(j)=term/(sw*bw(j)**2)
            end do
        else
            allocate(row(p),gram(p,p),rhs(p),beta(p))
            gram=0.0_dp
            rhs=0.0_dp
            do i=1,n
                if (ww(i)<=0.0_dp) cycle
                row(1)=1.0_dp
                row(2:p)=x(i,:)-xq
                do j=1,p
                    gram(:,j)=gram(:,j)+ww(i)*row*row(j)
                end do
                rhs=rhs+ww(i)*y(i)*row
            end do
            call psd_pseudoinverse_solve(gram,rhs,beta,st)
            if (st/=0) return
            mu=beta(1)
            deriv=beta(2:p)
        end if
        if (.not.ieee_is_finite(mu) .or. .not.all(ieee_is_finite(deriv))) return
        status=0
    end subroutine local_fit
end module statsmodels_kernel_censored_regression
