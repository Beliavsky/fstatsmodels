! SPDX-License-Identifier: MIT
! Empirical likelihood tests analogous to statsmodels.emplike.
! Independent Fortran 2008 implementation; no external numerical libraries.
module statsmodels_emplike
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_positive_inf
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: huge_penalty=1.0e20_dp
    integer, parameter :: max_newton=120

    type, public :: empirical_likelihood_result
        real(dp) :: statistic=huge_penalty ! -2 log empirical likelihood ratio
        real(dp) :: pvalue=0.0_dp       ! asymptotic chi-square survival probability
        integer :: status=1             ! 0 success, 1 invalid input, 2 infeasible / numerical failure
        integer :: iterations=0         ! dual Newton iterations for final weights
        character(len=128) :: message='Not computed'
        real(dp), allocatable :: weights(:)    ! probability masses, length n
        real(dp), allocatable :: multipliers(:) ! dual multiplier in original moment coordinates
        real(dp), allocatable :: nuisance(:)   ! nuisance parameters at profile optimum, if any
    end type empirical_likelihood_result

    type, public :: empirical_likelihood_ci_result
        real(dp) :: estimate=0.0_dp
        real(dp) :: lower=0.0_dp
        real(dp) :: upper=0.0_dp
        real(dp) :: alpha=0.05_dp
        real(dp) :: critical_value=0.0_dp
        real(dp) :: lower_lr=0.0_dp
        real(dp) :: upper_lr=0.0_dp
        integer :: lower_iterations=0
        integer :: upper_iterations=0
        integer :: status=1 ! 0 success, 1 invalid/degenerate, 2 numerical failure
        character(len=128) :: message='Not computed'
        real(dp), allocatable :: lower_weights(:),upper_weights(:)
    end type empirical_likelihood_ci_result

    type, public :: empirical_likelihood_anova_result
        integer :: status=1 ! 0 success, 1 invalid, 2 infeasible, 3 numerical failure
        character(len=128) :: message='Not computed'
        integer :: df=0, iterations=0
        logical :: fixed_mean=.false.
        real(dp) :: statistic=0.0_dp, pvalue=0.0_dp, common_mean=0.0_dp
        integer, allocatable :: group_labels(:), group_sizes(:)
        real(dp), allocatable :: group_means(:), group_statistics(:), weights(:)
    end type empirical_likelihood_anova_result

    type, public :: empirical_likelihood_aft_result
        integer :: status=1 ! 0 success, 1 invalid/degenerate input
        integer :: nobs=0, n_events=0, forced_event=0 ! original one-based row, or zero
        character(len=128) :: message='Not fitted'
        real(dp) :: loglike=0.0_dp
        real(dp), allocatable :: params(:), weights(:), fittedvalues(:)
        integer, allocatable :: event(:) ! effective event indicator, original order
    end type empirical_likelihood_aft_result

    type, public :: empirical_likelihood_aft_test_result
        integer :: status=1 ! 0 success, 1 invalid input, 2 unresolved profile, 3 EM limit
        integer :: df=0, iterations=0, evaluations=0, forced_event=0
        character(len=128) :: message='Not computed'
        real(dp) :: statistic=huge_penalty, pvalue=0.0_dp
        real(dp) :: loglike=0.0_dp, unrestricted_loglike=0.0_dp
        real(dp), allocatable :: params(:), weights(:), unrestricted_params(:)
    end type empirical_likelihood_aft_test_result

    type, public :: empirical_likelihood_origin_result
        integer :: status=1 ! 0 success, 1 invalid/degenerate, 2 unresolved profile
        integer :: df=0, nobs=0, evaluations=0
        character(len=128) :: message='Not computed'
        real(dp) :: statistic=huge_penalty, pvalue=0.0_dp
        real(dp) :: absolute_lr=huge_penalty, baseline_lr=0.0_dp, loglike=0.0_dp
        real(dp), allocatable :: params(:), weights(:), fittedvalues(:), baseline_params(:)
    end type empirical_likelihood_origin_result

    type :: origin_data
        integer :: n=0, p=0 ! p includes the intercept
        real(dp) :: yscale=1.0_dp
        real(dp), allocatable :: y(:), x(:,:), xscale(:), ols(:), uniform(:)
    end type origin_data

    public :: el_origin_fit, el_origin_test, el_origin_ci

    type :: aft_data
        integer :: n=0, m=0, p=0, forced_event=0
        real(dp) :: yscale=1.0_dp, ll0=0.0_dp
        real(dp), allocatable :: y(:), x(:,:), km(:), beta(:), xscale(:)
        integer, allocatable :: event(:), rows(:), tails(:)
    end type aft_data

    public :: el_aft_fit, el_aft_test, el_aft_ci

    public :: el_anova
    public :: el_mean_ci, el_variance_ci, el_skew_ci, el_kurt_ci, el_correlation_ci
    public :: el_moment_test, el_mean_test, el_variance_test, el_correlation_test, el_regression_test

    public :: el_skew_test, el_kurt_test, el_joint_skew_kurt_test

    abstract interface
        function scalar_objective(x) result(value)
            import dp
            real(dp), intent(in) :: x(:)  ! trial nuisance parameters
            real(dp) :: value            ! objective to minimize
        end function scalar_objective
        function scalar_function(z) result(value)
            import dp
            real(dp), intent(in) :: z ! scalar input
            real(dp) :: value       ! objective value
        end function scalar_function
    end interface
contains
    function el_origin_fit(y,x,stochastic_exog) result(res)
        ! x contains slopes only. The returned parameter vector includes zero intercept.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        logical, intent(in), optional :: stochastic_exog
        type(empirical_likelihood_origin_result) :: res
        type(origin_data) :: d
        logical :: stochastic
        stochastic=.true.
        if (present(stochastic_exog)) stochastic=stochastic_exog
        call origin_prepare(y,x,d,res%message)
        if (.not.allocated(d%ols)) return
        res=origin_profile(d,[0.0_dp],[1],stochastic)
        if (res%status/=0) return
        res%df=1
        res%pvalue=chi2_survival(res%statistic,1)
    end function el_origin_fit

    function el_origin_test(y,x,beta_null,param_nums,stochastic_exog,statsmodels_compat) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: beta_null(:)
        integer, intent(in), optional :: param_nums(:) ! full one-based parameter indices, >=2
        logical, intent(in), optional :: stochastic_exog
        logical, intent(in), optional :: statsmodels_compat
        type(empirical_likelihood_origin_result) :: res,baseline
        type(origin_data) :: d
        integer :: idx(size(beta_null)),i
        logical :: stochastic,compat
        stochastic=.true.; compat=.false.
        if (present(stochastic_exog)) stochastic=stochastic_exog
        if (present(statsmodels_compat)) compat=statsmodels_compat
        call origin_prepare(y,x,d,res%message)
        if (.not.allocated(d%ols)) return
        res%message='Invalid slope restriction'
        if (size(beta_null)<1 .or. size(beta_null)>=d%p) return
        if (.not.all(ieee_is_finite(beta_null))) return
        if (present(param_nums)) then
            if (size(param_nums)/=size(beta_null)) return
            idx=param_nums
        else
            if (size(beta_null)/=d%p-1) return
            idx=[(i,i=2,d%p)]
        end if
        if (any(idx<2) .or. any(idx>d%p)) return
        do i=1,size(idx)
            if (count(idx==idx(i))/=1) return
        end do
        baseline=origin_profile(d,[0.0_dp],[1],stochastic.or.compat)
        if (baseline%status/=0) then
            res%status=2; res%message='Origin baseline profile unresolved'; return
        end if
        res=origin_compare(d,beta_null,idx,stochastic,compat,baseline)
    end function el_origin_test

    function el_origin_ci(y,x,param_num,beta_low,beta_high,alpha,stochastic_exog,statsmodels_compat) result(ci)
        ! Profile confidence interval; optional explicit brackets, otherwise automatic search.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: param_num
        real(dp), intent(in), optional :: beta_low
        real(dp), intent(in), optional :: beta_high
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: stochastic_exog
        logical, intent(in), optional :: statsmodels_compat
        type(empirical_likelihood_ci_result) :: ci
        type(empirical_likelihood_origin_result) :: baseline,t,endpoint,center
        type(origin_data) :: d
        real(dp) :: a,b,mid,cut,lo,hi,step,direction,limit
        integer :: side,it,j
        logical :: stochastic,compat,given,bracket
        stochastic=.true.; compat=.false.
        if (present(stochastic_exog)) stochastic=stochastic_exog
        if (present(statsmodels_compat)) compat=statsmodels_compat
        call origin_prepare(y,x,d,ci%message)
        if (.not.allocated(d%ols)) return
        ci%message='Invalid slope index, significance level or bracket'
        if (param_num<2 .or. param_num>d%p) return
        if (present(alpha)) ci%alpha=alpha
        if (.not.ieee_is_finite(ci%alpha)) return
        if (ci%alpha<=0.0_dp .or. ci%alpha>=1.0_dp) return
        baseline=origin_profile(d,[0.0_dp],[1],stochastic.or.compat)
        ci%status=2; ci%message='Origin baseline profile unresolved'
        if (baseline%status/=0) return
        ci%estimate=baseline%params(param_num)
        ci%status=1; ci%message='Explicit bounds must strictly straddle the estimate'
        if (present(beta_low)) then
            if (.not.ieee_is_finite(beta_low)) return
            if (beta_low>=ci%estimate) return
        end if
        if (present(beta_high)) then
            if (.not.ieee_is_finite(beta_high)) return
            if (beta_high<=ci%estimate) return
        end if
        lo=0.0_dp; hi=1.0_dp
        do while (chi2_survival(hi,1)>ci%alpha)
            hi=2.0_dp*hi
        end do
        do it=1,80
            mid=0.5_dp*(lo+hi)
            if (chi2_survival(mid,1)>ci%alpha) then
                lo=mid
            else
                hi=mid
            end if
        end do
        cut=0.5_dp*(lo+hi); ci%critical_value=cut
        ci%status=2; ci%message='Profile confidence limit not resolved'
        center=origin_compare(d,[ci%estimate],[param_num],stochastic,compat,baseline)
        if (center%status/=0 .or. center%statistic>=cut) return
        do side=1,2
            direction=real(2*side-3,dp)
            step=0.025_dp*d%yscale/d%xscale(param_num)
            given=.false.; limit=0.0_dp
            if (side==1 .and. present(beta_low)) then
                given=.true.; limit=beta_low
            else if (side==2 .and. present(beta_high)) then
                given=.true.; limit=beta_high
            end if
            a=ci%estimate; bracket=.false.
            do j=1,60
                b=ci%estimate+direction*step
                if (given) b=limit
                if (.not.ieee_is_finite(b)) return
                if (abs(b-a)<=epsilon(a)*max(abs(a),abs(b),tiny(a))) return
                t=origin_compare(d,[b],[param_num],stochastic,compat,baseline)
                if (t%status==0) then
                    if (t%statistic>=cut) then
                        bracket=.true.; endpoint=t; exit
                    end if
                    if (given) return
                    a=b; step=1.6_dp*step
                else
                    ! A numerical failure is not proof that LR exceeds cutoff.
                    ! Search inward until a successfully resolved outer point is found.
                    do it=1,55
                        mid=a+0.5_dp*(b-a)
                        if (mid<=min(a,b) .or. mid>=max(a,b)) exit
                        t=origin_compare(d,[mid],[param_num],stochastic,compat,baseline)
                        if (t%status/=0) then
                            b=mid
                        else if (t%statistic>=cut) then
                            b=mid; endpoint=t; bracket=.true.; exit
                        else
                            a=mid
                        end if
                    end do
                    exit
                end if
            end do
            if (.not.bracket) return
            do it=1,75
                mid=a+0.5_dp*(b-a)
                if (mid<=min(a,b) .or. mid>=max(a,b)) exit
                t=origin_compare(d,[mid],[param_num],stochastic,compat,baseline)
                if (t%status/=0) return
                if (abs(t%statistic-cut)<abs(endpoint%statistic-cut)) endpoint=t
                if (abs(endpoint%statistic-cut)<=2.0e-8_dp*max(1.0_dp,cut)) exit
                if (t%statistic<cut) then
                    a=mid
                else
                    b=mid
                end if
            end do
            if (abs(endpoint%statistic-cut)>1.0e-6_dp*max(1.0_dp,cut)) return
            if (side==1) then
                ci%lower=endpoint%params(param_num); ci%lower_lr=endpoint%statistic
                ci%lower_weights=endpoint%weights; ci%lower_iterations=it
            else
                ci%upper=endpoint%params(param_num); ci%upper_lr=endpoint%statistic
                ci%upper_weights=endpoint%weights; ci%upper_iterations=it
            end if
        end do
        ci%status=0; ci%message='OK'
    end function el_origin_ci

    subroutine origin_prepare(y,x,d,message)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        type(origin_data), intent(out) :: d
        character(len=*), intent(out) :: message
        real(dp), allocatable :: b(:)
        integer :: k
        logical :: ok
        message='Invalid response or slope design'
        d%n=size(y); d%p=size(x,2)+1
        if (size(x,1)/=d%n .or. d%p<2 .or. d%n<=d%p) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        allocate(d%x(d%n,d%p),d%xscale(d%p),b(d%p),d%uniform(d%n))
        d%yscale=maxval(abs(y)); if (d%yscale<=tiny(1.0_dp)) d%yscale=1.0_dp
        d%y=y/d%yscale; d%x(:,1)=1.0_dp; d%xscale(1)=1.0_dp
        do k=2,d%p
            d%xscale(k)=maxval(abs(x(:,k-1)))
            if (d%xscale(k)<=tiny(1.0_dp)) return
            d%x(:,k)=x(:,k-1)/d%xscale(k)
        end do
        d%uniform=1.0_dp/real(d%n,dp)
        call aft_wls(d%x,d%y,d%uniform,b,ok)
        if (.not.ok) then
            message='Rank-deficient design (do not supply an intercept)'; return
        end if
        d%ols=b
    end subroutine origin_prepare

    function origin_compare(d,beta_null,idx,stochastic,compat,baseline) result(res)
        type(origin_data), intent(in) :: d
        real(dp), intent(in) :: beta_null(:)
        integer, intent(in) :: idx(:)
        logical, intent(in) :: stochastic
        logical, intent(in) :: compat
        type(empirical_likelihood_origin_result), intent(in) :: baseline
        type(empirical_likelihood_origin_result) :: res
        res=origin_profile(d,[0.0_dp,beta_null],[1,idx],stochastic,baseline%params)
        if (res%status/=0) return
        res%baseline_lr=baseline%absolute_lr; res%baseline_params=baseline%params
        if (res%absolute_lr<res%baseline_lr-1.0e-7_dp*max(1.0_dp,res%baseline_lr)) then
            res%status=2; res%message='Restricted optimum improves origin baseline'; return
        end if
        res%statistic=max(0.0_dp,res%absolute_lr-res%baseline_lr)
        res%df=size(idx)
        if (compat) res%df=d%p-1
        res%pvalue=chi2_survival(res%statistic,res%df)
    end function origin_compare

    function origin_profile(d,beta_null,idx,stochastic,initial) result(res)
        type(origin_data), intent(in) :: d
        real(dp), intent(in) :: beta_null(:)
        integer, intent(in) :: idx(:)
        logical, intent(in) :: stochastic
        real(dp), intent(in), optional :: initial(:)
        type(empirical_likelihood_origin_result) :: res
        integer :: free(d%p),nf,i,j,k,attempt,evals,nm,grid_index
        real(dp) :: base(d%p),par(d%p),bestpar(d%p),w(d%n),bestw(d%n),bestval,val,adjusted(d%n),grid_values(-11:11),grid_scale
        real(dp), allocatable :: start(:),step(:),opt(:),starts(:,:),g(:,:),basis(:,:),v(:)
        logical :: ok,converged
        res%nobs=d%n; res%status=2; res%message='No converged feasible origin profile'
        nf=0
        do i=1,d%p
            if (any(idx==i)) cycle
            nf=nf+1; free(nf)=i
        end do
        base=d%ols; base(idx)=beta_null*(d%xscale(idx)/d%yscale)
        if (.not.all(ieee_is_finite(base))) return
        nm=d%p; if (.not.stochastic) nm=3*d%p-2
        allocate(g(d%n,nm),basis(d%n,nm),v(d%n))
        if (.not.stochastic) then
            do k=2,d%p
                g(:,d%p+k-1)=d%x(:,k)-sum(d%x(:,k))/real(d%n,dp)
                g(:,2*d%p+k-2)=d%x(:,k)**2-sum(d%x(:,k)**2)/real(d%n,dp)
            end do
        end if
        bestval=huge_penalty; evals=0
        if (nf==0) then
            val=objective(base(:0)); if (val<huge_penalty) call retain(val)
        else
            allocate(start(nf),step(nf),opt(nf),starts(nf,3))
            adjusted=d%y-matmul(d%x(:,idx),base(idx))
            call aft_wls(d%x(:,free(:nf)),adjusted,d%uniform,starts(:,1),ok)
            if (.not.ok) return
            starts(:,2)=d%ols(free(:nf)); starts(:,3)=0.5_dp*(starts(:,1)+starts(:,2))
            if (present(initial)) starts(:,3)=initial(free(:nf))*d%xscale(free(:nf))/d%yscale
            do attempt=1,3
                start=starts(:,attempt)
                if (attempt>1) then
                    if (maxval(abs(start-starts(:,1)))<1.0e-10_dp) cycle
                end if
                step=max(0.02_dp,0.08_dp*abs(start))
                ! Try both simplex orientations if the first fails to locate a feasible point.
                do j=1,2
                    call simplex_minimize(objective,start,step,opt,val,1400,converged)
                    if (converged .and. val<huge_penalty) then
                        val=objective(opt)
                        if (val<huge_penalty) call retain(val)
                        exit
                    end if
                    step=-step
                end do
            end do
            if (nf==1) then
                ! A one-dimensional profile may have disconnected feasible regions.
                ! Scan a wider deterministic grid and refine each resolved grid minimum.
                grid_scale=max(1.0_dp,abs(starts(1,1)))
                grid_values=huge_penalty
                do grid_index=-10,10
                    start(1)=starts(1,1)+grid_scale*grid_offset(grid_index)
                    grid_values(grid_index)=objective(start)
                end do
                do grid_index=-10,10
                    val=grid_values(grid_index)
                    if (val>=huge_penalty) cycle
                    if (grid_index>-10) then
                        if (val>grid_values(grid_index-1)) cycle
                    end if
                    if (grid_index<10) then
                        if (val>grid_values(grid_index+1)) cycle
                    end if
                    start(1)=starts(1,1)+grid_scale*grid_offset(grid_index)
                    step(1)=0.03_dp*grid_scale
                    call simplex_minimize(objective,start,step,opt,val,1400,converged)
                    if (converged .and. val<huge_penalty) then
                        val=objective(opt)
                        if (val<huge_penalty) call retain(val)
                    end if
                end do
            end if
        end if
        res%evaluations=evals
        if (bestval>=huge_penalty) return
        res%params=bestpar*(d%yscale/d%xscale); res%params(idx)=beta_null
        res%weights=bestw; res%fittedvalues=matmul(d%x,bestpar)*d%yscale
        res%absolute_lr=bestval; res%statistic=bestval; res%loglike=sum(log(bestw))
        res%status=0; res%message='OK'
    contains
        pure function grid_offset(i) result(offset)
            integer, intent(in) :: i
            real(dp) :: offset
            real(dp), parameter :: offsets(0:10)=[0.0_dp,0.125_dp,0.25_dp,0.375_dp,0.5_dp, &
                0.625_dp,0.75_dp,0.875_dp,1.0_dp,1.5_dp,2.5_dp]
            offset=sign(offsets(abs(i)),real(i,dp))
        end function grid_offset
        function objective(z) result(value)
            real(dp), intent(in) :: z(:)
            real(dp) :: value,r(d%n),a,b,norm,nscale
            integer :: k,l,s,rank
            logical :: good
            par=base; par(free(:nf))=z; evals=evals+1; value=huge_penalty
            if (.not.all(ieee_is_finite(par))) return
            r=d%y-matmul(d%x,par)
            ! Avoid promoting roundoff in an exactly fitted response into constraints.
            if (maxval(abs(r))<=5.0e-14_dp*max(1.0_dp,maxval(abs(par)))) r=0.0_dp
            do k=1,d%p
                g(:,k)=d%x(:,k)*r
            end do
            ! Reorthogonalize uncentered moment columns, eliminating exact dependencies.
            ! Scaling to RMS one improves conditioning of the existing dual solver.
            rank=0; nscale=sqrt(real(d%n,dp))
            do k=1,nm
                b=norm2(g(:,k))
                if (b<=tiny(1.0_dp)) cycle
                v=g(:,k)/b
                do s=1,2
                    do l=1,rank
                        a=dot_product(basis(:,l),v); v=v-a*basis(:,l)
                    end do
                end do
                norm=norm2(v)
                if (norm<=1.0e-11_dp) cycle
                rank=rank+1; basis(:,rank)=v/norm
            end do
            if (rank>=d%n) return
            if (rank==0) then
                w=d%uniform
            else
                call aft_dual(basis(:,:rank)*nscale,d%uniform,w,good)
                if (.not.good) return
            end if
            if (minval(w)<=0.0_dp .or. .not.all(ieee_is_finite(w))) return
            do k=1,nm
                b=norm2(g(:,k))/nscale
                if (b<=tiny(1.0_dp)) cycle
                if (abs(dot_product(w,g(:,k)))/b>2.0e-8_dp) return
            end do
            value=max(0.0_dp,-2.0_dp*sum(log(w*real(d%n,dp))))
        end function objective
        subroutine retain(value)
            real(dp), intent(in) :: value
            if (value<bestval) then
                bestval=value; bestpar=par; bestw=w
            end if
        end subroutine retain
    end function origin_profile

    function el_aft_fit(y,x,event,force_last_event) result(res)
        !! Kaplan-Meier mass weighted least squares on the observed failures.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: event(:)
        logical, intent(in), optional :: force_last_event
        type(empirical_likelihood_aft_result) :: res
        type(aft_data) :: d
        call aft_prepare(y,x,event,force_last_event,d,res%message)
        if (.not.allocated(d%beta)) return
        res%nobs=d%n; res%n_events=d%m; res%forced_event=d%forced_event
        res%event=d%event; res%loglike=d%ll0
        res%params=d%beta*(d%yscale/d%xscale)
        allocate(res%weights(d%n)); res%weights=0.0_dp
        res%weights(d%rows)=d%km
        res%fittedvalues=matmul(x,res%params)
        res%status=0; res%message='OK'
    end function el_aft_fit

    function el_aft_test(y,x,event,beta_null,param_nums,force_last_event,max_iter,tol) result(res)
        !! Profile censored empirical likelihood, one-based coefficient restrictions.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: event(:)
        real(dp), intent(in) :: beta_null(:)
        integer, intent(in), optional :: param_nums(:)
        logical, intent(in), optional :: force_last_event
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(empirical_likelihood_aft_test_result) :: res
        type(aft_data) :: d
        call aft_prepare(y,x,event,force_last_event,d,res%message)
        if (.not.allocated(d%beta)) return
        res=aft_profile(d,beta_null,param_nums,max_iter,tol)
    end function el_aft_test

    function el_aft_ci(y,x,event,param_num,beta_low,beta_high,alpha,force_last_event,max_iter,tol) result(ci)
        !! Invert the profile LR test on each side of the WLS estimate.
        !! Both user-supplied endpoints must have a resolved LR above the cutoff.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: event(:)
        integer, intent(in) :: param_num
        real(dp), intent(in) :: beta_low
        real(dp), intent(in) :: beta_high
        real(dp), intent(in), optional :: alpha
        logical, intent(in), optional :: force_last_event
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(empirical_likelihood_ci_result) :: ci
        type(empirical_likelihood_aft_test_result) :: t
        type(aft_data) :: d
        real(dp) :: lo,hi,mid,cut,a,b,best,gap
        integer :: side,it
        call aft_prepare(y,x,event,force_last_event,d,ci%message)
        if (.not.allocated(d%beta)) return
        if (param_num<1 .or. param_num>d%p) then
            ci%message='Invalid coefficient index'; return
        end if
        if (present(alpha)) ci%alpha=alpha
        if (.not.all(ieee_is_finite([ci%alpha,beta_low,beta_high]))) return
        if (ci%alpha<=0.0_dp .or. ci%alpha>=1.0_dp) then
            ci%message='Invalid significance level'; return
        end if
        ci%estimate=d%beta(param_num)*d%yscale/d%xscale(param_num)
        if (beta_low>=ci%estimate .or. beta_high<=ci%estimate) then
            ci%message='Bounds must strictly straddle the fitted coefficient'; return
        end if
        lo=0.0_dp; hi=1.0_dp
        do while (chi2_survival(hi,1)>ci%alpha)
            hi=2.0_dp*hi
        end do
        do it=1,80
            mid=0.5_dp*(lo+hi)
            if (chi2_survival(mid,1)>ci%alpha) then
                lo=mid
            else
                hi=mid
            end if
        end do
        cut=0.5_dp*(lo+hi); ci%critical_value=cut
        ci%status=2; ci%message='Profile endpoint could not be bracketed or resolved'
        do side=1,2
            a=ci%estimate; b=beta_low
            if (side==2) b=beta_high
            t=aft_profile(d,[b],[param_num],max_iter,tol)
            if (t%status/=0 .or. t%statistic<cut) return
            best=b; gap=abs(t%statistic-cut)
            do it=1,70
                mid=a+0.5_dp*(b-a)
                if (mid<=min(a,b) .or. mid>=max(a,b)) exit
                t=aft_profile(d,[mid],[param_num],max_iter,tol)
                if (t%status/=0) return
                if (abs(t%statistic-cut)<gap) then
                    best=mid; gap=abs(t%statistic-cut)
                end if
                if (gap<=2.0e-8_dp*max(1.0_dp,cut)) exit
                if (t%statistic<cut) then
                    a=mid
                else
                    b=mid
                end if
            end do
            if (gap>1.0e-6_dp*max(1.0_dp,cut)) return
            t=aft_profile(d,[best],[param_num],max_iter,tol)
            if (t%status/=0) return
            if (side==1) then
                ci%lower=best; ci%lower_lr=t%statistic; ci%lower_weights=t%weights; ci%lower_iterations=it
            else
                ci%upper=best; ci%upper_lr=t%statistic; ci%upper_weights=t%weights; ci%upper_iterations=it
            end if
        end do
        ci%status=0; ci%message='OK'
    end function el_aft_ci

    subroutine aft_prepare(y,x,event,force_last_event,d,message)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: event(:)
        logical, intent(in), optional :: force_last_event
        type(aft_data), intent(out) :: d
        character(len=*), intent(out) :: message
        integer, allocatable :: order(:), work(:)
        real(dp), allocatable :: beta(:)
        real(dp) :: mass, risk
        integer :: n,p,i,j,k,h,l,mid,r,u,v,step,ii,jj
        logical :: take_left,force,ok
        n=size(y); p=size(x,2)
        message='Invalid response, design or event indicator'
        if (n/=size(x,1) .or. n/=size(event) .or. p<1 .or. n<=p) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        if (any(event<0) .or. any(event>1)) return
        force=.true.; if (present(force_last_event)) force=force_last_event
        allocate(order(n),work(n)); order=[(i,i=1,n)]
        ! Stable merge sort by increasing response, then failures before censoring.
        step=1
        do while (step<n)
            l=1
            do while (l<=n)
                mid=min(l+step-1,n); r=min(mid+step,n)
                u=l; v=mid+1
                do k=l,r
                    if (u>mid) then
                        take_left=.false.
                    else if (v>r) then
                        take_left=.true.
                    else
                        ii=order(u); jj=order(v)
                        take_left=y(ii)<y(jj)
                        if (y(ii)>=y(jj) .and. y(ii)<=y(jj)) take_left=event(ii)>=event(jj)
                    end if
                    if (take_left) then
                        work(k)=order(u); u=u+1
                    else
                        work(k)=order(v); v=v+1
                    end if
                end do
                l=r+1
            end do
            order=work
            if (step>n/2) exit
            step=2*step
        end do
        d%event=event
        if (event(order(n))==0) then
            if (.not.force) then
                message='Terminal censoring requires the last-event convention'; return
            end if
            d%forced_event=order(n); d%event(order(n))=1
        end if
        d%n=n; d%p=p; d%m=sum(d%event)
        message='Insufficient failures for regression empirical likelihood'
        if (d%m<=p) return
        allocate(d%rows(d%m),d%tails(n-d%m),d%km(d%m),d%x(d%m,p),d%y(d%m),d%xscale(p),beta(p))
        mass=1.0_dp; j=0; h=0
        do i=1,n
            if (d%event(order(i))==1) then
                j=j+1; d%rows(j)=order(i)
                risk=real(n-i+1,dp)
                d%km(j)=mass/risk; mass=mass-d%km(j)
            else
                h=h+1; d%tails(h)=j+1
            end if
        end do
        ! Common normalization removes accumulation error from the product limit.
        d%km=d%km/sum(d%km)
        d%yscale=maxval(abs(y(d%rows)))
        if (d%yscale<=tiny(1.0_dp)) d%yscale=1.0_dp
        d%y=y(d%rows)/d%yscale
        do j=1,p
            d%xscale(j)=maxval(abs(x(d%rows,j)))
            if (d%xscale(j)<=tiny(1.0_dp)) then
                message='Zero or unresolved failure-design column'; return
            end if
            d%x(:,j)=x(d%rows,j)/d%xscale(j)
        end do
        call aft_wls(d%x,d%y,d%km,beta,ok)
        if (.not.ok) then
            message='Rank-deficient or ill-conditioned failure design'; return
        end if
        d%beta=beta
        d%ll0=aft_loglike(d%km,d%tails)
        message='OK'
    end subroutine aft_prepare

    subroutine aft_wls(x,y,w,beta,ok)
        ! Twice-reorthogonalized modified Gram-Schmidt on the scaled design.
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: w(:)
        real(dp), intent(out) :: beta(:)
        logical, intent(out) :: ok
        real(dp) :: q(size(x,1),size(x,2)),r(size(x,2),size(x,2)),v(size(y)),s(size(y)),a,b
        integer :: p,i,j,k
        p=size(x,2); s=sqrt(w); r=0.0_dp; ok=.false.; beta=0.0_dp
        do j=1,p
            v=s*x(:,j); b=norm2(v)
            do k=1,2
                do i=1,j-1
                    a=dot_product(q(:,i),v); r(i,j)=r(i,j)+a; v=v-a*q(:,i)
                end do
            end do
            r(j,j)=norm2(v)
            if (r(j,j)<=1.0e-10_dp*max(b,tiny(1.0_dp))) return
            q(:,j)=v/r(j,j)
        end do
        v=s*y
        do j=p,1,-1
            beta(j)=(dot_product(q(:,j),v)-dot_product(r(j,j+1:p),beta(j+1:p)))/r(j,j)
        end do
        ok=all(ieee_is_finite(beta))
    end subroutine aft_wls

    function aft_loglike(w,tails) result(ll)
        real(dp), intent(in) :: w(:)
        integer, intent(in) :: tails(:)
        real(dp) :: ll,s(size(w))
        integer :: i
        s(size(w))=w(size(w))
        do i=size(w)-1,1,-1
            s(i)=s(i+1)+w(i)
        end do
        ll=sum(log(w))+sum(log(s(tails)))
    end function aft_loglike

    function aft_profile(d,beta_null,param_nums,max_iter,tol) result(res)
        type(aft_data), intent(in) :: d
        real(dp), intent(in) :: beta_null(:)
        integer, intent(in), optional :: param_nums(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(empirical_likelihood_aft_test_result) :: res
        integer :: idx(size(beta_null)),free(d%p),nfree,i,maxem,emiter,evals,bestiter,emstatus,tries
        real(dp) :: base(d%p),par(d%p),bestpar(d%p),w(d%m),bestw(d%m),ll,bestll,eps,fval
        real(dp), allocatable :: start(:),step(:),opt(:),adjusted(:)
        logical :: ok,converged,anyconverged,hit_limit
        res%forced_event=d%forced_event; res%unrestricted_loglike=d%ll0
        res%unrestricted_params=d%beta*(d%yscale/d%xscale)
        res%df=size(beta_null); res%message='Invalid coefficient restriction or iteration settings'
        if (res%df<1 .or. res%df>d%p .or. .not.all(ieee_is_finite(beta_null))) return
        if (present(param_nums)) then
            if (size(param_nums)/=res%df) return
            idx=param_nums
        else
            if (res%df/=d%p) return
            idx=[(i,i=1,d%p)]
        end if
        if (any(idx<1) .or. any(idx>d%p)) return
        do i=1,res%df
            if (count(idx==idx(i))/=1) return
        end do
        maxem=1000; eps=1.0e-9_dp
        if (present(max_iter)) maxem=max_iter
        if (present(tol)) eps=tol
        if (maxem<1 .or. .not.ieee_is_finite(eps)) return
        if (eps<=0.0_dp .or. eps>=0.01_dp) return
        nfree=0
        do i=1,d%p
            if (any(idx==i)) cycle
            nfree=nfree+1; free(nfree)=i
        end do
        base=d%beta; base(idx)=beta_null*(d%xscale(idx)/d%yscale)
        if (.not.all(ieee_is_finite(base))) return
        bestll=-huge_penalty; evals=0; bestiter=0; hit_limit=.false.; anyconverged=.false.
        if (nfree==0) then
            fval=objective(base(:0))
            anyconverged=fval<huge_penalty
            if (anyconverged) call retain_candidate()
        else
            allocate(start(nfree),step(nfree),opt(nfree),adjusted(d%m))
            adjusted=d%y-matmul(d%x(:,idx),base(idx))
            do tries=1,3
                select case(tries)
                case(1)
                    call aft_wls(d%x(:,free(:nfree)),adjusted,d%km,start,ok)
                    if (.not.ok) cycle
                case(2)
                    start=d%beta(free(:nfree))
                case(3)
                    call aft_wls(d%x(:,free(:nfree)),adjusted,spread(1.0_dp/real(d%m,dp),1,d%m),start,ok)
                    if (.not.ok) cycle
                end select
                step=max(0.03_dp,0.08_dp*abs(start))
                call simplex_minimize(objective,start,step,opt,fval,800,converged)
                if (converged .and. fval<huge_penalty) then
                    fval=objective(opt)
                    if (fval<huge_penalty) then
                        anyconverged=.true.
                        call retain_candidate()
                    end if
                end if
                ! A second feasible solution checks the usual initial point.
                if (tries>=2 .and. anyconverged) exit
            end do
        end if
        res%evaluations=evals
        if (.not.anyconverged .or. bestll<=-huge_penalty) then
            res%status=2; res%message='No converged feasible profile; restrictions may be infeasible'
            if (hit_limit) then
                res%status=3; res%message='Constrained EM iteration limit reached'
            end if
            return
        end if
        res%params=bestpar*(d%yscale/d%xscale); res%params(idx)=beta_null
        allocate(res%weights(d%n)); res%weights=0.0_dp; res%weights(d%rows)=bestw
        res%iterations=bestiter; res%loglike=bestll
        res%statistic=max(0.0_dp,2.0_dp*(d%ll0-bestll)); res%pvalue=chi2_survival(res%statistic,res%df)
        res%status=0; res%message='OK'
    contains
        function objective(z) result(value)
            real(dp), intent(in) :: z(:)
            real(dp) :: value
            par=base; par(free(:nfree))=z
            evals=evals+1; value=huge_penalty
            call aft_em(d,par,maxem,eps,w,ll,emiter,emstatus)
            if (emstatus==3) hit_limit=.true.
            if (emstatus/=0) return
            value=max(0.0_dp,2.0_dp*(d%ll0-ll))
        end function objective
        subroutine retain_candidate()
            if (ll>bestll) then
                bestll=ll; bestpar=par; bestw=w; bestiter=emiter
            end if
        end subroutine retain_candidate
    end function aft_profile

    subroutine aft_em(d,beta,maxem,eps,w,ll,it,status)
        type(aft_data), intent(in) :: d
        real(dp), intent(in) :: beta(:)
        integer, intent(in) :: maxem
        real(dp), intent(in) :: eps
        real(dp), intent(out) :: w(:)
        real(dp), intent(out) :: ll
        integer, intent(out) :: it
        integer, intent(out) :: status
        real(dp) :: g(d%m,d%p),residual(d%m),q(d%m),s(d%m),acc(d%m),neww(d%m),scale(d%p),oldll,gap
        integer :: i,j
        logical :: ok
        status=2; ll=-huge_penalty
        w=d%km; it=0
        if (.not.all(ieee_is_finite(beta))) return
        if (maxval(abs(beta))>1.0e12_dp) return
        residual=d%y-matmul(d%x,beta)
        ! Do not amplify roundoff in a numerically exact regression fit.
        if (maxval(abs(residual))<=32.0_dp*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(d%y)))) then
            ll=d%ll0; status=0; return
        end if
        ! Exact-fit or effectively unrestricted null: no EM is necessary.
        do j=1,d%p
            g(:,j)=d%x(:,j)*residual
            scale(j)=maxval(abs(g(:,j)))
            if (scale(j)>tiny(1.0_dp)) g(:,j)=g(:,j)/scale(j)
        end do
        if (maxval(abs(matmul(w,g)))<=1.0e-12_dp) then
            ll=d%ll0; status=0; return
        end if
        if (any(scale<=tiny(1.0_dp))) return
        oldll=-huge_penalty
        do it=1,maxem
            s(d%m)=w(d%m)
            do i=d%m-1,1,-1
                s(i)=s(i+1)+w(i)
            end do
            acc=0.0_dp
            do j=1,size(d%tails)
                i=d%tails(j); acc(i)=acc(i)+1.0_dp/s(i)
            end do
            do i=2,d%m
                acc(i)=acc(i)+acc(i-1)
            end do
            q=(1.0_dp+w*acc)/real(d%n,dp)
            call aft_dual(g,q,neww,ok)
            if (.not.ok) return
            ll=aft_loglike(neww,d%tails)
            gap=maxval(abs(neww-w)/max(neww,w))
            w=neww
            if (gap<=eps .and. abs(ll-oldll)<=eps*max(1.0_dp,abs(ll))) exit
            oldll=ll
        end do
        if (it>maxem) then
            it=maxem; status=3; return
        end if
        status=0
    end subroutine aft_em

    subroutine aft_dual(g,q,w,ok)
        !! Weighted empirical-likelihood M step in probability coordinates.
        real(dp), intent(in) :: g(:,:)
        real(dp), intent(in) :: q(:)
        real(dp), intent(out) :: w(:)
        logical, intent(out) :: ok
        real(dp) :: eta(size(g,2)),grad(size(g,2)),hess(size(g,2),size(g,2)),step(size(g,2))
        real(dp) :: den(size(q)),trial(size(q)),delta(size(q)),ww(size(q)),obj,newobj,a
        integer :: it,j,k
        logical :: solved
        ok=.false.; eta=0.0_dp; den=1.0_dp; obj=0.0_dp; w=0.0_dp
        do it=1,100
            ww=q/den; grad=matmul(ww,g)
            if (maxval(abs(grad))<=2.0e-12_dp) exit
            do k=1,size(eta)
                do j=1,k
                    hess(j,k)=sum((ww/den)*g(:,j)*g(:,k)); hess(k,j)=hess(j,k)
                end do
            end do
            call solve_system(hess,grad,step,solved)
            if (.not.solved) return
            delta=matmul(g,step); a=1.0_dp
            do j=1,size(den)
                if (delta(j)<0.0_dp) a=min(a,-0.99_dp*den(j)/delta(j))
            end do
            do
                trial=den+a*delta
                if (minval(trial)>0.0_dp) then
                    newobj=sum(q*log(trial))
                    if (newobj>=obj-5.0e-15_dp) exit
                end if
                a=0.5_dp*a
                if (a<1.0e-13_dp) return
            end do
            eta=eta+a*step; den=trial; obj=newobj
            if (maxval(abs(eta))>1.0e10_dp) return
        end do
        w=q/den
        if (abs(sum(w)-1.0_dp)>1.0e-8_dp) return
        w=w/sum(w)
        if (maxval(abs(matmul(w,g)))>1.0e-9_dp) return
        ok=.true.
    end subroutine aft_dual

    function el_anova(x, group, mu, statsmodels_compat) result(res)
        !! Independent groups: test equality of means (or all means equal to mu).
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: group(:)
        real(dp), intent(in), optional :: mu
        logical, intent(in), optional :: statsmodels_compat ! upstream fixed-mean df convention
        type(empirical_likelihood_anova_result) :: res
        integer, allocatable :: order(:), first(:)
        real(dp), allocatable :: z(:), xmin(:), xmax(:), means(:), w(:), lr(:), bestw(:), bestlr(:)
        real(dp) :: centre, scale, lo, hi, left, right, q, bestq, score, score_scale, bestgap, gap
        integer :: n, k, j, i, a, b, it
        logical :: ok, compat

        n=size(x)
        if (n<4 .or. size(group)/=n) then
            res%message='Expected matching data and group arrays with at least four observations'
            return
        end if
        if (.not.all(ieee_is_finite(x))) then
            res%message='Nonfinite data'
            return
        end if
        if (present(mu)) then
            if (.not.ieee_is_finite(mu)) then
                res%message='Nonfinite specified mean'
                return
            end if
            res%fixed_mean=.true.
            res%common_mean=mu
        end if
        compat=.false.
        if (present(statsmodels_compat)) compat=statsmodels_compat
        call el_group_order(group,order)
        allocate(first(n+1))
        k=1; first(1)=1
        do i=2,n
            if (group(order(i))/=group(order(i-1))) then
                k=k+1; first(k)=i
            end if
        end do
        first(k+1)=n+1
        if (k<2 .or. any(first(2:k+1)-first(1:k)<2)) then
            res%message='Require at least two groups with two or more observations each'
            return
        end if
        res%df=k-1
        if (present(mu) .and. .not.compat) res%df=k
        allocate(res%group_labels(k),res%group_sizes(k),res%group_means(k))
        allocate(z(n),xmin(k),xmax(k),means(k),w(n),lr(k),bestw(n),bestlr(k))
        ! Midpoint centering avoids overflow even if the raw range is huge.
        centre=0.5_dp*minval(x)+0.5_dp*maxval(x)
        scale=maxval(abs(x-centre))
        if (scale<tiny(1.0_dp)) then
            res%message='Constant data or unsupported floating-point scale'
            return
        end if
        z=(x(order)-centre)/scale
        do j=1,k
            a=first(j); b=first(j+1)-1
            res%group_labels(j)=group(order(a))
            res%group_sizes(j)=b-a+1
            xmin(j)=minval(z(a:b)); xmax(j)=maxval(z(a:b))
            if (xmax(j)-xmin(j)<tiny(1.0_dp)) then
                res%message='Constant group or unresolved within-group variation'
                return
            end if
            means(j)=sum(z(a:b))/real(b-a+1,dp)
            res%group_means(j)=centre+scale*means(j)
        end do
        lo=maxval(xmin); hi=minval(xmax)
        if (lo>=hi) then
            call infeasible('Group sample ranges have no common interior')
            return
        end if
        res%status=3
        res%message='Common-mean profile could not be resolved numerically'
        if (present(mu)) then
            ! Check original support before subtracting to avoid overflow for distant mu.
            if (mu<minval(x) .or. mu>maxval(x)) then
                call infeasible('Specified mean is outside the common interior')
                return
            end if
            q=(mu-centre)/scale
            if (q<=lo .or. q>=hi) then
                call infeasible('Specified mean is outside the common interior')
                return
            end if
            call profile(q,score,score_scale,ok)
            if (.not.ok) return
            bestq=q; bestw=w; bestlr=lr; res%iterations=1
        else
            ! The convex profile minimum lies between the smallest and largest
            ! individual sample means, intersected with the common support.
            left=max(lo,minval(means)); right=min(hi,maxval(means))
            if (left>right) then
                left=lo; right=hi
            end if
            bestgap=huge(1.0_dp); bestq=0.0_dp
            do it=1,160
                q=left+0.5_dp*(right-left)
                if (q<=lo .or. q>=hi) exit
                call profile(q,score,score_scale,ok)
                if (.not.ok) return
                gap=abs(score)/max(1.0_dp,score_scale)
                if (gap<bestgap) then
                    bestgap=gap; bestq=q; bestw=w; bestlr=lr
                end if
                res%iterations=it
                if (gap<=2.0e-12_dp) exit
                ! Profile LR derivative is -2*score in scaled mean coordinates.
                if (q<=left .or. q>=right) exit
                if (score>0.0_dp) then
                    left=q
                else
                    right=q
                end if
            end do
            if (bestgap>1.0e-7_dp) return
            res%common_mean=centre+scale*bestq
        end if
        res%statistic=sum(bestlr)
        res%pvalue=chi2_survival(res%statistic,res%df)
        res%group_statistics=bestlr
        allocate(res%weights(n))
        res%weights(order)=bestw
        res%status=0
        res%message='OK'
    contains
        subroutine infeasible(message)
            character(len=*), intent(in) :: message
            res%status=2
            res%message=message
            res%statistic=ieee_value(0.0_dp,ieee_positive_inf)
            res%pvalue=0.0_dp
        end subroutine infeasible

        subroutine profile(m, score, score_scale, ok)
            real(dp), intent(in) :: m
            real(dp), intent(out) :: score
            real(dp), intent(out) :: score_scale
            logical, intent(out) :: ok
            real(dp) :: lambda, term
            integer :: j, a, b
            score=0.0_dp; score_scale=0.0_dp
            do j=1,k
                a=first(j); b=first(j+1)-1
                call el_group_profile(z(a:b),m,xmin(j),xmax(j),means(j),w(a:b),lr(j),lambda,ok)
                if (.not.ok) return
                term=real(b-a+1,dp)*lambda
                score=score+term
                score_scale=score_scale+abs(term)
                w(a:b)=w(a:b)*(real(b-a+1,dp)/real(n,dp))
            end do
            ok=ieee_is_finite(score) .and. ieee_is_finite(score_scale)
        end subroutine profile
    end function el_anova

    subroutine el_group_profile(x, mu, xmin, xmax, mean, w, lr, lambda, ok)
        ! Scalar EL dual with a positive slack d from the pole at the
        ! support boundary. Bisection in d avoids cancellation near the pole.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: mu
        real(dp), intent(in) :: xmin
        real(dp), intent(in) :: xmax
        real(dp), intent(in) :: mean
        real(dp), intent(out) :: w(:)
        real(dp), intent(out) :: lr
        real(dp), intent(out) :: lambda
        logical, intent(out) :: ok
        real(dp) :: g(size(x)), r(size(x)), den(size(x)), span, delta, sgn, a, b, d, score, mass, n
        integer :: it
        ok=.false.
        n=real(size(x),dp); span=xmax-xmin
        if (mu<=xmin .or. mu>=xmax) return
        if (abs(mean-mu)<=4.0_dp*epsilon(1.0_dp)*span) then
            w=1.0_dp/n; lr=0.0_dp; lambda=0.0_dp; ok=.true.
            return
        end if
        if (mean>mu) then
            sgn=1.0_dp; delta=mu-xmin; r=(x-xmin)/span
        else
            sgn=-1.0_dp; delta=xmax-mu; r=(xmax-x)/span
        end if
        ! Exclude ratios outside the representable range before division.
        if (delta<sqrt(tiny(1.0_dp)) .or. delta/span<sqrt(tiny(1.0_dp))) return
        r=r/(delta/span)
        g=sgn*(x-mu)/span
        a=0.0_dp; b=1.0_dp
        do it=1,560
            d=a+0.5_dp*(b-a)
            if (d<sqrt(tiny(1.0_dp))) return
            den=d+(1.0_dp-d)*r
            score=sum(g/den)/n
            if (b-a<=4.0_dp*epsilon(1.0_dp)*d) exit
            if (score>0.0_dp) then
                b=d
            else
                a=d
            end if
        end do
        w=(1.0_dp/n)/den
        mass=sum(w)
        if (abs(mass-1.0_dp)>2.0e-10_dp) return
        w=w/mass
        if (abs(dot_product(w,g))>2.0e-11_dp .or. any(w<=0.0_dp)) return
        lr=max(0.0_dp,-2.0_dp*sum(log(n*w)))
        lambda=sgn*(1.0_dp-d)/delta
        ok=ieee_is_finite(lr) .and. ieee_is_finite(lambda)
    end subroutine el_group_profile

    subroutine el_group_order(group, order)
        integer, intent(in) :: group(:)
        integer, allocatable, intent(out) :: order(:)
        integer, allocatable :: work(:)
        integer :: n, width, lo, mid, hi, i, j, k
        logical :: take_left
        n=size(group)
        allocate(order(n),work(n))
        order=[(i,i=1,n)]
        width=1
        do while (width<n)
            lo=1
            do while (lo<=n)
                mid=lo+min(width-1,n-lo)
                hi=mid+min(width,n-mid)
                i=lo; j=mid+1
                do k=lo,hi
                    if (i>mid) then
                        take_left=.false.
                    else if (j>hi) then
                        take_left=.true.
                    else
                        take_left=group(order(i))<=group(order(j))
                    end if
                    if (take_left) then
                        work(k)=order(i); i=i+1
                    else
                        work(k)=order(j); j=j+1
                    end if
                end do
                lo=hi+1
            end do
            order=work
            if (width>n/2) exit
            width=2*width
        end do
    end subroutine el_group_order

    function el_moment_test(g, degrees_of_freedom) result(res)
        ! Maximize nonparametric probabilities with constraints sum(w*g)=0.
        real(dp), intent(in) :: g(:,:)     ! observation-by-moment estimating equations
        integer, intent(in), optional :: degrees_of_freedom ! chi-square test degrees of freedom
        type(empirical_likelihood_result) :: res
        real(dp), allocatable :: a(:,:),scale(:),eta(:),grad(:),hess(:,:),step(:),den(:),trial_den(:)
        real(dp) :: obj,trial_obj,alpha,previous
        integer :: n,p,j,k,it,df
        logical :: ok
        n=size(g,1); p=size(g,2); df=p
        if (present(degrees_of_freedom)) df=degrees_of_freedom
        if (n<=p .or. p<1 .or. df<1 .or. .not.all(ieee_is_finite(g))) then
            res%message='Invalid moment matrix or degrees of freedom'
            return
        end if
        allocate(a(n,p),scale(p),eta(p),grad(p),hess(p,p),step(p),den(n),trial_den(n))
        do j=1,p
            scale(j)=sqrt(sum(g(:,j)**2)/real(n,dp))
            if (.not.ieee_is_finite(scale(j)) .or. scale(j)<=tiny(1.0_dp)) then
                res%message='Unidentifiable or zero moment column'
                return
            end if
            a(:,j)=g(:,j)/scale(j)
        end do
        eta=0.0_dp
        den=1.0_dp
        obj=0.0_dp
        do it=1,max_newton
            grad=matmul(transpose(a),1.0_dp/den)/real(n,dp)
            if (maxval(abs(grad))<2.0e-11_dp) exit
            hess=0.0_dp
            do k=1,p
                do j=1,p
                    hess(j,k)=sum(a(:,j)*a(:,k)/den**2)/real(n,dp)
                end do
            end do
            call solve_system(hess,grad,step,ok)
            if (.not.ok) then
                res%message='Singular moment Jacobian'
                return
            end if
            alpha=1.0_dp
            trial_obj=-huge_penalty
            do
                trial_den=1.0_dp+matmul(a,eta+alpha*step)
                if (minval(trial_den)>0.0_dp) then
                    trial_obj=sum(log(trial_den))/real(n,dp)
                    if (trial_obj>=obj-1.0e-13_dp) exit
                end if
                alpha=0.5_dp*alpha
                if (alpha<1.0e-13_dp) then
                    if (maxval(abs(grad))<1.0e-8_dp) then
                        trial_den=den
                        trial_obj=obj
                        alpha=0.0_dp
                        exit
                    end if
                    res%message='Dual Newton line search failed'
                    return
                end if
            end do
            previous=obj
            eta=eta+alpha*step
            den=trial_den
            obj=trial_obj
            if (maxval(abs(eta))>1.0e10_dp .or. obj>1.0e5_dp) then
                res%message='Moment constraints are infeasible'
                return
            end if
            if (abs(previous-obj)<1.0e-15_dp .and. maxval(abs(grad))<1.0e-8_dp) exit
        end do
        grad=matmul(transpose(a),1.0_dp/den)/real(n,dp)
        if (maxval(abs(grad))>2.0e-7_dp .or. .not.all(ieee_is_finite(den))) then
            res%message='Dual solver did not converge'
            return
        end if
        res%statistic=max(0.0_dp,2.0_dp*sum(log(den)))
        res%pvalue=chi2_survival(res%statistic,df)
        res%weights=1.0_dp/(real(n,dp)*den)
        res%multipliers=eta/scale
        res%status=0
        res%iterations=min(it,max_newton)
        res%message='OK'
    end function el_moment_test

    function el_mean_test(x,mu0) result(res)
        real(dp), intent(in) :: x(:)  ! independent observed sample
        real(dp), intent(in) :: mu0   ! null population mean
        type(empirical_likelihood_result) :: res
        real(dp), allocatable :: g(:,:)
        integer :: n
        n=size(x)
        if (n<2 .or. .not.ieee_is_finite(mu0)) then
            res%message='Expected at least two observations and a finite null mean'
            return
        end if
        allocate(g(n,1)); g(:,1)=x-mu0
        res=el_moment_test(g,1)
    end function el_mean_test

    function el_variance_test(x,var0) result(res)
        real(dp), intent(in) :: x(:) ! independent observed sample
        real(dp), intent(in) :: var0 ! null population second central moment (>0)
        type(empirical_likelihood_result) :: res
        real(dp) :: low,high,best,fval
        integer :: n
        n=size(x)
        if (n<4 .or. .not.ieee_is_finite(var0) .or. var0<=0.0_dp .or. .not.all(ieee_is_finite(x))) then
            res%message='Invalid sample or null variance'
            return
        end if
        low=minval(x); high=maxval(x)
        if (low>=high) then
            res%message='Sample has no variability'
            return
        end if
        call golden_minimize(objective,low,high,best,fval)
        res=at_mean(best)
        if (res%status==0) res%nuisance=[best]
        if (res%status/=0) res%message='Infeasible constrained sample variance'
    contains
        function at_mean(mu) result(r)
            real(dp), intent(in) :: mu
            type(empirical_likelihood_result) :: r
            real(dp) :: g(n,2)
            g(:,1)=x-mu
            g(:,2)=g(:,1)**2-var0
            r=el_moment_test(g,1)
        end function at_mean
        function objective(z) result(value)
            real(dp), intent(in) :: z
            real(dp) :: value
            type(empirical_likelihood_result) :: r
            r=at_mean(z)
            value=huge_penalty
            if (r%status==0) value=r%statistic
        end function objective
    end function el_variance_test

    function el_skew_test(x,skew0) result(res)
        ! Profile empirical likelihood for the standardized third central moment.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: skew0
        type(empirical_likelihood_result) :: res
        res=el_shape_test(x,skew0=skew0)
    end function el_skew_test

    function el_kurt_test(x,kurt0) result(res)
        ! Profile empirical likelihood for excess kurtosis (normal value zero).
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: kurt0
        type(empirical_likelihood_result) :: res
        res=el_shape_test(x,kurt0=kurt0)
    end function el_kurt_test

    function el_joint_skew_kurt_test(x,skew0,kurt0) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: skew0
        real(dp), intent(in) :: kurt0
        type(empirical_likelihood_result) :: res
        res=el_shape_test(x,skew0,kurt0)
    end function el_joint_skew_kurt_test

    function el_shape_test(x,skew0,kurt0) result(res)
        ! Optimize two nuisance coordinates: scaled mean and log variance.
        ! At each candidate solve the ordinary linear-moment EL dual problem.
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: skew0
        real(dp), intent(in), optional :: kurt0
        type(empirical_likelihood_result) :: res
        type(empirical_likelihood_result) :: candidate
        integer, parameter :: nstarts=4
        real(dp), allocatable :: z(:)
        real(dp) :: loc,scale,scale2,mu0,v0,sd0,zlo,zhi,sk,kurt,trial(2),best(2),bestvalue
        real(dp) :: seeds(2,nstarts),scores(nstarts),steps(2),value,v,mu,unique(5)
        integer :: n,p,df,i,j,k,ns,nd
        logical :: has_sk,has_ku,converged,found
        has_sk=present(skew0); has_ku=present(kurt0)
        df=0
        sk=0.0_dp; kurt=0.0_dp
        if (has_sk) then
            df=df+1
            sk=skew0
        end if
        if (has_ku) then
            df=df+1
            kurt=kurt0
        end if
        n=size(x); p=df+2
        if (df<1 .or. n<=p .or. .not.all(ieee_is_finite(x)) .or. &
            .not.ieee_is_finite(sk) .or. .not.ieee_is_finite(kurt)) then
            res%message='Invalid sample or null shape parameter'
            return
        end if
        ! Midrange location avoids overflow in subtracting two extreme values.
        loc=0.5_dp*minval(x)+0.5_dp*maxval(x)
        scale=maxval(abs(x-loc))
        if (scale<sqrt(tiny(1.0_dp)) .or. scale>=sqrt(huge(1.0_dp))) then
            res%message='Sample range is zero or outside supported variance scale'
            return
        end if
        scale2=scale**2
        z=(x-loc)/scale
        ! Full moment rank requires sufficiently many distinct support values.
        nd=0
        do i=1,n
            if (any(abs(z(i)-unique(:nd))<=8.0_dp*epsilon(1.0_dp))) cycle
            nd=nd+1
            unique(nd)=z(i)
            if (nd>=p+1) exit
        end do
        if (nd<p+1) then
            res%message='Too few distinct sample values for shape moment constraints'
            return
        end if
        res%status=2
        res%message='No feasible converged shape profile optimum found'
        if (has_ku) then
            ! Equality in Pearson's inequality requires two-point support.
            if (kurt<=-2.0_dp) return
            if (has_sk) then
                if (abs(sk)>=sqrt(kurt+2.0_dp)) return
            end if
        end if
        zlo=minval(z); zhi=maxval(z)
        mu0=sum(z)/real(n,dp)
        v0=sum((z-mu0)**2)/real(n,dp)
        sd0=sqrt(v0)
        if (v0<=tiny(1.0_dp)) return
        scores=huge_penalty; seeds=0.0_dp; ns=0
        ! Try a neighborhood of the empirical moments, then a wider support grid
        ! when that neighborhood has no feasible point. A failed dual solve must
        ! not be taken as an acceptable profile optimum.
        call add_seed([mu0,log(v0)])
        do j=-2,2
            do i=-2,2
                if (i==0 .and. j==0) cycle
                call add_seed([mu0+0.35_dp*real(i,dp)*sd0, log(v0)+0.5_dp*real(j,dp)])
            end do
        end do
        if (ns==0) then
            do i=1,19
                mu=zlo+(zhi-zlo)*real(i,dp)/20.0_dp
                do j=1,12
                    v=(mu-zlo)*(zhi-mu)*exp(-0.5_dp*real(j,dp))
                    call add_seed([mu,log(v)])
                end do
            end do
        end if
        bestvalue=huge_penalty; found=.false.
        do k=1,ns
            steps=[max(0.02_dp,0.15_dp*sd0),0.20_dp]
            call simplex_minimize(objective,seeds(:,k),steps,best,value,1200,converged)
            if (.not.converged .or. value>=bestvalue) cycle
            candidate=at_params(best)
            if (candidate%status/=0) cycle
            res=candidate
            bestvalue=res%statistic
            trial=best
            found=.true.
        end do
        if (.not.found) return
        mu=trial(1); v=exp(trial(2))
        res%nuisance=[loc+scale*mu,scale2*v]
        if (.not.all(ieee_is_finite(res%nuisance)) .or. res%nuisance(2)<=tiny(1.0_dp)) then
            res%status=2
            res%message='Profile variance outside supported floating-point range'
            return
        end if
        ! Return multipliers for the original-unit mean, variance, and
        ! standardized third/fourth moments, respectively.
        if (scale<1.0_dp) then
            if (abs(res%multipliers(1))>huge(1.0_dp)*scale .or. &
                abs(res%multipliers(2))>huge(1.0_dp)*scale2) then
                res%status=2
                res%message='Shape multipliers outside supported floating-point range'
                return
            end if
        end if
        res%multipliers(1)=res%multipliers(1)/scale
        res%multipliers(2)=res%multipliers(2)/scale2
        j=2
        if (has_sk) then
            j=j+1
            res%multipliers(j)=res%multipliers(j)*v*sqrt(v)
        end if
        if (has_ku) res%multipliers(j+1)=res%multipliers(j+1)*v*v
        if (.not.all(ieee_is_finite(res%multipliers))) then
            res%status=2
            res%message='Shape multipliers outside supported floating-point range'
        end if
    contains
        subroutine add_seed(par)
            real(dp), intent(in) :: par(:)
            real(dp) :: f
            integer :: index,l
            f=objective(par)
            if (f>=scores(nstarts)) return
            do index=1,nstarts
                if (f>=scores(index)) cycle
                do l=nstarts,index+1,-1
                    scores(l)=scores(l-1); seeds(:,l)=seeds(:,l-1)
                end do
                scores(index)=f; seeds(:,index)=par
                ns=min(nstarts,ns+1)
                exit
            end do
        end subroutine add_seed

        function at_params(par) result(r)
            real(dp), intent(in) :: par(:)
            type(empirical_likelihood_result) :: r
            real(dp) :: g(n,p),centered(n),var,sd,support
            integer :: col
            if (.not.all(ieee_is_finite(par))) return
            if (par(1)<=zlo .or. par(1)>=zhi .or. par(2)<-30.0_dp .or. par(2)>1.0_dp) return
            var=exp(par(2)); sd=sqrt(var)
            if (var>=(par(1)-zlo)*(zhi-par(1))) return
            centered=z-par(1)
            support=maxval(abs(centered))/sd
            if (has_sk) then
                if (abs(sk)>=support) return
            end if
            if (has_ku) then
                if (kurt+3.0_dp>=support**2) return
            end if
            g(:,1)=centered
            g(:,2)=centered**2-var
            col=2
            if (has_sk) then
                col=col+1
                g(:,col)=centered**3-sk*var*sd
            end if
            if (has_ku) g(:,col+1)=centered**4-(kurt+3.0_dp)*var**2
            r=el_moment_test(g,df)
            if (r%status/=0) return
            ! Dual convergence alone is insufficient near a hull boundary.
            if (abs(sum(r%weights)-1.0_dp)>2.0e-7_dp .or. any(r%weights<=0.0_dp)) then
                r%status=2
                return
            end if
            ! Check in standardized moment units even for a small fitted variance.
            if (abs(dot_product(r%weights,g(:,1)))>2.0e-7_dp*sd .or. &
                abs(dot_product(r%weights,g(:,2)))>2.0e-7_dp*var) then
                r%status=2
                return
            end if
            col=2
            if (has_sk) then
                col=col+1
                if (abs(dot_product(r%weights,g(:,col)))>2.0e-7_dp*var*sd*max(1.0_dp,abs(sk))) then
                    r%status=2
                    return
                end if
            end if
            if (has_ku) then
                if (abs(dot_product(r%weights,g(:,col+1)))>2.0e-7_dp*var**2*max(1.0_dp,abs(kurt))) then
                    r%status=2
                    return
                end if
            end if
        end function at_params

        function objective(par) result(f)
            real(dp), intent(in) :: par(:)
            real(dp) :: f
            type(empirical_likelihood_result) :: r
            r=at_params(par)
            f=huge_penalty
            if (r%status==0) f=r%statistic
        end function objective
    end function el_shape_test

    function el_correlation_test(x,y,corr0) result(res)
        real(dp), intent(in) :: x(:) ! first variable sample
        real(dp), intent(in) :: y(:) ! second variable sample, same observation order
        real(dp), intent(in) :: corr0 ! null Pearson correlation, strictly between -1 and 1
        type(empirical_likelihood_result) :: res
        real(dp) :: a(4),step(4),best(4),fval,sx,sy
        integer :: n
        n=size(x)
        if (n/=size(y) .or. n<8 .or. .not.ieee_is_finite(corr0) .or. abs(corr0)>=1.0_dp) then
            res%message='Invalid bivariate sample or correlation'
            return
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) then
            res%message='Nonfinite sample value'
            return
        end if
        sx=sum((x-sum(x)/real(n,dp))**2)/real(n,dp)
        sy=sum((y-sum(y)/real(n,dp))**2)/real(n,dp)
        if (min(sx,sy)<=tiny(1.0_dp)) then
            res%message='Zero marginal variance'
            return
        end if
        a=[sum(x)/real(n,dp),log(sx),sum(y)/real(n,dp),log(sy)]
        step=[sqrt(sx)*0.13_dp,0.18_dp,sqrt(sy)*0.13_dp,0.18_dp]
        call simplex_minimize(objective,a,step,best,fval,1600)
        res=at_params(best)
        if (res%status==0) res%nuisance=[best(1),exp(best(2)),best(3),exp(best(4))]
        if (res%status/=0) res%message='No feasible nuisance-parameter optimum for correlation'
    contains
        function at_params(par) result(r)
            real(dp), intent(in) :: par(:)
            type(empirical_likelihood_result) :: r
            real(dp) :: g(n,5),v1,v2
            if (maxval(abs(par))>100.0_dp) return
            v1=exp(par(2));v2=exp(par(4))
            g(:,1)=x-par(1)
            g(:,2)=g(:,1)**2-v1
            g(:,3)=y-par(3)
            g(:,4)=g(:,3)**2-v2
            g(:,5)=g(:,1)*g(:,3)-corr0*sqrt(v1*v2)
            r=el_moment_test(g,1)
        end function at_params
        function objective(par) result(value)
            real(dp), intent(in) :: par(:)
            real(dp) :: value
            type(empirical_likelihood_result) :: r
            r=at_params(par)
            value=huge_penalty
            if (r%status==0) value=r%statistic
        end function objective
    end function el_correlation_test

    function el_mean_ci(x,alpha) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: alpha
        type(empirical_likelihood_ci_result) :: res
        res=el_ci(x,1,alpha)
    end function el_mean_ci

    function el_variance_ci(x,alpha) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: alpha
        type(empirical_likelihood_ci_result) :: res
        res=el_ci(x,2,alpha)
    end function el_variance_ci

    function el_skew_ci(x,alpha) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: alpha
        type(empirical_likelihood_ci_result) :: res
        res=el_ci(x,3,alpha)
    end function el_skew_ci

    function el_kurt_ci(x,alpha) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in), optional :: alpha
        type(empirical_likelihood_ci_result) :: res
        res=el_ci(x,4,alpha)
    end function el_kurt_ci

    function el_correlation_ci(x,y,alpha) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in), optional :: alpha
        type(empirical_likelihood_ci_result) :: res
        res=el_ci(x,5,alpha,y)
    end function el_correlation_ci

    function el_ci(x,mode,alpha,y) result(res)
        ! Project the empirical likelihood region onto the statistic. Since the
        ! probability region is compact and convex, its continuous image in R
        ! is an interval, equivalent to inverting the profile LR test.
        real(dp), intent(in) :: x(:)
        integer, intent(in) :: mode
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: y(:)
        type(empirical_likelihood_ci_result) :: res
        real(dp), allocatable :: z(:),b(:),w(:),g(:),seed(:),bestw(:),direction(:)
        real(dp) :: a,loc,scale,yloc,yscale,cut,lo,hi,mid,estimate,sgn,ans,best,lr
        integer :: n,i,j,k,side,it,its,ns,nlo
        logical :: ok,found,analytic
        n=size(x)
        a=0.05_dp
        if (present(alpha)) a=alpha
        if (.not.ieee_is_finite(a)) then
            res%message='Nonfinite significance level'
            return
        end if
        if (a<=0.0_dp .or. a>=1.0_dp) then
            res%message='Significance level must be between zero and one'
            return
        end if
        res%alpha=a
        if (n<2 .or. .not.all(ieee_is_finite(x))) then
            res%message='Invalid sample'
            return
        end if
        if ((mode>=2 .and. n<4) .or. (mode==5 .and. n<8)) then
            res%message='Insufficient observations'
            return
        end if
        loc=0.5_dp*minval(x)+0.5_dp*maxval(x)
        scale=maxval(abs(x-loc))
        if (scale<=0.0_dp) then
            res%message='Constant sample: regular empirical likelihood inference unavailable'
            return
        end if
        if (mode==2) then
            if (scale<sqrt(tiny(1.0_dp)) .or. scale>=sqrt(huge(1.0_dp))) then
                res%message='Variance scale outside supported floating-point range'
                return
            end if
        end if
        z=(x-loc)/scale
        allocate(b(n),w(n),g(n),seed(n),bestw(n),direction(n))
        b=0.0_dp
        if (mode==5) then
            if (.not.present(y)) return
            if (size(y)/=n .or. .not.all(ieee_is_finite(y))) then
                res%message='Invalid second sample'
                return
            end if
            yloc=0.5_dp*minval(y)+0.5_dp*maxval(y)
            yscale=maxval(abs(y-yloc))
            if (yscale<=0.0_dp) then
                res%message='Constant second sample'
                return
            end if
            b=(y-yloc)/yscale
        end if
        ! Invert the chi-square(1) survival function without external libraries.
        lo=0.0_dp; hi=4.0_dp
        do while (chi2_survival(hi,1)>a)
            hi=2.0_dp*hi
        end do
        do i=1,100
            mid=lo+0.5_dp*(hi-lo)
            if (chi2_survival(mid,1)>a) then
                lo=mid
            else
                hi=mid
            end if
        end do
        cut=lo+0.5_dp*(hi-lo)
        res%critical_value=cut
        w=1.0_dp/real(n,dp)
        call ci_moment(z,b,w,mode,estimate,g,ok)
        if (.not.ok) then
            res%message='Undefined sample statistic'
            return
        end if
        if (mode==5 .and. abs(estimate)>=1.0_dp-64.0_dp*epsilon(1.0_dp)) then
            res%message='Perfect or numerically perfect sample correlation'
            return
        end if
        res%estimate=original(estimate)
        res%status=2
        res%message='Unable to find converged feasible empirical likelihood endpoints'
        ! Mean needs only one linear solve. For nonlinear statistics use a
        ! deterministic multistart conditional-gradient method on the weight set.
        ns=0
        select case(mode)
        case(2)
            ns=2
        case(3,4)
            ns=4
        case(5)
            ns=5
        end select
        do side=1,2
            sgn=real(2*side-3,dp)
            best=-huge(1.0_dp); found=.false.; its=0; analytic=.false.
            if (mode==2 .and. side==2) then
                ! On exactly two support points, maximum variance is attained
                ! by half the mass on each point, if this is LR-feasible.
                lo=minval(z); hi=maxval(z)
                if (all(z<=lo .or. z>=hi)) then
                    nlo=count(z<=lo)
                    where (z<=lo)
                        w=0.5_dp/real(nlo,dp)
                    elsewhere
                        w=0.5_dp/real(n-nlo,dp)
                    end where
                    lr=-2.0_dp*sum(log(real(n,dp)*w))
                    if (lr<=cut) then
                        call ci_moment(z,b,w,mode,ans,g,ok)
                        if (ok) then
                            best=ans; bestw=w; found=.true.; analytic=.true.
                        end if
                    end if
                end if
            end if
            do j=0,2*ns
                if (analytic) exit
                seed=1.0_dp/real(n,dp)
                if (j>0) then
                    k=(j+1)/2
                    select case(k)
                    case(1)
                        direction=z
                    case(2)
                        direction=z*z
                    case(3)
                        if (mode==5) then
                            direction=b
                        else
                            direction=z**3
                        end if
                    case(4)
                        if (mode==5) then
                            direction=b*b
                        else
                            direction=z**4
                        end if
                    case(5)
                        direction=z*b
                    end select
                    if (mod(j,2)==0) direction=-direction
                    call ci_linear_weights(direction,cut,seed,ok)
                    if (.not.ok) cycle
                end if
                if (mode==1) then
                    call ci_linear_weights(sgn*z,cut,w,ok)
                    it=1
                    ans=dot_product(w,z)
                else
                    call ci_optimize(z,b,mode,sgn,cut,seed,w,ans,it,ok)
                end if
                its=its+it
                if (.not.ok) cycle
                if (sgn*ans<=best) cycle
                lr=-2.0_dp*sum(log(real(n,dp)*w))
                if (lr>cut+2.0e-6_dp*max(1.0_dp,cut)) cycle
                if (abs(sum(w)-1.0_dp)>2.0e-12_dp .or. minval(w)<=0.0_dp) cycle
                found=.true.; best=sgn*ans; bestw=w
            end do
            if (.not.found) return
            if (side==1) then
                res%lower=original(sgn*best)
                res%lower_weights=bestw
                res%lower_lr=-2.0_dp*sum(log(real(n,dp)*bestw))
                res%lower_iterations=its
            else
                res%upper=original(sgn*best)
                res%upper_weights=bestw
                res%upper_lr=-2.0_dp*sum(log(real(n,dp)*bestw))
                res%upper_iterations=its
            end if
        end do
        if (.not.all(ieee_is_finite([res%estimate,res%lower,res%upper]))) return
        if (res%lower>res%estimate .or. res%upper<res%estimate) return
        res%status=0
        res%message='OK'
    contains
        function original(t) result(v)
            real(dp), intent(in) :: t
            real(dp) :: v
            select case(mode)
            case(1)
                v=loc+scale*t
            case(2)
                v=(scale*scale)*t
            case default
                v=t
            end select
        end function original
    end function el_ci

    subroutine ci_moment(z,b,w,mode,value,g,ok)
        ! Moment and analytic gradient on the probability simplex. Constants
        ! in the gradient are immaterial to linear optimization on the simplex.
        real(dp), intent(in) :: z(:),b(:),w(:)
        integer, intent(in) :: mode
        real(dp), intent(out) :: value,g(:)
        logical, intent(out) :: ok
        real(dp) :: d(size(z)),e(size(z)),v,u,m3,m4,c,r
        ok=.false.; value=0.0_dp; g=0.0_dp
        d=z-dot_product(w,z)
        if (mode==1) then
            value=dot_product(w,z); g=z; ok=.true.
            return
        end if
        v=dot_product(w,d*d)
        if (v<=1.0e-100_dp) return
        select case(mode)
        case(2)
            value=v; g=d*d
        case(3)
            d=d/sqrt(v)
            m3=dot_product(w,d**3)
            value=m3; g=d**3-3.0_dp*d-1.5_dp*m3*d*d
        case(4)
            d=d/sqrt(v)
            m3=dot_product(w,d**3); m4=dot_product(w,d**4)
            value=m4-3.0_dp; g=d**4-4.0_dp*m3*d-2.0_dp*m4*d*d
        case(5)
            e=b-dot_product(w,b)
            u=dot_product(w,e*e)
            if (u<=1.0e-100_dp) return
            d=d/sqrt(v); e=e/sqrt(u)
            c=dot_product(w,d*e)
            r=max(-1.0_dp,min(1.0_dp,c))
            value=r; g=d*e-0.5_dp*c*(d*d+e*e)
        end select
        ok=ieee_is_finite(value) .and. all(ieee_is_finite(g))
    end subroutine ci_moment

    subroutine ci_linear_weights(g,cut,w,ok)
        ! Exact solution of max dot(g,w) with sum(w)=1 and
        ! -2 sum(log(n*w)) <= cut, via the reciprocal-weight (gamma) equation.
        real(dp), intent(in) :: g(:),cut
        real(dp), intent(out) :: w(:)
        logical, intent(out) :: ok
        real(dp) :: d(size(g)),logw(size(g)),span,lo,hi,mid,h,logsum,lr,nr
        integer :: i,n
        n=size(g); nr=real(n,dp)
        w=1.0_dp/nr; ok=.false.
        span=maxval(g)-minval(g)
        if (span<=tiny(1.0_dp)) then
            ok=.true.
            return
        end if
        d=(maxval(g)-g)/span
        ! Work with log distance beyond the largest gradient, so small gaps
        ! never disappear from t-g through cancellation.
        lo=-600.0_dp; hi=40.0_dp
        do i=1,64
            mid=lo+0.5_dp*(hi-lo)
            logw=-log(d+exp(mid))
            h=maxval(logw)
            logsum=h+log(sum(exp(logw-h)))
            lr=-2.0_dp*sum(logw-logsum+log(nr))
            if (lr>cut) then
                lo=mid
            else
                hi=mid
            end if
        end do
        logw=-log(d+exp(hi))
        h=maxval(logw)
        w=exp(logw-h)
        w=w/sum(w)
        if (minval(w)<=0.0_dp) return
        lr=-2.0_dp*sum(log(nr*w))
        ok=abs(lr-cut)<=1.0e-8_dp*max(1.0_dp,cut)
    end subroutine ci_linear_weights

    subroutine ci_optimize(z,b,mode,sgn,cut,start,w,value,iterations,ok)
        ! Frank-Wolfe with feasible Armijo line search. The exact linear
        ! subproblem provides a first-order stationarity gap for each endpoint.
        real(dp), intent(in) :: z(:),b(:),sgn,cut,start(:)
        integer, intent(in) :: mode
        real(dp), intent(out) :: w(:),value
        integer, intent(out) :: iterations
        logical, intent(out) :: ok
        real(dp) :: g(size(z)),s(size(z)),d(size(z)),trial(size(z)),tg(size(z))
        real(dp) :: gap,span,step,tvalue,lr,nr
        logical :: good
        integer :: i,j
        w=start; ok=.false.; iterations=0; nr=real(size(w),dp)
        call ci_moment(z,b,w,mode,value,g,good)
        if (.not.good) return
        do i=1,5000
            iterations=i
            call ci_linear_weights(sgn*g,cut,s,good)
            if (.not.good) return
            d=s-w
            gap=sgn*dot_product(g,d)
            span=maxval(g)-minval(g)
            lr=-2.0_dp*sum(log(nr*w))
            if (gap<=2.0e-13_dp*max(1.0_dp,span,abs(value)) .and. &
                lr<=cut+2.0e-6_dp*max(1.0_dp,cut)) then
                ok=.true.
                return
            end if
            if (gap<=0.0_dp) return
            step=1.0_dp
            do j=1,45
                trial=(1.0_dp-step)*w+step*s
                call ci_moment(z,b,trial,mode,tvalue,tg,good)
                if (good) then
                    if (sgn*(tvalue-value)>=1.0e-4_dp*step*gap) exit
                end if
                step=0.5_dp*step
            end do
            if (j>45) return
            w=trial; value=tvalue; g=tg
        end do
    end subroutine ci_optimize

    function el_regression_test(y,x,beta_null,param_nums,stochastic_exog) result(res)
        ! Regression EL with moments X' diag(w) (y-X beta)=0.
        real(dp), intent(in) :: y(:)  ! response, length n
        real(dp), intent(in) :: x(:,:) ! design matrix n-by-p (include constant column explicitly)
        real(dp), intent(in) :: beta_null(:) ! null beta for indices, or full beta if param_nums omitted
        integer, intent(in), optional :: param_nums(:) ! one-based coefficient indices tested
        logical, intent(in), optional :: stochastic_exog ! statsmodels stochastic_exog; default true
        type(empirical_likelihood_result) :: res
        integer :: n,p,nfix,i,j,nfree,idx(size(x,2)),free_idx(size(x,2)),df
        real(dp), allocatable :: bet(:),init(:),steps(:),best(:)
        real(dp) :: xtx(size(x,2),size(x,2)),xty(size(x,2)),ols(size(x,2)),fval
        logical :: ok,stochastic
        n=size(y);p=size(x,2)
        if (n/=size(x,1) .or. n<=p+1 .or. p<1 .or. .not.all(ieee_is_finite(y)) .or. &
            .not.all(ieee_is_finite(x))) then
            res%message='Invalid response/design matrix'
            return
        end if
        stochastic=.true.
        if (present(stochastic_exog)) stochastic=stochastic_exog
        df=size(beta_null);nfix=df
        if (df<1 .or. df>p .or. .not.all(ieee_is_finite(beta_null))) then
            res%message='Invalid number or value of restricted coefficients'
            return
        end if
        if (present(param_nums)) then
            if (size(param_nums)/=df) then
                res%message='Null coefficients and indices must have same length'
                return
            end if
            idx(1:df)=param_nums
        else
            idx(1:p)=[(i,i=1,p)]
            nfix=p
            if (df/=p) then
                res%message='Full beta vector required without coefficient indices'
                return
            end if
        end if
        if (nfix<1 .or. nfix>p .or. any(idx(1:nfix)<1) .or. any(idx(1:nfix)>p)) then
            res%message='Invalid restriction indices'
            return
        end if
        do i=1,nfix
            if (count(idx(1:nfix)==idx(i))>1) then
                res%message='Duplicate coefficient restriction index'
                return
            end if
        end do
        nfree=0
        do j=1,p
            if (any(idx(1:nfix)==j)) cycle
            nfree=nfree+1
            free_idx(nfree)=j
        end do
        allocate(bet(p));bet=0.0_dp
        bet(idx(1:nfix))=beta_null
        if (nfree>0) then
            xtx=matmul(transpose(x),x)
            xty=matmul(transpose(x),y)
            call solve_system(xtx,xty,ols,ok)
            if (.not.ok) then
                res%message='Cannot initialize regression nuisance parameters: singular X'
                return
            end if
            allocate(init(nfree),steps(nfree),best(nfree))
            init=ols(free_idx(1:nfree))
            steps=max(0.04_dp,abs(init)*0.15_dp)
            call simplex_minimize(objective,init,steps,best,fval,1400)
            bet(free_idx(1:nfree))=best
        end if
        res=at_beta(bet)
        if (res%status==0 .and. nfree>0) res%nuisance=bet
        if (res%status/=0) res%message='Empirical likelihood regression restrictions are infeasible'
    contains
        function at_beta(par) result(r)
            real(dp), intent(in) :: par(:)
            type(empirical_likelihood_result) :: r
            real(dp), allocatable :: g(:,:)
            real(dp) :: residual(n),means(p-1),moment2(p-1)
            integer :: k
            residual=y-matmul(x,par)
            if (stochastic .or. p==1) then
                allocate(g(n,p))
            else
                allocate(g(n,3*p-2))
            end if
            do k=1,p
                g(:,k)=x(:,k)*residual
            end do
            if (.not.stochastic .and. p>1) then
                means=sum(x(:,2:p),dim=1)/real(n,dp)
                moment2=sum(x(:,2:p)**2,dim=1)/real(n,dp)
                do k=1,p-1
                    g(:,p+k)=x(:,k+1)-means(k)
                    g(:,2*p-1+k)=x(:,k+1)**2-moment2(k)
                end do
            end if
            r=el_moment_test(g,nfix)
        end function at_beta
        function objective(par) result(value)
            real(dp), intent(in) :: par(:)
            real(dp) :: value,tmp(p)
            type(empirical_likelihood_result) :: r
            tmp=bet
            tmp(free_idx(1:nfree))=par
            r=at_beta(tmp)
            value=huge_penalty
            if (r%status==0) value=r%statistic
        end function objective
    end function el_regression_test

    subroutine solve_system(aa,bb,xx,ok)
        ! Gauss-Jordan elimination with pivoting for small dense systems.
        real(dp), intent(in) :: aa(:,:) ! square linear-system coefficient matrix
        real(dp), intent(in) :: bb(:)   ! right-hand-side vector
        real(dp), intent(out) :: xx(:)  ! solution vector if ok
        logical, intent(out) :: ok      ! true if full rank
        real(dp) :: a(size(bb),size(bb)),b(size(bb)),tmp(size(bb)),pivot,scale
        integer :: n,j,k,row
        n=size(bb);a=aa;b=bb;xx=0.0_dp;ok=.false.
        scale=maxval(abs(a))
        if (scale<=tiny(1.0_dp)) return
        do k=1,n
            row=k-1+maxloc(abs(a(k:n,k)),dim=1)
            pivot=a(row,k)
            if (abs(pivot)<1.0e-12_dp*scale) return
            if (row/=k) then
                tmp=a(k,:);a(k,:)=a(row,:);a(row,:)=tmp
                pivot=b(k);b(k)=b(row);b(row)=pivot
            end if
            pivot=a(k,k)
            a(k,:)=a(k,:)/pivot;b(k)=b(k)/pivot
            do j=1,n
                if (j==k) cycle
                pivot=a(j,k)
                a(j,:)=a(j,:)-pivot*a(k,:)
                b(j)=b(j)-pivot*b(k)
            end do
        end do
        xx=b;ok=all(ieee_is_finite(xx))
    end subroutine solve_system

    subroutine golden_minimize(f,lo,hi,best,value)
        procedure(scalar_function) :: f
        real(dp), intent(in) :: lo,hi   ! initial nuisance-parameter interval
        real(dp), intent(out) :: best,value ! optimum and minimum objective
        real(dp) :: a,b,c,d,fc,fd,phi
        integer :: it
        a=lo;b=hi;phi=(sqrt(5.0_dp)-1.0_dp)/2.0_dp
        c=b-phi*(b-a);d=a+phi*(b-a)
        fc=f(c);fd=f(d)
        do it=1,180
            if (abs(b-a)<2.0e-10_dp*max(1.0_dp,abs(a),abs(b))) exit
            if (fc<=fd) then
                b=d;d=c;fd=fc;c=b-phi*(b-a);fc=f(c)
            else
                a=c;c=d;fc=fd;d=a+phi*(b-a);fd=f(d)
            end if
        end do
        best=0.5_dp*(a+b);value=f(best)
    end subroutine golden_minimize

    subroutine simplex_minimize(f,x0,steps,best,value,max_iterations,converged)
        procedure(scalar_objective) :: f
        real(dp), intent(in) :: x0(:)     ! initial nuisance vector
        real(dp), intent(in) :: steps(:)  ! initial simplex step along each axis
        real(dp), intent(out) :: best(:)  ! optimized nuisance vector
        real(dp), intent(out) :: value    ! minimized objective
        integer, intent(in) :: max_iterations ! maximum simplex iterations
        logical, intent(out), optional :: converged
        real(dp) :: simplex(size(x0),size(x0)+1),fv(size(x0)+1)
        real(dp) :: centre(size(x0)),reflect(size(x0)),expand(size(x0)),contract(size(x0))
        real(dp) :: fr,fe,fc,tval,diameter
        integer :: m,i,j,k,worst
        m=size(x0)
        simplex(:,1)=x0
        do i=1,m
            simplex(:,i+1)=x0
            simplex(i,i+1)=simplex(i,i+1)+steps(i)
        end do
        do i=1,m+1
            fv(i)=f(simplex(:,i))
        end do
        do k=1,max_iterations
            do i=1,m+1
                do j=i+1,m+1
                    if (fv(j)<fv(i)) then
                        tval=fv(j);fv(j)=fv(i);fv(i)=tval
                        centre=simplex(:,j);simplex(:,j)=simplex(:,i);simplex(:,i)=centre
                    end if
                end do
            end do
            diameter=0.0_dp
            do i=2,m+1
                diameter=max(diameter,maxval(abs(simplex(:,i)-simplex(:,1)) / &
                    max(1.0_dp,abs(simplex(:,1)))))
            end do
            if (diameter<3.0e-8_dp .and. abs(fv(m+1)-fv(1))<1.0e-9_dp) exit
            centre=sum(simplex(:,1:m),dim=2)/real(m,dp)
            reflect=2.0_dp*centre-simplex(:,m+1);fr=f(reflect)
            if (fr<fv(1)) then
                expand=centre+2.0_dp*(reflect-centre);fe=f(expand)
                if (fe<fr) then
                    simplex(:,m+1)=expand;fv(m+1)=fe
                else
                    simplex(:,m+1)=reflect;fv(m+1)=fr
                end if
            else if (fr<fv(m)) then
                simplex(:,m+1)=reflect;fv(m+1)=fr
            else
                if (fr<fv(m+1)) then
                    contract=centre+0.5_dp*(reflect-centre)
                else
                    contract=centre+0.5_dp*(simplex(:,m+1)-centre)
                end if
                fc=f(contract)
                if (fc<min(fr,fv(m+1))) then
                    simplex(:,m+1)=contract;fv(m+1)=fc
                else
                    do i=2,m+1
                        simplex(:,i)=simplex(:,1)+0.5_dp*(simplex(:,i)-simplex(:,1))
                        fv(i)=f(simplex(:,i))
                    end do
                end if
            end if
        end do
        if (present(converged)) converged=k<=max_iterations
        worst=minloc(fv,dim=1)
        best=simplex(:,worst)
        value=fv(worst)
    end subroutine simplex_minimize

    pure function chi2_survival(x,df) result(p)
        real(dp), intent(in) :: x ! nonnegative chi-square statistic
        integer, intent(in) :: df ! positive integer chi-square degrees of freedom
        real(dp) :: p,t,z,aa
        integer :: j,first
        if (df<1 .or. x<0.0_dp) then
            p=0.0_dp;return
        end if
        if (x<=0.0_dp) then
            p=1.0_dp;return
        end if
        z=x*0.5_dp
        if (mod(df,2)==0) then
            p=exp(-z);aa=1.0_dp;first=2
        else
            p=erfc(sqrt(z));aa=0.5_dp;first=1
        end if
        do j=first+2,df,2
            t=exp(aa*log(z)-z-log_gamma(aa+1.0_dp))
            p=p+t;aa=aa+1.0_dp
        end do
        p=min(1.0_dp,max(0.0_dp,p))
    end function chi2_survival

end module statsmodels_emplike
