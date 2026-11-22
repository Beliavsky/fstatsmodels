! SPDX-License-Identifier: MIT
! Oaxaca-Blinder mean-gap decomposition (two-fold and three-fold).
! Equations and conventions follow statsmodels.stats.oaxaca.OaxacaBlinder 0.14.6.
module statsmodels_oaxaca
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_regression, only : regression_results, ols
    implicit none
    private
    integer, parameter :: dp = real64
    public :: oaxaca_two_fold, oaxaca_three_fold, oaxaca_results

    type :: oaxaca_results
        !! For two-fold: unexplained, explained, gap. For three-fold:
        !! endowments, coefficients, interaction, gap, as in Python statsmodels.
        real(dp) :: unexplained = 0.0_dp       !! Two-fold unexplained component
        real(dp) :: explained = 0.0_dp         !! Two-fold explained component
        real(dp) :: endowments = 0.0_dp        !! Three-fold characteristic component
        real(dp) :: coefficients = 0.0_dp      !! Three-fold coefficient component
        real(dp) :: interaction = 0.0_dp       !! Three-fold interaction component
        real(dp) :: gap = 0.0_dp               !! First-group mean minus second-group mean
        real(dp) :: group_first = 0.0_dp       !! First (optionally higher-mean) group label
        real(dp) :: group_second = 0.0_dp      !! Second group label
        integer :: n_first = 0                 !! Observations in first group
        integer :: n_second = 0                !! Observations in second group
        integer :: model_type = 0              !! 2 for two-fold, 3 for three-fold
        integer :: status = 1                  !! Zero on success, nonzero on invalid input
        character(len=24) :: method = ''        !! Two-fold coefficient reference choice
        character(len=160) :: message = 'Not evaluated' !! Status explanation
        real(dp), allocatable :: params_first(:)     !! First-group OLS coefficients
        real(dp), allocatable :: params_second(:)    !! Second-group OLS coefficients
        real(dp), allocatable :: params_reference(:) !! Two-fold nondiscriminatory coefficients
        real(dp), allocatable :: mean_first(:)       !! First-group mean design vector
        real(dp), allocatable :: mean_second(:)      !! Second-group mean design vector
    end type oaxaca_results

    type :: oaxaca_work
        real(dp), allocatable :: design_full(:,:) !! Original design, adding intercept if requested
        real(dp), allocatable :: design_reduced(:,:) !! Original design without grouping column
        real(dp), allocatable :: beta_first(:)  !! First-group fitted coefficients
        real(dp), allocatable :: beta_second(:) !! Second-group fitted coefficients
        real(dp), allocatable :: mean_first(:)  !! First-group mean predictors
        real(dp), allocatable :: mean_second(:) !! Second-group mean predictors
        real(dp) :: gap = 0.0_dp               !! Signed group mean gap
        real(dp) :: label_first = 0.0_dp       !! First group label
        real(dp) :: label_second = 0.0_dp      !! Second group label
        integer :: n_first = 0                 !! First group size
        integer :: n_second = 0                !! Second group size
        integer :: n_weight_first = 0          !! Original lower-label group size (Cotton convention)
        integer :: n_weight_second = 0         !! Original upper-label group size (Cotton convention)
        integer :: status = 1                  !! Zero when valid
        character(len=160) :: message = 'Not prepared' !! Failure description
    end type oaxaca_work

contains

    function oaxaca_two_fold(y, exog, bifurcate, hasconst, swap, method, weight) result(out)
        !! Two-fold Oaxaca-Blinder decomposition (statsmodels OaxacaBlinder.two_fold).
        !! In contrast to Python, bifurcate is a 1-based column index.
        real(dp), intent(in) :: y(:)                !! Observed response, (n)
        real(dp), intent(in) :: exog(:,:)           !! Predictors including group column, (n,p)
        integer, intent(in) :: bifurcate            !! Group-indicator column, 1 <= bifurcate <= p
        logical, optional, intent(in) :: hasconst   !! Is intercept already in exog? (default true)
        logical, optional, intent(in) :: swap       !! Make first group higher mean? (default true)
        character(len=*), optional, intent(in) :: method !! pooled/nuemark/cotton/reimers/self_submitted
        real(dp), optional, intent(in) :: weight    !! First-group coefficient weight for self_submitted
        type(oaxaca_results) :: out
        type(oaxaca_work) :: work
        type(regression_results) :: fit
        real(dp), allocatable :: beta_ref(:)
        integer :: k, b
        character(len=24) :: choice

        call prepare_oaxaca(y, exog, bifurcate, hasconst, swap, work)
        if (work%status/=0) then
            out%message=work%message
            return
        end if
        call initialize_result(work, out)
        choice='pooled'
        if (present(method)) choice=trim(adjustl(method))
        out%method=choice
        k=size(work%beta_first)
        b=bifurcate
        select case(choice)
        case('pooled')
            fit=ols(y,work%design_full)
            if (fit%status/=0 .or. fit%rank/=size(work%design_full,2)) then
                out%message='Pooled design is rank deficient or invalid'
                return
            end if
            allocate(beta_ref(k))
            beta_ref(:b-1)=fit%params(:b-1)
            beta_ref(b:)=fit%params(b+1:)
        case('nuemark')
            fit=ols(y,work%design_reduced)
            if (fit%status/=0 .or. fit%rank/=k) then
                out%message='Group-free pooled design is rank deficient or invalid'
                return
            end if
            beta_ref=fit%params
        case('cotton')
            ! Match statsmodels 0.14.6: the Cotton sample-size weights are
            ! recorded BEFORE optional mean-order swapping. Result n_first
            ! and n_second still describe the groups actually fitted.
            beta_ref=(real(work%n_weight_first,dp)*work%beta_first + &
                real(work%n_weight_second,dp)*work%beta_second)/real(size(y),dp)
        case('reimers')
            beta_ref=0.5_dp*(work%beta_first+work%beta_second)
        case('self_submitted')
            if (.not.present(weight)) then
                out%message='self_submitted method requires weight'
                return
            end if
            if (.not.ieee_is_finite(weight)) then
                out%message='Coefficient weight must be finite'
                return
            end if
            if (weight<0.0_dp .or. weight>1.0_dp) then
                out%message='Coefficient weight must lie in [0,1]'
                return
            end if
            beta_ref=weight*work%beta_first+(1.0_dp-weight)*work%beta_second
        case default
            out%message='Unknown two-fold method'
            return
        end select
        out%params_reference=beta_ref
        out%explained=dot_product(work%mean_first-work%mean_second,beta_ref)
        out%unexplained=dot_product(work%mean_first,work%beta_first-beta_ref) + &
                        dot_product(work%mean_second,beta_ref-work%beta_second)
        out%model_type=2
        out%status=0
        out%message='OK'
    end function oaxaca_two_fold

    function oaxaca_three_fold(y, exog, bifurcate, hasconst, swap) result(out)
        !! Three-fold Oaxaca-Blinder decomposition (endowments, coefficients, interaction).
        real(dp), intent(in) :: y(:)                !! Observed response, (n)
        real(dp), intent(in) :: exog(:,:)           !! Predictors including group column, (n,p)
        integer, intent(in) :: bifurcate            !! Group-indicator column, 1 <= bifurcate <= p
        logical, optional, intent(in) :: hasconst   !! Is intercept already in exog? (default true)
        logical, optional, intent(in) :: swap       !! Make first group higher mean? (default true)
        type(oaxaca_results) :: out
        type(oaxaca_work) :: work

        call prepare_oaxaca(y, exog, bifurcate, hasconst, swap, work)
        if (work%status/=0) then
            out%message=work%message
            return
        end if
        call initialize_result(work, out)
        out%endowments=dot_product(work%mean_first-work%mean_second,work%beta_second)
        out%coefficients=dot_product(work%mean_second,work%beta_first-work%beta_second)
        out%interaction=dot_product(work%mean_first-work%mean_second, &
                                    work%beta_first-work%beta_second)
        out%model_type=3
        out%status=0
        out%message='OK'
    end function oaxaca_three_fold

    subroutine initialize_result(work, out)
        type(oaxaca_work), intent(in) :: work      !! Prepared group data and OLS coefficients
        type(oaxaca_results), intent(inout) :: out !! Result to populate
        out%gap=work%gap
        out%group_first=work%label_first
        out%group_second=work%label_second
        out%n_first=work%n_first
        out%n_second=work%n_second
        out%params_first=work%beta_first
        out%params_second=work%beta_second
        out%mean_first=work%mean_first
        out%mean_second=work%mean_second
    end subroutine initialize_result

    subroutine prepare_oaxaca(y, exog, bifurcate, hasconst, swap, work)
        real(dp), intent(in) :: y(:)              !! Dependent observations, (n)
        real(dp), intent(in) :: exog(:,:)         !! Design including group indicator, (n,p)
        integer, intent(in) :: bifurcate          !! Group column index (1-based)
        logical, optional, intent(in) :: hasconst !! True if original design includes intercept
        logical, optional, intent(in) :: swap     !! Swap groups to have nonnegative gap
        type(oaxaca_work), intent(out) :: work    !! Prepared design matrices and fits
        real(dp), allocatable :: yf(:),ys(:),xf(:,:),xs(:,:),beta_tmp(:),mean_tmp(:)
        type(regression_results) :: f_fit, s_fit
        real(dp) :: low, high, tmp, gap
        integer :: n, p, k, i, j, c, nf, ns, ifirst, isecond, ntmp
        logical :: supplied_const, want_swap

        n=size(y)
        p=size(exog,2)
        if (n/=size(exog,1) .or. n==0 .or. p<2) then
            work%message='y and exog shapes must be (n) and (n,p), n>0, p>=2'
            return
        end if
        if (bifurcate<1 .or. bifurcate>p) then
            work%message='bifurcate must index an existing design column'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(exog))) then
            work%message='All response and predictor entries must be finite'
            return
        end if
        low=minval(exog(:,bifurcate))
        high=maxval(exog(:,bifurcate))
        if (low==high) then
            work%message='Grouping column must contain exactly two distinct values'
            return
        end if
        if (any(exog(:,bifurcate)/=low .and. exog(:,bifurcate)/=high)) then
            work%message='Grouping column must contain exactly two distinct values'
            return
        end if
        supplied_const=.true.
        if (present(hasconst)) supplied_const=hasconst
        want_swap=.true.
        if (present(swap)) want_swap=swap
        k=p-1
        if (.not.supplied_const) k=k+1
        nf=count(exog(:,bifurcate)==low)
        ns=n-nf
        if (nf<=k .or. ns<=k) then
            work%message='Both groups need more observations than regression columns'
            return
        end if
        allocate(work%design_reduced(n,k),work%design_full(n,p+merge(0,1,supplied_const)))
        allocate(yf(nf),ys(ns),xf(nf,k),xs(ns,k))
        if (supplied_const) then
            work%design_full=exog
        else
            work%design_full(:,1:p)=exog
            work%design_full(:,p+1)=1.0_dp
        end if
        c=0
        do j=1,p
            if (j==bifurcate) cycle
            c=c+1
            work%design_reduced(:,c)=exog(:,j)
        end do
        if (.not.supplied_const) work%design_reduced(:,k)=1.0_dp
        ifirst=0
        isecond=0
        do i=1,n
            if (exog(i,bifurcate)==low) then
                ifirst=ifirst+1
                yf(ifirst)=y(i)
                xf(ifirst,:)=work%design_reduced(i,:)
            else
                isecond=isecond+1
                ys(isecond)=y(i)
                xs(isecond,:)=work%design_reduced(i,:)
            end if
        end do
        f_fit=ols(yf,xf)
        s_fit=ols(ys,xs)
        if (f_fit%status/=0 .or. s_fit%status/=0 .or. f_fit%rank/=k .or. s_fit%rank/=k) then
            work%message='Group-specific design is rank deficient or OLS fitting failed'
            return
        end if
        work%mean_first=sum(xf,dim=1)/real(nf,dp)
        work%mean_second=sum(xs,dim=1)/real(ns,dp)
        work%beta_first=f_fit%params
        work%beta_second=s_fit%params
        gap=sum(yf)/real(nf,dp)-sum(ys)/real(ns,dp)
        work%n_first=nf
        work%n_second=ns
        work%n_weight_first=nf
        work%n_weight_second=ns
        work%label_first=low
        work%label_second=high
        work%gap=gap
        if (want_swap .and. gap<0.0_dp) then
            beta_tmp=work%beta_first
            work%beta_first=work%beta_second
            work%beta_second=beta_tmp
            mean_tmp=work%mean_first
            work%mean_first=work%mean_second
            work%mean_second=mean_tmp
            ntmp=work%n_first
            work%n_first=work%n_second
            work%n_second=ntmp
            tmp=work%label_first
            work%label_first=work%label_second
            work%label_second=tmp
            work%gap=-gap
        end if
        work%status=0
        work%message='OK'
    end subroutine prepare_oaxaca
end module statsmodels_oaxaca
