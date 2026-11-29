! SPDX-License-Identifier: MIT
! Independent implementation corresponding to statsmodels OneWayLS (0.14.6).
module statsmodels_oneway_ls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : regression_results, hypothesis_results, ols, wls, add_constant
    use scifort_incomplete_beta, only : betainc
    use scifort_incomplete_gamma, only : gammaincc
    use scifort_math, only : log1p_safe
    implicit none
    private
    integer, parameter :: dp=real64
    public :: oneway_ls_fit, oneway_ls, oneway_ls_results, oneway_ls_pair_result
    type :: oneway_ls_pair_result
        integer :: group1=0, group2=0
        type(hypothesis_results) :: f_test, wald_test
    end type
    type :: oneway_ls_results
        integer, allocatable :: group_labels(:), group_nobs(:)
        real(dp), allocatable :: group_scale(:), group_params(:,:), weights(:)
        type(regression_results), allocatable :: by_group(:)
        type(regression_results) :: pooled, joint
        type(hypothesis_results) :: overall_f, overall_wald, chow, lr_test, variance_test
        type(oneway_ls_pair_result), allocatable :: pairs(:)
        integer :: nobs=0, nvars=0, ngroups=0, status=1
        logical :: het=.false., legacy_weights=.false., inserted_intercept=.false.
        logical :: chow_exact_reference=.false., overall_f_exact_reference=.false.
        character(len=12) :: cov_type='nonrobust'
        character(len=200) :: message='Not fitted'
    end type
    interface oneway_ls
        module procedure oneway_ls_fit
    end interface
contains
    function oneway_ls_fit(y,x,groups,het,add_intercept,cov_type,legacy_weights) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        logical, intent(in), optional :: het
        logical, intent(in), optional :: add_intercept
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: legacy_weights
        type(oneway_ls_results) :: res
        real(dp), allocatable :: design(:,:), joint_x(:,:), r(:,:)
        integer, allocatable :: ix(:), labels(:), sorted(:), work(:), rows(:), group_id(:)
        integer :: n,k,g,ng,i,j,a,b,df,ndiff,np,ipos
        real(dp) :: delta_ss, ratio, fval, lrv, weighted_scale, bartlett, correction, nan
        logical :: make_const
        n=size(y)
        res%nobs=n
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        if (size(x,1)/=n .or. size(groups)/=n .or. n<4) then
            res%message='Expected conformable y, x and groups, with n>=4'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) then
            res%message='Nonfinite y or x'
            return
        end if
        if (present(het)) res%het=het
        if (present(legacy_weights)) res%legacy_weights=legacy_weights
        if (res%legacy_weights .and. .not.res%het) then
            res%message='legacy_weights requires het=.true.'
            return
        end if
        if (present(cov_type)) then
            select case(trim(cov_type))
            case('nonrobust','HC0','HC1','HC2','HC3')
                res%cov_type=trim(cov_type)
            case default
                res%message='cov_type must be nonrobust or HC0-HC3'
                return
            end select
        end if
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        if (make_const) then
            design=add_constant(x)
        else
            design=x
        end if
        k=size(design,2)
        res%nvars=k
        res%inserted_intercept=k>size(x,2)
        if (k<1 .or. k>=n) then
            res%message='Require 1<=number of regressors<n'
            return
        end if
        sorted=groups
        allocate(work(n),labels(n),group_id(n),ix(n))
        call sort_labels(sorted,work,1,n)
        ng=1
        labels(1)=sorted(1)
        do i=2,n
            if (sorted(i)==sorted(i-1)) cycle
            ng=ng+1
            labels(ng)=sorted(i)
        end do
        res%ngroups=ng
        if (ng<2 .or. ng>n/(k+1)) then
            res%message='Require at least two groups, each with more observations than regressors'
            return
        end if
        res%group_labels=labels(:ng)
        allocate(res%group_nobs(ng),res%group_scale(ng),res%group_params(k,ng),res%by_group(ng),res%weights(n))
        res%group_nobs=0
        do i=1,n
            g=label_index(labels(:ng),groups(i))
            group_id(i)=g
            res%group_nobs(g)=res%group_nobs(g)+1
            ix(i)=i
        end do
        if (any(res%group_nobs<=k)) then
            res%message='Each group must have more observations than regressors'
            return
        end if
        res%weights=1.0_dp
        do g=1,ng
            rows=pack(ix,group_id==g)
            res%by_group(g)=ols(y(rows),design(rows,:),cov_type=res%cov_type)
            if (res%by_group(g)%status/=0 .or. res%by_group(g)%rank/=k) then
                res%status=2
                res%message='A group regression failed or is rank deficient'
                return
            end if
            res%group_params(:,g)=res%by_group(g)%params
            res%group_scale(g)=res%by_group(g)%scale
            if (.not.ieee_is_finite(res%group_scale(g))) then
                res%status=2
                res%message='Nonfinite group residual variance'
                return
            end if
            if (res%het) then
                if (res%group_scale(g)<=0.0_dp) then
                    res%status=2
                    res%message='Heterogeneous weights require positive group residual variances'
                    return
                end if
                if (res%legacy_weights) then
                    res%weights(rows)=sqrt(res%group_scale(g))
                else
                    if (res%group_scale(g)<1.0_dp/huge(1.0_dp)) then
                        res%status=2
                        res%message='Inverse group residual variance overflows'
                        return
                    end if
                    res%weights(rows)=1.0_dp/res%group_scale(g)
                end if
            end if
        end do
        ! Reference-group coding X, I(group=2)*X, ..., I(group=ng)*X.
        allocate(joint_x(n,k*ng),source=0.0_dp)
        joint_x(:,:k)=design
        do i=1,n
            g=group_id(i)
            if (g==1) cycle
            joint_x(i,(g-1)*k+1:g*k)=design(i,:)
        end do
        if (res%het) then
            res%pooled=wls(y,design,res%weights,cov_type=res%cov_type)
            res%joint=wls(y,joint_x,res%weights,cov_type=res%cov_type)
        else
            res%pooled=ols(y,design,cov_type=res%cov_type)
            res%joint=ols(y,joint_x,cov_type=res%cov_type)
        end if
        if (res%pooled%status/=0 .or. res%joint%status/=0 .or. res%pooled%rank/=k .or. res%joint%rank/=k*ng) then
            res%status=2
            res%message='Pooled or joint regression failed or is rank deficient'
            return
        end if
        if (.not.ieee_is_finite(res%joint%ssr) .or. .not.ieee_is_finite(res%pooled%ssr)) then
            res%status=2
            res%message='Nonfinite residual sum of squares'
            return
        end if
        df=res%joint%df_resid
        ndiff=k*(ng-1)
        allocate(r(ndiff,k*ng),source=0.0_dp)
        do j=1,ndiff
            r(j,k+j)=1.0_dp
        end do
        res%overall_f=res%joint%f_test(r)
        res%overall_wald=wald_from_f(res%overall_f)
        deallocate(r)
        ! Pairwise contrasts use the same joint model and denominator df.
        np=ng*(ng-1)/2
        allocate(res%pairs(np),r(k,k*ng))
        ipos=0
        do a=1,ng-1
            do b=a+1,ng
                ipos=ipos+1
                res%pairs(ipos)%group1=labels(a)
                res%pairs(ipos)%group2=labels(b)
                r=0.0_dp
                do j=1,k
                    if (a>1) r(j,(a-1)*k+j)=1.0_dp
                    r(j,(b-1)*k+j)=-1.0_dp
                end do
                res%pairs(ipos)%f_test=res%joint%f_test(r)
                res%pairs(ipos)%wald_test=wald_from_f(res%pairs(ipos)%f_test)
            end do
        end do
        ! Nested-model RSS difference evaluated without cancellation.
        res%chow_exact_reference=.not.res%het
        res%overall_f_exact_reference=.not.res%het .and. res%cov_type=='nonrobust'
        res%chow%statistic=nan
        res%chow%pvalue=nan
        res%lr_test%statistic=nan
        res%lr_test%pvalue=nan
        res%variance_test%statistic=nan
        res%variance_test%pvalue=nan
        if (res%joint%ssr>0.0_dp .and. res%pooled%ssr>0.0_dp) then
            delta_ss=sum(res%weights*(res%joint%fittedvalues-res%pooled%fittedvalues)**2)
            ratio=delta_ss/res%joint%ssr
            fval=ratio*real(df,dp)/real(ndiff,dp)
            lrv=real(n,dp)*log1p_safe(ratio)
            if (ieee_is_finite(fval)) then
                res%chow%statistic=fval
                res%chow%df_num=ndiff
                res%chow%df_denom=df
                res%chow%distribution='F'
                res%chow%pvalue=betainc(0.5_dp*real(df,dp),0.5_dp*real(ndiff,dp),1.0_dp/(1.0_dp+ratio))
                res%chow%status=0
                res%chow%message='OK'
            end if
            if (ieee_is_finite(lrv)) then
                res%lr_test%statistic=lrv
                res%lr_test%df_num=ndiff
                res%lr_test%distribution='chi2'
                res%lr_test%pvalue=gammaincc(0.5_dp*real(ndiff,dp),0.5_dp*lrv)
                res%lr_test%status=0
                res%lr_test%message='OK'
            end if
        end if
        ! Bartlett-style test using residual (not sample-mean) df.
        if (all(res%group_scale>0.0_dp)) then
            weighted_scale=sum(real(res%group_nobs-k,dp)*res%group_scale)/real(df,dp)
            if (weighted_scale>0.0_dp .and. ieee_is_finite(weighted_scale)) then
                bartlett=real(df,dp)*log(weighted_scale)-sum(real(res%group_nobs-k,dp)*log(res%group_scale))
                correction=1.0_dp+(sum(1.0_dp/real(res%group_nobs-k,dp))-1.0_dp/real(df,dp))/ &
                    (3.0_dp*real(ng-1,dp))
                res%variance_test%statistic=max(0.0_dp,bartlett/correction)
                res%variance_test%df_num=ng-1
                res%variance_test%distribution='chi2'
                res%variance_test%pvalue=gammaincc(0.5_dp*real(ng-1,dp),0.5_dp*res%variance_test%statistic)
                res%variance_test%status=0
                res%variance_test%message='OK'
            end if
        end if
        res%status=0
        res%message='OK; check individual test status before use'
    end function

    function wald_from_f(ft) result(wt)
        type(hypothesis_results), intent(in) :: ft
        type(hypothesis_results) :: wt
        wt=ft
        if (ft%status/=0) return
        wt%statistic=ft%statistic*real(ft%df_num,dp)
        wt%df_denom=0
        wt%distribution='chi2'
        wt%pvalue=gammaincc(0.5_dp*real(ft%df_num,dp),0.5_dp*wt%statistic)
    end function

    recursive subroutine sort_labels(a,work,lo,hi)
        integer, intent(inout) :: a(:)
        integer, intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call sort_labels(a,work,lo,mid)
        call sort_labels(a,work,mid+1,hi)
        i=lo
        j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=a(j)
                j=j+1
            else if (j>hi) then
                work(k)=a(i)
                i=i+1
            else if (a(i)<=a(j)) then
                work(k)=a(i)
                i=i+1
            else
                work(k)=a(j)
                j=j+1
            end if
        end do
        a(lo:hi)=work(lo:hi)
    end subroutine

    integer function label_index(labels,value) result(idx)
        integer, intent(in) :: labels(:)
        integer, intent(in) :: value
        integer :: lo,hi,mid
        lo=1
        hi=size(labels)
        idx=0
        do while(lo<=hi)
            mid=lo+(hi-lo)/2
            if (labels(mid)==value) then
                idx=mid
                return
            else if (labels(mid)<value) then
                lo=mid+1
            else
                hi=mid-1
            end if
        end do
    end function
end module statsmodels_oneway_ls
