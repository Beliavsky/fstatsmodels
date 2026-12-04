! SPDX-License-Identifier: MIT
! Robust GEE score tests for nested mean models (null fit only).
module statsmodels_gee_score
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_gee, only: gee_log_variance, gee_family_parameters_valid, gee_new_link, gee_link_derivative, &
        gee_results, gee_nested_results, gee_unstructured_results, &
        gee_stationary_results, gee_regularized_results, nested_sort, nested_matrices, &
        unstructured_matrices, stationary_matrices, gee_linear_solve, unstructured_cholesky
    use statsmodels_gee_ar1, only: ar1_matrices
    use scifort_incomplete_gamma, only: gammaincc
    implicit none
    private
    integer, parameter :: dp=real64
    public :: gee_compare_score_test, gee_score_test, gee_score_test_result
    type :: gee_score_test_result
        real(dp) :: statistic=0.0_dp, pvalue=1.0_dp, null_score_norm=0.0_dp
        integer :: df=0, rank_null=0, rank_full=0, n_groups=0
        ! 0 success; 1 invalid; 2 rank/working covariance; 3 no added directions; 4 singular score covariance
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp), allocatable :: efficient_score(:), score_covariance(:,:)
    end type
    interface gee_score_test
        module procedure gee_compare_score_test
    end interface
contains
    function gee_compare_score_test(fit,y,x,exog_extra,groups,time,dep_data) result(res)
        !! Fit must be the unpenalized null model for y, x, groups and the supplied schedule.
        !! Offsets are already included in fit%fittedvalues. Test added columns jointly.
        class(gee_results), intent(in) :: fit
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: exog_extra(:,:)
        integer, intent(in) :: groups(:)
        integer, intent(in), optional :: time(:)
        integer, intent(in), optional :: dep_data(:,:)
        type(gee_score_test_result) :: res
        integer :: n,p,q,m,i,j,l,k,g,ng,rank,pass,h
        integer, allocatable :: labels(:,:),ord(:),tmp(:),first(:,:),counts(:),ti(:)
        real(dp), allocatable :: design(:,:),w(:),v(:),dmu(:),z(:),mu(:),bread(:,:),score(:),meat(:,:), &
            proj(:,:),extra(:,:),cov(:,:),chol(:,:),s(:),diag(:)
        real(dp) :: a,b,nan
        logical :: ok
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%statistic=nan
        res%pvalue=nan
        n=size(y)
        p=size(x,2)
        q=size(exog_extra,2)
        res%message='Require a converged ordinary GEE null fit and matching finite data'
        if (fit%weighted) then
            res%message='Weighted GEE score tests are not implemented'
            return
        end if
        if (fit%status/=0.or..not.fit%converged) return
        if (.not.allocated(fit%params).or..not.allocated(fit%fittedvalues)) return
        if (n<3.or.p<1.or.q<1.or.p>=n.or.size(x,1)/=n.or.size(exog_extra,1)/=n.or.size(groups)/=n) return
        if (size(fit%params)/=p.or.size(fit%fittedvalues)/=n.or.fit%nobs/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x)).or. &
            .not.all(ieee_is_finite(exog_extra)).or..not.all(ieee_is_finite(fit%fittedvalues))) return
        if (maxval(abs(y))>1.0e60_dp.or.maxval(abs(fit%fittedvalues))>1.0e60_dp) return
        select type(fit)
        class is(gee_regularized_results)
            res%message='Regularized null models are unsupported'
            return
        end select
        k=1
        select case(fit%cov_struct)
        case('independence','exchangeable','autoregressive')
            k=2
        case('nested')
            select type(fit)
            class is(gee_nested_results)
                if (.not.present(dep_data).or..not.allocated(fit%correlations)) return
                k=size(fit%correlations)
                if (size(dep_data,1)/=n.or.size(dep_data,2)/=k-1) return
            class default
                return
            end select
        case('stationary')
            select type(fit)
            class is(gee_stationary_results)
                k=2
            class default
                res%message='Use the original stationary GEE result, not its base-type slice'
                return
            end select
        case('unstructured')
            select type(fit)
            class is(gee_unstructured_results)
                k=2
            class default
                res%message='Use the original unstructured GEE result, not its base-type slice'
                return
            end select
        case default
            res%message='Unsupported working correlation'
            return
        end select
        allocate(labels(n,k),ord(n),tmp(n),first(n+1,k),counts(k),ti(n))
        labels(:,1)=groups
        if (k>1) then
            labels(:,2)=[(i,i=1,n)]
        end if
        select type(fit)
        class is(gee_nested_results)
            if (.not.present(dep_data).or..not.allocated(fit%correlations)) return
            if (size(dep_data,1)/=n.or.size(dep_data,2)/=k-1) return
            if (.not.all(ieee_is_finite(fit%correlations))) return
            if (any(fit%correlations<0.0_dp).or.sum(fit%correlations)>=1.0_dp) return
            labels(:,2:k)=dep_data
        class is(gee_unstructured_results)
            if (.not.present(time).or..not.allocated(fit%occasions).or..not.allocated(fit%correlation)) return
            if (size(time)/=n) return
            if (size(fit%correlation,1)/=size(fit%occasions).or. &
                size(fit%correlation,2)/=size(fit%occasions)) return
            if (.not.all(ieee_is_finite(fit%correlation))) return
            do i=1,n
                j=findloc(fit%occasions,time(i),dim=1)
                if (j==0) then
                    res%message='Measurement occasion absent from fitted model'
                    return
                end if
                labels(i,2)=j
            end do
        class is(gee_stationary_results)
            if (.not.allocated(fit%correlation)) return
            if (.not.all(ieee_is_finite(fit%correlation))) return
            if (lbound(fit%correlation,1)/=0.or.ubound(fit%correlation,1)/=fit%max_lag) return
            if (.not.fit%grid) then
                if (.not.present(time)) return
                if (size(time)/=n) return
                labels(:,2)=time
            end if
        end select
        ord=[(i,i=1,n)]
        call nested_sort(labels,ord,tmp,1,n)
        counts=1
        first(1,:)=1
        do i=2,n
            do l=1,k
                if (labels(ord(i),l)/=labels(ord(i-1),l)) then
                    do j=l,k
                        counts(j)=counts(j)+1
                        first(counts(j),j)=i
                    end do
                    exit
                end if
            end do
        end do
        do l=1,k
            first(counts(l)+1,l)=n+1
        end do
        ng=counts(1)
        res%n_groups=ng
        if (ng/=fit%n_groups.or.ng<2) then
            res%message='Need matching null clusters and at least two independent clusters'
            return
        end if
        if (allocated(fit%ar1_time)) then
            res%message='Require the original nongrid AR(1) observation order and schedule'
            if (size(fit%ar1_time)/=n.or..not.all(ieee_is_finite(fit%ar1_time))) return
            do g=1,ng
                do i=first(g,1)+1,first(g+1,1)-1
                    if (fit%ar1_time(ord(i))-fit%ar1_time(ord(i-1))<1.0e-8_dp) return
                end do
            end do
        end if
        if (k>1) ti=labels(ord,2)
        select type(fit)
        class is(gee_stationary_results)
            if (fit%grid) then
                do g=1,ng
                    do i=first(g,1),first(g+1,1)-1
                        ti(i)=i-first(g,1)
                    end do
                end do
            end if
        end select
        if (fit%cov_struct=='unstructured'.or.fit%cov_struct=='stationary') then
            do g=1,ng
                do i=first(g,1)+1,first(g+1,1)-1
                    if (ti(i)==ti(i-1)) then
                        res%message='Duplicate measurement occasion in cluster'
                        return
                    end if
                end do
            end do
        end if
        allocate(mu(n),v(n),dmu(n),z(n),design(n,min(n,p+q)),w(n))
        mu=fit%fittedvalues(ord)
        select case(fit%family)
        case('gaussian')
            v=1.0_dp
            dmu=1.0_dp
        case('binomial')
            if (any(y/=0.0_dp.and.y/=1.0_dp).or.any(mu<=0.0_dp.or.mu>=1.0_dp)) return
            dmu=mu*(1.0_dp-mu)
            v=max(1.0e-12_dp,dmu)
        case('poisson')
            if (any(y<0.0_dp.or.y/=anint(y)).or.any(mu<=0.0_dp)) return
            dmu=mu
            v=max(1.0e-12_dp,mu)
        case('gamma','inverse_gaussian')
            if (any(y<=0.0_dp).or.any(mu<=0.0_dp)) return
            dmu=mu
            v=mu*mu
            if (fit%family=='inverse_gaussian') v=v*mu
            if (.not.all(ieee_is_finite(v)).or.any(v<=0.0_dp)) return
        case('negative_binomial','tweedie')
            if (any(y<0.0_dp).or.any(mu<=0.0_dp)) return
            if (.not.gee_family_parameters_valid(fit%family,fit%alpha,fit%var_power)) return
            dmu=mu
            v=gee_log_variance(fit%family,mu,fit%alpha,fit%var_power)
            if (.not.all(ieee_is_finite(v)).or.any(v<=0.0_dp)) return
        case default
            return
        end select
        if (gee_new_link(fit%family,fit%link)) then
            call gee_link_derivative(fit%family,fit%link,mu,dmu,ok)
            if (.not.ok) return
            if (fit%family=='binomial') v=mu*(1.0_dp-mu)
        end if
        z=(y(ord)-mu)/sqrt(v)
        ! Euclidean rank-revealing basis of the null and enlarged design.
        ! Rescale to unit RMS to avoid tiny pivots in the sensitivity solves.
        rank=0
        do j=1,p+q
            if (j<=p) then
                w=x(ord,j)
            else
                w=exog_extra(ord,j-p)
            end if
            a=maxval(abs(w))
            if (a>0.0_dp) then
                w=w/a
                b=sqrt(dot_product(w,w))
                w=w/b
                do pass=1,2
                    do i=1,rank
                        w=w-design(:,i)*(dot_product(design(:,i),w)/real(n,dp))
                    end do
                end do
                b=sqrt(dot_product(w,w))
                if (b>1.0e-12_dp.and.rank<size(design,2)) then
                    rank=rank+1
                    design(:,rank)=sqrt(real(n,dp))*w/b
                end if
            end if
            if (j==p) then
                res%rank_null=rank
                if (rank/=p) then
                    res%status=2
                    res%message='Rank-deficient null design'
                    return
                end if
            end if
        end do
        res%rank_full=rank
        m=rank-p
        res%df=m
        if (m==0) then
            res%status=3
            res%message='No additional independent design directions'
            return
        end if
        if (m>=ng) then
            res%status=4
            res%message='Too few independent clusters for score covariance'
            return
        end if
        allocate(bread(rank,rank),score(rank),meat(rank,rank),proj(p,m),extra(n,m), &
            cov(m,m),chol(m,m),s(m),diag(m))
        call matrices(design(:,:rank),bread,score,meat,ok)
        res%status=2
        res%message='Invalid working correlation or singular null information'
        if (.not.ok) return
        res%null_score_norm=maxval(abs(score(:p)))
        ! Prevent inference at a materially nonstationary null fit. Relative to
        ! the natural scale of the score (total absolute Pearson residual).
        if (res%null_score_norm>1.0e-5_dp*max(1.0_dp,sum(abs(z)))) then
            res%message='Null score is not close to zero; check model and schedule'
            return
        end if
        do h=1,m
            call gee_linear_solve(bread(:p,:p),bread(:p,p+h),proj(:,h),ok)
            if (.not.ok) return
        end do
        extra=design(:,p+1:rank)-matmul(design(:,:p),proj)
        ! Recompute cluster scores directly in efficient coordinates, rather
        ! than subtracting nearly equal sandwich blocks.
        call matrices(extra,cov,s,chol,ok)
        if (.not.ok) return
        cov=0.5_dp*(chol+transpose(chol))
        res%efficient_score=s
        res%score_covariance=cov
        res%status=4
        res%message='Singular cluster-robust efficient score covariance'
        do j=1,m
            if (cov(j,j)<=0.0_dp.or..not.ieee_is_finite(cov(j,j))) return
            diag(j)=sqrt(cov(j,j))
        end do
        do j=1,m
            cov(:,j)=cov(:,j)/diag/diag(j)
        end do
        call unstructured_cholesky(cov,chol,ok)
        if (.not.ok) return
        if (minval([(chol(j,j),j=1,m)])<1.0e-6_dp) return
        s=s/diag
        do j=1,m
            s(j)=(s(j)-dot_product(chol(j,:j-1),s(:j-1)))/chol(j,j)
        end do
        res%statistic=dot_product(s,s)
        if (.not.ieee_is_finite(res%statistic)) return
        res%pvalue=gammaincc(0.5_dp*real(m,dp),0.5_dp*res%statistic)
        res%status=0
        res%message='Score test evaluated'
    contains
        subroutine matrices(a,b,s,c,ok)
            real(dp), intent(in) :: a(:,:)
            real(dp), intent(out) :: b(:,:),s(:),c(:,:)
            logical, intent(out) :: ok
            real(dp), allocatable :: d(:,:),avg(:),sg(:)
            real(dp) :: rho,den,den2
            integer :: j,i,g,lo,hi,nn,np
            select type(fit)
            class is(gee_nested_results)
                call nested_matrices(a,v,dmu,z,first,counts,fit%correlations,b,s,c)
                ok=.true.
            class is(gee_unstructured_results)
                call unstructured_matrices(a,v,dmu,z,first(:ng+1,1),ti,fit%correlation,b,s,ok,c)
            class is(gee_stationary_results)
                call stationary_matrices(a,v,dmu,z,first(:ng+1,1),ti,fit%correlation,b,s,ok,c)
            class default
                if (allocated(fit%ar1_time)) then
                    call ar1_matrices(a,v,dmu,z,first(:ng+1,1),fit%dep_params,b,s,c,time=fit%ar1_time(ord))
                    ok=all(ieee_is_finite(b)).and.all(ieee_is_finite(s)).and.all(ieee_is_finite(c))
                    return
                end if
                np=size(a,2)
                allocate(d(maxval(first(2:ng+1,1)-first(:ng,1)),np+1),avg(np+1),sg(np))
                rho=fit%dep_params
                if (fit%cov_struct=='independence') rho=0.0_dp
                ok=.false.
                if (.not.ieee_is_finite(rho).or.abs(rho)>=1.0_dp) return
                b=0.0_dp
                s=0.0_dp
                c=0.0_dp
                do g=1,ng
                    lo=first(g,1)
                    hi=first(g+1,1)-1
                    nn=hi-lo+1
                    do j=1,np
                        d(:nn,j)=a(lo:hi,j)*dmu(lo:hi)/sqrt(v(lo:hi))
                    end do
                    d(:nn,np+1)=z(lo:hi)
                    if (fit%cov_struct=='autoregressive') then
                        den=sqrt(1.0_dp-rho*rho)
                        do i=nn,2,-1
                            d(i,:)=(d(i,:)-rho*d(i-1,:))/den
                        end do
                    else if (nn>1) then
                        den=1.0_dp+real(nn-1,dp)*rho
                        if (den<=0.0_dp) return
                        den=sqrt(den)
                        den2=sqrt(1.0_dp-rho)
                        avg=sum(d(:nn,:),dim=1)/real(nn,dp)
                        do i=1,nn
                            d(i,:)=(d(i,:)-avg)/den2+avg/den
                        end do
                    end if
                    b=b+matmul(transpose(d(:nn,:np)),d(:nn,:np))
                    sg=matmul(transpose(d(:nn,:np)),d(:nn,np+1))
                    s=s+sg
                    do j=1,np
                        c(:,j)=c(:,j)+sg*sg(j)
                    end do
                end do
                ok=.true.
            end select
            ok=ok.and.all(ieee_is_finite(b)).and.all(ieee_is_finite(s)).and.all(ieee_is_finite(c))
        end subroutine
    end function
end module statsmodels_gee_score
