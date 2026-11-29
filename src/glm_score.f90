! SPDX-License-Identifier: MIT
! Canonical GLM score tests with efficient-score nuisance projection.
module statsmodels_glm_score
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_glm, only: glm_results, glm_binomial, glm_poisson
    use statsmodels_glm_constrained, only: glm_constrained_results, glm_fit_constrained
    use statsmodels_regression, only: add_constant
    use scifort_incomplete_gamma, only: gammaincc
    use scifort_linalg, only: cholesky_lower, solve_lower, linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: rank_tol=1.0e-12_dp
    public :: glm_score_test, glm_score_test_constrained, glm_score_test_from_null, glm_score_test_result

    type :: glm_score_test_result
        real(dp) :: statistic=0.0_dp, pvalue=1.0_dp, null_score_norm=0.0_dp
        integer :: df=0, rank_null=0, rank_full=0, null_fit_status=-1
        integer :: status=1 ! 0 success; 1 invalid; 2 null fit; 3 no tested directions; 4 singular covariance
        character(len=12) :: cov_type='nonrobust'
        character(len=160) :: message='Not evaluated'
        real(dp), allocatable :: null_params(:), fittedvalues(:)
        real(dp), allocatable :: efficient_score(:), score_covariance(:,:)
    end type
contains
    function glm_score_test(y,x,exog_extra,family,add_intercept,offset,cov_type,max_iter,tol, &
                            statsmodels_compat) result(res)
        !! Test additional columns, with zero coefficients under the null.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: exog_extra(:,:)
        character(len=*), intent(in) :: family
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        character(len=*), intent(in), optional :: cov_type
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        logical, intent(in), optional :: statsmodels_compat
        type(glm_score_test_result) :: res
        type(glm_results) :: fit
        real(dp), allocatable :: design(:,:), fixed(:)
        res%message='Need finite matching response and designs with at least three observations'
        if (size(y)<3.or.size(x,1)/=size(y).or.size(exog_extra,1)/=size(y)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(exog_extra))) return
        design=x
        if (present(add_intercept)) then
            if (add_intercept) design=add_constant(x)
        end if
        allocate(fixed(size(y)))
        fixed=0.0_dp
        if (present(offset)) then
            res%message='Invalid offset'
            if (size(offset)/=size(y).or..not.all(ieee_is_finite(offset))) return
            fixed=offset
        end if
        select case(family)
        case('binomial')
            fit=glm_binomial(y,design,offset=fixed,max_iter=max_iter,tol=tol)
        case('poisson')
            fit=glm_poisson(y,design,offset=fixed,max_iter=max_iter,tol=tol)
        case default
            res%message='Supported families are binomial and poisson'
            return
        end select
        res%null_fit_status=fit%status
        if (fit%status/=0) then
            res%status=2
            res%message='Null GLM: '//trim(fit%message)
            return
        end if
        res=glm_score_test_from_null(y,fit%fittedvalues,design,exog_extra,family,cov_type,statsmodels_compat)
        res%null_fit_status=fit%status
        res%null_params=fit%params
    end function

    function glm_score_test_constrained(y,x,r,q,family,add_intercept,offset,cov_type,max_iter,tol, &
                                        statsmodels_compat,exog_extra) result(res)
        !! Test R*beta=q, optionally jointly with zero coefficients on extra columns.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in) :: q(:)
        character(len=*), intent(in) :: family
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        character(len=*), intent(in), optional :: cov_type
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        logical, intent(in), optional :: statsmodels_compat
        real(dp), intent(in), optional :: exog_extra(:,:)
        type(glm_score_test_result) :: res
        type(glm_constrained_results) :: fit
        real(dp), allocatable :: design(:,:), alternative(:,:)
        if (present(exog_extra)) then
            res%message='Extra design must match response and be finite'
            if (size(exog_extra,1)/=size(y).or..not.all(ieee_is_finite(exog_extra))) return
        end if
        fit=glm_fit_constrained(y,x,r,q,family,add_intercept,offset,max_iter,tol,lr_test=.false.)
        res%null_fit_status=fit%status
        if (fit%status/=0) then
            res%status=2
            res%message='Restricted GLM: '//trim(fit%message)
            return
        end if
        design=x
        if (fit%inserted_intercept) design=add_constant(x)
        if (present(exog_extra)) then
            allocate(alternative(size(y),size(design,2)+size(exog_extra,2)))
            alternative(:,:size(design,2))=design
            alternative(:,size(design,2)+1:)=exog_extra
        else
            alternative=design
        end if
        res=glm_score_test_from_null(y,fit%fittedvalues,matmul(design,fit%null_basis), &
                                     alternative,family,cov_type,statsmodels_compat)
        res%null_fit_status=fit%status
        res%null_params=fit%params
    end function

    function glm_score_test_from_null(y,mu,nuisance,exog_extra,family,cov_type,statsmodels_compat) result(res)
        !! Evaluate at externally fitted means. Nuisance columns span the free
        !! directions of the null predictor; extra columns span added directions.
        !! For canonical links observed and expected information coincide.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: nuisance(:,:)
        real(dp), intent(in) :: exog_extra(:,:)
        character(len=*), intent(in) :: family
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: statsmodels_compat
        type(glm_score_test_result) :: res
        real(dp), allocatable :: w(:), residual(:), u(:,:), v(:,:), scores(:,:), &
            cov(:,:), l(:,:), s(:), solution(:), scales(:)
        real(dp) :: nan, scale
        integer :: n,j,k,pass,istat
        logical :: robust,compat
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%statistic=nan
        res%pvalue=nan
        n=size(y)
        res%message='Need finite response, means and matching designs with n>=3'
        if (n<3.or.size(mu)/=n.or.size(nuisance,1)/=n.or.size(exog_extra,1)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(mu)).or. &
            .not.all(ieee_is_finite(nuisance)).or..not.all(ieee_is_finite(exog_extra))) return
        robust=.false.
        if (present(cov_type)) then
            select case(cov_type)
            case('nonrobust')
            case('HC0','hc0')
                robust=.true.
                res%cov_type='HC0'
            case default
                res%message='cov_type must be nonrobust or HC0'
                return
            end select
        end if
        compat=.false.
        if (present(statsmodels_compat)) compat=statsmodels_compat
        select case(family)
        case('binomial')
            res%message='Bernoulli responses must be 0/1 and means strictly between 0 and 1'
            if (any(y/=0.0_dp.and.y/=1.0_dp).or.any(mu<=0.0_dp.or.mu>=1.0_dp)) return
            w=sqrt(mu)*sqrt(1.0_dp-mu)
        case('poisson')
            res%message='Poisson responses must be nonnegative integers and means strictly positive'
            if (any(y<0.0_dp.or.y/=anint(y)).or.any(mu<=0.0_dp)) return
            w=sqrt(mu)
        case default
            res%message='Supported families are binomial and poisson'
            return
        end select
        residual=(y-mu)/w
        res%message='Nonfinite standardized residual'
        if (.not.all(ieee_is_finite(residual))) return
        res%fittedvalues=mu
        call weighted_columns(nuisance,w,u)
        call orthogonalize(u,res%rank_null)
        ! Reject nonstationary supplied null means rather than silently testing
        ! at an arbitrary parameter vector.
        if (res%rank_null>0) res%null_score_norm=norm2(matmul(transpose(u(:,:res%rank_null)),residual))
        if (res%null_score_norm>1.0e-6_dp*(1.0_dp+norm2(residual))) then
            res%status=2
            res%message='Null means do not satisfy nuisance score equations'
            return
        end if
        call weighted_columns(exog_extra,w,v)
        do j=1,size(v,2)
            do pass=1,2
                v(:,j)=v(:,j)-matmul(u(:,:res%rank_null),matmul(transpose(u(:,:res%rank_null)),v(:,j)))
            end do
        end do
        call orthogonalize(v,k)
        res%df=k
        res%rank_full=res%rank_null+k
        if (k==0) then
            res%status=3
            res%message='No additional identifiable score directions'
            return
        end if
        if (res%rank_full>=n) then
            res%status=3
            res%message='Full model must have positive residual degrees of freedom'
            return
        end if
        scores=v(:,:k)*spread(residual,2,k)
        s=sum(scores,dim=1)
        res%efficient_score=s
        allocate(cov(k,k))
        cov=0.0_dp
        if (.not.robust) then
            do j=1,k
                cov(j,j)=1.0_dp
            end do
            res%statistic=dot_product(s,s)
        else
            ! HC0 uses uncentered efficient scores; statsmodels 0.14.6
            ! uses n times centered sample covariance with denominator n-1.
            if (compat) scores=scores-spread(s/real(n,dp),1,n)
            allocate(scales(k),l(k,k),solution(k))
            do j=1,k
                scales(j)=norm2(scores(:,j))
                if (scales(j)<=tiny(1.0_dp).or..not.ieee_is_finite(scales(j))) then
                    res%status=4
                    res%message='Singular robust score covariance'
                    return
                end if
            end do
            cov=matmul(transpose(scores),scores)
            scale=1.0_dp
            if (compat) scale=real(n,dp)/real(n-1,dp)
            res%score_covariance=scale*cov
            do j=1,k
                scores(:,j)=scores(:,j)/scales(j)
            end do
            cov=matmul(transpose(scores),scores)
            call cholesky_lower(cov,l,istat)
            if (istat/=linalg_status_success.or.any([(l(j,j)<=1.0e-7_dp,j=1,k)])) then
                res%status=4
                res%message='Singular or ill-conditioned robust score covariance'
                return
            end if
            call solve_lower(l,(s/scales)/sqrt(scale),solution,istat)
            if (istat/=linalg_status_success) then
                res%status=4
                res%message='Robust score covariance solve failed'
                return
            end if
            res%statistic=dot_product(solution,solution)
        end if
        if (.not.robust) res%score_covariance=cov
        if (.not.ieee_is_finite(res%statistic)) then
            res%status=4
            res%message='Nonfinite score statistic'
            return
        end if
        res%pvalue=gammaincc(0.5_dp*real(k,dp),0.5_dp*res%statistic)
        res%status=0
        res%message='OK'
    end function

    subroutine weighted_columns(x,w,a)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: w(:)
        real(dp), allocatable, intent(out) :: a(:,:)
        real(dp) :: scale,length
        integer :: j
        allocate(a(size(x,1),size(x,2)))
        a=0.0_dp
        do j=1,size(x,2)
            scale=maxval(abs(x(:,j)))
            if (scale<=0.0_dp) cycle
            a(:,j)=(x(:,j)/scale)*(w/maxval(w))
            length=norm2(a(:,j))
            if (length>0.0_dp) a(:,j)=a(:,j)/length
        end do
    end subroutine

    subroutine orthogonalize(a,rank)
        !! Pivoted twice-reorthogonalized Gram-Schmidt on prescaled columns.
        !! Do not rescale residual columns after nuisance projection.
        real(dp), intent(inout) :: a(:,:)
        integer, intent(out) :: rank
        real(dp), allocatable :: tmp(:)
        real(dp) :: best,length
        integer :: j,l,pivot,pass,h
        allocate(tmp(size(a,1)))
        rank=0
        do j=1,min(size(a,1),size(a,2))
            best=0.0_dp
            pivot=j
            do l=j,size(a,2)
                length=norm2(a(:,l))
                if (length>best) then
                    best=length
                    pivot=l
                end if
            end do
            if (best<=rank_tol) exit
            tmp=a(:,j)
            a(:,j)=a(:,pivot)
            a(:,pivot)=tmp
            do pass=1,2
                do h=1,j-1
                    a(:,j)=a(:,j)-a(:,h)*dot_product(a(:,h),a(:,j))
                end do
            end do
            length=norm2(a(:,j))
            if (length<=rank_tol) exit
            a(:,j)=a(:,j)/length
            rank=j
            do l=j+1,size(a,2)
                do pass=1,2
                    a(:,l)=a(:,l)-a(:,j)*dot_product(a(:,j),a(:,l))
                end do
            end do
        end do
    end subroutine
end module statsmodels_glm_score
