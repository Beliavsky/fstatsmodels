! SPDX-License-Identifier: MIT
! Equality-constrained GEE: reuse the ordinary GEE solvers in null-space coordinates.
module statsmodels_gee_constrained
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_gee, only: gee_results, gee_qic_results, gee_fit, gee_nested_fit, &
        gee_unstructured_fit, gee_stationary_fit
    use statsmodels_gee_ar1, only: gee_ar1_fit
    use statsmodels_gee_score, only: gee_score_test_result, gee_compare_score_test
    use statsmodels_glm_constrained, only: constraint_basis
    implicit none
    private
    integer, parameter :: dp=real64
    public :: gee_fit_constrained, gee_constrained_results

    type, extends(gee_results) :: gee_constrained_results
        integer :: constraint_rank=0, free_params=0
        real(dp) :: constraint_error=0.0_dp
        real(dp), allocatable :: particular_params(:), null_basis(:,:)
        logical, allocatable :: fixed_params(:)
        ! Retain the dynamic correlation-specific result for diagnostics and QIC.
        class(gee_results), allocatable :: reduced_fit
        type(gee_score_test_result) :: restriction_test
    contains
        procedure :: qic => constrained_qic
    end type
contains
    function gee_fit_constrained(y,x,groups,r,q,family,cov_struct,offset,time,dep_data, &
            max_iter,tol,cov_type,min_residual,min_eigen,ddof,max_lag,grid,relaxation,score_test,alpha,var_power, &
            ar1_time,statsmodels_compat,link,start_params) result(res)
        !! X includes any desired intercept. R has one column per column of X.
        !! At least one free coefficient and an identifiable reduced design are required.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in) :: q(:)
        character(len=*), intent(in), optional :: family
        character(len=*), intent(in), optional :: cov_struct
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: time(:)
        integer, intent(in), optional :: dep_data(:,:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        character(len=*), intent(in), optional :: cov_type
        real(dp), intent(in), optional :: min_residual
        real(dp), intent(in), optional :: min_eigen
        integer, intent(in), optional :: ddof
        integer, intent(in), optional :: max_lag
        logical, intent(in), optional :: grid
        real(dp), intent(in), optional :: relaxation
        logical, intent(in), optional :: score_test
        real(dp), intent(in), optional :: alpha,var_power
        real(dp), intent(in), optional :: ar1_time(:)
        logical, intent(in), optional :: statsmodels_compat
        character(len=*), intent(in), optional :: link
        real(dp), intent(in), optional :: start_params(:)
        type(gee_constrained_results) :: res
        real(dp), allocatable :: rs(:,:),qs(:),beta0(:),z(:,:),xr(:,:),off(:),beta(:),start_free(:)
        real(dp) :: nan,scale,rownorm,bound
        integer :: n,p,m,j,rank,istat
        logical :: test_restrictions
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%restriction_test%statistic=nan
        res%restriction_test%pvalue=nan
        res%restriction_test%message='Restriction test not evaluated'
        n=size(y)
        p=size(x,2)
        m=size(r,1)
        res%nobs=n
        if (present(family)) res%family=family
        if (present(cov_struct)) res%cov_struct=cov_struct
        res%message='Require finite y, X, R, q and matching group dimensions'
        if (n<3.or.p<1.or.size(x,1)/=n.or.size(groups)/=n.or.size(r,2)/=p.or.size(q)/=m) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x)).or. &
            .not.all(ieee_is_finite(r)).or..not.all(ieee_is_finite(q))) return
        allocate(rs(m,p),qs(m),off(n))
        rs=0.0_dp
        qs=0.0_dp
        off=0.0_dp
        if (present(offset)) then
            res%message='Require a finite offset of length n'
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            off=offset
        end if
        do j=1,m
            scale=maxval(abs(r(j,:)))
            if (scale<=0.0_dp) then
                if (abs(q(j))>0.0_dp) then
                    res%message='Inconsistent zero restriction row'
                    return
                end if
                cycle
            end if
            rs(j,:)=r(j,:)/scale
            rownorm=norm2(rs(j,:))
            rs(j,:)=rs(j,:)/rownorm
            qs(j)=(q(j)/scale)/rownorm
        end do
        res%message='Nonfinite scaled restrictions'
        if (.not.all(ieee_is_finite(qs))) return
        call constraint_basis(rs,qs,beta0,z,rank,istat)
        res%constraint_rank=rank
        if (istat/=0) then
            res%message='Inconsistent or ill-conditioned restrictions'
            return
        end if
        res%particular_params=beta0
        res%null_basis=z
        res%free_params=p-rank
        if (res%free_params==0) then
            res%message='Fully fixed GEE is unsupported; require at least one free parameter'
            return
        end if
        xr=matmul(x,z)
        off=off+matmul(x,beta0)
        if (present(link).or.present(start_params)) then
            if (res%cov_struct/='independence'.and.res%cov_struct/='exchangeable') then
                res%message='GEE link or starting values currently require independence or exchangeable correlation'
                return
            end if
        end if
        if (present(start_params)) then
            res%message='Require finite starting coefficients in original coordinates'
            if (size(start_params)/=p.or..not.all(ieee_is_finite(start_params))) return
            start_free=matmul(transpose(z),start_params-beta0)
        end if
        select case(res%cov_struct)
        case('independence','exchangeable')
            allocate(res%reduced_fit,source=gee_fit(y,xr,groups,family=family,cov_struct=res%cov_struct, &
                offset=off,max_iter=max_iter,tol=tol,cov_type=cov_type,alpha=alpha,var_power=var_power, &
                link=link,start_params=start_free))
        case('autoregressive','ar1')
            allocate(res%reduced_fit,source=gee_ar1_fit(y,xr,groups,family=family,offset=off, &
                max_iter=max_iter,tol=tol,cov_type=cov_type,alpha=alpha,var_power=var_power, &
                time=ar1_time,statsmodels_compat=statsmodels_compat))
        case('nested')
            if (.not.present(dep_data)) then
                res%message='Nested GEE requires dep_data'
                return
            end if
            allocate(res%reduced_fit,source=gee_nested_fit(y,xr,groups,dep_data,family=family,offset=off, &
                max_iter=max_iter,tol=tol,min_residual=min_residual,cov_type=cov_type,alpha=alpha,var_power=var_power))
        case('unstructured')
            if (.not.present(time)) then
                res%message='Unstructured GEE requires integer measurement occasions'
                return
            end if
            allocate(res%reduced_fit,source=gee_unstructured_fit(y,xr,groups,time,family=family,offset=off, &
                max_iter=max_iter,tol=tol,min_eigen=min_eigen,ddof=ddof,relaxation=relaxation,cov_type=cov_type, &
                alpha=alpha,var_power=var_power))
        case('stationary')
            allocate(res%reduced_fit,source=gee_stationary_fit(y,xr,groups,time=time,family=family,offset=off, &
                max_iter=max_iter,tol=tol,min_eigen=min_eigen,max_lag=max_lag,grid=grid, &
                relaxation=relaxation,cov_type=cov_type,alpha=alpha,var_power=var_power))
        case default
            res%message='Unsupported constrained GEE working correlation'
            return
        end select
        ! A base-type copy does not lose the dynamic correlation-specific state in reduced_fit.
        res%gee_results=res%reduced_fit
        if (res%status/=0) then
            res%message='Reduced GEE: '//trim(res%reduced_fit%message)
            ! Do not expose reduced coefficients as if they were full coefficients.
            if (allocated(res%params)) deallocate(res%params)
            if (allocated(res%cov_robust)) deallocate(res%cov_robust)
            if (allocated(res%cov_naive)) deallocate(res%cov_naive)
            if (allocated(res%cov_robust_bc)) deallocate(res%cov_robust_bc)
            if (allocated(res%bse)) deallocate(res%bse)
            if (allocated(res%zvalues)) deallocate(res%zvalues)
            if (allocated(res%pvalues)) deallocate(res%pvalues)
            return
        end if
        beta=beta0+matmul(z,res%reduced_fit%params)
        do j=1,m
            bound=1.0_dp+abs(qs(j))+dot_product(abs(rs(j,:)),abs(beta))
            res%constraint_error=max(res%constraint_error,abs(dot_product(rs(j,:),beta)-qs(j))/bound)
        end do
        if (.not.all(ieee_is_finite(beta)).or.res%constraint_error>1.0e-11_dp) then
            res%status=3
            res%converged=.false.
            res%message='Constraint reconstruction failed'
            return
        end if
        res%params=beta
        res%fixed_params=[(norm2(z(j,:))<=32.0_dp*epsilon(1.0_dp)*real(p,dp),j=1,p)]
        res%cov_robust=expand_cov(res%reduced_fit%cov_robust)
        res%cov_naive=expand_cov(res%reduced_fit%cov_naive)
        if (allocated(res%reduced_fit%cov_robust_bc)) then
            res%cov_robust_bc=expand_cov(res%reduced_fit%cov_robust_bc)
        end if
        res%bse=spread(nan,1,p)
        res%zvalues=res%bse
        res%pvalues=res%bse
        select case(res%cov_type)
        case('robust')
            if (res%n_groups>1) call inference(res%cov_robust)
        case('naive')
            call inference(res%cov_naive)
        case('bias_reduced')
            if (res%bias_reduced_available) call inference(res%cov_robust_bc)
        end select
        where(res%fixed_params) res%bse=0.0_dp
        test_restrictions=.true.
        if (present(score_test)) test_restrictions=score_test
        if (rank>0.and.test_restrictions) then
            ! The full design spans all alternative directions; the score routine
            ! removes the reduced-design directions and detects redundancy.
            res%restriction_test=gee_compare_score_test(res%reduced_fit,y,xr,x,groups,time=time,dep_data=dep_data)
        end if
    contains
        function expand_cov(c) result(out)
            real(dp), intent(in) :: c(:,:)
            real(dp) :: out(p,p)
            integer :: i
            if (.not.all(ieee_is_finite(c))) then
                out=nan
                return
            end if
            out=matmul(z,matmul(c,transpose(z)))
            out=0.5_dp*(out+transpose(out))
            do i=1,p
                if (res%fixed_params(i)) then
                    out(i,:)=0.0_dp
                    out(:,i)=0.0_dp
                end if
            end do
        end function
        subroutine inference(c)
            real(dp), intent(in) :: c(:,:)
            integer :: i
            if (.not.all(ieee_is_finite(c))) return
            do i=1,p
                if (res%fixed_params(i)) cycle
                res%bse(i)=sqrt(max(0.0_dp,c(i,i)))
                if (res%bse(i)<=0.0_dp) cycle
                res%zvalues(i)=beta(i)/res%bse(i)
                res%pvalues(i)=erfc(abs(res%zvalues(i))/sqrt(2.0_dp))
            end do
        end subroutine
    end function

    function constrained_qic(self,y,x,scale,cov_type,trace_method,n_step) result(res)
        class(gee_constrained_results), intent(in) :: self
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: scale
        character(len=*), intent(in), optional :: cov_type
        character(len=*), intent(in), optional :: trace_method
        integer, intent(in), optional :: n_step
        type(gee_qic_results) :: res
        res%message='QIC requires the original constrained GEE design and a converged fit'
        if (self%status/=0.or..not.self%converged) return
        if (.not.allocated(self%reduced_fit).or..not.allocated(self%null_basis)) return
        if (size(x,1)/=self%nobs.or.size(y)/=self%nobs.or.size(x,2)/=size(self%null_basis,1)) return
        res=self%reduced_fit%qic(y,matmul(x,self%null_basis),scale,cov_type,trace_method,n_step)
    end function
end module statsmodels_gee_constrained
