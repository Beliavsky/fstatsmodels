! SPDX-License-Identifier: MIT
! Equality-constrained canonical GLMs, using a null-space parameterization.
module statsmodels_glm_constrained
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_glm, only: glm_results, glm_binomial, glm_poisson
    use statsmodels_regression, only: add_constant
    use scifort_incomplete_gamma, only: gammaincc
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: rank_tol=1.0e-12_dp
    public :: glm_fit_constrained, glm_constrained_results
    public :: constraint_basis ! Shared internal null-space helper; caller normalizes restriction rows.

    type, extends(glm_results) :: glm_constrained_results
        integer :: constraint_rank=0, lr_df=0, unrestricted_status=-1
        logical :: lr_available=.false.
        real(dp) :: constraint_error=0.0_dp ! maximum scaled equality residual
        real(dp) :: lr_statistic=0.0_dp, lr_pvalue=1.0_dp, unrestricted_llf=0.0_dp
        real(dp), allocatable :: particular_params(:), null_basis(:,:)
        logical, allocatable :: fixed_params(:)
    end type
contains
    function glm_fit_constrained(y,x,r,q,family,add_intercept,offset,max_iter,tol,lr_test) result(res)
        !! R*beta=q. R columns follow the full design, including a possible inserted intercept.
        !! The reduced GLM has design X*Z and offset offset+X*beta0, where R*Z=0.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in) :: q(:)
        character(len=*), intent(in) :: family
        logical, intent(in), optional :: add_intercept
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        logical, intent(in), optional :: lr_test
        type(glm_constrained_results) :: res
        type(glm_results) :: fit, unrestricted
        real(dp), allocatable :: design(:,:), beta0(:), z(:,:), fixed(:), reduced_offset(:), beta(:), cov(:,:)
        real(dp), allocatable :: rs(:,:), qs(:)
        real(dp) :: nan, scale, rownorm, error_bound
        integer :: n,k,m,j,rank,status
        logical :: inserted, make_const, compare

        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%lr_statistic=nan
        res%lr_pvalue=nan
        res%unrestricted_llf=nan
        n=size(y)
        res%nobs=n
        res%family=family
        res%message='Need finite y, x and compatible R, q; n>=3'
        if (n<3.or.size(x,1)/=n.or.size(x,2)<1) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x))) return
        make_const=.false.
        if (present(add_intercept)) make_const=add_intercept
        design=x
        if (make_const) design=add_constant(x)
        k=size(design,2)
        inserted=k>size(x,2)
        m=size(r,1)
        if (size(r,2)/=k.or.size(q)/=m) return
        if (.not.all(ieee_is_finite(r)).or..not.all(ieee_is_finite(q))) return
        res%message='Supported families are binomial (Bernoulli logit) and poisson (log link)'
        if (family/='binomial'.and.family/='poisson') return
        allocate(fixed(n))
        fixed=0.0_dp
        if (present(offset)) then
            res%message='Need finite offset of length n'
            if (size(offset)/=n.or..not.all(ieee_is_finite(offset))) return
            fixed=offset
        end if
        ! Normalize each nonzero restriction independently. This makes the rank
        ! decision insensitive to arbitrary units or sign changes in the rows.
        allocate(rs(m,k),qs(m))
        rs=0.0_dp
        qs=0.0_dp
        do j=1,m
            scale=maxval(abs(r(j,:)))
            if (scale<=0.0_dp) then
                if (abs(q(j))>0.0_dp) then
                    res%status=2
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
        res%message='Scaled restriction right-hand side is nonfinite'
        if (.not.all(ieee_is_finite(qs))) return
        call constraint_basis(rs,qs,beta0,z,rank,status)
        res%constraint_rank=rank
        if (status/=0) then
            res%status=2
            res%message='Restrictions inconsistent or too ill-conditioned'
            return
        end if
        res%particular_params=beta0
        res%null_basis=z
        reduced_offset=fixed+matmul(design,beta0)
        fit=fit_family(y,matmul(design,z),family,reduced_offset,max_iter,tol)
        if (fit%status/=0) then
            res%status=3
            res%message='Reduced GLM: '//trim(fit%message)
            return
        end if
        beta=beta0+matmul(z,fit%params)
        cov=matmul(z,matmul(fit%cov_params,transpose(z)))
        cov=0.5_dp*(cov+transpose(cov))
        res%constraint_error=0.0_dp
        do j=1,m
            error_bound=1.0_dp+abs(qs(j))+dot_product(abs(rs(j,:)),abs(beta))
            res%constraint_error=max(res%constraint_error,abs(dot_product(rs(j,:),beta)-qs(j))/error_bound)
        end do
        res%message='Constraint reconstruction failed'
        if (.not.all(ieee_is_finite(beta)).or..not.all(ieee_is_finite(cov)).or. &
            res%constraint_error>10.0_dp*rank_tol) then
            res%status=3
            return
        end if
        res%glm_results=fit
        res%params=beta
        res%cov_params=cov
        res%inserted_intercept=inserted
        if (allocated(res%exog)) deallocate(res%exog)
        res%exog=design
        if (allocated(res%offset)) deallocate(res%offset)
        if (present(offset)) res%offset=offset
        ! Degrees of freedom and information criteria from the reduced fit
        ! count only free parameters. Fixed coordinates have no z-test.
        if (allocated(res%bse)) deallocate(res%bse,res%zvalues,res%pvalues)
        allocate(res%bse(k),res%zvalues(k),res%pvalues(k),res%fixed_params(k))
        res%zvalues=nan
        res%pvalues=nan
        do j=1,k
            res%fixed_params(j)=norm2(z(j,:))<=32.0_dp*epsilon(1.0_dp)*real(k,dp)
            res%bse(j)=sqrt(max(0.0_dp,cov(j,j)))
            if (res%fixed_params(j)) then
                res%bse(j)=0.0_dp
                res%cov_params(j,:)=0.0_dp
                res%cov_params(:,j)=0.0_dp
            else if (res%bse(j)>0.0_dp) then
                res%zvalues(j)=beta(j)/res%bse(j)
                res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
            end if
        end do
        compare=.true.
        if (present(lr_test)) compare=lr_test
        if (.not.compare.or.rank==0) return
        unrestricted=fit_family(y,design,family,fixed,max_iter,tol)
        res%unrestricted_status=unrestricted%status
        if (unrestricted%status/=0) return
        res%unrestricted_llf=unrestricted%llf
        if (unrestricted%llf<res%llf-1.0e-8_dp*(1.0_dp+abs(res%llf))) return
        res%lr_df=rank
        res%lr_statistic=max(0.0_dp,2.0_dp*(unrestricted%llf-res%llf))
        res%lr_pvalue=gammaincc(0.5_dp*real(rank,dp),0.5_dp*res%lr_statistic)
        res%lr_available=.true.
    end function

    function fit_family(y,x,family,offset,max_iter,tol) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        character(len=*), intent(in) :: family
        real(dp), intent(in) :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(glm_results) :: res
        if (family=='binomial') then
            res=glm_binomial(y,x,max_iter=max_iter,tol=tol,offset=offset)
        else
            res=glm_poisson(y,x,max_iter=max_iter,tol=tol,offset=offset)
        end if
    end function

    subroutine constraint_basis(r,q,beta0,z,rank,status)
        !! Pivoted, twice-reorthogonalized Gram-Schmidt on the row space of R.
        !! Apply the same operations to q; redundant restrictions are permitted
        !! only if the resulting particular solution satisfies every original row.
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in) :: q(:)
        real(dp), allocatable, intent(out) :: beta0(:)
        real(dp), allocatable, intent(out) :: z(:,:)
        integer, intent(out) :: rank
        integer, intent(out) :: status
        real(dp), allocatable :: work(:,:), rhs(:), basis(:,:), d(:), norms(:), v(:)
        real(dp) :: length, coef, bound
        integer :: k,m,j,h,pivot,pass,l
        k=size(r,2)
        m=size(r,1)
        allocate(basis(k,k),d(k),v(k),beta0(k))
        work=transpose(r)
        rhs=q
        basis=0.0_dp
        d=0.0_dp
        rank=0
        status=1
        allocate(norms(m))
        do l=1,min(k,m)
            do j=1,m
                norms(j)=norm2(work(:,j))
            end do
            pivot=maxloc(norms,dim=1)
            length=norms(pivot)
            if (length<=rank_tol) exit
            basis(:,l)=work(:,pivot)/length
            d(l)=rhs(pivot)/length
            rank=l
            do pass=1,2
                do j=1,m
                    coef=dot_product(basis(:,l),work(:,j))
                    work(:,j)=work(:,j)-coef*basis(:,l)
                    rhs(j)=rhs(j)-coef*d(l)
                end do
            end do
            work(:,pivot)=0.0_dp
            rhs(pivot)=0.0_dp
        end do
        beta0=matmul(basis(:,:rank),d(:rank))
        if (.not.all(ieee_is_finite(beta0))) return
        do j=1,m
            bound=1.0_dp+abs(q(j))+dot_product(abs(r(j,:)),abs(beta0))
            if (abs(dot_product(r(j,:),beta0)-q(j))>10.0_dp*rank_tol*bound) return
        end do
        ! Complete the orthonormal basis using projected coordinate vectors.
        ! Pivot on the largest residual so that no nearly zero vector is normalized.
        deallocate(work,norms)
        allocate(work(k,k),norms(k))
        work=0.0_dp
        do j=1,k
            work(j,j)=1.0_dp
        end do
        do pass=1,2
            do h=1,rank
                do j=1,k
                    work(:,j)=work(:,j)-dot_product(basis(:,h),work(:,j))*basis(:,h)
                end do
            end do
        end do
        do l=rank+1,k
            do j=1,k
                norms(j)=norm2(work(:,j))
            end do
            pivot=maxloc(norms,dim=1)
            v=work(:,pivot)
            do pass=1,2
                do h=1,l-1
                    v=v-dot_product(basis(:,h),v)*basis(:,h)
                end do
            end do
            length=norm2(v)
            if (length<=rank_tol) return
            basis(:,l)=v/length
            do pass=1,2
                do j=1,k
                    work(:,j)=work(:,j)-dot_product(basis(:,l),work(:,j))*basis(:,l)
                end do
            end do
            work(:,pivot)=0.0_dp
        end do
        z=basis(:,rank+1:k)
        status=0
    end subroutine
end module statsmodels_glm_constrained
