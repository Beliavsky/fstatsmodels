! SPDX-License-Identifier: MIT
! Square-root LASSO (Belloni, Chernozhukov and Wang), with an ADMM conic splitting.
! Independent implementation of the objective in statsmodels OLS._sqrt_lasso.
module statsmodels_sqrt_lasso
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_regression, only: add_constant, ols, regression_results
    use scifort_linalg, only: cholesky_lower, solve_lower
    implicit none
    private
    integer, parameter :: dp=real64
    public :: sqrt_lasso_fit, sqrt_lasso_results

    type :: sqrt_lasso_results
        real(dp), allocatable :: params(:), penalized_params(:)
        real(dp), allocatable :: fittedvalues(:), resid(:), dual(:)
        real(dp), allocatable :: cov_params(:,:), bse(:)
        integer, allocatable :: selected(:)
        real(dp) :: objective=huge(1.0_dp)  !! penalized objective, in original response units
        real(dp) :: dual_objective=0.0_dp
        real(dp) :: duality_gap=huge(1.0_dp)
        real(dp) :: penalty=0.0_dp
        real(dp) :: penalized_rmse=0.0_dp
        real(dp) :: rmse=0.0_dp
        real(dp) :: primal_residual=huge(1.0_dp)  !! scaled ADMM residuals
        real(dp) :: dual_residual=huge(1.0_dp)
        integer :: iterations=0, status=1, nobs=0, df_resid=-1
        logical :: converged=.false., refitted=.false., inserted_intercept=.false.
        character(len=160) :: message='Not fitted'
    contains
        procedure :: predict => sqrt_lasso_predict
    end type sqrt_lasso_results
contains
    function sqrt_lasso_fit(y,x,alpha,alpha_vector,add_intercept,refit,zero_tol, &
            max_iter,tol,rho,start_params) result(fit)
        !! Minimize ||y-X beta||_2/sqrt(n) + sum_j alpha_j*abs(beta_j)/n.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), optional, intent(in) :: alpha  !! default 1, same normalization as Python
        real(dp), optional, intent(in) :: alpha_vector(:) !! one per final design column
        logical, optional, intent(in) :: add_intercept
        logical, optional, intent(in) :: refit
        real(dp), optional, intent(in) :: zero_tol !! absolute threshold, default 1e-8
        integer, optional, intent(in) :: max_iter !! default 20000
        real(dp), optional, intent(in) :: tol !! dimensionless ADMM tolerance, default 1e-9
        real(dp), optional, intent(in) :: rho !! initial ADMM penalty, default 1
        real(dp), optional, intent(in) :: start_params(:)
        type(sqrt_lasso_results) :: fit
        type(regression_results) :: ls
        real(dp), allocatable :: design(:,:), a(:,:), c(:), sc(:), lam(:), av(:)
        real(dp), allocatable :: b(:), z(:), r(:), u(:), v(:), rhs(:), az(:), ab(:)
        real(dp), allocatable :: zold(:), rold(:), t(:), q(:), atq(:), basis(:,:)
        real(dp), allocatable :: gram(:,:), l(:,:), work(:), tmp(:)
        real(dp) :: ynorm, sn, al, threshold, tolerance, rh, rn, fac, obj, dobj, gap
        real(dp) :: pr, dr, maxpr, maxdr, newrho, rel, colmax, dual_violation
        integer :: n,p,j,i,it,limit,istat,m,rank0,h
        integer, allocatable :: ix(:)
        logical :: do_refit, ins, wide

        n=size(y)
        fit%nobs=n
        if (n<2 .or. size(x,1)/=n .or. size(x,2)<1) then
            fit%message='Require y(n), x(n,p), n>=2 and p>=1'
            return
        end if
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) then
            fit%message='Nonfinite observations or predictors'
            return
        end if
        if (maxval(abs(y))>1.0e60_dp .or. maxval(abs(x))>1.0e60_dp) then
            fit%message='Response or predictor exceeds numerical input bound'
            return
        end if
        ins=.false.
        if (present(add_intercept)) ins=add_intercept
        if (ins) then
            design=add_constant(x)
            fit%inserted_intercept=size(design,2)>size(x,2)
        else
            design=x
        end if
        p=size(design,2)
        al=1.0_dp
        if (present(alpha)) al=alpha
        if (present(alpha).and.present(alpha_vector)) then
            fit%message='Use either alpha or alpha_vector, not both'
            return
        end if
        if (.not.ieee_is_finite(al).or.al<0.0_dp.or.al>1.0e60_dp) then
            fit%message='Require finite nonnegative alpha <= 1e60'
            return
        end if
        allocate(av(p),sc(p),lam(p))
        av=al
        if (present(alpha_vector)) then
            if (size(alpha_vector)/=p) then
                fit%message='alpha_vector length must equal final design columns'
                return
            end if
            if (.not.all(ieee_is_finite(alpha_vector))) then
                fit%message='Nonfinite penalty weights'
                return
            end if
            if (any(alpha_vector<0.0_dp).or.any(alpha_vector>1.0e60_dp)) then
                fit%message='Require nonnegative penalty weights <= 1e60'
                return
            end if
            av=alpha_vector
        end if
        threshold=1.0e-8_dp
        if (present(zero_tol)) threshold=zero_tol
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        limit=20000
        if (present(max_iter)) limit=max_iter
        rh=1.0_dp
        if (present(rho)) rh=rho
        do_refit=.false.
        if (present(refit)) do_refit=refit
        if (.not.ieee_is_finite(threshold).or..not.ieee_is_finite(tolerance).or. &
            .not.ieee_is_finite(rh).or.threshold<0.0_dp.or.tolerance<1.0e-13_dp.or. &
            tolerance>0.01_dp.or.rh<1.0e-6_dp.or.rh>1.0e6_dp.or.limit<1) then
            fit%message='Invalid tolerance, rho, zero_tol or iteration limit'
            return
        end if
        ! Scale the response and columns without changing the original objective.
        ynorm=maxval(abs(y))
        if (ynorm>0.0_dp.and.ynorm<1.0e-60_dp) then
            fit%message='Nonzero response scale below 1e-60'
            return
        end if
        if (ynorm<=0.0_dp) ynorm=1.0_dp
        sn=sqrt(real(n,dp))
        allocate(a(n,p),c(n),b(p),z(p),r(n),u(n),v(p),rhs(p),ab(n),az(n), &
            zold(p),rold(n),t(n),q(n),atq(p))
        c=(y/ynorm)/sn
        do j=1,p
            colmax=maxval(abs(design(:,j)))
            if (colmax>0.0_dp.and.colmax<1.0e-60_dp) then
                fit%message='Nonzero design column scale below 1e-60'
                return
            end if
            if (colmax<=0.0_dp) then
                sc(j)=1.0_dp
                a(:,j)=0.0_dp
            else
                rel=norm2(design(:,j)/colmax)
                sc(j)=colmax*(rel/sn)
                a(:,j)=(design(:,j)/colmax)/rel
            end if
        end do
        lam=(av/real(n,dp))/sc
        b=0.0_dp
        if (present(start_params)) then
            if (size(start_params)/=p) then
                fit%message='start_params length must equal final design columns'
                return
            end if
            if (.not.all(ieee_is_finite(start_params))) then
                fit%message='Nonfinite start_params'
                return
            end if
            if (maxval(abs(start_params))>1.0e60_dp) then
                fit%message='start_params exceeds 1e60'
                return
            end if
            b=(start_params/ynorm)*sc
            if (maxval(abs(b))>1.0e8_dp) then
                fit%message='Starting coefficients too large in scaled coordinates'
                return
            end if
        end if
        ! Rank-aware projection of a dual candidate onto unpenalized constraints.
        call unpenalized_basis(a, av<=0.0_dp, basis, rank0)
        wide=p>n
        h=min(n,p)
        allocate(gram(h,h),l(h,h),work(h),tmp(h))
        if (wide) then
            gram=matmul(a,transpose(a))
        else
            gram=matmul(transpose(a),a)
        end if
        do j=1,h
            gram(j,j)=gram(j,j)+1.0_dp
        end do
        call cholesky_lower(gram,l,istat)
        if (istat/=0) then
            fit%status=3
            fit%message='ADMM matrix factorization failed'
            return
        end if
        deallocate(gram)
        z=b
        r=c-matmul(a,b)
        u=0.0_dp
        v=0.0_dp
        obj=huge(1.0_dp)
        dobj=0.0_dp
        gap=huge(1.0_dp)
        ! Split A*b+r=c and b=z; prox for ||r|| and weighted L1.
        do it=1,limit
            rhs=matmul(transpose(a),c-r-u)+z-v
            if (wide) then
                work=matmul(a,rhs)
                call chol_solve(l,work,tmp,istat)
                b=rhs-matmul(transpose(a),tmp)
            else
                call chol_solve(l,rhs,b,istat)
            end if
            if (istat/=0.or..not.all(ieee_is_finite(b))) then
                fit%status=3
                fit%message='ADMM linear solve failed'
                return
            end if
            ab=matmul(a,b)
            rold=r
            zold=z
            ! Over-relaxation (1.6) on both constraints.
            t=c-(1.6_dp*ab+0.6_dp*(rold-c))-u
            rn=norm2(t)
            r=0.0_dp
            if (rn>1.0_dp/rh) r=(1.0_dp-1.0_dp/(rh*rn))*t
            rhs=1.6_dp*b-0.6_dp*zold
            z=sign(max(abs(rhs+v)-lam/rh,0.0_dp),rhs+v)
            u=u+1.6_dp*ab+0.6_dp*(rold-c)+r-c
            v=v+rhs-z
            pr=hypot(norm2(ab+r-c),norm2(b-z))
            dr=rh*norm2(matmul(transpose(a),r-rold)-(z-zold))
            maxpr=tolerance*(1.0_dp+max(norm2(c),norm2(ab),norm2(r),norm2(b),norm2(z)))
            maxdr=tolerance*(1.0_dp+rh*norm2(matmul(transpose(a),u))+rh*norm2(v))
            ! The split coefficient z has exact zeros. Use it as the primal
            ! candidate, and project/rescale the dual to certify its objective.
            if (mod(it,10)==0.or.it==1.or.it==limit.or.(pr<=maxpr.and.dr<=maxdr)) then
                az=c-matmul(a,z)
                obj=norm2(az)+dot_product(lam,abs(z))
                q=-rh*u
                do i=1,2
                    do j=1,rank0
                        q=q-dot_product(basis(:,j),q)*basis(:,j)
                    end do
                end do
                fac=1.0_dp/max(1.0_dp,norm2(q))
                atq=matmul(transpose(a),q)
                do j=1,p
                    if (av(j)>0.0_dp.and.abs(atq(j))>lam(j)) fac=min(fac,lam(j)/abs(atq(j)))
                end do
                q=q*fac
                ! The zero dual is preferable if the candidate has negative value.
                dobj=dot_product(c,q)
                if (dobj<0.0_dp) then
                    q=0.0_dp
                    dobj=0.0_dp
                end if
                gap=max(0.0_dp,obj-dobj)
                atq=matmul(transpose(a),q)
                dual_violation=max(norm2(q)-1.0_dp,maxval(abs(atq)-lam))
                if (pr<=maxpr.and.dr<=maxdr.and.abs(obj-dobj)<=10.0_dp*tolerance*(1.0_dp+obj).and. &
                    dual_violation<=tolerance) then
                    fit%converged=.true.
                    exit
                end if
            end if
            if (mod(it,25)==0) then
                newrho=rh
                if (pr>10.0_dp*dr) newrho=min(1.0e6_dp,2.0_dp*rh)
                if (dr>10.0_dp*pr) newrho=max(1.0e-6_dp,0.5_dp*rh)
                u=u*(rh/newrho)
                v=v*(rh/newrho)
                rh=newrho
            end if
        end do
        fit%iterations=min(it,limit)
        fit%primal_residual=pr
        fit%dual_residual=dr
        fit%penalized_params=(z/sc)*ynorm
        fit%params=fit%penalized_params
        fit%dual=q/sn
        fit%penalty=dot_product(av/real(n,dp),abs(fit%penalized_params))
        fit%penalized_rmse=norm2(az)*ynorm
        fit%objective=obj*ynorm
        fit%dual_objective=dobj*ynorm
        fit%duality_gap=gap*ynorm
        ix=pack([(j,j=1,p)],abs(fit%penalized_params)>threshold.or.av<=0.0_dp)
        fit%selected=ix
        fit%status=2
        fit%message='ADMM iteration limit reached; estimates not certified'
        if (fit%converged) then
            fit%status=0
            fit%message='Converged'
        end if
        if (fit%converged.and.do_refit) then
            m=size(ix)
            if (m==0) then
                fit%params=0.0_dp
                allocate(fit%cov_params(p,p),fit%bse(p))
                fit%cov_params=0.0_dp
                fit%bse=0.0_dp
                fit%df_resid=n
                fit%refitted=.true.
            else
                ! OLS on scaled selected columns for numerical robustness.
                ! Scaling back restores the original response and coefficient units.
                ls=ols(c,a(:,ix))
                if (ls%status==0.and.ls%rank==m.and.n>m) then
                    fit%params=0.0_dp
                    fit%params(ix)=(ls%params/sc(ix))*ynorm
                    allocate(fit%cov_params(p,p),fit%bse(p))
                    fit%cov_params=0.0_dp
                    fit%bse=0.0_dp
                    do j=1,m
                        fit%bse(ix(j))=(ls%bse(j)/sc(ix(j)))*ynorm
                        do i=1,m
                            fit%cov_params(ix(i),ix(j))=((ls%cov_params(i,j)/sc(ix(i)))/sc(ix(j)))*ynorm**2
                        end do
                    end do
                    fit%df_resid=n-m
                    fit%refitted=.true.
                else
                    fit%status=4
                    fit%message='Selected OLS refit singular or has no residual degrees of freedom; retaining penalized fit'
                end if
            end if
        end if
        fit%fittedvalues=matmul(design,fit%params)
        fit%resid=y-fit%fittedvalues
        fit%rmse=norm2(fit%resid)/sn
    end function sqrt_lasso_fit

    subroutine chol_solve(l,b,x,status)
        real(dp), intent(in) :: l(:,:)
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: x(:)
        integer, intent(out) :: status
        integer :: i,n
        n=size(b)
        call solve_lower(l,b,x,status)
        if (status/=0) return
        do i=n,1,-1
            x(i)=(x(i)-dot_product(l(i+1:n,i),x(i+1:n)))/l(i,i)
        end do
    end subroutine chol_solve

    subroutine unpenalized_basis(a,mask,q,rank)
        real(dp), intent(in) :: a(:,:)
        logical, intent(in) :: mask(:)
        real(dp), allocatable, intent(out) :: q(:,:)
        integer, intent(out) :: rank
        integer :: n,p,j,k,idx,pass
        real(dp), allocatable :: w(:,:), norms(:)
        real(dp) :: nr
        n=size(a,1)
        p=count(mask)
        allocate(q(n,min(n,p)),w(n,p),norms(p))
        rank=0
        if (p==0) return
        k=0
        do j=1,size(a,2)
            if (.not.mask(j)) cycle
            k=k+1
            w(:,k)=a(:,j)
            norms(k)=norm2(w(:,k))
        end do
        do k=1,min(n,p)
            idx=maxloc(norms,dim=1)
            nr=norms(idx)
            if (nr<=100.0_dp*epsilon(1.0_dp)*real(max(n,p),dp)) exit
            ! Reorthogonalize selected column before accepting it.
            do pass=1,2
                do j=1,rank
                    w(:,idx)=w(:,idx)-dot_product(q(:,j),w(:,idx))*q(:,j)
                end do
            end do
            nr=norm2(w(:,idx))
            if (nr<=100.0_dp*epsilon(1.0_dp)*real(max(n,p),dp)) exit
            rank=rank+1
            q(:,rank)=w(:,idx)/nr
            norms(idx)=0.0_dp
            w(:,idx)=0.0_dp
            do j=1,p
                if (norms(j)<=0.0_dp) cycle
                do pass=1,2
                    w(:,j)=w(:,j)-dot_product(q(:,rank),w(:,j))*q(:,rank)
                end do
                norms(j)=norm2(w(:,j))
            end do
        end do
    end subroutine unpenalized_basis

    function sqrt_lasso_predict(self,x) result(pred)
        class(sqrt_lasso_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp), allocatable :: pred(:)
        integer :: p
        allocate(pred(0))
        if (.not.allocated(self%params)) return
        if (.not.all(ieee_is_finite(x))) return
        p=size(self%params)
        if (self%inserted_intercept.and.size(x,2)==p-1) then
            pred=self%params(1)+matmul(x,self%params(2:))
        else if (size(x,2)==p) then
            pred=matmul(x,self%params)
        end if
    end function sqrt_lasso_predict
end module statsmodels_sqrt_lasso
