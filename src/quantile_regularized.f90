! SPDX-License-Identifier: MIT
! Elastic-net quantile regression using ADMM and a pinball-loss proximal operator.
! Extension of the existing QuantReg interface; no external optimizer required.
module statsmodels_quantile_regularized
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_regression, only: add_constant
    use scifort_linalg, only: cholesky_lower, solve_lower
    implicit none
    private
    integer, parameter :: dp=real64
    public :: quantreg_fit_regularized, quantreg_regularized_results

    type :: quantreg_regularized_results
        real(dp), allocatable :: params(:), penalized_params(:)
        real(dp), allocatable :: fittedvalues(:), resid(:), dual(:)
        real(dp) :: q=0.5_dp, l1_wt=1.0_dp
        integer, allocatable :: selected(:)
        real(dp) :: objective=huge(1.0_dp)  !! penalized objective, in original response units
        real(dp) :: dual_objective=0.0_dp
        real(dp) :: duality_gap=huge(1.0_dp)
        real(dp) :: penalty=0.0_dp
        real(dp) :: penalized_check_loss=0.0_dp  !! mean pinball loss
        real(dp) :: check_loss=0.0_dp  !! mean pinball loss of returned fit
        real(dp) :: primal_residual=huge(1.0_dp)  !! scaled ADMM residuals
        real(dp) :: dual_residual=huge(1.0_dp)
        integer :: iterations=0, status=1, nobs=0
        logical :: converged=.false., refitted=.false., inserted_intercept=.false.
        logical :: polished=.false. !! certified unpenalized active-face solution
        character(len=160) :: message='Not fitted'
    contains
        procedure :: predict => quantreg_regularized_predict
    end type quantreg_regularized_results
contains
    recursive function quantreg_fit_regularized(y,x,alpha,alpha_vector,add_intercept,refit,zero_tol, &
            max_iter,tol,rho,start_params,q,l1_wt) result(fit)
        !! Minimize mean pinball loss + sum_j alpha_j*(l1_wt*abs(beta_j)+(1-l1_wt)*beta_j**2/2).
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), optional, intent(in) :: alpha  !! default 0.1, mean-loss normalization
        real(dp), optional, intent(in) :: alpha_vector(:) !! one per final design column
        logical, optional, intent(in) :: add_intercept
        logical, optional, intent(in) :: refit
        real(dp), optional, intent(in) :: zero_tol !! absolute threshold, default 1e-8
        integer, optional, intent(in) :: max_iter !! default 50000
        real(dp), optional, intent(in) :: tol !! dimensionless ADMM tolerance, default 1e-9
        real(dp), optional, intent(in) :: rho !! initial ADMM penalty, default 1
        real(dp), optional, intent(in) :: start_params(:)
        real(dp), optional, intent(in) :: q !! quantile, default 0.5
        real(dp), optional, intent(in) :: l1_wt !! 1 LASSO, 0 ridge
        type(quantreg_regularized_results) :: fit, reduced
        real(dp), allocatable :: design(:,:), a(:,:), c(:), sc(:), lam(:), ridge(:), av(:)
        real(dp), allocatable :: b(:), z(:), r(:), u(:), v(:), rhs(:), az(:), ab(:)
        real(dp), allocatable :: zold(:), rold(:), t(:), dual(:), atq(:), basis(:,:)
        real(dp), allocatable :: gram(:,:), l(:,:), work(:), tmp(:)
        real(dp) :: ynorm, sn, al, threshold, tolerance, rh, fac, obj, dobj, gap, tau, mix, lo, hi, excess, penalty_dual
        real(dp) :: pr, dr, maxpr, maxdr, newrho, rel, colmax, dual_violation
        integer :: n,p,j,i,it,limit,istat,m,rank0,h
        integer, allocatable :: ix(:)
        logical :: do_refit, ins, wide, polished_ok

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
        al=0.1_dp
        if (present(alpha)) al=alpha
        if (present(alpha).and.present(alpha_vector)) then
            fit%message='Use either alpha or alpha_vector, not both'
            return
        end if
        if (.not.ieee_is_finite(al).or.al<0.0_dp.or.al>1.0e60_dp) then
            fit%message='Require finite nonnegative alpha <= 1e60'
            return
        end if
        allocate(av(p),sc(p),lam(p),ridge(p))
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
        tau=0.5_dp
        if (present(q)) tau=q
        mix=1.0_dp
        if (present(l1_wt)) mix=l1_wt
        if (.not.ieee_is_finite(tau).or..not.ieee_is_finite(mix)) then
            fit%message='Nonfinite quantile or L1 weight'
            return
        end if
        if (tau<=0.0_dp.or.tau>=1.0_dp.or.mix<0.0_dp.or.mix>1.0_dp) then
            fit%message='Require 0<q<1 and 0<=l1_wt<=1'
            return
        end if
        fit%q=tau
        fit%l1_wt=mix
        threshold=1.0e-8_dp
        if (present(zero_tol)) threshold=zero_tol
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        limit=50000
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
            zold(p),rold(n),t(n),dual(n),atq(p))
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
        ! Dividing the original objective by ynorm, with unit-norm columns
        ! and c=y/(ynorm*sqrt(n)), leaves the following split penalties.
        lam=(av*mix)/sc
        ridge=((av*(1.0_dp-mix))/sc)*(ynorm/sc)
        lo=(tau-1.0_dp)/sn
        hi=tau/sn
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
        call unpenalized_basis(a, lam<=0.0_dp.and.ridge<=0.0_dp, basis, rank0)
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
        ! Split A*b+r=c and b=z; prox for pinball loss and weighted elastic net.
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
            r=max(t-hi/rh,0.0_dp)+min(t-lo/rh,0.0_dp)
            rhs=1.6_dp*b-0.6_dp*zold
            z=sign(max(abs(rhs+v)-lam/rh,0.0_dp),rhs+v)/(1.0_dp+ridge/rh)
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
                obj=hi*sum(max(az,0.0_dp))+lo*sum(min(az,0.0_dp)) &
                    +dot_product(lam,abs(z))+0.5_dp*dot_product(ridge,z*z)
                dual=-rh*u
                ! Project onto equality constraints for unpenalized predictors.
                do i=1,2
                    do j=1,rank0
                        dual=dual-dot_product(basis(:,j),dual)*basis(:,j)
                    end do
                end do
                fac=1.0_dp
                if (maxval(dual)>hi) fac=min(fac,hi/maxval(dual))
                if (minval(dual)<lo) fac=min(fac,lo/minval(dual))
                atq=matmul(transpose(a),dual)
                do j=1,p
                    if (ridge(j)<=0.0_dp.and.lam(j)>0.0_dp.and.abs(atq(j))>lam(j)) &
                        fac=min(fac,lam(j)/abs(atq(j)))
                end do
                dual=dual*fac
                atq=matmul(transpose(a),dual)
                ! Fenchel conjugate of the elastic-net penalty. For L1-only
                ! columns, the preceding rescaling ensures box feasibility.
                penalty_dual=0.0_dp
                dual_violation=max(0.0_dp,maxval(dual)-hi,lo-minval(dual))
                do j=1,p
                    excess=max(abs(atq(j))-lam(j),0.0_dp)
                    if (ridge(j)>0.0_dp) then
                        ! Avoid overflow if a nearly pure L1 penalty is used.
                        ! Inputs are bounded; compare excess with sqrt(ridge)
                        ! and cap the candidate by choosing the zero dual if bad.
                        if (excess/sqrt(ridge(j))>1.0e100_dp) then
                            penalty_dual=huge(1.0_dp)/real(p+1,dp)
                            exit
                        end if
                        penalty_dual=penalty_dual+0.5_dp*(excess/sqrt(ridge(j)))**2
                    else
                        dual_violation=max(dual_violation,excess)
                    end if
                end do
                dobj=dot_product(c,dual)-penalty_dual
                if (dobj<0.0_dp) then
                    dual=0.0_dp
                    dobj=0.0_dp
                    dual_violation=0.0_dp
                end if
                gap=max(0.0_dp,obj-dobj)
                if (pr<=maxpr.and.dr<=maxdr.and.abs(obj-dobj)<=2.0_dp*tolerance*(1.0_dp+obj).and. &
                    dual_violation<=tolerance) then
                    fit%converged=.true.
                    exit
                end if
            end if
            ! Full-rank unpenalized quantile solutions occur at a vertex.
            ! Try the closest-residual active face and accept it only with a
            ! direct dual certificate. This also accelerates selected refits.
            if (rank0==p.and.p<=128.and.it>=500.and.(mod(it,500)==0.or.it==limit)) then
                call polish_unpenalized(a,c,z,lo,hi,tolerance,rhs,t,polished_ok)
                if (polished_ok) then
                    z=rhs
                    dual=t
                    az=c-matmul(a,z)
                    obj=hi*sum(max(az,0.0_dp))+lo*sum(min(az,0.0_dp))
                    dobj=dot_product(c,dual)
                    gap=max(0.0_dp,obj-dobj)
                    fit%converged=.true.
                    fit%polished=.true.
                    exit
                end if
                ! Failed polishing leaves the ADMM certificate unchanged.
            end if
            ! Freeze rho after early adaptation: repeated residual balancing
            ! can induce cycles at nonsmooth active-set transitions.
            if (mod(it,25)==0.and.it<500) then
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
        fit%dual=dual/sn
        fit%penalty=(dot_product(lam,abs(z))+0.5_dp*dot_product(ridge,z*z))*ynorm
        fit%penalized_check_loss=(hi*sum(max(az,0.0_dp))+lo*sum(min(az,0.0_dp)))*ynorm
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
                fit%refitted=.true.
            else
                ! Solve the exact unpenalized check-loss problem on the selected
                ! columns. No covariance is reported after variable selection.
                reduced=quantreg_fit_regularized(y,design(:,ix),alpha=0.0_dp, &
                    q=tau,l1_wt=mix,max_iter=limit,tol=tolerance,rho=rh, &
                    start_params=fit%penalized_params(ix))
                if (reduced%status==0) then
                    fit%params=0.0_dp
                    fit%params(ix)=reduced%params
                    fit%refitted=.true.
                else
                    fit%status=4
                    fit%message='Selected quantile refit failed; retaining penalized fit'
                end if
            end if
        end if
        fit%fittedvalues=matmul(design,fit%params)
        fit%resid=y-fit%fittedvalues
        fit%check_loss=(tau*sum(max(fit%resid,0.0_dp))+(tau-1.0_dp)*sum(min(fit%resid,0.0_dp)))/real(n,dp)
    end function quantreg_fit_regularized

    subroutine polish_unpenalized(a,c,z,lo,hi,tolerance,b,dual,accepted)
        !! For full column rank, a quantile optimum can occur at p zero residuals.
        !! Try the p independent rows closest to zero, then certify by solving
        !! the exact dual equations on those rows. No feasible certificate means
        !! that ADMM continues; this is not an assumed active-set solution.
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in) :: c(:)
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: lo
        real(dp), intent(in) :: hi
        real(dp), intent(in) :: tolerance
        real(dp), intent(out) :: b(:)
        real(dp), intent(out) :: dual(:)
        logical, intent(out) :: accepted
        real(dp), allocatable :: distances(:), orth(:,:), upper(:,:), row(:), w(:), residual(:), rhs(:)
        integer, allocatable :: active(:)
        logical, allocatable :: available(:), on_face(:)
        integer :: n,p,k,j,idx,pass,istat
        real(dp) :: nr,cutoff,projection,objective,dualobj
        accepted=.false.
        n=size(a,1)
        p=size(a,2)
        allocate(distances(n),orth(p,p),upper(p,p),row(p),w(p),residual(n),rhs(p), &
            active(p),available(n),on_face(n))
        distances=abs(c-matmul(a,z))
        available=.true.
        on_face=.false.
        orth=0.0_dp
        upper=0.0_dp
        cutoff=100.0_dp*epsilon(1.0_dp)*maxval(abs(a))*real(p,dp)
        k=0
        do while (k<p.and.any(available))
            idx=minloc(distances,dim=1,mask=available)
            available(idx)=.false.
            row=a(idx,:)
            upper(:,k+1)=0.0_dp
            do pass=1,2
                do j=1,k
                    projection=dot_product(orth(:,j),row)
                    upper(j,k+1)=upper(j,k+1)+projection
                    row=row-projection*orth(:,j)
                end do
            end do
            nr=norm2(row)
            if (nr<=cutoff) cycle
            k=k+1
            active(k)=idx
            on_face(idx)=.true.
            orth(:,k)=row/nr
            upper(k,k)=nr
        end do
        if (k<p) return
        ! A(active,:)^T = orth*upper, so solve the primal equations with
        ! upper^T followed by an orthogonal back-transformation.
        call solve_lower(transpose(upper),c(active),w,istat)
        if (istat/=0) return
        b=matmul(orth,w)
        if (.not.all(ieee_is_finite(b))) return
        ! Avoid accepting ill-conditioned faces with poor primal accuracy.
        residual=c-matmul(a,b)
        if (maxval(abs(residual(active)))>tolerance) return
        dual=lo
        where (residual>=0.0_dp) dual=hi
        where (on_face) dual=0.0_dp
        rhs=-matmul(transpose(orth),matmul(transpose(a),dual))
        do j=p,1,-1
            w(j)=(rhs(j)-dot_product(upper(j,j+1:p),w(j+1:p)))/upper(j,j)
        end do
        dual(active)=w
        if (.not.all(ieee_is_finite(dual))) return
        ! Allow only roundoff-level bound violations, not arbitrary clipping
        ! that would invalidate the equality constraints.
        if (minval(dual)<lo-100.0_dp*epsilon(1.0_dp).or. &
            maxval(dual)>hi+100.0_dp*epsilon(1.0_dp)) return
        if (maxval(abs(matmul(transpose(a),dual)))>tolerance) return
        objective=hi*sum(max(residual,0.0_dp))+lo*sum(min(residual,0.0_dp))
        dualobj=dot_product(c,dual)
        accepted=abs(objective-dualobj)<=2.0_dp*tolerance*(1.0_dp+objective)
    end subroutine polish_unpenalized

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

    function quantreg_regularized_predict(self,x) result(pred)
        class(quantreg_regularized_results), intent(in) :: self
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
    end function quantreg_regularized_predict
end module statsmodels_quantile_regularized
