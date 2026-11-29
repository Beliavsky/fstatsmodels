! SPDX-License-Identifier: MIT
! GEE with an AR(1) working correlation, matching the grid=True
! statsmodels.genmod.cov_struct.Autoregressive method-of-moments update.
!
! Independently written Fortran implementation; statsmodels is BSD-3-Clause.
module statsmodels_gee_ar1
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_gee, only : gee_results, gee_cov_type_valid, gee_md_begin, gee_md_add, gee_select_covariance, &
        nested_sort, gee_prepare_precision_weights, gee_weighted_pearson_scale
    implicit none
    private
    integer, parameter :: dp=real64
    public :: gee_ar1_fit, gee_ar1_pearson_correlation

contains

    function gee_ar1_fit(y,x,groups,family,offset,max_iter,tol,cov_type,weights) result(res)
        !! Generalized estimating equations with grid-based AR(1) working dependence.
        !! Observations in each group are ordered as encountered in the input.
        !! The design matrix must contain its own intercept, if required.
        real(dp), intent(in) :: y(:)            !! responses, length n
        real(dp), intent(in) :: x(:,:)          !! design matrix, (n,p)
        integer, intent(in) :: groups(:)        !! cluster labels, length n
        character(len=*), intent(in), optional :: family !! gaussian/binomial/poisson
        real(dp), intent(in), optional :: offset(:)      !! fixed link offsets, length n
        integer, intent(in), optional :: max_iter        !! maximum iterations, default 200
        real(dp), intent(in), optional :: tol            !! coefficient/correlation tolerance, default 1e-9
        character(len=*), intent(in), optional :: cov_type !! robust, naive or bias_reduced
        real(dp), intent(in), optional :: weights(:) !! positive precision weights
        type(gee_results) :: res
        real(dp), allocatable :: off(:), beta(:), mu(:), variance(:), deriv(:), z(:)
        real(dp), allocatable :: bread(:,:), score(:), delta(:), invbread(:,:), meat(:,:)
        integer, allocatable :: labels(:,:),ord(:),tmp(:),first(:)
        real(dp), allocatable :: w(:),rootw(:),xs(:,:),ys(:),scl(:)
        integer :: n,p,ng,i,j,it,maxit
        real(dp) :: rho,rnew,step,tolerance,wmean
        logical :: ok,done
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (.not. gee_cov_type_valid(res,cov_type)) return
        res%cov_struct='autoregressive'
        if (present(family)) res%family=family
        if (n<4 .or. p<1 .or. p>=n .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), n>p and n>=4'
            return
        end if
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(x))) then
            res%message='Nonfinite responses or predictors'
            return
        end if
        select case (trim(res%family))
        case ('gaussian')
        case ('binomial')
            if (any(y<0.0_dp) .or. any(y>1.0_dp) .or. &
                any(abs(y-anint(y))>1.0e-12_dp)) then
                res%message='Binomial GEE requires binary responses'
                return
            end if
        case ('poisson')
            if (any(y<0.0_dp) .or. any(abs(y-anint(y))>1.0e-12_dp)) then
                res%message='Poisson GEE requires nonnegative integer responses'
                return
            end if
        case default
            res%message='Unsupported GEE family'
            return
        end select
        allocate(off(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='GEE offset length mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite GEE offsets'
                return
            end if
            off=offset
        end if
        maxit=200
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            res%message='Invalid GEE optimizer settings'
            return
        end if
        allocate(labels(n,2),ord(n),tmp(n),first(n+1))
        labels(:,1)=groups
        labels(:,2)=[(i,i=1,n)]
        ord=labels(:,2)
        call nested_sort(labels,ord,tmp,1,n)
        ng=1
        first(1)=1
        do i=2,n
            if (groups(ord(i))==groups(ord(i-1))) cycle
            ng=ng+1
            first(ng)=i
        end do
        first(ng+1)=n+1
        res%n_groups=ng
        if (maxval(first(2:ng+1)-first(1:ng))<=1) then
            res%message='AR(1) GEE requires repeated observations per cluster'
            return
        end if
        if (.not.gee_prepare_precision_weights(res,weights,ord,w,rootw,wmean)) return
        allocate(xs(n,p),ys(n),scl(p))
        ys=y(ord)
        off=off(ord)
        scl=1.0_dp
        if (present(weights)) then
            res%message='Weighted AR(1) input magnitude exceeds 1e60 or tiny design column'
            if (maxval(abs(y))>1.0e60_dp.or.maxval(abs(x))>1.0e60_dp.or.maxval(abs(off))>1.0e60_dp) return
            do j=1,p
                scl(j)=maxval(abs(x(:,j)))
                if (scl(j)<1.0e-60_dp) return
            end do
        end if
        do j=1,p
            xs(:,j)=x(ord,j)/scl(j)
        end do
        allocate(beta(p),mu(n),variance(n),deriv(n),z(n), &
                 bread(p,p),score(p),delta(p),invbread(p,p),meat(p,p))
        beta=0.0_dp
        rho=0.0_dp
        done=.false.
        do it=1,maxit
            call ar1_working(ys,xs,off,beta,res%family,mu,variance,deriv,z,ok)
            if (.not. ok) then
                res%message='Invalid GEE predictor or variance'
                return
            end if
            call ar1_matrices(xs,variance,deriv*rootw,z*rootw,first(:ng+1),rho,bread,score)
            call ar1_linear_solve(bread,score,delta,ok)
            if (.not. ok) then
                res%message='Singular AR(1) GEE sensitivity matrix'
                return
            end if
            step=min(1.0_dp,4.0_dp/max(4.0_dp,maxval(abs(delta))))
            beta=beta+step*delta
            call ar1_working(ys,xs,off,beta,res%family,mu,variance,deriv,z,ok)
            if (.not. ok) then
                res%message='Invalid AR(1) GEE mean update'
                return
            end if
            rnew=ar1_weighted_correlation(z,rootw,first(:ng+1))
            if (res%family=='gaussian') then
                if (maxval(abs(z))<=32.0_dp*epsilon(1.0_dp)*max(maxval(abs(ys)),maxval(abs(off)))) rnew=0.0_dp
            end if
            ! Keep the precision matrix well-conditioned, especially with
            ! few clusters or residuals that are almost perfectly correlated.
            rnew=max(-0.98_dp,min(0.98_dp,rnew))
            res%iterations=it
            if (maxval(abs(step*delta))<tolerance .and. &
                abs(rnew-rho)<max(tolerance,1.0e-10_dp)) then
                rho=rnew
                done=.true.
                exit
            end if
            rho=rnew
        end do
        call ar1_working(ys,xs,off,beta,res%family,mu,variance,deriv,z,ok)
        if (.not. ok) then
            res%message='Invalid final AR(1) GEE fitted means'
            return
        end if
        call ar1_matrices(xs,variance,deriv*rootw,z*rootw,first(:ng+1),rho,bread,score,meat)
        call ar1_inverse(bread,invbread,ok)
        if (.not. ok) then
            res%message='Singular final AR(1) GEE information matrix'
            return
        end if
        res%params=beta/scl
        allocate(res%fittedvalues(n))
        res%fittedvalues(ord)=mu
        res%dep_params=rho
        res%scale=1.0_dp
        if (res%family=='gaussian') res%scale=gee_weighted_pearson_scale(z,w,p)
        res%cov_naive=res%scale*invbread/wmean
        res%cov_robust=matmul(matmul(invbread,meat),invbread)
        res%cov_robust=0.5_dp*(res%cov_robust+transpose(res%cov_robust))
        do j=1,p
            res%cov_naive(:,j)=res%cov_naive(:,j)/scl/scl(j)
            res%cov_robust(:,j)=res%cov_robust(:,j)/scl/scl(j)
        end do
        res%bse=sqrt(max(0.0_dp,[(res%cov_robust(j,j),j=1,p)]))
        res%zvalues=0.0_dp*beta
        res%pvalues=0.0_dp*beta+1.0_dp
        do j=1,p
            if (res%bse(j)<=0.0_dp) cycle
            res%zvalues(j)=res%params(j)/res%bse(j)
            res%pvalues(j)=erfc(abs(res%zvalues(j))/sqrt(2.0_dp))
        end do
        if (present(weights).and.ng<2) res%cov_robust=ieee_value(0.0_dp,ieee_quiet_nan)
        res%score_inf_norm=maxval(abs(score*scl))
        res%converged=done
        if (done) then
            res%status=0
            res%message='Converged'
        else
            res%status=2
            res%message='AR(1) GEE iteration limit reached'
        end if
        if (res%cov_type=='bias_reduced') then
            block
                real(dp) :: total(p,p)
                total=bread
                call gee_md_begin(res,p)
                call ar1_matrices(xs,variance,deriv*rootw,z*rootw,first(:ng+1),rho,bread,score,md_total=total,md=res)
            end block
        end if
        call gee_select_covariance(res,scl)
    end function gee_ar1_fit

    function ar1_weighted_correlation(z,rootw,first) result(rho)
        !! Weighted lag-1 and variance moments, averaged equally over repeated clusters.
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: rootw(:)
        integer, intent(in) :: first(:)
        real(dp) :: rho,lag0,lag1,den,cross,pw
        integer :: g,i,lo,hi
        lag0=0.0_dp
        lag1=0.0_dp
        rho=0.0_dp
        do g=1,size(first)-1
            lo=first(g)
            hi=first(g+1)-1
            if (hi<=lo) cycle
            den=0.0_dp
            cross=0.0_dp
            do i=lo+1,hi
                pw=rootw(i)*rootw(i-1)
                den=den+pw
                cross=cross+pw*z(i)*z(i-1)
            end do
            lag1=lag1+cross/den
            lag0=lag0+sum((rootw(lo:hi)*z(lo:hi))**2)/sum(rootw(lo:hi)**2)
        end do
        if (lag0>tiny(lag0)) rho=lag1/lag0
    end function ar1_weighted_correlation

    function gee_ar1_pearson_correlation(pearson,group_index,n_groups) result(rho)
        !! Equal-cluster grid moment: sum(mean lag-1 products) /
        !! sum(mean squared Pearson residuals), as in statsmodels grid=True.
        real(dp), intent(in) :: pearson(:)      !! standardized residuals (n)
        integer, intent(in) :: group_index(:)  !! mapped group IDs, 1..n_groups
        integer, intent(in) :: n_groups        !! number of clusters
        real(dp) :: rho                        !! estimated lag-one correlation
        real(dp) :: lag0,lag1
        integer, allocatable :: idx(:)
        integer :: i,g,k
        lag0=0.0_dp
        lag1=0.0_dp
        rho=0.0_dp
        if (size(group_index)/=size(pearson) .or. n_groups<1) return
        if (.not. all(ieee_is_finite(pearson))) return
        do g=1,n_groups
            idx=pack([(i,i=1,size(pearson))],group_index==g)
            k=size(idx)
            if (k==0) cycle
            if (k>1) then
                lag1=lag1+sum(pearson(idx(1:k-1))*pearson(idx(2:k)))/real(k-1,dp)
                lag0=lag0+sum(pearson(idx)**2)/real(k,dp)
            end if
        end do
        if (lag0>tiny(lag0)) rho=lag1/lag0
    end function gee_ar1_pearson_correlation

    subroutine ar1_working(y,x,offset,beta,family,mu,v,dmu,z,ok)
        real(dp), intent(in) :: y(:)          !! observed responses (n)
        real(dp), intent(in) :: x(:,:)        !! design matrix (n,p)
        real(dp), intent(in) :: offset(:)     !! linear offsets (n)
        real(dp), intent(in) :: beta(:)       !! coefficients (p)
        character(len=*), intent(in) :: family !! Gaussian, binomial, or Poisson
        real(dp), intent(out) :: mu(:)       !! fitted means (n)
        real(dp), intent(out) :: v(:)        !! response variance function (n)
        real(dp), intent(out) :: dmu(:)      !! mean derivative by link (n)
        real(dp), intent(out) :: z(:)        !! Pearson residuals (n)
        logical, intent(out) :: ok          !! valid finite working moments
        real(dp) :: eta(size(y))
        eta=matmul(x,beta)+offset
        ok=.false.
        if (.not. all(ieee_is_finite(eta))) return
        select case (trim(family))
        case ('gaussian')
            mu=eta
            v=1.0_dp
            dmu=1.0_dp
        case ('binomial')
            eta=max(-30.0_dp,min(30.0_dp,eta))
            mu=1.0_dp/(1.0_dp+exp(-eta))
            v=max(1.0e-12_dp,mu*(1.0_dp-mu))
            dmu=mu*(1.0_dp-mu)
        case ('poisson')
            if (maxval(eta)>30.0_dp) return
            mu=exp(max(-30.0_dp,eta))
            v=max(1.0e-12_dp,mu)
            dmu=mu
        case default
            return
        end select
        z=(y-mu)/sqrt(v)
        ok=all(ieee_is_finite(z))
    end subroutine ar1_working

    subroutine ar1_matrices(x,v,dmu,z,first,rho,bread,score,meat,md_total,md)
        !! Accumulate D_g' R_g^-1 D_g and D_g' R_g^-1 z_g using AR(1)
        !! tridiagonal inverse, without constructing dense cluster matrices.
        real(dp), intent(in) :: x(:,:)       !! design matrix (n,p)
        real(dp), intent(in) :: v(:)         !! variance function (n)
        real(dp), intent(in) :: dmu(:)       !! link derivatives (n)
        real(dp), intent(in) :: z(:)         !! Pearson residuals (n)
        integer, intent(in) :: first(:)     !! start positions of sorted clusters, including end sentinel
        real(dp), intent(in) :: rho         !! AR(1) working correlation
        real(dp), intent(out) :: bread(:,:) !! sensitivity matrix (p,p)
        real(dp), intent(out) :: score(:)   !! estimating score (p)
        real(dp), intent(out), optional :: meat(:,:) !! sandwich meat (p,p)
        real(dp), intent(in), optional :: md_total(:,:)
        class(gee_results), intent(inout), optional :: md
        real(dp) :: bg(size(x,2),size(x,2))
        real(dp), allocatable :: d(:,:), rd(:,:), zz(:), rz(:)
        real(dp) :: sg(size(score))
        integer :: j,g,n,p,lo,hi
        bread=0.0_dp
        score=0.0_dp
        if (present(meat)) meat=0.0_dp
        p=size(x,2)
        do g=1,size(first)-1
            lo=first(g)
            hi=first(g+1)-1
            n=hi-lo+1
            if (n==0) cycle
            allocate(d(n,p),rd(n,p),zz(n),rz(n))
            do j=1,p
                d(:,j)=x(lo:hi,j)*dmu(lo:hi)/sqrt(v(lo:hi))
            end do
            zz=z(lo:hi)
            call ar1_precision_multiply(zz,rho,rz)
            do j=1,p
                call ar1_precision_multiply(d(:,j),rho,rd(:,j))
            end do
            bg=matmul(transpose(d),rd)
            bread=bread+bg
            sg=matmul(transpose(d),rz)
            score=score+sg
            if (present(md)) call gee_md_add(md,md_total,bg,sg)
            if (present(meat)) then
                do j=1,p
                    meat(j,:)=meat(j,:)+sg(j)*sg
                end do
            end if
            deallocate(d,rd,zz,rz)
        end do
    end subroutine ar1_matrices

    subroutine ar1_precision_multiply(x,rho,result)
        !! Multiply by the inverse unit-variance AR(1) correlation matrix.
        real(dp), intent(in) :: x(:)       !! vector in temporal order (n)
        real(dp), intent(in) :: rho        !! autoregressive coefficient, |rho|<1
        real(dp), intent(out) :: result(:) !! R^-1*x, length n
        real(dp) :: den
        integer :: i,n
        n=size(x)
        if (n==0) return
        if (n==1) then
            result=x
            return
        end if
        den=1.0_dp-rho*rho
        result(1)=(x(1)-rho*x(2))/den
        result(n)=(x(n)-rho*x(n-1))/den
        do i=2,n-1
            result(i)=((1.0_dp+rho*rho)*x(i)-rho*(x(i-1)+x(i+1)))/den
        end do
    end subroutine ar1_precision_multiply

    subroutine ar1_linear_solve(a,b,x,ok)
        !! Solve a small full-rank system using pivoted Gaussian elimination.
        real(dp), intent(in) :: a(:,:)     !! nonsingular symmetric coefficient matrix (p,p)
        real(dp), intent(in) :: b(:)       !! right-hand side (p)
        real(dp), intent(out) :: x(:)      !! solution (p)
        logical, intent(out) :: ok         !! success if finite and nonsingular
        real(dp) :: aa(size(b),size(b)),bb(size(b)),tmp(size(b)),temp,fac,scl
        integer :: n,k,i,ip
        n=size(b)
        aa=a
        bb=b
        scl=max(1.0_dp,maxval(abs(a)))
        ok=.false.
        do k=1,n
            ip=maxloc(abs(aa(k:n,k)),dim=1)+k-1
            if (abs(aa(ip,k))<=1.0e-13_dp*scl) return
            if (ip/=k) then
                tmp=aa(ip,:)
                aa(ip,:)=aa(k,:)
                aa(k,:)=tmp
                temp=bb(ip)
                bb(ip)=bb(k)
                bb(k)=temp
            end if
            do i=k+1,n
                fac=aa(i,k)/aa(k,k)
                aa(i,k:n)=aa(i,k:n)-fac*aa(k,k:n)
                bb(i)=bb(i)-fac*bb(k)
            end do
        end do
        x=0.0_dp
        do k=n,1,-1
            x(k)=(bb(k)-sum(aa(k,k+1:n)*x(k+1:n)))/aa(k,k)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine ar1_linear_solve

    subroutine ar1_inverse(a,ainv,ok)
        !! Compute inverse of the sensitivity matrix by solves.
        real(dp), intent(in) :: a(:,:)     !! nonsingular p-by-p matrix
        real(dp), intent(out) :: ainv(:,:) !! inverse, p-by-p
        logical, intent(out) :: ok         !! inverse found
        real(dp) :: e(size(a,1)),x(size(a,1))
        integer :: j
        ainv=0.0_dp
        do j=1,size(a,1)
            e=0.0_dp
            e(j)=1.0_dp
            call ar1_linear_solve(a,e,x,ok)
            if (.not. ok) return
            ainv(:,j)=x
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
    end subroutine ar1_inverse

end module statsmodels_gee_ar1
