! SPDX-License-Identifier: MIT
! Maximum product-of-spacings: statsmodels.sandbox.distributions.estimators.
! Independent implementation, with stable tails and generalized tied spacings.
module statsmodels_maximum_spacing
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels_iv_gmm, only : dist_cdf_callback, dist_cdf_jacobian_callback
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: small=1.0e-13_dp
    public :: mps_fit, fit_mps, logmps, mps_criterion, mps_results
    public :: mps_logtails_callback, mps_logtails_jacobian_callback
    abstract interface
        subroutine mps_logtails_callback(beta,x,lcdf,lsf)
            import :: dp
            real(dp), intent(in) :: beta(:)
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: lcdf(:)
            real(dp), intent(out) :: lsf(:)
        end subroutine
        subroutine mps_logtails_jacobian_callback(beta,x,jcdf,jsf)
            import :: dp
            real(dp), intent(in) :: beta(:)
            real(dp), intent(in) :: x(:)
            real(dp), intent(out) :: jcdf(:,:)
            real(dp), intent(out) :: jsf(:,:)
        end subroutine
    end interface
    type :: mps_results
        integer :: status=1, nobs=0, n_unique=0, k_params=0, iterations=0
        logical :: converged=.false., has_ties=.false., covariance_valid=.false., gof_valid=.false.
        character(len=160) :: message='Not fitted'
        real(dp), allocatable :: params(:), gradient(:), cov_params(:,:), bse(:), hessian(:,:)
        real(dp), allocatable :: x_unique(:), log_spacings(:)
        integer, allocatable :: multiplicity(:)
        real(dp) :: objective=huge(1.0_dp), moran_stat=0.0_dp, gof_stat=0.0_dp, gof_pvalue=0.0_dp
    end type
    type, private :: spacing_data
        real(dp), allocatable :: x(:)
        integer, allocatable :: w(:)
        integer :: n=0
    end type
    interface fit_mps
        module procedure mps_fit
    end interface
contains
    subroutine prepare(x,ties,d,ok)
        real(dp), intent(in) :: x(:)
        character(len=*), optional, intent(in) :: ties
        type(spacing_data), intent(out) :: d
        logical, intent(out) :: ok
        real(dp), allocatable :: y(:), work(:)
        integer, allocatable :: counts(:)
        integer :: i,k,n
        character(len=16) :: method
        ok=.false.
        n=size(x)
        if (n<1.or..not.all(ieee_is_finite(x))) return
        method='error'
        if (present(ties)) method=ties
        if (method/='error'.and.method/='grouped') return
        y=x
        allocate(work(n),counts(n+1))
        call quantile_gmm_sort(y,work,1,n)
        k=1; counts=1; work(1)=y(1)
        do i=2,n
            if (y(i)==work(k)) then
                if (method=='error') return
                counts(k)=counts(k)+1
            else
                k=k+1; work(k)=y(i)
            end if
        end do
        d%x=work(:k); d%w=counts(:k+1); d%n=n
        ok=.true.
    end subroutine

    pure real(dp) function one_minus_exp(x) result(y)
        ! x <= 0; stable 1-exp(x) near zero.
        real(dp), intent(in) :: x
        if (abs(x)<1.0e-3_dp) then
            y=-x*(1.0_dp+x*(0.5_dp+x*(1.0_dp/6+x*(1.0_dp/24+x*(1.0_dp/120+x/720)))))
        else
            y=1.0_dp-exp(x)
        end if
    end function

    logical function callbacks_ok(cdf,logtails,jacobian,logtails_jacobian) result(ok)
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        ok=present(cdf).neqv.present(logtails)
        if (present(jacobian).and..not.present(cdf)) ok=.false.
        if (present(logtails_jacobian).and..not.present(logtails)) ok=.false.
    end function

    subroutine evaluate(d,b,f,g,ld,ok,cdf,logtails,jacobian,logtails_jacobian,need_gradient)
        type(spacing_data), intent(in) :: d
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: f
        real(dp), intent(out) :: g(:)
        real(dp), intent(out) :: ld(:)
        logical, intent(out) :: ok
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        logical, intent(in) :: need_gradient
        real(dp), allocatable :: lc(:),ls(:),jc(:,:),js(:,:),delta(:),prob(:)
        real(dp) :: hi,lo,z,v,scale
        integer :: m,k,i
        logical :: analytic,lower
        ok=.false.; f=huge(1.0_dp); g=0.0_dp; ld=0.0_dp
        if (.not.all(ieee_is_finite(b))) return
        m=size(d%x); k=size(b); scale=real(d%n,dp)+1.0_dp
        analytic=need_gradient.and.(present(jacobian).or.present(logtails_jacobian))
        if (present(cdf)) then
            allocate(prob(0:m+1)); prob(0)=0.0_dp; prob(m+1)=1.0_dp
            call cdf(b,d%x,prob(1:m))
            if (.not.all(ieee_is_finite(prob))) return
            if (any(prob(1:)<=prob(:m))) return
            if (analytic) then
                allocate(jc(0:m+1,k)); jc=0.0_dp
                call jacobian(b,d%x,jc(1:m,:))
                if (.not.all(ieee_is_finite(jc))) return
            end if
            do i=1,m+1
                v=prob(i)-prob(i-1)
                ld(i)=log(v)
                if (analytic) g=g-real(d%w(i),dp)*(jc(i,:)-jc(i-1,:))/v/scale
            end do
        else
            allocate(lc(m),ls(m),delta(k))
            call logtails(b,d%x,lc,ls)
            if (any(ieee_is_nan(lc)).or.any(ieee_is_nan(ls))) return
            if (any(lc>0.0_dp).or.any(ls>0.0_dp)) return
            if (any(abs(exp(lc)+exp(ls)-1.0_dp)>1.0e-8_dp)) return
            if (any(lc(2:)<lc(:m-1)).or.any(ls(2:)>ls(:m-1))) return
            if (.not.ieee_is_finite(lc(1)).or..not.ieee_is_finite(ls(m))) return
            if (analytic) then
                allocate(jc(m,k),js(m,k))
                call logtails_jacobian(b,d%x,jc,js)
                ! Derivatives of a saturated, unused tail may be nonfinite.
                g=-(real(d%w(1),dp)*jc(1,:)+js(m,:))/scale
            end if
            ld(1)=lc(1); ld(m+1)=ls(m)
            do i=2,m
                lower=lc(i)<=ls(i-1)
                if (lower) then
                    hi=lc(i); lo=lc(i-1)
                else
                    hi=ls(i-1); lo=ls(i)
                end if
                if (.not.ieee_is_finite(hi).or.lo>=hi) return
                z=lo-hi; v=one_minus_exp(z)
                if (v<=0.0_dp) return
                ld(i)=hi+log(v)
                if (analytic) then
                    if (lower) then
                        delta=jc(i,:)
                        if (exp(z)>0.0_dp) delta=delta+(exp(z)/v)*(jc(i,:)-jc(i-1,:))
                    else
                        delta=js(i-1,:)
                        if (exp(z)>0.0_dp) delta=delta+(exp(z)/v)*(js(i-1,:)-js(i,:))
                    end if
                    g=g-real(d%w(i),dp)*delta/scale
                end if
            end do
        end if
        f=-sum(real(d%w,dp)*(ld-log(real(d%w,dp))))/scale
        ok=ieee_is_finite(f).and.all(ieee_is_finite(g)).and.all(ieee_is_finite(ld))
    end subroutine

    subroutine evaluate_gradient(d,b,f,g,ld,ok,cdf,logtails,jacobian,logtails_jacobian)
        type(spacing_data), intent(in) :: d
        real(dp), intent(in) :: b(:)
        real(dp), intent(out) :: f
        real(dp), intent(out) :: g(:)
        real(dp), intent(out) :: ld(:)
        logical, intent(out) :: ok
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        real(dp) :: bp(size(b)),gm(size(b)),tmp(size(ld)),fp,fm,fpp,fmm,h
        integer :: i,j
        logical :: op,om,opp,omm
        call evaluate(d,b,f,g,ld,ok,cdf,logtails,jacobian,logtails_jacobian,.true.)
        if (.not.ok.or.present(jacobian).or.present(logtails_jacobian)) return
        do i=1,size(b)
            h=epsilon(1.0_dp)**(1.0_dp/5)*max(1.0_dp,abs(b(i)))
            do j=1,20
                bp=b; bp(i)=b(i)+h
                call evaluate(d,bp,fp,gm,tmp,op,cdf,logtails,need_gradient=.false.)
                bp(i)=b(i)-h
                call evaluate(d,bp,fm,gm,tmp,om,cdf,logtails,need_gradient=.false.)
                bp(i)=b(i)+2*h
                call evaluate(d,bp,fpp,gm,tmp,opp,cdf,logtails,need_gradient=.false.)
                bp(i)=b(i)-2*h
                call evaluate(d,bp,fmm,gm,tmp,omm,cdf,logtails,need_gradient=.false.)
                if (op.and.om.and.opp.and.omm) exit
                h=h*0.5_dp
            end do
            if (.not.(op.and.om.and.opp.and.omm).or.h<epsilon(1.0_dp)*max(1.0_dp,abs(b(i)))) then
                ok=.false.; return
            end if
            g(i)=(8*(fp-fm)-(fpp-fmm))/(12.0_dp*h)
        end do
        ok=all(ieee_is_finite(g))
    end subroutine

    subroutine mps_criterion(beta,x,objective,gradient,status,cdf,logtails,jacobian,logtails_jacobian,ties)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: objective
        real(dp), intent(out) :: gradient(:)
        integer, intent(out) :: status
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        character(len=*), optional, intent(in) :: ties
        type(spacing_data) :: d
        real(dp), allocatable :: ld(:)
        logical :: ok
        objective=huge(1.0_dp); gradient=ieee_value(0.0_dp,ieee_quiet_nan); status=1
        if (size(beta)<1.or.size(gradient)/=size(beta)) return
        if (.not.callbacks_ok(cdf,logtails,jacobian,logtails_jacobian)) return
        call prepare(x,ties,d,ok)
        if (.not.ok) return
        allocate(ld(size(d%w)))
        call evaluate_gradient(d,beta,objective,gradient,ld,ok,cdf,logtails,jacobian,logtails_jacobian)
        status=2
        if (ok) status=0
    end subroutine

    function logmps(beta,x,cdf,logtails,ties) result(f)
        real(dp), intent(in) :: beta(:)
        real(dp), intent(in) :: x(:)
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        character(len=*), optional, intent(in) :: ties
        real(dp) :: f,g(size(beta))
        real(dp), allocatable :: ld(:)
        type(spacing_data) :: d
        logical :: ok
        f=huge(1.0_dp)
        if (.not.callbacks_ok(cdf,logtails)) return
        call prepare(x,ties,d,ok)
        if (.not.ok) return
        allocate(ld(size(d%w)))
        call evaluate(d,beta,f,g,ld,ok,cdf,logtails,need_gradient=.false.)
        if (.not.ok) f=huge(1.0_dp)
    end function

    function mps_fit(x,start,cdf,logtails,jacobian,logtails_jacobian,ties,maxiter,tol,parameter_scale) result(res)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: start(:)
        procedure(dist_cdf_callback), optional :: cdf
        procedure(mps_logtails_callback), optional :: logtails
        procedure(dist_cdf_jacobian_callback), optional :: jacobian
        procedure(mps_logtails_jacobian_callback), optional :: logtails_jacobian
        character(len=*), optional, intent(in) :: ties
        integer, optional, intent(in) :: maxiter
        real(dp), optional, intent(in) :: tol
        real(dp), optional, intent(in) :: parameter_scale(:)
        type(mps_results) :: res
        type(spacing_data) :: d
        real(dp), allocatable :: b(:),bt(:),g(:),gt(:),ld(:),ldt(:),sc(:),h(:,:),eye(:,:),p(:),s(:),y(:),hy(:)
        real(dp), allocatable :: info(:,:),cov(:,:)
        real(dp) :: f,ft,alpha,sy,yhy,descent,tolerance,step,mu,var,mm,tri,dd,fp,fm
        integer :: n,k,i,j,it,limit
        logical :: ok,accepted,op,om
        n=size(x); k=size(start); res%nobs=n; res%k_params=k
        res%message='Require n > number of parameters, finite start, and one consistent CDF interface'
        if (k<1.or.n<=k.or..not.all(ieee_is_finite(start))) return
        if (.not.callbacks_ok(cdf,logtails,jacobian,logtails_jacobian)) return
        call prepare(x,ties,d,ok)
        res%message='Invalid sample or ties policy (default rejects exact ties)'
        if (.not.ok) return
        res%n_unique=size(d%x); res%has_ties=res%n_unique<n
        if (res%n_unique<=k) return
        limit=500; tolerance=1.0e-8_dp
        if (present(maxiter)) limit=maxiter
        if (present(tol)) tolerance=tol
        res%message='Invalid iteration limit, tolerance or parameter scale'
        if (limit<1.or..not.ieee_is_finite(tolerance).or.tolerance<=0) return
        sc=max(1.0_dp,abs(start))
        if (present(parameter_scale)) then
            if (size(parameter_scale)/=k) return
            if (.not.all(ieee_is_finite(parameter_scale)).or.any(parameter_scale<=0)) return
            sc=parameter_scale
        end if
        allocate(g(k),gt(k),ld(size(d%w)),ldt(size(d%w)),h(k,k),eye(k,k),p(k),s(k),y(k),hy(k))
        b=start; eye=0.0_dp
        do i=1,k
            eye(i,i)=1.0_dp
        end do
        h=eye
        call evaluate_gradient(d,b,f,g,ld,ok,cdf,logtails,jacobian,logtails_jacobian)
        res%status=2; res%message='Invalid starting spacings or derivatives'
        if (.not.ok) return
        res%status=3; res%message='Iteration limit or line search failure'
        do it=1,limit
            if (maxval(abs(g*sc))<=tolerance) then
                res%converged=.true.; exit
            end if
            p=-matmul(h,g*sc); descent=dot_product(p,g*sc)
            if (.not.ieee_is_finite(descent).or.descent>=-1.0e-10_dp*sum((g*sc)**2)) then
                h=eye; p=-g*sc; descent=-sum((g*sc)**2)
            end if
            alpha=1.0_dp; accepted=.false.
            do j=1,60
                bt=b+alpha*p*sc
                call evaluate_gradient(d,bt,ft,gt,ldt,ok,cdf,logtails,jacobian,logtails_jacobian)
                if (ok) then
                    if (ft<f+1.0e-4_dp*alpha*descent.or. &
                        (abs(ft-f)<=1.0e-12_dp*max(1.0_dp,abs(f)).and.maxval(abs(g*sc))<1.0e-5_dp.and. &
                        maxval(abs(gt*sc))<0.99_dp*maxval(abs(g*sc)))) then
                        accepted=.true.; exit
                    end if
                end if
                alpha=alpha*0.5_dp
            end do
            if (.not.accepted) exit
            s=(bt-b)/sc; y=(gt-g)*sc; sy=dot_product(s,y)
            if (sy>1.0e-12_dp*norm2(s)*norm2(y).and.sy>tiny(sy)) then
                hy=matmul(h,y); yhy=dot_product(y,hy)
                do j=1,k
                    h(:,j)=h(:,j)+((1+yhy/sy)*s*s(j)-hy*s(j)-s*hy(j))/sy
                end do
            else
                h=eye
            end if
            b=bt; f=ft; g=gt; ld=ldt; res%iterations=it
        end do
        if (maxval(abs(g*sc))<=tolerance) res%converged=.true.
        res%params=b; res%gradient=g; res%objective=f; res%log_spacings=ld
        res%x_unique=d%x; res%multiplicity=d%w; res%moran_stat=f*(real(n,dp)+1.0_dp)
        if (.not.res%converged) return
        res%status=0; res%message='Converged'
        if (res%has_ties) return ! ordinary continuous-sample inference is not valid for grouped ties
        allocate(info(k,k))
        do i=1,k
            step=1.0e-4_dp*max(1.0_dp,abs(b(i)))
            do j=1,16
                bt=b; bt(i)=b(i)+step
                call evaluate_gradient(d,bt,fp,gt,ldt,op,cdf,logtails,jacobian,logtails_jacobian)
                bt(i)=b(i)-step
                call evaluate_gradient(d,bt,fm,y,ldt,om,cdf,logtails,jacobian,logtails_jacobian)
                if (op.and.om) exit
                step=step*0.5_dp
            end do
            if (.not.(op.and.om)) exit
            info(:,i)=(gt-y)/(2.0_dp*step)*(real(n,dp)+1.0_dp)
        end do
        if (i>k) then
            info=0.5_dp*(info+transpose(info)); res%hessian=info
            call inverse_spd(info,cov,ok)
            if (ok) then
                res%cov_params=cov; res%bse=[(sqrt(cov(i,i)),i=1,k)]
                res%covariance_valid=.true.
            end if
        end if
        ! Exact Dirichlet(1,...,1) null moments, then Cheng-Stephens approximation.
        mm=real(n,dp)+1.0_dp; mu=0.0_dp
        do i=1,n
            mu=mu+1.0_dp/real(i,dp)
        end do
        mu=mm*mu
        dd=mm; tri=0.0_dp
        do while (dd<16.0_dp)
            tri=tri+1.0_dp/dd**2; dd=dd+1.0_dp
        end do
        tri=tri+1/dd+0.5_dp/dd**2+1/(6*dd**3)-1/(30*dd**5)+1/(42*dd**7)-1/(30*dd**9)
        var=mm*acos(-1.0_dp)**2/6-mm**2*tri
        if (var<=0.0_dp) return
        res%gof_stat=(res%moran_stat+0.5_dp*k-mu)/sqrt(var/(2*real(n,dp)))+real(n,dp)
        if (n<=100000) then
            res%gof_pvalue=gamma_upper_reg(0.5_dp*n,0.5_dp*max(0.0_dp,res%gof_stat))
        else
            ! Wilson-Hilferty normal approximation avoids a long gamma series at large n.
            dd=2.0_dp/(9.0_dp*n)
            res%gof_pvalue=0.5_dp*erfc(((max(0.0_dp,res%gof_stat)/n)**(1.0_dp/3) &
                -1.0_dp+dd)/sqrt(2.0_dp*dd))
        end if
        res%gof_valid=ieee_is_finite(res%gof_pvalue)
    end function

    recursive subroutine quantile_gmm_sort(x,work,lo,hi)
        real(dp), intent(inout) :: x(:)
        real(dp), intent(inout) :: work(:)
        integer, intent(in) :: lo
        integer, intent(in) :: hi
        integer :: mid,i,j,k
        if (lo>=hi) return
        mid=lo+(hi-lo)/2
        call quantile_gmm_sort(x,work,lo,mid)
        call quantile_gmm_sort(x,work,mid+1,hi)
        i=lo
        j=mid+1
        do k=lo,hi
            if (i>mid) then
                work(k)=x(j)
                j=j+1
            else if (j>hi) then
                work(k)=x(i)
                i=i+1
            else if (x(i)<=x(j)) then
                work(k)=x(i)
                i=i+1
            else
                work(k)=x(j)
                j=j+1
            end if
        end do
        x(lo:hi)=work(lo:hi)
    end subroutine quantile_gmm_sort

    subroutine inverse_spd(a,ainv,ok)
        real(dp), intent(in) :: a(:,:)                    !! Symmetric positive definite matrix
        real(dp), allocatable, intent(out) :: ainv(:,:)    !! Inverse matrix
        logical, intent(out) :: ok                        !! Numerical success
        real(dp), allocatable :: b(:,:),eye(:,:)
        integer :: n,i
        n=size(a,1)
        allocate(eye(n,n))
        eye=0.0_dp
        do i=1,n
            eye(i,i)=1.0_dp
        end do
        call solve_spd(a,eye,b,ok)
        if (ok) ainv=0.5_dp*(b+transpose(b))
    end subroutine inverse_spd

    subroutine solve_spd(a,b,tmp,ok)
        !! Diagonally scaled Cholesky solve; no external LAPACK dependency.
        real(dp), intent(in) :: a(:,:)                  !! Positive definite A (n,n)
        real(dp), intent(in) :: b(:,:)                  !! Right-hand matrix B (n,nrhs)
        real(dp), allocatable, intent(out) :: tmp(:,:)  !! Solution A^-1 B
        logical, intent(out) :: ok                      !! Numerical success
        real(dp), allocatable :: c(:,:),scale(:),v(:,:),sol(:,:)
        integer :: n,nrhs,i,j
        call cholesky_scaled(a,c,scale,ok)
        if (.not.ok) return
        n=size(a,1)
        if (size(b,1)/=n) then
            ok=.false.
            return
        end if
        nrhs=size(b,2)
        allocate(v(n,nrhs),sol(n,nrhs),tmp(n,nrhs))
        do j=1,nrhs
            do i=1,n
                v(i,j)=b(i,j)/scale(i)
            end do
            do i=1,n
                if (i>1) v(i,j)=v(i,j)-dot_product(c(i,1:i-1),v(1:i-1,j))
                v(i,j)=v(i,j)/c(i,i)
            end do
            do i=n,1,-1
                sol(i,j)=v(i,j)
                if (i<n) sol(i,j)=sol(i,j)-dot_product(c(i+1:n,i),sol(i+1:n,j))
                sol(i,j)=sol(i,j)/c(i,i)
            end do
            tmp(:,j)=sol(:,j)/scale
        end do
        ok=all(ieee_is_finite(tmp))
    end subroutine solve_spd

    subroutine cholesky_scaled(a,c,scale,ok)
        real(dp), intent(in) :: a(:,:)                   !! Symmetric matrix, (n,n)
        real(dp), allocatable, intent(out) :: c(:,:)     !! Lower triangular Cholesky of scaled A
        real(dp), allocatable, intent(out) :: scale(:)   !! Square roots of the diagonal of A
        logical, intent(out) :: ok                       !! SPD/rank status
        integer :: n,i,j
        real(dp) :: diag,elem
        n=size(a,1)
        ok=.false.
        if (n<1.or.size(a,2)/=n) return
        if (.not.all(ieee_is_finite(a))) return
        if (any(abs(a-transpose(a))>1.0e-10_dp*max(1.0_dp,maxval(abs(a))))) return
        allocate(c(n,n),scale(n))
        c=0.0_dp
        do i=1,n
            if (a(i,i)<=0.0_dp) return
            scale(i)=sqrt(a(i,i))
        end do
        do i=1,n
            do j=1,i-1
                elem=a(i,j)/(scale(i)*scale(j))
                if (j>1) elem=elem-dot_product(c(i,1:j-1),c(j,1:j-1))
                c(i,j)=elem/c(j,j)
            end do
            diag=1.0_dp-sum(c(i,1:i-1)**2)
            if (diag<small) return
            c(i,i)=sqrt(diag)
        end do
        ok=.true.
    end subroutine cholesky_scaled

    real(dp) function gamma_upper_reg(a,x) result(q)
        !! Regularized upper incomplete gamma (reused from iv_gmm.f90).
        real(dp), intent(in) :: a !! Shape > 0
        real(dp), intent(in) :: x !! Nonnegative argument
        real(dp) :: ap,s,del,b,c,d,h,an,lng
        integer :: i
        real(dp), parameter :: tiny=1.0e-300_dp, epsilon=1.0e-13_dp
        if (a<=0.0_dp.or.x<0.0_dp) then
            q=ieee_value(0.0_dp,ieee_quiet_nan)
            return
        end if
        if (x<=0.0_dp) then
            q=1.0_dp
            return
        end if
        lng=log_gamma(a)
        if (x<a+1.0_dp) then
            ap=a; s=1.0_dp/a; del=s
            do i=1,1000
                ap=ap+1.0_dp
                del=del*x/ap
                s=s+del
                if (abs(del)<=epsilon*abs(s)) exit
            end do
            q=max(0.0_dp,min(1.0_dp,1.0_dp-s*exp(-x+a*log(x)-lng)))
        else
            b=x+1.0_dp-a; c=1.0_dp/tiny; d=1.0_dp/max(b,tiny); h=d
            do i=1,1000
                an=-real(i,dp)*(real(i,dp)-a)
                b=b+2.0_dp
                d=an*d+b
                if (abs(d)<tiny) d=tiny
                c=b+an/c
                if (abs(c)<tiny) c=tiny
                d=1.0_dp/d
                del=d*c
                h=h*del
                if (abs(del-1.0_dp)<epsilon) exit
            end do
            q=max(0.0_dp,min(1.0_dp,h*exp(-x+a*log(x)-lng)))
        end if
    end function gamma_upper_reg

end module statsmodels_maximum_spacing
