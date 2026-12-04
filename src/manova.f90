! SPDX-License-Identifier: MIT
! Multivariate linear hypothesis tests corresponding to statsmodels MANOVA.mv_test.
module statsmodels_manova
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_linalg, only: linalg_status_success
    use scifort_linalg_svd, only: svd
    use scifort_math, only: log1p_safe, expm1_safe
    implicit none
    private
    integer, parameter :: dp=real64
    integer, parameter :: max_cf_iter=400
    public :: manova_fit, manova_mv_test, manova_results, manova_from_fit

    type :: manova_results
        real(dp), allocatable :: params(:,:)       !! least-squares coefficient matrix (p,k)
        real(dp), allocatable :: residual_sscp(:,:) !! full error SSCP (k,k)
        real(dp), allocatable :: h(:,:)             !! hypothesis SSCP (m,m)
        real(dp), allocatable :: e(:,:)             !! residual SSCP after response contrast (m,m)
        real(dp), allocatable :: eigenvalues(:)     !! eigenvalues H (E+H)^(-1), ascending
        real(dp) :: statistic(4)=0.0_dp             !! Wilks, Pillai, Hotelling, Roy
        real(dp) :: df_num(4)=0.0_dp                !! approximate F numerator dof
        real(dp) :: df_den(4)=0.0_dp                !! approximate F denominator dof
        real(dp) :: fvalue(4)=0.0_dp                !! approximate F statistics
        real(dp) :: pvalue(4)=1.0_dp                !! upper-tail F probabilities
        real(dp), allocatable :: contrast_l(:,:), transform_m(:,:), constant_c(:,:)
        integer :: coefficient_index=0            !! 1-based index in default per-column tests
        integer :: df_resid=0                     !! residual degrees of freedom
        integer :: n_restrictions=0               !! rows of L
        integer :: n_responses=0                  !! columns of M
        integer :: status=1                       !! zero when successful
        character(len=160) :: message='Not fitted' !! diagnostic
    end type manova_results
contains
    function manova_fit(y,x,l,m,c) result(res)
        !! Test L B M = C in Y = X B + epsilon (MANOVA.mv_test).
        real(dp), intent(in) :: y(:,:)             !! dependent observations (n,k)
        real(dp), intent(in) :: x(:,:)             !! explicit design matrix (n,p)
        real(dp), intent(in) :: l(:,:)             !! full-row-rank coefficient contrast (q,p)
        real(dp), intent(in), optional :: m(:,:)   !! response contrast (k,m); identity if absent
        real(dp), intent(in), optional :: c(:,:)   !! null hypothesis value (q,m); zero if absent
        type(manova_results) :: res
        real(dp), allocatable :: invxtx(:,:), beta(:,:), err(:,:), resp(:,:), target(:,:)
        real(dp), allocatable :: h0(:,:), tmat(:,:), invt(:,:), cov(:,:), lower(:,:), invlower(:,:), a(:,:)
        integer :: n,p,k,q,nm,i,j
        logical :: ok
        n=size(y,1); k=size(y,2); p=size(x,2); q=size(l,1)
        if (n<=p .or. k<1 .or. p<1 .or. q<1 .or. size(x,1)/=n .or. size(l,2)/=p) then
            res%message='Incorrect MANOVA observation or contrast dimensions'
            return
        end if
        nm=k
        if (present(m)) then
            if (size(m,1)/=k .or. size(m,2)<1) then
                res%message='Response contrast M must have k rows and at least one column'
                return
            end if
            nm=size(m,2)
        end if
        if (present(c)) then
            if (size(c,1)/=q .or. size(c,2)/=nm) then
                res%message='Null contrast C must have shape (q,m)'
                return
            end if
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y)) .or. &
            .not.all(ieee_is_finite(l))) then
            res%message='Nonfinite MANOVA inputs'
            return
        end if
        if (present(m)) then
            if (.not.all(ieee_is_finite(m))) return
        end if
        if (present(c)) then
            if (.not.all(ieee_is_finite(c))) return
        end if
        allocate(resp(k,nm))
        resp=0.0_dp
        if (present(m)) then
            resp=m
        else
            do i=1,k
                resp(i,i)=1.0_dp
            end do
        end if
        invxtx=matrix_inverse(matmul(transpose(x),x),ok)
        if (.not.ok) then
            res%message='The fixed-effects design matrix is rank deficient'
            return
        end if
        beta=matmul(invxtx,matmul(transpose(x),y))
        err=y-matmul(x,beta)
        res%residual_sscp=matmul(transpose(err),err)
        tmat=matmul(l,matmul(invxtx,transpose(l)))
        invt=matrix_inverse(tmat,ok)
        if (.not.ok) then
            res%message='The coefficient restriction matrix is rank deficient'
            return
        end if
        target=matmul(l,matmul(beta,resp))
        if (present(c)) target=target-c
        h0=matmul(transpose(target),matmul(invt,target))
        cov=matmul(transpose(resp),matmul(res%residual_sscp,resp))
        allocate(res%h(nm,nm),res%e(nm,nm))
        res%h=0.5_dp*(h0+transpose(h0))
        res%e=0.5_dp*(cov+transpose(cov))
        a=res%e+res%h
        call cholesky_lower(a,lower,ok)
        if (.not.ok) then
            res%message='Residual plus hypothesis SSCP is not positive definite'
            return
        end if
        invlower=lower_inverse(lower)
        a=matmul(invlower,matmul(res%h,transpose(invlower)))
        call jacobi_symmetric(0.5_dp*(a+transpose(a)),res%eigenvalues,ok)
        if (.not.ok) then
            res%message='MANOVA eigenvalue iteration failed'
            return
        end if
        do j=1,nm
            res%eigenvalues(j)=max(0.0_dp,min(1.0_dp-10.0_dp*epsilon(1.0_dp),res%eigenvalues(j)))
        end do
        res%params=beta
        res%contrast_l=l
        res%transform_m=resp
        allocate(res%constant_c(q,nm)); res%constant_c=0.0_dp
        if (present(c)) res%constant_c=c
        res%df_resid=n-p
        res%n_restrictions=q
        res%n_responses=nm
        call multivariate_stats(res)
        res%status=0
        res%message='Converged'
    end function manova_fit

    function manova_mv_test(y,x,l,m,c) result(res)
        !! Alias emphasizing compatibility with Python MANOVA.mv_test.
        real(dp), intent(in) :: y(:,:)             !! dependent observations (n,k)
        real(dp), intent(in) :: x(:,:)             !! explicit design matrix (n,p)
        real(dp), intent(in) :: l(:,:)             !! coefficient restrictions (q,p)
        real(dp), intent(in), optional :: m(:,:)   !! response contrast (k,m)
        real(dp), intent(in), optional :: c(:,:)   !! target values (q,m)
        type(manova_results) :: res
        res=manova_fit(y,x,l,m,c)
    end function manova_mv_test

    function manova_from_fit(beta,inv_xtx,residual_sscp,df_resid,l,m,c) result(res)
        !! Test L B M = C from saved least-squares sufficient statistics.
        real(dp), intent(in) :: beta(:,:), inv_xtx(:,:), residual_sscp(:,:), l(:,:)
        integer, intent(in) :: df_resid
        real(dp), intent(in), optional :: m(:,:), c(:,:)
        type(manova_results) :: res
        real(dp), allocatable :: resp(:,:), target(:,:), tmat(:,:), z(:,:), a(:,:), &
            lower(:,:), sd(:), u(:,:), singular(:), vt(:,:), roots(:)
        integer :: p,k,q,nm,i,j,r,info
        logical :: ok
        p=size(beta,1); k=size(beta,2); q=size(l,1); nm=k
        res%message='Invalid fitted MANOVA dimensions or residual degrees of freedom'
        if (p<1.or.k<1.or.q<1.or.q>p.or.df_resid<1.or.size(l,2)/=p) return
        if (any(shape(inv_xtx)/=[p,p]).or.any(shape(residual_sscp)/=[k,k])) return
        if (present(m)) then
            nm=size(m,2)
            if (size(m,1)/=k.or.nm<1.or.nm>k) return
        end if
        if (df_resid<nm) then
            res%message='Insufficient residual degrees of freedom for response contrast'
            return
        end if
        if (present(c)) then
            if (any(shape(c)/=[q,nm])) return
        end if
        res%message='Nonfinite fitted statistics or contrasts'
        if (.not.all(ieee_is_finite(beta)).or..not.all(ieee_is_finite(inv_xtx)).or. &
            .not.all(ieee_is_finite(residual_sscp)).or..not.all(ieee_is_finite(l))) return
        if (present(m)) then
            if (.not.all(ieee_is_finite(m))) return
        end if
        if (present(c)) then
            if (.not.all(ieee_is_finite(c))) return
        end if
        allocate(resp(k,nm),res%constant_c(q,nm))
        resp=0.0_dp; res%constant_c=0.0_dp
        if (present(m)) then
            resp=m
        else
            do i=1,k
                resp(i,i)=1.0_dp
            end do
        end if
        if (present(c)) res%constant_c=c
        res%contrast_l=l; res%transform_m=resp
        target=matmul(matmul(l,beta),resp)-res%constant_c
        tmat=matmul(l,matmul(inv_xtx,transpose(l)))
        res%e=matmul(transpose(resp),matmul(residual_sscp,resp))
        res%message='Nonrepresentable hypothesis or covariance'
        if (.not.all(ieee_is_finite(target)).or..not.all(ieee_is_finite(tmat)).or. &
            .not.all(ieee_is_finite(res%e))) return
        ! Equilibrate each contrast covariance before Cholesky.
        res%message='Coefficient contrast covariance is singular or not positive definite'
        call scaled_cholesky(tmat,lower,sd,ok)
        if (.not.ok) return
        do i=1,q
            target(i,:)=target(i,:)/sd(i)
        end do
        z=matmul(lower_inverse(lower),target)
        res%h=matmul(transpose(z),z)
        res%message='Nonrepresentable hypothesis SSCP'
        if (.not.all(ieee_is_finite(res%h))) return
        res%message='Transformed residual SSCP is singular or not positive definite'
        call scaled_cholesky(res%e,lower,sd,ok)
        if (.not.ok) return
        do j=1,nm
            z(:,j)=z(:,j)/sd(j)
        end do
        a=matmul(z,transpose(lower_inverse(lower)))
        res%message='Nonrepresentable whitened contrast'
        if (.not.all(ieee_is_finite(a))) return
        ! Singular values squared are the H/E roots, avoiding cancellation
        ! near unit eigenvalues of (H+E)^(-1) H.
        r=min(q,nm)
        allocate(u(q,r),singular(r),vt(r,nm),roots(r),res%eigenvalues(nm))
        call svd(a,u,singular,vt,info)
        res%message='MANOVA contrast SVD did not converge or roots overflowed'
        if (info/=linalg_status_success) return
        if (any(singular>sqrt(huge(1.0_dp)/real(r,dp)))) return
        roots=singular**2
        res%eigenvalues=0.0_dp
        do i=1,r
            res%eigenvalues(nm-i+1)=roots(i)/(1.0_dp+roots(i))
        end do
        res%params=beta; res%residual_sscp=residual_sscp; res%df_resid=df_resid
        res%n_restrictions=q; res%n_responses=nm
        call multivariate_stats(res,roots)
        res%status=0; res%message='Converged'
    end function manova_from_fit

    subroutine scaled_cholesky(a,lower,sd,ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), allocatable, intent(out) :: lower(:,:), sd(:)
        logical, intent(out) :: ok
        real(dp), allocatable :: b(:,:)
        integer :: i,j,n
        n=size(a,1); ok=.false.
        allocate(sd(n),b(n,n))
        do i=1,n
            if (a(i,i)<=0.0_dp) return
            sd(i)=sqrt(a(i,i))
        end do
        do j=1,n
            do i=1,n
                b(i,j)=(a(i,j)/sd(i))/sd(j)
            end do
        end do
        if (.not.all(ieee_is_finite(b))) return
        if (maxval(abs(b-transpose(b)))>1.0e-10_dp) return
        call cholesky_lower(0.5_dp*(b+transpose(b)),lower,ok)
    end subroutine scaled_cholesky

    subroutine multivariate_stats(res,roots)
        type(manova_results), intent(inout) :: res
        real(dp), intent(in), optional :: roots(:) !! H/E roots from whitened SVD
        real(dp), allocatable :: ev(:)
        real(dp) :: p,q,v,s,m,n,t,r,u,df1,df2,b,c,loglambda,vstat,ustat,roy,gap,expo
        p=real(res%n_responses,dp)
        q=real(res%n_restrictions,dp)
        v=real(res%df_resid,dp)
        s=min(p,q)
        m=(abs(p-q)-1.0_dp)/2.0_dp
        n=(v-p-1.0_dp)/2.0_dp
        if (present(roots)) then
            ev=roots
            gap=sum(1.0_dp/(1.0_dp+ev))
        else
            ev=res%eigenvalues/(1.0_dp-res%eigenvalues)
            gap=s-sum(res%eigenvalues)
        end if
        loglambda=-sum(log1p_safe(ev))
        res%statistic(1)=exp(loglambda)
        vstat=sum(ev/(1.0_dp+ev)); res%statistic(2)=vstat
        ustat=sum(ev); res%statistic(3)=ustat
        roy=maxval(ev); res%statistic(4)=roy
        r=v-(p-q+1.0_dp)/2.0_dp
        u=(p*q-2.0_dp)/4.0_dp
        t=1.0_dp
        if (p*p+q*q-5.0_dp>0.0_dp) then
            t=sqrt(max(0.0_dp,(p*p*q*q-4.0_dp)/(p*p+q*q-5.0_dp)))
        end if
        if (t<=0.0_dp) t=1.0_dp
        df1=p*q; df2=r*t-2.0_dp*u
        expo=-loglambda/t
        if (expo>log(huge(1.0_dp))) then
            call store(1,df1,df2,ieee_value(0.0_dp,ieee_positive_inf))
        else
            call store(1,df1,df2,expm1_safe(expo)*(df2/df1))
        end if
        df1=s*(2.0_dp*m+s+1.0_dp)
        df2=s*(2.0_dp*n+s+1.0_dp)
        call store(2,df1,df2,(df2/df1)*vstat/max(tiny(1.0_dp),gap))
        if (n>0.0_dp) then
            ! Equivalent to upstream, including the removable n=1 singularity.
            b=p*q+2.0_dp*n*(p+q+1.0_dp)+2.0_dp
            df1=p*q
            df2=4.0_dp+(p*q+2.0_dp)*2.0_dp*(2.0_dp*n+1.0_dp)*(n-1.0_dp)/b
            c=(df2-2.0_dp)/(2.0_dp*n)
            call store(3,df1,df2,(df2/df1/c)*ustat)
        else
            df1=s*(2.0_dp*m+s+1.0_dp)
            df2=s*(s*n+1.0_dp)
            call store(3,df1,df2,(df2/df1/s)*ustat)
        end if
        r=max(p,q)
        df1=r; df2=v-r+q
        call store(4,df1,df2,(df2/df1)*roy)
    contains
        subroutine store(idx,an,ad,fstat)
            integer, intent(in) :: idx
            real(dp), intent(in) :: an,ad,fstat
            res%df_num(idx)=an; res%df_den(idx)=ad; res%fvalue(idx)=fstat
            if (an>0.0_dp.and.ad>0.0_dp) then
                res%pvalue(idx)=f_upper_tail(max(0.0_dp,fstat),an,ad)
            else if (present(roots)) then
                res%fvalue(idx)=ieee_value(0.0_dp,ieee_quiet_nan)
                res%pvalue(idx)=ieee_value(0.0_dp,ieee_quiet_nan)
            else
                res%pvalue(idx)=1.0_dp
            end if
        end subroutine store
    end subroutine multivariate_stats

    function matrix_inverse(a,ok) result(inv)
        real(dp), intent(in) :: a(:,:)     !! nonsingular square matrix
        logical, intent(out) :: ok         !! inversion succeeded
        real(dp), allocatable :: inv(:,:)
        real(dp), allocatable :: temp(:,:),row(:)
        integer :: n,i,k,imax
        real(dp) :: fac,scale
        n=size(a,1)
        allocate(inv(n,n))
        ok=.false.; inv=0.0_dp
        if (size(a,2)/=n) return
        allocate(temp(n,n),row(n))
        temp=a
        do i=1,n
            inv(i,i)=1.0_dp
        end do
        scale=max(1.0_dp,maxval(abs(a)))
        do k=1,n
            imax=maxloc(abs(temp(k:n,k)),dim=1)+k-1
            if (abs(temp(imax,k))<=1.0e-12_dp*scale) return
            if (imax/=k) then
                row=temp(k,:); temp(k,:)=temp(imax,:); temp(imax,:)=row
                row=inv(k,:); inv(k,:)=inv(imax,:); inv(imax,:)=row
            end if
            fac=temp(k,k)
            temp(k,:)=temp(k,:)/fac
            inv(k,:)=inv(k,:)/fac
            do i=1,n
                if (i==k) cycle
                fac=temp(i,k)
                temp(i,:)=temp(i,:)-fac*temp(k,:)
                inv(i,:)=inv(i,:)-fac*inv(k,:)
            end do
        end do
        ok=.true.
    end function matrix_inverse

    subroutine cholesky_lower(a,l,ok)
        real(dp), intent(in) :: a(:,:)           !! positive-definite square matrix
        real(dp), allocatable, intent(out) :: l(:,:) !! lower triangular Cholesky factor
        logical, intent(out) :: ok               !! whether positive definite
        integer :: n,i,j
        real(dp) :: val
        n=size(a,1)
        allocate(l(n,n)); l=0.0_dp; ok=.false.
        if (size(a,2)/=n) return
        do i=1,n
            do j=1,i
                val=a(i,j)-dot_product(l(i,1:j-1),l(j,1:j-1))
                if (i==j) then
                    if (val<=1.0e-12_dp*max(1.0_dp,maxval(abs(a)))) return
                    l(i,j)=sqrt(val)
                else
                    l(i,j)=val/l(j,j)
                end if
            end do
        end do
        ok=.true.
    end subroutine cholesky_lower

    function lower_inverse(l) result(inv)
        real(dp), intent(in) :: l(:,:) !! lower triangular nonsingular matrix
        real(dp), allocatable :: inv(:,:)
        integer :: n,i,j,k
        n=size(l,1)
        allocate(inv(n,n)); inv=0.0_dp
        do j=1,n
            do i=j,n
                if (i==j) then
                    inv(i,j)=1.0_dp/l(i,i)
                else
                    do k=j,i-1
                        inv(i,j)=inv(i,j)-l(i,k)*inv(k,j)
                    end do
                    inv(i,j)=inv(i,j)/l(i,i)
                end if
            end do
        end do
    end function lower_inverse

    subroutine jacobi_symmetric(a,eig,ok)
        real(dp), intent(in) :: a(:,:)           !! symmetric matrix
        real(dp), allocatable, intent(out) :: eig(:) !! eigenvalues in ascending order
        logical, intent(out) :: ok               !! diagonalization converged
        real(dp), allocatable :: b(:,:)
        real(dp) :: app,aqq,apq,t,c,s,tau,off,threshold,tmp
        integer :: n,i,j,k,p,q,it
        n=size(a,1)
        allocate(eig(n),b(n,n)); b=a
        ok=.false.
        do it=1,100*n*n
            off=0.0_dp; p=1; q=min(2,n)
            do j=2,n
                do i=1,j-1
                    if (abs(b(i,j))>off) then
                        off=abs(b(i,j)); p=i; q=j
                    end if
                end do
            end do
            threshold=1.0e-13_dp*max(1.0_dp,maxval(abs(b)))
            if (off<=threshold) then
                ok=.true.
                exit
            end if
            app=b(p,p); aqq=b(q,q); apq=b(p,q)
            tau=(aqq-app)/(2.0_dp*apq)
            if (tau>=0.0_dp) then
                t=1.0_dp/(tau+sqrt(1.0_dp+tau*tau))
            else
                t=-1.0_dp/(-tau+sqrt(1.0_dp+tau*tau))
            end if
            c=1.0_dp/sqrt(1.0_dp+t*t); s=t*c
            b(p,p)=app-t*apq; b(q,q)=aqq+t*apq
            b(p,q)=0.0_dp; b(q,p)=0.0_dp
            do k=1,n
                if (k==p .or. k==q) cycle
                tmp=b(k,p)
                b(k,p)=c*tmp-s*b(k,q)
                b(k,q)=s*tmp+c*b(k,q)
                b(p,k)=b(k,p); b(q,k)=b(k,q)
            end do
        end do
        do i=1,n
            eig(i)=b(i,i)
        end do
        do i=1,n
            do j=i+1,n
                if (eig(j)<eig(i)) then
                    tmp=eig(i); eig(i)=eig(j); eig(j)=tmp
                end if
            end do
        end do
    end subroutine jacobi_symmetric

    pure real(dp) function f_upper_tail(f,d1,d2) result(p)
        real(dp), intent(in) :: f       !! observed F statistic
        real(dp), intent(in) :: d1      !! numerator degrees of freedom
        real(dp), intent(in) :: d2      !! denominator degrees of freedom
        real(dp) :: z
        if (f<=0.0_dp) then
            p=1.0_dp
            return
        end if
        z=(d2/d1)/(d2/d1+f)
        p=regularized_beta(0.5_dp*d2,0.5_dp*d1,z)
    end function f_upper_tail

    pure real(dp) function regularized_beta(a,b,x) result(r)
        real(dp), intent(in) :: a       !! first beta shape (>0)
        real(dp), intent(in) :: b       !! second beta shape (>0)
        real(dp), intent(in) :: x       !! argument in [0,1]
        real(dp) :: bt
        if (x<=0.0_dp) then
            r=0.0_dp
        else if (x>=1.0_dp) then
            r=1.0_dp
        else
            bt=exp(log_gamma(a+b)-log_gamma(a)-log_gamma(b)+a*log(x)+b*log(1.0_dp-x))
            if (x<(a+1.0_dp)/(a+b+2.0_dp)) then
                r=bt*beta_cf(a,b,x)/a
            else
                r=1.0_dp-bt*beta_cf(b,a,1.0_dp-x)/b
            end if
            r=min(1.0_dp,max(0.0_dp,r))
        end if
    end function regularized_beta

    pure real(dp) function beta_cf(a,b,x) result(h)
        real(dp), intent(in) :: a       !! first beta shape
        real(dp), intent(in) :: b       !! second beta shape
        real(dp), intent(in) :: x       !! argument
        real(dp) :: qab,qap,qam,c,d,aa,del,fpm
        integer :: m,m2
        fpm=tiny(1.0_dp)/epsilon(1.0_dp)
        qab=a+b; qap=a+1.0_dp; qam=a-1.0_dp
        c=1.0_dp; d=1.0_dp-qab*x/qap
        if (abs(d)<fpm) d=fpm
        d=1.0_dp/d; h=d
        do m=1,max_cf_iter
            m2=2*m
            aa=real(m,dp)*(b-real(m,dp))*x/((qam+real(m2,dp))*(a+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<fpm) d=fpm
            c=1.0_dp+aa/c
            if (abs(c)<fpm) c=fpm
            d=1.0_dp/d; h=h*d*c
            aa=-(a+real(m,dp))*(qab+real(m,dp))*x/((a+real(m2,dp))*(qap+real(m2,dp)))
            d=1.0_dp+aa*d
            if (abs(d)<fpm) d=fpm
            c=1.0_dp+aa/c
            if (abs(c)<fpm) c=fpm
            d=1.0_dp/d; del=d*c; h=h*del
            if (abs(del-1.0_dp)<4.0_dp*epsilon(1.0_dp)) exit
        end do
    end function beta_cf
end module statsmodels_manova
