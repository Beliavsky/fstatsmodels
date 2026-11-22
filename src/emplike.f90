! SPDX-License-Identifier: MIT
! Empirical likelihood tests analogous to statsmodels.emplike.
! Independent Fortran 2008 implementation; no external numerical libraries.
module statsmodels_emplike
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: huge_penalty=1.0e20_dp
    integer, parameter :: max_newton=120

    type, public :: empirical_likelihood_result
        real(dp) :: statistic=huge_penalty ! -2 log empirical likelihood ratio
        real(dp) :: pvalue=0.0_dp       ! asymptotic chi-square survival probability
        integer :: status=1             ! 0 success, 1 invalid input, 2 infeasible / numerical failure
        integer :: iterations=0         ! dual Newton iterations for final weights
        character(len=128) :: message='Not computed'
        real(dp), allocatable :: weights(:)    ! probability masses, length n
        real(dp), allocatable :: multipliers(:) ! dual multiplier in original moment coordinates
        real(dp), allocatable :: nuisance(:)   ! nuisance parameters at profile optimum, if any
    end type empirical_likelihood_result

    public :: el_moment_test, el_mean_test, el_variance_test, el_correlation_test, el_regression_test

    abstract interface
        function scalar_objective(x) result(value)
            import dp
            real(dp), intent(in) :: x(:)  ! trial nuisance parameters
            real(dp) :: value            ! objective to minimize
        end function scalar_objective
        function scalar_function(z) result(value)
            import dp
            real(dp), intent(in) :: z ! scalar input
            real(dp) :: value       ! objective value
        end function scalar_function
    end interface
contains
    function el_moment_test(g, degrees_of_freedom) result(res)
        ! Maximize nonparametric probabilities with constraints sum(w*g)=0.
        real(dp), intent(in) :: g(:,:)     ! observation-by-moment estimating equations
        integer, intent(in), optional :: degrees_of_freedom ! chi-square test degrees of freedom
        type(empirical_likelihood_result) :: res
        real(dp), allocatable :: a(:,:),scale(:),eta(:),grad(:),hess(:,:),step(:),den(:),trial_den(:)
        real(dp) :: obj,trial_obj,alpha,previous
        integer :: n,p,j,k,it,df
        logical :: ok
        n=size(g,1); p=size(g,2); df=p
        if (present(degrees_of_freedom)) df=degrees_of_freedom
        if (n<=p .or. p<1 .or. df<1 .or. .not.all(ieee_is_finite(g))) then
            res%message='Invalid moment matrix or degrees of freedom'
            return
        end if
        allocate(a(n,p),scale(p),eta(p),grad(p),hess(p,p),step(p),den(n),trial_den(n))
        do j=1,p
            scale(j)=sqrt(sum(g(:,j)**2)/real(n,dp))
            if (.not.ieee_is_finite(scale(j)) .or. scale(j)<=tiny(1.0_dp)) then
                res%message='Unidentifiable or zero moment column'
                return
            end if
            a(:,j)=g(:,j)/scale(j)
        end do
        eta=0.0_dp
        den=1.0_dp
        obj=0.0_dp
        do it=1,max_newton
            grad=matmul(transpose(a),1.0_dp/den)/real(n,dp)
            if (maxval(abs(grad))<2.0e-11_dp) exit
            hess=0.0_dp
            do k=1,p
                do j=1,p
                    hess(j,k)=sum(a(:,j)*a(:,k)/den**2)/real(n,dp)
                end do
            end do
            call solve_system(hess,grad,step,ok)
            if (.not.ok) then
                res%message='Singular moment Jacobian'
                return
            end if
            alpha=1.0_dp
            trial_obj=-huge_penalty
            do
                trial_den=1.0_dp+matmul(a,eta+alpha*step)
                if (minval(trial_den)>0.0_dp) then
                    trial_obj=sum(log(trial_den))/real(n,dp)
                    if (trial_obj>=obj-1.0e-13_dp) exit
                end if
                alpha=0.5_dp*alpha
                if (alpha<1.0e-13_dp) then
                    if (maxval(abs(grad))<1.0e-8_dp) then
                        trial_den=den
                        trial_obj=obj
                        alpha=0.0_dp
                        exit
                    end if
                    res%message='Dual Newton line search failed'
                    return
                end if
            end do
            previous=obj
            eta=eta+alpha*step
            den=trial_den
            obj=trial_obj
            if (maxval(abs(eta))>1.0e10_dp .or. obj>1.0e5_dp) then
                res%message='Moment constraints are infeasible'
                return
            end if
            if (abs(previous-obj)<1.0e-15_dp .and. maxval(abs(grad))<1.0e-8_dp) exit
        end do
        grad=matmul(transpose(a),1.0_dp/den)/real(n,dp)
        if (maxval(abs(grad))>2.0e-7_dp .or. .not.all(ieee_is_finite(den))) then
            res%message='Dual solver did not converge'
            return
        end if
        res%statistic=max(0.0_dp,2.0_dp*sum(log(den)))
        res%pvalue=chi2_survival(res%statistic,df)
        res%weights=1.0_dp/(real(n,dp)*den)
        res%multipliers=eta/scale
        res%status=0
        res%iterations=min(it,max_newton)
        res%message='OK'
    end function el_moment_test

    function el_mean_test(x,mu0) result(res)
        real(dp), intent(in) :: x(:)  ! independent observed sample
        real(dp), intent(in) :: mu0   ! null population mean
        type(empirical_likelihood_result) :: res
        real(dp), allocatable :: g(:,:)
        integer :: n
        n=size(x)
        if (n<2 .or. .not.ieee_is_finite(mu0)) then
            res%message='Expected at least two observations and a finite null mean'
            return
        end if
        allocate(g(n,1)); g(:,1)=x-mu0
        res=el_moment_test(g,1)
    end function el_mean_test

    function el_variance_test(x,var0) result(res)
        real(dp), intent(in) :: x(:) ! independent observed sample
        real(dp), intent(in) :: var0 ! null population second central moment (>0)
        type(empirical_likelihood_result) :: res
        real(dp) :: low,high,best,fval
        integer :: n
        n=size(x)
        if (n<4 .or. .not.ieee_is_finite(var0) .or. var0<=0.0_dp .or. .not.all(ieee_is_finite(x))) then
            res%message='Invalid sample or null variance'
            return
        end if
        low=minval(x); high=maxval(x)
        if (low>=high) then
            res%message='Sample has no variability'
            return
        end if
        call golden_minimize(objective,low,high,best,fval)
        res=at_mean(best)
        if (res%status==0) res%nuisance=[best]
        if (res%status/=0) res%message='Infeasible constrained sample variance'
    contains
        function at_mean(mu) result(r)
            real(dp), intent(in) :: mu
            type(empirical_likelihood_result) :: r
            real(dp) :: g(n,2)
            g(:,1)=x-mu
            g(:,2)=g(:,1)**2-var0
            r=el_moment_test(g,1)
        end function at_mean
        function objective(z) result(value)
            real(dp), intent(in) :: z
            real(dp) :: value
            type(empirical_likelihood_result) :: r
            r=at_mean(z)
            value=huge_penalty
            if (r%status==0) value=r%statistic
        end function objective
    end function el_variance_test

    function el_correlation_test(x,y,corr0) result(res)
        real(dp), intent(in) :: x(:) ! first variable sample
        real(dp), intent(in) :: y(:) ! second variable sample, same observation order
        real(dp), intent(in) :: corr0 ! null Pearson correlation, strictly between -1 and 1
        type(empirical_likelihood_result) :: res
        real(dp) :: a(4),step(4),best(4),fval,sx,sy
        integer :: n
        n=size(x)
        if (n/=size(y) .or. n<8 .or. .not.ieee_is_finite(corr0) .or. abs(corr0)>=1.0_dp) then
            res%message='Invalid bivariate sample or correlation'
            return
        end if
        if (.not.all(ieee_is_finite(x)) .or. .not.all(ieee_is_finite(y))) then
            res%message='Nonfinite sample value'
            return
        end if
        sx=sum((x-sum(x)/real(n,dp))**2)/real(n,dp)
        sy=sum((y-sum(y)/real(n,dp))**2)/real(n,dp)
        if (min(sx,sy)<=tiny(1.0_dp)) then
            res%message='Zero marginal variance'
            return
        end if
        a=[sum(x)/real(n,dp),log(sx),sum(y)/real(n,dp),log(sy)]
        step=[sqrt(sx)*0.13_dp,0.18_dp,sqrt(sy)*0.13_dp,0.18_dp]
        call simplex_minimize(objective,a,step,best,fval,1600)
        res=at_params(best)
        if (res%status==0) res%nuisance=[best(1),exp(best(2)),best(3),exp(best(4))]
        if (res%status/=0) res%message='No feasible nuisance-parameter optimum for correlation'
    contains
        function at_params(par) result(r)
            real(dp), intent(in) :: par(:)
            type(empirical_likelihood_result) :: r
            real(dp) :: g(n,5),v1,v2
            if (maxval(abs(par))>100.0_dp) return
            v1=exp(par(2));v2=exp(par(4))
            g(:,1)=x-par(1)
            g(:,2)=g(:,1)**2-v1
            g(:,3)=y-par(3)
            g(:,4)=g(:,3)**2-v2
            g(:,5)=g(:,1)*g(:,3)-corr0*sqrt(v1*v2)
            r=el_moment_test(g,1)
        end function at_params
        function objective(par) result(value)
            real(dp), intent(in) :: par(:)
            real(dp) :: value
            type(empirical_likelihood_result) :: r
            r=at_params(par)
            value=huge_penalty
            if (r%status==0) value=r%statistic
        end function objective
    end function el_correlation_test

    function el_regression_test(y,x,beta_null,param_nums,stochastic_exog) result(res)
        ! Regression EL with moments X' diag(w) (y-X beta)=0.
        real(dp), intent(in) :: y(:)  ! response, length n
        real(dp), intent(in) :: x(:,:) ! design matrix n-by-p (include constant column explicitly)
        real(dp), intent(in) :: beta_null(:) ! null beta for indices, or full beta if param_nums omitted
        integer, intent(in), optional :: param_nums(:) ! one-based coefficient indices tested
        logical, intent(in), optional :: stochastic_exog ! statsmodels stochastic_exog; default true
        type(empirical_likelihood_result) :: res
        integer :: n,p,nfix,i,j,nfree,idx(size(x,2)),free_idx(size(x,2)),df
        real(dp), allocatable :: bet(:),init(:),steps(:),best(:)
        real(dp) :: xtx(size(x,2),size(x,2)),xty(size(x,2)),ols(size(x,2)),fval
        logical :: ok,stochastic
        n=size(y);p=size(x,2)
        if (n/=size(x,1) .or. n<=p+1 .or. p<1 .or. .not.all(ieee_is_finite(y)) .or. &
            .not.all(ieee_is_finite(x))) then
            res%message='Invalid response/design matrix'
            return
        end if
        stochastic=.true.
        if (present(stochastic_exog)) stochastic=stochastic_exog
        df=size(beta_null);nfix=df
        if (df<1 .or. df>p .or. .not.all(ieee_is_finite(beta_null))) then
            res%message='Invalid number or value of restricted coefficients'
            return
        end if
        if (present(param_nums)) then
            if (size(param_nums)/=df) then
                res%message='Null coefficients and indices must have same length'
                return
            end if
            idx(1:df)=param_nums
        else
            idx(1:p)=[(i,i=1,p)]
            nfix=p
            if (df/=p) then
                res%message='Full beta vector required without coefficient indices'
                return
            end if
        end if
        if (nfix<1 .or. nfix>p .or. any(idx(1:nfix)<1) .or. any(idx(1:nfix)>p)) then
            res%message='Invalid restriction indices'
            return
        end if
        do i=1,nfix
            if (count(idx(1:nfix)==idx(i))>1) then
                res%message='Duplicate coefficient restriction index'
                return
            end if
        end do
        nfree=0
        do j=1,p
            if (any(idx(1:nfix)==j)) cycle
            nfree=nfree+1
            free_idx(nfree)=j
        end do
        allocate(bet(p));bet=0.0_dp
        bet(idx(1:nfix))=beta_null
        if (nfree>0) then
            xtx=matmul(transpose(x),x)
            xty=matmul(transpose(x),y)
            call solve_system(xtx,xty,ols,ok)
            if (.not.ok) then
                res%message='Cannot initialize regression nuisance parameters: singular X'
                return
            end if
            allocate(init(nfree),steps(nfree),best(nfree))
            init=ols(free_idx(1:nfree))
            steps=max(0.04_dp,abs(init)*0.15_dp)
            call simplex_minimize(objective,init,steps,best,fval,1400)
            bet(free_idx(1:nfree))=best
        end if
        res=at_beta(bet)
        if (res%status==0 .and. nfree>0) res%nuisance=bet
        if (res%status/=0) res%message='Empirical likelihood regression restrictions are infeasible'
    contains
        function at_beta(par) result(r)
            real(dp), intent(in) :: par(:)
            type(empirical_likelihood_result) :: r
            real(dp), allocatable :: g(:,:)
            real(dp) :: residual(n),means(p-1),moment2(p-1)
            integer :: k
            residual=y-matmul(x,par)
            if (stochastic .or. p==1) then
                allocate(g(n,p))
            else
                allocate(g(n,3*p-2))
            end if
            do k=1,p
                g(:,k)=x(:,k)*residual
            end do
            if (.not.stochastic .and. p>1) then
                means=sum(x(:,2:p),dim=1)/real(n,dp)
                moment2=sum(x(:,2:p)**2,dim=1)/real(n,dp)
                do k=1,p-1
                    g(:,p+k)=x(:,k+1)-means(k)
                    g(:,2*p-1+k)=x(:,k+1)**2-moment2(k)
                end do
            end if
            r=el_moment_test(g,nfix)
        end function at_beta
        function objective(par) result(value)
            real(dp), intent(in) :: par(:)
            real(dp) :: value,tmp(p)
            type(empirical_likelihood_result) :: r
            tmp=bet
            tmp(free_idx(1:nfree))=par
            r=at_beta(tmp)
            value=huge_penalty
            if (r%status==0) value=r%statistic
        end function objective
    end function el_regression_test

    subroutine solve_system(aa,bb,xx,ok)
        ! Gauss-Jordan elimination with pivoting for small dense systems.
        real(dp), intent(in) :: aa(:,:) ! square linear-system coefficient matrix
        real(dp), intent(in) :: bb(:)   ! right-hand-side vector
        real(dp), intent(out) :: xx(:)  ! solution vector if ok
        logical, intent(out) :: ok      ! true if full rank
        real(dp) :: a(size(bb),size(bb)),b(size(bb)),tmp(size(bb)),pivot,scale
        integer :: n,j,k,row
        n=size(bb);a=aa;b=bb;xx=0.0_dp;ok=.false.
        scale=maxval(abs(a))
        if (scale<=tiny(1.0_dp)) return
        do k=1,n
            row=k-1+maxloc(abs(a(k:n,k)),dim=1)
            pivot=a(row,k)
            if (abs(pivot)<1.0e-12_dp*scale) return
            if (row/=k) then
                tmp=a(k,:);a(k,:)=a(row,:);a(row,:)=tmp
                pivot=b(k);b(k)=b(row);b(row)=pivot
            end if
            pivot=a(k,k)
            a(k,:)=a(k,:)/pivot;b(k)=b(k)/pivot
            do j=1,n
                if (j==k) cycle
                pivot=a(j,k)
                a(j,:)=a(j,:)-pivot*a(k,:)
                b(j)=b(j)-pivot*b(k)
            end do
        end do
        xx=b;ok=all(ieee_is_finite(xx))
    end subroutine solve_system

    subroutine golden_minimize(f,lo,hi,best,value)
        procedure(scalar_function) :: f
        real(dp), intent(in) :: lo,hi   ! initial nuisance-parameter interval
        real(dp), intent(out) :: best,value ! optimum and minimum objective
        real(dp) :: a,b,c,d,fc,fd,phi
        integer :: it
        a=lo;b=hi;phi=(sqrt(5.0_dp)-1.0_dp)/2.0_dp
        c=b-phi*(b-a);d=a+phi*(b-a)
        fc=f(c);fd=f(d)
        do it=1,180
            if (abs(b-a)<2.0e-10_dp*max(1.0_dp,abs(a),abs(b))) exit
            if (fc<=fd) then
                b=d;d=c;fd=fc;c=b-phi*(b-a);fc=f(c)
            else
                a=c;c=d;fc=fd;d=a+phi*(b-a);fd=f(d)
            end if
        end do
        best=0.5_dp*(a+b);value=f(best)
    end subroutine golden_minimize

    subroutine simplex_minimize(f,x0,steps,best,value,max_iterations)
        procedure(scalar_objective) :: f
        real(dp), intent(in) :: x0(:)     ! initial nuisance vector
        real(dp), intent(in) :: steps(:)  ! initial simplex step along each axis
        real(dp), intent(out) :: best(:)  ! optimized nuisance vector
        real(dp), intent(out) :: value    ! minimized objective
        integer, intent(in) :: max_iterations ! maximum simplex iterations
        real(dp) :: simplex(size(x0),size(x0)+1),fv(size(x0)+1)
        real(dp) :: centre(size(x0)),reflect(size(x0)),expand(size(x0)),contract(size(x0))
        real(dp) :: fr,fe,fc,tval,diameter
        integer :: m,i,j,k,worst
        m=size(x0)
        simplex(:,1)=x0
        do i=1,m
            simplex(:,i+1)=x0
            simplex(i,i+1)=simplex(i,i+1)+steps(i)
        end do
        do i=1,m+1
            fv(i)=f(simplex(:,i))
        end do
        do k=1,max_iterations
            do i=1,m+1
                do j=i+1,m+1
                    if (fv(j)<fv(i)) then
                        tval=fv(j);fv(j)=fv(i);fv(i)=tval
                        centre=simplex(:,j);simplex(:,j)=simplex(:,i);simplex(:,i)=centre
                    end if
                end do
            end do
            diameter=0.0_dp
            do i=2,m+1
                diameter=max(diameter,maxval(abs(simplex(:,i)-simplex(:,1)) / &
                    max(1.0_dp,abs(simplex(:,1)))))
            end do
            if (diameter<3.0e-8_dp .and. abs(fv(m+1)-fv(1))<1.0e-9_dp) exit
            centre=sum(simplex(:,1:m),dim=2)/real(m,dp)
            reflect=2.0_dp*centre-simplex(:,m+1);fr=f(reflect)
            if (fr<fv(1)) then
                expand=centre+2.0_dp*(reflect-centre);fe=f(expand)
                if (fe<fr) then
                    simplex(:,m+1)=expand;fv(m+1)=fe
                else
                    simplex(:,m+1)=reflect;fv(m+1)=fr
                end if
            else if (fr<fv(m)) then
                simplex(:,m+1)=reflect;fv(m+1)=fr
            else
                if (fr<fv(m+1)) then
                    contract=centre+0.5_dp*(reflect-centre)
                else
                    contract=centre+0.5_dp*(simplex(:,m+1)-centre)
                end if
                fc=f(contract)
                if (fc<min(fr,fv(m+1))) then
                    simplex(:,m+1)=contract;fv(m+1)=fc
                else
                    do i=2,m+1
                        simplex(:,i)=simplex(:,1)+0.5_dp*(simplex(:,i)-simplex(:,1))
                        fv(i)=f(simplex(:,i))
                    end do
                end if
            end if
        end do
        worst=minloc(fv,dim=1)
        best=simplex(:,worst)
        value=fv(worst)
    end subroutine simplex_minimize

    pure function chi2_survival(x,df) result(p)
        real(dp), intent(in) :: x ! nonnegative chi-square statistic
        integer, intent(in) :: df ! positive integer chi-square degrees of freedom
        real(dp) :: p,t,z,aa
        integer :: j,first
        if (df<1 .or. x<0.0_dp) then
            p=0.0_dp;return
        end if
        if (x<=0.0_dp) then
            p=1.0_dp;return
        end if
        z=x*0.5_dp
        if (mod(df,2)==0) then
            p=exp(-z);aa=1.0_dp;first=2
        else
            p=erfc(sqrt(z));aa=0.5_dp;first=1
        end if
        do j=first+2,df,2
            t=exp(aa*log(z)-z-log_gamma(aa+1.0_dp))
            p=p+t;aa=aa+1.0_dp
        end do
        p=min(1.0_dp,max(0.0_dp,p))
    end function chi2_survival

end module statsmodels_emplike
