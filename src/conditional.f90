! SPDX-License-Identifier: MIT
! Exact fixed-effect conditional logistic and conditional Poisson regression.
!
! The nuisance group intercepts disappear by conditioning on each group's
! observed response total.  The conditional-logit normalizer uses an
! elementary-symmetric-polynomial recursion, not enumeration of subsets.
module statsmodels_conditional
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_conditional_enet, only: conditional_enet_result, fit_conditional_enet
    implicit none
    private
    integer, parameter :: dp=real64
    public :: conditional_logit_fit, conditional_poisson_fit, conditional_results
    public :: conditional_logit_fit_regularized, conditional_poisson_fit_regularized

    type :: conditional_results
        real(dp), allocatable :: params(:)             !! within-group regression coefficients (p)
        real(dp), allocatable :: cov_params(:,:)       !! inverse observed information (p,p)
        real(dp), allocatable :: bse(:)                !! standard errors (p)
        real(dp), allocatable :: zvalues(:)            !! asymptotic normal statistics (p)
        real(dp), allocatable :: pvalues(:)            !! two-sided normal p-values (p)
        real(dp), allocatable :: fittedvalues(:)       !! conditional E[y_i | group total] (n)
        real(dp) :: llf=0.0_dp                         !! conditional log likelihood
        real(dp) :: score_norm=0.0_dp                  !! maximum final score component
        integer :: nobs=0                             !! number of input observations
        integer :: nobs_used=0                        !! observations in informative groups
        integer :: n_groups=0                         !! number of input groups
        integer :: n_groups_used=0                    !! informative groups
        integer :: iterations=0                      !! accepted Newton iterations
        integer :: status=1                           !! 0 success; 1 invalid input; 2 numerical failure
        logical :: converged=.false.                 !! optimizer convergence
        character(len=16) :: model=''                 !! logit or poisson
        character(len=160) :: message='Not estimated' !! explanatory diagnostic
        type(conditional_enet_result) :: regularization
    end type conditional_results

contains

    function conditional_logit_fit(y, x, groups, offset, max_iter, tol) result(res)
        !! Fit an exact conditional logistic model; do NOT include an intercept.
        integer, intent(in) :: y(:)               !! binary response (n)
        real(dp), intent(in) :: x(:,:)             !! non-intercept predictors (n,p)
        integer, intent(in) :: groups(:)           !! arbitrary, possibly unordered labels (n)
        real(dp), intent(in), optional :: offset(:) !! known log-odds offsets (n)
        integer, intent(in), optional :: max_iter  !! maximum Newton iterations, default 100
        real(dp), intent(in), optional :: tol       !! score/step tolerance, default 1e-9
        type(conditional_results) :: res
        if (any(y/=0 .and. y/=1)) then
            res%message='ConditionalLogit requires binary (0/1) outcomes'
            return
        end if
        res=conditional_fit(y,x,groups,'logit',offset,max_iter,tol)
    end function conditional_logit_fit

    function conditional_poisson_fit(y, x, groups, offset, max_iter, tol) result(res)
        !! Fit conditional Poisson with group totals conditioned out.
        integer, intent(in) :: y(:)               !! nonnegative integer counts (n)
        real(dp), intent(in) :: x(:,:)             !! non-intercept predictors (n,p)
        integer, intent(in) :: groups(:)           !! arbitrary, possibly unordered labels (n)
        real(dp), intent(in), optional :: offset(:) !! fixed log-mean offsets (n)
        integer, intent(in), optional :: max_iter  !! maximum Newton iterations, default 100
        real(dp), intent(in), optional :: tol       !! score/step tolerance, default 1e-9
        type(conditional_results) :: res
        if (any(y<0)) then
            res%message='ConditionalPoisson requires nonnegative counts'
            return
        end if
        res=conditional_fit(y,x,groups,'poisson',offset,max_iter,tol)
    end function conditional_poisson_fit

    function conditional_logit_fit_regularized(y,x,groups,alpha,l1_wt,alpha_vector, &
                                                    offset,start_params,refit,max_iter,max_cd_iter,tol) result(res)
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_cd_iter
        type(conditional_results) :: res
        if (any(y/=0 .and. y/=1)) then
            res%message='ConditionalLogit requires binary (0/1) outcomes'
            return
        end if
        res=conditional_fit(y,x,groups,'logit',offset,max_iter,tol,.true., &
                            alpha,l1_wt,alpha_vector,start_params,refit,max_cd_iter)
    end function conditional_logit_fit_regularized

    function conditional_poisson_fit_regularized(y,x,groups,alpha,l1_wt,alpha_vector, &
                                                    offset,start_params,refit,max_iter,max_cd_iter,tol) result(res)
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        real(dp), intent(in), optional :: offset(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_cd_iter
        type(conditional_results) :: res
        if (any(y<0)) then
            res%message='ConditionalPoisson requires nonnegative counts'
            return
        end if
        res=conditional_fit(y,x,groups,'poisson',offset,max_iter,tol,.true., &
                            alpha,l1_wt,alpha_vector,start_params,refit,max_cd_iter)
    end function conditional_poisson_fit_regularized

    function conditional_fit(y,x,groups,model,offset,max_iter,tol,regularized, &
                             alpha,l1_wt,alpha_vector,start_params,refit,max_cd_iter) result(res)
        integer, intent(in) :: y(:)                  !! response counts (n)
        real(dp), intent(in) :: x(:,:)               !! design (n,p)
        integer, intent(in) :: groups(:)             !! group codes (n)
        character(len=*), intent(in) :: model        !! logit or poisson
        real(dp), intent(in), optional :: offset(:)  !! fixed linear predictor offset (n)
        integer, intent(in), optional :: max_iter     !! maximum Newton iterations
        real(dp), intent(in), optional :: tol         !! optimizer tolerance
        logical, intent(in), optional :: regularized
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_cd_iter
        type(conditional_results) :: res
        integer :: n,p,ng,g,i,j,it,maxit,used,accepted
        integer, allocatable :: labels(:), group_index(:), group_count(:), group_sum(:), group_min(:), group_max(:)
        logical, allocatable :: active(:)
        real(dp), allocatable :: off(:),beta(:), proposed(:),score(:),info(:,:),step(:), inv(:,:)
        real(dp) :: tolerance,llf,llnew,rate,gnorm
        logical :: ok, do_reg
        n=size(y)
        p=size(x,2)
        do_reg=.false.
        if (present(regularized)) do_reg=regularized
        res%model=model
        res%nobs=n
        if (n<3 .or. p<1 .or. (.not.do_reg .and. n<=p) .or. size(x,1)/=n .or. size(groups)/=n) then
            res%message='Require y(n), x(n,p), groups(n), p>=1; unpenalized fits require n>p'
            return
        end if
        if (.not. all(ieee_is_finite(x))) then
            res%message='Nonfinite conditional-model predictors'
            return
        end if
        allocate(off(n))
        off=0.0_dp
        if (present(offset)) then
            if (size(offset)/=n) then
                res%message='Conditional-model offset size mismatch'
                return
            end if
            if (.not. all(ieee_is_finite(offset))) then
                res%message='Nonfinite conditional-model offsets'
                return
            end if
            off=offset
        end if
        maxit=100
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not. ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            res%message='Invalid optimizer settings'
            return
        end if
        allocate(labels(n),group_index(n),group_count(n),group_sum(n),group_min(n),group_max(n),active(n))
        ng=0
        group_count=0
        group_sum=0
        group_min=huge(0)
        group_max=-huge(0)
        do i=1,n
            g=0
            do j=1,ng
                if (labels(j)==groups(i)) then
                    g=j
                    exit
                end if
            end do
            if (g==0) then
                ng=ng+1
                labels(ng)=groups(i)
                g=ng
            end if
            group_index(i)=g
            group_count(g)=group_count(g)+1
            group_sum(g)=group_sum(g)+y(i)
            group_min(g)=min(group_min(g),y(i))
            group_max(g)=max(group_max(g),y(i))
        end do
        res%n_groups=ng
        active=.false.
        used=0
        do g=1,ng
            if (group_count(g)<2) cycle
            if (group_min(g)==group_max(g)) cycle
            active(g)=.true.
            used=used+1
            res%nobs_used=res%nobs_used+group_count(g)
        end do
        res%n_groups_used=used
        if (used<1 .or. (.not.do_reg .and. res%nobs_used<=p)) then
            res%message='No informative groups (all responses constant within groups)'
            return
        end if
        allocate(beta(p),proposed(p),score(p),info(p,p),step(p),inv(p,p))
        beta=0.0_dp
        if (do_reg) then
            res%regularization=fit_conditional_enet(evaluate_regularized,p,res%nobs_used,alpha,l1_wt, &
                alpha_vector,start_params,refit,max_iter,max_cd_iter,tol)
            res%status=res%regularization%status
            res%message=res%regularization%message
            res%converged=res%regularization%converged
            res%iterations=res%regularization%iterations
            if (.not.allocated(res%regularization%params)) return
            beta=res%regularization%params
            res%params=beta
            res%llf=res%regularization%llf
            res%score_norm=res%regularization%score_norm
            if (res%regularization%refitted) then
                res%cov_params=res%regularization%cov_params
                res%bse=sqrt(max(0.0_dp,[(res%cov_params(i,i),i=1,p)]))
                allocate(res%zvalues(p),res%pvalues(p))
                res%zvalues=ieee_value(0.0_dp,ieee_quiet_nan)
                res%pvalues=res%zvalues
                do i=1,p
                    if (res%bse(i)<=0.0_dp) cycle
                    res%zvalues(i)=beta(i)/res%bse(i)
                    res%pvalues(i)=erfc(abs(res%zvalues(i))/sqrt(2.0_dp))
                end do
            end if
            allocate(res%fittedvalues(n))
            res%fittedvalues=ieee_value(0.0_dp,ieee_quiet_nan)
            call conditional_predictions(y,x,off,group_index,active,group_sum,beta,model,res%fittedvalues,ok)
            if (.not.ok) then
                res%message='Unable to compute conditional fitted values'
                res%status=3
            end if
            return
        end if
        do it=1,maxit
            call conditional_evaluate(y,x,off,group_index,active,group_sum,beta,model,llf,score,info,ok)
            if (.not. ok) then
                res%message='Conditional likelihood overflow or degenerate group'
                res%status=2
                return
            end if
            gnorm=maxval(abs(score))
            if (gnorm<=tolerance*max(1.0_dp,real(res%nobs_used,dp))) then
                res%converged=.true.
                exit
            end if
            call conditional_solve(info,score,step,ok)
            if (.not. ok) then
                res%message='Conditional information singular (non-identifiable design)'
                res%status=2
                return
            end if
            rate=1.0_dp
            accepted=0
            do j=1,40
                proposed=beta+rate*step
                call conditional_evaluate(y,x,off,group_index,active,group_sum,proposed,model,llnew,ok=ok)
                if (ok) then
                    if (llnew>=llf-1.0e-12_dp*max(1.0_dp,abs(llf))) then
                        accepted=1
                        exit
                    end if
                end if
                rate=rate*0.5_dp
            end do
            if (accepted==0) then
                res%message='Conditional Newton line search did not improve likelihood'
                res%status=2
                return
            end if
            beta=proposed
            res%iterations=it
            if (maxval(abs(rate*step))<=tolerance*(1.0_dp+maxval(abs(beta)))) then
                res%converged=.true.
                exit
            end if
        end do
        call conditional_evaluate(y,x,off,group_index,active,group_sum,beta,model,llf,score,info,ok)
        if (.not. ok) then
            res%message='Conditional likelihood failed at final coefficients'
            res%status=2
            return
        end if
        call conditional_inverse(info,inv,ok)
        if (.not. ok) then
            res%message='Conditional information singular at final coefficients'
            res%status=2
            return
        end if
        res%params=beta
        res%cov_params=inv
        res%bse=sqrt(max(0.0_dp, [(inv(i,i),i=1,p)]))
        res%zvalues=0.0_dp*beta
        res%pvalues=0.0_dp*beta+1.0_dp
        do i=1,p
            if (res%bse(i)>0.0_dp) then
                res%zvalues(i)=beta(i)/res%bse(i)
                res%pvalues(i)=erfc(abs(res%zvalues(i))/sqrt(2.0_dp))
            end if
        end do
        res%llf=llf
        res%score_norm=maxval(abs(score))
        allocate(res%fittedvalues(n))
        res%fittedvalues=ieee_value(0.0_dp,ieee_quiet_nan)
        call conditional_predictions(y,x,off,group_index,active,group_sum,beta,model,res%fittedvalues,ok)
        if (.not. ok) then
            res%message='Unable to compute conditional fitted values'
            res%status=2
            return
        end if
        res%status=0
        res%message='Converged'
        if (.not. res%converged) res%message='Maximum iterations reached; inspect score_norm'
        if (.not. res%converged) res%status=2
    contains
        subroutine evaluate_regularized(b,ll,s,h,valid)
            real(dp), intent(in) :: b(:)
            real(dp), intent(out) :: ll
            real(dp), intent(out) :: s(:)
            real(dp), intent(out) :: h(:,:)
            logical, intent(out) :: valid
            call conditional_evaluate(y,x,off,group_index,active,group_sum,b,model,ll,s,h,valid)
        end subroutine evaluate_regularized
    end function conditional_fit

    subroutine conditional_evaluate(y,x,off,gidx,active,group_sum,beta,model,llf,score,info,ok)
        integer, intent(in) :: y(:)                 !! observed response
        real(dp), intent(in) :: x(:,:)              !! explanatory variables
        real(dp), intent(in) :: off(:)              !! offset
        integer, intent(in) :: gidx(:)              !! observation group indices
        logical, intent(in) :: active(:)            !! informative group flags
        integer, intent(in) :: group_sum(:)         !! observed group totals
        real(dp), intent(in) :: beta(:)             !! coefficients
        character(len=*), intent(in) :: model       !! logit / poisson
        real(dp), intent(out) :: llf                !! conditional log likelihood
        real(dp), intent(out), optional :: score(:) !! score vector
        real(dp), intent(out), optional :: info(:,:)!! observed information matrix
        logical, intent(out) :: ok                  !! numerical validity
        integer :: g,nloc,m,p,a,b,j,k,n
        integer, allocatable :: ids(:)
        real(dp), allocatable :: eta(:),w(:),z(:),grad(:,:),second(:,:,:)
        real(dp), allocatable :: mu(:), cov(:,:)
        real(dp) :: shift,den,scale,scale_log, term
        n=size(y)
        p=size(beta)
        llf=0.0_dp
        ok=.false.
        if (present(score)) score=0.0_dp
        if (present(info)) info=0.0_dp
        do g=1,size(active)
            if (.not. active(g)) cycle
            nloc=count(gidx==g)
            m=group_sum(g)
            allocate(ids(nloc),eta(nloc),w(nloc),mu(p),cov(p,p))
            ids=pack([(j,j=1,n)],gidx==g)
            do j=1,nloc
                eta(j)=dot_product(x(ids(j),:),beta)+off(ids(j))
            end do
            if (.not. all(ieee_is_finite(eta))) return
            shift=maxval(eta)
            w=exp(eta-shift)
            if (model=='poisson') then
                den=sum(w)
                if (den<=tiny(den)) return
                mu=0.0_dp
                cov=0.0_dp
                do j=1,nloc
                    term=w(j)/den
                    mu=mu+term*x(ids(j),:)
                    do a=1,p
                        do b=1,p
                            cov(a,b)=cov(a,b)+term*x(ids(j),a)*x(ids(j),b)
                        end do
                    end do
                    llf=llf+real(y(ids(j)),dp)*(eta(j)-shift)
                    if (present(score)) score=score+real(y(ids(j)),dp)*x(ids(j),:)
                end do
                llf=llf-real(m,dp)*log(den)
                if (present(score)) score=score-real(m,dp)*mu
                if (present(info)) then
                    do a=1,p
                        do b=1,p
                            info(a,b)=info(a,b)+real(m,dp)*(cov(a,b)-mu(a)*mu(b))
                        end do
                    end do
                end if
            else
                allocate(z(0:m),grad(p,0:m),second(p,p,0:m))
                z=0.0_dp
                grad=0.0_dp
                second=0.0_dp
                z(0)=1.0_dp
                scale_log=0.0_dp
                do j=1,nloc
                    do k=min(j,m),1,-1
                        do a=1,p
                            do b=1,p
                                second(a,b,k)=second(a,b,k)+w(j)*(second(a,b,k-1) &
                                  +grad(a,k-1)*x(ids(j),b)+x(ids(j),a)*grad(b,k-1) &
                                  +z(k-1)*x(ids(j),a)*x(ids(j),b))
                            end do
                        end do
                        grad(:,k)=grad(:,k)+w(j)*(grad(:,k-1)+z(k-1)*x(ids(j),:))
                        z(k)=z(k)+w(j)*z(k-1)
                    end do
                    scale=maxval(z)
                    if (scale>1.0e100_dp) then
                        z=z/scale
                        grad=grad/scale
                        second=second/scale
                        scale_log=scale_log+log(scale)
                    end if
                end do
                den=z(m)
                if (den<=tiny(den)) return
                mu=grad(:,m)/den
                llf=llf-log(den)-scale_log
                do j=1,nloc
                    if (y(ids(j))==1) then
                        llf=llf+eta(j)-shift
                        if (present(score)) score=score+x(ids(j),:)
                    end if
                end do
                if (present(score)) score=score-mu
                if (present(info)) then
                    do a=1,p
                        do b=1,p
                            info(a,b)=info(a,b)+second(a,b,m)/den-mu(a)*mu(b)
                        end do
                    end do
                end if
                deallocate(z,grad,second)
            end if
            deallocate(ids,eta,w,mu,cov)
        end do
        ok=ieee_is_finite(llf)
        if (present(score)) ok=ok.and.all(ieee_is_finite(score))
        if (present(info)) ok=ok.and.all(ieee_is_finite(info))
    end subroutine conditional_evaluate

    subroutine conditional_predictions(y,x,off,gidx,active,group_sum,beta,model,pred,ok)
        integer, intent(in) :: y(:)                 !! response
        real(dp), intent(in) :: x(:,:)              !! predictors
        real(dp), intent(in) :: off(:)              !! offsets
        integer, intent(in) :: gidx(:)              !! group indices
        logical, intent(in) :: active(:)            !! informative groups
        integer, intent(in) :: group_sum(:)         !! group totals
        real(dp), intent(in) :: beta(:)             !! fitted coefficients
        character(len=*), intent(in) :: model       !! logit or poisson
        real(dp), intent(inout) :: pred(:)          !! conditional expected outcomes
        logical, intent(out) :: ok                  !! validity flag
        integer :: g,n,nloc,m,j,k
        integer, allocatable :: ids(:)
        real(dp), allocatable :: eta(:),w(:),f(:,:),b(:,:)
        real(dp) :: shift,den,num
        n=size(y)
        ok=.false.
        do g=1,size(active)
            if (.not. active(g)) cycle
            nloc=count(gidx==g)
            m=group_sum(g)
            allocate(ids(nloc),eta(nloc),w(nloc))
            ids=pack([(j,j=1,n)],gidx==g)
            do j=1,nloc
                eta(j)=dot_product(x(ids(j),:),beta)+off(ids(j))
            end do
            shift=maxval(eta)
            w=exp(eta-shift)
            if (model=='poisson') then
                den=sum(w)
                if (den<=tiny(den)) return
                do j=1,nloc
                    pred(ids(j))=real(m,dp)*w(j)/den
                end do
            else
                allocate(f(0:m,0:nloc),b(0:m,1:nloc+1))
                f=0.0_dp
                b=0.0_dp
                f(0,0)=1.0_dp
                b(0,nloc+1)=1.0_dp
                do j=1,nloc
                    f(:,j)=f(:,j-1)
                    do k=1,min(j,m)
                        f(k,j)=f(k,j)+w(j)*f(k-1,j-1)
                    end do
                end do
                do j=nloc,1,-1
                    b(:,j)=b(:,j+1)
                    do k=1,min(nloc-j+1,m)
                        b(k,j)=b(k,j)+w(j)*b(k-1,j+1)
                    end do
                end do
                den=f(m,nloc)
                if (den<=tiny(den)) return
                do j=1,nloc
                    num=0.0_dp
                    do k=0,m-1
                        num=num+f(k,j-1)*b(m-1-k,j+1)
                    end do
                    pred(ids(j))=w(j)*num/den
                end do
                deallocate(f,b)
            end if
            deallocate(ids,eta,w)
        end do
        ok=.true.
    end subroutine conditional_predictions

    subroutine conditional_solve(a,b,x,ok)
        real(dp), intent(in) :: a(:,:)           !! symmetric positive-definite information
        real(dp), intent(in) :: b(:)             !! right-hand side
        real(dp), intent(out) :: x(:)            !! solution
        logical, intent(out) :: ok               !! nonsingular success flag
        real(dp), allocatable :: mat(:,:),rhs(:), row(:)
        real(dp) :: fac,pivot
        integer :: n,i,k,ip
        n=size(b)
        allocate(mat(n,n),rhs(n),row(n))
        mat=a
        rhs=b
        ok=.false.
        do k=1,n
            ip=maxloc(abs(mat(k:n,k)),dim=1)+k-1
            pivot=abs(mat(ip,k))
            if (.not. ieee_is_finite(pivot) .or. pivot<1.0e-12_dp*max(1.0_dp,maxval(abs(a)))) return
            if (ip/=k) then
                row=mat(k,:)
                mat(k,:)=mat(ip,:)
                mat(ip,:)=row
                fac=rhs(k)
                rhs(k)=rhs(ip)
                rhs(ip)=fac
            end if
            do i=k+1,n
                fac=mat(i,k)/mat(k,k)
                mat(i,k:n)=mat(i,k:n)-fac*mat(k,k:n)
                rhs(i)=rhs(i)-fac*rhs(k)
            end do
        end do
        do i=n,1,-1
            x(i)=(rhs(i)-dot_product(mat(i,i+1:n),x(i+1:n)))/mat(i,i)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine conditional_solve

    subroutine conditional_inverse(a,inv,ok)
        real(dp), intent(in) :: a(:,:)           !! information matrix (p,p)
        real(dp), intent(out) :: inv(:,:)         !! inverse covariance matrix (p,p)
        logical, intent(out) :: ok               !! invertibility flag
        real(dp), allocatable :: e(:)
        integer :: i,p
        p=size(a,1)
        allocate(e(p))
        do i=1,p
            e=0.0_dp
            e(i)=1.0_dp
            call conditional_solve(a,e,inv(:,i),ok)
            if (.not. ok) return
        end do
        inv=0.5_dp*(inv+transpose(inv))
    end subroutine conditional_inverse
end module statsmodels_conditional
