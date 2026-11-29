! SPDX-License-Identifier: MIT
! Exact conditional multinomial logit, conditioning on category totals within groups.
! Dynamic programming avoids enumerating the factorial number of permutations.
module statsmodels_conditional_mnlogit
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_conditional_enet, only: conditional_enet_result, fit_conditional_enet
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: absent_log=-huge(1.0_dp)
    integer, parameter :: max_states=100000
    public :: conditional_mnlogit_fit, conditional_mnlogit_results, conditional_mnlogit_fit_regularized

    type :: conditional_mnlogit_results
        real(dp), allocatable :: params(:,:)       !! slopes (n_predictors,n_categories-1); category 0 is reference
        real(dp), allocatable :: cov_params(:,:)   !! full coefficient covariance in category-major ordering
        real(dp), allocatable :: bse(:,:)          !! coefficient standard errors (n_predictors,n_categories-1)
        real(dp), allocatable :: zvalues(:,:)      !! asymptotic normal statistics
        real(dp), allocatable :: pvalues(:,:)      !! asymptotic two-sided p-values
        real(dp), allocatable :: fitted_probabilities(:,:) !! conditional category probabilities (n,n_categories)
        real(dp) :: llf=0.0_dp                     !! log likelihood, statsmodels permutation convention
        real(dp) :: score_norm=0.0_dp              !! largest score component
        integer :: nobs=0                         !! input observations
        integer :: nobs_used=0                    !! observations in informative groups
        integer :: n_groups=0                     !! input group count
        integer :: n_groups_used=0                !! groups containing at least two categories
        integer :: n_categories=0                 !! outcome categories (0,...,n_categories-1)
        integer :: iterations=0                   !! optimizer iterations
        integer :: status=1                       !! 0 success, 1 invalid input, 2 numerical failure
        logical :: converged=.false.              !! whether Newton optimizer converged
        character(len=160) :: message='Not estimated'
        type(conditional_enet_result) :: regularization
    end type conditional_mnlogit_results
contains
    function conditional_mnlogit_fit(y,x,groups,max_iter,tol) result(res)
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        type(conditional_mnlogit_results) :: res
        res=mnlogit_fit_impl(y,x,groups,max_iter,tol,.false.)
    end function conditional_mnlogit_fit

    function conditional_mnlogit_fit_regularized(y,x,groups,alpha,l1_wt,alpha_vector, &
                                                 start_params,refit,max_iter,max_cd_iter,tol) result(res)
        integer, intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        integer, intent(in) :: groups(:)
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_cd_iter
        type(conditional_mnlogit_results) :: res
        res=mnlogit_fit_impl(y,x,groups,max_iter,tol,.true., &
                             alpha,l1_wt,alpha_vector,start_params,refit,max_cd_iter)
    end function conditional_mnlogit_fit_regularized

    function mnlogit_fit_impl(y,x,groups,max_iter,tol,regularized, &
                             alpha,l1_wt,alpha_vector,start_params,refit,max_cd_iter) result(res)
        integer, intent(in) :: y(:)                 !! category outcome labels 0,1,...,K-1
        real(dp), intent(in) :: x(:,:)              !! predictors (n,p), WITHOUT intercept
        integer, intent(in) :: groups(:)            !! group identifiers (n), arbitrary integer values
        integer, intent(in), optional :: max_iter   !! maximum Newton iterations, default 100
        real(dp), intent(in), optional :: tol        !! score tolerance, default 1e-9
        logical, intent(in) :: regularized
        real(dp), intent(in), optional :: alpha
        real(dp), intent(in), optional :: l1_wt
        real(dp), intent(in), optional :: alpha_vector(:)
        real(dp), intent(in), optional :: start_params(:)
        logical, intent(in), optional :: refit
        integer, intent(in), optional :: max_cd_iter
        type(conditional_mnlogit_results) :: res
        integer :: n,p,k,d,ng,i,j,g,it,maxit,accept
        integer, allocatable :: labels(:),gidx(:),group_sizes(:),group_min(:),group_max(:),ids(:),counts(:)
        real(dp), allocatable :: theta(:),candidate(:),score(:),info(:,:),step(:),cov(:,:)
        real(dp), allocatable :: bse(:,:)
        real(dp) :: ll,llnew,tolerance,rate,step_max
        logical :: ok
        n=size(y)
        p=size(x,2)
        res%nobs=n
        if (n<3 .or. p<1 .or. size(x,1)/=n .or. size(groups)/=n .or. any(y<0)) then
            res%message='Require nonnegative categories y(n), predictors x(n,p), groups(n), p>=1'
            return
        end if
        if (.not.all(ieee_is_finite(x))) then
            res%message='Nonfinite conditional multinomial predictors'
            return
        end if
        k=maxval(y)+1
        res%n_categories=k
        if (k<2 .or. k>12 .or. any([(count(y==i)==0,i=0,k-1)])) then
            res%message='Outcome labels must include every integer category 0,...,K-1'
            return
        end if
        d=p*(k-1)
        if (.not.regularized .and. n<=d) then
            res%message='Insufficient observations for multinomial coefficients'
            return
        end if
        maxit=100
        if (present(max_iter)) maxit=max_iter
        tolerance=1.0e-9_dp
        if (present(tol)) tolerance=tol
        if (maxit<1 .or. .not.ieee_is_finite(tolerance) .or. tolerance<=0.0_dp) then
            res%message='Invalid Newton optimization settings'
            return
        end if
        allocate(labels(n),gidx(n),group_sizes(n),group_min(n),group_max(n))
        ng=0
        group_sizes=0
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
            gidx(i)=g
            group_sizes(g)=group_sizes(g)+1
            group_min(g)=min(group_min(g),y(i))
            group_max(g)=max(group_max(g),y(i))
        end do
        res%n_groups=ng
        do g=1,ng
            if (group_min(g)==group_max(g)) cycle
            res%n_groups_used=res%n_groups_used+1
            res%nobs_used=res%nobs_used+group_sizes(g)
        end do
        if (res%n_groups_used<1 .or. &
            (.not.regularized .and. (res%nobs_used<=d .or. res%n_groups_used<2))) then
            res%message='Insufficient informative groups for conditional multinomial fit'
            return
        end if
        allocate(theta(d),candidate(d),score(d),info(d,d),step(d),cov(d,d))
        theta=0.0_dp
        if (regularized) then
            res%regularization=fit_conditional_enet(evaluate_regularized,d,res%nobs_used,alpha,l1_wt, &
                alpha_vector,start_params,refit,max_iter,max_cd_iter,tol)
            res%status=res%regularization%status
            res%message=res%regularization%message
            res%converged=res%regularization%converged
            res%iterations=res%regularization%iterations
            if (.not.allocated(res%regularization%params)) return
            theta=res%regularization%params
            res%params=reshape(theta,[p,k-1])
            res%llf=res%regularization%llf
            res%score_norm=res%regularization%score_norm
            if (res%regularization%refitted) then
                res%cov_params=res%regularization%cov_params
                allocate(res%bse(p,k-1),res%zvalues(p,k-1),res%pvalues(p,k-1))
                res%bse=reshape(sqrt(max(0.0_dp,[(res%cov_params(i,i),i=1,d)])),[p,k-1])
                res%zvalues=ieee_value(0.0_dp,ieee_quiet_nan)
                res%pvalues=res%zvalues
                do j=1,k-1
                    do i=1,p
                        if (res%bse(i,j)<=0.0_dp) cycle
                        res%zvalues(i,j)=res%params(i,j)/res%bse(i,j)
                        res%pvalues(i,j)=erfc(abs(res%zvalues(i,j))/sqrt(2.0_dp))
                    end do
                end do
            end if
            call predict_all(ok)
            if (.not.ok) then
                res%status=3
                res%message='Conditional multinomial prediction failed'
            end if
            return
        end if
        do it=1,maxit
            call evaluate_all(theta,ll,score,info,ok)
            if (.not.ok) then
                res%message='Conditional multinomial DP overflow or excessive state dimension'
                res%status=2
                return
            end if
            res%score_norm=maxval(abs(score))
            if (res%score_norm<=tolerance*real(res%nobs_used,dp)) then
                res%converged=.true.
                exit
            end if
            call spd_solve(info,score,step,ok)
            if (.not.ok) then
                res%message='Conditional multinomial information singular'
                res%status=2
                return
            end if
            rate=1.0_dp
            accept=0
            do j=1,40
                candidate=theta+rate*step
                call evaluate_all(candidate,llnew,ok=ok)
                if (ok) then
                    if (llnew>=ll-1.0e-12_dp*max(1.0_dp,abs(ll))) then
                        accept=1
                        exit
                    end if
                end if
                rate=rate*0.5_dp
            end do
            if (accept==0) then
                res%message='Conditional multinomial Newton line search failed'
                res%status=2
                return
            end if
            theta=candidate
            res%iterations=it
            step_max=maxval(abs(rate*step))
            if (step_max<=tolerance*(1.0_dp+maxval(abs(theta)))) then
                res%converged=.true.
                exit
            end if
        end do
        call evaluate_all(theta,ll,score,info,ok)
        if (.not.ok) then
            res%status=2
            res%message='Final multinomial likelihood evaluation failed'
            return
        end if
        if (maxval(abs(score))>1.0e-5_dp*real(res%nobs_used,dp)) then
            res%status=2
            res%message='Conditional multinomial optimizer did not converge'
            return
        end if
        res%converged=.true.
        call spd_inverse(info,cov,ok)
        if (.not.ok) then
            res%status=2
            res%message='Singular final multinomial information'
            return
        end if
        res%params=reshape(theta,[p,k-1])
        res%cov_params=cov
        allocate(bse(p,k-1),res%zvalues(p,k-1),res%pvalues(p,k-1))
        do j=1,k-1
            do i=1,p
                bse(i,j)=sqrt(max(0.0_dp,cov((j-1)*p+i,(j-1)*p+i)))
            end do
        end do
        res%bse=bse
        res%zvalues=0.0_dp
        res%pvalues=1.0_dp
        where (bse>0.0_dp) res%zvalues=res%params/max(bse,tiny(1.0_dp))
        res%pvalues=erfc(abs(res%zvalues)/sqrt(2.0_dp))
        res%llf=ll
        res%score_norm=maxval(abs(score))
        call predict_all(ok)
        if (.not.ok) then
            res%status=2
            res%message='Conditional multinomial prediction failed'
            return
        end if
        res%status=0
        res%message='Converged'
    contains
        subroutine predict_all(valid)
            logical, intent(out) :: valid
            integer :: h,m,jcat
            allocate(res%fitted_probabilities(n,k))
            res%fitted_probabilities=ieee_value(0.0_dp,ieee_quiet_nan)
            valid=.false.
            do h=1,ng
                if (group_min(h)==group_max(h)) cycle
                ids=pack([(m,m=1,n)],gidx==h)
                counts=[(count(y(ids)==jcat),jcat=0,k-1)]
                call mn_group_prob(x,ids,counts,theta,res%fitted_probabilities,valid)
                if (.not.valid) return
            end do
            valid=.true.
        end subroutine predict_all
        subroutine evaluate_regularized(b,ll,s,h,valid)
            real(dp), intent(in) :: b(:)
            real(dp), intent(out) :: ll
            real(dp), intent(out) :: s(:)
            real(dp), intent(out) :: h(:,:)
            logical, intent(out) :: valid
            call evaluate_all(b,ll,s,h,valid)
        end subroutine evaluate_regularized
        subroutine evaluate_all(beta,llout,sout,iout,ok)
            real(dp), intent(in) :: beta(:)           !! flattened model coefficients
            real(dp), intent(out) :: llout             !! group conditional log likelihood
            real(dp), intent(out), optional :: sout(:) !! log-likelihood score
            real(dp), intent(out), optional :: iout(:,:) !! observed information
            logical, intent(out) :: ok                  !! valid likelihood evaluation
            real(dp) :: llg,sg(d),hg(d,d)
            integer :: h,m
            llout=0.0_dp
            if (present(sout)) sout=0.0_dp
            if (present(iout)) iout=0.0_dp
            ok=.false.
            do h=1,ng
                if (group_min(h)==group_max(h)) then
                    ! statsmodels 0.14.6 retains the duplicate-permutation constant
                    ! for homogeneous groups even though they carry no information.
                    llout=llout-log_gamma(real(group_sizes(h)+1,dp))
                    cycle
                end if
                ids=pack([(m,m=1,n)],gidx==h)
                counts=[(count(y(ids)==j),j=0,k-1)]
                call mn_group_evaluate(y,x,ids,counts,beta,llg,sg,hg,ok)
                if (.not.ok) return
                llout=llout+llg
                if (present(sout)) sout=sout+sg
                if (present(iout)) iout=iout+hg
            end do
            ok=ieee_is_finite(llout)
        end subroutine evaluate_all
    end function mnlogit_fit_impl

    subroutine mn_group_evaluate(y,x,ids,counts,beta,ll,score,info,ok)
        integer, intent(in) :: y(:)             !! all outcomes
        real(dp), intent(in) :: x(:,:)          !! all predictors
        integer, intent(in) :: ids(:)           !! row indices for one group
        integer, intent(in) :: counts(:)        !! observed category totals 0,...,K-1
        real(dp), intent(in) :: beta(:)         !! model coefficients, category-major
        real(dp), intent(out) :: ll             !! conditional group log likelihood
        real(dp), intent(out) :: score(:)       !! analytic score
        real(dp), intent(out) :: info(:,:)      !! covariance of sufficient statistics
        logical, intent(out) :: ok             !! DP success
        integer :: n,p,k,d,ns,t,s,j,a,b,pred
        integer, allocatable :: stride(:),digit(:,:),tot(:)
        real(dp), allocatable :: prev(:),cur(:),gp(:,:),gc(:,:),hp(:,:,:),hc(:,:,:)
        real(dp), allocatable :: eta(:,:),obs(:),vec(:),term(:)
        real(dp) :: value,weight
        n=size(ids)
        p=size(x,2)
        k=size(counts)
        d=size(beta)
        ll=0.0_dp
        ok=.false.
        call mn_state_geometry(counts,stride,digit,tot,ns,ok)
        if (.not.ok) return
        allocate(prev(ns),cur(ns),gp(d,ns),gc(d,ns),hp(d,d,ns),hc(d,d,ns), &
            eta(n,k),obs(d),vec(d),term(d))
        eta=0.0_dp
        do t=1,n
            do j=1,k-1
                eta(t,j+1)=dot_product(x(ids(t),:),beta((j-1)*p+1:j*p))
            end do
        end do
        prev=absent_log
        prev(1)=0.0_dp
        gp=0.0_dp
        hp=0.0_dp
        do t=1,n
            cur=absent_log
            gc=0.0_dp
            hc=0.0_dp
            do s=1,ns
                do j=0,k-1
                    pred=s
                    if (j>0) then
                        if (digit(j,s)==0) cycle
                        pred=s-stride(j)
                    end if
                    if (prev(pred)==absent_log) cycle
                    value=prev(pred)+eta(t,j+1)
                    cur(s)=logadd(cur(s),value)
                end do
                if (cur(s)==absent_log) cycle
                do j=0,k-1
                    pred=s
                    if (j>0) then
                        if (digit(j,s)==0) cycle
                        pred=s-stride(j)
                    end if
                    if (prev(pred)==absent_log) cycle
                    weight=exp(prev(pred)+eta(t,j+1)-cur(s))
                    vec=0.0_dp
                    if (j>0) vec((j-1)*p+1:j*p)=x(ids(t),:)
                    term=gp(:,pred)+vec
                    gc(:,s)=gc(:,s)+weight*term
                    do a=1,d
                        do b=1,d
                            hc(a,b,s)=hc(a,b,s)+weight*(hp(a,b,pred) + &
                                gp(a,pred)*vec(b)+vec(a)*gp(b,pred)+vec(a)*vec(b))
                        end do
                    end do
                end do
            end do
            prev=cur
            gp=gc
            hp=hc
        end do
        if (prev(ns)==absent_log) then
            ok=.false.
            return
        end if
        obs=0.0_dp
        do t=1,n
            j=y(ids(t))
            if (j==0) cycle
            obs((j-1)*p+1:j*p)=obs((j-1)*p+1:j*p)+x(ids(t),:)
        end do
        ll=dot_product(obs,beta)-prev(ns)
        ! statsmodels enumerates permutations INCLUDING duplicate category labels.
        ! Each unique assignment therefore has multiplicity product_k(count_k!).
        do j=1,k
            ll=ll-log_gamma(real(counts(j)+1,dp))
        end do
        score=obs-gp(:,ns)
        do a=1,d
            do b=1,d
                info(a,b)=hp(a,b,ns)-gp(a,ns)*gp(b,ns)
            end do
        end do
        info=0.5_dp*(info+transpose(info))
        ok=ieee_is_finite(ll).and.all(ieee_is_finite(score)).and.all(ieee_is_finite(info))
    end subroutine mn_group_evaluate

    subroutine mn_state_geometry(counts,stride,digit,tot,ns,ok)
        integer, intent(in) :: counts(:)       !! category totals, first baseline
        integer, allocatable, intent(out) :: stride(:) !! offsets for nonbaseline dimensions
        integer, allocatable, intent(out) :: digit(:,:) !! category count for each state
        integer, allocatable, intent(out) :: tot(:) !! nonbaseline count total per state
        integer, intent(out) :: ns               !! total DP states
        logical, intent(out) :: ok               !! legal state dimensions
        integer :: k,j,s
        k=size(counts)
        ns=1
        ok=.false.
        if (any(counts<0)) return
        allocate(stride(k-1))
        do j=1,k-1
            stride(j)=ns
            if (ns>max_states/(counts(j+1)+1)) return
            ns=ns*(counts(j+1)+1)
        end do
        allocate(digit(k-1,ns),tot(ns))
        do s=1,ns
            do j=1,k-1
                digit(j,s)=mod((s-1)/stride(j),counts(j+1)+1)
            end do
            tot(s)=sum(digit(:,s))
        end do
        ok=.true.
    end subroutine mn_state_geometry

    pure function logadd(x,y) result(z)
        real(dp), intent(in) :: x,y         !! log weights
        real(dp) :: z                      !! log of sum of weights
        if (x==absent_log) then
            z=y
        else if (y==absent_log) then
            z=x
        else
            z=max(x,y)+log(1.0_dp+exp(-abs(x-y)))
        end if
    end function logadd

    function mn_log_normalizer(x,ids,counts,beta,skip_i) result(ll)
        real(dp), intent(in) :: x(:,:)           !! all predictors
        integer, intent(in) :: ids(:)            !! group observation indices
        integer, intent(in) :: counts(:)         !! target category totals
        real(dp), intent(in) :: beta(:)          !! fitted coefficient vector
        integer, intent(in) :: skip_i            !! observation index to exclude (0 means none)
        real(dp) :: ll
        real(dp), allocatable :: prev(:),cur(:)
        integer, allocatable :: stride(:),digit(:,:),tot(:)
        integer :: ns,s,j,p,t,pred,used
        logical :: ok
        real(dp) :: eta
        ll=absent_log
        call mn_state_geometry(counts,stride,digit,tot,ns,ok)
        if (.not.ok) return
        p=size(x,2)
        allocate(prev(ns),cur(ns))
        prev=absent_log
        prev(1)=0.0_dp
        used=0
        do t=1,size(ids)
            if (ids(t)==skip_i) cycle
            used=used+1
            cur=absent_log
            do s=1,ns
                do j=0,size(counts)-1
                    pred=s
                    if (j>0) then
                        if (digit(j,s)==0) cycle
                        pred=s-stride(j)
                    end if
                    if (prev(pred)==absent_log) cycle
                    eta=0.0_dp
                    if (j>0) eta=dot_product(x(ids(t),:),beta((j-1)*p+1:j*p))
                    cur(s)=logadd(cur(s),prev(pred)+eta)
                end do
            end do
            prev=cur
        end do
        if (sum(counts)/=used) return
        ll=prev(ns)
    end function mn_log_normalizer

    subroutine mn_group_prob(x,ids,counts,beta,prob,ok)
        real(dp), intent(in) :: x(:,:)             !! full predictors
        integer, intent(in) :: ids(:)              !! group row indices
        integer, intent(in) :: counts(:)           !! observed category counts
        real(dp), intent(in) :: beta(:)            !! fitted coefficient vector
        real(dp), intent(inout) :: prob(:,:)       !! output category probabilities
        logical, intent(out) :: ok                 !! valid prediction calculation
        real(dp) :: z,zout,eta,v
        real(dp), allocatable :: vals(:)
        integer, allocatable :: target(:)
        integer :: t,j,p,k
        k=size(counts)
        p=size(x,2)
        ok=.false.
        z=mn_log_normalizer(x,ids,counts,beta,0)
        if (z==absent_log) return
        allocate(target(k),vals(k))
        do t=1,size(ids)
            vals=0.0_dp
            do j=0,k-1
                if (counts(j+1)==0) cycle
                target=counts
                target(j+1)=target(j+1)-1
                zout=mn_log_normalizer(x,ids,target,beta,ids(t))
                if (zout==absent_log) return
                eta=0.0_dp
                if (j>0) eta=dot_product(x(ids(t),:),beta((j-1)*p+1:j*p))
                vals(j+1)=exp(eta+zout-z)
            end do
            v=sum(vals)
            if (.not.ieee_is_finite(v) .or. v<=0.0_dp) return
            prob(ids(t),:)=vals/v
        end do
        ok=.true.
    end subroutine mn_group_prob

    subroutine spd_solve(a,b,x,ok)
        real(dp), intent(in) :: a(:,:)         !! positive-definite information
        real(dp), intent(in) :: b(:)           !! right-hand side
        real(dp), intent(out) :: x(:)          !! linear solution
        logical, intent(out) :: ok             !! positive definite and nonsingular
        real(dp), allocatable :: l(:,:),z(:)
        real(dp) :: s,scale
        integer :: n,i,j,k
        n=size(b)
        allocate(l(n,n),z(n))
        l=0.0_dp
        scale=max(1.0_dp,maxval(abs(a)))
        ok=.false.
        do i=1,n
            do j=1,i
                s=a(i,j)
                do k=1,j-1
                    s=s-l(i,k)*l(j,k)
                end do
                if (i==j) then
                    if (.not.ieee_is_finite(s) .or. s<=1.0e-12_dp*scale) return
                    l(i,i)=sqrt(s)
                else
                    l(i,j)=s/l(j,j)
                end if
            end do
        end do
        do i=1,n
            s=b(i)
            do j=1,i-1
                s=s-l(i,j)*z(j)
            end do
            z(i)=s/l(i,i)
        end do
        do i=n,1,-1
            s=z(i)
            do j=i+1,n
                s=s-l(j,i)*x(j)
            end do
            x(i)=s/l(i,i)
        end do
        ok=all(ieee_is_finite(x))
    end subroutine spd_solve

    subroutine spd_inverse(a,ainv,ok)
        real(dp), intent(in) :: a(:,:)         !! symmetric positive-definite matrix
        real(dp), intent(out) :: ainv(:,:)     !! inverse matrix
        logical, intent(out) :: ok             !! positive-definiteness flag
        real(dp), allocatable :: e(:)
        integer :: n,i
        n=size(a,1)
        allocate(e(n))
        do i=1,n
            e=0.0_dp
            e(i)=1.0_dp
            call spd_solve(a,e,ainv(:,i),ok)
            if (.not.ok) return
        end do
        ainv=0.5_dp*(ainv+transpose(ainv))
    end subroutine spd_inverse
end module statsmodels_conditional_mnlogit
