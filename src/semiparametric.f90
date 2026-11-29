! SPDX-License-Identifier: MIT
! Continuous-predictor semiparametric regression inspired by statsmodels
! sandbox.nonparametric.kernel_extras (SemiLinear and SingleIndexModel).
module statsmodels_semiparametric
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_regression, only : ols, regression_results
    use statsmodels_kernel_regression, only : psd_pseudoinverse_solve
    use scifort_linalg_svd, only : svd
    use scifort_linalg, only : linalg_status_success
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: bad_score=huge(1.0_dp)/100.0_dp
    public :: semilinear_fit, partially_linear_fit, single_index_fit, single_index_cv
    public :: semilinear_results, single_index_results, semiparametric_prediction

    type :: semiparametric_prediction
        real(dp), allocatable :: mean(:), nonparametric(:), marginal_effects(:,:), linear_effects(:,:)
        integer :: status=1
        character(len=160) :: message='Not evaluated'
    end type

    type :: semilinear_results
        real(dp), allocatable :: params(:), bandwidth(:), fittedvalues(:), resid(:), nonparametric(:)
        real(dp), allocatable :: marginal_effects(:,:), cv_factors(:), cv_scores(:)
        type(regression_results) :: linear_fit
        real(dp) :: cv_score=0.0_dp
        logical :: leave_one_out=.true., local_linear=.true.
        integer :: status=1, nobs=0, evaluations=0
        character(len=160) :: message='Not fitted'
        real(dp), allocatable, private :: ztrain(:,:), partial_response(:)
    contains
        procedure :: predict => semilinear_predict
    end type

    type :: single_index_results
        real(dp), allocatable :: params(:), fittedvalues(:), resid(:), marginal_effects(:,:), index(:)
        real(dp) :: bandwidth=0.0_dp, cv_score=0.0_dp
        integer :: status=1, nobs=0, evaluations=0
        logical :: converged=.false., local_linear=.true., direction_estimated=.true.
        character(len=160) :: message='Not fitted'
        real(dp), allocatable, private :: xcenter(:), ytrain(:)
    contains
        procedure :: predict => single_index_predict
    end type

    interface partially_linear_fit
        module procedure semilinear_fit
    end interface
contains
    subroutine smooth_at(z,v,q,h,ll,skip,mu,grad,ok)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(in) :: q(:)
        real(dp), intent(in) :: h(:)
        logical, intent(in) :: ll
        integer, intent(in) :: skip
        real(dp), intent(out) :: mu(:)
        real(dp), intent(out) :: grad(:,:)
        logical, intent(out) :: ok
        real(dp) :: d(size(z,1),size(z,2)), w(size(z,1)), lw(size(z,1)), dm(size(z,2))
        real(dp) :: a(size(z,2),size(z,2)), rhs(size(z,2)), slope(size(z,2)), shift, sw
        integer :: i,j,k,m,st
        ok=.false.
        mu=0.0_dp
        grad=0.0_dp
        k=size(z,2)
        m=size(v,2)
        do j=1,k
            d(:,j)=(z(:,j)-q(j))/h(j)
        end do
        if (.not.all(ieee_is_finite(d))) return
        if (maxval(abs(d))>sqrt(huge(1.0_dp)/real(max(1,k),dp))/4.0_dp) return
        lw=-0.5_dp*sum(d*d,dim=2)
        if (skip>0) lw(skip)=-huge(1.0_dp)
        shift=maxval(lw)
        w=exp(lw-shift)
        if (skip>0) w(skip)=0.0_dp
        sw=sum(w)
        if (sw<=0.0_dp) return
        w=w/sw
        dm=matmul(w,d)
        mu=matmul(w,v)
        do j=1,k
            d(:,j)=d(:,j)-dm(j)
        end do
        if (ll) then
            do j=1,k
                do i=1,k
                    a(i,j)=sum(w*d(:,i)*d(:,j))
                end do
            end do
        end if
        do j=1,m
            rhs=matmul(w*(v(:,j)-mu(j)),d)
            slope=rhs
            if (ll) then
                slope=0.0_dp
                if (maxval(abs(a))>tiny(1.0_dp)) then
                    if (k==1) then
                        slope(1)=rhs(1)/a(1,1)
                    else
                        call psd_pseudoinverse_solve(a,rhs,slope,st)
                        if (st/=0) return
                    end if
                end if
                mu(j)=mu(j)-dot_product(dm,slope)
            end if
            grad(:,j)=slope/h
        end do
        ok=all(ieee_is_finite(mu)).and.all(ieee_is_finite(grad))
    end subroutine

    subroutine residualize(z,v,h,ll,loo,r,ok)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in) :: v(:,:)
        real(dp), intent(in) :: h(:)
        logical, intent(in) :: ll
        logical, intent(in) :: loo
        real(dp), intent(out) :: r(:,:)
        logical, intent(out) :: ok
        real(dp) :: mu(size(v,2)), grad(size(z,2),size(v,2))
        integer :: i
        do i=1,size(v,1)
            call smooth_at(z,v,z(i,:),h,ll,merge(i,0,loo),mu,grad,ok)
            if (.not.ok) return
            r(i,:)=v(i,:)-mu
        end do
    end subroutine

    logical function full_rank(a) result(ok)
        real(dp), intent(in) :: a(:,:)
        real(dp), allocatable :: u(:,:),s(:),vt(:,:), b(:,:), scale(:)
        integer :: st,j
        ok=.false.
        scale=maxval(abs(a),dim=1)
        if (any(scale<=0.0_dp)) return
        b=a
        do j=1,size(a,2)
            b(:,j)=a(:,j)/scale(j)
        end do
        allocate(u(size(a,1),size(a,2)),s(size(a,2)),vt(size(a,2),size(a,2)))
        call svd(b,u,s,vt,st)
        if (st/=linalg_status_success) return
        if (size(s)<size(a,2)) return
        ok=all(s>maxval(s)*epsilon(1.0_dp)*real(maxval(shape(a)),dp)*32.0_dp)
    end function

    logical function residual_rank(r,scale) result(ok)
        real(dp), intent(in) :: r(:,:)
        real(dp), intent(in) :: scale(:)
        real(dp) :: scaled(size(r,1),size(r,2))
        real(dp), allocatable :: u(:,:), s(:), vt(:,:)
        integer :: st,j
        ok=.false.
        do j=1,size(r,2)
            scaled(:,j)=r(:,j)/scale(j)
        end do
        allocate(u(size(r,1),size(r,2)),s(size(r,2)),vt(size(r,2),size(r,2)))
        call svd(scaled,u,s,vt,st)
        if (st/=linalg_status_success) return
        ok=minval(s)>1.0e-11_dp*max(1.0_dp,maxval(s))
    end function

    function semilinear_fit(y,x,z,bandwidth,local_linear,leave_one_out,cv_factors,cov_type) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        real(dp), intent(in), optional :: bandwidth(:)
        logical, intent(in), optional :: local_linear
        logical, intent(in), optional :: leave_one_out
        real(dp), intent(in), optional :: cv_factors(:)
        character(len=*), intent(in), optional :: cov_type
        type(semilinear_results) :: out
        type(regression_results) :: fit
        type(semiparametric_prediction) :: pred
        real(dp), allocatable :: v(:,:), r(:,:), h(:), h0(:), factors(:), scale(:)
        real(dp) :: score,best
        integer :: n,p,k,i,ibest
        logical :: ok
        n=size(y)
        p=size(x,2)
        k=size(z,2)
        out%nobs=n
        out%message='Invalid training dimensions or nonfinite data'
        if (n<=p+2.or.p<1.or.k<1.or.size(x,1)/=n.or.size(z,1)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(z))) return
        if (present(local_linear)) out%local_linear=local_linear
        if (present(leave_one_out)) out%leave_one_out=leave_one_out
        allocate(v(n,p+1),r(n,p+1),h(k),h0(k))
        ! Center all columns first, so intercepts cannot masquerade as identified slopes.
        v(:,1)=y-sum(y)/real(n,dp)
        do i=1,p
            v(:,i+1)=x(:,i)-sum(x(:,i))/real(n,dp)
        end do
        scale=maxval(abs(v(:,2:)),dim=1)
        out%message='Linear design contains an intercept or dependent columns'
        if (any(maxval(x,dim=1)==minval(x,dim=1))) return
        if (.not.full_rank(v(:,2:))) return
        if (present(bandwidth)) then
            out%message='Invalid bandwidth'
            if (size(bandwidth)/=k.or.present(cv_factors)) return
            h0=bandwidth
            factors=[1.0_dp]
        else
            do i=1,k
                h0(i)=1.06_dp*sqrt(sum((z(:,i)-sum(z(:,i))/real(n,dp))**2)/real(n,dp))* &
                    real(n,dp)**(-1.0_dp/real(k+4,dp))
            end do
            factors=[0.25_dp,0.4_dp,0.63_dp,1.0_dp,1.6_dp,2.5_dp,4.0_dp]
            if (present(cv_factors)) factors=cv_factors
        end if
        out%message='Bandwidths and candidate factors must be finite and positive'
        if (size(factors)==0.or..not.all(ieee_is_finite(factors)).or.any(factors<=0.0_dp)) return
        if (.not.all(ieee_is_finite(h0)).or.any(h0<=0.0_dp)) return
        out%cv_factors=factors
        allocate(out%cv_scores(size(factors)))
        out%cv_scores=ieee_value(0.0_dp,ieee_quiet_nan)
        best=bad_score
        ibest=0
        do i=1,size(factors)
            h=h0*factors(i)
            out%evaluations=out%evaluations+1
            if (.not.all(ieee_is_finite(h)).or.any(h<=0.0_dp)) cycle
            call residualize(z,v,h,out%local_linear,.true.,r,ok)
            if (.not.ok) cycle
            if (.not.residual_rank(r(:,2:),scale)) cycle
            fit=ols(r(:,1),r(:,2:))
            if (fit%status/=0.or.fit%rank/=p) cycle
            score=sum(fit%resid**2)/real(n,dp)
            if (.not.ieee_is_finite(score)) cycle
            out%cv_scores(i)=score
            if (score<best) then
                best=score
                ibest=i
            end if
        end do
        out%message='No identifiable residualized fit for the supplied bandwidth candidates'
        if (ibest==0) return
        out%bandwidth=h0*factors(ibest)
        call residualize(z,v,out%bandwidth,out%local_linear,out%leave_one_out,r,ok)
        if (.not.ok) return
        if (.not.residual_rank(r(:,2:),scale)) return
        if (present(cov_type)) then
            out%linear_fit=ols(r(:,1),r(:,2:),cov_type=cov_type,use_t=.false.)
        else
            out%linear_fit=ols(r(:,1),r(:,2:),cov_type='HC0',use_t=.false.)
        end if
        if (out%linear_fit%status/=0.or.out%linear_fit%rank/=p) then
            out%message=out%linear_fit%message
            return
        end if
        out%params=out%linear_fit%params
        out%cv_score=best
        out%ztrain=z
        out%partial_response=y-matmul(x,out%params)
        out%status=0
        pred=out%predict(x,z)
        if (pred%status/=0) then
            out%status=1
            out%message=pred%message
            return
        end if
        out%fittedvalues=pred%mean
        out%resid=y-pred%mean
        out%nonparametric=pred%nonparametric
        out%marginal_effects=pred%marginal_effects
        out%message='OK'
    end function

    function semilinear_predict(self,x,z) result(out)
        class(semilinear_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: z(:,:)
        type(semiparametric_prediction) :: out
        real(dp) :: mu(1), grad(size(z,2),1)
        integer :: i,n,k
        logical :: ok
        out%message='Invalid model or prediction data'
        if (self%status/=0) return
        n=size(z,1)
        k=size(z,2)
        if (size(x,1)/=n.or.size(x,2)/=size(self%params).or.k/=size(self%bandwidth)) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(z))) return
        allocate(out%nonparametric(n),out%mean(n),out%marginal_effects(n,k),out%linear_effects(n,size(x,2)))
        do i=1,n
            call smooth_at(self%ztrain,reshape(self%partial_response,[self%nobs,1]),z(i,:),self%bandwidth, &
                self%local_linear,0,mu,grad,ok)
            if (.not.ok) return
            out%nonparametric(i)=mu(1)
            out%mean(i)=dot_product(x(i,:),self%params)+mu(1)
            out%marginal_effects(i,:)=grad(:,1)
            out%linear_effects(i,:)=self%params
        end do
        if (.not.all(ieee_is_finite(out%mean))) return
        out%status=0
        out%message='OK'
    end function

    function single_index_cv(y,x,direction,bandwidth,local_linear) result(score)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: direction(:)
        real(dp), intent(in) :: bandwidth
        logical, intent(in), optional :: local_linear
        real(dp) :: score
        real(dp) :: r(size(y),1), t(size(y),1), norm
        logical :: ll,ok
        score=ieee_value(0.0_dp,ieee_quiet_nan)
        if (size(y)<3.or.size(x,1)/=size(y).or.size(x,2)/=size(direction).or.size(direction)==0) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(direction))) return
        norm=norm2(direction)
        if (norm<=0.0_dp.or..not.ieee_is_finite(norm).or.bandwidth<=0.0_dp.or..not.ieee_is_finite(bandwidth)) return
        ll=.true.
        if (present(local_linear)) ll=local_linear
        t(:,1)=matmul(x-spread(sum(x,dim=1)/real(size(y),dp),1,size(y)),direction/norm)
        call residualize(t,reshape(y-sum(y)/real(size(y),dp),[size(y),1]),[bandwidth],ll,.true.,r,ok)
        if (ok) score=sum(r(:,1)**2)/real(size(y),dp)
    end function

    function single_index_fit(y,x,direction,bandwidth,local_linear,estimate_direction,max_iter,tol,n_starts) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: direction(:)
        real(dp), intent(in), optional :: bandwidth
        logical, intent(in), optional :: local_linear
        logical, intent(in), optional :: estimate_direction
        integer, intent(in), optional :: max_iter
        real(dp), intent(in), optional :: tol
        integer, intent(in), optional :: n_starts
        type(single_index_results) :: out
        type(semiparametric_prediction) :: pred
        type(regression_results) :: lin
        real(dp), allocatable :: xc(:,:), a(:), best_a(:), trial(:), start(:), sd(:), scale(:), yc(:)
        real(dp) :: bh, logh, trial_h, step, score, trial_score, best, eps, rule, lo, hi, norm
        integer :: n,k,j,it,mi,ns,sgn,ib
        logical :: tune,est,improved,done,best_done
        n=size(y)
        k=size(x,2)
        out%nobs=n
        out%message='Invalid training dimensions or nonfinite data'
        if (n<=k+2.or.k<1.or.size(x,1)/=n) return
        if (.not.all(ieee_is_finite(x)).or..not.all(ieee_is_finite(y))) return
        if (present(local_linear)) out%local_linear=local_linear
        est=.not.present(direction)
        if (present(estimate_direction)) est=estimate_direction
        out%direction_estimated=est
        out%message='A fixed direction is required if estimate_direction is false'
        if (.not.est.and..not.present(direction)) return
        tune=.not.present(bandwidth)
        if (present(bandwidth)) then
            out%message='Invalid bandwidth'
            if (.not.ieee_is_finite(bandwidth).or.bandwidth<=0.0_dp) return
        end if
        mi=160
        eps=1.0e-4_dp
        ns=min(k+1,5)
        if (present(max_iter)) mi=max_iter
        if (present(tol)) eps=tol
        if (present(n_starts)) ns=n_starts
        out%message='Invalid optimization controls'
        if (mi<1.or.ns<1.or..not.ieee_is_finite(eps).or.eps<=0.0_dp.or.eps>=1.0_dp) return
        if (.not.est) ns=1
        allocate(a(k),best_a(k),trial(k),start(k),xc(n,k),sd(k),scale(k),yc(n))
        out%xcenter=sum(x,dim=1)/real(n,dp)
        xc=x-spread(out%xcenter,1,n)
        sd=sqrt(sum(xc**2,dim=1)/real(n,dp))
        out%message='Index design must have full centered column rank (no intercept)'
        if (any(sd<=0.0_dp).or..not.all(ieee_is_finite(sd))) return
        if (any(maxval(x,dim=1)==minval(x,dim=1))) return
        if (.not.full_rank(xc)) return
        do j=1,k
            xc(:,j)=xc(:,j)/sd(j)
        end do
        yc=y-sum(y)/real(n,dp)
        out%message='A constant response does not identify an index direction'
        if (est.and.maxval(y)==minval(y)) return
        if (present(direction)) then
            out%message='Invalid initial direction'
            if (size(direction)/=k.or..not.all(ieee_is_finite(direction))) return
            if (norm2(direction)<=0.0_dp.or..not.ieee_is_finite(norm2(direction))) return
            start=(direction/norm2(direction))*sd
        else
            lin=ols(yc,xc)
            if (lin%status/=0) return
            start=lin%params
        end if
        if (norm2(start)<=tiny(1.0_dp)) then
            start=0.0_dp
            start(1)=1.0_dp
        end if
        start=start/norm2(start)
        rule=1.06_dp*real(n,dp)**(-0.2_dp)
        lo=log(0.05_dp*rule)
        hi=log(8.0_dp*rule)
        best=bad_score
        best_done=.false.
        do ib=1,ns
            a=start
            if (ib>1) then
                a=0.0_dp
                a(mod(ib-2,k)+1)=1.0_dp
            end if
            logh=log(rule)
            score=evaluate(a,logh)
            step=0.5_dp
            done=.not.est.and..not.tune
            do it=1,mi
                if (done) exit
                improved=.false.
                ! Pattern search on the unit sphere in standardized coordinates.
                if (est.and.k>1) then
                    do j=1,k
                        do sgn=-1,1,2
                            trial=a
                            trial(j)=trial(j)+real(sgn,dp)*step
                            norm=norm2(trial)
                            if (norm<=tiny(1.0_dp)) cycle
                            trial=trial/norm
                            trial_score=evaluate(trial,logh)
                            if (trial_score<score-1.0e-14_dp*max(abs(score),tiny(1.0_dp))) then
                                a=trial
                                score=trial_score
                                improved=.true.
                            end if
                        end do
                    end do
                end if
                if (tune) then
                    do sgn=-1,1,2
                        trial_h=max(lo,min(hi,logh+real(sgn,dp)*step))
                        if (trial_h==logh) cycle
                        trial_score=evaluate(a,trial_h)
                        if (trial_score<score-1.0e-14_dp*max(abs(score),tiny(1.0_dp))) then
                            score=trial_score
                            logh=trial_h
                            improved=.true.
                        end if
                    end do
                end if
                if (.not.improved) step=step/2.0_dp
                if (step<eps) done=.true.
            end do
            if (score<best) then
                best=score
                best_a=a
                bh=logh
                best_done=done
            end if
        end do
        out%message='No valid index fit found'
        if (best>=bad_score) return
        scale=best_a/sd
        norm=norm2(scale)
        out%params=scale/norm
        j=maxloc(abs(out%params),dim=1)
        if (out%params(j)<0.0_dp) out%params=-out%params
        out%index=matmul(x-spread(out%xcenter,1,n),out%params)
        if (tune) then
            out%bandwidth=exp(bh)*norm2(matmul(xc,best_a))/sqrt(real(n,dp))/norm
        else
            out%bandwidth=bandwidth
        end if
        out%cv_score=best
        out%converged=best_done
        out%ytrain=y
        out%status=0
        pred=out%predict(x)
        if (pred%status/=0) then
            out%status=1
            out%message=pred%message
            return
        end if
        out%fittedvalues=pred%mean
        out%marginal_effects=pred%marginal_effects
        out%resid=y-pred%mean
        out%message='OK'
        if (.not.best_done) out%message='Best local solution returned; iteration budget exhausted'
    contains
        function evaluate(b,lh) result(f)
            real(dp), intent(in) :: b(:)
            real(dp), intent(in) :: lh
            real(dp) :: f,t(n,1),r(n,1),hh
            logical :: valid
            out%evaluations=out%evaluations+1
            t(:,1)=matmul(xc,b)
            if (tune) then
                hh=exp(lh)*norm2(t(:,1))/sqrt(real(n,dp))
            else
                hh=bandwidth*norm2(b/sd)
            end if
            f=bad_score
            if (hh<=0.0_dp.or..not.ieee_is_finite(hh)) return
            call residualize(t,reshape(yc,[n,1]),[hh],out%local_linear,.true.,r,valid)
            if (valid) then
                f=sum(r(:,1)**2)/real(n,dp)
                if (.not.ieee_is_finite(f)) f=bad_score
            end if
        end function
    end function

    function single_index_predict(self,x) result(out)
        class(single_index_results), intent(in) :: self
        real(dp), intent(in) :: x(:,:)
        type(semiparametric_prediction) :: out
        real(dp) :: mu(1),grad(1,1),q(1)
        integer :: i,n,k
        logical :: ok
        out%message='Invalid model or prediction data'
        if (self%status/=0) return
        n=size(x,1)
        k=size(x,2)
        if (k/=size(self%params).or..not.all(ieee_is_finite(x))) return
        allocate(out%mean(n),out%nonparametric(n),out%marginal_effects(n,k))
        do i=1,n
            q(1)=dot_product(x(i,:)-self%xcenter,self%params)
            call smooth_at(reshape(self%index,[self%nobs,1]),reshape(self%ytrain,[self%nobs,1]), &
                q,[self%bandwidth],self%local_linear,0,mu,grad,ok)
            if (.not.ok) return
            out%mean(i)=mu(1)
            out%nonparametric(i)=mu(1)
            out%marginal_effects(i,:)=grad(1,1)*self%params
        end do
        out%status=0
        out%message='OK'
    end function
end module statsmodels_semiparametric
