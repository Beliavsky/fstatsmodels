! SPDX-License-Identifier: MIT
! Kernel functional-form test inspired by statsmodels.sandbox.nonparametric.kernel_extras.TestFForm.
! Symmetric full-sample category counts, log-domain product kernels, Mammen wild bootstrap.
module statsmodels_functional_form
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use scifort_math, only : quiet_nan, negative_infinity, log1p_safe
    use statsmodels_kernel, only : count_levels, valid_var_type, valid_categories, valid_bandwidths
    use statsmodels_regression, only : ols, regression_results
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: logroot2pi=0.91893853320467274178_dp
    real(dp), parameter :: root5=sqrt(5.0_dp), mammen_low=(1.0_dp-root5)/2.0_dp, &
        mammen_high=(1.0_dp+root5)/2.0_dp, mammen_prob=mammen_high/root5
    integer, parameter, public :: fform_success=0, fform_invalid=1, fform_degenerate=2, &
        fform_fit_failed=3, fform_budget=4
    public :: test_fform, fform_statistic, fform_results, fform_estimator_callback, fform_predict_callback

    type :: fform_results
        integer :: status=fform_invalid, nobs=0, nrep=0, exceedances=0, failed_replication=0
        real(dp) :: statistic=0.0_dp, pvalue=0.0_dp, asymptotic_pvalue=0.0_dp, mc_se=0.0_dp
        real(dp) :: bandwidth_score=0.0_dp
        real(dp), allocatable :: bandwidth(:), cv_factors(:), cv_scores(:), bootstrap_statistics(:)
        real(dp), allocatable :: params(:), fittedvalues(:), resid(:)
        character(len=24) :: bandwidth_method='not selected', pvalue_method='unavailable'
        character(len=180) :: message='Not evaluated'
    end type

    abstract interface
        subroutine fform_estimator_callback(y,x,params,status)
            import dp
            real(dp), intent(in) :: y(:)
            real(dp), intent(in) :: x(:,:)
            real(dp), allocatable, intent(out) :: params(:)
            integer, intent(out) :: status
        end subroutine
        subroutine fform_predict_callback(x,params,fitted,status)
            import dp
            real(dp), intent(in) :: x(:,:)
            real(dp), intent(in) :: params(:)
            real(dp), intent(out) :: fitted(:)
            integer, intent(out) :: status
        end subroutine
    end interface
contains
    function log_kernel(x,z,h,codes,levels) result(lw)
        real(dp), intent(in) :: x(:)
        real(dp), intent(in) :: z(:)
        real(dp), intent(in) :: h(:)
        character(len=*), intent(in) :: codes
        integer, intent(in) :: levels(:)
        real(dp) :: lw,d,v
        integer :: j
        lw=0.0_dp
        do j=1,size(h)
            select case(codes(j:j))
            case('c')
                d=(x(j)-z(j))/h(j)
                if (.not.ieee_is_finite(d)) d=x(j)/h(j)-z(j)/h(j)
                if (.not.ieee_is_finite(d)) then
                    lw=negative_infinity(0.0_dp); return
                end if
                if (abs(d)>sqrt(huge(1.0_dp)/real(size(h),dp))) then
                    lw=negative_infinity(0.0_dp); return
                end if
                v=-0.5_dp*d*d-log(h(j))-logroot2pi
            case('u','o')
                if (x(j)==z(j)) then
                    v=log1p_safe(-h(j))
                else if (h(j)==0.0_dp) then
                    lw=negative_infinity(0.0_dp); return
                else if (codes(j:j)=='u') then
                    v=log(h(j))-log(real(levels(j)-1,dp))
                else
                    d=abs(x(j)-z(j))
                    v=log1p_safe(-h(j))-log(2.0_dp)+d*log(h(j))
                end if
            end select
            lw=lw+v
        end do
    end function

    subroutine fill_pairs(x,h,codes,levels,w)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: h(:)
        character(len=*), intent(in) :: codes
        integer, intent(in) :: levels(:)
        real(dp), intent(out) :: w(:)
        integer :: i,j,t
        t=0
        do i=2,size(x,1)
            do j=1,i-1
                t=t+1
                w(t)=log_kernel(x(i,:),x(j,:),h,codes,levels)
            end do
        end do
    end subroutine

    ! Stable leave-one-out log density with fixed full-sample category counts.
    function cv_loss(w,n) result(loss)
        real(dp), intent(in) :: w(:)
        integer, intent(in) :: n
        real(dp) :: loss,top(n),s(n),v
        integer :: i,j,t
        top=negative_infinity(0.0_dp)
        t=0
        do i=2,n
            do j=1,i-1
                t=t+1
                top(i)=max(top(i),w(t)); top(j)=max(top(j),w(t))
            end do
        end do
        loss=huge(1.0_dp)
        if (.not.all(ieee_is_finite(top))) return
        s=0.0_dp
        t=0
        do i=2,n
            do j=1,i-1
                t=t+1
                if (.not.ieee_is_finite(w(t))) cycle
                v=w(t)
                s(i)=s(i)+exp(v-top(i)); s(j)=s(j)+exp(v-top(j))
            end do
        end do
        loss=-sum((top+log(s)-log(real(n-1,dp)))/real(n,dp))
        if (.not.ieee_is_finite(loss)) loss=huge(1.0_dp)
    end function

    subroutine prepare(x,bw,var_type,bw_method,cv_factors,max_pairs,out,w)
        real(dp), intent(in) :: x(:,:)
        real(dp), optional, intent(in) :: bw(:)
        character(len=*), optional, intent(in) :: var_type
        character(len=*), optional, intent(in) :: bw_method
        real(dp), optional, intent(in) :: cv_factors(:)
        integer, optional, intent(in) :: max_pairs
        type(fform_results), intent(inout) :: out
        real(dp), allocatable, intent(out) :: w(:)
        real(dp), allocatable :: base(:),h(:),cap(:),col(:)
        integer, allocatable :: levels(:)
        character(len=:), allocatable :: codes,method
        integer :: n,k,j,i,best,budget,st
        integer(int64) :: npairs
        real(dp) :: factor,scale,sd
        n=size(x,1); k=size(x,2); out%nobs=n
        out%message='Need at least three observations, a predictor, and finite inputs'
        if (n<3 .or. k<1 .or. .not.all(ieee_is_finite(x))) return
        budget=5000000
        if (present(max_pairs)) budget=max_pairs
        npairs=int(n,int64)*int(n-1,int64)/2_int64
        if (budget<1 .or. npairs>int(budget,int64)) then
            out%status=fform_budget; out%message='Pair cache exceeds max_pairs'; return
        end if
        codes=repeat('c',k)
        if (present(var_type)) codes=trim(var_type)
        out%message='Invalid variable types or ordered category codes'
        if (.not.valid_var_type(codes,k)) return
        if (.not.valid_categories(x,codes)) return
        levels=count_levels(x,codes)
        method='normal_reference'
        if (present(bw_method)) method=trim(bw_method)
        out%message='Specify fixed bw, normal_reference or cv_ml; cv_factors only with cv_ml'
        if (method/='normal_reference' .and. method/='cv_ml') return
        if (present(bw) .and. method/='normal_reference') return
        if (present(cv_factors) .and. method/='cv_ml') return
        allocate(base(k),h(k),cap(k))
        cap=huge(1.0_dp)
        do j=1,k
            select case(codes(j:j))
            case('u')
                if (levels(j)<2) then
                    out%message='Remove constant categorical predictors'; return
                end if
                cap(j)=real(levels(j)-1,dp)/real(levels(j),dp)
            case('o')
                if (levels(j)<2) then
                    out%message='Remove constant categorical predictors'; return
                end if
                cap(j)=0.999_dp
            end select
        end do
        if (present(bw)) then
            out%message='Invalid fixed bandwidths'
            if (size(bw)/=k) return
            base=bw
            method='fixed'
        else
            factor=1.06_dp*real(n,dp)**(-1.0_dp/(4.0_dp+real(k,dp)))
            do j=1,k
                if (codes(j:j)=='u') then
                    ! Independent of the arbitrary numeric labels of nominal levels.
                    base(j)=min(cap(j),factor*cap(j))
                else
                    scale=maxval(abs(x(:,j)))
                    if (scale==0.0_dp) then
                        out%message='Remove constant predictors for automatic bandwidths'; return
                    end if
                    col=x(:,j)/scale
                    col=col-sum(col)/real(n,dp)
                    sd=sqrt(sum(col*col)/real(n,dp))
                    if (sd==0.0_dp) then
                        out%message='Remove constant predictors for automatic bandwidths'; return
                    end if
                    base(j)=min(cap(j),scale*(factor*sd))
                end if
            end do
        end if
        out%message='Invalid bandwidths (continuous >0, unordered <=(levels-1)/levels, ordered <1)'
        if (.not.valid_bandwidths(base,codes,levels,.false.)) return
        allocate(w(int(npairs)),stat=st)
        if (st/=0) then
            out%status=fform_budget; out%message='Could not allocate pair cache'; return
        end if
        h=base
        if (method=='cv_ml') then
            out%cv_factors=[0.25_dp,0.5_dp,0.75_dp,1.0_dp,1.5_dp,2.0_dp,4.0_dp]
            if (present(cv_factors)) out%cv_factors=cv_factors
            out%message='CV factors must be finite, positive and nonempty'
            if (size(out%cv_factors)==0) return
            if (.not.all(ieee_is_finite(out%cv_factors)) .or. any(out%cv_factors<=0.0_dp)) return
            allocate(out%cv_scores(size(out%cv_factors)))
            out%cv_scores=huge(1.0_dp)
            do i=1,size(out%cv_factors)
                h=min(cap,base*out%cv_factors(i))
                if (.not.valid_bandwidths(h,codes,levels,.false.)) cycle
                call fill_pairs(x,h,codes,levels,w)
                out%cv_scores(i)=cv_loss(w,n)
            end do
            best=minloc(out%cv_scores,dim=1)
            out%bandwidth_score=out%cv_scores(best)
            if (out%bandwidth_score==huge(1.0_dp)) then
                out%message='No finite leave-one-out log-likelihood candidate'; return
            end if
            h=min(cap,base*out%cv_factors(best))
        end if
        call fill_pairs(x,h,codes,levels,w)
        out%bandwidth=h; out%bandwidth_method=method
        out%status=fform_success; out%message='OK'
    end subroutine

    subroutine centered_resid(u,center,r,ok)
        real(dp), intent(in) :: u(:)
        logical, intent(in) :: center
        real(dp), intent(out) :: r(:)
        logical, intent(out) :: ok
        real(dp) :: s
        ok=.false.
        if (.not.all(ieee_is_finite(u))) return
        s=maxval(abs(u))
        if (s==0.0_dp) return
        r=u/s
        if (center) r=r-sum(r)/real(size(r),dp)
        ok=maxval(abs(r))>0.0_dp
    end subroutine

    subroutine statistic_cached(u,w,center,value,ok)
        real(dp), intent(in) :: u(:)
        real(dp), intent(in) :: w(:)
        logical, intent(in) :: center
        real(dp), intent(out) :: value
        logical, intent(out) :: ok
        real(dp) :: r(size(u)),lr(size(u)),top,v,a,s,s2,comp,comp2,y,temp
        integer :: i,j,t,n
        value=quiet_nan(0.0_dp); n=size(u)
        call centered_resid(u,center,r,ok)
        if (.not.ok) return
        ok=.false.
        lr=negative_infinity(0.0_dp)
        do i=1,n
            if (r(i)/=0.0_dp) lr(i)=log(abs(r(i)))
        end do
        top=negative_infinity(0.0_dp); t=0
        do i=2,n
            do j=1,i-1
                t=t+1
                top=max(top,w(t)+lr(i)+lr(j))
            end do
        end do
        if (.not.ieee_is_finite(top)) return
        s=0.0_dp; s2=0.0_dp; comp=0.0_dp; comp2=0.0_dp; t=0
        do i=2,n
            do j=1,i-1
                t=t+1
                v=w(t)+lr(i)+lr(j)
                if (.not.ieee_is_finite(v)) cycle
                a=exp(v-top)
                if ((r(i)<0.0_dp).neqv.(r(j)<0.0_dp)) a=-a
                y=a-comp; temp=s+y; comp=(temp-s)-y; s=temp
                y=a*a-comp2; temp=s2+y; comp2=(temp-s2)-y; s2=temp
            end do
        end do
        if (s2<=0.0_dp) return
        value=sqrt(real(n,dp)/real(n-1,dp))*s/sqrt(s2)
        ok=ieee_is_finite(value)
    end subroutine

    function fform_statistic(resid,x,bw,var_type,bw_method,cv_factors,center,max_pairs) result(out)
        real(dp), intent(in) :: resid(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), optional, intent(in) :: bw(:)
        character(len=*), optional, intent(in) :: var_type
        character(len=*), optional, intent(in) :: bw_method
        real(dp), optional, intent(in) :: cv_factors(:)
        logical, optional, intent(in) :: center
        integer, optional, intent(in) :: max_pairs
        type(fform_results) :: out
        real(dp), allocatable :: w(:)
        logical :: cent,ok
        out%statistic=quiet_nan(0.0_dp); out%pvalue=quiet_nan(0.0_dp)
        out%asymptotic_pvalue=quiet_nan(0.0_dp)
        cent=.true.
        if (present(center)) cent=center
        out%message='Residuals must be finite and match the predictor rows'
        if (size(resid)/=size(x,1) .or. .not.all(ieee_is_finite(resid))) return
        call prepare(x,bw,var_type,bw_method,cv_factors,max_pairs,out,w)
        if (out%status/=fform_success) return
        call statistic_cached(resid,w,cent,out%statistic,ok)
        if (.not.ok) then
            out%status=fform_degenerate; out%message='No nonzero weighted residual pair'; return
        end if
        out%resid=resid
        out%asymptotic_pvalue=0.5_dp*erfc(out%statistic/sqrt(2.0_dp))
        out%pvalue=out%asymptotic_pvalue; out%pvalue_method='asymptotic'
    end function

    subroutine fit_null(y,x,estimator,predict,intercept,params,fitted,ok)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        procedure(fform_estimator_callback), optional :: estimator
        procedure(fform_predict_callback), optional :: predict
        logical, intent(in) :: intercept
        real(dp), allocatable, intent(out) :: params(:)
        real(dp), intent(out) :: fitted(:)
        logical, intent(out) :: ok
        type(regression_results) :: fit
        integer :: st
        ok=.false.
        if (.not.all(ieee_is_finite(y))) return
        if (present(estimator) .and. present(predict)) then
            call estimator(y,x,params,st)
            if (st/=0 .or. .not.allocated(params)) return
            if (.not.all(ieee_is_finite(params))) return
            call predict(x,params,fitted,st)
            if (st/=0) return
        else
            fit=ols(y,x,add_intercept=intercept)
            if (fit%status/=0 .or. fit%df_resid<=0) return
            params=fit%params; fitted=fit%fittedvalues
        end if
        ok=all(ieee_is_finite(fitted))
    end subroutine

    ! Local Park-Miller generator (no changes to global RANDOM_SEED state).
    function next_uniform(state) result(p)
        integer(int64), intent(inout) :: state
        real(dp) :: p
        state=modulo(16807_int64*state,2147483647_int64)
        p=real(state,dp)/2147483647.0_dp
    end function

    function test_fform(y,x,bw,var_type,bw_method,cv_factors,nboot,seed,estimator,predict, &
        add_intercept,center_bootstrap,uniforms,max_pairs) result(out)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), optional, intent(in) :: bw(:)
        character(len=*), optional, intent(in) :: var_type
        character(len=*), optional, intent(in) :: bw_method
        real(dp), optional, intent(in) :: cv_factors(:)
        integer, optional, intent(in) :: nboot
        integer, optional, intent(in) :: seed
        procedure(fform_estimator_callback), optional :: estimator
        procedure(fform_predict_callback), optional :: predict
        logical, optional, intent(in) :: add_intercept
        logical, optional, intent(in) :: center_bootstrap
        real(dp), optional, intent(in) :: uniforms(:,:)
        integer, optional, intent(in) :: max_pairs
        type(fform_results) :: out
        real(dp), allocatable :: w(:),params(:),resid(:),fitted(:),r(:),yb(:),bootfit(:)
        real(dp) :: s,p,mult
        logical :: ok,intercept,cent
        integer :: n,b,i,j,st
        integer(int64) :: state
        out%statistic=quiet_nan(0.0_dp); out%pvalue=quiet_nan(0.0_dp)
        out%asymptotic_pvalue=quiet_nan(0.0_dp)
        n=size(y); b=199; intercept=.true.; cent=.true.
        if (present(nboot)) b=nboot
        if (present(add_intercept)) intercept=add_intercept
        if (present(center_bootstrap)) cent=center_bootstrap
        if (present(uniforms)) then
            if (.not.present(nboot)) b=size(uniforms,2)
            out%message='Uniforms must have shape (nobs,nboot) and lie in [0,1]'
            if (size(uniforms,1)/=n .or. size(uniforms,2)/=b) return
            if (.not.all(ieee_is_finite(uniforms))) return
            if (any(uniforms<0.0_dp) .or. any(uniforms>1.0_dp)) return
        end if
        out%message='Invalid response, bootstrap count or incomplete model callbacks'
        if (b<0 .or. b>1000000 .or. n/=size(x,1) .or. .not.all(ieee_is_finite(y))) return
        if (present(estimator).neqv.present(predict)) return
        call prepare(x,bw,var_type,bw_method,cv_factors,max_pairs,out,w)
        if (out%status/=fform_success) return
        allocate(fitted(n),resid(n),r(n),yb(n),bootfit(n))
        call fit_null(y,x,estimator,predict,intercept,out%params,fitted,ok)
        if (.not.ok) then
            out%status=fform_fit_failed; out%message='Null-model fit or prediction failed'; return
        end if
        resid=y-fitted
        out%fittedvalues=fitted; out%resid=resid
        call statistic_cached(resid,w,.true.,out%statistic,ok)
        if (.not.ok) then
            out%status=fform_degenerate; out%message='Observed statistic undefined'; return
        end if
        out%asymptotic_pvalue=0.5_dp*erfc(out%statistic/sqrt(2.0_dp))
        out%pvalue=out%asymptotic_pvalue; out%pvalue_method='asymptotic'
        if (b==0) return
        call centered_resid(resid,.true.,r,ok)
        if (.not.ok) then
            out%status=fform_degenerate; out%message='Observed residuals are constant'; return
        end if
        s=maxval(abs(resid)); r=r*s
        state=1234567_int64
        if (present(seed)) state=modulo(int(seed,int64),2147483646_int64)+1_int64
        out%pvalue=quiet_nan(0.0_dp); out%pvalue_method='unavailable'
        allocate(out%bootstrap_statistics(b),stat=st)
        if (st/=0) then
            out%status=fform_budget; out%message='Bootstrap allocation failed'; return
        end if
        out%bootstrap_statistics=quiet_nan(0.0_dp)
        do j=1,b
            do i=1,n
                if (present(uniforms)) then
                    p=uniforms(i,j)
                else
                    p=next_uniform(state)
                end if
                mult=mammen_high
                if (p<mammen_prob) mult=mammen_low
                yb(i)=fitted(i)+r(i)*mult
            end do
            call fit_null(yb,x,estimator,predict,intercept,params,bootfit,ok)
            if (.not.ok) then
                out%status=fform_fit_failed; out%message='Bootstrap refit or prediction failed'
                out%failed_replication=j; return
            end if
            call statistic_cached(yb-bootfit,w,cent,out%bootstrap_statistics(j),ok)
            if (.not.ok) then
                out%status=fform_degenerate; out%message='Bootstrap statistic undefined'
                out%failed_replication=j; return
            end if
            out%nrep=j
            if (out%bootstrap_statistics(j)>=out%statistic) out%exceedances=out%exceedances+1
        end do
        out%pvalue=(real(out%exceedances,dp)+1.0_dp)/(real(b,dp)+1.0_dp)
        out%mc_se=sqrt(out%pvalue*(1.0_dp-out%pvalue)/(real(b,dp)+1.0_dp))
        out%pvalue_method='mammen_wild_bootstrap'
    end function
end module statsmodels_functional_form
