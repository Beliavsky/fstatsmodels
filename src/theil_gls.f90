! SPDX-License-Identifier: MIT
! Independent implementation of stochastic-restriction GLS (Theil--Goldberger).
! Reference: statsmodels.sandbox.regression.penalized.TheilGLS (0.14.6).
module statsmodels_theil_gls
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan
    use scifort_linalg, only : cholesky_lower, solve_lower, linalg_status_success
    use scifort_linalg_svd, only : svd
    use scifort_student_t, only : t_sf
    use scifort_incomplete_gamma, only : gammaincc
    implicit none
    private
    integer, parameter :: dp = real64
    real(dp), parameter :: pi = acos(-1.0_dp)
    public :: theil_gls_fit, theil_gls_select_pen_weight, theil_gls_results

    type :: theil_gls_results
        real(dp), allocatable :: params(:), bse(:), tvalues(:), pvalues(:), cov_params(:,:)
        real(dp), allocatable :: normalized_cov_params(:,:), sampling_cov(:,:), data_prior_cov(:,:)
        real(dp), allocatable :: fittedvalues(:), resid(:), wresid(:), hatmatrix_diag(:), smoother_diag(:)
        real(dp) :: pen_weight=1.0_dp, initial_scale=0.0_dp, scale=0.0_dp, ssr=0.0_dp
        real(dp) :: df_model=0.0_dp, df_resid=0.0_dp, hatmatrix_trace=0.0_dp, smoother_trace=0.0_dp
        real(dp) :: share_data=0.0_dp, llf=0.0_dp, aic=0.0_dp, bic=0.0_dp, aicc=0.0_dp
        real(dp) :: cv=0.0_dp, gcv=0.0_dp, compatibility_stat=0.0_dp, compatibility_pvalue=0.0_dp
        real(dp) :: selection_value=0.0_dp
        integer :: nobs=0, rank=0, k_constant=0, n_restrictions=0, restriction_rank=0
        integer :: compatibility_df=0, status=1, selection_evaluations=0
        logical :: use_t=.true., selection_at_boundary=.false.
        character(len=16) :: cov_type='sandwich', df_method='smoother', selection_method=''
        character(len=200) :: message='Not fitted'
    end type theil_gls_results

    type :: theil_workspace
        real(dp), allocatable :: y(:), x(:,:), yw(:), xw(:,:), basis(:,:), z(:,:), d(:), target(:), t(:)
        real(dp) :: scale0=0.0_dp, logdet=0.0_dp, compat=0.0_dp, compat_p=0.0_dp
        integer :: n=0, k=0, m=0, rrank=0, kconst=0
    end type theil_workspace

contains

    function theil_gls_fit(y,x,r_matrix,q_matrix,sigma_prior,sigma,pen_weight,cov_type,use_t, &
                           df_method,prior_variances,prior_variance,sigma_diag,sigma_scalar) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: r_matrix(:,:)
        real(dp), intent(in), optional :: q_matrix(:)
        real(dp), intent(in), optional :: sigma_prior(:,:)
        real(dp), intent(in), optional :: sigma(:,:)
        real(dp), intent(in), optional :: pen_weight
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: use_t
        character(len=*), intent(in), optional :: df_method
        real(dp), intent(in), optional :: prior_variances(:)
        real(dp), intent(in), optional :: prior_variance
        real(dp), intent(in), optional :: sigma_diag(:)
        real(dp), intent(in), optional :: sigma_scalar
        type(theil_gls_results) :: res
        type(theil_workspace) :: w
        real(dp) :: lambda
        call prepare(y,x,r_matrix,q_matrix,sigma_prior,sigma,prior_variances,prior_variance,sigma_diag,sigma_scalar,w,res)
        if (res%status/=0) return
        if (.not.valid_options(cov_type,df_method)) then
            res%status=1
            res%message='Unknown cov_type or df_method'
            return
        end if
        lambda=1.0_dp
        if (present(pen_weight)) lambda=pen_weight
        call evaluate(w,lambda,cov_type,use_t,df_method,res)
    end function theil_gls_fit

    function theil_gls_select_pen_weight(y,x,r_matrix,q_matrix,sigma_prior,sigma,method,cov_type,use_t, &
                   df_method,prior_variances,prior_variance,sigma_diag,sigma_scalar, &
                   min_positive,max_pen_weight,grid_size,tol) result(res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: r_matrix(:,:)
        real(dp), intent(in), optional :: q_matrix(:)
        real(dp), intent(in), optional :: sigma_prior(:,:)
        real(dp), intent(in), optional :: sigma(:,:)
        character(len=*), intent(in), optional :: method
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: use_t
        character(len=*), intent(in), optional :: df_method
        real(dp), intent(in), optional :: prior_variances(:)
        real(dp), intent(in), optional :: prior_variance
        real(dp), intent(in), optional :: sigma_diag(:)
        real(dp), intent(in), optional :: sigma_scalar
        real(dp), intent(in), optional :: min_positive
        real(dp), intent(in), optional :: max_pen_weight
        integer, intent(in), optional :: grid_size
        real(dp), intent(in), optional :: tol
        type(theil_gls_results) :: res
        type(theil_workspace) :: w
        real(dp), allocatable :: grid(:), scores(:)
        real(dp) :: lo,hi,eps,best,best_lambda,a,b,c,d,fc,fd,golden
        integer :: ng,i,it,neval
        character(len=16) :: criterion
        call prepare(y,x,r_matrix,q_matrix,sigma_prior,sigma,prior_variances,prior_variance,sigma_diag,sigma_scalar,w,res)
        if (res%status/=0) return
        res%status=1
        res%message='Unknown selection method, covariance, df method or invalid search bounds'
        if (.not.valid_options(cov_type,df_method)) return
        criterion='aicc'
        if (present(method)) then
            select case(method)
            case('aic','aicc','bic','cv','gcv')
                criterion=method
            case default
                return
            end select
        end if
        lo=1.0e-8_dp
        hi=1.0e8_dp
        eps=1.0e-7_dp
        ng=81
        if (present(min_positive)) lo=min_positive
        if (present(max_pen_weight)) hi=max_pen_weight
        if (present(grid_size)) ng=grid_size
        if (present(tol)) eps=tol
        if (.not.all(ieee_is_finite([lo,hi,eps]))) return
        if (lo<=0.0_dp .or. hi<=lo .or. eps<=0.0_dp .or. ng<3 .or. ng>10001) return
        allocate(grid(ng),scores(ng))
        best=huge(1.0_dp)
        best_lambda=0.0_dp
        neval=0
        golden=(sqrt(5.0_dp)-1.0_dp)/2.0_dp
        fc=score(0.0_dp)
        do i=1,ng
            grid(i)=log(lo)+(log(hi)-log(lo))*real(i-1,dp)/real(ng-1,dp)
            scores(i)=score(exp(grid(i)))
        end do
        ! Refine every detected local basin, not just a single starting value.
        do i=1,ng
            if (scores(i)==huge(1.0_dp)) cycle
            if (i>1) then
                if (scores(i)>scores(i-1)) cycle
            end if
            if (i<ng) then
                if (scores(i)>scores(i+1)) cycle
            end if
            if (i>1 .and. i<ng) then
                if (scores(i)==scores(i-1) .and. scores(i)==scores(i+1)) cycle
            end if
            a=grid(max(1,i-1)); b=grid(min(ng,i+1))
            c=b-golden*(b-a); d=a+golden*(b-a)
            fc=score(exp(c)); fd=score(exp(d))
            do it=1,200
                if (b-a<=eps) exit
                if (fc<=fd) then
                    b=d; d=c; fd=fc; c=b-golden*(b-a); fc=score(exp(c))
                else
                    a=c; c=d; fc=fd; d=a+golden*(b-a); fd=score(exp(d))
                end if
            end do
        end do
        if (best==huge(1.0_dp)) then
            res%status=2
            res%message='No finite selection criterion within search range'
            return
        end if
        call evaluate(w,best_lambda,cov_type,use_t,df_method,res)
        res%selection_method=criterion
        res%selection_value=best
        res%selection_evaluations=neval
        res%selection_at_boundary=best_lambda==0.0_dp
        if (best_lambda>0.0_dp) res%selection_at_boundary= &
            abs(log(best_lambda)-log(lo))<=eps .or. abs(log(best_lambda)-log(hi))<=eps
    contains
        function score(lambda) result(v)
            real(dp), intent(in) :: lambda
            real(dp) :: v
            type(theil_gls_results) :: fit
            call evaluate(w,lambda,cov_type,use_t,df_method,fit,criteria_only=.true.)
            neval=neval+1
            v=huge(1.0_dp)
            if (fit%status/=0) return
            select case(criterion)
            case('aic'); v=fit%aic
            case('aicc'); v=fit%aicc
            case('bic'); v=fit%bic
            case('cv'); v=fit%cv
            case('gcv'); v=fit%gcv
            end select
            if (.not.ieee_is_finite(v)) v=huge(1.0_dp)
            if (v<best) then
                best=v
                best_lambda=lambda
            end if
        end function score
    end function theil_gls_select_pen_weight

    logical function valid_options(cov_type,df_method) result(ok)
        character(len=*), intent(in), optional :: cov_type
        character(len=*), intent(in), optional :: df_method
        ok=.false.
        if (present(cov_type)) then
            if (cov_type/='sandwich' .and. cov_type/='data-prior') return
        end if
        if (present(df_method)) then
            if (df_method/='smoother' .and. df_method/='statsmodels') return
        end if
        ok=.true.
    end function valid_options

    subroutine prepare(y,x,r_matrix,q_matrix,sigma_prior,sigma,prior_variances,prior_variance,sigma_diag,sigma_scalar,w,res)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: r_matrix(:,:)
        real(dp), intent(in), optional :: q_matrix(:)
        real(dp), intent(in), optional :: sigma_prior(:,:)
        real(dp), intent(in), optional :: sigma(:,:)
        real(dp), intent(in), optional :: prior_variances(:)
        real(dp), intent(in), optional :: prior_variance
        real(dp), intent(in), optional :: sigma_diag(:)
        real(dp), intent(in), optional :: sigma_scalar
        type(theil_workspace), intent(out) :: w
        type(theil_gls_results), intent(out) :: res
        real(dp), allocatable :: joined(:,:), white(:,:), r(:,:), q(:), u(:,:), s(:), vt(:,:), basis(:,:)
        real(dp), allocatable :: tmat(:,:), up(:,:), vp(:,:), qpad(:), proj(:), diff(:), tmp(:), beta0(:)
        real(dp) :: ld,cut,den,h,shrink,nan
        integer :: n,k,m,j,l,info,constcol
        n=size(y); k=size(x,2)
        res%nobs=n
        res%message='Require finite y and X with n>k>=1 and matching rows'
        if (n<=k .or. k<1 .or. size(x,1)/=n) return
        if (.not.all(ieee_is_finite(y)) .or. .not.all(ieee_is_finite(x))) return
        w%n=n; w%k=k; w%y=y; w%x=x
        constcol=0
        do j=1,k
            if (x(1,j)/=0.0_dp .and. all(x(:,j)==x(1,j))) then
                constcol=j
                exit
            end if
        end do
        w%kconst=merge(1,0,constcol>0)
        allocate(joined(n,k+1))
        joined(:,1:k)=x; joined(:,k+1)=y
        res%message='Observation covariance must be finite SPD with matching dimensions; specify only one form'
        call whiten(joined,sigma,sigma_diag,sigma_scalar,white,w%logdet,info)
        if (info/=0) return
        w%xw=white(:,1:k); w%yw=white(:,k+1)
        deallocate(joined,white)
        allocate(u(n,k),s(k),vt(k,k),basis(k,k))
        call svd(w%xw,u,s,vt,info)
        res%status=2
        res%message='Whitened design must have full numerical column rank (SVD)'
        if (info/=linalg_status_success) return
        cut=real(max(n,k),dp)*epsilon(1.0_dp)*s(1)
        if (any(s<=cut)) return
        do j=1,k
            basis(:,j)=vt(j,:)/s(j)
        end do
        tmp=matmul(transpose(u),w%yw)
        beta0=matmul(basis,tmp)
        w%scale0=sum((w%yw-matmul(w%xw,beta0))**2)/real(n-k,dp)
        res%message='Nonfinite initial variance or transformed design'
        if (.not.ieee_is_finite(w%scale0) .or. .not.all(ieee_is_finite(basis))) return
        res%status=1
        res%message='Invalid restriction dimensions, values or covariance'
        if (present(r_matrix)) then
            if (size(r_matrix,2)/=k) return
            r=r_matrix
        else
            allocate(r(k-w%kconst,k)); r=0.0_dp
            l=0
            do j=1,k
                if (j==constcol) cycle
                l=l+1; r(l,j)=1.0_dp
            end do
        end if
        m=size(r,1); w%m=m
        if (.not.all(ieee_is_finite(r))) return
        allocate(q(m)); q=0.0_dp
        if (present(q_matrix)) then
            if (size(q_matrix)/=m) return
            q=q_matrix
        end if
        if (.not.all(ieee_is_finite(q))) return
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        if (m==0) then
            if (present(sigma_prior) .or. present(prior_variances) .or. present(prior_variance)) return
            w%basis=basis; w%z=u; w%t=tmp
            allocate(w%d(k),w%target(k)); w%d=0.0_dp; w%target=0.0_dp
            w%compat=nan; w%compat_p=nan
        else
            allocate(joined(m,k+1)); joined(:,1:k)=r; joined(:,k+1)=q
            call whiten(joined,sigma_prior,prior_variances,prior_variance,white,ld,info)
            if (info/=0) return
            ! Pad with zero rows to obtain all k right singular vectors with economy SVD.
            l=max(m,k)
            allocate(tmat(l,k),up(l,k),vp(k,k),qpad(l))
            tmat=0.0_dp; tmat(:m,:)=matmul(white(:,1:k),basis)
            qpad=0.0_dp; qpad(:m)=white(:,k+1)
            allocate(w%d(k),w%target(k))
            call svd(tmat,up,w%d,vp,info)
            res%status=2
            res%message='Restriction SVD failed'
            if (info/=linalg_status_success) return
            w%basis=matmul(basis,transpose(vp))
            w%z=matmul(u,transpose(vp))
            w%t=matmul(vp,tmp)
            proj=matmul(transpose(up),qpad)
            cut=real(l,dp)*epsilon(1.0_dp)*w%d(1)
            w%rrank=count(w%d>cut)
            w%target=0.0_dp
            diff=qpad
            w%compat=0.0_dp
            do j=1,k
                if (w%d(j)<=cut) then
                    w%d(j)=0.0_dp
                    cycle
                end if
                w%target(j)=proj(j)/w%d(j)
                diff=diff-proj(j)*up(:,j)
                ! Compatibility: (q-R beta_GLS)' (P + scale0 R inv(X'WX) R')^-1 (q-R beta_GLS).
                call shrinkage(1.0_dp,w%scale0,w%d(j),h,shrink)
                den=proj(j)-w%d(j)*w%t(j)
                w%compat=w%compat+(sqrt(h)*den)**2
            end do
            w%compat=w%compat+sum(diff**2)
            res%message='Nonfinite prior target or compatibility statistic'
            if (.not.all(ieee_is_finite(w%target)) .or. .not.ieee_is_finite(w%compat)) return
            w%compat_p=gammaincc(real(m,dp)/2.0_dp,w%compat/2.0_dp)
        end if
        res%status=0
        res%message='OK'
    end subroutine prepare

    subroutine whiten(a,cov,diag,scalar,out,ld,info)
        real(dp), intent(in) :: a(:,:)
        real(dp), intent(in), optional :: cov(:,:)
        real(dp), intent(in), optional :: diag(:)
        real(dp), intent(in), optional :: scalar
        real(dp), allocatable, intent(out) :: out(:,:)
        real(dp), intent(out) :: ld
        integer, intent(out) :: info
        real(dp), allocatable :: lower(:,:), sd(:)
        real(dp) :: scale
        integer :: n,k,i,j,st
        n=size(a,1); k=size(a,2)
        info=1; ld=0.0_dp
        if (count([present(cov),present(diag),present(scalar)])>1) return
        allocate(out(n,k))
        if (present(cov)) then
            if (size(cov,1)/=n .or. size(cov,2)/=n) return
            if (.not.all(ieee_is_finite(cov))) return
            scale=maxval(abs(cov))
            if (scale<=0.0_dp) return
            if (maxval(abs(cov-transpose(cov)))>2.0e-12_dp*scale) return
            allocate(lower(n,n))
            call cholesky_lower(cov,lower,st)
            if (st/=linalg_status_success) return
            do j=1,k
                call solve_lower(lower,a(:,j),out(:,j),st)
                if (st/=linalg_status_success) return
            end do
            ld=2.0_dp*sum(log([(lower(i,i),i=1,n)]))
        else if (present(diag)) then
            if (size(diag)/=n) return
            if (.not.all(ieee_is_finite(diag))) return
            if (any(diag<=0.0_dp)) return
            sd=sqrt(diag)
            out=a/spread(sd,2,k)
            ld=sum(log(diag))
        else if (present(scalar)) then
            if (.not.ieee_is_finite(scalar)) return
            if (scalar<=0.0_dp) return
            out=a/sqrt(scalar)
            ld=real(n,dp)*log(scalar)
        else
            out=a
        end if
        if (.not.all(ieee_is_finite(out)) .or. .not.ieee_is_finite(ld)) return
        info=0
    end subroutine whiten

    subroutine shrinkage(lambda,scale,d,h,shrink)
        real(dp), intent(in) :: lambda
        real(dp), intent(in) :: scale
        real(dp), intent(in) :: d
        real(dp), intent(out) :: h
        real(dp), intent(out) :: shrink
        real(dp) :: v,z
        h=1.0_dp; shrink=0.0_dp
        if (lambda==0.0_dp .or. scale==0.0_dp .or. d==0.0_dp) return
        ! h=1/(1+lambda*scale*d**2), with no overflowing products.
        v=log(lambda)+log(scale)+2.0_dp*log(d)
        if (v>=0.0_dp) then
            z=exp(-v); h=z/(1.0_dp+z); shrink=1.0_dp/(1.0_dp+z)
        else
            z=exp(v); h=1.0_dp/(1.0_dp+z); shrink=z/(1.0_dp+z)
        end if
    end subroutine shrinkage

    subroutine evaluate(w,lambda,cov_type,use_t,df_method,res,criteria_only)
        type(theil_workspace), intent(in) :: w
        real(dp), intent(in) :: lambda
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: use_t
        character(len=*), intent(in), optional :: df_method
        type(theil_gls_results), intent(out) :: res
        logical, intent(in), optional :: criteria_only
        real(dp), allocatable :: h(:),shrink(:),theta(:),diag(:),sdiag(:),r_cv(:),cs(:,:),cp(:,:)
        real(dp) :: nan,n,df,icdf,s2,den
        integer :: k,j
        logical :: only_ic,legacy
        res%nobs=w%n; res%rank=w%k; res%k_constant=w%kconst
        res%n_restrictions=w%m; res%restriction_rank=w%rrank
        res%initial_scale=w%scale0; res%pen_weight=lambda
        res%compatibility_stat=w%compat; res%compatibility_pvalue=w%compat_p; res%compatibility_df=w%m
        res%message='Penalty must be finite and nonnegative'
        if (.not.ieee_is_finite(lambda)) return
        if (lambda<0.0_dp) return
        if (present(cov_type)) res%cov_type=cov_type
        if (present(df_method)) res%df_method=df_method
        if (present(use_t)) res%use_t=use_t
        only_ic=.false.
        if (present(criteria_only)) only_ic=criteria_only
        legacy=res%df_method=='statsmodels'
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        n=real(w%n,dp); k=w%k
        allocate(h(k),shrink(k),theta(k))
        do j=1,k
            call shrinkage(lambda,w%scale0,w%d(j),h(j),shrink(j))
            theta(j)=h(j)*w%t(j)+shrink(j)*w%target(j)
        end do
        res%params=matmul(w%basis,theta)
        res%fittedvalues=matmul(w%x,res%params)
        res%resid=w%y-res%fittedvalues
        res%wresid=w%yw-matmul(w%z,theta)
        res%ssr=sum(res%wresid**2)
        res%status=2
        res%message='Nonfinite parameter or residual calculation'
        if (.not.all(ieee_is_finite(res%params)) .or. .not.ieee_is_finite(res%ssr) .or. &
            .not.all(ieee_is_finite(res%resid))) return
        sdiag=matmul(w%z**2,h)
        res%smoother_trace=sum(h); res%smoother_diag=sdiag
        if (legacy) then
            diag=matmul(w%z**2,h**2)
            df=sum(h**2)
            res%df_model=df-1.0_dp ! upstream assumes an intercept here
            icdf=res%df_model+real(w%kconst,dp)
            r_cv=res%resid
        else
            diag=sdiag
            df=sum(h)
            res%df_model=df-real(w%kconst,dp)
            icdf=df
            r_cv=res%wresid
        end if
        res%hatmatrix_diag=diag; res%hatmatrix_trace=df
        res%df_resid=n-df; res%scale=res%ssr/res%df_resid
        res%share_data=df/real(k,dp)
        s2=res%ssr/n
        res%llf=nan; res%aic=nan; res%bic=nan; res%aicc=nan; res%cv=nan; res%gcv=nan
        if (s2>0.0_dp) then
            res%llf=-0.5_dp*(n*(log(2.0_dp*pi)+1.0_dp+log(s2))+w%logdet)
            res%aic=-2.0_dp*res%llf+2.0_dp*icdf
            res%bic=-2.0_dp*res%llf+log(n)*icdf
            if (n-df-2.0_dp>0.0_dp) then
                den=s2
                if (legacy) den=res%scale
                res%aicc=log(den)+1.0_dp+2.0_dp*(1.0_dp+df)/(n-df-2.0_dp)
            end if
        end if
        if (legacy) s2=res%scale
        res%gcv=s2/(1.0_dp-df/n)**2
        if (all(1.0_dp-diag>32.0_dp*epsilon(1.0_dp))) res%cv=sum((r_cv/(1.0_dp-diag))**2)/n
        if (.not.only_ic) then
            cs=w%basis*spread(h,1,k)
            cp=w%basis*spread(sqrt(h),1,k)
            res%sampling_cov=res%scale*matmul(cs,transpose(cs))
            res%data_prior_cov=res%scale*matmul(cp,transpose(cp))
            if (res%cov_type=='sandwich') then
                res%normalized_cov_params=matmul(cs,transpose(cs))
                res%cov_params=res%sampling_cov
            else
                res%normalized_cov_params=matmul(cp,transpose(cp))
                res%cov_params=res%data_prior_cov
            end if
            res%message='Nonfinite coefficient covariance'
            if (.not.all(ieee_is_finite(res%cov_params))) return
            allocate(res%bse(k),res%tvalues(k),res%pvalues(k))
            res%tvalues=nan; res%pvalues=nan
            do j=1,k
                res%bse(j)=sqrt(max(0.0_dp,res%cov_params(j,j)))
                if (res%bse(j)<=0.0_dp) cycle
                res%tvalues(j)=res%params(j)/res%bse(j)
                if (res%use_t) then
                    res%pvalues(j)=min(1.0_dp,2.0_dp*t_sf(abs(res%tvalues(j)),res%df_resid))
                else
                    res%pvalues(j)=erfc(abs(res%tvalues(j))/sqrt(2.0_dp))
                end if
            end do
        end if
        res%status=0; res%message='OK'
    end subroutine evaluate
end module statsmodels_theil_gls
