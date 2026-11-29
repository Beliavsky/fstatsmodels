! SPDX-License-Identifier: MIT
! Independent count-model diagnostics following statsmodels 0.14.6 and the
! Dean, Cameron-Trivedi, He/Tang, van den Broek and Jansakul-Hinde tests.
module statsmodels_poisson_diagnostics
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use scifort_math, only: expm1_safe
    use scifort_incomplete_gamma, only: gammaincc
    use scifort_incomplete_beta, only: betainc
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: sqrt2=1.4142135623730950488016887242097_dp
    real(dp), parameter :: min_mu=1.0e-12_dp, max_count=1.0e12_dp, max_infl_mu=600.0_dp
    real(dp), parameter :: rank_tol=1.0e-12_dp
    public :: test_poisson_dispersion, test_poisson_zeros
    public :: test_poisson_zeroinflation_broek, test_poisson_zeroinflation_jh
    public :: poisson_dispersion_results, poisson_zero_test_result, poisson_inflation_test_result

    public :: test_chisquare_prob, test_poisson_dispersion_generic
    public :: count_probability_test_result, poisson_variance_test_result

    type :: count_probability_test_result
        real(dp) :: statistic=0.0_dp
        real(dp) :: pvalue=1.0_dp
        real(dp) :: score_statistic=0.0_dp   !! Contribution of fitted-model score columns
        integer :: df=0
        integer :: rank_score=0
        integer :: rank_aux=0
        integer :: status=1
        character(len=160) :: message='Not evaluated'
        real(dp), allocatable :: diff1(:,:), observed(:), expected(:)
    end type

    type :: poisson_variance_test_result
        real(dp) :: statistic=0.0_dp       !! Chi-square or F statistic
        real(dp) :: pvalue=1.0_dp
        real(dp) :: ssr=0.0_dp
        integer :: df=0
        integer :: df_denom=0
        integer :: rank_control=0
        integer :: rank_aux=0
        integer :: status=1
        logical :: use_wald=.false.
        logical :: use_f=.false.
        character(len=12) :: cov_type='HC3'
        character(len=160) :: message='Not evaluated'
    end type

    type :: poisson_dispersion_results
        real(dp) :: statistic(7)=0.0_dp
        real(dp) :: pvalue(7)=1.0_dp
        character(len=12) :: method(7)=[character(len=12) :: &
            'Dean A','Dean B','Dean C','CT nb2','CT nb1','CT nb2 HC3','CT nb1 HC3']
        character(len=16) :: alternative(7)=[character(len=16) :: &
            'mu (1 + a mu)','mu (1 + a mu)','mu (1 + a)','mu (1 + a mu)', &
            'mu (1 + a)','mu (1 + a mu)','mu (1 + a)']
        integer :: test_status(7)=1       !! Zero for each individually valid test
        integer :: status=1               !! 0 all valid, 2 some auxiliary tests undefined
        character(len=160) :: message='Not evaluated'
    end type

    type :: poisson_zero_test_result
        real(dp) :: statistic=0.0_dp      !! Signed z, positive for excess zeros
        real(dp) :: pvalue=1.0_dp         !! Two-sided normal tail
        real(dp) :: pvalue_smaller=1.0_dp  !! Upper normal tail (statsmodels naming)
        real(dp) :: pvalue_larger=1.0_dp   !! Lower normal tail (statsmodels naming)
        real(dp) :: pvalue_excess=1.0_dp   !! Same as pvalue_smaller
        real(dp) :: pvalue_deficit=1.0_dp  !! Same as pvalue_larger
        real(dp) :: chi2=0.0_dp
        real(dp) :: pvalue_chi2=1.0_dp
        real(dp) :: score=0.0_dp
        real(dp) :: variance=0.0_dp
        integer :: df_chi2=1
        integer :: rank_design=0
        integer :: status=1
        character(len=160) :: message='Not evaluated'
    end type

    type :: poisson_inflation_test_result
        real(dp) :: statistic=0.0_dp      !! Chi-square statistic
        real(dp) :: pvalue=1.0_dp
        integer :: df=0
        integer :: rank_score=0
        integer :: rank_design=0
        integer :: status=1
        character(len=160) :: message='Not evaluated'
    end type
contains
    function test_chisquare_prob(y,probs,score_obs,bin_edges,include_tail) result(res)
        !! CMT-OPG goodness-of-fit test for consecutive counts beginning at zero.
        !! Edges are zero-based, half-open column intervals, as in statsmodels.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: probs(:,:)
        real(dp), intent(in), optional :: score_obs(:,:)
        integer, intent(in), optional :: bin_edges(:)
        logical, intent(in), optional :: include_tail
        type(count_probability_test_result) :: res
        real(dp), allocatable :: s(:,:),a(:,:),mass(:),indicator(:)
        integer, allocatable :: edges(:)
        integer :: n,m,k,j,r,lo,hi
        logical :: tail
        n=size(y); m=size(probs,2)
        res%message='Invalid counts, probabilities or score matrix'
        if (n<2.or.m<1.or.size(probs,1)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(probs))) return
        if (any(y<0.0_dp).or.any(y/=anint(y))) return
        if (any(probs<0.0_dp).or.any(probs>1.0_dp)) return
        if (any(sum(probs,dim=2)>1.0_dp+1.0e-10_dp)) return
        allocate(s(n,0))
        if (present(score_obs)) then
            if (size(score_obs,1)/=n.or..not.all(ieee_is_finite(score_obs))) return
            s=score_obs
        end if
        call normalize_columns(s)
        call pivoted_basis(s,res%rank_score)
        tail=.false.
        if (present(include_tail)) tail=include_tail
        res%message='Invalid probability bin edges'
        if (present(bin_edges)) then
            if (size(bin_edges)<2) return
            edges=bin_edges
            if (any(edges<0).or.any(edges>m)) return
            if (any(edges(2:)<=edges(:size(edges)-1))) return
        else
            edges=[(j,j=0,m)]
        end if
        k=size(edges)-1
        if (tail) k=k+1
        if (k<2) return
        allocate(res%diff1(n,k),res%observed(k),res%expected(k),mass(n),indicator(n))
        do j=1,size(edges)-1
            lo=edges(j); hi=edges(j+1)
            mass=sum(probs(:,lo+1:hi),dim=2)
            indicator=merge(1.0_dp,0.0_dp,y>=real(lo,dp).and.y<real(hi,dp))
            res%diff1(:,j)=indicator-mass
            res%observed(j)=sum(indicator)
            res%expected(j)=sum(mass)
        end do
        if (tail) then
            mass=max(0.0_dp,1.0_dp-sum(probs(:,edges(1)+1:edges(size(edges))),dim=2))
            indicator=merge(1.0_dp,0.0_dp,y<real(edges(1),dp).or.y>=real(edges(size(edges)),dp))
            res%diff1(:,k)=indicator-mass
            res%observed(k)=sum(indicator)
            res%expected(k)=sum(mass)
        end if
        a=res%diff1(:,:k-1)
        ! Keep the original column scaling when determining the added rank.
        call normalize_columns(a)
        do j=1,k-1
            call remove_projection(s,res%rank_score,a(:,j))
        end do
        call pivoted_basis(a,r)
        res%df=r
        res%rank_aux=res%rank_score+r
        res%score_statistic=sum(sum(s(:,:res%rank_score),dim=1)**2)
        res%statistic=min(real(n,dp),res%score_statistic+sum(sum(a(:,:r),dim=1)**2))
        res%message='No identifiable probability contrasts after score adjustment'
        if (r==0) return
        res%pvalue=gammaincc(0.5_dp*real(r,dp),0.5_dp*res%statistic)
        res%status=0
        res%message='OK'
    end function

    function test_poisson_dispersion_generic(y,mu,exog_new_test,exog_new_control, &
        score_obs,use_endog,cov_type,use_t,wald) result(res)
        !! Artificial regression variance-function specification test.
        !! Providing score_obs includes the fitted-model observation scores.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: exog_new_test(:,:)
        real(dp), intent(in), optional :: exog_new_control(:,:)
        real(dp), intent(in), optional :: score_obs(:,:)
        logical, intent(in), optional :: use_endog
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: use_t
        logical, intent(in), optional :: wald
        type(poisson_variance_test_result) :: res
        real(dp), allocatable :: g(:),c(:,:),a(:,:),e(:),h(:),b(:),w(:),v(:,:)
        real(dp) :: scale,tss,s2
        integer :: n,j,k,nc,ns,r,rc,rv
        logical :: subtract_y
        n=size(y); k=size(exog_new_test,2)
        res%message='Invalid counts, fitted means or auxiliary regressors'
        if (.not.valid_data(y,mu)) return
        if (size(exog_new_test,1)/=n.or.k<1) return
        if (.not.all(ieee_is_finite(exog_new_test))) return
        nc=0; ns=0
        if (present(exog_new_control)) then
            if (size(exog_new_control,1)/=n.or..not.all(ieee_is_finite(exog_new_control))) return
            nc=size(exog_new_control,2)
        end if
        if (present(score_obs)) then
            if (size(score_obs,1)/=n.or..not.all(ieee_is_finite(score_obs))) return
            ns=size(score_obs,2)
        end if
        if (present(cov_type)) res%cov_type=trim(cov_type)
        select case(res%cov_type)
        case('nonrobust','HC0','HC1','HC2','HC3')
        case default
            res%message='Covariance must be nonrobust, HC0, HC1, HC2 or HC3'
            return
        end select
        subtract_y=.true.
        if (present(use_endog)) subtract_y=use_endog
        g=(y-mu)**2
        if (subtract_y) then
            g=g-y
            where(y==1.0_dp.and.mu<0.5_dp) g=mu*(mu-2.0_dp)
        else
            g=g-mu
        end if
        g=g/mu
        ! Scaling the response leaves the Wald and R^2 statistics unchanged.
        scale=maxval(abs(g))
        if (scale<=0.0_dp) then
            res%message='Zero auxiliary response'
            return
        end if
        g=g/scale
        allocate(c(n,nc+ns))
        if (present(exog_new_control)) c(:,:nc)=exog_new_control
        if (present(score_obs)) c(:,nc+1:nc+ns)=score_obs
        call normalize_columns(c)
        call pivoted_basis(c,rc)
        a=exog_new_test
        call normalize_columns(a)
        do j=1,k
            call remove_projection(c,rc,a(:,j))
        end do
        call pivoted_basis(a,r)
        res%rank_control=rc
        res%rank_aux=rc+r
        res%df=r
        if (r==0.or.n<=rc+r) then
            res%message='No identifiable tested subspace or no residual degrees of freedom'
            return
        end if
        res%df_denom=n-rc-r
        res%use_wald=nc+ns>0
        if (present(wald)) res%use_wald=wald.or.nc+ns>0
        if (present(use_t)) res%use_f=use_t.and.res%use_wald
        b=matmul(transpose(a(:,:r)),g)
        e=g
        call remove_projection(c,rc,e)
        call remove_projection(a,r,e)
        tss=dot_product(g,g)
        res%ssr=dot_product(e,e)*scale**2
        if (.not.res%use_wald) then
            res%statistic=real(n,dp)*min(1.0_dp,dot_product(b,b)/tss)
        else
            s2=dot_product(e,e)/real(res%df_denom,dp)
            if (s2<=epsilon(1.0_dp)**2*tss) then
                res%message='Zero auxiliary residual variance'
                return
            end if
            select case(res%cov_type)
            case('nonrobust')
                res%statistic=dot_product(b,b)/s2
            case default
                w=abs(e)
                select case(res%cov_type)
                case('HC1')
                    w=w*sqrt(real(n,dp)/real(res%df_denom,dp))
                case('HC2','HC3')
                    h=sum(c(:,:rc)**2,dim=2)+sum(a(:,:r)**2,dim=2)
                    if (any(1.0_dp-h<=16.0_dp*epsilon(1.0_dp))) then
                        res%message='HC2/HC3 covariance undefined at unit leverage'
                        return
                    end if
                    if (res%cov_type=='HC2') then
                        w=w/sqrt(1.0_dp-h)
                    else
                        w=w/(1.0_dp-h)
                    end if
                end select
                allocate(v(n,r))
                do j=1,r
                    v(:,j)=w*a(:,j)
                    s2=norm2(v(:,j))
                    if (s2>0.0_dp) then
                        v(:,j)=v(:,j)/s2
                        b(j)=b(j)/s2
                    end if
                end do
                call pivoted_basis(v,rv,b)
                if (rv/=r.or..not.all(ieee_is_finite(b))) then
                    res%message='Singular robust covariance in tested subspace'
                    return
                end if
                res%statistic=dot_product(b,b)
            end select
        end if
        if (.not.ieee_is_finite(res%statistic)) then
            res%message='Nonfinite auxiliary regression statistic'
            return
        end if
        if (res%use_f) then
            res%pvalue=betainc(0.5_dp*real(res%df_denom,dp),0.5_dp*real(r,dp), &
                1.0_dp/(1.0_dp+res%statistic/real(res%df_denom,dp)))
            res%statistic=res%statistic/real(r,dp)
        else
            res%pvalue=gammaincc(0.5_dp*real(r,dp),0.5_dp*res%statistic)
        end if
        res%status=0
        res%message='OK'
    end function

    subroutine normalize_columns(a)
        real(dp), intent(inout) :: a(:,:)
        real(dp) :: s
        integer :: j
        do j=1,size(a,2)
            s=maxval(abs(a(:,j)))
            if (s<=0.0_dp) cycle
            a(:,j)=a(:,j)/s
            s=norm2(a(:,j))
            a(:,j)=a(:,j)/s
        end do
    end subroutine

    logical function valid_data(y,mu) result(ok)
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: mu(:)
        ok=.false.
        if (size(y)<2 .or. size(y)/=size(mu)) return
        if (.not. all(ieee_is_finite(y)) .or. .not. all(ieee_is_finite(mu))) return
        if (any(y<0.0_dp) .or. any(y>max_count) .or. any(y/=anint(y))) return
        if (any(mu<min_mu) .or. any(mu>max_count)) return
        ok=.true.
    end function

    function test_poisson_dispersion(y,mu,statsmodels_compat) result(res)
        !! Seven Dean / Cameron-Trivedi tests of the Poisson variance function.
        real(dp), intent(in) :: y(:)   !! Observed integer-valued counts
        real(dp), intent(in) :: mu(:)  !! Fitted response means, not linear predictor
        logical, intent(in), optional :: statsmodels_compat !! Duplicate CT NB2 in NB1 slot (0.14.6)
        type(poisson_dispersion_results) :: res
        real(dp), allocatable :: r2(:),g(:),q(:),ones(:),var_y(:)
        real(dp) :: den
        integer :: n,j
        logical :: compat
        res%statistic=ieee_value(0.0_dp,ieee_quiet_nan)
        res%pvalue=res%statistic
        if (.not. valid_data(y,mu)) then
            res%message='Need matching counts and positive fitted means within supported range'
            return
        end if
        n=size(y)
        compat=.false.
        if (present(statsmodels_compat)) compat=statsmodels_compat
        r2=(y-mu)**2
        var_y=r2-y
        where (y==1.0_dp .and. mu<0.5_dp) var_y=mu*(mu-2.0_dp)
        g=var_y/mu
        den=sqrt2*norm2(mu)
        res%statistic(1)=sum(r2-mu)/den
        res%statistic(2)=sum(var_y)/den
        res%statistic(3)=sum(g)/sqrt(2.0_dp*real(n,dp))
        res%test_status(1:3)=0
        q=mu/maxval(mu)
        allocate(ones(n))
        ones=1.0_dp
        call ct_statistic(g,q,.false.,res%statistic(4),res%test_status(4))
        if (compat) then
            res%statistic(5)=res%statistic(4)
            res%test_status(5)=res%test_status(4)
        else
            call ct_statistic(g,ones,.false.,res%statistic(5),res%test_status(5))
        end if
        call ct_statistic(g,q,.true.,res%statistic(6),res%test_status(6))
        call ct_statistic(g,ones,.true.,res%statistic(7),res%test_status(7))
        do j=1,7
            if (res%test_status(j)==0) res%pvalue(j)=erfc(abs(res%statistic(j))/sqrt2)
        end do
        res%status=0
        res%message='OK'
        if (any(res%test_status/=0)) then
            res%status=2
            res%message='Some auxiliary regressions have zero variance or unit leverage'
        end if
    end function

    subroutine ct_statistic(g,q,robust,z,status)
        real(dp), intent(in) :: g(:)
        real(dp), intent(in) :: q(:)
        logical, intent(in) :: robust
        real(dp), intent(out) :: z
        integer, intent(out) :: status
        real(dp) :: ss,cross,den
        real(dp) :: e(size(g)),h(size(g))
        z=ieee_value(0.0_dp,ieee_quiet_nan)
        status=1
        ss=dot_product(q,q)
        cross=dot_product(q,g)
        e=g-q*(cross/ss)
        if (robust) then
            h=q*q/ss
            if (any(1.0_dp-h<=16.0_dp*epsilon(1.0_dp))) return
            den=norm2(q*e/(1.0_dp-h))
        else
            den=norm2(e)*sqrt(ss/real(size(g)-1,dp))
        end if
        if (den<=epsilon(1.0_dp)*norm2(g)*sqrt(ss)) return
        z=cross/den
        status=0
    end subroutine

    function test_poisson_zeros(y,mu,x) result(res)
        !! He et al. / Tang and Tang excess-zero count test, adjusted for fitted beta.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: x(:,:) !! Actual fitted Poisson design, including intercept if used
        type(poisson_zero_test_result) :: res
        real(dp), allocatable :: u(:,:),p(:),v(:),extra(:)
        integer :: rank,j
        logical :: ok
        if (.not. valid_data(y,mu)) then
            res%message='Invalid counts or fitted means'
            return
        end if
        call design_basis(x,mu,u,rank,ok)
        if (.not. ok) then
            res%message='Invalid or numerically unusable Poisson design'
            return
        end if
        res%rank_design=rank
        p=exp(-mu)
        ! Score contributions avoid cancellation for small means.
        res%score=sum(merge(-expm1_safe(-mu),-p,y==0.0_dp))
        v=sqrt(mu)*p
        call remove_projection(u,rank,v)
        ! V = ||(I-P_X)sqrt(mu)*p||^2 + sum[p*(1-p)-mu*p^2].
        ! The latter is positive and computed without cancellation near mu=0.
        allocate(extra(size(y)))
        do j=1,size(y)
            if (mu(j)<0.5_dp) then
                extra(j)=p(j)**2*expm1_minus_x(mu(j))
            else
                extra(j)=p(j)*(1.0_dp-(1.0_dp+mu(j))*p(j))
            end if
        end do
        res%variance=dot_product(v,v)+sum(extra)
        call finish_normal(res)
    end function

    function test_poisson_zeroinflation_broek(y,mu) result(res)
        !! van den Broek constant zero-modification score test.
        !! Requires a fitted Poisson model with an intercept (sum y = sum mu).
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: mu(:)
        type(poisson_zero_test_result) :: res
        if (.not. valid_data(y,mu)) then
            res%message='Invalid counts or fitted means'
            return
        end if
        if (any(mu>max_infl_mu)) then
            res%message='Zero-modification score test requires fitted means <= 600'
            return
        end if
        if (abs(sum(y-mu))>1.0e-7_dp*sum(mu)) then
            res%message='van den Broek test requires fitted means balanced by an intercept'
            return
        end if
        res%score=sum(merge(expm1_safe(mu),-1.0_dp,y==0.0_dp))
        res%variance=sum(expm1_minus_x(mu))
        call finish_normal(res)
    end function

    function test_poisson_zeroinflation_jh(y,mu,x,exog_infl,statsmodels_compat) result(res)
        !! Jansakul-Hinde score test for linear zero-modification covariates.
        real(dp), intent(in) :: y(:)
        real(dp), intent(in) :: mu(:)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in), optional :: exog_infl(:,:) !! Default: constant inflation
        logical, intent(in), optional :: statsmodels_compat !! Use number of columns rather than rank as df
        type(poisson_inflation_test_result) :: res
        real(dp), allocatable :: u(:,:),z(:,:),b(:,:),score(:),v(:),w(:),a(:)
        real(dp) :: scale
        integer :: n,k,j,rank
        logical :: ok
        if (.not. valid_data(y,mu)) then
            res%message='Invalid counts or fitted means'
            return
        end if
        if (any(mu>max_infl_mu)) then
            res%message='Zero-modification score test requires fitted means <= 600'
            return
        end if
        call design_basis(x,mu,u,rank,ok)
        if (.not. ok) then
            res%message='Invalid or numerically unusable Poisson design'
            return
        end if
        res%rank_design=rank
        n=size(y)
        if (present(exog_infl)) then
            k=size(exog_infl,2)
            if (size(exog_infl,1)/=n .or. k<1 .or. k>n) then
                res%message='Invalid inflation design shape'
                return
            end if
            if (.not. all(ieee_is_finite(exog_infl))) then
                res%message='Nonfinite inflation design'
                return
            end if
            z=exog_infl
        else
            k=1
            allocate(z(n,1))
            z=1.0_dp
        end if
        w=sqrt(expm1_minus_x(mu))
        a=merge(expm1_safe(mu),-1.0_dp,y==0.0_dp)
        allocate(b(2*n,k),score(k),v(n))
        ! Efficient information factor: stack residualized sqrt(mu)*Z and
        ! sqrt(expm1(mu)-mu)*Z. This avoids a cancellation-prone Schur complement.
        do j=1,k
            scale=maxval(abs(z(:,j)))
            if (scale>0.0_dp) z(:,j)=z(:,j)/scale
            v=sqrt(mu)*z(:,j)
            call remove_projection(u,rank,v)
            b(1:n,j)=v
            b(n+1:2*n,j)=w*z(:,j)
            scale=norm2(b(:,j))
            if (scale>0.0_dp) then
                b(:,j)=b(:,j)/scale
                score(j)=dot_product(z(:,j)/scale,a)
            else
                score(j)=0.0_dp
            end if
        end do
        call pivoted_basis(b,res%rank_score,score)
        if (res%rank_score==0) then
            res%message='Inflation design has zero information rank'
            return
        end if
        res%df=res%rank_score
        if (present(statsmodels_compat)) then
            if (statsmodels_compat) res%df=k
        end if
        res%statistic=dot_product(score(1:res%rank_score),score(1:res%rank_score))
        if (.not. ieee_is_finite(res%statistic)) then
            res%message='Nonfinite inflation statistic'
            return
        end if
        if (res%statistic>max(1.0e6_dp,100.0_dp*real(res%df,dp))) then
            res%pvalue=0.0_dp
        else
            res%pvalue=gammaincc(0.5_dp*real(res%df,dp),0.5_dp*res%statistic)
        end if
        res%status=0
        res%message='OK'
    end function

    subroutine design_basis(x,mu,u,rank,ok)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: mu(:)
        real(dp), allocatable, intent(out) :: u(:,:)
        integer, intent(out) :: rank
        logical, intent(out) :: ok
        real(dp) :: scale
        integer :: n,k,j
        ok=.false.
        rank=0
        n=size(mu); k=size(x,2)
        if (size(x,1)/=n .or. k<1 .or. k>=n) return
        if (.not. all(ieee_is_finite(x))) return
        allocate(u(n,k))
        do j=1,k
            scale=maxval(abs(x(:,j)))
            u(:,j)=0.0_dp
            if (scale>0.0_dp) u(:,j)=sqrt(mu)*(x(:,j)/scale)
            scale=norm2(u(:,j))
            if (scale>0.0_dp) u(:,j)=u(:,j)/scale
        end do
        call pivoted_basis(u,rank)
        ok=rank>0
    end subroutine

    subroutine pivoted_basis(a,rank,score)
        !! Rank-revealing, twice-reorthogonalized modified Gram-Schmidt on
        !! unit-norm columns. The same column operations transform the score
        !! into orthonormal coordinates, so its squared norm is the LM test.
        real(dp), intent(inout) :: a(:,:)
        integer, intent(out) :: rank
        real(dp), intent(inout), optional :: score(:)
        real(dp), allocatable :: tmp(:)
        real(dp) :: best,nrm,c,ts
        integer :: j,l,i,pivot,pass,k
        k=size(a,2)
        allocate(tmp(size(a,1)))
        rank=0
        do j=1,k
            best=0.0_dp; pivot=j
            do l=j,k
                nrm=norm2(a(:,l))
                if (nrm>best) then
                    best=nrm; pivot=l
                end if
            end do
            if (best<=rank_tol) exit
            if (pivot/=j) then
                tmp=a(:,j); a(:,j)=a(:,pivot); a(:,pivot)=tmp
                if (present(score)) then
                    ts=score(j); score(j)=score(pivot); score(pivot)=ts
                end if
            end if
            do pass=1,2
                do i=1,j-1
                    c=dot_product(a(:,i),a(:,j))
                    a(:,j)=a(:,j)-c*a(:,i)
                    if (present(score)) score(j)=score(j)-c*score(i)
                end do
            end do
            nrm=norm2(a(:,j))
            if (nrm<=rank_tol) exit
            a(:,j)=a(:,j)/nrm
            if (present(score)) score(j)=score(j)/nrm
            rank=j
            do l=j+1,k
                do pass=1,2
                    c=dot_product(a(:,j),a(:,l))
                    a(:,l)=a(:,l)-c*a(:,j)
                    if (present(score)) score(l)=score(l)-c*score(j)
                end do
            end do
        end do
    end subroutine

    subroutine remove_projection(u,rank,v)
        real(dp), intent(in) :: u(:,:)
        integer, intent(in) :: rank
        real(dp), intent(inout) :: v(:)
        integer :: j,pass
        do pass=1,2
            do j=1,rank
                v=v-u(:,j)*dot_product(u(:,j),v)
            end do
        end do
    end subroutine

    pure elemental function expm1_minus_x(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: v
        integer :: j
        if (x<0.5_dp) then
            v=1.0_dp
            do j=20,3,-1
                v=1.0_dp+v*x/real(j,dp)
            end do
            v=0.5_dp*x*x*v
        else
            v=expm1_safe(x)-x
        end if
    end function

    subroutine finish_normal(res)
        type(poisson_zero_test_result), intent(inout) :: res
        if (res%variance<=0.0_dp .or. .not. ieee_is_finite(res%variance)) then
            res%message='Zero or nonfinite score variance'
            return
        end if
        res%statistic=res%score/sqrt(res%variance)
        if (abs(res%statistic)>sqrt(huge(1.0_dp))) then
            res%chi2=ieee_value(0.0_dp,ieee_positive_inf)
        else
            res%chi2=res%statistic**2
        end if
        res%pvalue=erfc(abs(res%statistic)/sqrt2)
        res%pvalue_chi2=res%pvalue
        res%pvalue_smaller=0.5_dp*erfc(res%statistic/sqrt2)
        res%pvalue_larger=0.5_dp*erfc(-res%statistic/sqrt2)
        res%pvalue_excess=res%pvalue_smaller
        res%pvalue_deficit=res%pvalue_larger
        res%status=0
        res%message='OK'
    end subroutine
end module statsmodels_poisson_diagnostics
