! SPDX-License-Identifier: MIT
! General GLM score factors, rank projection, and componentwise score tests.
module statsmodels_glm_score_core
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels_glm_influence, only: inverse_link, inverse_spd
    use scifort_incomplete_gamma, only: gammaincc
    implicit none
    private
    integer, parameter :: dp=real64
    real(dp), parameter :: rank_tol=1.0e-12_dp
    public :: glm_score_test_result, glm_score_test_from_eta, weighted_columns, orthogonalize

    type :: glm_score_test_result
        real(dp) :: statistic=0.0_dp, pvalue=1.0_dp, null_score_norm=0.0_dp
        integer :: df=0, rank_null=0, rank_full=0, null_fit_status=-1
        integer :: status=1 ! 0 success; 1 invalid; 2 null fit; 3 no tested directions; 4 singular covariance
        character(len=8) :: hypothesis='joint'
        real(dp), allocatable :: separate_statistic(:), separate_pvalue(:)
        character(len=12) :: cov_type='nonrobust'
        character(len=160) :: message='Not evaluated'
        real(dp), allocatable :: null_params(:), fittedvalues(:)
        real(dp), allocatable :: efficient_score(:), score_covariance(:,:)
    end type
contains
    function glm_score_test_from_eta(y,eta,nuisance,exog_extra,family,link,scale, &
        freq_weights,var_weights,n_trials,variance_power,link_power,nb_alpha,cov_type,observed, &
        statsmodels_compat,hypothesis,separate_design) result(res)
        !! Joint efficient-score test at a restricted predictor, including arbitrary linear restrictions
        !! represented by nuisance directions. Use full alternative design for exog_extra in that case.
        !! EIM whitening handles rank and units; observed information may have negative individual factors.
        real(dp), intent(in) :: y(:),eta(:),nuisance(:,:),exog_extra(:,:),scale
        character(len=*), intent(in) :: family,link
        real(dp), intent(in), optional :: freq_weights(:),var_weights(:),n_trials(:),variance_power,link_power,nb_alpha
        character(len=*), intent(in), optional :: cov_type
        logical, intent(in), optional :: observed,statsmodels_compat
        character(len=*), intent(in), optional :: hypothesis
        real(dp), intent(in), optional :: separate_design(:,:)
        type(glm_score_test_result) :: res
        real(dp), allocatable :: fw(:),vw(:),nt(:),w(:),r(:),ratio(:),mu(:),u(:,:),v(:,:),b(:,:), &
            h(:,:),hi(:,:),hn(:,:),p(:,:),scores(:,:),s(:),cov(:,:),ci(:,:),tmp(:,:)
        real(dp) :: nan,a,lp,vp,d1,d2,var,dv,m,weight,raw,denom,colscale
        integer :: n,i,j,k,kn,kf,pass,istat
        logical :: obs,robust,compat,ok,separate
        character(len=24) :: lnk
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        res%statistic=nan; res%pvalue=nan
        n=size(y)
        res%message='Invalid GLM score-test response, predictor, scale or designs'
        if (n<3.or.size(eta)/=n.or.size(nuisance,1)/=n.or.size(exog_extra,1)/=n) return
        if (.not.all(ieee_is_finite(y)).or..not.all(ieee_is_finite(eta)).or. &
            .not.all(ieee_is_finite(nuisance)).or..not.all(ieee_is_finite(exog_extra))) return
        if (.not.ieee_is_finite(scale).or.scale<=0.0_dp) return
        obs=.true.; robust=.false.; compat=.true.
        if (present(observed)) obs=observed
        if (present(statsmodels_compat)) compat=statsmodels_compat
        if (present(cov_type)) then
            select case(cov_type)
            case('nonrobust')
            case('HC0','hc0'); robust=.true.; res%cov_type='HC0'
            case default
                res%message='cov_type must be nonrobust or HC0'; return
            end select
        end if
        separate=.false.
        if (present(hypothesis)) then
            select case(hypothesis)
            case('joint')
            case('separate'); separate=.true.
            case default
                res%message='hypothesis must be joint or separate'; return
            end select
        end if
        if (separate.and.robust) then
            res%message='Separate scores require nonrobust covariance'; return
        end if
        if (present(separate_design)) then
            if (size(separate_design,1)/=n.or..not.all(ieee_is_finite(separate_design))) return
        end if
        lnk=link
        select case(lnk)
        case('identity'); lnk='ident'
        case('inverse','inverse_power'); lnk='inv'
        case('inverse_squared'); lnk='invsq'
        case('cauchy'); lnk='cauchit'
        case('canonical','nbinom'); lnk='negative_binomial'
        case('log-complement','log_complement'); lnk='logc'
        end select
        select case(family)
        case('gaussian'); ok=lnk=='ident'.or.lnk=='log'.or.lnk=='inv'
        case('binomial'); ok=any(lnk==[character(len=24)::'logit','probit','cloglog','loglog','cauchit','ident','log','logc'])
        case('poisson'); ok=lnk=='log'.or.lnk=='ident'.or.lnk=='sqrt'
        case('gamma'); ok=lnk=='log'.or.lnk=='ident'.or.lnk=='inv'
        case('inverse_gaussian'); ok=lnk=='log'.or.lnk=='ident'.or.lnk=='inv'.or.lnk=='invsq'
        case('negative_binomial')
            ok=any(lnk==[character(len=24)::'log','ident','cloglog','negative_binomial','power','sqrt','inv','invsq'])
        case('tweedie'); ok=any(lnk==[character(len=24)::'log','ident','sqrt','inv','invsq','power'])
        case default; ok=.false.
        end select
        res%message='Unsupported GLM family or link'; if (.not.ok) return
        a=1.0_dp; lp=1.0_dp; vp=1.5_dp
        if (present(nb_alpha)) a=nb_alpha
        if (present(link_power)) lp=link_power
        if (present(variance_power)) vp=variance_power
        res%message='Invalid dispersion or link power'
        if (.not.ieee_is_finite(a).or.a<=0.0_dp.or..not.ieee_is_finite(vp).or.vp<0.0_dp.or.vp>4.0_dp) return
        if (lnk=='power') then
            if (.not.ieee_is_finite(lp).or.abs(lp)<1.0e-6_dp.or.abs(lp)>10.0_dp) return
            if (family=='tweedie'.and.(abs(lp)<0.01_dp.or.abs(lp)>4.0_dp)) return
        end if
        allocate(fw(n),vw(n),nt(n),w(n),r(n),ratio(n),mu(n))
        fw=1.0_dp; vw=1.0_dp; nt=1.0_dp
        res%message='Invalid observation weights or trial counts'
        if (present(freq_weights)) then
            if (size(freq_weights)/=n) return
            fw=freq_weights
        end if
        if (present(var_weights)) then
            if (size(var_weights)/=n) return
            vw=var_weights
        end if
        if (present(n_trials)) then
            if (size(n_trials)/=n.or.family/='binomial') return
            nt=n_trials
        end if
        if (.not.all(ieee_is_finite(fw)).or..not.all(ieee_is_finite(vw)).or..not.all(ieee_is_finite(nt))) return
        if (any(fw<0.0_dp).or.any(vw<=0.0_dp).or.any(nt<=0.0_dp).or.sum(fw)<=0.0_dp) return
        if (.not.ieee_is_finite(sum(fw))) return
        res%message='Invalid response or inverse-link domain'
        do i=1,n
            call inverse_link(eta(i),lnk,a,lp,m,d1,d2,ok)
            if (.not.ok) return
            if (family/='gaussian'.and.m<=0.0_dp) return
            select case(family)
            case('gaussian'); var=1.0_dp; dv=0.0_dp
            case('binomial')
                if (m>=1.0_dp.or.y(i)<0.0_dp.or.y(i)>1.0_dp) return
                var=m*(1.0_dp-m); dv=1.0_dp-2.0_dp*m
            case('poisson')
                if (y(i)<0.0_dp) return
                var=m; dv=1.0_dp
            case('gamma')
                if (y(i)<=0.0_dp) return
                var=m*m; dv=2.0_dp*m
            case('inverse_gaussian')
                if (y(i)<=0.0_dp) return
                var=m**3; dv=3.0_dp*m*m
            case('negative_binomial')
                if (y(i)<0.0_dp) return
                var=m*(1.0_dp+a*m); dv=1.0_dp+2.0_dp*a*m
            case('tweedie')
                if (y(i)<0.0_dp.or.(vp>=2.0_dp.and.y(i)<=0.0_dp)) return
                var=m**vp; dv=vp*var/m
            end select
            if (.not.ieee_is_finite(var).or.var<=0.0_dp) return
            mu(i)=m
            w(i)=0.0_dp; r(i)=0.0_dp; ratio(i)=1.0_dp
            if (fw(i)==0.0_dp) cycle
            weight=fw(i)*vw(i)*nt(i)/scale
            raw=y(i)-m
            w(i)=sqrt(weight/var)*abs(d1)
            r(i)=sqrt(weight/var)*raw*sign(1.0_dp,d1)
            if (obs) ratio(i)=1.0_dp-raw*(d2/d1**2-dv/var)
        end do
        res%message='Nonfinite score or information factor'
        if (.not.all(ieee_is_finite(w)).or..not.all(ieee_is_finite(r)).or..not.all(ieee_is_finite(ratio))) return
        if (maxval(w)<=0.0_dp) return
        res%fittedvalues=mu
        call weighted_columns(nuisance,w,u)
        call orthogonalize(u,kn)
        res%rank_null=kn
        if (kn>0) res%null_score_norm=norm2(matmul(transpose(u(:,:kn)),r))
        if (res%null_score_norm>1.0e-6_dp*(1.0_dp+norm2(r))) then
            res%status=2; res%message='Restricted predictor does not satisfy nuisance score equations'; return
        end if
        if (separate) then
            ! Upstream separate-score tests standardize each ORIGINAL score
            ! component by its own information diagonal, not a Schur complement.
            ! Use scaled columns to avoid squaring large design values.
            if (present(separate_design)) then
                tmp=separate_design
            else
                allocate(tmp(n,size(nuisance,2)+size(exog_extra,2)))
                tmp(:,:size(nuisance,2))=nuisance
                tmp(:,size(nuisance,2)+1:)=exog_extra
            end if
            k=size(tmp,2)
            res%hypothesis='separate'
            if (k==0) then
                res%status=3; res%message='No score components'; return
            end if
            allocate(res%separate_statistic(k),res%separate_pvalue(k))
            res%separate_statistic=nan; res%separate_pvalue=nan
            do j=1,k
                colscale=maxval(abs(tmp(:,j)))
                if (colscale<=0.0_dp) cycle
                tmp(:,j)=(tmp(:,j)/colscale)*w
                colscale=maxval(abs(tmp(:,j)))
                if (colscale<=0.0_dp) cycle
                tmp(:,j)=tmp(:,j)/colscale
                denom=dot_product(tmp(:,j)*ratio,tmp(:,j))
                if (denom<=0.0_dp.or..not.ieee_is_finite(denom)) cycle
                raw=dot_product(tmp(:,j),r)/sqrt(denom)
                if (.not.ieee_is_finite(raw)) cycle
                res%separate_statistic(j)=raw
                res%separate_pvalue(j)=erfc(abs(raw)/sqrt(2.0_dp))
            end do
            if (.not.any(ieee_is_finite(res%separate_statistic))) then
                res%status=4; res%message='No positive information diagonals'; return
            end if
            res%status=0; res%message='OK (undefined components are NaN)'; return
        end if
        call weighted_columns(exog_extra,w,v)
        do j=1,size(v,2)
            do pass=1,2
                v(:,j)=v(:,j)-matmul(u(:,:kn),matmul(transpose(u(:,:kn)),v(:,j)))
            end do
        end do
        call orthogonalize(v,k)
        kf=kn+k; res%df=k; res%rank_full=kf
        if (k==0.or.kf>=n.or.real(kf,dp)>=sum(fw)) then
            res%status=3; res%message='No identifiable tested directions or positive residual df'; return
        end if
        allocate(b(n,kf),h(kf,kf),hi(kf,kf),p(k,kn),hn(kn,kn),cov(k,k),ci(k,k))
        b(:,:kn)=u(:,:kn); b(:,kn+1:)=v(:,:k)
        h=matmul(transpose(b),b*spread(ratio,2,kf))
        h=0.5_dp*(h+transpose(h))
        call inverse_spd(h,hi,istat)
        if (istat/=0) then
            res%status=4; res%message='Full information not positive definite; try observed=.false.'; return
        end if
        if (kn>0) then
            call inverse_spd(h(:kn,:kn),hn,istat)
            if (istat/=0) then
                res%status=4; res%message='Singular nuisance information'; return
            end if
            p=matmul(h(kn+1:,:kn),hn)
        end if
        ! Project the per-row score using the chosen information, not the score covariance.
        tmp=b(:,kn+1:)-matmul(b(:,:kn),transpose(p))
        scores=tmp*spread(r,2,k)
        s=sum(scores,dim=1)
        res%efficient_score=s
        if (robust) then
            if (compat) scores=scores-spread(s/real(n,dp),1,n)
            cov=matmul(transpose(scores),scores)
            if (compat) cov=cov*real(n,dp)/real(n-1,dp)
        else
            cov=h(kn+1:,kn+1:)-matmul(p,h(:kn,kn+1:))
        end if
        cov=0.5_dp*(cov+transpose(cov))
        res%score_covariance=cov
        call inverse_spd(cov,ci,istat)
        if (istat/=0) then
            res%status=4; res%message='Singular efficient score covariance'; return
        end if
        res%statistic=dot_product(s,matmul(ci,s))
        if (.not.ieee_is_finite(res%statistic).or.res%statistic<0.0_dp) then
            res%status=4; res%message='Invalid score statistic'; return
        end if
        res%pvalue=gammaincc(0.5_dp*real(k,dp),0.5_dp*res%statistic)
        res%status=0; res%message='OK'
    end function

    subroutine weighted_columns(x,w,a)
        real(dp), intent(in) :: x(:,:)
        real(dp), intent(in) :: w(:)
        real(dp), allocatable, intent(out) :: a(:,:)
        real(dp) :: scale,length
        integer :: j
        allocate(a(size(x,1),size(x,2)))
        a=0.0_dp
        do j=1,size(x,2)
            scale=maxval(abs(x(:,j)))
            if (scale<=0.0_dp) cycle
            a(:,j)=(x(:,j)/scale)*(w/maxval(w))
            length=norm2(a(:,j))
            if (length>0.0_dp) a(:,j)=a(:,j)/length
        end do
    end subroutine

    subroutine orthogonalize(a,rank)
        !! Pivoted twice-reorthogonalized Gram-Schmidt on prescaled columns.
        !! Do not rescale residual columns after nuisance projection.
        real(dp), intent(inout) :: a(:,:)
        integer, intent(out) :: rank
        real(dp), allocatable :: tmp(:)
        real(dp) :: best,length
        integer :: j,l,pivot,pass,h
        allocate(tmp(size(a,1)))
        rank=0
        do j=1,min(size(a,1),size(a,2))
            best=0.0_dp
            pivot=j
            do l=j,size(a,2)
                length=norm2(a(:,l))
                if (length>best) then
                    best=length
                    pivot=l
                end if
            end do
            if (best<=rank_tol) exit
            tmp=a(:,j)
            a(:,j)=a(:,pivot)
            a(:,pivot)=tmp
            do pass=1,2
                do h=1,j-1
                    a(:,j)=a(:,j)-a(:,h)*dot_product(a(:,h),a(:,j))
                end do
            end do
            length=norm2(a(:,j))
            if (length<=rank_tol) exit
            a(:,j)=a(:,j)/length
            rank=j
            do l=j+1,size(a,2)
                do pass=1,2
                    a(:,l)=a(:,l)-a(:,j)*dot_product(a(:,j),a(:,l))
                end do
            end do
        end do
    end subroutine
end module statsmodels_glm_score_core
