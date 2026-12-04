! SPDX-License-Identifier: MIT
program test_glm_power_robust
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_gamma, glm_inverse_gaussian, glm_gamma_log, &
        glm_inverse_gaussian_log, glm_tweedie_log, glm_power_results
    implicit none
    type(glm_power_results) :: fit, ref, other
    real(dp), allocatable :: y(:), x(:,:), off(:), expo(:), fw(:), vw(:), beta(:), cov(:,:,:)
    integer, allocatable :: g1(:),g2(:),idx(:)
    integer :: u,cases,id,n,k,kp,add,mode,fam,code,i,j,m,checks,replications,hcidx
    real(dp) :: p,err,maxerr,denom
    character(len=20) :: link
    character(len=7), parameter :: ct(10)=[character(len=7):: 'HC0','HC1','HC2','HC3','HAC','HAC', &
        'cluster','cluster','cluster','cluster']
    integer, parameter :: ref_idx(10)=[1,1,1,1,2,3,4,5,6,7]
    checks=0; maxerr=0.0_dp; replications=0
    open(newunit=u,file='test/fixtures/glm_power_robust_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) fam,code,n,k,kp,add,mode,p
        select case(code)
        case(0); link='log'
        case(1); link='inverse'
        case(2); link='identity'
        case(3); link='inverse_squared'
        end select
        allocate(y(n),x(n,k),off(n),expo(n),fw(n),vw(n),g1(n),g2(n),beta(kp),cov(kp,kp,7))
        read(u,*) y
        read(u,*) off
        read(u,*) expo
        read(u,*) fw
        read(u,*) vw
        read(u,*) g1
        read(u,*) g2
        do i=1,n
            read(u,*) x(i,:)
        end do
        read(u,*) beta
        do m=1,7
            do i=1,kp
                read(u,*) cov(i,:,m)
            end do
        end do
        ref=run_fit(y,x,off,expo,fw,vw,'nonrobust')
        if (ref%status/=0) error stop 'baseline fit failed'
        do m=1,10
            select case(m)
            case(1:4); fit=run_fit(y,x,off,expo,fw,vw,trim(ct(m)))
            case(5); fit=run_fit(y,x,off,expo,fw,vw,'HAC',lags=3)
            case(6); fit=run_fit(y,x,off,expo,fw,vw,'HAC',lags=3,correct=.true.,kern='uniform')
            case(7); fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1)
            case(8); fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1,correct=.false.)
            case(9); fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1,groups2=g2)
            case(10); fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1,groups2=g2,correct=.false.)
            end select
            if (fit%status/=0) then
                print *, id,m,trim(fit%message)
                error stop 'robust fit failed'
            end if
            if (fit%cov_type/=ct(m)) error stop 'covariance type'
            if (m==5.or.m==6) then
                if (fit%hac_lags/=3) error stop 'HAC metadata'
            else if (m==7.or.m==8) then
                if (fit%n_clusters/=13) error stop 'cluster count'
            else if (m>=9) then
                if (fit%n_clusters/=11) error stop 'two-way cluster count'
            end if
            hcidx=ref_idx(m)
            call check_cov(fit%cov_params,cov(:,:,hcidx))
            if (any(fit%params/=ref%params).or.fit%scale/=ref%scale.or. &
                any(fit%fittedvalues/=ref%fittedvalues)) error stop 'robust changed point fit'
            do i=1,kp
                if (cov(i,i,hcidx)<0.0_dp) then
                    if (.not.ieee_is_nan(fit%bse(i))) error stop 'negative variance should yield NaN'
                else if (cov(i,i,hcidx)>0.0_dp) then
                    err=abs(fit%bse(i)/sqrt(cov(i,i,hcidx))-1.0_dp)
                    if (err>1.0e-6_dp) error stop 'standard error'
                    if (abs(fit%pvalues(i)-erfc(abs(fit%params(i)/fit%bse(i))/sqrt(2.0_dp)))>1.0e-13_dp) &
                        error stop 'pvalue'
                end if
            end do
        end do
        fit=run_fit(y,x,off,expo,fw,vw,'HC0')
        other=run_fit(y,x,off,expo,fw,vw,'HAC',lags=0)
        call check_cov(other%cov_params,fit%cov_params)
        if (mode==0.or.mode==2) then
            allocate(idx(nint(sum(fw))))
            j=0
            do i=1,n
                idx(j+1:j+nint(fw(i)))=i
                j=j+nint(fw(i))
            end do
            other=run_fit(y(idx),x(idx,:),off(idx),expo(idx),spread(1.0_dp,1,size(idx)),vw(idx),'HC0')
            if (other%status/=0) error stop 'replication HC0 failed'
            call check_cov(other%cov_params,fit%cov_params)
            fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1,correct=.false.)
            other=run_fit(y(idx),x(idx,:),off(idx),expo(idx),spread(1.0_dp,1,size(idx)),vw(idx),'cluster', &
                groups=g1(idx),correct=.false.)
            if (other%status/=0) error stop 'replication cluster failed'
            call check_cov(other%cov_params,fit%cov_params)
            replications=replications+2
            deallocate(idx)
        end if
        if (code==0.and.fam/=4) then
            if (fam==2) then
                fit=glm_gamma_log(y,x,add_intercept=add==1,offset=off,exposure=expo, &
                    freq_weights=fw,var_weights=vw,cov_type='HC0')
            else
                fit=glm_inverse_gaussian_log(y,x,add_intercept=add==1,offset=off,exposure=expo, &
                    freq_weights=fw,var_weights=vw,cov_type='HC0')
            end if
            if (fit%status/=0) error stop 'legacy log wrapper failed'
            call check_cov(fit%cov_params,cov(:,:,1))
        end if
        if (id==1) then
            fit=run_fit(y,x,off,expo,fw,vw,'wrong')
            if (fit%status==0) error stop 'accepted invalid type'
            fit=run_fit(y,x,off,expo,fw,vw,'HAC')
            if (fit%status==0) error stop 'accepted absent lag'
            fit=run_fit(y,x,off,expo,fw,vw,'HAC',lags=n)
            if (fit%status==0) error stop 'accepted invalid lag'
            fit=run_fit(y,x,off,expo,fw,vw,'cluster')
            if (fit%status==0) error stop 'accepted absent groups'
            fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=spread(1,1,n))
            if (fit%status==0) error stop 'accepted one cluster'
            fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1(:n-1))
            if (fit%status==0) error stop 'accepted invalid group shape'
            fit=run_fit(y,x,off,expo,fw,vw,'HAC',lags=2,kern='wrong')
            if (fit%status==0) error stop 'accepted invalid kernel'
        end if
        deallocate(y,x,off,expo,fw,vw,g1,g2,beta,cov)
    end do
    close(u)
    print *, 'Robust GLM: datasets=',cases,' direct covariance configurations=',10*cases, &
        ' replication checks=',replications,' covariance elements=',checks,' max scaled error=',maxerr
contains
    function run_fit(yy,xx,oo,ee,ff,vv,covtype,lags,groups,correct,groups2,kern) result(r)
        real(dp), intent(in) :: yy(:),xx(:,:),oo(:),ee(:),ff(:),vv(:)
        character(len=*), intent(in) :: covtype
        character(len=*), intent(in), optional :: kern
        integer, intent(in), optional :: lags,groups(:),groups2(:)
        logical, intent(in), optional :: correct
        type(glm_power_results) :: r
        real(dp), allocatable :: ex(:)
        if (code==0) ex=ee
        select case(fam)
        case(2)
            r=glm_gamma(yy,xx,link=link,add_intercept=add==1,offset=oo,exposure=ex, &
                freq_weights=ff,var_weights=vv,cov_type=covtype,hac_lags=lags,groups=groups, &
                use_correction=correct,groups2=groups2,kernel=kern)
        case(3)
            r=glm_inverse_gaussian(yy,xx,link=link,add_intercept=add==1,offset=oo,exposure=ex, &
                freq_weights=ff,var_weights=vv,cov_type=covtype,hac_lags=lags,groups=groups, &
                use_correction=correct,groups2=groups2,kernel=kern)
        case(4)
            r=glm_tweedie_log(yy,xx,p,add_intercept=add==1,offset=oo,exposure=ex, &
                freq_weights=ff,var_weights=vv,cov_type=covtype,hac_lags=lags,groups=groups, &
                use_correction=correct,groups2=groups2,kernel=kern)
        end select
    end function run_fit
    subroutine check_cov(actual,expected)
        real(dp), intent(in) :: actual(:,:),expected(:,:)
        if (.not.all(ieee_is_finite(actual))) error stop 'nonfinite covariance'
        denom=max(maxval(abs(expected)),tiny(1.0_dp))
        err=maxval(abs(actual-expected))/denom
        if (err>2.0e-7_dp) then
            print *, id,m,err,actual,expected
            error stop 'covariance mismatch'
        end if
        maxerr=max(maxerr,err); checks=checks+size(actual)
    end subroutine check_cov
end program test_glm_power_robust
