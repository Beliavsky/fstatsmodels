! SPDX-License-Identifier: MIT
program test_glm_robust
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_binomial, glm_poisson, glm_results
    implicit none
    type(glm_results) :: fit, ref, other
    real(dp), allocatable :: y(:,:), x(:,:), off(:), expo(:), fw(:), vw(:), nt(:), beta(:), cov(:,:,:)
    integer, allocatable :: g1(:),g2(:),idx(:)
    integer :: u,cases,id,n,k,kp,add,mode,fam,i,j,m,checks,replications,hcidx,equivalence,negative_diagonals
    real(dp) :: err,maxerr,denom
    character(len=7), parameter :: ct(10)=[character(len=7):: 'HC0','HC1','HC2','HC3','HAC','HAC', &
        'cluster','cluster','cluster','cluster']
    integer, parameter :: ref_idx(10)=[1,1,1,1,2,3,4,5,6,7]
    checks=0; maxerr=0.0_dp; replications=0; equivalence=0; negative_diagonals=0
    open(newunit=u,file='test/fixtures/glm_robust_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) fam,n,k,kp,add,mode
        allocate(y(n,2),x(n,k),off(n),expo(n),fw(n),vw(n),nt(n),g1(n),g2(n),beta(kp),cov(kp,kp,7))
        read(u,*) y(:,1)
        read(u,*) y(:,2)
        read(u,*) off
        read(u,*) expo
        read(u,*) fw
        read(u,*) vw
        read(u,*) nt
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
        if (maxval(abs(ref%params-beta))>2.0e-8_dp) error stop 'parameters'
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
                    negative_diagonals=negative_diagonals+1
                    if (.not.ieee_is_nan(fit%bse(i)).or..not.ieee_is_nan(fit%zvalues(i)).or. &
                        .not.ieee_is_nan(fit%pvalues(i))) error stop 'negative variance should yield NaN'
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
        if (all(fw==anint(fw))) then
            allocate(idx(nint(sum(fw))))
            j=0
            do i=1,n
                idx(j+1:j+nint(fw(i)))=i
                j=j+nint(fw(i))
            end do
            other=run_fit(y(idx,:),x(idx,:),off(idx),expo(idx),spread(1.0_dp,1,size(idx)),vw(idx),'HC0')
            if (other%status/=0) error stop 'replication HC0 failed'
            call check_cov(other%cov_params,fit%cov_params)
            fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1,correct=.false.)
            other=run_fit(y(idx,:),x(idx,:),off(idx),expo(idx),spread(1.0_dp,1,size(idx)),vw(idx),'cluster', &
                groups=g1(idx),correct=.false.)
            if (other%status/=0) error stop 'replication cluster failed'
            call check_cov(other%cov_params,fit%cov_params)
            replications=replications+2
            deallocate(idx)
        end if
        ! Equivalent response representations must have identical score covariance.
        if (fam==1.or.fam==3) then
            do m=1,3
                select case(m)
                case(1); fit=run_fit(y,x,off,expo,fw,vw,'HC0')
                case(2); fit=run_fit(y,x,off,expo,fw,vw,'HAC',lags=3)
                case(3); fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1,groups2=g2)
                end select
                if (fam==1) then
                    other=glm_binomial(y(:,1)/nt,x,add_intercept=add==1,offset=off, &
                        freq_weights=fw,var_weights=vw*nt,cov_type=fit%cov_type, &
                        hac_lags=3,groups=g1,groups2=g2)
                else
                    other=glm_poisson(y(:,1)/expo,x,add_intercept=add==1,offset=off, &
                        freq_weights=fw,var_weights=vw*expo,cov_type=fit%cov_type, &
                        hac_lags=3,groups=g1,groups2=g2)
                end if
                if (fit%status/=0.or.other%status/=0) error stop 'equivalent fit failed'
                call check_cov(other%cov_params,fit%cov_params)
                equivalence=equivalence+1
            end do
        end if
        if (all(fw==1.0_dp).and.all(vw==1.0_dp)) then
            select case(fam)
            case(0)
                other=glm_binomial(y(:,1),x,add_intercept=add==1,offset=off,cov_type='hc0')
            case(1)
                other=glm_binomial(y,x,add_intercept=add==1,offset=off,cov_type='hc0')
            case default
                other=glm_poisson(y(:,1),x,add_intercept=add==1,offset=off,exposure=expo,cov_type='hc0')
            end select
            if (other%status/=0.or.other%cov_type/='HC0') error stop 'omitted weight arguments'
            call check_cov(other%cov_params,cov(:,:,1))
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
            fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1,groups2=g2(:n-1))
            if (fit%status==0) error stop 'accepted invalid second group shape'
            fit=run_fit(y,x,off,expo,fw,vw,'cluster',groups=g1,groups2=spread(0,1,n))
            if (fit%status==0) error stop 'accepted one cluster in second dimension'
            fit=glm_binomial(y(:,1),x(:,:0),offset=off,cov_type='HAC',hac_lags=3)
            if (fit%status/=0.or.size(fit%cov_params)/=0) error stop 'offset-only covariance'
        end if
        deallocate(y,x,off,expo,fw,vw,nt,g1,g2,beta,cov)
    end do
    close(u)
    print *, 'Robust GLM: datasets=',cases,' reference covariance configurations=',10*cases, &
        ' replication checks=',replications,' covariance elements=',checks,' max scaled error=',maxerr
    print *, 'equivalent representations=',equivalence,' negative variances checked=',negative_diagonals
contains
    function run_fit(yy,xx,oo,ee,ff,vv,covtype,lags,groups,correct,groups2,kern) result(r)
        real(dp), intent(in) :: yy(:,:),xx(:,:),oo(:),ee(:),ff(:),vv(:)
        character(len=*), intent(in) :: covtype
        character(len=*), intent(in), optional :: kern
        integer, intent(in), optional :: lags,groups(:),groups2(:)
        logical, intent(in), optional :: correct
        type(glm_results) :: r
        select case(fam)
        case(0,2)
            r=glm_binomial(yy(:,1),xx,add_intercept=add==1,offset=oo, &
                freq_weights=ff,var_weights=vv,cov_type=covtype,hac_lags=lags,groups=groups, &
                use_correction=correct,groups2=groups2,kernel=kern)
        case(1)
            r=glm_binomial(yy,xx,add_intercept=add==1,offset=oo, &
                freq_weights=ff,var_weights=vv,cov_type=covtype,hac_lags=lags,groups=groups, &
                use_correction=correct,groups2=groups2,kernel=kern)
        case default
            r=glm_poisson(yy(:,1),xx,add_intercept=add==1,offset=oo,exposure=ee, &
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
end program test_glm_robust
