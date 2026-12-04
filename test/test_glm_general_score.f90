! SPDX-License-Identifier: MIT
program test_glm_general_score
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels, only: glm_score_test_result, glm_score_test_general, glm_score_test_from_eta
    implicit none
    integer :: unit,ncases,ic,n,k,m,mode,j,l,i,checks,standalone,refits,duplicates,total_cases,ifile
    character(len=80), parameter :: files(2)=[character(len=80) :: &
        'test/fixtures/glm_general_score_reference.dat', 'test/fixtures/glm_general_score_constrained_reference.dat']
    real(dp) :: phi,vp,lp,alpha,err,max_standalone,max_refit
    real(dp), allocatable :: y(:),x(:,:),extra(:,:),beta(:),offset(:),fw(:),vw(:),nt(:),eta(:),full(:,:)
    real(dp) :: ref(2,6)
    logical :: obs,compat
    character(len=24) :: family,link
    character(len=12) :: cov
    type(glm_score_test_result) :: got,fit
    checks=0; standalone=0; refits=0; duplicates=0
    max_standalone=0.0_dp; max_refit=0.0_dp
    total_cases=0
    do ifile=1,size(files)
        open(newunit=unit,file=trim(files(ifile)),status='old',action='read')
        read(unit,*) ncases
        total_cases=total_cases+ncases
        do ic=1,ncases
            read(unit,*) family,link,mode,n,k,m,phi,vp,lp,alpha
            allocate(y(n),x(n,k),extra(n,m),beta(k),offset(n),fw(n),vw(n),nt(n),eta(n),full(n,k+m+1))
            read(unit,*) y
            read(unit,*) beta
            read(unit,*) offset
            read(unit,*) fw
            read(unit,*) vw
            read(unit,*) nt
            do i=1,n
                read(unit,*) x(i,:)
            end do
            do i=1,n
                read(unit,*) extra(i,:)
            end do
            do i=1,6
                read(unit,*) ref(:,i)
            end do
            eta=matmul(x,beta)+offset
            full(:,:k)=x; full(:,k+1:k+m)=extra; full(:,k+m+1)=extra(:,1)*1000.0_dp
            do j=1,6
                obs=j>3; l=mod(j-1,3); compat=l/=2
                cov='HC0'
                if (l==0) cov='nonrobust'
                if (family=='binomial') then
                    got=glm_score_test_from_eta(y,eta,x,extra,trim(family),trim(link),phi, &
                        freq_weights=fw,var_weights=vw,n_trials=nt,variance_power=vp,link_power=lp, &
                        nb_alpha=alpha,cov_type=cov,observed=obs,statsmodels_compat=compat)
                else
                    got=glm_score_test_from_eta(y,eta,x,extra,trim(family),trim(link),phi, &
                        freq_weights=fw,var_weights=vw,variance_power=vp,link_power=lp, &
                        nb_alpha=alpha,cov_type=cov,observed=obs,statsmodels_compat=compat)
                end if
                call check(got,ref(:,j),1.0e-7_dp,max_standalone,'supplied predictor')
                standalone=standalone+1
                if (family=='binomial'.and.mode/=0) then
                    fit=glm_score_test_general(y,x,extra,trim(family),trim(link),offset=offset, &
                        freq_weights=fw,var_weights=vw,n_trials=nt,variance_power=vp,link_power=lp, &
                        nb_alpha=alpha,cov_type=cov,observed=obs,statsmodels_compat=compat,start_params=beta, &
                        tol=1.0e-10_dp,max_iter=500)
                else
                    fit=glm_score_test_general(y,x,extra,trim(family),trim(link),offset=offset, &
                        freq_weights=fw,var_weights=vw,variance_power=vp,link_power=lp, &
                        nb_alpha=alpha,cov_type=cov,observed=obs,statsmodels_compat=compat,start_params=beta, &
                        tol=1.0e-10_dp,max_iter=500)
                end if
                call check(fit,ref(:,j),2.0e-6_dp,max_refit,'fitted null')
                refits=refits+1
                if (family=='binomial') then
                    got=glm_score_test_from_eta(y,eta,x,full,trim(family),trim(link),phi, &
                        freq_weights=fw,var_weights=vw,n_trials=nt,variance_power=vp,link_power=lp, &
                        nb_alpha=alpha,cov_type=cov,observed=obs,statsmodels_compat=compat)
                else
                    got=glm_score_test_from_eta(y,eta,x,full,trim(family),trim(link),phi, &
                        freq_weights=fw,var_weights=vw,variance_power=vp,link_power=lp, &
                        nb_alpha=alpha,cov_type=cov,observed=obs,statsmodels_compat=compat)
                end if
                call check(got,ref(:,j),1.0e-7_dp,max_standalone,'redundant and rescaled columns')
                duplicates=duplicates+1
            end do
            deallocate(y,x,extra,beta,offset,fw,vw,nt,eta,full)
        end do
        close(unit)
    end do
    call edge_cases()
    print *, 'PASS datasets',total_cases,' supplied-predictor tests',standalone,' fitted tests',refits, &
        ' redundancy checks',duplicates,' scalar comparisons',checks
    print *, 'Maximum scaled error standalone',max_standalone,' fitted',max_refit
contains
    subroutine check(r,expected,tolerance,maximum,tag)
        type(glm_score_test_result), intent(in) :: r
        real(dp), intent(in) :: expected(:),tolerance
        real(dp), intent(inout) :: maximum
        character(len=*), intent(in) :: tag
        if (r%status/=0.or.r%df/=m.or.r%rank_null/=k.or.r%rank_full/=k+m) then
            print *, ic,trim(family),' ',trim(link),mode,j,tag,r%status,trim(r%message),r%df,r%rank_null,r%rank_full
            error stop 'score test failed'
        end if
        err=maxval(abs([r%statistic,r%pvalue]-expected)/(1.0_dp+abs(expected)))
        if (.not.ieee_is_finite(err).or.err>tolerance) then
            print *, ic,trim(family),' ',trim(link),mode,j,tag,err,[r%statistic,r%pvalue],expected
            error stop 'score mismatch'
        end if
        checks=checks+2; maximum=max(maximum,err)
    end subroutine
    subroutine edge_cases()
        real(dp) :: yy(8),xx(8,1),zz(8,1),ee(8),ff(8), ww(8),yr(16),xr(16,1),zr(16,1),er(16)
        integer :: t
        type(glm_score_test_result) :: a,b
        xx=1.0_dp; ee=0.0_dp; ff=1.0_dp
        zz(:,1)=[-1.0_dp,-0.8_dp,-0.2_dp,0.0_dp,0.1_dp,0.3_dp,0.6_dp,1.0_dp]
        ! Gaussian log link: an individual observed Hessian factor is negative,
        ! but total information is positive definite. Sum(y-mu)=0.
        yy=[2.2_dp,0.9_dp,0.9_dp,0.8_dp,0.8_dp,0.8_dp,0.8_dp,0.8_dp]
        a=glm_score_test_from_eta(yy,ee,xx,zz,'gaussian','log',1.0_dp,observed=.true.)
        if (a%status/=0) error stop 'negative row curvature with SPD information should pass'
        a=glm_score_test_from_eta(yy,ee,xx,xx,'gaussian','log',1.0_dp)
        if (a%status/=3) error stop 'duplicate tested direction'
        a=glm_score_test_from_eta(yy,ee+0.2_dp,xx,zz,'gaussian','log',1.0_dp)
        if (a%status/=2) error stop 'nonstationary null'
        a=glm_score_test_from_eta(yy,ee,xx,zz,'gaussian','log',-1.0_dp)
        if (a%status/=1) error stop 'negative scale'
        ff(2)=-1.0_dp
        a=glm_score_test_from_eta(yy,ee,xx,zz,'gaussian','log',1.0_dp,freq_weights=ff)
        if (a%status/=1) error stop 'negative weights'
        a=glm_score_test_from_eta(yy,ee,xx,zz,'binomial','log',1.0_dp)
        if (a%status/=1) error stop 'invalid probabilities'
        ! No free nuisance directions (all parameters fixed under null).
        a=glm_score_test_from_eta(yy,ee,xx(:,:0),zz,'gaussian','log',1.0_dp,observed=.false.)
        if (a%status/=0.or.a%rank_null/=0.or.a%df/=1) error stop 'zero nuisance rank'
        ! Original canonical HC0 conventions and EIM are retained.
        yy=[0.0_dp,1.0_dp,2.0_dp,1.0_dp,1.0_dp,0.0_dp,2.0_dp,1.0_dp]
        a=glm_score_test_from_eta(yy,ee,xx,zz,'poisson','log',1.0_dp,observed=.true.)
        b=glm_score_test_from_eta(yy,ee,xx,zz,'poisson','log',1.0_dp,observed=.false.)
        if (a%status/=0.or.b%status/=0.or.abs(a%statistic-b%statistic)>1.0e-12_dp) error stop 'canonical information'
        ! Frequency replication gives the same nonrobust statistic, using a fixed scale.
        ww=2.0_dp
        do t=1,8
            yr(2*t-1:2*t)=yy(t); xr(2*t-1:2*t,1)=xx(t,1); zr(2*t-1:2*t,1)=zz(t,1)
        end do
        er=0.0_dp
        a=glm_score_test_from_eta(yy,ee,xx,zz,'poisson','log',1.0_dp,freq_weights=ww)
        b=glm_score_test_from_eta(yr,er,xr,zr,'poisson','log',1.0_dp)
        if (a%status/=0.or.b%status/=0.or.abs(a%statistic-b%statistic)>1.0e-12_dp) error stop 'frequency replication'
        ! Automatic fit, added intercept and log-exposure versus offset.
        ee=log(2.0_dp)
        a=glm_score_test_general(yy,xx(:,:0),zz,'poisson','log',add_intercept=.true.,exposure=exp(ee))
        b=glm_score_test_general(yy,xx,zz,'poisson','log',offset=ee)
        if (a%status/=0.or.b%status/=0.or.abs(a%statistic-b%statistic)>1.0e-12_dp) error stop 'offset exposure'
        ! Canonical NB alias follows the same inverse link as its named version.
        a=glm_score_test_general(yy,xx,zz,'negative_binomial','canonical')
        b=glm_score_test_general(yy,xx,zz,'negative_binomial','negative_binomial')
        if (a%status/=0.or.b%status/=0.or.abs(a%statistic-b%statistic)>1.0e-12_dp) error stop 'canonical alias'
    end subroutine
end program
