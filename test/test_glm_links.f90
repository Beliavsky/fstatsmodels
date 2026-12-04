! SPDX-License-Identifier: MIT
program test_glm_links
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_gamma, glm_inverse_gaussian, glm_gamma_log, glm_inverse_gaussian_log, &
        glm_power_results, glm_mean_marginal_effects_results
    implicit none
    type(glm_power_results) :: fit, legacy
    type(glm_mean_marginal_effects_results) :: margins
    real(dp), allocatable :: y(:), x(:,:), off(:), start(:), fac(:), params(:), cov(:,:), mu(:), v(:), &
        mfac(:), me(:), mcov(:,:), prediction(:), variance(:)
    real(dp) :: ys, stats(6), maxerr, err, p, a
    integer :: u, cases, id, ip, code, n, k, kp, add, use_start, nm, j, h, checks
    character(len=20) :: link
    logical :: valid
    checks=0; maxerr=0.0_dp
    open(newunit=u,file='test/fixtures/glm_links_reference.dat',status='old',action='read')
    read(u,*) cases
    do id=1,cases
        read(u,*) ip,code,n,k,kp,add,use_start,nm,ys
        p=real(ip,dp)
        select case(code)
        case(1)
            link='inverse'; a=-1.0_dp
        case(2)
            link='identity'; a=1.0_dp
        case(3)
            link='inverse_squared'; a=-2.0_dp
        case default
            error stop 'Unknown fixture link'
        end select
        allocate(y(n),x(n,k),off(n),start(kp),fac(kp),params(kp),cov(kp,kp),mu(n),v(n), &
                 mfac(nm),me(nm),mcov(nm,nm))
        read(u,*) y
        read(u,*) off
        do j=1,n
            read(u,*) x(j,:)
        end do
        read(u,*) start
        read(u,*) fac
        read(u,*) params
        do j=1,kp
            read(u,*) cov(j,:)
        end do
        read(u,*) mu
        read(u,*) v
        read(u,*) stats
        read(u,*) mfac
        read(u,*) me
        do j=1,nm
            read(u,*) mcov(j,:)
        end do
        if (ip==2) then
            if (use_start==1) then
                fit=glm_gamma(y,x,link,add_intercept=add==1,offset=off,start_params=start)
            else
                fit=glm_gamma(y,x,link,add_intercept=add==1,offset=off)
            end if
        else
            if (use_start==1) then
                fit=glm_inverse_gaussian(y,x,link,add_intercept=add==1,offset=off,start_params=start)
            else
                fit=glm_inverse_gaussian(y,x,link,add_intercept=add==1,offset=off)
            end if
        end if
        if (fit%status/=0.or..not.fit%converged) then
            print *, 'fit failure case',id,ip,trim(link),trim(fit%message),fit%iterations
            error stop 'fit'
        end if
        if (fit%link/=link.or.(fit%inserted_intercept.neqv.(add==1))) error stop 'link or design metadata'
        if (fit%df_resid/=n-kp) error stop 'df_resid'
        do j=1,kp
            call check(fit%params(j)/fac(j),params(j)/fac(j),'params')
            call check(fit%bse(j)/abs(fac(j)),sqrt(cov(j,j))/abs(fac(j)),'bse')
            call check(fit%zvalues(j),params(j)/sqrt(cov(j,j)),'z')
            call check(fit%pvalues(j),erfc(abs(params(j))/sqrt(2.0_dp*cov(j,j))),'pvalue')
            do h=1,kp
                call check(fit%cov_params(j,h)/fac(j)/fac(h),cov(j,h)/fac(j)/fac(h),'cov')
            end do
        end do
        call check(fit%scale/ys**(2.0_dp-p),stats(1)/ys**(2.0_dp-p),'scale')
        call check(fit%deviance/ys**(2.0_dp-p),stats(2)/ys**(2.0_dp-p),'deviance')
        call check(fit%pearson_chi2/ys**(2.0_dp-p),stats(3)/ys**(2.0_dp-p),'pearson')
        call check(fit%llf,stats(4),'llf')
        call check(fit%aic,stats(5),'aic')
        call check(fit%bic_llf,stats(6),'bic')
        prediction=fit%predict(x,offset=off,valid=valid)
        if (.not.valid) error stop 'prediction failed'
        variance=fit%variance(x,offset=off,valid=valid)
        if (.not.valid) error stop 'variance failed'
        do j=1,n
            call check(fit%fittedvalues(j)/ys,mu(j)/ys,'mean')
            call check(fit%resid_response(j)/ys,(y(j)-mu(j))/ys,'residual')
            call check(fit%fitted_variance(j)/ys**2,v(j)/ys**2,'variance')
            call check(prediction(j)/ys,mu(j)/ys,'prediction')
            call check(variance(j)/ys**2,v(j)/ys**2,'pred variance')
        end do
        margins=fit%get_margeff()
        if (margins%status/=0.or..not.margins%has_inference) then
            print *, id,trim(margins%message)
            error stop 'margins failed'
        end if
        do j=1,nm
            call check(margins%margeff(j)/mfac(j),me(j)/mfac(j),'margin')
            do h=1,nm
                call check(margins%margeff_cov(j,h)/mfac(j)/mfac(h),mcov(j,h)/mfac(j)/mfac(h),'margin cov')
            end do
        end do
        deallocate(y,x,off,start,fac,params,cov,mu,v,mfac,me,mcov)
    end do
    close(u)
    ! Default canonical links; legacy log dispatch; explicit invalid inputs.
    block
        real(dp) :: xx(8,1), yy(8), zeros(8), ones(8), badx(1,1), shift(1)
        integer :: i
        xx(:,1)=[(real(i,dp)/8.0_dp,i=1,8)]
        yy=[0.8_dp,0.7_dp,0.9_dp,1.1_dp,0.85_dp,0.95_dp,1.2_dp,0.9_dp]
        zeros=0.0_dp; ones=1.0_dp
        fit=glm_gamma(yy,xx,add_intercept=.true.)
        if (fit%status/=0.or.fit%link/='inverse') error stop 'gamma default'
        fit=glm_inverse_gaussian(yy,xx,add_intercept=.true.)
        if (fit%status/=0.or.fit%link/='inverse_squared') error stop 'IG default'
        fit=glm_gamma(yy,xx,link='log',add_intercept=.true.)
        legacy=glm_gamma_log(yy,xx,add_intercept=.true.)
        if (fit%status/=0.or.any(fit%params/=legacy%params)) error stop 'gamma log compatibility'
        fit=glm_inverse_gaussian(yy,xx,link='log',add_intercept=.true.)
        legacy=glm_inverse_gaussian_log(yy,xx,add_intercept=.true.)
        if (fit%status/=0.or.any(fit%params/=legacy%params)) error stop 'IG log compatibility'
        fit=glm_gamma(yy,xx,link='identity',add_intercept=.true.)
        if (fit%status/=0) error stop 'identity fit'
        badx=0.0_dp; shift=-10.0_dp
        prediction=fit%predict(badx,offset=shift,valid=valid)
        if (valid.or..not.all(ieee_is_nan(prediction))) error stop 'invalid prediction domain'
        margins=fit%get_margeff(atexog=badx,offset=shift)
        if (margins%status==0) error stop 'invalid margin domain'
        prediction=fit%predict(xx,exposure=ones,valid=valid)
        if (valid) error stop 'nonlog exposure prediction'
        fit=glm_gamma(yy,xx,link='identity',add_intercept=.true.,exposure=ones)
        if (fit%status==0) error stop 'nonlog exposure fit'
        fit=glm_gamma(yy,xx,link='inverse_squared')
        if (fit%status==0) error stop 'gamma invalid link'
        fit=glm_gamma(zeros,xx,add_intercept=.true.)
        if (fit%status==0) error stop 'nonpositive y'
        fit=glm_gamma(yy,xx,add_intercept=.true.,start_params=[-1.0_dp,0.0_dp])
        if (fit%status==0) error stop 'infeasible start'
        fit=glm_gamma(yy,reshape([xx(:,1),xx(:,1)],[8,2]))
        if (fit%status==0) error stop 'singular design'
        fit=glm_inverse_gaussian(yy,xx,add_intercept=.true.,max_iter=1)
        if (fit%status==0) error stop 'premature convergence'
    end block
    ! These starts are feasible, but an undamped first scoring step has a
    ! negative predictor. The reference solutions use interior Python IRLS.
    block
        real(dp) :: xx(12,1), yy(12)
        integer :: i
        xx(:,1)=[(-1.0_dp+2.0_dp*real(i-1,dp)/11.0_dp,i=1,12)]
        yy=[0.83084214204501106_dp,0.49921898480466581_dp,0.71627427851669867_dp, &
            0.71203092327939743_dp,0.36368707781945081_dp,0.48376462976085272_dp, &
            0.23450323959536576_dp,0.32557643764548239_dp,1.005241436823991_dp, &
            0.77067636480957391_dp,0.7422931581476877_dp,0.84318735706813575_dp]
        fit=glm_gamma(yy,xx,add_intercept=.true.,start_params=[5.0_dp,4.8_dp])
        if (fit%status/=0) error stop 'damped Gamma inverse'
        call check(fit%params(1),1.6027616665986244_dp,'damped inverse intercept')
        call check(fit%params(2),-0.18626884470480029_dp,'damped inverse slope')
        yy=[2.1301541520725742_dp,0.62985064987000472_dp,1.5692500654368262_dp, &
            1.5381649395396784_dp,2.0264784636744881_dp,0.76472653610011465_dp, &
            0.82538894692357734_dp,1.468410071377809_dp,1.4951567235262164_dp, &
            0.77626034682526823_dp,1.4288703204496931_dp,2.1709954820562936_dp]
        fit=glm_gamma(yy,xx,link='identity',add_intercept=.true.,start_params=[0.3_dp,0.29_dp])
        if (fit%status/=0) error stop 'damped Gamma identity'
        call check(fit%params(1),1.4019749640794523_dp,'damped identity intercept')
        call check(fit%params(2),0.0039455964024799894_dp,'damped identity slope')
        yy=[0.52616122323822334_dp,0.98232151549401348_dp,0.68430191853607303_dp, &
            1.0479676178167079_dp,1.0415322371800486_dp,0.58577469713110608_dp, &
            0.69608875559886818_dp,0.81613571381107064_dp,0.65477717539684455_dp, &
            1.0731701422009332_dp,1.2022104290507643_dp,0.72397905473065405_dp]
        fit=glm_inverse_gaussian(yy,xx,add_intercept=.true.,start_params=[5.0_dp,4.8_dp])
        if (fit%status/=0) error stop 'damped inverse squared'
        call check(fit%params(1),1.4470185043334087_dp,'damped inverse squared intercept')
        call check(fit%params(2),-0.28587806970298368_dp,'damped inverse squared slope')
    end block
    ! Large sample, canonical links, score near zero.
    block
        integer, parameter :: nn=100000
        real(dp), allocatable :: xx(:,:), yy(:), eta(:), truth(:)
        integer :: i
        allocate(xx(nn,2),yy(nn),eta(nn),truth(nn))
        xx(:,1)=1.0_dp
        do i=1,nn
            xx(i,2)=real(mod(i,1000),dp)/1000.0_dp-0.5_dp
        end do
        eta=1.1_dp+0.3_dp*xx(:,2)
        truth=1.0_dp/eta
        do i=1,nn
            yy(i)=truth(i)*(1.0_dp+0.15_dp*sin(real(i,dp)))
        end do
        fit=glm_gamma(yy,xx)
        if (fit%status/=0) error stop 'large Gamma fit'
        if (maxval(abs(matmul(transpose(xx),fit%resid_response)))/nn>1.0e-9_dp) error stop 'large score'
        truth=1.0_dp/sqrt(eta)
        do i=1,nn
            yy(i)=truth(i)*(1.0_dp+0.15_dp*sin(real(i,dp)))
        end do
        fit=glm_inverse_gaussian(yy,xx)
        if (fit%status/=0) error stop 'large IG fit'
        if (maxval(abs(matmul(transpose(xx),fit%resid_response)))/nn>1.0e-9_dp) error stop 'large IG score'
    end block
    print '(a,i0,a,i0,a,es12.4)', 'PASS non-log GLMs: ',cases,' reference fits, ',checks, &
        ' scalar comparisons; max scaled discrepancy ',maxerr
contains
    subroutine check(got,expected,name)
        real(dp), intent(in) :: got,expected
        character(len=*), intent(in) :: name
        err=abs(got-expected)/max(1.0_dp,abs(expected))
        if (.not.ieee_is_finite(got).or.err>1.0e-7_dp) then
            print *, 'case',id,trim(name),got,expected,err
            error stop 'reference discrepancy'
        end if
        checks=checks+1; maxerr=max(maxerr,err)
    end subroutine check
end program test_glm_links
