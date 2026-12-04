! SPDX-License-Identifier: MIT
program test_glm_continuous_scale
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use statsmodels, only: glm_gamma, glm_inverse_gaussian, glm_gaussian, glm_gamma_log, glm_inverse_gaussian_log, &
        glm_power_results, glm_fit_constrained_general, glm_general_constrained_results
    implicit none
    type(glm_power_results) :: fit,alt,rob,bad
    type(glm_general_constrained_results) :: cf,cr
    real(dp), allocatable :: y(:),x(:,:),off(:),fw(:),vw(:),fixed
    character(len=:), allocatable :: stype
    real(dp) :: start(3),beta(3),cov(3,3),hc(3,3),diag(7),q(1),r(1,3),rb(3),rc(3,3),rhc(3,3),rd(7)
    real(dp) :: maxerr,prevbeta(3),prevhc(3,3),prevrc(3,3),power
    real(dp), allocatable :: mu(:),rmu(:)
    integer, allocatable :: idx(:)
    integer :: u,nc,ic,n,mode,scode,i,j,jj,checks,nrep,nalias,ndef,nlr,nunit
    character(len=24) :: fam,link
    checks=0; maxerr=0; nrep=0; nalias=0; ndef=0; nlr=0; nunit=0
    r(1,:)=[0.0_dp,0.0_dp,1.0_dp]
    open(newunit=u,file='test/fixtures/glm_continuous_scale_reference.dat',status='old',action='read')
    read(u,*) nc
    do ic=1,nc
        read(u,*) fam,link,mode,scode,n
        allocate(y(n),x(n,3),off(n),fw(n),vw(n),mu(n),rmu(n))
        read(u,*) y; read(u,*) x; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) start
        read(u,*) beta; read(u,*) cov; read(u,*) hc; read(u,*) mu; read(u,*) diag
        read(u,*) q; read(u,*) rb; read(u,*) rc; read(u,*) rhc; read(u,*) rmu; read(u,*) rd
        select case(scode)
        case(1); stype='X2'
        case(2); stype='dev'
        case(3); fixed=0.37_dp
        case default; error stop 'invalid scale reference code'
        end select
        fit=ordinary(y,x,off,fw,vw,'nonrobust',start,fixed,stype)
        call good(fit,'ordinary')
        call check(fit%params,beta,'params')
        call check(reshape(fit%cov_params,[9]),reshape(cov,[9]),'model covariance')
        call check(fit%fittedvalues,mu,'means')
        call check(stats(fit),diag,'fit diagnostics')
        power=fit%var_power
        call check(fit%fitted_variance,diag(1)*mu**power/vw,'fitted variance')
        call check(fit%bse,sqrt([(cov(j,j),j=1,3)]),'standard errors')
        rob=ordinary(y,x,off,fw,vw,'HC0',start,fixed,stype)
        call good(rob,'robust')
        call check(reshape(rob%cov_params,[9]),reshape(hc,[9]),'HC0')
        call check(stats(rob),diag,'robust diagnostics')
        if (scode==1) then
            prevbeta=fit%params; prevhc=rob%cov_params
        else
            call check(fit%params,prevbeta,'scale-invariant coefficients')
            call check(reshape(rob%cov_params,[9]),reshape(prevhc,[9]),'scale-invariant HC0')
        end if
        cf=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
            freq_weights=fw,var_weights=vw,start_params=start,fixed_scale=fixed,scale_type=stype, &
            tol=1.0e-12_dp,max_iter=500)
        if (cf%status/=0) then
            print *,ic,fam,link,' constrained ',cf%message
            error stop 'constrained fit'
        end if
        call check(cf%params,rb,'constrained params')
        call check(reshape(cf%cov_params,[9]),reshape(rc,[9]),'constrained covariance')
        call check(cf%fittedvalues,rmu,'constrained means')
        call check([cf%scale,cf%df_resid,cf%deviance,cf%pearson_chi2,cf%llf,cf%aic,cf%bic_llf],rd,'constrained stats')
        if (cf%constraint_rank/=1.or.cf%df_free/=2.or..not.cf%fixed_params(3)) error stop 'restriction structure'
        if (scode==3) then
            if (.not.cf%lr_available.or.cf%lr_approximate.or.cf%lr_df/=1) error stop 'fixed-scale LR metadata'
            call check([cf%unrestricted_llf,cf%lr_statistic],[diag(5),max(0.0_dp,2*(diag(5)-rd(5)))],'LR')
            nlr=nlr+1
        end if
        cr=glm_fit_constrained_general(y,x,r,q,trim(fam),trim(link),offset=off, &
            freq_weights=fw,var_weights=vw,start_params=start,fixed_scale=fixed,scale_type=stype, &
            cov_type='HC0',lr_test=.false.,tol=1.0e-12_dp,max_iter=500)
        if (cr%status/=0) then
            print *,ic,fam,link,' robust constrained ',cr%message
            error stop 'robust constrained fit'
        end if
        call check(reshape(cr%cov_params,[9]),reshape(rhc,[9]),'constrained HC0')
        if (scode==1) then
            prevrc=cr%cov_params
        else
            call check(reshape(cr%cov_params,[9]),reshape(prevrc,[9]),'constrained scale-invariant HC0')
        end if
        if (mode==0) then
            alt=ordinary(y,x,off,ct='nonrobust',b=start,fscale=fixed,stype=stype)
            call good(alt,'omitted unit weights')
            call check(alt%params,fit%params,'unit weight coefficients')
            call check(stats(alt),diag,'unit weight diagnostics')
            call check(reshape(alt%cov_params,[9]),reshape(cov,[9]),'unit weight covariance')
            nunit=nunit+1
        end if
        if (mode==0.and.scode==1) then
            alt=ordinary(y,x,off,ct='nonrobust',b=start)
            call good(alt,'default Pearson')
            call check(stats(alt),diag,'default Pearson equivalence')
            ndef=ndef+1
        end if
        if (link=='log'.and.fam/='gaussian') then
            if (fam=='gamma') then
                alt=glm_gamma_log(y,x,offset=off,freq_weights=fw,var_weights=vw, &
                    fixed_scale=fixed,scale_type=stype,tol=1.0e-12_dp,max_iter=500)
            else
                alt=glm_inverse_gaussian_log(y,x,offset=off,freq_weights=fw,var_weights=vw, &
                    fixed_scale=fixed,scale_type=stype,tol=1.0e-12_dp,max_iter=500)
            end if
            call good(alt,'legacy log wrapper')
            call check(alt%params,fit%params,'legacy params')
            call check(stats(alt),diag,'legacy scale options')
            nalias=nalias+1
        end if
        if (mode==2) then
            allocate(idx(sum(nint(fw))))
            jj=0
            do i=1,n
                do j=1,nint(fw(i))
                    jj=jj+1; idx(jj)=i
                end do
            end do
            alt=ordinary(y(idx),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),'nonrobust',start,fixed,stype)
            call good(alt,'replicated')
            call check(alt%params,fit%params,'replicated params')
            call check(stats(alt),diag,'replicated diagnostics')
            call check(reshape(alt%cov_params,[9]),reshape(cov,[9]),'replicated covariance')
            alt=ordinary(y(idx),x(idx,:),off(idx),spread(1.0_dp,1,size(idx)),vw(idx),'HC0',start,fixed,stype)
            call good(alt,'replicated HC0')
            call check(reshape(alt%cov_params,[9]),reshape(hc,[9]),'replicated HC0')
            nrep=nrep+1
            deallocate(idx)
        end if
        if (allocated(fixed)) deallocate(fixed)
        if (allocated(stype)) deallocate(stype)
        deallocate(y,x,off,fw,vw,mu,rmu)
    end do
    close(u)
    ! Reject conflicting, nonpositive, nonfinite and unrecognized dispersion specifications.
    allocate(y(8),x(8,3),off(8),fw(8),vw(8))
    x(:,1)=1.0_dp; x(:,2)=[(real(i,dp)/8.0_dp,i=1,8)]; x(:,3)=x(:,2)**2
    y=1.0_dp+x(:,2); off=0.0_dp; fw=1.0_dp; vw=1.0_dp; start=[1.0_dp,0.1_dp,0.1_dp]; link='identity'
    do i=1,3
        select case(i)
        case(1); fam='gamma'
        case(2); fam='inverse_gaussian'
        case(3); fam='gaussian'
        end select
        bad=ordinary(y,x,off,fw,vw,'nonrobust',start,0.4_dp,'dev')
        if (bad%status==0) error stop 'conflicting scale'
        bad=ordinary(y,x,off,fw,vw,'nonrobust',start,-1.0_dp)
        if (bad%status==0) error stop 'negative scale'
        bad=ordinary(y,x,off,fw,vw,'nonrobust',start,ieee_value(0.0_dp,ieee_quiet_nan))
        if (bad%status==0) error stop 'nonfinite scale'
        bad=ordinary(y,x,off,fw,vw,'nonrobust',start,stype='invalid')
        if (bad%status==0) error stop 'invalid scale type'
    end do
    ! A fixed scale is valid even if the residual deviance is zero.
    y=2.0_dp
    fit=glm_gamma_log(y,x,fixed_scale=0.2_dp)
    call good(fit,'constant Gamma with fixed scale')
    call check([fit%scale,fit%deviance],[0.2_dp,0.0_dp],'fixed dispersion perfect fit')
    fit=glm_inverse_gaussian_log(y,x,fixed_scale=0.2_dp)
    call good(fit,'constant IG with fixed scale')
    call check([fit%scale,fit%deviance],[0.2_dp,0.0_dp],'fixed dispersion perfect fit')
    print *, 'PASS continuous GLM dispersion cases=',nc,' numerical comparisons=',checks,' max scaled error=',maxerr
    print *, 'replications=',nrep,' legacy log wrappers=',nalias,' default Pearson=',ndef,' fixed-scale LR=',nlr
    print *, 'omitted unit weights=',nunit
contains
    function ordinary(yy,xx,oo,ff,vv,ct,b,fscale,stype) result(out)
        real(dp), intent(in) :: yy(:),xx(:,:),oo(:),b(:)
        real(dp), intent(in), optional :: ff(:),vv(:)
        character(len=*), intent(in) :: ct
        real(dp), intent(in), optional :: fscale
        character(len=*), intent(in), optional :: stype
        type(glm_power_results) :: out
        select case(fam)
        case('gamma')
            out=glm_gamma(yy,xx,trim(link),offset=oo,freq_weights=ff,var_weights=vv,cov_type=ct, &
                start_params=b,fixed_scale=fscale,scale_type=stype,tol=1.0e-12_dp,max_iter=500)
        case('inverse_gaussian')
            out=glm_inverse_gaussian(yy,xx,trim(link),offset=oo,freq_weights=ff,var_weights=vv,cov_type=ct, &
                start_params=b,fixed_scale=fscale,scale_type=stype,tol=1.0e-12_dp,max_iter=500)
        case('gaussian')
            out=glm_gaussian(yy,xx,trim(link),offset=oo,freq_weights=ff,var_weights=vv,cov_type=ct, &
                start_params=b,fixed_scale=fscale,scale_type=stype,tol=1.0e-12_dp,max_iter=500)
        end select
    end function ordinary
    function stats(f) result(v)
        type(glm_power_results), intent(in) :: f
        real(dp) :: v(7)
        v=[f%scale,f%df_resid,f%deviance,f%pearson_chi2,f%llf,f%aic,f%bic_llf]
    end function stats
    subroutine good(f,label)
        type(glm_power_results), intent(in) :: f
        character(len=*), intent(in) :: label
        if (f%status/=0.or..not.f%converged) then
            print *,ic,trim(fam),' ',trim(link),' ',label,': ',f%status,trim(f%message)
            error stop 'fit failed'
        end if
    end subroutine good
    subroutine check(a,b,label)
        real(dp), intent(in) :: a(:),b(:)
        character(len=*), intent(in) :: label
        real(dp) :: e
        if (size(a)/=size(b)) error stop 'shape mismatch'
        if (.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b))) error stop 'nonfinite comparison'
        e=maxval(abs(a-b)/(1.0_dp+abs(b)))
        if (e>3.0e-7_dp) then
            print *,ic,trim(fam),' ',trim(link),' ',label,': ',e
            print *,a; print *,b
            error stop 'reference discrepancy'
        end if
        checks=checks+size(a); maxerr=max(maxerr,e)
    end subroutine check
end program test_glm_continuous_scale
