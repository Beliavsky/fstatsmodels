! SPDX-License-Identifier: MIT
program test_glm_score_methods
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
    use statsmodels, only: glm_score_test_result, glm_score_test_general, glm_score_test_from_eta, &
        glm_results, glm_binomial, glm_poisson, glm_power_results, glm_gamma, glm_inverse_gaussian, &
        glm_gaussian, glm_tweedie, glm_negative_binomial_results, glm_negative_binomial, &
        glm_general_constrained_results, glm_fit_constrained_general
    implicit none
    type(glm_score_test_result) :: got,base
    type(glm_results) :: fit
    type(glm_power_results) :: pf
    type(glm_negative_binomial_results) :: nf
    type(glm_general_constrained_results) :: cf
    real(dp), allocatable :: y(:),x(:,:),extra(:,:),beta(:),off(:),fw(:),vw(:),nt(:),eta(:), &
        counts(:,:),r(:,:),q(:),cb(:),sr(:,:,:),cr(:,:,:),cer(:,:,:),jr(:,:,:),jcr(:,:,:),jextra(:,:,:),dup(:,:)
    real(dp) :: phi,vp,lp,a,maxerr,err,ss
    integer :: u,v,nc,ic,n,k,m,mode,nr,i,j,b,checks,ordinary,constrained,joints,fixed,autofits
    character(len=24) :: fam,link,ff,ll
    character(len=12) :: ct
    logical :: obs
    maxerr=0.0_dp; checks=0; ordinary=0; constrained=0; joints=0; fixed=0; autofits=0
    open(newunit=u,file='test/fixtures/glm_general_score_reference.dat',status='old',action='read')
    open(newunit=v,file='test/fixtures/glm_score_methods_reference.dat',status='old',action='read')
    read(u,*) nc; read(v,*) i
    if(i/=nc) error stop 'Fixture count mismatch'
    do ic=1,nc
        read(u,*) fam,link,mode,n,k,m,phi,vp,lp,a
        read(v,*) ff,ll
        if(ff/=fam.or.ll/=link) error stop 'Fixture mismatch'
        allocate(y(n),x(n,k),extra(n,m),beta(k),off(n),fw(n),vw(n),nt(n),eta(n),counts(n,2))
        allocate(sr(k+m,2,2),cr(k,2,2),cer(k+m,2,2),jr(2,3,2),jcr(2,2,2),jextra(2,2,2))
        read(u,*) y; read(u,*) beta; read(u,*) off; read(u,*) fw; read(u,*) vw; read(u,*) nt
        do i=1,n
            read(u,*) x(i,:)
        end do
        do i=1,n
            read(u,*) extra(i,:)
        end do
        do j=1,2
            do b=1,3
                read(u,*) jr(:,b,j)
            end do
        end do
        read(v,*) nr
        allocate(r(nr,k),q(nr),cb(k))
        do i=1,nr
            read(v,*) r(i,:)
        end do
        read(v,*) q; read(v,*) cb
        do j=1,2
            read(v,*) sr(:,1,j); read(v,*) sr(:,2,j)
            read(v,*) cr(:,1,j); read(v,*) cr(:,2,j)
            read(v,*) cer(:,1,j); read(v,*) cer(:,2,j)
            do b=1,2
                read(v,*) jcr(:,b,j); read(v,*) jextra(:,b,j)
            end do
        end do
        eta=matmul(x,beta)+off
        counts(:,1)=anint(y*nt); counts(:,2)=nt-counts(:,1)
        select case(fam)
        case('binomial')
            if(mode==0) then
                fit=glm_binomial(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi)
            else
                fit=glm_binomial(counts,x,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi)
            end if
            if(fit%status/=0) then
                print *,ic,fam,link,fit%message; error stop 'Binomial fit'
            end if
        case('poisson')
            fit=glm_poisson(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi)
            if(fit%status/=0) error stop 'Poisson fit'
        case('negative_binomial')
            if(link=='power') then
                nf=glm_negative_binomial(y,x,alpha=a,link=link,link_power=lp,offset=off,freq_weights=fw, &
                    var_weights=vw,start_params=beta,fixed_scale=phi)
            else
                nf=glm_negative_binomial(y,x,alpha=a,link=link,offset=off,freq_weights=fw, &
                    var_weights=vw,start_params=beta,fixed_scale=phi)
            end if
            if(nf%status/=0) then
                print *,ic,link,nf%message; error stop 'NB fit'
            end if
        case('gaussian')
            pf=glm_gaussian(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi)
        case('gamma')
            pf=glm_gamma(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw,start_params=beta,fixed_scale=phi)
        case('inverse_gaussian')
            pf=glm_inverse_gaussian(y,x,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                start_params=beta,fixed_scale=phi)
        case('tweedie')
            if(link=='power') then
                pf=glm_tweedie(y,x,vp,link=link,link_power=lp,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi)
            else
                pf=glm_tweedie(y,x,vp,link=link,offset=off,freq_weights=fw,var_weights=vw, &
                    start_params=beta,fixed_scale=phi)
            end if
        end select
        if(fam=='binomial'.and.mode/=0) then
            cf=glm_fit_constrained_general(y,x,r,q,fam,link,offset=off,freq_weights=fw,var_weights=vw, &
                n_trials=nt,start_params=cb,fixed_scale=phi,lr_test=.false.)
        else if(link=='power') then
            cf=glm_fit_constrained_general(y,x,r,q,fam,link,offset=off,freq_weights=fw,var_weights=vw, &
                variance_power=vp,link_power=lp,nb_alpha=a,start_params=cb,fixed_scale=phi,lr_test=.false.)
        else
            cf=glm_fit_constrained_general(y,x,r,q,fam,link,offset=off,freq_weights=fw,var_weights=vw, &
                variance_power=vp,nb_alpha=a,start_params=cb,fixed_scale=phi,lr_test=.false.)
        end if
        if(cf%status/=0) then
            print *,ic,fam,link,cf%message; error stop 'Constrained fit'
        end if
        call check(cf%params,cb,'constrained coefficients')
        do j=1,2
            obs=j==2
            if(fam=='binomial'.and.mode/=0) then
                got=glm_score_test_from_eta(y,eta,x,extra,fam,link,phi,freq_weights=fw,var_weights=vw, &
                    n_trials=nt,observed=obs,hypothesis='separate')
            else
                got=glm_score_test_from_eta(y,eta,x,extra,fam,link,phi,freq_weights=fw,var_weights=vw, &
                    variance_power=vp,link_power=lp,nb_alpha=a,observed=obs,hypothesis='separate')
            end if
            call check_separate(got,sr(:,:,j),'supplied separate')
            got=ordinary_test('nonrobust','separate',obs)
            call check_separate(got,sr(:,:,j),'ordinary method separate')
            ordinary=ordinary+1
            got=cf%score_test(observed=obs,hypothesis='separate')
            call check_separate(got,cr(:,:,j),'constrained separate')
            got=cf%score_test(exog_extra=extra,observed=obs,hypothesis='separate')
            call check_separate(got,cer(:,:,j),'constrained plus extra separate')
            constrained=constrained+1
            if(nr==k) fixed=fixed+1
            ! Also test the generalized convenience fitter without passing scale.
            if(mode==0) then
                got=glm_score_test_general(y,x,extra,fam,link,offset=off,variance_power=vp,freq_weights=fw,var_weights=vw, &
                    link_power=lp,nb_alpha=a,start_params=beta,observed=obs,hypothesis='separate')
                call check_separate(got,sr(:,:,j),'automatic separate')
                autofits=autofits+1
            end if
            do b=1,2
                ct='nonrobust'; if(b==2) ct='HC0'
                got=ordinary_test(ct,'joint',obs)
                call check_joint(got,jr(:,b,j),m,'ordinary joint')
                got=cf%score_test(observed=obs,cov_type=ct)
                call check_joint(got,jcr(:,b,j),nr,'constrained joint')
                got=cf%score_test(exog_extra=extra,observed=obs,cov_type=ct)
                call check_joint(got,jextra(:,b,j),nr+m,'constrained and extra joint')
                joints=joints+3
            end do
        end do
        ! Original coordinate order, duplicated and zero score columns.
        if(ic==1) then
            allocate(dup(n,m+3)); dup(:,:m)=extra; dup(:,m+1)=-3.0_dp*extra(:,1)
            dup(:,m+2)=0.0_dp; dup(:,m+3)=extra(:,1)*1.0e150_dp
            got=glm_score_test_from_eta(y,eta,x,dup,fam,link,phi,hypothesis='separate',observed=.false.)
            call success(got,'duplicate separate')
            call check(got%separate_statistic(:k+m),sr(:,1,1),'separate order')
            ss=got%separate_statistic(k+1)
            call check([got%separate_statistic(k+m+1),got%separate_statistic(k+m+3)],[-ss,ss],'column rescaling')
            if(.not.ieee_is_nan(got%separate_statistic(k+m+2))) error stop 'Zero column statistic must be undefined'
            if(.not.ieee_is_nan(got%separate_pvalue(k+m+2))) error stop 'Zero column pvalue must be undefined'
            got=glm_score_test_from_eta(y,eta,x,extra,fam,link,phi,hypothesis='separate',cov_type='HC0')
            if(got%status==0) error stop 'Robust separate should fail'
            got=glm_score_test_from_eta(y,eta,x,extra,fam,link,phi,hypothesis='bad')
            if(got%status==0) error stop 'Unknown hypothesis should fail'
            got=pf%score_test(extra,cov_type='nonrobust',observed=.false.,hypothesis='separate',scale=4*phi)
            call success(got,'scale override')
            call check(got%separate_statistic,sr(:,1,1)/2.0_dp,'score scaling')
            ! Inherit the fitted covariance convention; permit explicit override.
            pf=glm_gaussian(y,x,link=link,offset=off,start_params=beta,fixed_scale=phi,cov_type='HC0')
            if(pf%status/=0) error stop 'HC0 fitted null'
            got=pf%score_test(extra,observed=.false.)
            call check_joint(got,jr(:,2,1),m,'inherited HC0')
            if(got%cov_type/='HC0') error stop 'Missing inherited HC0'
            got=pf%score_test(extra,observed=.false.,cov_type='nonrobust')
            call check_joint(got,jr(:,1,1),m,'overridden HC0')
            got=pf%score_test(extra,hypothesis='separate')
            if(got%status==0) error stop 'Inherited HC0 separate must fail'
            pf%cov_type='HAC'
            got=pf%score_test(extra)
            if(got%status==0) error stop 'Unsupported inherited covariance must fail'
            deallocate(dup)
        end if
        deallocate(y,x,extra,beta,off,fw,vw,nt,eta,counts,r,q,cb,sr,cr,cer,jr,jcr,jextra)
    end do
    close(u); close(v)
    print *, 'PASS datasets:',nc,' ordinary separate:',ordinary,' constrained separate:',constrained, &
        ' fully fixed:',fixed,' automatic:',autofits,' joint:',joints,' comparisons:',checks,' max scaled error:',maxerr
contains
    function ordinary_test(cov,hyp,observed) result(z)
        character(len=*), intent(in) :: cov,hyp
        logical, intent(in) :: observed
        type(glm_score_test_result) :: z
        select case(fam)
        case('binomial','poisson')
            z=fit%score_test(extra,cov_type=cov,hypothesis=hyp,observed=observed)
        case('negative_binomial')
            z=nf%score_test(extra,cov_type=cov,hypothesis=hyp,observed=observed)
        case default
            z=pf%score_test(extra,cov_type=cov,hypothesis=hyp,observed=observed)
        end select
    end function
    subroutine success(z,label)
        type(glm_score_test_result), intent(in) :: z
        character(len=*), intent(in) :: label
        if(z%status/=0) then
            print *,ic,trim(fam),' ',trim(link),' ',mode,' ',label,': ',z%message
            error stop 'Score test failed'
        end if
    end subroutine
    subroutine check(actual,expected,label)
        real(dp), intent(in) :: actual(:),expected(:)
        character(len=*), intent(in) :: label
        if(size(actual)/=size(expected)) error stop 'Unexpected size'
        if(.not.all(ieee_is_finite(actual))) error stop 'Nonfinite result'
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        maxerr=max(err,maxerr); checks=checks+size(actual)
        if(err>3.0e-6_dp) then
            print *,ic,trim(fam),' ',trim(link),' ',mode,' ',label,err
            print *,actual; print *,expected; error stop 'Reference mismatch'
        end if
    end subroutine
    subroutine check_separate(z,ref,label)
        type(glm_score_test_result), intent(in) :: z
        real(dp), intent(in) :: ref(:,:)
        character(len=*), intent(in) :: label
        call success(z,label)
        if(z%hypothesis/='separate'.or..not.ieee_is_nan(z%statistic).or..not.ieee_is_nan(z%pvalue)) &
            error stop 'Separate result metadata'
        call check(z%separate_statistic,ref(:,1),label)
        call check(z%separate_pvalue,ref(:,2),label)
    end subroutine
    subroutine check_joint(z,ref,df,label)
        type(glm_score_test_result), intent(in) :: z
        real(dp), intent(in) :: ref(:)
        integer, intent(in) :: df
        character(len=*), intent(in) :: label
        call success(z,label)
        if(z%df/=df.or.z%hypothesis/='joint') error stop 'Joint df'
        call check([z%statistic,z%pvalue],ref,label)
    end subroutine
end program
