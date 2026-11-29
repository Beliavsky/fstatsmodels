! SPDX-License-Identifier: MIT
program test_glm_score
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use statsmodels, only: glm_score_test, glm_score_test_constrained, glm_score_test_from_null, glm_score_test_result
    implicit none
    integer, parameter :: dp=real64
    type(glm_score_test_result) :: fit, other
    real(dp), allocatable :: y(:),x(:,:),extra(:,:),r(:,:),q(:),offset(:),beta(:),mu(:),nuisance(:,:),raw(:,:),alt(:,:)
    real(dp), allocatable :: big_y(:),big_mu(:),big_x(:,:),big_z(:,:)
    real(dp) :: values(3),pvalues(3),errmax=0.0_dp
    real(dp) :: a(8,2),b(8),m(8),empty(8,0),z(8,2),rr(1,2),qq(1)
    integer :: u,ios,cases,i,n,k,p,nr,family_code,insert,mode,kn,df,j,checks=0
    character(len=1024) :: filename
    character(len=8) :: family
    character(len=12) :: ct
    filename='test/fixtures/glm_score_reference.dat'
    if (command_argument_count()>0) call get_command_argument(1,filename)
    open(newunit=u,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios/=0) error stop 'Cannot open GLM score fixtures'
    read(u,*) cases
    do i=1,cases
        read(u,*) n,k,p,nr,family_code,insert,mode,kn,df
        allocate(y(n),x(n,k),extra(n,p),r(nr,k),q(nr),offset(n),beta(k),mu(n),nuisance(n,kn))
        read(u,*) y
        if (k>0) read(u,*) x
        if (p>0) read(u,*) extra
        if (nr>0) then
            read(u,*) r
            read(u,*) q
        end if
        read(u,*) offset
        if (k>0) read(u,*) beta
        read(u,*) mu
        if (kn>0) read(u,*) nuisance
        read(u,*) values
        read(u,*) pvalues
        family='poisson'
        if (family_code==1) family='binomial'
        raw=x
        if (insert==1) raw=x(:,2:)
        if (mode==0) then
            alt=extra
        else
            allocate(alt(n,k+p))
            alt(:,:k)=x
            alt(:,k+1:)=extra
        end if
        do j=1,3
            ct='HC0'
            if (j==1) ct='nonrobust'
            if (mode==0) then
                fit=glm_score_test(y,raw,extra,trim(family),add_intercept=insert==1,offset=offset, &
                    cov_type=trim(ct),statsmodels_compat=j==3)
            else
                fit=glm_score_test_constrained(y,raw,r,q,trim(family),add_intercept=insert==1,offset=offset, &
                    cov_type=trim(ct),statsmodels_compat=j==3,exog_extra=extra)
            end if
            if (fit%status/=0) then
                print *, 'Case, mode, cov',i,mode,j,trim(fit%message)
                error stop 'Score test failed'
            end if
            call require(fit%df==df.and.fit%rank_null==kn.and.fit%rank_full==kn+df,'Numerical ranks')
            call require(fit%null_fit_status==0,'Null fit status')
            call check([fit%statistic,fit%pvalue],[values(j),pvalues(j)],'Score statistic and p-value')
            call check(fit%null_params,beta,'Null coefficients')
            call check(fit%fittedvalues,mu,'Null means')
            other=glm_score_test_from_null(y,mu,nuisance,alt,trim(family),trim(ct),j==3)
            call require(other%status==0.and.other%df==df,'External null score status')
            call check([other%statistic,other%pvalue],[values(j),pvalues(j)],'External null test')
            ! Alternate test-coordinate order, units and redundant directions.
            other=glm_score_test_from_null(y,mu,nuisance,alt(:,size(alt,2):1:-1)*1.0e100_dp, &
                trim(family),trim(ct),j==3)
            call require(other%status==0.and.other%df==df,'Scale invariance rank')
            call check([other%statistic,other%pvalue],[values(j),pvalues(j)],'Scale and order invariance')
        end do
        deallocate(y,x,extra,r,q,offset,beta,mu,nuisance,raw,alt)
    end do
    close(u)
    a(:,1)=1.0_dp
    a(:,2)=[-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp,5.0_dp]
    b=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp]
    m=0.5_dp
    fit=glm_score_test_from_null(b,m,a(:,:1),a(:,:1),'binomial')
    call require(fit%status==3.and.fit%df==0,'Redundant test direction')
    fit=glm_score_test_from_null(b,0.6_dp*m,a(:,:1),a(:,2:),'binomial')
    call require(fit%status==2,'Nonstationary null rejected')
    fit=glm_score_test_from_null(b,m,empty,a,'binomial','bad')
    call require(fit%status==1,'Invalid covariance')
    fit=glm_score_test_from_null(b,m,empty,a,'binomial','HC0')
    call require(fit%status==0.and.fit%df==2,'No nuisance directions')
    fit=glm_score_test_from_null(b,m,empty,a,'binomial')
    call require(fit%status==0,'No nuisance model-based test')
    ! Identical Poisson observations and means give zero robust variance.
    fit=glm_score_test_from_null(2.0_dp+0.0_dp*b,2.0_dp+0.0_dp*b,empty,a,'poisson','HC0')
    call require(fit%status==4.and.ieee_is_nan(fit%statistic),'Singular HC0 covariance')
    ! A restriction identifying duplicate columns need not restrict predictions.
    z(:,1)=a(:,1);z(:,2)=a(:,1);rr(1,:)=[1.0_dp,-1.0_dp];qq=0.0_dp
    fit=glm_score_test_constrained(b,z,rr,qq,'binomial')
    call require(fit%status==3.and.fit%df==0,'Restriction only resolves nonidentification')
    ! Large analytical test: balanced Bernoulli null, a predictor with three
    ! +1 values and one -1 value per block. The expected LM is n/3 for both
    ! model-based and HC0 inference because all squared residuals equal 1/4.
    n=30000
    allocate(big_y(n),big_mu(n),big_x(n,1),big_z(n,1))
    do j=1,n,4
        big_y(j:j+3)=[0.0_dp,1.0_dp,0.0_dp,1.0_dp]
        big_z(j:j+3,1)=[-1.0_dp,1.0_dp,1.0_dp,1.0_dp]
    end do
    big_x=1.0_dp;big_mu=0.5_dp
    fit=glm_score_test_from_null(big_y,big_mu,big_x,big_z,'binomial')
    call require(fit%status==0.and.fit%df==1,'Large analytical test')
    call check([fit%statistic],[real(n,dp)/3.0_dp],'Large model-based statistic')
    fit=glm_score_test_from_null(big_y,big_mu,big_x,big_z,'binomial','HC0')
    call require(fit%status==0.and.fit%df==1,'Large analytical HC0 test')
    call check([fit%statistic],[real(n,dp)/3.0_dp],'Large HC0 statistic')
    ! The added predictor perfectly separates the observations. A score test
    ! is still computable because the alternative need not be fitted.
    big_z(:,1)=2.0_dp*big_y-1.0_dp
    fit=glm_score_test_from_null(big_y,big_mu,big_x,big_z,'binomial')
    call require(fit%status==0.and.fit%df==1,'Separated alternative')
    call check([fit%statistic],[real(n,dp)],'Separated alternative statistic')
    print '(a,i0,a,i0,a,es14.6)' , 'PASS ',cases,' GLM score datasets; checks=',checks,'; max scaled error=',errmax
contains
    subroutine require(ok,label)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: label
        checks=checks+1
        if (.not.ok) then
            print *, label
            error stop 'Validation failed'
        end if
    end subroutine
    subroutine check(actual,expected,label)
        real(dp), intent(in) :: actual(:)
        real(dp), intent(in) :: expected(:)
        character(len=*), intent(in) :: label
        real(dp) :: err
        call require(size(actual)==size(expected),label//' shape')
        if (size(actual)==0) return
        err=maxval(abs(actual-expected)/(1.0_dp+abs(expected)))
        checks=checks+size(actual)
        errmax=max(errmax,err)
        if (.not.(err<2.0e-8_dp)) then
            print *, label,' case ',i,' error ',err
            error stop 'Numerical mismatch'
        end if
    end subroutine
end program
