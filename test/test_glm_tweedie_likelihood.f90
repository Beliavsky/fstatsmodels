! SPDX-License-Identifier: MIT
program test_glm_tweedie_likelihood
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan, ieee_value, ieee_quiet_nan
    use statsmodels, only: tweedie_loglike_obs, tweedie_loglike, glm_tweedie, glm_tweedie_log, glm_power_results
    implicit none
    integer :: u,n,i,checks
    real(dp) :: y,mu,p,phi,w,expected,maxerr,actual,err,nan,h,score,ref,scale_factor
    real(dp) :: ys(5),mus(5),fw(5),vw(5),x(8,1),response(8),weights(8)
    type(glm_power_results) :: fit,other
    maxerr=0.0_dp; checks=0
    open(newunit=u,file='test/fixtures/glm_tweedie_likelihood_reference.dat',status='old',action='read')
    read(u,*) n
    do i=1,n
        read(u,*) y,mu,p,phi,w,expected
        actual=tweedie_loglike_obs(y,mu,p,phi,w)
        call check(actual,expected,'observation reference',3.0e-10_dp)
    end do
    close(u)
    ys=[0.0_dp,0.3_dp,1.5_dp,3.0_dp,12.0_dp]
    mus=[0.2_dp,0.5_dp,1.8_dp,2.4_dp,3.0_dp]
    fw=[2.0_dp,0.0_dp,1.5_dp,0.5_dp,2.0_dp]
    vw=[0.2_dp,1.0_dp,2.0_dp,0.8_dp,1.5_dp]
    p=1.35_dp; phi=0.7_dp
    ref=sum(fw*tweedie_loglike_obs(ys,mus,p,phi,vw))
    call check(tweedie_loglike(ys,mus,p,phi,fw,vw),ref,'weighted total',1.0e-13_dp)
    call check(tweedie_loglike(pack(ys,fw>0),pack(mus,fw>0),p,phi,pack(fw,fw>0),pack(vw,fw>0)), &
        ref,'zero frequency deletion',1.0e-13_dp)
    call check(tweedie_loglike(ys,mus,p,phi*7.0_dp,fw,vw*7.0_dp),ref,'dispersion/weight scaling',1.0e-13_dp)
    call check(tweedie_loglike(ys,mus,p,phi),sum(tweedie_loglike_obs(ys,mus,p,phi)), &
        'default weights',1.0e-13_dp)
    call check(tweedie_loglike(ys,mus,p,phi,fw*0.0_dp),0.0_dp,'all zero weights',1.0e-13_dp)
    ! Differentiate the exact log likelihood with respect to mu: existing GLM quasi-score.
    do i=1,5
        h=1.0e-5_dp*mus(i)
        score=(tweedie_loglike_obs(ys(i),mus(i)+h,p,phi,vw(i))- &
            tweedie_loglike_obs(ys(i),mus(i)-h,p,phi,vw(i)))/(2.0_dp*h)
        call check(score,vw(i)*(ys(i)-mus(i))/(phi*mus(i)**p),'mean score',1.0e-8_dp)
    end do
    nan=ieee_value(0.0_dp,ieee_quiet_nan)
    if (.not.ieee_is_nan(tweedie_loglike_obs(-1.0_dp,1.0_dp,p,phi))) error stop 'negative response'
    if (.not.ieee_is_nan(tweedie_loglike_obs(1.0_dp,0.0_dp,p,phi))) error stop 'zero mean'
    if (.not.ieee_is_nan(tweedie_loglike_obs(1.0_dp,1.0_dp,0.5_dp,phi))) error stop 'power outside range'
    if (.not.ieee_is_nan(tweedie_loglike_obs(1.0_dp,1.0_dp,p,0.0_dp))) error stop 'zero dispersion'
    if (.not.ieee_is_nan(tweedie_loglike_obs(1.0_dp,1.0_dp,p,phi,nan))) error stop 'NaN weight'
    if (.not.ieee_is_nan(tweedie_loglike_obs(1.0_dp,1.0_dp,p,1.0e-14_dp))) error stop 'series budget'
    if (.not.ieee_is_nan(tweedie_loglike(ys,mus(:4),p,phi))) error stop 'mismatched shapes'
    if (.not.ieee_is_nan(tweedie_loglike(ys,mus,p,phi,-fw))) error stop 'negative frequency'
    if (.not.ieee_is_nan(tweedie_loglike(ys,mus,p,phi,var_weights=vw(:4)))) error stop 'weight shape'
    ! A zero-weight positive response outside the series budget is not evaluated.
    call check(tweedie_loglike([0.0_dp,1.0_dp],[1.0_dp,1.0_dp],1.5_dp,1.0e-14_dp,[1.0_dp,0.0_dp]), &
        -2.0e14_dp,'zero weight series budget',1.0e-13_dp)
    ! Fit likelihood and AIC/BIC, and mixed density/mass change of units.
    x(:,1)=[0.0_dp,-0.3_dp,-0.1_dp,-0.5_dp,0.1_dp,0.2_dp,0.3_dp,0.5_dp]
    response=[0.0_dp,0.6_dp,1.3_dp,0.9_dp,0.0_dp,1.4_dp,2.1_dp,1.8_dp]
    weights=[2.0_dp,1.0_dp,1.5_dp,0.5_dp,2.0_dp,1.0_dp,0.0_dp,2.0_dp]
    p=1.5_dp
    fit=glm_tweedie_log(response,x,p,add_intercept=.true.,freq_weights=weights)
    if (fit%status/=0) error stop 'log fit'
    call check(fit%llf,tweedie_loglike(response,fit%fittedvalues,p,fit%scale,weights),'fit likelihood',1.0e-13_dp)
    call check(fit%aic,-2.0_dp*fit%llf+4.0_dp,'fit AIC',1.0e-13_dp)
    call check(fit%bic_llf,-2.0_dp*fit%llf+2.0_dp*log(sum(weights)),'fit BIC',1.0e-13_dp)
    ! Symmetric response/design pairs ensure an interior identity-link solution.
    x(:,1)=[-0.5_dp,0.5_dp,-0.3_dp,0.3_dp,-0.1_dp,0.1_dp,-0.4_dp,0.4_dp]
    response=[0.0_dp,0.0_dp,1.3_dp,1.3_dp,0.9_dp,0.9_dp,1.8_dp,1.8_dp]
    weights=[2.0_dp,2.0_dp,1.5_dp,1.5_dp,1.0_dp,1.0_dp,2.0_dp,2.0_dp]
    scale_factor=1000.0_dp
    other=glm_tweedie(response*scale_factor,x,p,link='identity',add_intercept=.true.,freq_weights=weights)
    fit=glm_tweedie(response,x,p,link='identity',add_intercept=.true.,freq_weights=weights)
    if (fit%status/=0.or.other%status/=0) error stop 'scaled identity fits'
    call check(other%llf,fit%llf-sum(weights,mask=response>0.0_dp)*log(scale_factor),'mixed measure scaling',1.0e-9_dp)
    print '(a,i0,a,i0,a,es12.4)', 'PASS Tweedie likelihood: ',n,' reference cases, ',checks, &
        ' numerical checks; max scaled error ',maxerr
contains
    subroutine check(a,b,label,tol)
        real(dp), intent(in) :: a,b,tol
        character(len=*), intent(in) :: label
        if (.not.ieee_is_finite(a)) then
            print *,trim(label),i,a,b
            error stop 'nonfinite likelihood'
        end if
        err=abs(a-b)/(1.0_dp+abs(b)); maxerr=max(maxerr,err); checks=checks+1
        if (err>tol) then
            print *,trim(label),i,a,b,err,tol
            error stop 'likelihood mismatch'
        end if
    end subroutine check
end program test_glm_tweedie_likelihood
