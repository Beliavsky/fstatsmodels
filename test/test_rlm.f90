! SPDX-License-Identifier: MIT
! v0.30.0 robust regression: comparisons with Python statsmodels 0.14.6.
program test_rlm
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use statsmodels_robust, only: rlm_fit, rlm_results
    implicit none
    integer, parameter :: dp=real64, n=96
    real(dp) :: x(n,2), design(n,3), y(n), t, xnew(2,2), expected(3)
    real(dp), parameter :: huber_params(3) = [ &
        0.725502472424619071_dp, 1.26848227159430049_dp, -0.799967346042822269_dp ]
    real(dp), parameter :: tukey_params(3) = [ &
        0.717600393794217140_dp, 1.26617846582016158_dp, -0.797190879633651539_dp ]
    real(dp), parameter :: hampel_params(3) = [ &
        0.717355070258101302_dp, 1.26603299385109924_dp, -0.797744646287597892_dp ]
    real(dp), parameter :: huber_h1(3) = [ &
        0.0488784194691172513_dp, 0.0384288182706778378_dp, 0.0357739532673084920_dp ]
    real(dp), parameter :: huber_h2(3) = [ &
        0.0492431847612947310_dp, 0.0383883389126535440_dp, 0.0364189517184314027_dp ]
    real(dp), parameter :: huber_h3(3) = [ &
        0.0495625863551326928_dp, 0.0383149269574290727_dp, 0.0370279150908995464_dp ]
    real(dp), parameter :: tukey_h1(3) = [ &
        0.0442473507018769641_dp, 0.0347878146951073677_dp, 0.0323844893800479400_dp ]
    real(dp), parameter :: tukey_h2(3) = [ &
        0.0444903154083510638_dp, 0.0347424562857422820_dp, 0.0329575466900404249_dp ]
    real(dp), parameter :: tukey_h3(3) = [ &
        0.0446864017336491837_dp, 0.0346613810031059025_dp, 0.0334919335378273328_dp ]
    real(dp), parameter :: hampel_h1(3) = [ &
        0.0417237341332790945_dp, 0.0328037161184176335_dp, 0.0305374627746425251_dp ]
    real(dp), parameter :: hampel_h2(3) = [ &
        0.0420351061096474535_dp, 0.0327691620147777113_dp, 0.0310880481696558103_dp ]
    real(dp), parameter :: hampel_h3(3) = [ &
        0.0423077545980352770_dp, 0.0327064958947341777_dp, 0.0316078731993055390_dp ]
    type(rlm_results) :: fit
    integer :: i
    do i=1,n
        t=real(i,dp)
        x(i,1)=sin(t/9.0_dp)+0.015_dp*t
        x(i,2)=cos(t/7.0_dp)+0.008_dp*t
        y(i)=0.7_dp+1.3_dp*x(i,1)-0.85_dp*x(i,2)+0.28_dp*sin(t*0.7_dp)+0.08_dp*cos(t*0.13_dp)
        if (mod(i,17)==0) y(i)=y(i)+5.0_dp
        if (mod(i,29)==0) y(i)=y(i)-4.0_dp
    end do
    design(:,1)=1.0_dp
    design(:,2:)=x
    call check_model('huber H1', 'huber','H1',huber_params,huber_h1,0.301122072309546629_dp)
    call check_model('huber H2', 'huber','H2',huber_params,huber_h2,0.301122072309546629_dp)
    call check_model('huber H3', 'huber','H3',huber_params,huber_h3,0.301122072309546629_dp)
    call check_model('tukey H1', 'tukey','H1',tukey_params,tukey_h1,0.308554623148632690_dp)
    call check_model('tukey H2', 'tukey','H2',tukey_params,tukey_h2,0.308554623148632690_dp)
    call check_model('tukey H3', 'tukey','H3',tukey_params,tukey_h3,0.308554623148632690_dp)
    call check_model('hampel H1','hampel','H1',hampel_params,hampel_h1,0.307781227215794151_dp)
    call check_model('hampel H2','hampel','H2',hampel_params,hampel_h2,0.307781227215794151_dp)
    call check_model('hampel H3','hampel','H3',hampel_params,hampel_h3,0.307781227215794151_dp)

    fit=rlm_fit(y,design,norm='huber')
    if (fit%status/=0 .or. fit%inserted_intercept) error stop 'Explicit-constant robust model failed'
    call check_vector('explicit constant',fit%params,huber_params)
    fit=rlm_fit(y,x,add_intercept=.true.,norm='huber',update_scale=.false.)
    if (fit%status/=0 .or. .not. fit%converged) error stop 'Fixed-scale model failed'
    fit=rlm_fit(y,x,add_intercept=.true.,norm='huber',tuning=1.5_dp)
    if (fit%status/=0 .or. .not. fit%converged) error stop 'Custom Huber tuning failed'
    fit=rlm_fit(y,x,add_intercept=.true.,norm='tukey',tuning=4.685_dp)
    if (fit%status/=0) error stop 'Custom Tukey tuning failed'
    fit=rlm_fit(y,x,add_intercept=.true.,norm='hampel',hampel_a=1.5_dp, &
                hampel_b=3.5_dp,hampel_c=7.0_dp)
    if (fit%status/=0) error stop 'Custom Hampel tuning failed'
    fit=rlm_fit(y,x,add_intercept=.true.,norm='huber',max_iter=1)
    if (fit%status==0) error stop 'Prematurely stopped IRLS incorrectly succeeded'
    fit=rlm_fit(y,x,add_intercept=.true.,norm='bogus')
    if (fit%status==0) error stop 'Invalid norm accepted'
    fit=rlm_fit(y,x,add_intercept=.true.,cov_type='ZZ')
    if (fit%status==0) error stop 'Invalid robust covariance accepted'
    fit=rlm_fit(y,x,add_intercept=.true.,tuning=-1.0_dp)
    if (fit%status==0) error stop 'Invalid robust tuning accepted'
    fit=rlm_fit(y,x,add_intercept=.true.,norm='hampel',hampel_a=5.0_dp,hampel_b=3.0_dp)
    if (fit%status==0) error stop 'Invalid Hampel tuning accepted'
    fit=rlm_fit(y,spread(x(:,1),2,2),add_intercept=.true.)
    if (fit%status==0) error stop 'Rank-deficient robust model succeeded'
    fit=rlm_fit(y,x,add_intercept=.true.)
    if (fit%status/=0) error stop 'Default robust model failed'
    xnew(1,:)=[0.2_dp,-0.4_dp]
    xnew(2,:)=[0.7_dp,0.1_dp]
    expected=fit%params
    call check_scalar('predict row 1',fit%predict(xnew),1, &
        expected(1)+expected(2)*xnew(1,1)+expected(3)*xnew(1,2))
    if (size(fit%predict(reshape([0.1_dp,0.2_dp,0.3_dp,0.4_dp],[1,4])))/=0) &
        error stop 'Invalid prediction shape accepted'
    print *, 'test_rlm: PASS'
contains
    subroutine check_model(label,norm,cov,params,bse,scale)
        character(len=*), intent(in) :: label     !! model identifier
        character(len=*), intent(in) :: norm      !! robust norm
        character(len=*), intent(in) :: cov       !! H1, H2, H3
        real(dp), intent(in) :: params(:)         !! Python reference coefficients
        real(dp), intent(in) :: bse(:)            !! Python reference standard errors
        real(dp), intent(in) :: scale            !! Python reference MAD scale
        type(rlm_results) :: z
        z=rlm_fit(y,x,add_intercept=.true.,norm=norm,cov_type=cov)
        if (z%status/=0 .or. .not. z%converged) then
            print *, trim(label),' ',trim(z%message)
            error stop 'RLM fit did not converge'
        end if
        if (.not. z%inserted_intercept .or. z%iterations<1) error stop 'RLM metadata wrong'
        call check_vector(trim(label)//' params',z%params,params)
        call check_vector(trim(label)//' bse',z%bse,bse)
        call check_value(trim(label)//' scale',z%scale,scale)
        if (z%nobs/=n .or. z%df_resid/=n-3) error stop 'RLM degrees of freedom wrong'
        if (maxval(abs(z%fittedvalues-matmul(z%exog,z%params)))>1.0e-10_dp) &
            error stop 'RLM fitted values wrong'
        if (maxval(abs(z%resid-(y-z%fittedvalues)))>1.0e-10_dp) error stop 'RLM residuals wrong'
        if (any(z%weights<0.0_dp) .or. any(z%weights>1.0_dp) .or. &
            .not. all(ieee_is_finite(z%pvalues))) error stop 'RLM weights or probabilities invalid'
        if (norm/='huber' .and. minval(z%weights)/=0.0_dp) error stop 'Outliers were not downweighted'
    end subroutine check_model
    subroutine check_value(label, got, expected)
        character(len=*), intent(in) :: label   !! field name
        real(dp), intent(in) :: got             !! observed result
        real(dp), intent(in) :: expected        !! statsmodels reference
        if (.not. ieee_is_finite(got)) error stop 'RLM returned nonfinite value'
        if (abs(got-expected)>2.0e-7_dp*max(1.0_dp,abs(expected))) then
            print *, trim(label),got,expected
            error stop 'RLM mismatch with Python statsmodels'
        end if
    end subroutine check_value
    subroutine check_vector(label,got,expected)
        character(len=*), intent(in) :: label   !! field name
        real(dp), intent(in) :: got(:)          !! observed vector
        real(dp), intent(in) :: expected(:)     !! reference vector
        integer :: j
        if (size(got)/=size(expected)) error stop 'RLM vector shape mismatch'
        do j=1,size(got)
            call check_value(label,got(j),expected(j))
        end do
    end subroutine check_vector
    subroutine check_scalar(label, got, ix, expected)
        character(len=*), intent(in) :: label !! scalar field label
        real(dp), intent(in) :: got(:)         !! predicted values
        integer, intent(in) :: ix             !! first prediction index
        real(dp), intent(in) :: expected      !! expected first prediction
        if (size(got)<ix) error stop 'Prediction missing'
        call check_value(label,got(ix),expected)
    end subroutine check_scalar
end program test_rlm
