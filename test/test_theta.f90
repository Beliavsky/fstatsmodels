! SPDX-License-Identifier: MIT
program test_theta
    !! Cross-check ThetaModel.fit(use_mle=False) against Python statsmodels 0.14.6.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_theta, only : theta_fit, theta_results, theta_components
    implicit none
    integer, parameter :: dp=real64, horizon=9
    character(len=24), parameter :: names(13)=[character(len=24) :: &
        'nonseasonal_interior','nonseasonal','nonseasonal_neg', &
        'add_four','mul_four','add_five','mul_six', &
        'test_add','test_mul','test_diff','test_skip','test_skip_diff','nos_add_method']
    integer :: k
    real(dp) :: ybad(4)
    type(theta_results) :: res
    do k=1,size(names)
        call reference_case(trim(names(k)))
    end do
    ybad=[1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    res=theta_fit(ybad)
    if (res%status==0) error stop 'Unspecified period accepted when deseasonalize=true'
    res=theta_fit(ybad,period=3)
    if (res%status==0) error stop 'Too few seasonal cycles accepted'
    res=theta_fit(ybad,period=1,deseasonalize=.false.)
    if (res%status==0) error stop 'Invalid period accepted'
    res=theta_fit(ybad,deseasonalize=.false.,method='bad')
    if (res%status==0) error stop 'Invalid seasonal method accepted'
    res=theta_fit(ybad,deseasonalize=.false.,smoothing_level=1.2_dp)
    if (res%status==0) error stop 'Invalid SES coefficient accepted'
    res=theta_fit(-ybad,period=2,method='multiplicative')
    if (res%status==0) error stop 'Nonpositive multiplicative series accepted'
    ybad(3)=ieee_value(0.0_dp,ieee_quiet_nan)
    res=theta_fit(ybad,deseasonalize=.false.)
    if (res%status==0) error stop 'NaN data accepted'
    ybad=[1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    res=theta_fit(ybad,deseasonalize=.false.,smoothing_level=0.0_dp)
    if (res%status/=0) error stop 'SES alpha=0 should use continuous Theta limit'
    call check_vec(res%forecast(2,theta=1.0_dp),[1.0_dp,1.0_dp],1.0e-12_dp,'theta=1, alpha=0')
    if (size(res%forecast(3,theta=0.5_dp))/=0) error stop 'Forecast accepted theta<1'
    if (size(res%forecast(-1))/=0) error stop 'Forecast accepted negative horizon'
    if (size(res%forecast(1,theta=ieee_value(0.0_dp,ieee_quiet_nan)))/=0) &
        error stop 'Forecast accepted NaN theta'
    if (size(res%forecast(2,theta=ieee_value(0.0_dp,ieee_positive_inf)))/=2) &
        error stop 'Forecast rejected infinite theta'
    print *, 'Theta: 13 independently generated Python references and edge checks PASSED'
contains
    subroutine check_vec(actual,expected,atol,label)
        real(dp), intent(in) :: actual(:)   !! Fortran result vector
        real(dp), intent(in) :: expected(:) !! independent Python vector
        real(dp), intent(in) :: atol        !! absolute error tolerance
        character(len=*), intent(in) :: label !! comparison description
        real(dp) :: err
        if (size(actual)/=size(expected)) then
            print *, label,': wrong length',size(actual),size(expected)
            error stop 'Theta vector length mismatch'
        end if
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite Theta result'
        err=maxval(abs(actual-expected))
        if (err>atol) then
            print *, 'Theta mismatch: ',label,': ',err
            print *, 'max at',maxloc(abs(actual-expected),dim=1)
            print *, 'actual: ',actual(1:min(7,size(actual)))
            print *, 'reference: ',expected(1:min(7,size(expected)))
            error stop 'Theta numerical mismatch'
        end if
    end subroutine check_vec

    subroutine reference_case(name)
        character(len=*), intent(in) :: name !! fixture case
        real(dp), allocatable :: y(:),z(:),sf(:),fitted(:),resid(:),levels(:), &
            trend(:),ses(:),season(:),fc1(:),fc2(:),fc4(:),fci(:)
        real(dp) :: b0,alpha,one_step,stat,sse
        integer :: unit,n,m,do_des,do_test,do_diff,has_season,nsf
        character(len=16) :: method
        character(len=3) :: py_method
        character(len=256) :: path
        type(theta_results) :: fit,optimized
        type(theta_components) :: parts

        path='test/data/theta_ref_'//trim(name)//'.txt'
        open(newunit=unit,file=trim(path),status='old',action='read')
        read(unit,*) n,m,do_des,do_test,do_diff,method
        read(unit,*) has_season,py_method,nsf
        read(unit,*) b0,alpha,one_step,stat,sse
        allocate(y(n),z(n),sf(nsf),fitted(n),resid(n),levels(n))
        allocate(trend(horizon),ses(horizon),season(horizon),fc1(horizon), &
            fc2(horizon),fc4(horizon),fci(horizon))
        read(unit,*) y
        read(unit,*) z
        if (nsf>0) read(unit,*) sf
        read(unit,*) fitted
        read(unit,*) resid
        read(unit,*) levels
        read(unit,*) trend
        read(unit,*) ses
        read(unit,*) season
        read(unit,*) fc1
        read(unit,*) fc2
        read(unit,*) fc4
        read(unit,*) fci
        close(unit)
        if (m==0) then
            fit=theta_fit(y,deseasonalize=do_des==1, use_test=do_test==1, &
                method=trim(method),difference=do_diff==1,smoothing_level=alpha)
        else
            fit=theta_fit(y,period=m,deseasonalize=do_des==1,use_test=do_test==1, &
                method=trim(method),difference=do_diff==1,smoothing_level=alpha)
        end if
        if (fit%status/=0) then
            print *, name,fit%message
            error stop 'Python reference case not fitted'
        end if
        if (fit%deseasonalized.neqv.(has_season==1)) error stop 'Wrong seasonality selection'
        if (fit%method/=py_method) error stop 'Wrong decomposition method'
        if (fit%nobs/=n.or.fit%period/=m) error stop 'Wrong Theta metadata'
        call check_vec([fit%b0,fit%alpha,fit%one_step,fit%seasonality_stat,fit%ses_sse], &
            [b0,alpha,one_step,stat,sse],3.0e-8_dp,name//' scalars')
        call check_vec(fit%adjusted_y,z,3.0e-8_dp,name//' adjusted')
        call check_vec(fit%seasonal_factors,sf,3.0e-8_dp,name//' seasonal factors')
        call check_vec(fit%fittedvalues,fitted,3.0e-8_dp,name//' fitted')
        call check_vec(fit%resid,resid,3.0e-8_dp,name//' residuals')
        call check_vec(fit%level,levels,3.0e-8_dp,name//' levels')
        parts=fit%forecast_components(horizon)
        call check_vec(parts%trend,trend,3.0e-8_dp,name//' trend')
        call check_vec(parts%ses,ses,3.0e-8_dp,name//' ses')
        call check_vec(parts%seasonal,season,3.0e-8_dp,name//' season')
        call check_vec(fit%forecast(horizon,theta=1.0_dp),fc1,3.0e-8_dp,name//' theta=1')
        call check_vec(fit%forecast(horizon),fc2,3.0e-8_dp,name//' theta=2')
        call check_vec(fit%forecast(horizon,theta=4.0_dp),fc4,3.0e-8_dp,name//' theta=4')
        call check_vec(fit%forecast(horizon,theta=ieee_value(0.0_dp,ieee_positive_inf)), &
            fci,3.0e-8_dp,name//' theta=infinity')
        if (m==0) then
            optimized=theta_fit(y,deseasonalize=.false.,method=trim(method))
        else
            optimized=theta_fit(y,period=m,deseasonalize=do_des==1,use_test=do_test==1, &
                method=trim(method),difference=do_diff==1)
        end if
        if (optimized%status/=0 .or..not.optimized%converged) then
            print *, name,optimized%message
            error stop 'Theta numerical optimization failed'
        end if
        if (abs(optimized%alpha-alpha)>3.0e-4_dp) then
            print *, name,' alpha = ',optimized%alpha,' Python alpha = ',alpha
            error stop 'Theta alpha differs from Python optimizer'
        end if
        if (optimized%ses_sse>sse+1.0e-3_dp) error stop 'SES estimated fit worsened Python SSE'
        if (optimized%iterations<1) error stop 'SES optimizer did not iterate'
    end subroutine reference_case
end program test_theta
