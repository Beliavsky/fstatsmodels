! SPDX-License-Identifier: MIT
program test_exponential_smoothing
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_exponential_smoothing, only : holt_winters_fit, holt_winters_results, &
        ets_fit, ets_results, smoothing_results
    implicit none
    integer, parameter :: dp=real64, nobs=64, horizon=8
    real(dp) :: y(nobs)
    type(holt_winters_results) :: hw,baseline
    type(ets_results) :: ets,ets_baseline
    integer :: unit,i
    character(len=9), parameter :: names(18)=[character(len=9) :: &
        'hw_ses','hw_holt','hw_damped','hw_aaa','hw_aam','hw_mmm','hw_naa', &
        'ets_ann','ets_aaa','ets_aam','ets_mam','ets_mmm','ets_mmn','ets_amn', &
        'ets_naa','ets_maa','ets_mma','ets_ama']
    open(newunit=unit,file='test/data/smoothing_endog.txt',status='old')
    do i=1,nobs
        read(unit,*) y(i)
    end do
    close(unit)
    do i=1,size(names)
        call reference_case(trim(names(i)))
    end do
    baseline=holt_winters_fit(y,initialization_method='known',initial_level=27.2_dp, &
        smoothing_level=0.3_dp,optimized=.false.)
    hw=holt_winters_fit(y,initialization_method='known',initial_level=27.2_dp,max_iter=1200)
    if (hw%status/=0) error stop 'Optimized Holt-Winters SES did not converge'
    if (hw%sse>baseline%sse+1.0e-8_dp) error stop 'Holt-Winters optimization worsened SSE'
    ets_baseline=ets_fit(y,error='mul',trend='add',seasonal='mul',seasonal_periods=4, &
        initialization_method='known',initial_level=27.2_dp,initial_trend=0.24_dp, &
        initial_seasonal=[1.06_dp,0.98_dp,0.94_dp,1.02_dp],smoothing_level=.33_dp, &
        smoothing_trend=.067_dp,smoothing_seasonal=.12_dp,optimized=.false.)
    ets=ets_fit(y,error='mul',trend='add',seasonal='mul',seasonal_periods=4, &
        initialization_method='known',initial_level=27.2_dp,initial_trend=0.24_dp, &
        initial_seasonal=[1.06_dp,0.98_dp,0.94_dp,1.02_dp],max_iter=4000)
    if (ets%status==1) error stop 'Optimized ETS returned invalid parameters'
    if (ets%llf<ets_baseline%llf-1.0e-5_dp) error stop 'ETS ML optimization worsened likelihood'
    if (.not.all(ieee_is_finite(ets%forecast(40)))) error stop 'ETS forecast is nonfinite'
    ets=ets_fit(y,error='add',trend='add',seasonal='add',seasonal_periods=4, &
        initialization_method='estimated',max_iter=4000)
    if (ets%status==1) error stop 'Estimated-state ETS fit is invalid'
    if (.not.all(ieee_is_finite(ets%fittedvalues))) error stop 'Estimated-state ETS fittedvalues invalid'
    ets=ets_fit(y,error='mul',seasonal='add',seasonal_periods=4, &
        initialization_method='known',initial_level=27.2_dp)
    if (ets%status==0) error stop 'Accepted incomplete known seasonal initialization'
    ets=ets_fit(y,error='add',trend='add',initialization_method='known',initial_level=27.2_dp, &
        initial_trend=0.24_dp,smoothing_level=.2_dp,smoothing_trend=.3_dp)
    if (ets%status==0) error stop 'Accepted beta > alpha in ETS'
    hw=holt_winters_fit(y,seasonal='mul',seasonal_periods=4,initialization_method='known', &
        initial_level=27.2_dp,initial_seasonal=[1.0_dp,1.0_dp])
    if (hw%status==0) error stop 'Accepted wrong initial seasonal array size'
    hw=holt_winters_fit(y,damped_trend=.true.)
    if (hw%status==0) error stop 'Accepted damped trend without trend'
    ets=ets_fit(-y,error='mul')
    if (ets%status==0) error stop 'Accepted nonpositive data with mul error'
    print *, 'Holt-Winters / ETS: 18 Python references, optimization and error tests PASSED'
contains
    subroutine assert_near(actual,expected,atol,context)
        real(dp), intent(in) :: actual(:)    !! Fortran values
        real(dp), intent(in) :: expected(:)  !! independently generated reference
        real(dp), intent(in) :: atol         !! absolute numeric tolerance
        character(len=*), intent(in) :: context !! test diagnostic
        real(dp) :: err
        if (size(actual)/=size(expected)) then
            print *, context,': expected size ',size(expected),' actual ',size(actual)
            error stop 'Unexpected smoothing array length'
        end if
        if (.not.all(ieee_is_finite(actual))) error stop 'Nonfinite value in smoothing results'
        err=maxval(abs(actual-expected))
        if (err>atol) then
            print *, 'Mismatch ',context,': maximum absolute error ',err
            print *, 'Mismatch at index: ',maxloc(abs(actual-expected),dim=1)
            print *, 'First ten actual: ',actual(1:min(10,size(actual)))
            print *, 'First ten expected: ',expected(1:min(10,size(expected)))
            error stop 'Smoothing reference mismatch'
        end if
    end subroutine assert_near

    subroutine check_model(res,name,ref_fitted,ref_level,ref_trend,ref_season,ref_forecast, &
                           ref_sse,ref_llf)
        class(smoothing_results), intent(in) :: res !! fitted Fortran model
        character(len=*), intent(in) :: name !! reference case label
        real(dp), intent(in) :: ref_fitted(:) !! one-step predictions
        real(dp), intent(in) :: ref_level(:) !! filtered levels
        real(dp), intent(in) :: ref_trend(:) !! filtered trend
        real(dp), intent(in) :: ref_season(:) !! filtered seasons
        real(dp), intent(in) :: ref_forecast(:) !! future means
        real(dp), intent(in) :: ref_sse !! sum squared innovations
        real(dp), intent(in) :: ref_llf !! concentrated Gaussian log likelihood
        if (res%status/=0) then
            print *, 'Case ',name,': ',trim(res%message)
            error stop 'Known-parameter smoothing failed'
        end if
        call assert_near(res%fittedvalues,ref_fitted,3.0e-9_dp,name//' fitted')
        call assert_near(res%level,ref_level,3.0e-9_dp,name//' levels')
        call assert_near(res%trend,ref_trend,3.0e-9_dp,name//' trends')
        call assert_near(res%seasonal,ref_season,3.0e-9_dp,name//' seasons')
        call assert_near(res%forecast(horizon),ref_forecast,3.0e-9_dp,name//' forecast')
        call assert_near([res%sse,res%llf],[ref_sse,ref_llf],3.0e-9_dp,name//' likelihood')
        if (size(res%forecast(0))/=0) error stop 'Zero-step forecast length incorrect'
    end subroutine check_model

    subroutine reference_case(name)
        character(len=*), intent(in) :: name !! reference fixture basename
        type(holt_winters_results) :: rh
        type(ets_results) :: re
        real(dp) :: a,b,g,phi,l0,b0,r_sse,r_llf
        real(dp), allocatable :: seas0(:)
        real(dp) :: rv(nobs),rl(nobs),rb(nobs),rs(nobs),rf(horizon)
        integer :: u,n,m
        logical :: damp
        character(len=3) :: kind,td,sd,ed
        open(newunit=u,file='test/data/smoothing_ref_'//name//'.txt',status='old')
        read(u,*) kind,td,sd,ed,damp
        read(u,*) n,m
        if (n/=nobs) error stop 'Bad fixture shape'
        read(u,*) a,b,g,phi,l0,b0
        allocate(seas0(max(1,m)))
        read(u,*) seas0
        read(u,*) rv
        read(u,*) rl
        read(u,*) rb
        read(u,*) rs
        read(u,*) rf
        read(u,*) r_sse,r_llf
        close(u)
        if (kind=='hw') then
            if (td=='non'.and.sd=='non') then
                rh=holt_winters_fit(y,initialization_method='known',initial_level=l0, &
                    smoothing_level=a,optimized=.false.)
            else if (sd=='non') then
                if (damp) then
                    rh=holt_winters_fit(y,trend=td,damped_trend=.true.,initialization_method='known', &
                        initial_level=l0,initial_trend=b0,smoothing_level=a,smoothing_trend=b, &
                        damping_trend=phi,optimized=.false.)
                else
                    rh=holt_winters_fit(y,trend=td,initialization_method='known', &
                        initial_level=l0,initial_trend=b0,smoothing_level=a,smoothing_trend=b, &
                        optimized=.false.)
                end if
            else if (td=='non') then
                rh=holt_winters_fit(y,seasonal=sd,seasonal_periods=m,initialization_method='known', &
                    initial_level=l0,initial_seasonal=seas0(1:m),smoothing_level=a, &
                    smoothing_seasonal=g,optimized=.false.)
            else
                if (damp) then
                    rh=holt_winters_fit(y,trend=td,seasonal=sd,seasonal_periods=m,damped_trend=.true., &
                        initialization_method='known',initial_level=l0,initial_trend=b0, &
                        initial_seasonal=seas0(1:m),smoothing_level=a,smoothing_trend=b, &
                        smoothing_seasonal=g,damping_trend=phi,optimized=.false.)
                else
                    rh=holt_winters_fit(y,trend=td,seasonal=sd,seasonal_periods=m, &
                        initialization_method='known',initial_level=l0,initial_trend=b0, &
                        initial_seasonal=seas0(1:m),smoothing_level=a,smoothing_trend=b, &
                        smoothing_seasonal=g,optimized=.false.)
                end if
            end if
            call check_model(rh,name,rv,rl,rb,rs,rf,r_sse,r_llf)
        else
            if (td=='non'.and.sd=='non') then
                re=ets_fit(y,error=ed,initialization_method='known',initial_level=l0, &
                    smoothing_level=a,optimized=.false.)
            else if (sd=='non') then
                if (damp) then
                    re=ets_fit(y,error=ed,trend=td,damped_trend=.true.,initialization_method='known', &
                        initial_level=l0,initial_trend=b0,smoothing_level=a,smoothing_trend=b, &
                        damping_trend=phi,optimized=.false.)
                else
                    re=ets_fit(y,error=ed,trend=td,initialization_method='known', &
                        initial_level=l0,initial_trend=b0,smoothing_level=a,smoothing_trend=b, &
                        optimized=.false.)
                end if
            else if (td=='non') then
                re=ets_fit(y,error=ed,seasonal=sd,seasonal_periods=m,initialization_method='known', &
                    initial_level=l0,initial_seasonal=seas0(1:m),smoothing_level=a, &
                    smoothing_seasonal=g,optimized=.false.)
            else
                if (damp) then
                    re=ets_fit(y,error=ed,trend=td,seasonal=sd,seasonal_periods=m,damped_trend=.true., &
                        initialization_method='known',initial_level=l0,initial_trend=b0, &
                        initial_seasonal=seas0(1:m),smoothing_level=a,smoothing_trend=b, &
                        smoothing_seasonal=g,damping_trend=phi,optimized=.false.)
                else
                    re=ets_fit(y,error=ed,trend=td,seasonal=sd,seasonal_periods=m, &
                        initialization_method='known',initial_level=l0,initial_trend=b0, &
                        initial_seasonal=seas0(1:m),smoothing_level=a,smoothing_trend=b, &
                        smoothing_seasonal=g,optimized=.false.)
                end if
            end if
            call check_model(re,name,rv,rl,rb,rs,rf,r_sse,r_llf)
        end if
    end subroutine reference_case
end program test_exponential_smoothing
