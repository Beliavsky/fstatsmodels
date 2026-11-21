! SPDX-License-Identifier: MIT
program test_ss_exponential_smoothing
    !! Compare with independently produced Python statsmodels 0.14.6 results.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_ss_exponential_smoothing, only : ss_exponential_smoothing_fit, &
        ss_exponential_smoothing_results, ss_es_forecast_results
    implicit none
    integer, parameter :: dp=real64
    character(len=28), parameter :: names(18)=[character(len=28) :: &
        'ses', 'holt', 'damped', 'season4', 'season5', 'holt_season4', &
        'damped_season4', 'missing_ses', 'missing_holt', 'missing_season4', &
        'missing_damped_season4', 'missing_season6', 'missing_initial_ses', &
        'missing_initial_holt_season4', &
        'simple_ses', 'simple_holt', 'simple_season4', 'simple_holt_season4']
    type(ss_exponential_smoothing_results) :: bad, estimated
    type(ss_es_forecast_results) :: forecast
    real(dp) :: ybad(12),s0(4)
    integer :: j
    do j=1,size(names)
        call reference_case(trim(names(j)))
    end do
    call optimizer_case('ses',-43.04530199116958_dp)
    call optimizer_case('holt',-32.82849743712701_dp)
    call optimizer_case('damped_season4',-43.17857302952641_dp)
    call optimizer_case('missing_ses',-31.87460799680234_dp)
    ybad=[(real(j,dp),j=1,12)]
    bad=ss_exponential_smoothing_fit(ybad,trend=.false.,damped_trend=.true.)
    if (bad%status==0) error stop 'Damped trend without trend accepted'
    bad=ss_exponential_smoothing_fit(ybad,seasonal_periods=1)
    if (bad%status==0) error stop 'Seasonal period one accepted'
    bad=ss_exponential_smoothing_fit(ybad,initialization_method='known')
    if (bad%status==0) error stop 'Known initial state not required'
    bad=ss_exponential_smoothing_fit(ybad,initialization_method='known',initial_level=1.0_dp, &
        trend=.true.,initial_trend=0.1_dp,smoothing_level=0.2_dp,smoothing_trend=0.3_dp)
    if (bad%status==0) error stop 'beta>alpha accepted'
    bad=ss_exponential_smoothing_fit(ybad,initialization_method='known',initial_level=1.0_dp, &
        seasonal_periods=4,initial_seasonal=[0.1_dp,0.2_dp,0.3_dp], &
        smoothing_level=0.8_dp,smoothing_seasonal=0.3_dp)
    if (bad%status==0) error stop 'gamma>1-alpha accepted'
    ! Free parameters must get feasible starting values when other parameters are fixed.
    bad=ss_exponential_smoothing_fit(ybad,trend=.true.,initialization_method='known', &
        initial_level=1.0_dp,initial_trend=1.0_dp,smoothing_level=0.001_dp,max_iter=100)
    if (bad%status==1) error stop 'Free beta with small fixed alpha rejected'
    bad=ss_exponential_smoothing_fit(ybad,trend=.true.,initialization_method='known', &
        initial_level=1.0_dp,initial_trend=1.0_dp,smoothing_trend=0.7_dp,max_iter=100)
    if (bad%status==1) error stop 'Free alpha with fixed high beta rejected'
    bad=ss_exponential_smoothing_fit(ybad,initialization_method='known',initial_level=1.0_dp, &
        smoothing_level=0.2_dp,optimized=.false.)
    forecast=bad%forecast(0)
    if (forecast%status==0) error stop 'Zero horizon accepted'
    forecast=bad%forecast(2,z_score=-0.1_dp)
    if (forecast%status==0) error stop 'Negative z-score accepted'
    ybad(3)=ieee_value(0.0_dp,ieee_positive_inf)
    bad=ss_exponential_smoothing_fit(ybad,initialization_method='known',initial_level=1.0_dp)
    if (bad%status==0) error stop 'Infinite input accepted'
    ybad(3)=ieee_value(0.0_dp,ieee_quiet_nan)
    bad=ss_exponential_smoothing_fit(ybad,initialization_method='known',initial_level=1.0_dp, &
        smoothing_level=0.2_dp,optimized=.false.)
    if (bad%status/=0.or..not.ieee_is_nan(bad%resid(3))) error stop 'Missing value not handled'
    ybad=[(real(j,dp),j=1,12)]
    ! Include the m-1 known initialization form: last seasonal is minus the sum.
    s0=[0.5_dp,-0.25_dp,-0.1_dp,-0.15_dp]
    bad=ss_exponential_smoothing_fit(ybad,seasonal_periods=4,initialization_method='known', &
        initial_level=1.0_dp,initial_seasonal=s0(:3),optimized=.false.)
    if (bad%status/=0) error stop 'Known m-1 seasonal states should be accepted'
    call check_vec(bad%initial_seasonal,s0,1.0e-12_dp,'m-1 known seasonal normalization')
    ! End-to-end fitting: smoothing parameters and initial states are estimated,
    ! with predictions and intervals available even if the optimizer hits a limit.
    estimated=ss_exponential_smoothing_fit(ybad,trend=.true.,initialization_method='estimated', &
        max_iter=1200,tol=1.0e-7_dp)
    if (estimated%status/=0.and.estimated%status/=2) error stop 'Automatic fit failed'
    if (.not.estimated%optimized.or.estimated%sigma2<0.0_dp) error stop 'Invalid automatic fit result'
    if (estimated%smoothing_trend>estimated%smoothing_level) error stop 'Automatic beta constraint failed'
    forecast=estimated%forecast(4)
    if (forecast%status/=0.or.any(forecast%variance<0.0_dp)) error stop 'Automatic fit forecast failed'
    print *, 'State-space exponential smoothing: 18 fixed, 4 optimizer statsmodels references PASSED'
contains
    subroutine optimizer_case(name,reference_llf)
        !! Compare the optimized Gaussian likelihood against independently
        !! computed statsmodels MLE, allowing different optimizer solutions.
        character(len=*), intent(in) :: name  !! Reference model name
        real(dp), intent(in) :: reference_llf !! Statsmodels .fit() log likelihood
        integer :: n,m,nt,dt,h,unit
        character(len=128) :: label
        character(len=256) :: path
        real(dp) :: alpha,beta,gamma,phi,l0,b0
        real(dp), allocatable :: y(:),seasonal(:)
        type(ss_exponential_smoothing_results) :: fit
        path='test/data/ss_es_ref_'//trim(name)//'.txt'
        open(newunit=unit,file=trim(path),status='old',action='read')
        read(unit,*) label
        read(unit,*) n,m,nt,dt,h
        read(unit,*) alpha,beta,gamma,phi,l0,b0
        allocate(y(n),seasonal(m))
        if (m>0) read(unit,*) seasonal
        read(unit,*) y
        close(unit)
        if (m>0.and.nt==1) then
            fit=ss_exponential_smoothing_fit(y,trend=.true.,damped_trend=dt==1, &
                seasonal_periods=m,initialization_method='known',initial_level=l0, &
                initial_trend=b0,initial_seasonal=seasonal,max_iter=3000)
        else if (nt==1) then
            fit=ss_exponential_smoothing_fit(y,trend=.true.,initialization_method='known', &
                initial_level=l0,initial_trend=b0,max_iter=3000)
        else
            fit=ss_exponential_smoothing_fit(y,initialization_method='known', &
                initial_level=l0,max_iter=3000)
        end if
        if (fit%status/=0) then
            print *, name,trim(fit%message)
            error stop 'Optimizer did not converge to a usable solution'
        end if
        if (fit%llf<reference_llf-0.03_dp) then
            print *, name,fit%llf,reference_llf
            error stop 'Optimized log likelihood too low versus statsmodels MLE'
        end if
    end subroutine optimizer_case

    subroutine check_vec(actual,expected,atol,label)
        real(dp), intent(in) :: actual(:)            !! Actual model output
        real(dp), intent(in) :: expected(:)          !! Python fixture
        real(dp), intent(in) :: atol                 !! Absolute comparison tolerance
        character(len=*), intent(in) :: label       !! Assertion description
        integer :: i
        real(dp) :: dif
        if (size(actual)/=size(expected)) then
            print *, 'Wrong vector length:',label,size(actual),size(expected)
            error stop 'State space shape mismatch'
        end if
        do i=1,size(actual)
            if (ieee_is_nan(expected(i))) then
                if (.not.ieee_is_nan(actual(i))) error stop 'Expected a missing-value NaN'
            else
                dif=abs(actual(i)-expected(i))
                if (.not.(dif<=atol)) then
                    print *, label,'index',i,'actual',actual(i),'expected',expected(i),'difference',dif
                    error stop 'State space numerical reference mismatch'
                end if
            end if
        end do
    end subroutine check_vec

    subroutine reference_case(name)
        character(len=*), intent(in) :: name          !! Fixture basename
        integer :: n,m,nt,dt,h,k,unit,j
        character(len=128) :: label
        character(len=256) :: path
        real(dp) :: alpha,beta,gamma,phi,l0,b0,llf,scale
        real(dp), allocatable :: y(:),seasonal(:),fitted(:),resid(:),fvar(:), &
            pred(:,:),filt(:,:),smooth(:,:),fcmean(:),fcvar(:)
        type(ss_exponential_smoothing_results) :: model
        type(ss_es_forecast_results) :: fc
        path='test/data/ss_es_ref_'//trim(name)//'.txt'
        open(newunit=unit,file=trim(path),status='old',action='read')
        read(unit,*) label
        read(unit,*) n,m,nt,dt,h
        read(unit,*) alpha,beta,gamma,phi,l0,b0
        k=2+nt+m
        allocate(y(n),seasonal(m),fitted(n),resid(n),fvar(n), &
            pred(k,n),filt(k,n),smooth(k,n),fcmean(h),fcvar(h))
        if (m>0) read(unit,*) seasonal
        read(unit,*) y
        read(unit,*) llf,scale
        read(unit,*) fitted
        read(unit,*) resid
        read(unit,*) fvar
        read(unit,*) pred
        read(unit,*) filt
        read(unit,*) smooth
        read(unit,*) fcmean
        read(unit,*) fcvar
        close(unit)
        if (index(name,'simple_')==1) then
            if (nt==1.and.m>0) then
                model=ss_exponential_smoothing_fit(y,trend=.true.,seasonal_periods=m, &
                    smoothing_level=alpha,smoothing_trend=beta,smoothing_seasonal=gamma, &
                    initialization_method='simple',optimized=.false.)
            else if (m>0) then
                model=ss_exponential_smoothing_fit(y,seasonal_periods=m, &
                    smoothing_level=alpha,smoothing_seasonal=gamma, &
                    initialization_method='simple',optimized=.false.)
            else if (nt==1) then
                model=ss_exponential_smoothing_fit(y,trend=.true., &
                    smoothing_level=alpha,smoothing_trend=beta, &
                    initialization_method='simple',optimized=.false.)
            else
                model=ss_exponential_smoothing_fit(y,smoothing_level=alpha, &
                    initialization_method='simple',optimized=.false.)
            end if
        else if (nt==1) then
            if (m>0.and.dt==1) then
                model=ss_exponential_smoothing_fit(y,trend=.true.,damped_trend=.true., &
                    seasonal_periods=m,smoothing_level=alpha,smoothing_trend=beta, &
                    smoothing_seasonal=gamma,damping_trend=phi, &
                    initialization_method='known',initial_level=l0,initial_trend=b0, &
                    initial_seasonal=seasonal,optimized=.false.)
            else if (m>0) then
                model=ss_exponential_smoothing_fit(y,trend=.true., &
                    seasonal_periods=m,smoothing_level=alpha,smoothing_trend=beta, &
                    smoothing_seasonal=gamma, &
                    initialization_method='known',initial_level=l0,initial_trend=b0, &
                    initial_seasonal=seasonal,optimized=.false.)
            else if (dt==1) then
                model=ss_exponential_smoothing_fit(y,trend=.true.,damped_trend=.true., &
                    smoothing_level=alpha,smoothing_trend=beta,damping_trend=phi, &
                    initialization_method='known',initial_level=l0,initial_trend=b0,optimized=.false.)
            else
                model=ss_exponential_smoothing_fit(y,trend=.true., &
                    smoothing_level=alpha,smoothing_trend=beta, &
                    initialization_method='known',initial_level=l0,initial_trend=b0,optimized=.false.)
            end if
        else if (m>0) then
            model=ss_exponential_smoothing_fit(y,seasonal_periods=m,smoothing_level=alpha, &
                smoothing_seasonal=gamma,initialization_method='known',initial_level=l0, &
                initial_seasonal=seasonal,optimized=.false.)
        else
            model=ss_exponential_smoothing_fit(y,smoothing_level=alpha, &
                initialization_method='known',initial_level=l0,optimized=.false.)
        end if
        if (model%status/=0) then
            print *, 'Case',name,'failed: ',trim(model%message)
            error stop 'State space fit failed'
        end if
        call check_vec([model%llf,model%sigma2],[llf,scale],3.0e-8_dp,trim(name)//' likelihood')
        call check_vec(model%fittedvalues,fitted,3.0e-8_dp,trim(name)//' fitted')
        call check_vec(model%resid,resid,3.0e-8_dp,trim(name)//' residual')
        call check_vec(model%forecast_error_variance,fvar,3.0e-8_dp,trim(name)//' in-sample variance')
        call check_vec(reshape(model%predicted_state,[k*n]),reshape(pred,[k*n]), &
            3.0e-8_dp,trim(name)//' predicted states')
        call check_vec(reshape(model%filtered_state,[k*n]),reshape(filt,[k*n]), &
            3.0e-8_dp,trim(name)//' filtered states')
        call check_vec(reshape(model%smoothed_state,[k*n]),reshape(smooth,[k*n]), &
            3.0e-8_dp,trim(name)//' smoothed states')
        fc=model%forecast(h)
        if (fc%status/=0) error stop 'Forecast failed'
        call check_vec(fc%mean,fcmean,3.0e-8_dp,trim(name)//' forecast mean')
        call check_vec(fc%variance,fcvar,3.0e-8_dp,trim(name)//' forecast variance')
        if (any(fc%lower>fc%upper)) error stop 'Confidence band bounds inverted'
        if (maxval(abs(fc%covariance-transpose(fc%covariance)))>1.0e-10_dp) &
            error stop 'Forecast covariance is not symmetric'
        do j=1,h
            if (abs(fc%covariance(j,j)-fc%variance(j))>1.0e-10_dp) &
                error stop 'Forecast covariance diagonal inconsistent'
        end do
    end subroutine reference_case
end program test_ss_exponential_smoothing
