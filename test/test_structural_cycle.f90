! SPDX-License-Identifier: MIT
program test_structural_cycle
    !! Independent statsmodels 0.14.6 references for frequency seasonality and cycles.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
    use statsmodels_structural, only : unobserved_components_fit, &
        unobserved_components_results, uc_forecast_results
    implicit none
    integer, parameter :: dp=real64
    character(len=40), parameter :: cases(16)=[character(len=40) :: &
        'cycle_deterministic_known','cycle_deterministic_diffuse','cycle_stochastic', &
        'cycle_damped_known','cycle_damped_missing','cycle_damped_deterministic', &
        'fourier4_h1_known','fourier7_h3_diffuse','fourier12_h2_missing', &
        'fourier9_h4','fourier_deterministic','dummy_and_fourier', &
        'fourier_and_cycle','all_structural','smooth_fourier','random_walk_cycle']
    real(dp) :: y(45)
    integer :: i
    type(unobserved_components_results) :: fit

    do i=1,size(cases)
        call reference_case(trim(cases(i)))
    end do
    y=[(12.0_dp+0.2_dp*real(i,dp),i=1,size(y))]
    fit=unobserved_components_fit(y,frequency_seasonal_periods=1)
    if (fit%status==0) error stop 'Invalid Fourier season accepted'
    fit=unobserved_components_fit(y,frequency_seasonal_harmonics=2)
    if (fit%status==0) error stop 'Fourier harmonics without season accepted'
    fit=unobserved_components_fit(y,frequency_seasonal_periods=7,frequency_seasonal_harmonics=4)
    if (fit%status==0) error stop 'Too many Fourier harmonics accepted'
    fit=unobserved_components_fit(y,stochastic_frequency_seasonal=.true.)
    if (fit%status==0) error stop 'Stochastic Fourier component without period accepted'
    fit=unobserved_components_fit(y,frequency_seasonal_periods=5, &
        stochastic_frequency_seasonal=.false.,sigma2_frequency_seasonal=0.5_dp)
    if (fit%status==0) error stop 'Deterministic Fourier with variance accepted'
    fit=unobserved_components_fit(y,stochastic_cycle=.true.)
    if (fit%status==0) error stop 'Stochastic cycle without cycle accepted'
    fit=unobserved_components_fit(y,damped_cycle=.true.)
    if (fit%status==0) error stop 'Damped cycle without cycle accepted'
    fit=unobserved_components_fit(y,cycle_frequency=0.7_dp)
    if (fit%status==0) error stop 'Frequency without cycle accepted'
    fit=unobserved_components_fit(y,cycle=.true.,cycle_frequency=-0.1_dp)
    if (fit%status==0) error stop 'Negative cycle frequency accepted'
    fit=unobserved_components_fit(y,cycle=.true.,cycle_frequency_bounds=[0.7_dp,0.6_dp])
    if (fit%status==0) error stop 'Reversed frequency bounds accepted'
    fit=unobserved_components_fit(y,cycle=.true.,damped_cycle=.true.,cycle_damping=1.1_dp)
    if (fit%status==0) error stop 'Invalid cycle damping accepted'
    fit=unobserved_components_fit(y,cycle=.true.,stochastic_cycle=.false.,sigma2_cycle=1.0_dp)
    if (fit%status==0) error stop 'Deterministic cycle with noise accepted'
    fit=unobserved_components_fit(y,frequency_seasonal_periods=6, &
        sigma2_irregular=0.5_dp,sigma2_level=0.2_dp,sigma2_frequency_seasonal=0.1_dp, &
        optimized=.false.)
    if (fit%status/=0.or.fit%freq_seasonal_harmonics/=3) &
        error stop 'Default Fourier harmonics / stochastic variance failed'
    call optimizer_case()
    call fourier_mle_case()
    print '(a)', 'Structural cycles/Fourier: 16 fixed-parameter statsmodels references passed'
contains
    subroutine reference_case(name)
        character(len=*), intent(in) :: name                !! Name of frozen Python fixture
        character(len=190) :: path
        character(len=64) :: label,model
        real(dp), allocatable :: yobs(:),yhat(:),resid(:),fvar(:),pred(:,:),flt(:,:),smooth(:,:)
        real(dp), allocatable :: fc_mean(:),fc_var(:),fc_cov(:,:),tmat(:,:),zmat(:),qmat(:,:)
        real(dp), allocatable :: a0(:),p0(:,:),v_irreg,v_level,v_trend,v_season,v_freq,v_cycle
        real(dp), allocatable :: omega,rho
        integer, allocatable :: season,fourier_period,harmonics
        integer :: unit,n,m,stseas,fp,h,stfreq,cy,stcy,dc,known,burn,k,steps,j
        real(dp) :: params(8),ref_llf
        type(unobserved_components_results) :: res
        type(uc_forecast_results) :: fc
        path='test/data/uc_cycle_ref_'//trim(name)//'.txt'
        open(newunit=unit,file=trim(path),status='old',action='read')
        read(unit,'(A)') label
        read(unit,*) n,m,stseas,fp,h,stfreq,cy,stcy,dc,known,burn,k,steps
        read(unit,'(A)') model
        read(unit,*) params
        if (m>0) then
            allocate(season)
            season=m
        end if
        if (fp>0) then
            allocate(fourier_period,harmonics)
            fourier_period=fp
            harmonics=h
        end if
        if (model/='random walk') then
            allocate(v_irreg)
            v_irreg=params(1)
        end if
        if (model/='smooth trend') then
            allocate(v_level)
            v_level=params(2)
        end if
        if (model=='smooth trend'.or.model=='local linear trend') then
            allocate(v_trend)
            v_trend=params(3)
        end if
        if (stseas==1) then
            allocate(v_season)
            v_season=params(4)
        end if
        if (stfreq==1) then
            allocate(v_freq)
            v_freq=params(5)
        end if
        if (stcy==1) then
            allocate(v_cycle)
            v_cycle=params(6)
        end if
        if (cy==1) then
            allocate(omega)
            omega=params(7)
        end if
        if (dc==1) then
            allocate(rho)
            rho=params(8)
        end if
        if (known==1) then
            allocate(a0(k),p0(k,k))
            read(unit,*) a0
            do j=1,k
                read(unit,*) p0(j,:)
            end do
        end if
        allocate(yobs(n),yhat(n),resid(n),fvar(n),pred(k,n),flt(k,n),smooth(k,n))
        allocate(fc_mean(steps),fc_var(steps),fc_cov(steps,steps),tmat(k,k),zmat(k),qmat(k,k))
        read(unit,*) yobs
        read(unit,*) yhat
        read(unit,*) resid
        read(unit,*) fvar
        do j=1,k
            read(unit,*) pred(j,:)
        end do
        do j=1,k
            read(unit,*) flt(j,:)
        end do
        do j=1,k
            read(unit,*) smooth(j,:)
        end do
        read(unit,*) fc_mean
        read(unit,*) fc_var
        do j=1,steps
            read(unit,*) fc_cov(j,:)
        end do
        do j=1,k
            read(unit,*) tmat(j,:)
        end do
        read(unit,*) zmat
        do j=1,k
            read(unit,*) qmat(j,:)
        end do
        read(unit,*) ref_llf
        close(unit)
        ! Unallocated optional allocatable actuals are treated as absent in F2008.
        res=unobserved_components_fit(yobs,model=trim(model),seasonal_periods=season, &
            stochastic_seasonal=stseas==1,frequency_seasonal_periods=fourier_period, &
            frequency_seasonal_harmonics=harmonics,stochastic_frequency_seasonal=stfreq==1, &
            cycle=cy==1,stochastic_cycle=stcy==1,damped_cycle=dc==1, &
            sigma2_irregular=v_irreg,sigma2_level=v_level,sigma2_trend=v_trend, &
            sigma2_seasonal=v_season,sigma2_frequency_seasonal=v_freq,sigma2_cycle=v_cycle, &
            cycle_frequency=omega,cycle_damping=rho, &
            initial_state=a0,initial_covariance=p0,optimized=.false.)
        if (res%status/=0) then
            print *, trim(name),trim(res%message)
            error stop 'Cycle/Fourier case failed to fit'
        end if
        if (res%loglikelihood_burn/=burn) error stop 'Incorrect likelihood burn'
        if (res%k_states/=k) error stop 'Incorrect number of cycle/Fourier states'
        call scalar_close(res%llf,ref_llf,4.0e-6_dp,name//' llf')
        call close_array(res%fittedvalues,yhat,4.0e-6_dp,name//' fitted')
        call close_array(res%resid,resid,4.0e-6_dp,name//' residual')
        call close_array(res%forecast_error_variance,fvar,4.0e-6_dp,name//' innovation var')
        do j=1,k
            call close_array(res%predicted_state(j,:),pred(j,:),4.0e-6_dp,name//' predicted')
            call close_array(res%filtered_state(j,:),flt(j,:),4.0e-6_dp,name//' filtered')
            call close_array(res%smoothed_state(j,:),smooth(j,:),4.0e-6_dp,name//' smoothed')
            call close_array(res%transition(j,:),tmat(j,:),1.0e-10_dp,name//' transition')
            call close_array(res%state_covariance(j,:),qmat(j,:),1.0e-10_dp,name//' state covariance')
        end do
        call close_array(res%design,zmat,1.0e-10_dp,name//' design')
        fc=res%forecast(steps)
        if (fc%status/=0) error stop 'Cycle/Fourier forecast failed'
        call close_array(fc%mean,fc_mean,4.0e-6_dp,name//' forecast mean')
        call close_array(fc%variance,fc_var,4.0e-6_dp,name//' forecast var')
        do j=1,steps
            call close_array(fc%covariance(j,:),fc_cov(j,:),4.0e-6_dp,name//' joint forecast cov')
        end do
    end subroutine reference_case

    subroutine close_array(actual,expected,tol,context)
        real(dp), intent(in) :: actual(:)              !! Computed numerical vector
        real(dp), intent(in) :: expected(:)            !! Frozen statsmodels vector
        real(dp), intent(in) :: tol                    !! Maximum absolute tolerance
        character(len=*), intent(in) :: context        !! Diagnostic name
        integer :: j
        if (size(actual)/=size(expected)) error stop 'Cycle reference array size differs'
        do j=1,size(actual)
            if (ieee_is_nan(expected(j))) then
                if (.not.ieee_is_nan(actual(j))) then
                    print *, trim(context),j,' expected NaN'
                    error stop 'Cycle expected NaN'
                end if
            else if (ieee_is_nan(actual(j)).or.abs(actual(j)-expected(j))>tol) then
                print *, trim(context),j,' got, wanted, diff ', &
                    actual(j),expected(j),actual(j)-expected(j)
                error stop 'Cycle/Fourier reference mismatch'
            end if
        end do
    end subroutine close_array

    subroutine scalar_close(actual,expected,tol,context)
        real(dp), intent(in) :: actual,expected,tol !! Actual, expected, absolute tolerance
        character(len=*), intent(in) :: context   !! Test label
        if (ieee_is_nan(actual).or.abs(actual-expected)>tol) then
            print *, trim(context),actual,expected
            error stop 'Cycle/Fourier scalar reference mismatch'
        end if
    end subroutine scalar_close

    subroutine optimizer_case()
        !! With all variances known, MLE estimates cycle rotation and damping.
        type(unobserved_components_results) :: fitted
        real(dp) :: series(90),t
        integer :: j
        do j=1,size(series)
            t=real(j-1,dp)
            series(j)=17.0_dp+1.8_dp*cos(0.55_dp*t)+0.7_dp*sin(0.55_dp*t) &
                +0.04_dp*t+0.04_dp*sin(1.7_dp*t)
        end do
        fitted=unobserved_components_fit(series,model='local level',cycle=.true., &
            stochastic_cycle=.true.,damped_cycle=.true.,sigma2_irregular=0.15_dp, &
            sigma2_level=0.01_dp,sigma2_cycle=0.03_dp, &
            cycle_frequency_bounds=[0.3_dp,0.9_dp],max_iter=1800)
        if (fitted%status==1) error stop 'Cycle frequency/damping optimization failed'
        if (abs(fitted%cycle_frequency-0.55_dp)>0.1_dp) then
            print *, 'Cycle frequency ',fitted%cycle_frequency
            error stop 'Estimated cycle frequency far from synthetic signal'
        end if
        if (fitted%cycle_damping<=0.0_dp.or.fitted%cycle_damping>1.0_dp) &
            error stop 'Cycle damping is outside (0,1]'
        ! Independently estimated using statsmodels 0.14.6 with its fixed_params
        ! context and cycle_period_bounds=(2*pi/0.9, 2*pi/0.3).
        call scalar_close(fitted%llf,-40.45598409975213_dp,1.0e-4_dp, &
            'Cycle MLE vs statsmodels')
        call scalar_close(fitted%cycle_frequency,0.54968113_dp,1.0e-4_dp, &
            'Cycle optimized frequency vs statsmodels')
        call scalar_close(fitted%cycle_damping,0.99269145_dp,1.0e-4_dp, &
            'Cycle optimized damping vs statsmodels')
        print '(a,2f11.5,a,f13.6)', 'Cycle optimizer frequency/damping ', &
            fitted%cycle_frequency,fitted%cycle_damping,' loglike ',fitted%llf
    end subroutine optimizer_case

    subroutine fourier_mle_case()
        !! Independently fitted statsmodels reference for Fourier variance MLE.
        integer :: unit,n,m,stseas,p,h,sf,cy,sc,dc,known,burn,k,steps
        character(len=64) :: label,model
        real(dp) :: sigmas(8)
        real(dp), allocatable :: yobs(:)
        type(unobserved_components_results) :: fitted
        open(newunit=unit,file='test/data/uc_cycle_ref_fourier7_h3_diffuse.txt', &
            status='old',action='read')
        read(unit,'(A)') label
        read(unit,*) n,m,stseas,p,h,sf,cy,sc,dc,known,burn,k,steps
        read(unit,'(A)') model
        read(unit,*) sigmas
        allocate(yobs(n))
        read(unit,*) yobs
        close(unit)
        fitted=unobserved_components_fit(yobs,model='local level', &
            frequency_seasonal_periods=7,frequency_seasonal_harmonics=3, &
            stochastic_frequency_seasonal=.true.,max_iter=2500)
        if (fitted%status==1) error stop 'Fourier-seasonal maximum likelihood failed'
        ! Independent Python statsmodels 0.14.6 fit loglike: -158.17522665524146.
        if (fitted%llf< -158.17522665524146_dp-0.15_dp) then
            print *, 'Fortran / statsmodels Fourier MLE LLF: ',fitted%llf,-158.17522665524146_dp
            error stop 'Fourier likelihood below statsmodels reference'
        end if
        print '(a,2f13.6)', 'Fourier MLE Fortran/statsmodels LLF ', &
            fitted%llf,-158.17522665524146_dp
    end subroutine fourier_mle_case
end program test_structural_cycle
