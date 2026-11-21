! SPDX-License-Identifier: MIT
program test_structural
    !! Independent Python statsmodels 0.14.6 UCM reference fixtures.
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_nan, ieee_value, ieee_quiet_nan, ieee_positive_inf
    use statsmodels_structural, only : unobserved_components_fit, &
        unobserved_components_results, uc_forecast_results
    implicit none
    integer, parameter :: dp=real64
    character(len=38), parameter :: cases(20)=[character(len=38) :: &
        'level_known','level_diffuse','level_missing','trend_known','trend_diffuse', &
        'trend_missing','smooth_trend','random_walk','season4_deterministic', &
        'season4_stochastic','season4_missing','trend_season4_known', &
        'trend_season4_diffuse','season5_known','smooth_season6','season2', &
        'trend_deterministic_season','no_irregular','zero_trend_variance', &
        'zero_level_variance']
    type(unobserved_components_results) :: result
    type(uc_forecast_results) :: forecast
    real(dp) :: y(20)
    integer :: j
    do j=1,size(cases)
        call reference_case(trim(cases(j)))
    end do
    y=[(0.5_dp*real(j,dp)+sin(real(j,dp)),j=1,20)]
    result=unobserved_components_fit(y,model='unsupported')
    if (result%status==0) error stop 'Unrecognized structural model accepted'
    result=unobserved_components_fit(y,seasonal_periods=1)
    if (result%status==0) error stop 'Invalid seasonal period accepted'
    result=unobserved_components_fit(y,stochastic_seasonal=.true.)
    if (result%status==0) error stop 'Stochastic seasonal without seasonal period accepted'
    result=unobserved_components_fit(y,sigma2_level=-1.0_dp)
    if (result%status==0) error stop 'Negative state variance accepted'
    result=unobserved_components_fit(y,model='smooth trend',sigma2_level=1.0_dp)
    if (result%status==0) error stop 'Incompatible variance accepted'
    result=unobserved_components_fit(y,loglikelihood_burn=20)
    if (result%status==0) error stop 'Invalid likelihood burn accepted'
    result=unobserved_components_fit(y,initial_state=[0.0_dp,1.0_dp])
    if (result%status==0) error stop 'Invalid known state shape accepted'
    result=unobserved_components_fit(y,initial_covariance=reshape([1.0_dp],[1,1]))
    if (result%status==0) error stop 'Initial covariance without state accepted'
    result=unobserved_components_fit(y,model='local linear trend',initial_state=[1.0_dp,0.0_dp], &
        initial_covariance=reshape([1.0_dp,2.0_dp,2.0_dp,1.0_dp],[2,2]))
    if (result%status==0) error stop 'Indefinite initial covariance accepted'
    y(4)=ieee_value(0.0_dp,ieee_positive_inf)
    result=unobserved_components_fit(y)
    if (result%status==0) error stop 'Infinite observation accepted'
    y(4)=ieee_value(0.0_dp,ieee_quiet_nan)
    result=unobserved_components_fit(y,optimized=.false.)
    if (result%status/=0) error stop 'Missing observation wrongly rejected'
    forecast=result%forecast(0)
    if (forecast%status==0) error stop 'Invalid forecast horizon accepted'
    forecast=result%forecast(4,z_score=-1.0_dp)
    if (forecast%status==0) error stop 'Invalid forecast quantile accepted'
    call automatic_case()
    call covariance_case()
    call missing_zero_prior_case()
    call mle_cases()
    print *, 'Structural UCM: 20 statsmodels fixed-parameter reference cases passed'
contains
    subroutine reference_case(name)
        character(len=*), intent(in) :: name       !! Fixture name
        character(len=64) :: path,label,model
        real(dp), allocatable :: y(:),fitted(:),resid(:),fvar(:),pred(:,:),flt(:,:),smooth(:,:)
        real(dp), allocatable :: fm(:),fv(:),a0(:),p0(:,:),v_irreg,v_level,v_trend,v_season
        integer, allocatable :: seasonal
        integer :: unit,n,m,iseas,iirreg,iknown,burn,k,h,j
        real(dp) :: sigmas(4),expected_llf
        type(unobserved_components_results) :: fit
        type(uc_forecast_results) :: fc
        path='test/data/uc_ref_'//trim(name)//'.txt'
        open(newunit=unit,file=trim(path),status='old',action='read')
        read(unit,'(A)') label
        read(unit,*) n,m,iseas,iirreg,iknown,burn,k,h
        read(unit,'(A)') model
        read(unit,*) sigmas
        if (m>0) then
            allocate(seasonal)
            seasonal=m
        end if
        if (iirreg==1) then
            allocate(v_irreg)
            v_irreg=sigmas(1)
        end if
        if (model/='smooth trend') then
            allocate(v_level)
            v_level=sigmas(2)
        end if
        if (model=='smooth trend'.or.model=='local linear trend') then
            allocate(v_trend)
            v_trend=sigmas(3)
        end if
        if (iseas==1) then
            allocate(v_season)
            v_season=sigmas(4)
        end if
        if (iknown==1) then
            allocate(a0(k),p0(k,k))
            read(unit,*) a0
            do j=1,k
                read(unit,*) p0(j,:)
            end do
        end if
        allocate(y(n),fitted(n),resid(n),fvar(n),pred(k,n),flt(k,n),smooth(k,n),fm(h),fv(h))
        read(unit,*) y
        read(unit,*) fitted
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
        read(unit,*) fm
        read(unit,*) fv
        read(unit,*) expected_llf
        close(unit)
        ! Unallocated allocatable actual arguments mean absent optional arguments (Fortran 2008).
        fit=unobserved_components_fit(y,model=trim(model),seasonal_periods=seasonal, &
            stochastic_seasonal=iseas==1,irregular=iirreg==1, &
            sigma2_irregular=v_irreg,sigma2_level=v_level,sigma2_trend=v_trend, &
            sigma2_seasonal=v_season,initial_state=a0,initial_covariance=p0, &
            optimized=.false.)
        if (fit%status/=0) then
            print *, 'FAILED: ',trim(name), ' message: ',trim(fit%message)
            error stop 'Reference fit failed'
        end if
        if (fit%loglikelihood_burn/=burn) error stop 'Default likelihood burn differs'
        call scalar_close(fit%llf,expected_llf,3.0e-6_dp,name//' llf')
        call array_close(fit%fittedvalues,fitted,3.0e-6_dp,name//' fitted')
        call array_close(fit%resid,resid,3.0e-6_dp,name//' residual')
        call array_close(fit%forecast_error_variance,fvar,3.0e-6_dp,name//' observation variance')
        do j=1,k
            call array_close(fit%predicted_state(j,:),pred(j,:),3.0e-6_dp,name//' predicted')
            call array_close(fit%filtered_state(j,:),flt(j,:),3.0e-6_dp,name//' filtered')
            call array_close(fit%smoothed_state(j,:),smooth(j,:),3.0e-6_dp,name//' smoothed')
        end do
        fc=fit%forecast(h)
        if (fc%status/=0) error stop 'Reference forecast failed'
        call array_close(fc%mean,fm,3.0e-6_dp,name//' forecast mean')
        call array_close(fc%variance,fv,3.0e-6_dp,name//' forecast variance')
        do j=1,h
            call scalar_close(fc%covariance(j,j),fc%variance(j),1.0e-10_dp,name//' covariance diagonal')
        end do
    end subroutine reference_case

    subroutine scalar_close(a,b,atol,tag)
        real(dp), intent(in) :: a,b,atol        !! Computed, reference, absolute tolerance
        character(len=*), intent(in) :: tag   !! Case / field label
        if (ieee_is_nan(b)) then
            if (.not.ieee_is_nan(a)) then
                print *, tag,a,b
                error stop 'Expected NaN'
            end if
        else if (abs(a-b)>atol) then
            print *, tag,' actual, expected, delta',a,b,a-b
            error stop 'Statsmodels comparison failed'
        end if
    end subroutine scalar_close

    subroutine array_close(a,b,atol,tag)
        real(dp), intent(in) :: a(:),b(:),atol  !! Computed, reference, absolute tolerance
        character(len=*), intent(in) :: tag   !! Case / field label
        integer :: i
        if (size(a)/=size(b)) error stop 'Reference array size mismatch'
        do i=1,size(a)
            if (ieee_is_nan(b(i))) then
                if (.not.ieee_is_nan(a(i))) then
                    print *, tag,i,a(i),b(i)
                    error stop 'Expected missing residual'
                end if
            else if (abs(a(i)-b(i))>atol) then
                print *, tag,i,' actual, expected, delta',a(i),b(i),a(i)-b(i)
                error stop 'Statsmodels comparison failed'
            end if
        end do
    end subroutine array_close

    subroutine missing_zero_prior_case()
        !! A missing first point can have zero innovation variance; process
        !! variance may make the subsequent observed innovation well defined.
        real(dp) :: observations(15),p0(1,1)
        type(unobserved_components_results) :: fit
        observations=0.0_dp
        observations(1)=ieee_value(0.0_dp,ieee_quiet_nan)
        p0=0.0_dp
        fit=unobserved_components_fit(observations,model='random walk',sigma2_level=1.0_dp, &
            initial_state=[0.0_dp],initial_covariance=p0,optimized=.false.)
        if (fit%status/=0.or..not.ieee_is_nan(fit%resid(1))) &
            error stop 'Missing first observation with zero prior variance failed'
    end subroutine missing_zero_prior_case

    subroutine covariance_case()
        !! For a random walk observed without error, the h-step forecast
        !! covariance is sigma2_level * min(h1,h2), given final state variance zero.
        real(dp) :: observations(15),p0(1,1)
        integer :: i,j
        type(unobserved_components_results) :: fit
        type(uc_forecast_results) :: fc
        observations=0.0_dp
        p0(1,1)=1.0_dp
        fit=unobserved_components_fit(observations,model='random walk', &
            sigma2_level=1.0_dp,initial_state=[0.0_dp],initial_covariance=p0,optimized=.false.)
        if (fit%status/=0) error stop 'Deterministic-observation random walk did not fit'
        fc=fit%forecast(5)
        if (fc%status/=0) error stop 'Random walk joint forecast failed'
        do i=1,5
            do j=1,5
                call scalar_close(fc%covariance(i,j),real(min(i,j),dp),1.0e-9_dp, &
                    'Random-walk full forecast covariance')
            end do
        end do
    end subroutine covariance_case

    subroutine mle_cases()
        !! Compare the optimized Gaussian likelihood with independently fitted statsmodels.
        character(len=64) :: name,model
        integer :: ncases,unit,j,n,m,stochastic
        integer, allocatable :: seasonal
        real(dp) :: ref_llf
        real(dp), allocatable :: yobs(:)
        type(unobserved_components_results) :: fit
        open(newunit=unit,file='test/data/uc_mle_reference.txt',status='old',action='read')
        read(unit,*) ncases
        do j=1,ncases
            read(unit,'(A)') name
            read(unit,*) n,m,stochastic
            read(unit,'(A)') model
            allocate(yobs(n))
            read(unit,*) yobs
            read(unit,*) ref_llf
            if (m>0) then
                allocate(seasonal)
                seasonal=m
            end if
            fit=unobserved_components_fit(yobs,model=trim(model), &
                seasonal_periods=seasonal,stochastic_seasonal=stochastic==1, &
                max_iter=2600,tol=5.0e-8_dp)
            print '(3a,2f14.6,a,i0)', 'MLE ',trim(name),': Fortran/statsmodels LLF ',fit%llf, &
                ref_llf,' status ',fit%status
            if (fit%status==1.or.fit%llf<ref_llf-0.1_dp) then
                print *, fit%message
                error stop 'Structural MLE likelihood below statsmodels reference'
            end if
            deallocate(yobs)
            if (allocated(seasonal)) deallocate(seasonal)
        end do
        close(unit)
    end subroutine mle_cases

    subroutine automatic_case()
        type(unobserved_components_results) :: fitted
        type(uc_forecast_results) :: fc
        real(dp) :: values(68)
        integer :: i
        do i=1,size(values)
            values(i)=15.0_dp+0.12_dp*real(i,dp)+2.0_dp*sin(2.0_dp*acos(-1.0_dp)*real(i,dp)/4.0_dp) &
                +0.5_dp*cos(0.21_dp*real(i,dp))
        end do
        fitted=unobserved_components_fit(values,model='local level',seasonal_periods=4, &
            stochastic_seasonal=.true.,max_iter=800)
        if (fitted%status/=0.and.fitted%status/=2) then
            print *, fitted%message
            error stop 'Structural variance maximum likelihood failed'
        end if
        if (fitted%sigma2_irregular<=0.0_dp.or.fitted%sigma2_level<=0.0_dp.or. &
            fitted%sigma2_seasonal<=0.0_dp) error stop 'Automatic structural variance invalid'
        fc=fitted%forecast(8)
        if (fc%status/=0.or.any(fc%variance<0.0_dp)) error stop 'Automatic structural forecast failed'
    end subroutine automatic_case
end program test_structural
