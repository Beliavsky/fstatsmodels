! SPDX-License-Identifier: MIT
! Deterministic, correlated clustered outcomes; reference generator in tools/reference_gee.py.
program test_gee
    use, intrinsic :: iso_fortran_env, only : real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use statsmodels_gee, only : gee_fit, gee_results
    implicit none
    integer, parameter :: dp=real64,n=240
    real(dp) :: x(n,3),y(n),off(n),u,t,mu,group_effect
    integer :: group(n),i,j
    real(dp), parameter :: beta_ind(3,3)=reshape([ &
        0.9400534317664671_dp,0.3717787103230102_dp,0.09938605667438014_dp, &
        0.401050739229297_dp,0.4108405203836132_dp,-0.07547406312355755_dp, &
        -0.1875790674682186_dp,0.5242810600880412_dp,0.1172532401971745_dp],[3,3])
    real(dp), parameter :: bse_ind(3,3)=reshape([ &
        0.04718399823588929_dp,0.07686535458395589_dp,0.04647980341966912_dp, &
        0.03076655955797352_dp,0.05354015491092001_dp,0.03821913523279833_dp, &
        0.09678399181580709_dp,0.1553645228989437_dp,0.120142361390974_dp],[3,3])
    real(dp), parameter :: beta_exc(3,3)=reshape([ &
        0.9433929617798779_dp,0.3976632412984689_dp,0.01196536275679159_dp, &
        0.4054085006161561_dp,0.3656650737788267_dp,-0.08912600531862465_dp, &
        -0.1879194282621767_dp,0.5198305968204965_dp,0.1226484341289219_dp],[3,3])
    real(dp), parameter :: bse_exc(3,3)=reshape([ &
        0.04816724886775_dp,0.08542050784079015_dp,0.05877464020231809_dp, &
        0.03126304862347369_dp,0.05568904614198553_dp,0.03955634238456009_dp, &
        0.09675551594812754_dp,0.1565207741313655_dp,0.1213178255615821_dp],[3,3])
    real(dp), parameter :: alpha_exc(3)=[0.8264199097544853_dp, &
        0.5777832412318632_dp,-0.14994925155178293_dp]
    type(gee_results) :: fit
    do i=1,n
        t=real(i,dp)
        group(i)=100+3*((i-1)/4)
        x(i,1)=1.0_dp
        x(i,2)=0.7_dp*sin(0.137_dp*t)+0.35_dp*cos(0.21_dp*t)
        x(i,3)=cos(0.087_dp*t)+0.2_dp*sin(0.27_dp*t)
        off(i)=0.07_dp*sin(0.13_dp*t)
    end do
    do j=1,3
        do i=1,n
            t=real(i,dp)
            group_effect=sin(0.37_dp*real((i-1)/4+1,dp))
            select case (j)
            case (1)
                y(i)=0.9_dp+0.45_dp*x(i,2)-0.32_dp*x(i,3)+off(i) &
                    +0.65_dp*group_effect+0.28_dp*cos(0.71_dp*t)
            case (2)
                mu=exp(0.4_dp+0.44_dp*x(i,2)-0.31_dp*x(i,3)+off(i))
                y(i)=max(0.0_dp,real(nint(mu*(1.0_dp+0.37_dp*group_effect &
                    +0.19_dp*cos(0.71_dp*t))),dp))
            case (3)
                mu=1.0_dp/(1.0_dp+exp(-(-0.2_dp+0.55_dp*x(i,2)-0.42_dp*x(i,3) &
                    +off(i)+0.9_dp*group_effect)))
                u=modulo(0.6180339887498949_dp*t+0.371_dp*real((i-1)/4+1,dp)+0.137_dp,1.0_dp)
                y(i)=0.0_dp
                if (u<mu) y(i)=1.0_dp
            end select
        end do
        select case (j)
        case (1)
            fit=gee_fit(y,x,group,family='gaussian',cov_struct='independence',offset=off)
        case (2)
            fit=gee_fit(y,x,group,family='poisson',cov_struct='independence',offset=off)
        case (3)
            fit=gee_fit(y,x,group,family='binomial',cov_struct='independence',offset=off)
        end select
        if (fit%status/=0) then
            print *, 'GEE independence ',j,fit%message
            error stop 'GEE independence did not converge'
        end if
        call check_vector('GEE independence beta',fit%params,beta_ind(:,j),2.0e-6_dp)
        call check_vector('GEE independence bse',fit%bse,bse_ind(:,j),2.0e-6_dp)
        if (abs(fit%dep_params)>1.0e-12_dp) error stop 'Independence GEE association nonzero'
        if (j==1) call check_vector('Gaussian independence naive variance', &
            [fit%cov_naive(1,1),fit%cov_naive(2,2),fit%cov_naive(3,3)], &
            [0.0006530198253818523_dp,0.002172469843225736_dp, &
             0.001274650489166992_dp],1.0e-9_dp)
        if (maxval(abs(fit%predict(x,offset=off)-fit%fittedvalues))>1.0e-10_dp) &
            error stop 'GEE independence prediction mismatch'

        select case (j)
        case (1)
            fit=gee_fit(y,x,group,family='gaussian',cov_struct='exchangeable',offset=off)
        case (2)
            fit=gee_fit(y,x,group,family='poisson',cov_struct='exchangeable',offset=off)
        case (3)
            fit=gee_fit(y,x,group,family='binomial',cov_struct='exchangeable',offset=off)
        end select
        if (fit%status/=0) then
            print *, 'GEE exchangeable ',j,fit%message,fit%score_inf_norm,fit%iterations
            error stop 'GEE exchangeable did not converge'
        end if
        if (any(.not. ieee_is_finite(fit%bse))) error stop 'GEE robust bse nonfinite'
        call check_vector('GEE exchangeable beta',fit%params,beta_exc(:,j),2.0e-6_dp)
        call check_vector('GEE exchangeable bse',fit%bse,bse_exc(:,j),2.0e-6_dp)
        if (j==1) call check_vector('Gaussian exchangeable naive variance', &
            [fit%cov_naive(1,1),fit%cov_naive(2,2),fit%cov_naive(3,3)], &
            [0.002328738506153757_dp,0.005031447033488109_dp, &
             0.003664320699302214_dp],1.0e-9_dp)
        if (abs(fit%dep_params-alpha_exc(j))>2.0e-6_dp) &
            error stop 'GEE exchangeable association mismatch'
        if (maxval(abs(fit%predict(x,offset=off)-fit%fittedvalues))>1.0e-10_dp) &
            error stop 'GEE exchangeable prediction mismatch'

    end do
    fit=gee_fit(y,x,-group,family='binomial',cov_struct='exchangeable',offset=off)
    if (fit%status/=0) error stop 'GEE with negative group labels failed'
    call check_vector('GEE arbitrary group labels',fit%params,beta_exc(:,3),2.0e-6_dp)
    fit=gee_fit(y,x,group(1:n-1),family='binomial')
    if (fit%status==0) error stop 'GEE mismatched groups accepted'
    fit=gee_fit(y,x,[(i,i=1,n)],family='binomial',cov_struct='exchangeable')
    if (fit%status==0) error stop 'GEE exchangeable singleton groups accepted'
    fit=gee_fit(y,x,group,family='unsupported')
    if (fit%status==0) error stop 'GEE unknown family accepted'
    fit=gee_fit(y,x,group,family='binomial',cov_struct='unsupported')
    if (fit%status==0) error stop 'GEE unknown correlation accepted'
    print *, 'test_gee: PASS'
contains
    subroutine check_vector(label,actual,expected,tolerance)
        character(len=*), intent(in) :: label !! field name
        real(dp), intent(in) :: actual(:) !! observed Fortran result
        real(dp), intent(in) :: expected(:) !! frozen statsmodels result
        real(dp), intent(in) :: tolerance !! relative numerical tolerance
        integer :: q
        do q=1,size(expected)
            if (.not. ieee_is_finite(actual(q))) error stop 'Nonfinite GEE reference'
            if (abs(actual(q)-expected(q))>tolerance*max(1.0_dp,abs(expected(q)))) then
                print *, label, q, actual(q),expected(q)
                error stop 'GEE reference mismatch'
            end if
        end do
    end subroutine check_vector
end program test_gee
