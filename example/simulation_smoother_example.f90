program simulation_smoother_example
    !! Draw a Gaussian latent-state trajectory conditional on observed data.
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
    use statsmodels, only : simulation_smoother, simulation_smoother_results
    implicit none
    integer, parameter :: nobs=5, k_states=1, k_endog=1
    real(dp) :: observed(nobs,k_endog),z(k_endog,k_states,1), &
        tmat(k_states,k_states,1),q(k_states,k_states,1),h(k_endog,k_endog,1), &
        initial_mean(k_states),initial_covariance(k_states,k_states)
    real(dp) :: initial_variates(k_states),state_variates(k_states,nobs-1), &
        measurement_variates(k_endog,nobs)
    type(simulation_smoother_results) :: draw

    observed(:,1)=[1.20_dp,0.75_dp,ieee_value(0.0_dp,ieee_quiet_nan), &
        0.83_dp,0.56_dp]
    z=1.0_dp
    tmat=0.8_dp
    q=0.15_dp
    h=0.25_dp
    initial_mean=0.0_dp
    initial_covariance=1.0_dp
    ! Fixed standard normal inputs guarantee an identical conditional draw.
    initial_variates=0.2_dp
    state_variates=0.4_dp
    measurement_variates=-0.3_dp

    draw=simulation_smoother(observed,z,tmat,q,h,initial_mean,initial_covariance, &
        initial_variates=initial_variates,state_variates=state_variates, &
        measurement_variates=measurement_variates)
    if (draw%status/=0) then
        print *, trim(draw%message)
        error stop 'Simulation smoothing failed'
    end if
    print *, 'Smoothed state mean:',draw%smoothed_state(1,:)
    print *, 'Conditional state draw:',draw%simulated_state(1,:)
    print *, 'Conditional observation disturbances:',draw%simulated_measurement_disturbance(1,:)
    if (any(abs(draw%simulated_state(1,:)-draw%smoothed_state(1,:))>0.0_dp)) then
        print *, 'Example PASS'
    else
        error stop 'Conditional draws should differ from posterior means'
    end if
end program simulation_smoother_example
