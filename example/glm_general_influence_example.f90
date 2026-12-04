program glm_general_influence_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_gamma, glm_power_results, glm_influence_results
    implicit none
    real(dp) :: x(8,1), y(8), freq(8)
    type(glm_power_results) :: fit
    type(glm_influence_results) :: influence
    x(:,1)=[-1.0_dp,-0.6_dp,-0.3_dp,0.0_dp,0.2_dp,0.5_dp,0.8_dp,1.0_dp]
    y=[1.2_dp,1.1_dp,1.5_dp,1.4_dp,1.6_dp,1.8_dp,1.9_dp,2.1_dp]
    freq=[1.0_dp,2.0_dp,1.5_dp,1.0_dp,1.0_dp,1.0_dp,2.0_dp,1.0_dp]
    fit=glm_gamma(y,x,link='inverse',add_intercept=.true.,freq_weights=freq)
    if (fit%status/=0) error stop 'GLM failed'
    influence=fit%get_influence(observed=.false.)
    if (influence%status/=0) error stop 'Influence failed'
    print *, 'Leverage:',influence%hat_matrix_diag
    print *, 'Cook distance:',influence%cooks_distance
end program
