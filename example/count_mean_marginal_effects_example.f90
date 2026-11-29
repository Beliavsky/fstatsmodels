program count_mean_marginal_effects_example
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use statsmodels, only: glm_poisson, glm_results, count_mean_marginal_effects_results
    implicit none
    integer, parameter :: n=12
    real(dp) :: x(n,2), y(n), exposure(n)
    type(glm_results) :: fit
    type(count_mean_marginal_effects_results) :: me
    integer :: j
    x(:,1)=[-1.5_dp,-1.2_dp,-0.8_dp,-0.5_dp,-0.2_dp,0.0_dp, &
        0.2_dp,0.5_dp,0.8_dp,1.0_dp,1.3_dp,1.5_dp]
    x(:,2)=[(real(mod(j,2),dp),j=1,n)]
    y=[1.0_dp,0.0_dp,2.0_dp,1.0_dp,3.0_dp,2.0_dp,2.0_dp,4.0_dp,4.0_dp,3.0_dp,6.0_dp,4.0_dp]
    exposure=[1.0_dp,0.8_dp,1.1_dp,0.9_dp,1.5_dp,1.0_dp, &
        1.2_dp,1.0_dp,1.1_dp,1.0_dp,1.3_dp,0.9_dp]
    fit=glm_poisson(y,x,add_intercept=.true.,offset=log(exposure))
    if (fit%status/=0) error stop fit%message
    ! Effects on expected counts, holding each subject's exposure constant.
    me=fit%get_margeff(at='overall',dummy=.true.)
    if (me%status/=0) error stop me%message
    print '(a)', 'Variable    Effect        SE           95% CI'
    do j=1,size(me%margeff)
        print '(i5,4f13.5)', me%regressor_index(j),me%margeff(j),me%margeff_se(j),me%lower(j),me%upper(j)
    end do
    me=fit%get_margeff(method='eydx',dummy=.true.)
    print '(a,*(f12.5))', 'Log-mean effects: ',me%margeff
end program count_mean_marginal_effects_example
