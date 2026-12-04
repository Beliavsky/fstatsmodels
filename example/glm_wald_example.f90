! SPDX-License-Identifier: MIT
program glm_wald_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_results, glm_poisson, glm_contrast_results, glm_wald_results
    implicit none
    real(dp) :: x(12,2), y(12), r(2,3)
    integer :: i,groups(12)
    type(glm_results) :: fit
    type(glm_contrast_results) :: contrast
    type(glm_wald_results) :: joint
    x(:,1)=[(real(mod(i,3),dp),i=1,12)]
    x(:,2)=[(real(mod(i,4),dp),i=1,12)]
    y=[2.0_dp,3.0_dp,4.0_dp,2.0_dp,3.0_dp,3.0_dp,5.0_dp,4.0_dp,3.0_dp,6.0_dp,2.0_dp,5.0_dp]
    groups=[(mod(i,5),i=1,12)]
    fit=glm_poisson(y,x,add_intercept=.true.,cov_type='cluster',groups=groups,use_t=.true.)
    if(fit%status/=0) error stop 'GLM fit failed'
    contrast=fit%t_test([0.0_dp,1.0_dp,-1.0_dp])
    if(contrast%status/=0.or..not.all(contrast%defined)) error stop 'Contrast failed'
    print *, 'Slope difference, SE, p-value:',contrast%effect,contrast%sd,contrast%pvalue
    r(1,:)=[0.0_dp,1.0_dp,0.0_dp]; r(2,:)=[0.0_dp,0.0_dp,1.0_dp]
    joint=fit%f_test(r)
    if(joint%status/=0) error stop 'Joint test failed'
    print *, 'F, numerator df, denominator df, p-value:',joint%statistic,joint%df_num,joint%df_denom,joint%pvalue
end program
