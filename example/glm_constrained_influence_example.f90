program glm_constrained_influence_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_fit_constrained_general, glm_general_constrained_results, glm_constrained_influence_results
    implicit none
    type(glm_general_constrained_results) :: fit
    type(glm_constrained_influence_results) :: influence
    real(dp) :: x(8,1), y(8), r(1,2), q(1)
    integer :: i
    x(:,1)=[-3.0_dp,-2.0_dp,-1.0_dp,0.0_dp,1.0_dp,2.0_dp,3.0_dp,4.0_dp]
    y=2.0_dp+0.3_dp*x(:,1)+[0.1_dp,-0.1_dp,0.2_dp,-0.1_dp,0.1_dp,-0.2_dp,0.2_dp,-0.1_dp]
    r(1,:)=[1.0_dp,0.0_dp]; q=[2.0_dp]
    fit=glm_fit_constrained_general(y,x,r,q,'gaussian','identity',add_intercept=.true.)
    if (fit%status/=0) error stop 'constrained fit failed'
    influence=fit%get_influence(observed=.false.)
    if (influence%status/=0) error stop 'influence failed'
    print *, 'Free coefficients:',influence%k_vars
    print *, 'Row    Leverage    Cook distance    Slope after deletion'
    do i=1,size(y)
        print '(i3,3(1x,f12.6))',i,influence%hat_matrix_diag(i),influence%cooks_distance(i),influence%params_one(i,2)
    end do
end program
