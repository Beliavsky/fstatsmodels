program glm_influence_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glm_influence, glm_influence_results
    implicit none
    integer, parameter :: n=12
    real(dp) :: x(n,2), y(n), beta(2)
    integer :: i, most_influential(1)
    type(glm_influence_results) :: info
    beta=[0.2_dp,0.15_dp]
    do i=1,n
        x(i,:)=[1.0_dp,real(i-6,dp)/5.0_dp]
    end do
    y=[1.0_dp,2.0_dp,1.0_dp,1.0_dp,2.0_dp,1.0_dp, &
        1.0_dp,3.0_dp,2.0_dp,2.0_dp,4.0_dp,3.0_dp]
    info=glm_influence(y,x,beta,'poisson')
    if (info%status/=0) error stop trim(info%message)
    most_influential=maxloc(info%cooks_distance)
    print '(a,i0)', 'Most influential observation: ',most_influential(1)
    print '(a,f10.6)', 'Maximum Cook distance: ',maxval(info%cooks_distance)
    print '(a,f10.6)', 'Maximum generalized leverage: ',maxval(info%hat_matrix_diag)
end program glm_influence_example
