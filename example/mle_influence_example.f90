program mle_influence_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : mle_influence, mle_influence_results
    implicit none
    integer, parameter :: n=6,k=2
    real(dp) :: x(n,k),scores(n,k),information(k,k),parameters(k),mu(n),deriv(n,k),dsdy(n,k)
    real(dp) :: y(n), leverage(n)
    integer :: i
    type(mle_influence_results) :: fit

    x(:,1)=1.0_dp
    x(:,2)=[-1.0_dp,-0.5_dp,0.0_dp,0.5_dp,1.0_dp,1.5_dp]
    y=[0.0_dp,1.0_dp,0.0_dp,1.0_dp,1.0_dp,1.0_dp]
    parameters=[0.3_dp,0.5_dp]
    mu=1.0_dp/(1.0_dp+exp(-matmul(x,parameters)))
    do i=1,n
        scores(i,:)=(y(i)-mu(i))*x(i,:)
        deriv(i,:)=mu(i)*(1.0_dp-mu(i))*x(i,:)
    end do
    dsdy=x
    information=0.0_dp
    do i=1,n
        information=information+mu(i)*(1.0_dp-mu(i))*spread(x(i,:),2,k)*spread(x(i,:),1,k)
    end do
    fit=mle_influence(scores,information,parameters,deriv_mean=deriv, &
        deriv_score_endog=dsdy)
    if (fit%status/=0) error stop 'MLE influence example failed'
    leverage=fit%hat_matrix_diag
    print '(a,6f11.5)', 'Leverage:      ',leverage
    print '(a,6f11.5)', 'Cook distance: ',fit%cooks_distance
    print '(a,2f11.5)', 'Most influential observation DFBETAS: ', &
        fit%dfbetas(maxloc(fit%cooks_distance,dim=1),:)
end program mle_influence_example
