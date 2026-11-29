! SPDX-License-Identifier: MIT
program semiparametric_example
    use, intrinsic :: iso_fortran_env, only : dp=>real64
    use statsmodels, only : semilinear_fit, single_index_fit, semilinear_results, single_index_results, &
        semiparametric_prediction
    implicit none
    integer, parameter :: n=80
    real(dp) :: x(n,2), z(n,1), y(n), t(n), qx(3,2), qz(3,1)
    type(semilinear_results) :: partially_linear
    type(single_index_results) :: index_model
    type(semiparametric_prediction) :: prediction
    integer :: i
    do i=1,n
        z(i,1)=2.0_dp*real(i-1,dp)/real(n-1,dp)-1.0_dp
        x(i,1)=0.5_dp*z(i,1)+sin(1.7_dp*real(i,dp))
        x(i,2)=cos(2.3_dp*real(i,dp))-0.4_dp*z(i,1)
        y(i)=1.5_dp*x(i,1)-0.8_dp*x(i,2)+sin(3.0_dp*z(i,1))+0.12_dp*cos(real(i,dp)*3.7_dp)
    end do
    partially_linear=semilinear_fit(y,x,z)
    if (partially_linear%status/=0) error stop 'Partially linear estimation failed'
    print *, 'Partially linear coefficients:', partially_linear%params
    print *, 'Approximate HC0 standard errors:', partially_linear%linear_fit%bse
    print *, 'Selected bandwidth:', partially_linear%bandwidth
    qx(:,1)=[-1.0_dp,0.0_dp,1.0_dp]
    qx(:,2)=0.25_dp
    qz(:,1)=[-0.5_dp,0.0_dp,0.5_dp]
    prediction=partially_linear%predict(qx,qz)
    if (prediction%status/=0) error stop 'Prediction failed'
    print *, 'New means:',prediction%mean
    print *, 'Nonparametric slopes:',prediction%marginal_effects(:,1)
    t=0.8_dp*x(:,1)-0.6_dp*x(:,2)
    y=sin(t)+0.5_dp*t+0.08_dp*cos(4.1_dp*[(real(i,dp),i=1,n)])
    index_model=single_index_fit(y,x,n_starts=3)
    if (index_model%status/=0) error stop 'Single-index estimation failed'
    print *, 'Single-index direction:', index_model%params
    print *, 'Selected bandwidth:', index_model%bandwidth
    print *, 'CV score, optimizer converged:',index_model%cv_score,index_model%converged
    prediction=index_model%predict(qx)
    if (prediction%status/=0) error stop 'Index prediction failed'
    print *, 'New index-model means:',prediction%mean
    print *, 'Marginal effect on x1:',prediction%marginal_effects(:,1)
end program
