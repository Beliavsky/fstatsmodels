program multivariate_ls_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: multivariate_ls_fit, multivariate_ls_results, cov_nearest, correlation_repair_results
    implicit none
    real(dp) :: x(20,2), y(20,2), a(2,2)
    type(multivariate_ls_results) :: fit
    type(correlation_repair_results) :: repair
    integer :: i
    do i=1,20
        x(i,:)=[1.0_dp,real(i,dp)/20.0_dp]
        y(i,:)=[1.0_dp+2.0_dp*x(i,2)+0.1_dp*sin(real(i,dp)), &
            3.0_dp-x(i,2)+0.2_dp*cos(real(i,dp))]
    end do
    fit=multivariate_ls_fit(y,x)
    if(fit%status/=0) error stop 'fit failed'
    print *, 'Coefficients by response:',fit%params
    print *, 'Residual covariance:',fit%cov_resid
    print *, 'Coefficient intervals:',fit%conf_int()
    a=reshape([0.0_dp,0.1_dp,0.1_dp,-0.01_dp],[2,2])
    repair=cov_nearest(a,min_diag=0.05_dp)
    if(repair%status/=0) error stop 'repair failed'
    print *, 'Raised variances:',repair%n_diagonal_raised
    print *, 'Repaired covariance:',repair%matrix
end program
