program glm_general_constrained_example
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use statsmodels, only: glm_fit_constrained_general, glm_general_constrained_results
    implicit none
    real(dp) :: x(20,2), y(20), r(1,3), q(1), freq(20)
    integer :: i
    type(glm_general_constrained_results) :: fit
    do i=1,20
        x(i,1)=real(i-10,dp)/10.0_dp
        x(i,2)=sin(real(i,dp))
        y(i)=exp(0.6_dp+0.15_dp*x(i,1)+0.10_dp*x(i,2))+0.08_dp*cos(real(i,dp))
        freq(i)=1.0_dp+0.5_dp*mod(i,2)
    end do
    ! The slopes are constrained to differ by 0.05.
    r(1,:)=[0.0_dp,1.0_dp,-1.0_dp]; q=[0.05_dp]
    fit=glm_fit_constrained_general(y,x,r,q,'gamma','log',add_intercept=.true., &
        freq_weights=freq,cov_type='HC0')
    if (fit%status/=0) error stop 'constrained fit failed'
    print *, 'Coefficients:',fit%params
    print *, 'Restriction:',matmul(r,fit%params)
    print *, 'Standard errors:',fit%bse
    print *, 'Effective residual df:',fit%df_resid
end program
