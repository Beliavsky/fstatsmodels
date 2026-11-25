! Example of a two-equation simultaneous-equations system with endogenous prices.
program sem2sls_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : sem2sls_fit, sem2sls_results
    implicit none
    integer, parameter :: n=90,m=2,kmax=3,l=4
    real(dp) :: x(n,kmax,m),y(n,m),z(n,l),t,shock1,shock2
    logical :: endog(kmax,m), ok
    type(sem2sls_results) :: fit
    real(dp), allocatable :: predictions(:,:)
    integer :: i
    do i=1,n
        t=real(i,dp)
        z(i,:)=[1.0_dp,sin(0.35_dp*t),cos(0.21_dp*t),sin(0.67_dp*t)]
        shock1=0.2_dp*cos(0.73_dp*t)
        shock2=0.2_dp*sin(0.57_dp*t)
        x(i,:,1)=[1.0_dp, 0.7_dp*z(i,2)+0.3_dp*z(i,4)+shock1, z(i,3)]
        x(i,:,2)=[1.0_dp, 0.6_dp*z(i,3)-0.4_dp*z(i,4)+shock2, z(i,2)]
        y(i,1)=1.5_dp+2.0_dp*x(i,2,1)-0.8_dp*x(i,3,1)+shock1
        y(i,2)=0.6_dp-1.2_dp*x(i,2,2)+0.3_dp*x(i,3,2)+shock2
    end do
    endog=.false.
    endog(2,:)=.true.
    fit=sem2sls_fit(y,x,[3,3],z,endog)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'Sem2SLS estimation failed'
    end if
    predictions=fit%predict(x(1:2,:,:),ok)
    if (.not.ok) error stop 'Sem2SLS prediction failed'
    print '(a,6f10.4)', 'Two-equation 2SLS coefficients:',fit%params
    print '(a,6f10.4)', 'Conventional IV standard errors:',fit%bse_iv
    print '(a,2f10.4)', 'First observation predictions:',predictions(1,:)
end program sem2sls_example
