program phreg_regularized_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : phreg_fit_regularized, phreg_regularized_results
    implicit none
    real(dp) :: t(10), x(10,3)
    integer :: event(10)
    type(phreg_regularized_results) :: fit
    t=[1.0_dp,2.0_dp,2.0_dp,3.0_dp,4.0_dp,4.0_dp,5.0_dp,6.0_dp,7.0_dp,8.0_dp]
    event=[1,1,0,1,0,1,1,0,1,0]
    x(:,1)=[2.0_dp,0.0_dp,1.0_dp,2.0_dp,0.0_dp,1.0_dp,-1.0_dp,0.0_dp,-1.0_dp,-2.0_dp]
    x(:,2)=[0.0_dp,1.0_dp,0.0_dp,-1.0_dp,0.0_dp,1.0_dp,0.0_dp,-1.0_dp,0.0_dp,1.0_dp]
    x(:,3)=[1.0_dp,1.0_dp,0.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp,1.0_dp,0.0_dp]
    fit=phreg_fit_regularized(t,event,x,alpha=0.12_dp,l1_wt=0.8_dp,ties='efron')
    if (fit%status/=0) error stop 'Penalized Cox estimation failed'
    print '(a,*(f12.6))','Penalized coefficients: ',fit%params
    print '(a,*(i4))','Selected variables: ',fit%selected
    print '(a,es12.4)','KKT residual: ',fit%kkt_inf_norm
    print '(a,*(f10.5))','Survival at x=0, t=1,3,5: ', &
        fit%predict_survival(reshape([0.0_dp,0.0_dp,0.0_dp],[1,3]),[1.0_dp,3.0_dp,5.0_dp])
end program phreg_regularized_example
