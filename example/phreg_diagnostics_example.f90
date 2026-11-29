program phreg_diagnostics_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : phreg_fit, phreg_results, phreg_diagnostics, phreg_diagnostic_results
    implicit none
    integer, parameter :: n=96
    real(dp) :: time(n), x(n,2)
    integer :: event(n), groups(n), i
    type(phreg_results) :: fit
    type(phreg_diagnostic_results) :: diag
    do i=1,n
        time(i)=1.0_dp+real(mod(37*i,53),dp)/5.0_dp
        x(i,1)=sin(real(i,dp)*0.73_dp)
        x(i,2)=cos(real(i,dp)*0.39_dp)
        event(i)=merge(0,1,mod(i,4)==0)
        groups(i)=1+mod(i,16)
    end do
    fit=phreg_fit(time,event,x,ties='efron',groups=groups)
    if (fit%status/=0) error stop 'Cox fit failed'
    diag=phreg_diagnostics(time,event,x,fit%params,ties=fit%ties,groups=groups)
    if (diag%status/=0) error stop 'Cox diagnostics failed'
    print '(a,2f12.6)', 'Coefficients:      ',fit%params
    print '(a,2f12.6)', 'Cluster-robust SE: ',fit%bse
    print '(a,2f12.6)', 'Naive SE:          ',sqrt([(fit%naive_cov_params(i,i),i=1,2)])
    print '(a,i0)', 'Informative clusters: ',fit%n_clusters
    print '(a,es12.4)', 'Sum of martingale residuals: ',sum(diag%martingale_residuals)
    print '(a,2es12.4)', 'Sum of score residuals: ',sum(diag%score_residuals,dim=1)
    print '(a,3f12.6)', 'First 3 martingale residuals: ',diag%martingale_residuals(:3)
end program phreg_diagnostics_example
