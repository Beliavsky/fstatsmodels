program mv_measures_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : mutualinfo_kde_fit, mutualinfo_kde_2sample_fit, mutualinfo_binned_fit, &
        kde_information_results, binned_information_results
    implicit none
    integer, parameter :: n = 80
    real(dp) :: x(n), y(n), z(n), angle
    integer :: i
    type(kde_information_results) :: mi, kl
    type(binned_information_results) :: hist
    do i = 1,n
        x(i) = -2.0_dp+4.0_dp*real(i-1,dp)/real(n-1,dp)
        angle = real(i,dp)*2.399963229728653_dp
        y(i) = x(i)**2+0.3_dp*sin(angle)
        z(i) = x(i)+0.8_dp+0.25_dp*cos(angle)
    end do
    mi = mutualinfo_kde_fit(y,x,leave_one_out=.true.,bw_method='cv_ml')
    if (mi%status /= 0) error stop 'KDE mutual information failed'
    hist = mutualinfo_binned_fit(y,x,method='auto')
    if (hist%status /= 0) error stop 'Histogram mutual information failed'
    kl = mutualinfo_kde_2sample_fit(z,x,leave_one_out=.true.)
    if (kl%status /= 0) error stop 'KDE divergence failed'
    print '(a,f12.6)', 'KDE mutual information (nats): ',mi%estimate
    print '(a,f12.6)', 'Normalized KDE dependence:      ',mi%normalized
    print '(a,3f12.6)', 'Selected x, y, joint factors:   ',mi%bandwidths
    print '(a,f12.6)', 'Histogram mutual information:  ',hist%estimate
    print '(a,2i6)', 'Histogram dimensions (y, x):   ',hist%ny,hist%nx
    print '(a,f12.6)', 'Two-sample KL estimate (nats):  ',kl%estimate
end program mv_measures_example
