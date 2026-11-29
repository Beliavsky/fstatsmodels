program panel_ar1_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : panel_ar1_fit, panel_ar1_results
    implicit none
    integer, parameter :: dp = real64, n = 24
    integer :: entity(n), time(n), i, g, j
    real(dp) :: y(n), x(n,1), e, q
    type(panel_ar1_results) :: fit
    ! Four independent entities with six observations each; the time grid has gaps.
    i = 0
    do g = 1,4
        e = 0.4_dp*cos(real(g,dp))
        do j = 1,6
            i = i+1
            entity(i) = 10*g
            time(i) = j+(j-1)/2
            x(i,1) = sin(0.7_dp*real(i,dp))
            q = 0.6_dp
            if (mod(j,2)==1 .and. j>1) q = q*q
            e = q*e+0.35_dp*cos(1.9_dp*real(i,dp))
            y(i) = real(g,dp)+1.7_dp*x(i,1)+e
        end do
    end do
    fit = panel_ar1_fit(y,x,entity,time,fixed_effects=.true.,cov_type='cluster')
    if (fit%status /= 0) error stop 'Panel AR(1) fit failed'
    print '(a,f12.6)', 'Stationary profile rho: ',fit%rho
    print '(a,*(f12.6))', 'Slope:                 ',fit%params
    print '(a,*(f12.6))', 'Cluster standard error:',fit%bse
    print '(a,*(f12.6))', 'Entity intercepts:     ',fit%entity_effects
    fit = panel_ar1_fit(y,x,entity,time,method='conditional',objective='ml',fixed_effects=.true.)
    if (fit%status /= 0) error stop 'Conditional AR(1) fit failed'
    print '(a,f12.6)', 'Conditional rho:       ',fit%rho
    print '(a,i0)', 'Conditional sample:    ',fit%nobs_fit
end program panel_ar1_example
