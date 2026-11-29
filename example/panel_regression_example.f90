program panel_regression_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : panel_fit, panel_regression_results
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n = 40
    real(dp) :: x(n,2), y(n)
    integer :: entity(n), period(n), i
    type(panel_regression_results) :: pooled, within, random

    ! Five entities, eight periods, deliberately nonconsecutive identifiers.
    do i = 1,n
        entity(i) = 100+10*((i-1)/8)
        period(i) = 2010+mod(i-1,8)
        x(i,1) = 1.0_dp
        x(i,2) = sin(real(i,dp))+0.1_dp*mod(i-1,8)
        y(i) = 2.0_dp+1.5_dp*x(i,2)+0.2_dp*((i-1)/8) &
            +0.1_dp*mod(i-1,8)+0.2_dp*cos(real(i*i,dp))
    end do
    pooled = panel_fit(y,x,entity,period,cov_type='cluster_entity')
    within = panel_fit(y,x,entity,period,model='fixed',effects='twoway',cov_type='cluster_entity')
    random = panel_fit(y,x,entity,period,model='random')
    if (pooled%status /= 0) error stop 'Pooled regression failed'
    if (within%status /= 0) error stop 'Fixed effects failed'
    if (random%status /= 0) error stop 'Random effects failed'
    print '(a,2f12.6)', 'Pooled coefficients:       ',pooled%params
    print '(a,2f12.6)', 'Pooled cluster SEs:        ',pooled%bse
    print '(a,f12.6)', 'Two-way within slope:      ',within%params
    print '(a,f12.6)', 'Within cluster SE:         ',within%bse
    print '(a,i0)', 'Absorbed degrees of freedom: ',within%rank_effects
    print '(a,2f12.6)', 'Random-effects coefficients:',random%params
    print '(a,2f12.6)', 'Effect and error variances: ',random%variance_effect,random%variance_error
end program panel_regression_example
