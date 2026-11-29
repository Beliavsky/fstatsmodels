program short_panel_gls_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : short_panel_gls_fit, short_panel_gls_results
    implicit none
    integer, parameter :: dp = real64, ng=20, nt=4, n=ng*nt
    real(dp) :: y(n), x(n,2), effect, disturbance
    integer :: entity(n), time(n), g,t,i,j,m
    type(short_panel_gls_results) :: fit
    i = 0
    do g=1,ng
        effect = sin(real(g,dp)*1.7_dp)
        do t=1,nt
            ! Unequal numbers of observations and missing intermediate periods.
            if (t == 2 .and. mod(g,3) == 0) cycle
            i = i+1
            entity(i) = g
            time(i) = t
            x(i,:) = [1.0_dp,cos(real(g*t,dp)*0.3_dp)]
            disturbance = (0.7_dp+0.2_dp*t)*effect+sin(real(g+2*t,dp)*1.3_dp)
            y(i) = 1.0_dp+2.0_dp*x(i,2)+disturbance
        end do
    end do
    m = i
    fit = short_panel_gls_fit(y(:m),x(:m,:),entity(:m),time(:m),maxiter=100, &
                              shrinkage=0.05_dp,cov_type='cluster')
    if (fit%status /= 0) then
        print *, trim(fit%message)
        error stop 'short panel fit failed'
    end if
    print '(a,2f12.6)', 'Coefficients: ',fit%params
    print '(a,2f12.6)', 'Cluster standard errors: ',fit%bse
    print '(a,i0,a,l1)', 'GLS fits: ',fit%niter,', converged: ',fit%converged
    print '(a)', 'Within-entity covariance:'
    do j=1,fit%ntime
        print '(*(f12.6))', fit%sigma_i(j,:)
    end do
end program short_panel_gls_example
