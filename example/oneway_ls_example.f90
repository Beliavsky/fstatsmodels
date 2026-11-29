! Compare intercepts and slopes across three groups.
program oneway_ls_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : oneway_ls_fit, oneway_ls_results
    implicit none
    integer, parameter :: dp=real64,n=60
    real(dp) :: y(n),x(n,1),noise
    integer :: groups(n),i,g
    type(oneway_ls_results) :: fit,robust
    do i=1,n
        g=1+mod(i-1,3)
        groups(i)=10*g
        x(i,1)=real((i-1)/3,dp)/10.0_dp
        noise=0.2_dp*real(g,dp)*sin(2.3_dp*real(i,dp))
        y(i)=real(g,dp)+(0.5_dp+0.3_dp*real(g,dp))*x(i,1)+noise
    end do
    fit=oneway_ls_fit(y,x,groups,add_intercept=.true.)
    robust=oneway_ls_fit(y,x,groups,add_intercept=.true.,het=.true.,cov_type='HC3')
    if (fit%status/=0.or.robust%status/=0) error stop 'Fit failed'
    print *, 'Group labels, intercept and slope, residual variance:'
    do g=1,fit%ngroups
        print '(i6,3f12.6)',fit%group_labels(g),fit%group_params(:,g),fit%group_scale(g)
    end do
    print '(a,2es14.5)', 'Classical Chow F, p: ',fit%chow%statistic,fit%chow%pvalue
    print '(a,2es14.5)', 'HC3 feasible-WLS Wald chi-square, p: ', &
        robust%overall_wald%statistic,robust%overall_wald%pvalue
    do i=1,size(robust%pairs)
        print '(a,2i5,a,2es14.5)', 'Pair ',robust%pairs(i)%group1,robust%pairs(i)%group2, &
            ': Wald, p = ',robust%pairs(i)%wald_test%statistic,robust%pairs(i)%wald_test%pvalue
    end do
end program oneway_ls_example
