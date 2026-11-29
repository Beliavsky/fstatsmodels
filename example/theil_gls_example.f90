! SPDX-License-Identifier: MIT
program theil_gls_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : theil_gls_fit, theil_gls_select_pen_weight, theil_gls_results
    implicit none
    integer, parameter :: dp=real64, n=40, k=3
    real(dp) :: x(n,k),y(n),r(2,k),q(2),prior(2,2),variances(n),t
    type(theil_gls_results) :: unrestricted, mixed, selected
    integer :: i
    do i=1,n
        t=real(i,dp)/real(n,dp)
        x(i,:)=[1.0_dp,sin(6.0_dp*t),cos(5.0_dp*t)]
        variances(i)=0.5_dp+t
        y(i)=1.0_dp+0.8_dp*x(i,2)-0.4_dp*x(i,3)+sqrt(variances(i))*sin(51.0_dp*t)
    end do
    ! Independent external information on a slope and a linear combination.
    r(1,:)=[0.0_dp,1.0_dp,0.0_dp]
    r(2,:)=[0.0_dp,1.0_dp,1.0_dp]
    q=[0.6_dp,0.3_dp]
    prior(1,:)=[0.04_dp,0.01_dp]
    prior(2,:)=[0.01_dp,0.09_dp]
    unrestricted=theil_gls_fit(y,x,r,q,prior,pen_weight=0.0_dp,sigma_diag=variances)
    mixed=theil_gls_fit(y,x,r,q,prior,sigma_diag=variances,cov_type='data-prior')
    selected=theil_gls_select_pen_weight(y,x,r,q,prior,sigma_diag=variances,method='gcv')
    if (unrestricted%status/=0 .or. mixed%status/=0 .or. selected%status/=0) error stop 'Theil GLS failed'
    print '(a,3f12.6)', 'Ordinary GLS:       ',unrestricted%params
    print '(a,3f12.6)', 'Theil GLS:          ',mixed%params
    print '(a,3f12.6)', 'Data-prior SE:      ',mixed%bse
    print '(a,f12.6)', 'Effective df:       ',mixed%smoother_trace
    print '(a,f12.6)', 'Prior compatibility p-value: ',mixed%compatibility_pvalue
    print '(a,es14.6)', 'GCV-selected lambda: ',selected%pen_weight
    print '(a,3f12.6)', 'GCV-selected fit:   ',selected%params
    print '(a,l1)', 'At search boundary: ',selected%selection_at_boundary
end program theil_gls_example
