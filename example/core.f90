! SPDX-License-Identifier: MIT
program example_core
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : core_fit, covariance_reduction_fit, covariance_reduction_prepare, &
        covariance_reduction_model, covariance_reduction_results
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n = 180, p = 3
    integer :: groups(n), i, j
    real(dp) :: x(n,p), t, ll
    type(covariance_reduction_results) :: fit
    type(covariance_reduction_model) :: model
    do i = 1,n
        j = (i-1)/60+1
        groups(i) = j
        t = real(mod(i-1,60)+1,dp)
        x(i,1) = sin(0.13_dp*t)+0.11_dp*real(j,dp)*cos(0.4_dp*t)
        x(i,2) = 0.25_dp*x(i,1)+real(j,dp)*cos(0.21_dp*t)
        x(i,3) = 0.40_dp*x(i,1)+sin(0.37_dp*t)/real(j,dp)
    end do
    model = covariance_reduction_prepare(groups,x)
    if (model%status /= 0) error stop 'Failed to prepare CORE example'
    fit = core_fit(groups,x,dim=1,maxiter=500)
    if (fit%status /= 0 .and. fit%status /= 4) error stop 'CORE example fit failed'
    ll = model%loglike(fit%params)
    if (abs(ll-fit%llf) > 1.0e-8_dp) error stop 'Incorrect fitted objective'
    print '(a,f13.6)', 'CORE log likelihood: ',fit%llf
    print '(a,3f12.6)', 'CORE estimated direction: ',fit%params(:,1)
    print '(a,l1,a,i0)', 'Converged: ',fit%converged,', optimization steps: ',fit%iterations
end program example_core
