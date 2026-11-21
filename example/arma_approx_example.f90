! SPDX-License-Identifier: MIT
program arma_approx_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : deconvolve_result, deconvolution_results, &
        ar2arma, ar2arma_results, arma_impulse_response
    implicit none
    integer, parameter :: dp=real64
    type(deconvolution_results) :: division
    type(ar2arma_results) :: fit
    real(dp) :: original_ar(3), original_ma(2)
    real(dp), allocatable :: target(:)

    division=deconvolve_result([1.0_dp,-0.6_dp,0.12_dp], [1.0_dp,-0.25_dp],n=6)
    if (division%status/=0) error stop 'deconvolution failed'
    print '(a,*(f11.6,1x))','Polynomial quotient: ',division%quotient
    print '(a,*(f11.6,1x))','Polynomial remainder:',division%remainder

    original_ar=[1.0_dp,-0.8_dp,0.12_dp]
    original_ma=[1.0_dp,0.15_dp]
    ! ar2arma fits AR_app(L)/MA_app(L) to the target AR representation.
    target=arma_impulse_response(original_ma,original_ar,leads=20)
    fit=ar2arma(target,p=3,q=2,n=20)
    if (fit%status/=0) error stop 'ARMA nonlinear least squares did not converge'
    print '(a,*(f11.6,1x))','Estimated AR polynomial:',fit%ar
    print '(a,*(f11.6,1x))','Estimated MA polynomial:',fit%ma
    print '(a,es13.5,a,i0)','Squared approximation error ',fit%objective, &
        '; iterations ',fit%iterations
    if (maxval(abs(fit%ar-original_ar))>1.0e-6_dp) error stop 'Incorrect approximated AR polynomial'
    if (maxval(abs(fit%ma-original_ma))>1.0e-6_dp) error stop 'Incorrect approximated MA polynomial'
end program arma_approx_example
