! SPDX-License-Identifier: MIT
program glsar_example
    use, intrinsic :: iso_fortran_env, only : dp => real64
    use statsmodels, only : glsar_fit, glsar_fit_given_rho, glsar_results
    implicit none
    integer, parameter :: n = 160
    real(dp) :: y(n), x(n,3), error(n), t
    integer :: i
    type(glsar_results) :: fit, fixed
    error = 0.0_dp
    do i = 1,n
        t = real(i,dp)
        x(i,:) = [1.0_dp,sin(0.14_dp*t),cos(0.07_dp*t)]
        if (i>2) then
            error(i) = 0.55_dp*error(i-1) - 0.20_dp*error(i-2) + &
                0.12_dp*sin(1.62_dp*t) + 0.06_dp*cos(2.4_dp*t)
        else
            error(i) = 0.1_dp*sin(1.62_dp*t)
        end if
        y(i) = 2.0_dp + 0.7_dp*x(i,2) - 0.4_dp*x(i,3) + error(i)
    end do
    fit = glsar_fit(y,x,order=2,maxiter=8,rtol=1.0e-7_dp)
    if (fit%status/=0) then
        print *, fit%message
        error stop 'GLSAR iterative fit failed'
    end if
    fixed = glsar_fit_given_rho(y,x,fit%rho)
    if (fixed%status/=0) error stop 'GLSAR fixed-rho fit failed'
    if (maxval(abs(fit%params-fixed%params))>1.0e-10_dp) error stop 'GLSAR mismatch'
    print '(a,3f12.6)', 'GLSAR beta:',fit%params
    print '(a,2f12.6)', 'AR(2) coefficients:',fit%rho
    print '(a,i4,l3)', 'Iterations and convergence:',fit%iterations,fit%converged
    print '(a,f12.6)', 'Whitened residual scale:',fit%scale
end program glsar_example
