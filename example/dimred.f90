! SPDX-License-Identifier: MIT
program example_dimred
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : sir_fit, phd_fit, save_fit, dimred_results
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n = 240, p = 3
    real(dp) :: x(n,p), y(n), t
    integer :: i
    type(dimred_results) :: sir, phd, save

    do i = 1,n
        t = real(i,dp)
        x(i,1) = sin(0.17_dp*t) + 0.3_dp*cos(0.71_dp*t)
        x(i,2) = cos(0.13_dp*t) + 0.2_dp*sin(0.47_dp*t)
        x(i,3) = sin(0.27_dp*t) - 0.3_dp*cos(0.43_dp*t)
        y(i) = 1.3_dp*x(i,1) - 0.6_dp*x(i,2)**2 + 0.4_dp*x(i,3)
    end do
    sir = sir_fit(y,x,slice_n=20)
    phd = phd_fit(y,x,resid=.true.)
    save = save_fit(y,x,slice_n=24,bc=.true.)
    if (sir%status /= 0) then
        print *, 'SIR: ',trim(sir%message)
        error stop 'SIR failed'
    end if
    if (phd%status /= 0) then
        print *, 'PHD: ',trim(phd%message)
        error stop 'PHD failed'
    end if
    if (save%status /= 0) then
        print *, 'SAVE: ',trim(save%message)
        error stop 'SAVE failed'
    end if
    print '(a,i0,a,es12.4)', 'SIR slices=',sir%n_slices,' leading eigenvalue=',sir%eigs(1)
    print '(a,es12.4)', 'PHD (residualized) leading eigenvalue=',phd%eigs(1)
    print '(a,i0,a,es12.4)', 'CSAVE slices=',save%n_slices,' leading eigenvalue=',save%eigs(1)
end program example_dimred
