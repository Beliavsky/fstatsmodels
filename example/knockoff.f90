! SPDX-License-Identifier: MIT
program example_knockoff
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : regression_fdr_fit, regression_fdr_results
    implicit none
    integer, parameter :: dp=real64
    integer, parameter :: n=80,p=6
    real(dp) :: x(n,p), y(n), t
    integer :: i,j
    type(regression_fdr_results) :: fitted
    do i=1,n
        t=real(i,dp)*0.37_dp
        do j=1,p
            x(i,j)=sin(real(j,dp)*t)+0.2_dp*cos(real(j+2,dp)*t*0.73_dp)
        end do
        y(i)=3.0_dp*x(i,1)-1.7_dp*x(i,3)+0.1_dp*cos(5.0_dp*t)
    end do
    fitted=regression_fdr_fit(y,x,effect='correlation',seed=2026)
    if (fitted%status/=0) then
        print *, trim(fitted%message)
        error stop 'Knockoff regression failed'
    end if
    print *, 'Knockoff W scores',fitted%stats
    print *, 'Knockoff+ FDR',fitted%fdr_plus
    print *, 'Selected at FDR=0.40',fitted%selected(0.40_dp)
end program example_knockoff
