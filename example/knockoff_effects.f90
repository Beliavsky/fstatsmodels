! SPDX-License-Identifier: MIT
program example_knockoff_effects
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : regression_fdr_fit, regression_fdr_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(42,4),y(42)
    integer :: i
    type(regression_fdr_results) :: result
    do i=1,size(y)
        x(i,1)=sin(0.19_dp*real(i,dp))
        x(i,2)=cos(0.31_dp*real(i,dp))
        x(i,3)=real(i,dp)/real(size(y),dp)
        x(i,4)=sin(0.47_dp*real(i,dp))
        y(i)=2.0_dp*x(i,1)-1.3_dp*x(i,2)+0.15_dp*cos(0.7_dp*real(i,dp))
    end do
    result=regression_fdr_fit(y,x,effect='forward_pursuit',seed=115)
    if (result%status/=0) error stop 'Forward knockoff effects failed'
    print *, 'Basis-pursuit feature statistics:',result%stats
    result=regression_fdr_fit(y,x,effect='elastic_net',seed=115, &
                              alpha=0.005_dp,l1_wt=0.5_dp)
    if (result%status/=0) then
        print *, trim(result%message)
        error stop 'Elastic-net knockoff effects failed'
    end if
    print *, 'Elastic-net feature statistics:',result%stats
    print *, 'Elastic-net coefficient sweeps:',result%iterations
    print *, 'Knockoff+ selection (target FDR 25%):',result%selected(0.25_dp)
end program example_knockoff_effects
