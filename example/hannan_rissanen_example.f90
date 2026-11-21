! SPDX-License-Identifier: MIT
program hannan_rissanen_example
    !! Estimate an ARMA(1,1) model using the three Hannan--Rissanen stages.
    use, intrinsic :: iso_fortran_env, only : real64, int64
    use statsmodels, only : hannan_rissanen, hannan_rissanen_results
    implicit none
    integer, parameter :: dp=real64, n=500
    integer(int64) :: state=13579_int64
    type(hannan_rissanen_results) :: result
    real(dp) :: x(n),innov(n)
    integer :: i

    ! Deterministic stationary ARMA sequence, with no RNG dependency.
    do i=1,n
        state=mod(48271_int64*state,2147483647_int64)
        innov(i)=sqrt(12.0_dp)*(real(state,dp)/2147483647.0_dp-0.5_dp)
    end do
    x=0.0_dp
    do i=2,n
        x(i)=0.55_dp*x(i-1)+innov(i)+0.22_dp*innov(i-1)
    end do
    x=x+3.0_dp
    result=hannan_rissanen(x,1,1,initial_ar_order=12)
    if (result%status/=0) then
        print *, trim(result%message)
        error stop 'Hannan--Rissanen failed'
    end if
    print *, 'AR(1):',result%ar
    print *, 'MA(1):',result%ma
    print *, 'Mean:',result%mean
    print *, 'Innovation variance:',result%sigma2
    print *, 'Bias corrected:',result%bias_corrected
    print *, 'Example PASS'
end program hannan_rissanen_example
