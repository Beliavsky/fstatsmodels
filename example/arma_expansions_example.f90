! SPDX-License-Identifier: MIT
! Example for v0.160.0 new theoretical ARMA process algorithms.
program arma_expansions_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : arma_pacf, arma_impulse_response, arma2ma, arma2ar
    implicit none
    integer, parameter :: dp=real64
    real(dp), allocatable :: pacf(:), impulse(:), ma_exp(:), ar_exp(:)
    real(dp), parameter :: ar(2)=[1.0_dp,-0.8_dp]
    real(dp), parameter :: ma(3)=[1.0_dp,0.5_dp,0.2_dp]
    integer :: status

    pacf=arma_pacf(ar,ma,lags=8,status=status)
    if (status/=0) error stop 'Theoretical PACF failed'
    impulse=arma_impulse_response(ar,ma,leads=8,status=status)
    if (status/=0) error stop 'Impulse response failed'
    ma_exp=arma2ma(ar,ma,lags=8,status=status)
    if (status/=0) error stop 'MA expansion failed'
    ar_exp=arma2ar(ar,ma,lags=8,status=status)
    if (status/=0) error stop 'AR expansion failed'
    if (maxval(abs(impulse-ma_exp))>1.0e-13_dp) error stop 'MA expansion mismatch'
    print '(a,3f12.7)', 'PACF lags 0-2: ',pacf(1:3)
    print '(a,3f12.7)', 'Impulse lags 0-2: ',impulse(1:3)
    print '(a,3f12.7)', 'AR expansion 0-2: ',ar_exp(1:3)
    if (abs(impulse(2)-1.3_dp)>1.0e-12_dp) error stop 'Incorrect impulse response'
    print *, 'ARMA expansions example passed'
end program arma_expansions_example
