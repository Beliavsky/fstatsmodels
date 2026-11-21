! SPDX-License-Identifier: MIT
program cancorr_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : cancorr_fit, canonical_correlation_results, &
        canonical_correlation_test_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(30,2), y(30,3), t
    integer :: i
    type(canonical_correlation_results) :: fit
    type(canonical_correlation_test_results) :: tests
    do i=1,30
        t=real(i,dp)*0.41_dp
        x(i,1)=sin(t)+0.04_dp*cos(3*t)
        x(i,2)=cos(t)+0.11_dp*sin(4*t)
        y(i,1)=0.8_dp*x(i,1)+0.2_dp*x(i,2)+0.12_dp*cos(5*t)
        y(i,2)=-0.3_dp*x(i,1)+0.5_dp*x(i,2)+0.15_dp*sin(7*t)
        y(i,3)=cos(2*t)+0.6_dp*sin(5*t)
    end do
    fit=cancorr_fit(y,x)
    if (fit%status/=0) then
        print *, trim(fit%message)
        error stop 'CCA fit failed'
    end if
    tests=fit%corr_test()
    if (tests%status/=0) then
        print *, trim(tests%message)
        error stop 'CCA significance test failed'
    end if
    print *, 'Canonical correlations',fit%cancorr
    print *, 'Sequential Wilks lambda',tests%wilks_lambda
    print *, 'Sequential Wilks F p-values',tests%pvalue
    print *, 'Omnibus Wilks/Pillai/Hotelling-Lawley/Roy p-values',tests%mv_pvalue
end program cancorr_example
