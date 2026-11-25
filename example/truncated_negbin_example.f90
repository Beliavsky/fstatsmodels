! SPDX-License-Identifier: MIT
program truncated_negbin_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : truncated_negbin_fit, truncated_negbin_results
    implicit none
    integer, parameter :: dp=real64
    integer :: y(160),i
    real(dp) :: x(160,2)
    type(truncated_negbin_results) :: fitted
    do i=1,160
        y(i)=1+mod(i*13,7)
        if (mod(i,7)==0) y(i)=y(i)+mod(i*17,20)+8
        x(i,1)=1.0_dp
        x(i,2)=real(mod(i*37,41)-20,dp)/20.0_dp
    end do
    fitted=truncated_negbin_fit(y,x,p=2,truncation=0)
    if (fitted%status/=0) then
        print '(a)', 'Fit did not converge: '//trim(fitted%message)
    else
        print '(a,3f12.6)', 'NB2 [intercept, slope, dispersion] =',fitted%params
        print '(a,2f12.6)', 'First conditional mean/variance =',fitted%fittedvalues(1),fitted%variance_trunc(1)
    end if
end program truncated_negbin_example
