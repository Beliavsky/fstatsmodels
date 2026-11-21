! SPDX-License-Identifier: MIT
program pesaran_timmermann_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : pesaran_timmermann, pesaran_timmermann_results
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n = 80
    integer :: i
    real(dp) :: realized(n), predicted(n)
    type(pesaran_timmermann_results) :: fit
    do i=1,n
        realized(i) = sin(0.4_dp * real(i,dp)) + 0.2_dp*cos(0.89_dp*real(i,dp))
        predicted(i) = sin(0.4_dp * real(i,dp)) + 0.55_dp*cos(0.91_dp*real(i,dp))
    end do
    fit=pesaran_timmermann(realized,predicted,alternative='larger')
    if (fit%status/=0) then
        print *, 'PT error: ',trim(fit%message)
        error stop 'Pesaran-Timmermann test failed'
    end if
    print '(a,i0)', 'Number of observations: ',fit%nobs
    print '(a,f12.6)', 'Correct direction rate: ',fit%p_hat
    print '(a,f12.6)', 'Accuracy under independence: ',fit%p_ind
    print '(a,f12.6)', 'PT statistic: ',fit%statistic
    print '(a,f12.6)', 'One-sided p-value: ',fit%pvalue
end program pesaran_timmermann_example
