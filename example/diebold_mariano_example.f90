! SPDX-License-Identifier: MIT
program diebold_mariano_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : diebold_mariano_test, diebold_mariano_results
    implicit none
    integer, parameter :: dp = real64
    integer, parameter :: n = 60
    integer :: i
    real(dp) :: y(n), first(n), second(n)
    type(diebold_mariano_results) :: fit
    do i = 1, n
        y(i) = 2.0_dp + 0.1_dp * sin(real(i,dp) * 0.6_dp)
        first(i) = y(i) + 0.32_dp * sin(real(i,dp) * 1.17_dp)
        second(i) = y(i) + 0.47_dp * cos(real(i,dp) * 0.73_dp)
    end do
    fit = diebold_mariano_test(y, first, second, criterion='mse', &
        harvey_adj=.true., horizon=3, kernel='bartlett')
    if (fit%status /= 0) then
        print *, 'DM error: ', trim(fit%message)
        error stop 'Diebold-Mariano test failed'
    end if
    print '(a,f12.6)', 'DM statistic: ', fit%statistic
    print '(a,f12.6)', 'P-value:      ', fit%pvalue
    print '(a,i0)',    'HAC lags:     ', fit%lags
    print '(a,f12.6)', 'Harvey factor:', fit%harvey_adj_factor
    if (fit%mean_loss_diff > 0.0_dp) then
        print *, 'First forecast has higher average loss'
    else
        print *, 'Second forecast has higher average loss'
    end if
end program diebold_mariano_example
